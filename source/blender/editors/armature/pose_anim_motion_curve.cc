/* SPDX-FileCopyrightText: 2025 Blender Authors
 *
 * SPDX-License-Identifier: GPL-2.0-or-later */

/** \file
 * \ingroup edarmature
 *
 * Interactive motion curves for pose bones.
 * Ported from JiahuiCai/Blender_Interactive_Motion_Path (Blender 2.83).
 *
 * - Positions/frames/axes use BLI float3 / float3x3. Eigen (Core/Dense) is used only for the
 *   small dense QP solve (3 x N Jacobians, N ~ 4..40), like QuadriFlow does in extern/.
 * - All cached positions/axes are stored in WORLD space.
 * - No Auto IK integration.
 */

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <iterator>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <vector>

#include <Eigen/Core>
#include <Eigen/Dense>

#include "DNA_action_types.h"
#include "DNA_anim_types.h"
#include "DNA_armature_types.h"
#include "DNA_curve_types.h"
#include "DNA_ID.h"
#include "DNA_object_types.h"
#include "DNA_scene_types.h"
#include "DNA_screen_types.h"
#include "DNA_space_types.h"
#include "DNA_userdef_types.h"
#include "DNA_view3d_types.h"

#include "BLI_listbase.hh"
#include "BLI_math_base.hh"
#include "BLI_math_color_blend.hh"
#include "BLI_math_matrix.hh"
#include "BLI_math_rotation.hh"
#include "BLI_math_vector.hh"
#include "BLI_span.hh"
#include "BLI_string_ref.hh"
#include "BLI_vector.hh"

#include "BKE_action.hh"
#include "BKE_callbacks.hh"
#include "BKE_context.hh"
#include "BKE_fcurve.hh"
#include "BKE_lib_id.hh"
#include "BKE_main.hh"
#include "BKE_report.hh"
#include "BKE_scene.hh"

#include "ANIM_action.hh"
#include "ANIM_action_legacy.hh"

#include "DEG_depsgraph.hh"
#include "DEG_depsgraph_build.hh"
#include "DEG_depsgraph_query.hh"

#include "ED_armature.hh"
#include "ED_gizmo_utils.hh"
#include "ED_screen.hh"
#include "ED_undo.hh"
#include "ED_view3d.hh"

#include "GPU_immediate.hh"
#include "GPU_select.hh"
#include "GPU_state.hh"

#include "RNA_access.hh"
#include "RNA_define.hh"
#include "RNA_prototypes.hh"

#include "WM_api.hh"
#include "WM_message.hh"
#include "WM_toolsystem.hh"
#include "WM_types.hh"

#include "armature_intern.hh"

/* Set to 1 to log gizmo input to the console (useful when clicks seem to be ignored). */
#define MC_DEBUG 1
#if MC_DEBUG
#  define MC_LOG(...) printf("[motion curve] " __VA_ARGS__)
#else
#  define MC_LOG(...) ((void)0)
#endif

namespace blender {

/* -------------------------------------------------------------------- */
/** \name Dense solver (Eigen Core/Dense, same dependency QuadriFlow uses)
 *
 * The problem is small and dense (3 x N Jacobians, N is typically 4..40), so plain
 * `Eigen::MatrixXd` + LDLT is the right tool. Everything else in this file stays in BLI
 * `float3` / `float3x3`.
 * \{ */

static Eigen::Vector3d mc_to_eigen(const float3 &v)
{
  return Eigen::Vector3d(double(v.x), double(v.y), double(v.z));
}

/**
 * Minimise 0.5 x^T Q x + c^T x
 * subject to |dP[i] - Jc[i] x|^2 <= eps   (one log-barrier Newton step, like the original).
 * Returns false (x is reset) if the pin constraints cannot be satisfied.
 */
static bool mc_solve_qp(const Eigen::MatrixXd &Q,
                     const Eigen::VectorXd &c,
                     const std::vector<Eigen::Matrix3Xd> &Jc,
                     const std::vector<Eigen::Vector3d> &dP,
                     Eigen::VectorXd &x)
{
  const Eigen::Index n = x.size();
  const int num_cons = int(Jc.size());
  const double eps = 1e-4;
  const Eigen::MatrixXd reg = 1e-7 * Eigen::MatrixXd::Identity(n, n);

  auto residual_sq = [&](const int i, const Eigen::VectorXd &xx) -> double {
    return (dP[size_t(i)] - Jc[size_t(i)] * xx).squaredNorm();
  };
  /* grad f_i = 2 (J^T J + reg) x - 2 J^T dP */
  auto constraint_grad = [&](const int i, const Eigen::VectorXd &xx) -> Eigen::VectorXd {
    const Eigen::Matrix3Xd &J = Jc[size_t(i)];
    return 2.0 * (J.transpose() * J + reg) * xx - 2.0 * J.transpose() * dP[size_t(i)];
  };

  /* Recover feasibility if the pins already drifted. */
  bool feasible = true;
  for (int trial = 0; trial < 5; trial++) {
    feasible = true;
    for (int i = 0; i < num_cons; i++) {
      if (residual_sq(i, x) >= eps * 0.1) {
        feasible = false;
        break;
      }
    }
    if (feasible) {
      break;
    }

    Eigen::MatrixXd H = Eigen::MatrixXd::Zero(n, n);
    Eigen::VectorXd g = Eigen::VectorXd::Zero(n);
    for (int i = 0; i < num_cons; i++) {
      const Eigen::Matrix3Xd &J = Jc[size_t(i)];
      g += constraint_grad(i, x);
      H += 2.0 * (J.transpose() * J + reg);
    }
    x -= H.ldlt().solve(g);
  }
  if (!feasible) {
    x.setZero();
    return false;
  }

  /* Barrier Newton step. */
  const Eigen::VectorXd x_start = x;
  Eigen::VectorXd g = Q * x + c;
  Eigen::MatrixXd H = Q;

  for (int i = 0; i < num_cons; i++) {
    const double f = residual_sq(i, x) - eps;
    if (f >= 0.0) {
      x = x_start;
      return false;
    }
    const Eigen::Matrix3Xd &J = Jc[size_t(i)];
    const Eigen::VectorXd grad_f = constraint_grad(i, x);
    g += (-1.0 / f) * grad_f;
    H += (1.0 / (f * f)) * grad_f * grad_f.transpose();
    H += (-1.0 / f) * 2.0 * (J.transpose() * J + reg);
  }

  const Eigen::VectorXd step = H.ldlt().solve(g);

  /* Backtrack so we never leave the feasible region. */
  double alpha = 1.0;
  for (int it = 0; it < 8; it++) {
    const Eigen::VectorXd trial = x_start - alpha * step;
    bool ok = true;
    for (int i = 0; i < num_cons; i++) {
      if (residual_sq(i, trial) - eps >= 0.0) {
        ok = false;
        break;
      }
    }
    if (ok) {
      x = trial;
      return true;
    }
    alpha *= 0.5;
  }
  x = x_start;
  return true;
}

/** \} */

/* -------------------------------------------------------------------- */
/** \name Data types
 * \{ */

enum class MCPointType : uint8_t { Head, Tail };
enum class MCCurveKind : uint8_t { Location, RotationEuler };

/** Tool mode, stored in the "mode" property of the gizmo group (tool settings). */
enum class MCMode : int { Tangent = 0, Handles = 1 };

/** One baked frame of one pose bone (world space). */
struct MCFrameData {
  bool is_keyframe = false;
  float3 head = float3(0.0f);
  float3 tail = float3(0.0f);
  /** Columns are the Euler gimbal axes. */
  float3x3 gimbal = float3x3::identity();
  /** Columns are the bone local axes (location FCurve directions). */
  float3x3 local = float3x3::identity();
};

struct MCFramePoint {
  std::string ob_name;
  std::string pchan_name;
  float frame = 0.0f;
  MCPointType type = MCPointType::Tail;
  float3 cached_pos = float3(0.0f);

  bool operator==(const MCFramePoint &o) const
  {
    return ob_name == o.ob_name && pchan_name == o.pchan_name && frame == o.frame &&
           type == o.type;
  }
  bool operator<(const MCFramePoint &o) const
  {
    return std::tie(ob_name, pchan_name, frame, type) <
           std::tie(o.ob_name, o.pchan_name, o.frame, o.type);
  }
};

/** Part of an FCurve that controls the pose at a given frame: 1 key, or the 2 keys around it. */
struct MCCurveSegment {
  std::string ob_name;
  std::string pchan_name;
  FCurve *fcu = nullptr;
  MCCurveKind kind = MCCurveKind::Location;
  int key_num = 0;
  int key_idx[2] = {-1, -1};

  bool operator==(const MCCurveSegment &o) const
  {
    return ob_name == o.ob_name && pchan_name == o.pchan_name && fcu == o.fcu &&
           key_idx[0] == o.key_idx[0] && key_num == o.key_num;
  }
  bool operator<(const MCCurveSegment &o) const
  {
    if (ob_name != o.ob_name) {
      return ob_name < o.ob_name;
    }
    if (pchan_name != o.pchan_name) {
      return pchan_name < o.pchan_name;
    }
    if (fcu != o.fcu) {
      return std::less<const FCurve *>()(fcu, o.fcu);
    }
    if (key_idx[0] != o.key_idx[0]) {
      return key_idx[0] < o.key_idx[0];
    }
    return key_num < o.key_num;
  }
};
using MCSegVec = std::vector<MCCurveSegment>;

/** Bezier handle of the spatial motion path ("Handles" mode). */
struct MCHandle {
  /** Frame of the keyframe the handle belongs to. */
  float key_frame = 0.0f;
  /** Frame whose position is driven when the handle is dragged (one frame inside the segment). */
  float drag_frame = 0.0f;
  /** Length in frames of the segment the handle sits in. */
  float segment_len = 1.0f;
  bool is_out = true;
  float3 key_pos = float3(0.0f);
  float3 pos = float3(0.0f);
};

struct MCCurve {
  std::string ob_name;
  std::string pchan_name;
  bool is_highlight = false;
  int highlight_pt = 0;
  std::vector<MCFramePoint> points;
  /** Only filled in "Handles" mode. */
  std::vector<MCHandle> handles;

  void draw(int select_id) const;
  /** `first_part`: gizmo part index of the first handle, `highlight_part`: hovered part. */
  void draw_handles(int select_id, int first_part, int highlight_part) const;
};

struct MCGlobals {
  bool is_updated = false;
  int last_range = -1;
  int mode = int(MCMode::Tangent);
  /* Timing manipulation (Shift+Alt+drag), section 3.4 of the paper. */
  bool timing_active = false;
  MCFramePoint timing_pt;
  MCSegVec timing_segs;
  std::map<std::string, std::map<std::string, std::map<float, MCFrameData>>> frames;
  std::vector<MCCurve> curves;
  std::set<MCFramePoint> pins;
  MCFramePoint selected;
};
static MCGlobals g_mc;

static const MCFrameData &mc_frame_data(const std::string &ob,
                                   const std::string &pchan,
                                   const float frame)
{
  static const MCFrameData empty;
  const auto it_ob = g_mc.frames.find(ob);
  if (it_ob == g_mc.frames.end()) {
    return empty;
  }
  const auto it_pc = it_ob->second.find(pchan);
  if (it_pc == it_ob->second.end()) {
    return empty;
  }
  const auto it_fr = it_pc->second.find(frame);
  return (it_fr == it_pc->second.end()) ? empty : it_fr->second;
}

static const MCFrameData &mc_frame_data(const MCFramePoint &p)
{
  return mc_frame_data(p.ob_name, p.pchan_name, p.frame);
}

static float3 mc_point_position(const MCFramePoint &p)
{
  const MCFrameData &fd = mc_frame_data(p);
  return (p.type == MCPointType::Head) ? fd.head : fd.tail;
}

/** \} */

/* -------------------------------------------------------------------- */
/** \name Helpers
 * \{ */

static PointerRNA mc_pose_bone_ptr(Object *ob, bPoseChannel *pchan)
{
  PointerRNA ptr;
  ptr.owner_id = &ob->id;
  ptr.type = RNA_PoseBone;
  ptr.data = pchan;
  return ptr;
}

static Object *mc_find_object(const bContext *C, const std::string &id_name)
{
  /* `id_name` is ID::name, including the 2 character type prefix. */
  Main *bmain = CTX_data_main(C);
  return reinterpret_cast<Object *>(
      BKE_libblock_find_name(bmain, ID_OB, id_name.c_str() + 2));
}

static bool mc_is_euler(const bPoseChannel *pchan)
{
  return pchan->rotmode >= ROT_MODE_XYZ && pchan->rotmode <= ROT_MODE_ZYX;
}

/** Static per-bone data, read through RNA so we do not depend on bPoseChannel::bone. */
struct MCBoneInfo {
  bool valid = false;
  bool connected = false;
  /** Bone rest orientation relative to the parent (Bone.matrix). */
  float3x3 bone_mat = float3x3::identity();
};

static MCBoneInfo mc_read_bone_info(Object *ob, bPoseChannel *pchan)
{
  MCBoneInfo info;
  PointerRNA ptr = mc_pose_bone_ptr(ob, pchan);
  PointerRNA bone_ptr = RNA_pointer_get(&ptr, "bone");
  if (!bone_ptr.data) {
    return info;
  }
  info.valid = true;
  info.connected = RNA_boolean_get(&bone_ptr, "use_connect");
  /* Same memory layout as `float bone_mat[3][3]`. */
  RNA_float_get_array(&bone_ptr, "matrix", info.bone_mat.base_ptr());
  return info;
}

static bool mc_is_connected(Object *ob, bPoseChannel *pchan)
{
  return mc_read_bone_info(ob, pchan).connected;
}

static float3x3 mc_normalized_axes(float3x3 m)
{
  for (int i = 0; i < 3; i++) {
    m[i] = math::normalize(m[i]);
  }
  return m;
}

/** Rotation of `angle` radians about a coordinate axis (0 = X, 1 = Y, 2 = Z). */
static float3x3 mc_axis_rotation(const int axis, const float angle)
{
  float3 axis_vec(0.0f);
  axis_vec[axis] = 1.0f;
  return math::from_rotation<float3x3>(math::AxisAngle(axis_vec, math::AngleRadian(angle)));
}

/**
 * Euler gimbal axes: column `i` is the rotation axis of `eul[i]` in the frame the Euler rotation
 * is applied in. Same result as the old eulO_to_gimbal_axis().
 */
static float3x3 mc_euler_gimbal_axes(const float eul[3], const short rotmode)
{
  /* Axis application order, indexed by rotmode (ROT_MODE_XYZ == 1 ... ROT_MODE_ZYX == 6). */
  static const int order[7][3] = {
      {0, 1, 2}, {0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
  const int *p = order[std::clamp(int(rotmode), 1, 6)];

  float3 e0(0.0f), e1(0.0f), e2(0.0f);
  e0[p[0]] = 1.0f;
  e1[p[1]] = 1.0f;
  e2[p[2]] = 1.0f;

  const float3x3 r1 = mc_axis_rotation(p[1], eul[p[1]]);
  const float3x3 r2 = mc_axis_rotation(p[2], eul[p[2]]);

  float3x3 g = float3x3::identity();
  g[p[0]] = r2 * (r1 * e0); /* first axis: local */
  g[p[1]] = r2 * e1;        /* second axis: local minus the first rotation */
  g[p[2]] = e2;             /* last axis: parent */
  return g;
}

static MCFrameData mc_capture_pose_channel(const Object *ob_eval,
                                      const bPoseChannel *pchan,
                                      const MCBoneInfo &info,
                                      const bool is_keyframe)
{
  MCFrameData fd;
  fd.is_keyframe = is_keyframe;

  const bPoseChannel *pe = BKE_pose_channel_find_name(ob_eval->pose, pchan->name);
  if (!pe || !info.valid) {
    return fd;
  }

  const float4x4 &obmat = ob_eval->object_to_world();
  const float3x3 ob_rot = mc_normalized_axes(float3x3(obmat));

  fd.head = math::transform_point(obmat, float3(pe->pose_head));
  fd.tail = math::transform_point(obmat, float3(pe->pose_tail));

  /* Frame the Euler rotation / location channels are expressed in: parent pose * bone rest. */
  float3x3 local = info.bone_mat;
  if (pe->parent) {
    local = float3x3(float4x4(pe->parent->pose_mat)) * local;
  }
  const float3x3 gimbal_local = mc_is_euler(pe) ? mc_euler_gimbal_axes(pe->eul, pe->rotmode) :
                                               float3x3::identity();
  const float3x3 gimbal = local * gimbal_local;

  fd.gimbal = mc_normalized_axes(ob_rot * mc_normalized_axes(gimbal));
  fd.local = mc_normalized_axes(ob_rot * mc_normalized_axes(local));
  return fd;
}

/**
 * All F-Curves of the object's assigned action.
 * If this does not compile in your tree, grep `fcurves_all|fcurves_for` in
 * source/blender/animrig/ANIM_action*.hh and change only this function.
 */
static Vector<FCurve *> mc_object_fcurves(Object *ob)
{
  Vector<FCurve *> result;
  if (ob->adt && ob->adt->action) {
    result.extend(animrig::legacy::fcurves_all(ob->adt->action));
  }
  return result;
}

static std::vector<float> mc_collect_key_times(Object *ob)
{
  std::vector<float> times;
  for (FCurve *fcu : mc_object_fcurves(ob)) {
    if (fcu->totvert > 0) {
      for (int i = 0; i < fcu->totvert; i++) {
        times.push_back(fcu->bezt[i].vec[1][0]);
      }
      break;
    }
  }
  return times;
}

/** \} */

/* -------------------------------------------------------------------- */
/** \name FCurve segments
 * \{ */

/** d(curve value at `frame`) / d(parameter), by central differences. */
static double mc_curve_derivative(MCCurveSegment &seg, const int key, const int xy, const float frame)
{
  BezTriple &bezt = seg.fcu->bezt[seg.key_idx[key]];
  const int tangent = (seg.key_num == 1) ? 1 : (key == 0 ? 2 : 0);
  const float dt = 1e-3f;

  bezt.vec[tangent][xy] += dt;
  const float c1 = evaluate_fcurve(seg.fcu, frame);
  bezt.vec[tangent][xy] -= 2.0f * dt;
  const float c2 = evaluate_fcurve(seg.fcu, frame);
  bezt.vec[tangent][xy] += dt;

  return double(c1 - c2) / double(2.0f * dt);
}

static void mc_find_segments(
    MCSegVec &segs, const MCCurveKind kind, Object *ob, bPoseChannel *pchan, const float frame)
{
  if (!ob->adt) {
    return;
  }

  PointerRNA ptr = mc_pose_bone_ptr(ob, pchan);
  const bool limit_rot[3] = {RNA_boolean_get(&ptr, "use_limit_rot_x"),
                             RNA_boolean_get(&ptr, "use_limit_rot_y"),
                             RNA_boolean_get(&ptr, "use_limit_rot_z")};
  const bool limit_pos[3] = {RNA_boolean_get(&ptr, "use_limit_pos_x"),
                             RNA_boolean_get(&ptr, "use_limit_pos_y"),
                             RNA_boolean_get(&ptr, "use_limit_pos_z")};
  const bool *limit = (kind == MCCurveKind::Location) ? limit_pos : limit_rot;

  const std::string path = std::string("pose.bones[\"") + pchan->name + "\"]." +
                           ((kind == MCCurveKind::Location) ? "location" : "rotation_euler");

  for (FCurve *fcu : mc_object_fcurves(ob)) {
    if (fcu->rna_path() != StringRef(path)) {
      continue;
    }
    const int axis = fcu->array_index;
    if (axis < 0 || axis > 2 || limit[axis]) {
      continue;
    }

    for (int i = 0; i < fcu->totvert; i++) {
      const float key_time = fcu->bezt[i].vec[1][0];
      if (key_time == frame) {
        MCCurveSegment seg;
        seg.ob_name = ob->id.name;
        seg.pchan_name = pchan->name;
        seg.fcu = fcu;
        seg.kind = kind;
        seg.key_num = 1;
        seg.key_idx[0] = i;
        segs.push_back(seg);
        break;
      }
      if (key_time > frame) {
        if (i > 0) {
          MCCurveSegment seg;
          seg.ob_name = ob->id.name;
          seg.pchan_name = pchan->name;
          seg.fcu = fcu;
          seg.kind = kind;
          seg.key_num = 2;
          seg.key_idx[0] = i - 1;
          seg.key_idx[1] = i;
          segs.push_back(seg);
        }
        break;
      }
    }
  }
}

/** Every FCurve segment that can influence this point (the bone and all its parents). */
static MCSegVec mc_all_segments(const bContext *C, const MCFramePoint &pt)
{
  MCSegVec segs;
  Object *ob = mc_find_object(C, pt.ob_name);
  if (!ob || !ob->pose) {
    return segs;
  }
  bPoseChannel *pchan = BKE_pose_channel_find_name(ob->pose, pt.pchan_name.c_str());
  if (!pchan) {
    return segs;
  }

  if (pt.type == MCPointType::Tail && mc_is_euler(pchan)) {
    mc_find_segments(segs, MCCurveKind::RotationEuler, ob, pchan, pt.frame);
  }
  if (!mc_is_connected(ob, pchan)) {
    mc_find_segments(segs, MCCurveKind::Location, ob, pchan, pt.frame);
  }
  for (bPoseChannel *cp = pchan->parent; cp; cp = cp->parent) {
    if (mc_is_euler(cp)) {
      mc_find_segments(segs, MCCurveKind::RotationEuler, ob, cp, pt.frame);
    }
    if (!mc_is_connected(ob, cp)) {
      mc_find_segments(segs, MCCurveKind::Location, ob, cp, pt.frame);
    }
  }
  std::sort(segs.begin(), segs.end());
  return segs;
}

/** Segments the user is actually "grabbing" (limited by the IK chain length setting). */
static MCSegVec mc_primary_segments(const bContext *C, const MCFramePoint &pt)
{
  MCSegVec segs;
  Object *ob = mc_find_object(C, pt.ob_name);
  if (!ob || !ob->pose) {
    return segs;
  }
  bPoseChannel *pchan = BKE_pose_channel_find_name(ob->pose, pt.pchan_name.c_str());
  if (!pchan) {
    return segs;
  }
  PointerRNA ptr = mc_pose_bone_ptr(ob, pchan);
  const int depth_limit = RNA_int_get(&ptr, "ik_chain_length");

  if (pt.type == MCPointType::Head) {
    if (!mc_is_connected(ob, pchan)) {
      mc_find_segments(segs, MCCurveKind::Location, ob, pchan, pt.frame);
    }
  }
  else {
    int depth = 0;
    for (bPoseChannel *cp = pchan; cp; cp = cp->parent) {
      if (mc_is_euler(cp)) {
        mc_find_segments(segs, MCCurveKind::RotationEuler, ob, cp, pt.frame);
      }
      depth++;
      if (depth_limit != 0 && depth >= depth_limit) {
        break;
      }
    }
  }
  std::sort(segs.begin(), segs.end());
  return segs;
}

static MCSegVec mc_seg_union(const MCSegVec &a, const MCSegVec &b)
{
  MCSegVec r;
  std::set_union(a.begin(), a.end(), b.begin(), b.end(), std::back_inserter(r));
  return r;
}
static MCSegVec mc_seg_difference(const MCSegVec &a, const MCSegVec &b)
{
  MCSegVec r;
  std::set_difference(a.begin(), a.end(), b.begin(), b.end(), std::back_inserter(r));
  return r;
}
static MCSegVec mc_seg_intersection(const MCSegVec &a, const MCSegVec &b)
{
  MCSegVec r;
  std::set_intersection(a.begin(), a.end(), b.begin(), b.end(), std::back_inserter(r));
  return r;
}

/** \} */

/* -------------------------------------------------------------------- */
/** \name MCSolver
 * \{ */

struct MCTarget {
  MCFramePoint pt;
  float3 target = float3(0.0f);
  MCSegVec all_segs;
  MCSegVec pri_segs;
  MCSegVec igr_segs;

  MCTarget(const bContext *C, const MCFramePoint &point, const float3 &target_pos)
      : pt(point), target(target_pos)
  {
    all_segs = mc_all_segments(C, pt);
    pri_segs = mc_primary_segments(C, pt);
    igr_segs = mc_seg_difference(all_segs, pri_segs);
  }
};

struct MCSolver {
  /** 1: relax points between two keyframes, 2: drag one point. */
  int mode = 0;
  /** Target movement per unit of mouse movement (Bezier handles move the path 3/len as much). */
  float drag_scale = 1.0f;
  /** If set, the mouse delta is converted to world space at this depth (the dragged handle). */
  bool use_zref = false;
  float3 zref = float3(0.0f);
  std::vector<MCTarget> targets;
  std::vector<MCTarget> pins;
  std::vector<MCTarget> active_pins;
  MCSegVec segs;

  void reset()
  {
    mode = 0;
    drag_scale = 1.0f;
    use_zref = false;
    targets.clear();
    pins.clear();
    active_pins.clear();
    segs.clear();
  }

  void add_target(const bContext *C, const MCFramePoint &pt, const float3 &target)
  {
    targets.emplace_back(C, pt, target);
  }
  void add_pin(const bContext *C, const MCFramePoint &pt, const float3 &target)
  {
    pins.emplace_back(C, pt, target);
  }

  void end_add();
  void update_target_interactive(const bContext *C, const wmEvent *event);
  void solve(bContext *C);
};
static MCSolver g_solver;

void MCSolver::end_add()
{
  MCSegVec all;
  MCSegVec ignored;
  for (const MCTarget &tar : targets) {
    all = mc_seg_union(all, tar.all_segs);
    ignored = mc_seg_union(ignored, tar.igr_segs);
  }

  /* Pins that sit in the parents of the dragged chain are pure constraints: ignore. */
  std::vector<bool> pin_disabled(pins.size(), false);
  for (size_t i = 0; i < pins.size(); i++) {
    const MCSegVec &pin_all = pins[i].all_segs;
    if (std::includes(all.begin(), all.end(), pin_all.begin(), pin_all.end()) &&
        all.size() > pin_all.size())
    {
      ignored = mc_seg_union(ignored, pin_all);
      pin_disabled[i] = true;
    }
  }

  MCSegVec total_primary;
  for (MCTarget &tar : targets) {
    tar.pri_segs = mc_seg_difference(tar.pri_segs, ignored);
    total_primary = mc_seg_union(total_primary, tar.pri_segs);
  }
  segs = total_primary;

  /* Pins in children/siblings: keep them only if they share curves with the targets. */
  for (size_t i = 0; i < pins.size(); i++) {
    if (pin_disabled[i]) {
      continue;
    }
    const MCSegVec reduced = mc_seg_difference(pins[i].all_segs, ignored);
    if (mc_seg_intersection(all, reduced).empty()) {
      pin_disabled[i] = true;
      continue;
    }
    /* "Rigid": rotations always, location only if the user is moving a head. */
    MCSegVec rigid;
    for (const MCCurveSegment &seg : reduced) {
      if (seg.kind == MCCurveKind::RotationEuler) {
        rigid.push_back(seg);
      }
      else if (targets[0].pt.type == MCPointType::Head &&
               std::binary_search(total_primary.begin(), total_primary.end(), seg))
      {
        rigid.push_back(seg);
      }
    }
    pins[i].pri_segs = rigid;
  }

  for (size_t i = 0; i < pins.size(); i++) {
    if (!pin_disabled[i]) {
      active_pins.push_back(pins[i]);
    }
  }
  for (const MCTarget &pin : active_pins) {
    segs = mc_seg_union(segs, pin.pri_segs);
  }
}

void MCSolver::update_target_interactive(const bContext *C, const wmEvent *event)
{
  const ARegion *region = CTX_wm_region(C);
  const float3 ref_pos = mc_point_position(targets[0].pt);
  /* Depth used to convert the mouse delta to world space: the dragged handle, if any. */
  const float3 depth_pos = use_zref ? zref : ref_pos;
  const float zfac = ED_view3d_calc_zfac(static_cast<const RegionView3D *>(region->regiondata),
                                         depth_pos);
  const float mval_delta[2] = {float(event->xy[0] - event->prev_xy[0]),
                               float(event->xy[1] - event->prev_xy[1])};
  float3 delta(0.0f);
  ED_view3d_win_to_delta(region, mval_delta, zfac, delta);
  if (use_zref) {
    zref += delta;
  }
  targets[0].target = ref_pos + delta * drag_scale;
}

void MCSolver::solve(bContext *C)
{
  if (segs.empty()) {
    MC_LOG("solve: no segments\n");
    return;
  }

  /* Parameter layout: 1 key -> 1 value, 2 keys -> 4 handle coordinates. */
  std::vector<int> offset(segs.size() + 1, 0);
  for (size_t i = 0; i < segs.size(); i++) {
    offset[i + 1] = offset[i] + (segs[i].key_num == 1 ? 1 : 4);
  }
  const int N = offset.back();

  /* Writes the columns of segment `i_s` into J: direction * d(curve)/d(param). */
  auto set_columns = [&](Eigen::Matrix3Xd &J,
                         const size_t i_s,
                         const Eigen::Vector3d &dir,
                         const float frame) {
    MCCurveSegment &seg = segs[i_s];
    const int o = offset[i_s];
    if (seg.key_num == 1) {
      J.col(o) = dir;
      return;
    }
    J.col(o + 0) = dir * mc_curve_derivative(seg, 0, 0, frame);
    J.col(o + 1) = dir * mc_curve_derivative(seg, 0, 1, frame);
    J.col(o + 2) = dir * mc_curve_derivative(seg, 1, 0, frame);
    J.col(o + 3) = dir * mc_curve_derivative(seg, 1, 1, frame);
  };

  /* MCTarget Jacobians (3 x N each). */
  std::vector<Eigen::Matrix3Xd> J(targets.size(), Eigen::Matrix3Xd::Zero(3, N));
  for (size_t t = 0; t < targets.size(); t++) {
    const MCTarget &tar = targets[t];
    const float3 tar_pos = mc_point_position(tar.pt);
    size_t i_ts = 0;
    for (size_t i_s = 0; i_s < segs.size() && i_ts < tar.pri_segs.size(); i_s++) {
      if (!(tar.pri_segs[i_ts] == segs[i_s])) {
        continue;
      }
      i_ts++;
      const MCCurveSegment &seg = segs[i_s];
      const MCFrameData &fd = mc_frame_data(seg.ob_name, seg.pchan_name, tar.pt.frame);
      const int axis = seg.fcu->array_index;

      Eigen::Vector3d dir = Eigen::Vector3d::Zero();
      if (seg.kind == MCCurveKind::RotationEuler) {
        /* Tail control only applies to chain rotation. */
        if (tar.pt.type == MCPointType::Tail) {
          dir = mc_to_eigen(math::cross(fd.gimbal[axis], tar_pos - fd.head));
        }
      }
      else if (tar.pt.type == MCPointType::Head && seg.pchan_name == tar.pt.pchan_name) {
        /* Head control only applies to the selected bone's own location. */
        dir = mc_to_eigen(fd.local[axis]);
      }
      set_columns(J[t], i_s, dir, tar.pt.frame);
    }
  }

  /* min  w1 * sum |J x - ds|^2 + wd * |x|^2 */
  const double w1 = 100.0;
  const double wd = 1.0;
  Eigen::MatrixXd Q = Eigen::MatrixXd::Zero(N, N);
  for (const Eigen::Matrix3Xd &j : J) {
    Q += j.transpose() * j * w1;
  }
  Q += Eigen::MatrixXd::Identity(N, N) * wd;
  Q *= 2.0;

  Eigen::VectorXd c = Eigen::VectorXd::Zero(N);
  for (size_t t = 0; t < targets.size(); t++) {
    float3 ds = targets[t].target - mc_point_position(targets[t].pt);
    if (mode == 1 && math::length(ds) > 0.01f) {
      ds = math::normalize(ds) * 0.01f;
    }
    c += -2.0 * w1 * (J[t].transpose() * mc_to_eigen(ds));
  }

  /* Pin constraints: |pin.target - (pos + Jc x)|^2 <= eps. */
  std::vector<Eigen::Matrix3Xd> Jc;
  std::vector<Eigen::Vector3d> dP;
  for (const MCTarget &pin : active_pins) {
    const float3 cur = mc_point_position(pin.pt);
    dP.push_back(mc_to_eigen(pin.target - cur));

    Eigen::Matrix3Xd jc = Eigen::Matrix3Xd::Zero(3, N);
    size_t i_ps = 0;
    for (size_t i_s = 0; i_s < segs.size() && i_ps < pin.pri_segs.size(); i_s++) {
      if (!(pin.pri_segs[i_ps] == segs[i_s])) {
        continue;
      }
      i_ps++;
      const MCCurveSegment &seg = segs[i_s];
      const MCFrameData &fd = mc_frame_data(seg.ob_name, seg.pchan_name, pin.pt.frame);
      const int axis = seg.fcu->array_index;

      Eigen::Vector3d dir = Eigen::Vector3d::Zero();
      if (seg.kind == MCCurveKind::RotationEuler) {
        dir = mc_to_eigen(math::cross(fd.gimbal[axis], pin.target - fd.head));
      }
      else {
        dir = mc_to_eigen(fd.local[axis]);
      }
      set_columns(jc, i_s, dir, pin.pt.frame);
    }
    Jc.push_back(jc);
  }

  Eigen::VectorXd x = Eigen::VectorXd::Zero(N);
  mc_solve_qp(Q, c, Jc, dP, x);

  for (size_t i_s = 0; i_s < segs.size(); i_s++) {
    MCCurveSegment &seg = segs[i_s];
    const int o = offset[i_s];
    if (seg.key_num == 1) {
      BezTriple &bezt = seg.fcu->bezt[seg.key_idx[0]];
      bezt.h1 = HD_FREE;
      bezt.h2 = HD_FREE;
      bezt.vec[1][1] += float(x(o));
    }
    else {
      BezTriple &b0 = seg.fcu->bezt[seg.key_idx[0]];
      BezTriple &b1 = seg.fcu->bezt[seg.key_idx[1]];
      b0.h1 = b0.h2 = HD_FREE;
      b1.h1 = b1.h2 = HD_FREE;
      b0.vec[2][0] += float(x(o + 0));
      b0.vec[2][1] += float(x(o + 1));
      b1.vec[0][0] += float(x(o + 2));
      b1.vec[0][1] += float(x(o + 3));
    }
  }

  Object *ob = mc_find_object(C, targets[0].pt.ob_name);
  if (ob) {
    DEG_id_tag_update(&ob->id, ID_RECALC_ANIMATION);
    if (ob->adt && ob->adt->action) {
      DEG_id_tag_update(&ob->adt->action->id, ID_RECALC_ANIMATION);
    }
  }
  g_mc.is_updated = false;
  ED_region_tag_redraw(CTX_wm_region(C));
}

/** \} */

/* -------------------------------------------------------------------- */
/** \name Drawing
 * \{ */

static const uchar MC_COL_RED[4] = {255, 0, 0, 255};
static const uchar MC_COL_GREEN[4] = {0, 255, 0, 255};
static const uchar MC_COL_BLUE[4] = {0, 0, 255, 255};
static const uchar MC_COL_YELLOW[4] = {255, 255, 0, 255};
static const uchar MC_COL_PURPLE[4] = {255, 0, 255, 255};
static const uchar MC_COL_HANDLE[4] = {255, 160, 0, 255};
static const uchar MC_COL_HANDLE_LINE[4] = {255, 255, 255, 170};

void MCCurve::draw(const int select_id) const
{
  const bool selecting = (select_id != -1);
  if (selecting) {
    GPU_select_load_id(select_id);
  }

  const uchar *col_start = is_highlight ? MC_COL_GREEN : MC_COL_YELLOW;
  const uchar *col_end = is_highlight ? MC_COL_BLUE : MC_COL_PURPLE;
  const int num = int(points.size());

  if (num > 1) {
    if (!selecting) {
      GPU_blend(GPU_BLEND_ALPHA);
      GPU_depth_mask(false);
    }

    GPUVertFormat *format = immVertexFormat();
    const uint pos = GPU_vertformat_attr_add(format, "pos", gpu::VertAttrType::SFLOAT_32_32_32);
    const uint col = GPU_vertformat_attr_add(format, "color", gpu::VertAttrType::UNORM_8_8_8_8);
    immBindBuiltinProgram(GPU_SHADER_3D_POLYLINE_SMOOTH_COLOR);

    float viewport[4];
    GPU_viewport_size_get_f(viewport);
    immUniform2fv("viewportSize", &viewport[2]);
    const float width = selecting ? 1.0f : (is_highlight ? 6.0f : 2.0f);
    immUniform1f("lineWidth", width * U.pixelsize);

    immBegin(GPU_PRIM_LINE_STRIP, uint(num));
    for (int i = 0; i < num; i++) {
      uchar color[4];
      blend_color_interpolate_byte(color, col_start, col_end, float(i) / float(num - 1));
      immAttr4ubv(col, color);
      immVertex3fv(pos, mc_point_position(points[size_t(i)]));
    }
    immEnd();
    immUnbindProgram();

    if (!selecting) {
      GPU_depth_mask(true);
      GPU_blend(GPU_BLEND_NONE);
    }
  }

  if (num > 0) {
    GPU_program_point_size(true);

    GPUVertFormat *format = immVertexFormat();
    const uint pos = GPU_vertformat_attr_add(format, "pos", gpu::VertAttrType::SFLOAT_32_32_32);
    const uint size = GPU_vertformat_attr_add(format, "size", gpu::VertAttrType::SFLOAT_32);
    const uint col = GPU_vertformat_attr_add(format, "color", gpu::VertAttrType::UNORM_8_8_8_8);
    immBindBuiltinProgram(GPU_SHADER_3D_POINT_VARYING_SIZE_VARYING_COLOR);

    immBegin(GPU_PRIM_POINTS, uint(num));
    for (int i = 0; i < num; i++) {
      const MCFramePoint &p = points[size_t(i)];
      uchar color[4];
      blend_color_interpolate_byte(
          color, col_start, col_end, (num > 1) ? float(i) / float(num - 1) : 0.0f);
      const uchar *final_col = color;

      float point_size = 4.0f;
      if (mc_frame_data(p).is_keyframe) {
        point_size = 8.0f;
      }
      if (i == highlight_pt && is_highlight) {
        point_size = 12.0f;
      }
      if (g_mc.pins.count(p)) {
        final_col = MC_COL_RED;
        point_size = 20.0f;
      }
      if (selecting) {
        point_size = 10.0f; /* Larger pick target. */
      }

      immAttr4ubv(col, final_col);
      immAttr1f(size, point_size);
      immVertex3fv(pos, mc_point_position(p));
    }
    immEnd();
    immUnbindProgram();
    GPU_program_point_size(false);
  }
}

void MCCurve::draw_handles(const int select_id, const int first_part, const int highlight_part) const
{
  const bool selecting = (select_id != -1);
  const int num = int(handles.size());
  if (num == 0) {
    return;
  }

  if (!selecting) {
    /* Tangent lines from the keyframes to their handles. */
    GPU_blend(GPU_BLEND_ALPHA);
    GPU_depth_mask(false);

    GPUVertFormat *format = immVertexFormat();
    const uint pos = GPU_vertformat_attr_add(format, "pos", gpu::VertAttrType::SFLOAT_32_32_32);
    const uint col = GPU_vertformat_attr_add(format, "color", gpu::VertAttrType::UNORM_8_8_8_8);
    immBindBuiltinProgram(GPU_SHADER_3D_POLYLINE_SMOOTH_COLOR);

    float viewport[4];
    GPU_viewport_size_get_f(viewport);
    immUniform2fv("viewportSize", &viewport[2]);
    immUniform1f("lineWidth", 1.5f * U.pixelsize);

    immBegin(GPU_PRIM_LINES, uint(num * 2));
    for (const MCHandle &h : handles) {
      immAttr4ubv(col, MC_COL_HANDLE_LINE);
      immVertex3fv(pos, h.key_pos);
      immAttr4ubv(col, MC_COL_HANDLE_LINE);
      immVertex3fv(pos, h.pos);
    }
    immEnd();
    immUnbindProgram();

    GPU_depth_mask(true);
    GPU_blend(GPU_BLEND_NONE);
  }

  GPU_program_point_size(true);

  GPUVertFormat *format = immVertexFormat();
  const uint pos = GPU_vertformat_attr_add(format, "pos", gpu::VertAttrType::SFLOAT_32_32_32);
  const uint size = GPU_vertformat_attr_add(format, "size", gpu::VertAttrType::SFLOAT_32);
  const uint col = GPU_vertformat_attr_add(format, "color", gpu::VertAttrType::UNORM_8_8_8_8);
  immBindBuiltinProgram(GPU_SHADER_3D_POINT_VARYING_SIZE_VARYING_COLOR);

  if (!selecting) {
    immBegin(GPU_PRIM_POINTS, uint(num));
  }
  for (int i = 0; i < num; i++) {
    const int part = first_part + i;
    if (selecting) {
      if (part > 255) {
        break; /* Gizmo part ids are limited to 8 bits. */
      }
      GPU_select_load_id(select_id | part);
      immBegin(GPU_PRIM_POINTS, 1);
    }
    const bool is_hover = (part == highlight_part);
    immAttr4ubv(col, is_hover ? MC_COL_GREEN : MC_COL_HANDLE);
    immAttr1f(size, selecting ? 14.0f : (is_hover ? 14.0f : 9.0f));
    immVertex3fv(pos, handles[size_t(i)].pos);
    if (selecting) {
      immEnd();
    }
  }
  if (!selecting) {
    immEnd();
  }
  immUnbindProgram();
  GPU_program_point_size(false);
}

/** \} */

/* -------------------------------------------------------------------- */
/** \name Cache baking (gizmo group refresh)
 * \{ */

/**
 * Spatial Bezier handles of the motion path at every keyframe ("Handles" mode).
 *
 * The velocity at a key is estimated from the baked frames (one sided, second order). A cubic
 * Bezier through two keys with these velocities has its control points at `key +- v * len / 3`.
 */
static void mc_build_handles(MCCurve &curve)
{
  curve.handles.clear();
  if (curve.points.size() < 2) {
    return;
  }

  const MCFramePoint &ref = curve.points.front();
  auto pos_at = [&](const float frame) {
    MCFramePoint p = ref;
    p.frame = frame;
    return mc_point_position(p);
  };

  std::vector<float> key_frames;
  for (const MCFramePoint &p : curve.points) {
    if (mc_frame_data(p).is_keyframe) {
      key_frames.push_back(p.frame);
    }
  }

  for (size_t k = 0; k + 1 < key_frames.size(); k++) {
    const float fa = key_frames[k];
    const float fb = key_frames[k + 1];
    const float len = fb - fa;
    if (len < 2.0f) {
      continue; /* No frame strictly inside the segment that could be driven. */
    }
    const float3 pa = pos_at(fa);
    const float3 pb = pos_at(fb);

    const float3 v_out = (pos_at(fa + 1.0f) * 4.0f - pa * 3.0f - pos_at(fa + 2.0f)) * 0.5f;
    const float3 v_in = (pb * 3.0f - pos_at(fb - 1.0f) * 4.0f + pos_at(fb - 2.0f)) * 0.5f;

    MCHandle h_out;
    h_out.key_frame = fa;
    h_out.drag_frame = fa + 1.0f;
    h_out.segment_len = len;
    h_out.is_out = true;
    h_out.key_pos = pa;
    h_out.pos = pa + v_out * (len / 3.0f);
    curve.handles.push_back(h_out);

    MCHandle h_in;
    h_in.key_frame = fb;
    h_in.drag_frame = fb - 1.0f;
    h_in.segment_len = len;
    h_in.is_out = false;
    h_in.key_pos = pb;
    h_in.pos = pb - v_in * (len / 3.0f);
    curve.handles.push_back(h_in);
  }
}

static void mc_rebuild_curves(const Vector<PointerRNA> &selected)
{
  g_mc.curves.clear();
  for (const PointerRNA &sel : selected) {
    Object *ob = reinterpret_cast<Object *>(sel.owner_id);
    bPoseChannel *pchan = static_cast<bPoseChannel *>(sel.data);
    if (!ob || !pchan) {
      continue;
    }
    const auto &bone_frames = g_mc.frames[ob->id.name][pchan->name];
    if (bone_frames.empty()) {
      continue;
    }

    PointerRNA ptr = mc_pose_bone_ptr(ob, pchan);
    const bool show_head = RNA_boolean_get(&ptr, "show_head_curve");
    const bool show_tail = RNA_boolean_get(&ptr, "show_tail_curve");
    /* Connected bones share their head with the parent's tail: only draw the tail. */
    const int num_curves = mc_is_connected(ob, pchan) ? 1 : 2;

    for (int i_curve = 0; i_curve < num_curves; i_curve++) {
      const MCPointType type = (i_curve == 0) ? MCPointType::Tail : MCPointType::Head;
      if ((type == MCPointType::Tail && !show_tail) || (type == MCPointType::Head && !show_head)) {
        continue;
      }

      MCCurve curve;
      curve.ob_name = ob->id.name;
      curve.pchan_name = pchan->name;
      for (const auto &item : bone_frames) {
        MCFramePoint p;
        p.ob_name = curve.ob_name;
        p.pchan_name = curve.pchan_name;
        p.frame = item.first;
        p.type = type;
        /* Skip frames where the bone does not move (keeps the path light). */
        if (!curve.points.empty() &&
            mc_point_position(curve.points.back()) == mc_point_position(p) &&
            !mc_frame_data(p).is_keyframe)
        {
          continue;
        }
        curve.points.push_back(p);
      }
      if (g_mc.mode == int(MCMode::Handles)) {
        mc_build_handles(curve);
      }
      g_mc.curves.push_back(curve);
    }
  }
}

static void motion_curve_refresh(const bContext *C, wmGizmoGroup *gzgroup)
{
  Scene *scene = CTX_data_scene(C);
  Main *bmain = CTX_data_main(C);
  ViewLayer *view_layer = CTX_data_view_layer(C);

  /* The "range" tool property changes the baked window: detect it here. */
  int range = 1;
  int mode = int(MCMode::Tangent);
  if (bToolRef *tref = WM_toolsystem_ref_from_context(C)) {
    PointerRNA gzg_ptr;
    WM_toolsystem_ref_properties_ensure_from_gizmo_group(tref, gzgroup->type, &gzg_ptr);
    range = std::max(RNA_int_get(&gzg_ptr, "range"), 1);
    mode = RNA_enum_get(&gzg_ptr, "mode");
  }
  if (range != g_mc.last_range || mode != g_mc.mode) {
    g_mc.last_range = range;
    g_mc.mode = mode;
    g_mc.is_updated = false;
  }
  if (g_mc.is_updated) {
    return;
  }

  Vector<PointerRNA> selected;
  CTX_data_selected_pose_bones(C, &selected);

  std::set<Object *> objects;
  for (const PointerRNA &sel : selected) {
    objects.insert(reinterpret_cast<Object *>(sel.owner_id));
  }
  g_mc.frames.clear();
  if (objects.empty()) {
    g_mc.curves.clear();
    return;
  }

  const int cfra_saved = scene->r.cfra;

  for (Object *ob : objects) {
    if (!ob || !ob->pose) {
      continue;
    }
    const std::vector<float> keys = mc_collect_key_times(ob);
    if (keys.empty() || float(cfra_saved) < keys.front() || float(cfra_saved) > keys.back()) {
      continue;
    }

    /* Window of `range` keyframes on each side of the current frame. */
    const int num_keys = int(keys.size());
    int i = 0;
    while (i < num_keys && keys[size_t(i)] < float(cfra_saved)) {
      i++;
    }
    i = std::min(i, num_keys - 1);
    const int first_key = std::max(i - range, 0);
    const int last_key = (keys[size_t(i)] == float(cfra_saved)) ? std::min(i + range, num_keys - 1) :
                                                                    std::min(i + range - 1,
                                                                             num_keys - 1);
    const int start = int(keys[size_t(first_key)]);
    const int end = int(keys[size_t(last_key)]);

    /* Static per-bone data: read once instead of per frame. */
    std::map<std::string, MCBoneInfo> bone_info;
    for (bPoseChannel &pchan : ob->pose->chanbase) {
      bone_info[pchan.name] = mc_read_bone_info(ob, &pchan);
    }

    /* Scratch depsgraph containing only this object. */
    Depsgraph *depsgraph = DEG_graph_new(bmain, scene, view_layer, DAG_EVAL_VIEWPORT);
    ID *ob_id = &ob->id;
    DEG_graph_build_from_ids(depsgraph, Span<ID *>(&ob_id, 1));

    int i_key = first_key;
    for (int frame = start; frame <= end; frame++) {
      scene->r.cfra = frame;
      BKE_scene_graph_update_for_newframe(depsgraph);

      bool is_key = false;
      if (i_key < num_keys && float(frame) == keys[size_t(i_key)]) {
        is_key = true;
        i_key++;
      }

      const Object *ob_eval = DEG_get_evaluated(depsgraph, ob);
      if (!ob_eval || !ob_eval->pose) {
        continue;
      }
      for (bPoseChannel &pchan : ob->pose->chanbase) {
        g_mc.frames[ob->id.name][pchan.name][float(frame)] = mc_capture_pose_channel(
            ob_eval, &pchan, bone_info[pchan.name], is_key);
      }
    }
    DEG_graph_free(depsgraph);
  }
  scene->r.cfra = cfra_saved;

  mc_rebuild_curves(selected);
  g_mc.is_updated = true;
}

/** \} */

/* -------------------------------------------------------------------- */
/** \name Gizmo
 * \{ */

/** Index of the curve point at (or just before) `cfra`. */
static int mc_point_index_at_frame(const MCCurve &curve, const float cfra)
{
  int result = 0;
  for (int i = 0; i < int(curve.points.size()); i++) {
    if (curve.points[size_t(i)].frame == cfra) {
      return i;
    }
    if (curve.points[size_t(i)].frame > cfra) {
      return std::max(i - 1, 0);
    }
    result = i;
  }
  return result;
}

/**
 * Index of the point closest to the mouse (region space), or -1 if none is within `max_dist`
 * pixels. With `only_keyframes` the in-between frames are ignored.
 */
static int mc_point_index_nearest(const ARegion *region,
                                  const MCCurve &curve,
                                  const int mval[2],
                                  const bool only_keyframes,
                                  const float max_dist)
{
  const float2 mouse_ss = float2(float(mval[0]), float(mval[1]));
  float best = max_dist * max_dist;
  int best_i = -1;
  for (int i = 0; i < int(curve.points.size()); i++) {
    const MCFramePoint &p = curve.points[size_t(i)];
    if (only_keyframes && !mc_frame_data(p).is_keyframe) {
      continue;
    }
    float co_ss_arr[2];
    ED_view3d_project_float_global(region, mc_point_position(p), co_ss_arr, V3D_PROJ_TEST_NOP);
    const float2 co_ss = float2(co_ss_arr[0], co_ss_arr[1]);
    const float dist = math::distance_squared(co_ss, mouse_ss);
    if (dist < best) {
      best = dist;
      best_i = i;
    }
  }
  return best_i;
}

/** Point under the playhead, positioned between the surrounding stored points. */
static MCFramePoint mc_selected_point_at_frame(const MCCurve &curve, const float cfra)
{
  const int i = mc_point_index_at_frame(curve, cfra);
  MCFramePoint sel = curve.points[size_t(i)];
  if (cfra <= sel.frame) {
    return sel;
  }
  if (i < int(curve.points.size()) - 1) {
    const MCFramePoint &next = curve.points[size_t(i) + 1];
    sel.frame = (cfra >= next.frame) ? next.frame - 1.0f : cfra;
  }
  else {
    sel.frame = cfra;
  }
  return sel;
}

static void mc_gizmo_setup(wmGizmo *gz)
{
  WM_gizmo_set_flag(gz, WM_GIZMO_DRAW_MODAL | WM_GIZMO_EVENT_HANDLE_ALL, true);
}

/** Region space position where the gizmo was pressed (drag events carry the current position). */
static void mc_event_mval(const ARegion *region, const wmEvent *event, int r_mval[2])
{
  if (event->val == KM_PRESS_DRAG) {
    r_mval[0] = event->prev_press_xy[0] - region->winrct.xmin;
    r_mval[1] = event->prev_press_xy[1] - region->winrct.ymin;
  }
  else {
    r_mval[0] = event->mval[0];
    r_mval[1] = event->mval[1];
  }
}

/** Resolves a gizmo part index (>= number of curves) to its curve and handle. */
static bool mc_find_handle(const int part, MCCurve **r_curve, const MCHandle **r_handle)
{
  int index = part - int(g_mc.curves.size());
  for (MCCurve &curve : g_mc.curves) {
    if (index < int(curve.handles.size())) {
      *r_curve = &curve;
      *r_handle = &curve.handles[size_t(index)];
      return true;
    }
    index -= int(curve.handles.size());
  }
  return false;
}

/**
 * Dragging a handle moves the frame next to its keyframe: that position is
 * `key +- velocity`, and the handle sits at `key +- velocity * len / 3`, hence the 3 / len scale.
 */
static wmOperatorStatus mc_handle_invoke(bContext *C, wmGizmo *gz)
{
  MCCurve *curve = nullptr;
  const MCHandle *handle = nullptr;
  if (!mc_find_handle(gz->highlight_part, &curve, &handle)) {
    return OPERATOR_PASS_THROUGH;
  }
  Object *ob = mc_find_object(C, curve->ob_name);
  if (!ob || !ob->adt || !ob->adt->action) {
    return OPERATOR_FINISHED;
  }

  MCFramePoint pt = curve->points.front();
  pt.frame = handle->drag_frame;
  g_mc.selected = pt;

  g_solver.reset();
  g_solver.mode = 2;
  g_solver.drag_scale = 3.0f / std::max(handle->segment_len, 1.0f);
  g_solver.use_zref = true;
  g_solver.zref = handle->pos;
  g_solver.add_target(C, pt, mc_point_position(pt));
  for (const MCFramePoint &pin : g_mc.pins) {
    g_solver.add_pin(C, pin, pin.cached_pos);
  }
  g_solver.end_add();
  g_solver.solve(C);
  return OPERATOR_RUNNING_MODAL;
}

/**
 * Timing manipulation (section 3.4 of the paper): scale the X extent of the tangents of the
 * segments around the picked frame `t` by `sigma` frames, weighted by where `t` sits in the segment.
 */
static void mc_apply_timing(bContext *C, const float sigma)
{
  const float t = g_mc.timing_pt.frame;
  for (MCCurveSegment &seg : g_mc.timing_segs) {
    if (seg.key_num != 2) {
      continue;
    }
    BezTriple &b0 = seg.fcu->bezt[seg.key_idx[0]];
    BezTriple &b1 = seg.fcu->bezt[seg.key_idx[1]];
    const float t0 = b0.vec[1][0];
    const float t1 = b1.vec[1][0];
    const float len = t1 - t0;
    if (len <= 0.0f) {
      continue;
    }
    const float w = std::clamp((t - t0) / len, 0.0f, 1.0f);
    const float theta_out = b0.vec[2][0] - t0; /* theta^X of key k, outgoing. */
    const float theta_in = t1 - b1.vec[0][0];  /* theta^X of key k+1, incoming. */

    b0.h1 = b0.h2 = HD_FREE;
    b1.h1 = b1.h2 = HD_FREE;
    /* Clamped to [0, len] so the interpolation stays injective (equation 7 of the paper). */
    b0.vec[2][0] = t0 + std::clamp(theta_out + sigma * w, 0.0f, len);
    b1.vec[0][0] = t1 - std::clamp(theta_in + sigma * (1.0f - w), 0.0f, len);
  }

  Object *ob = mc_find_object(C, g_mc.timing_pt.ob_name);
  if (ob) {
    DEG_id_tag_update(&ob->id, ID_RECALC_ANIMATION);
    if (ob->adt && ob->adt->action) {
      DEG_id_tag_update(&ob->adt->action->id, ID_RECALC_ANIMATION);
    }
  }
  g_mc.is_updated = false;
  ED_region_tag_redraw(CTX_wm_region(C));
}

static wmOperatorStatus mc_gizmo_invoke(bContext *C, wmGizmo *gz, const wmEvent *event)
{
  MC_LOG("invoke: part=%d curves=%d mode=%d modifier=%d\n",
         gz->highlight_part,
         int(g_mc.curves.size()),
         g_mc.mode,
         int(event->modifier));
  Scene *scene = CTX_data_scene(C);
  if (gz->highlight_part < 0) {
    return OPERATOR_PASS_THROUGH;
  }
  if (gz->highlight_part >= int(g_mc.curves.size())) {
    return mc_handle_invoke(C, gz); /* "Handles" mode: the part is a Bezier handle. */
  }
  g_mc.timing_active = false;
  MCCurve &curve = g_mc.curves[size_t(gz->highlight_part)];
  Object *ob = mc_find_object(C, curve.ob_name);
  if (!ob || !ob->adt || !ob->adt->action) {
    g_mc.is_updated = false;
    return OPERATOR_FINISHED;
  }

  const bool use_shift = (event->modifier & KM_SHIFT) != 0;
  const bool use_ctrl = (event->modifier & KM_CTRL) != 0;
  const bool use_alt = (event->modifier & KM_ALT) != 0;

  /* Drop pins whose bone/object no longer exists. */
  for (auto it = g_mc.pins.begin(); it != g_mc.pins.end();) {
    Object *pin_ob = mc_find_object(C, it->ob_name);
    bool found = false;
    if (pin_ob && pin_ob->pose) {
      found = BKE_pose_channel_find_name(pin_ob->pose, it->pchan_name.c_str()) != nullptr;
    }
    it = found ? std::next(it) : g_mc.pins.erase(it);
  }

  const ARegion *region = CTX_wm_region(C);
  int mval[2];
  mc_event_mval(region, event, mval);
  const float pick_radius = 20.0f * U.pixelsize;

  MCFramePoint pt;
  if (use_ctrl || use_alt) {
    /* Pin (Ctrl) and jump to frame (Alt) only target keyframe dots. Timing (Shift+Alt) needs an
     * in-between dot. Clicks that are not close to a suitable dot are passed through. */
    const bool only_keyframes = !(use_shift && use_alt);
    const int i_pick = mc_point_index_nearest(region, curve, mval, only_keyframes, pick_radius);
    MC_LOG("pick: keyframes_only=%d index=%d\n", int(only_keyframes), i_pick);
    if (i_pick == -1) {
      return OPERATOR_PASS_THROUGH;
    }
    pt = curve.points[size_t(i_pick)];
  }
  else {
    /* Plain press: the dot under the cursor, or the point on the playhead if none is close. */
    const int i_hit = mc_point_index_nearest(region, curve, mval, false, pick_radius);
    pt = (i_hit != -1) ? curve.points[size_t(i_hit)] :
                         mc_selected_point_at_frame(curve, float(scene->r.cfra));
    MC_LOG("press: dot=%d frame=%g playhead=%d\n", i_hit, pt.frame, scene->r.cfra);
  }
  g_mc.selected = pt;

  if (use_shift && use_alt) {
    /* Timing: drag horizontally to scale the easing around the picked point. */
    if (mc_frame_data(pt).is_keyframe) {
      return OPERATOR_FINISHED;
    }
    g_mc.timing_segs = mc_primary_segments(C, pt);
    bool has_segment = false;
    for (const MCCurveSegment &seg : g_mc.timing_segs) {
      has_segment = has_segment || seg.key_num == 2;
    }
    if (!has_segment) {
      return OPERATOR_FINISHED;
    }
    g_mc.timing_pt = pt;
    g_mc.timing_active = true;
    return OPERATOR_RUNNING_MODAL;
  }

  if (use_shift) {
    /* Relax the points between the surrounding keyframes onto a straight path. */
    if (mc_frame_data(pt).is_keyframe) {
      return OPERATOR_FINISHED;
    }
    g_solver.reset();
    g_solver.mode = 1;
    int i_last = 0;
    int i_cur = 0;
    for (int i = 0; i < int(curve.points.size()); i++) {
      if (mc_frame_data(curve.points[size_t(i)]).is_keyframe) {
        i_last = i_cur;
        i_cur = i;
      }
      if (curve.points[size_t(i_cur)].frame > pt.frame) {
        const float3 start = mc_point_position(curve.points[size_t(i_last)]);
        const float3 end = mc_point_position(curve.points[size_t(i_cur)]);
        for (int x = i_last + 1; x < i_cur; x++) {
          const float t = float(x - i_last) / float(i_cur - i_last);
          g_solver.add_target(C, curve.points[size_t(x)], math::interpolate(start, end, t));
        }
        break;
      }
    }
    if (g_solver.targets.empty()) {
      return OPERATOR_FINISHED;
    }
    for (const MCFramePoint &pin : g_mc.pins) {
      g_solver.add_pin(C, pin, pin.cached_pos);
    }
    g_solver.end_add();
    return OPERATOR_RUNNING_MODAL;
  }

  if (use_ctrl) {
    MC_LOG("ctrl: toggle pin at frame %g\n", pt.frame);
    if (g_mc.pins.count(pt)) {
      g_mc.pins.erase(pt);
    }
    else {
      pt.cached_pos = mc_point_position(pt);
      g_mc.pins.insert(pt);
    }
    g_mc.selected = pt;
    return OPERATOR_RUNNING_MODAL;
  }

  if (use_alt) {
    MC_LOG("alt: jump to frame %g\n", pt.frame);
    /* Jump to the frame of the picked point. */
    if (scene->r.flag & SCER_SHOW_SUBFRAME) {
      scene->r.cfra = int(pt.frame);
      scene->r.subframe = pt.frame - float(int(pt.frame));
    }
    else {
      scene->r.cfra = round_fl_to_int(pt.frame);
      scene->r.subframe = 0.0f;
    }
    scene->r.cfra = std::max(scene->r.cfra, int(MINAFRAME));
    DEG_id_tag_update(&scene->id, ID_RECALC_FRAME_CHANGE);
    WM_event_add_notifier(C, NC_SCENE | ND_FRAME, scene);
    return OPERATOR_FINISHED;
  }

  /* Plain drag ("Tangent" mode): any in-between dot, or a keyframe dot on the playhead. */
  const bool is_editable_dot = !mc_frame_data(pt).is_keyframe || pt.frame == float(scene->r.cfra);
  if (g_mc.mode == int(MCMode::Tangent) && is_editable_dot) {
    g_solver.reset();
    g_solver.mode = 2;
    g_solver.add_target(C, pt, mc_point_position(pt));
    for (const MCFramePoint &pin : g_mc.pins) {
      g_solver.add_pin(C, pin, pin.cached_pos);
    }
    g_solver.end_add();
    if (g_solver.segs.empty()) {
      MC_LOG("drag: no animation curves drive this point\n");
      BKE_report(CTX_wm_reports(C),
                 RPT_WARNING,
                 "Motion Curve: no Euler rotation or location curves drive this point");
      return OPERATOR_FINISHED;
    }
    g_solver.solve(C);
    return OPERATOR_RUNNING_MODAL;
  }
  return OPERATOR_FINISHED;
}

static wmOperatorStatus mc_gizmo_modal(bContext *C,
                                       wmGizmo *gz,
                                       const wmEvent *event,
                                       eWM_GizmoFlagTweak /*tweak_flag*/)
{
  if (g_mc.timing_active) {
    /* 0.05 frames of tangent extent per pixel. */
    const float sigma = float(event->xy[0] - event->prev_xy[0]) * 0.05f;
    if (sigma != 0.0f) {
      mc_apply_timing(C, sigma);
    }
    return OPERATOR_RUNNING_MODAL;
  }

  const bool is_curve_part = gz->highlight_part >= 0 &&
                             gz->highlight_part < int(g_mc.curves.size());
  if ((event->modifier & KM_CTRL) && is_curve_part) {
    /* Pin / unpin the whole curve, following the state of the picked point. */
    const MCCurve &curve = g_mc.curves[size_t(gz->highlight_part)];
    if (g_mc.pins.count(g_mc.selected)) {
      for (MCFramePoint p : curve.points) {
        p.cached_pos = mc_point_position(p);
        g_mc.pins.insert(p);
      }
    }
    else {
      for (const MCFramePoint &p : curve.points) {
        g_mc.pins.erase(p);
      }
    }
    return OPERATOR_FINISHED;
  }

  if (g_solver.targets.empty()) {
    return OPERATOR_FINISHED;
  }
  if (g_solver.mode == 2) {
    g_solver.update_target_interactive(C, event);
  }
  g_solver.solve(C);
  return OPERATOR_RUNNING_MODAL;
}

static void mc_gizmo_exit(bContext *C, wmGizmo * /*gz*/, const bool cancel)
{
  g_mc.timing_active = false;
  g_mc.timing_segs.clear();
  if (!cancel) {
    ED_undo_push(C, "Edit Motion Curve");
  }
}

static void mc_gizmo_draw(const bContext *C, wmGizmo *gz)
{
  const Scene *scene = CTX_data_scene(C);
  const bool is_gizmo_highlight = (gz->state & WM_GIZMO_STATE_HIGHLIGHT) != 0;
  const int highlight_part = is_gizmo_highlight ? gz->highlight_part : -1;
  int first_handle_part = int(g_mc.curves.size());

  for (int i = 0; i < int(g_mc.curves.size()); i++) {
    MCCurve &curve = g_mc.curves[size_t(i)];
    curve.is_highlight = (highlight_part == i);
    if (curve.is_highlight) {
      curve.highlight_pt = mc_point_index_at_frame(curve, float(scene->r.cfra));
    }
    curve.draw(-1);
    curve.draw_handles(-1, first_handle_part, highlight_part);
    first_handle_part += int(curve.handles.size());
  }
}

static void mc_gizmo_draw_select(const bContext *C, wmGizmo *gz, const int select_id)
{
  if (gz->state & WM_GIZMO_STATE_HIGHLIGHT) {
    ED_region_tag_redraw_editor_overlays(CTX_wm_region(C));
  }
  int first_handle_part = int(g_mc.curves.size());
  for (int i = 0; i < int(g_mc.curves.size()); i++) {
    g_mc.curves[size_t(i)].draw(select_id | i);
  }
  for (const MCCurve &curve : g_mc.curves) {
    curve.draw_handles(select_id, first_handle_part, -1);
    first_handle_part += int(curve.handles.size());
  }
}

void POSE_GT_motion_curve_item(wmGizmoType *gzt)
{
  gzt->idname = "POSE_GT_motion_curve_item";
  gzt->setup = mc_gizmo_setup;
  gzt->draw = mc_gizmo_draw;
  gzt->draw_select = mc_gizmo_draw_select;
  gzt->invoke = mc_gizmo_invoke;
  gzt->modal = mc_gizmo_modal;
  gzt->exit = mc_gizmo_exit;
  gzt->struct_size = sizeof(wmGizmo);
}

/** \} */

/* -------------------------------------------------------------------- */
/** \name Gizmo group
 * \{ */

static void gzgroup_setup(const bContext * /*C*/, wmGizmoGroup *gzgroup)
{
  WM_gizmo_new("POSE_GT_motion_curve_item", gzgroup, nullptr);
}

static void gzgroup_message_subscribe(const bContext *C, wmGizmoGroup *gzgroup, wmMsgBus *mbus)
{
  ARegion *region = CTX_wm_region(C);

  wmMsgSubscribeValue msg_sub_value = {};
  msg_sub_value.owner = region;
  msg_sub_value.user_data = gzgroup->parent_gzmap;
  msg_sub_value.notify = WM_gizmo_do_msg_notify_tag_refresh;

  /* Tool properties (range). */
  if (bToolRef *tref = WM_toolsystem_ref_from_context(C)) {
    PointerRNA gzg_ptr;
    WM_toolsystem_ref_properties_ensure_from_gizmo_group(tref, gzgroup->type, &gzg_ptr);
    WM_msg_subscribe_rna(mbus, &gzg_ptr, nullptr, &msg_sub_value, __func__);
  }

  /* Any PoseBone property (selection, transforms, motion curve toggles). */
  PointerRNA bone_ptr;
  bone_ptr.owner_id = nullptr;
  bone_ptr.type = RNA_PoseBone;
  bone_ptr.data = nullptr;
  wmMsgParams_RNA params = {};
  params.ptr = bone_ptr;
  params.prop = nullptr;
  WM_msg_subscribe_rna_params(mbus, &params, &msg_sub_value, __func__);
}

static void gzgroup_draw_prepare(const bContext * /*C*/, wmGizmoGroup * /*gzgroup*/) {}

void POSE_GGT_motion_curve(wmGizmoGroupType *gzgt)
{
  gzgt->name = "Motion Curve Widgets";
  gzgt->idname = "POSE_GGT_motion_curve";

  gzgt->flag |= WM_GIZMOGROUPTYPE_DRAW_MODAL_ALL | WM_GIZMOGROUPTYPE_3D | WM_GIZMOGROUPTYPE_SCALE;

  gzgt->gzmap_params.spaceid = SPACE_VIEW3D;
  gzgt->gzmap_params.regionid = RGN_TYPE_WINDOW;

  gzgt->poll = ED_gizmo_poll_or_unlink_delayed_from_tool;
  /* Press based tweak (any modifier): Shift/Ctrl/Alt + click must reach invoke() without a drag. */
  /* Press based tweak: Ctrl/Alt/Shift + click must reach invoke() without a drag.
   * (`..._maybe_drag` only fires on click-drag, plain clicks would never arrive.) */
  gzgt->setup_keymap = WM_gizmogroup_setup_keymap_generic;
  gzgt->setup = gzgroup_setup;
  gzgt->refresh = motion_curve_refresh;
  gzgt->draw_prepare = gzgroup_draw_prepare;
  gzgt->message_subscribe = gzgroup_message_subscribe;

  PropertyRNA *prop = RNA_def_property(gzgt->srna, "range", PROP_INT, PROP_UNSIGNED);
  RNA_def_property_ui_range(prop, 1, 10, 1, 0);
  RNA_def_property_int_default(prop, 1);
  RNA_def_property_ui_text(
      prop, "Motion Curve Range", "Range of keyframes in both directions to gather anim data");
  RNA_def_property_clear_flag(prop, PROP_ANIMATABLE);

  static const EnumPropertyItem mode_items[] = {
      {int(MCMode::Tangent),
       "TANGENT",
       0,
       "Tangent",
       "Drag points of the motion curve, the solver edits the animation curve tangents"},
      {int(MCMode::Handles),
       "HANDLES",
       0,
       "Handles",
       "Edit the motion path with Bezier handles at every keyframe"},
      {0, nullptr, 0, nullptr, nullptr},
  };
  prop = RNA_def_property(gzgt->srna, "mode", PROP_ENUM, PROP_NONE);
  RNA_def_property_enum_items(prop, mode_items);
  RNA_def_property_enum_default(prop, int(MCMode::Tangent));
  RNA_def_property_ui_text(prop, "Mode", "How the motion curve is edited");
  RNA_def_property_clear_flag(prop, PROP_ANIMATABLE);
}

/** \} */

/* -------------------------------------------------------------------- */
/** \name Registration
 * \{ */

static void frame_changed_cb(Main * /*bmain*/, PointerRNA ** /*pointers*/, int /*num*/, void * /*arg*/)
{
  g_mc.is_updated = false;
}

static bCallbackFuncStore frame_counter = {nullptr, nullptr, frame_changed_cb, nullptr, 0};

static wmOperatorStatus motion_curve_exec(bContext * /*C*/, wmOperator * /*op*/)
{
  return OPERATOR_FINISHED;
}

/**
 * Not a real operator: called once at startup (see armature_ops.cc) to define the PoseBone
 * properties and register the cache invalidation callbacks. The gizmo group/type themselves are
 * registered in space_view3d.cc.
 */
void POSE_OT_motion_curve(wmOperatorType *ot)
{
  ot->name = "Motion Curve register";
  ot->idname = "POSE_OT_motion_curve";
  ot->description = "Motion curve of the armature";
  ot->exec = motion_curve_exec;
  ot->flag = OPTYPE_INTERNAL;

  BKE_callback_add(&frame_counter, BKE_CB_EVT_DEPSGRAPH_UPDATE_POST);
  BKE_callback_add(&frame_counter, BKE_CB_EVT_UNDO_POST);
  BKE_callback_add(&frame_counter, BKE_CB_EVT_FRAME_CHANGE_POST);

  StructRNA *srna = RNA_struct_find("PoseBone");
  PropertyRNA *prop;

  auto def_bool = [&](const char *identifier, const char *ui_name, const bool default_value) {
    prop = RNA_def_property(srna, identifier, PROP_BOOLEAN, PROP_NONE);
    RNA_def_property_ui_text(prop, ui_name, "");
    RNA_def_property_boolean_default(prop, default_value);
    RNA_def_property_clear_flag(prop, PROP_ANIMATABLE);
  };
  def_bool("show_head_curve", "Display curve for head", true);
  def_bool("show_tail_curve", "Display curve for tail", true);
  def_bool("use_limit_rot_x", "Rot X Limit", false);
  def_bool("use_limit_rot_y", "Rot Y Limit", false);
  def_bool("use_limit_rot_z", "Rot Z Limit", false);
  def_bool("use_limit_pos_x", "Pos X Limit", false);
  def_bool("use_limit_pos_y", "Pos Y Limit", false);
  def_bool("use_limit_pos_z", "Pos Z Limit", false);

  prop = RNA_def_property(srna, "ik_chain_length", PROP_INT, PROP_UNSIGNED);
  RNA_def_property_ui_range(prop, 0, 5, 1, 0);
  RNA_def_property_int_default(prop, 0);
  RNA_def_property_ui_text(prop, "IK chain length", "Limit the number of bones involved");
  RNA_def_property_clear_flag(prop, PROP_ANIMATABLE);
}

/** \} */

}  // namespace blender