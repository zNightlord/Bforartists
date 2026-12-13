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

namespace blender {

/* -------------------------------------------------------------------- */
/** \name Dense solver (Eigen Core/Dense, same dependency QuadriFlow uses)
 *
 * The problem is small and dense (3 x N Jacobians, N is typically 4..40), so plain
 * `Eigen::MatrixXd` + LDLT is the right tool. Everything else in this file stays in BLI
 * `float3` / `float3x3`.
 * \{ */

static Eigen::Vector3d to_eigen(const float3 &v)
{
  return Eigen::Vector3d(double(v.x), double(v.y), double(v.z));
}

/**
 * Minimise 0.5 x^T Q x + c^T x
 * subject to |dP[i] - Jc[i] x|^2 <= eps   (one log-barrier Newton step, like the original).
 * Returns false (x is reset) if the pin constraints cannot be satisfied.
 */
static bool solve_qp(const Eigen::MatrixXd &Q,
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

enum class PointType : uint8_t { Head, Tail };
enum class CurveKind : uint8_t { Location, RotationEuler };

/** One baked frame of one pose bone (world space). */
struct FrameData {
  bool is_keyframe = false;
  float3 head = float3(0.0f);
  float3 tail = float3(0.0f);
  /** Columns are the Euler gimbal axes. */
  float3x3 gimbal = float3x3::identity();
  /** Columns are the bone local axes (location FCurve directions). */
  float3x3 local = float3x3::identity();
};

struct FramePoint {
  std::string ob_name;
  std::string pchan_name;
  float frame = 0.0f;
  PointType type = PointType::Tail;
  float3 cached_pos = float3(0.0f);

  bool operator==(const FramePoint &o) const
  {
    return ob_name == o.ob_name && pchan_name == o.pchan_name && frame == o.frame &&
           type == o.type;
  }
  bool operator<(const FramePoint &o) const
  {
    return std::tie(ob_name, pchan_name, frame, type) <
           std::tie(o.ob_name, o.pchan_name, o.frame, o.type);
  }
};

/** Part of an FCurve that controls the pose at a given frame: 1 key, or the 2 keys around it. */
struct CurveSegment {
  std::string ob_name;
  std::string pchan_name;
  FCurve *fcu = nullptr;
  CurveKind kind = CurveKind::Location;
  int key_num = 0;
  int key_idx[2] = {-1, -1};

  bool operator==(const CurveSegment &o) const
  {
    return ob_name == o.ob_name && pchan_name == o.pchan_name && fcu == o.fcu &&
           key_idx[0] == o.key_idx[0] && key_num == o.key_num;
  }
  bool operator<(const CurveSegment &o) const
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
using SegVec = std::vector<CurveSegment>;

struct MotionCurve {
  std::string ob_name;
  std::string pchan_name;
  bool is_highlight = false;
  int highlight_pt = 0;
  std::vector<FramePoint> points;

  void draw(int select_id) const;
};

struct Globals {
  bool is_updated = false;
  int last_range = -1;
  std::map<std::string, std::map<std::string, std::map<float, FrameData>>> frames;
  std::vector<MotionCurve> curves;
  std::set<FramePoint> pins;
  FramePoint selected;
};
static Globals G;

static const FrameData &frame_data(const std::string &ob,
                                   const std::string &pchan,
                                   const float frame)
{
  static const FrameData empty;
  const auto it_ob = G.frames.find(ob);
  if (it_ob == G.frames.end()) {
    return empty;
  }
  const auto it_pc = it_ob->second.find(pchan);
  if (it_pc == it_ob->second.end()) {
    return empty;
  }
  const auto it_fr = it_pc->second.find(frame);
  return (it_fr == it_pc->second.end()) ? empty : it_fr->second;
}

static const FrameData &frame_data(const FramePoint &p)
{
  return frame_data(p.ob_name, p.pchan_name, p.frame);
}

static float3 point_position(const FramePoint &p)
{
  const FrameData &fd = frame_data(p);
  return (p.type == PointType::Head) ? fd.head : fd.tail;
}

/** \} */

/* -------------------------------------------------------------------- */
/** \name Helpers
 * \{ */

static PointerRNA pose_bone_ptr(Object *ob, bPoseChannel *pchan)
{
  PointerRNA ptr;
  ptr.owner_id = &ob->id;
  ptr.type = RNA_PoseBone;
  ptr.data = pchan;
  return ptr;
}

static Object *find_object(const bContext *C, const std::string &id_name)
{
  /* `id_name` is ID::name, including the 2 character type prefix. */
  Main *bmain = CTX_data_main(C);
  return reinterpret_cast<Object *>(
      BKE_libblock_find_name(bmain, ID_OB, id_name.c_str() + 2));
}

static bool is_euler(const bPoseChannel *pchan)
{
  return pchan->rotmode >= ROT_MODE_XYZ && pchan->rotmode <= ROT_MODE_ZYX;
}

/** Static per-bone data, read through RNA so we do not depend on bPoseChannel::bone. */
struct BoneInfo {
  bool valid = false;
  bool connected = false;
  /** Bone rest orientation relative to the parent (Bone.matrix). */
  float3x3 bone_mat = float3x3::identity();
};

static BoneInfo read_bone_info(Object *ob, bPoseChannel *pchan)
{
  BoneInfo info;
  PointerRNA ptr = pose_bone_ptr(ob, pchan);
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

static bool is_connected(Object *ob, bPoseChannel *pchan)
{
  return read_bone_info(ob, pchan).connected;
}

static float3x3 normalized_axes(float3x3 m)
{
  for (int i = 0; i < 3; i++) {
    m[i] = math::normalize(m[i]);
  }
  return m;
}

/** Rotation of `angle` radians about a coordinate axis (0 = X, 1 = Y, 2 = Z). */
static float3x3 axis_rotation(const int axis, const float angle)
{
  float3 axis_vec(0.0f);
  axis_vec[axis] = 1.0f;
  return math::from_rotation<float3x3>(math::AxisAngle(axis_vec, math::AngleRadian(angle)));
}

/**
 * Euler gimbal axes: column `i` is the rotation axis of `eul[i]` in the frame the Euler rotation
 * is applied in. Same result as the old eulO_to_gimbal_axis().
 */
static float3x3 euler_gimbal_axes(const float eul[3], const short rotmode)
{
  /* Axis application order, indexed by rotmode (ROT_MODE_XYZ == 1 ... ROT_MODE_ZYX == 6). */
  static const int order[7][3] = {
      {0, 1, 2}, {0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
  const int *p = order[std::clamp(int(rotmode), 1, 6)];

  float3 e0(0.0f), e1(0.0f), e2(0.0f);
  e0[p[0]] = 1.0f;
  e1[p[1]] = 1.0f;
  e2[p[2]] = 1.0f;

  const float3x3 r1 = axis_rotation(p[1], eul[p[1]]);
  const float3x3 r2 = axis_rotation(p[2], eul[p[2]]);

  float3x3 g = float3x3::identity();
  g[p[0]] = r2 * (r1 * e0); /* first axis: local */
  g[p[1]] = r2 * e1;        /* second axis: local minus the first rotation */
  g[p[2]] = e2;             /* last axis: parent */
  return g;
}

static FrameData capture_pose_channel(const Object *ob_eval,
                                      const bPoseChannel *pchan,
                                      const BoneInfo &info,
                                      const bool is_keyframe)
{
  FrameData fd;
  fd.is_keyframe = is_keyframe;

  const bPoseChannel *pe = BKE_pose_channel_find_name(ob_eval->pose, pchan->name);
  if (!pe || !info.valid) {
    return fd;
  }

  const float4x4 &obmat = ob_eval->object_to_world();
  const float3x3 ob_rot = normalized_axes(float3x3(obmat));

  fd.head = math::transform_point(obmat, float3(pe->pose_head));
  fd.tail = math::transform_point(obmat, float3(pe->pose_tail));

  /* Frame the Euler rotation / location channels are expressed in: parent pose * bone rest. */
  float3x3 local = info.bone_mat;
  if (pe->parent) {
    local = float3x3(float4x4(pe->parent->pose_mat)) * local;
  }
  const float3x3 gimbal_local = is_euler(pe) ? euler_gimbal_axes(pe->eul, pe->rotmode) :
                                               float3x3::identity();
  const float3x3 gimbal = local * gimbal_local;

  fd.gimbal = normalized_axes(ob_rot * normalized_axes(gimbal));
  fd.local = normalized_axes(ob_rot * normalized_axes(local));
  return fd;
}

/**
 * All F-Curves of the object's assigned action.
 * If this does not compile in your tree, grep `fcurves_all|fcurves_for` in
 * source/blender/animrig/ANIM_action*.hh and change only this function.
 */
static Vector<FCurve *> object_fcurves(Object *ob)
{
  Vector<FCurve *> result;
  if (ob->adt && ob->adt->action) {
    result.extend(animrig::legacy::fcurves_all(ob->adt->action));
  }
  return result;
}

static std::vector<float> collect_key_times(Object *ob)
{
  std::vector<float> times;
  for (FCurve *fcu : object_fcurves(ob)) {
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
static double curve_derivative(CurveSegment &seg, const int key, const int xy, const float frame)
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

static void find_segments(
    SegVec &segs, const CurveKind kind, Object *ob, bPoseChannel *pchan, const float frame)
{
  if (!ob->adt) {
    return;
  }

  PointerRNA ptr = pose_bone_ptr(ob, pchan);
  const bool limit_rot[3] = {RNA_boolean_get(&ptr, "use_limit_rot_x"),
                             RNA_boolean_get(&ptr, "use_limit_rot_y"),
                             RNA_boolean_get(&ptr, "use_limit_rot_z")};
  const bool limit_pos[3] = {RNA_boolean_get(&ptr, "use_limit_pos_x"),
                             RNA_boolean_get(&ptr, "use_limit_pos_y"),
                             RNA_boolean_get(&ptr, "use_limit_pos_z")};
  const bool *limit = (kind == CurveKind::Location) ? limit_pos : limit_rot;

  const std::string path = std::string("pose.bones[\"") + pchan->name + "\"]." +
                           ((kind == CurveKind::Location) ? "location" : "rotation_euler");

  for (FCurve *fcu : object_fcurves(ob)) {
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
        CurveSegment seg;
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
          CurveSegment seg;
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
static SegVec all_segments(const bContext *C, const FramePoint &pt)
{
  SegVec segs;
  Object *ob = find_object(C, pt.ob_name);
  if (!ob || !ob->pose) {
    return segs;
  }
  bPoseChannel *pchan = BKE_pose_channel_find_name(ob->pose, pt.pchan_name.c_str());
  if (!pchan) {
    return segs;
  }

  if (pt.type == PointType::Tail && is_euler(pchan)) {
    find_segments(segs, CurveKind::RotationEuler, ob, pchan, pt.frame);
  }
  if (!is_connected(ob, pchan)) {
    find_segments(segs, CurveKind::Location, ob, pchan, pt.frame);
  }
  for (bPoseChannel *cp = pchan->parent; cp; cp = cp->parent) {
    if (is_euler(cp)) {
      find_segments(segs, CurveKind::RotationEuler, ob, cp, pt.frame);
    }
    if (!is_connected(ob, cp)) {
      find_segments(segs, CurveKind::Location, ob, cp, pt.frame);
    }
  }
  std::sort(segs.begin(), segs.end());
  return segs;
}

/** Segments the user is actually "grabbing" (limited by the IK chain length setting). */
static SegVec primary_segments(const bContext *C, const FramePoint &pt)
{
  SegVec segs;
  Object *ob = find_object(C, pt.ob_name);
  if (!ob || !ob->pose) {
    return segs;
  }
  bPoseChannel *pchan = BKE_pose_channel_find_name(ob->pose, pt.pchan_name.c_str());
  if (!pchan) {
    return segs;
  }
  PointerRNA ptr = pose_bone_ptr(ob, pchan);
  const int depth_limit = RNA_int_get(&ptr, "ik_chain_length");

  if (pt.type == PointType::Head) {
    if (!is_connected(ob, pchan)) {
      find_segments(segs, CurveKind::Location, ob, pchan, pt.frame);
    }
  }
  else {
    int depth = 0;
    for (bPoseChannel *cp = pchan; cp; cp = cp->parent) {
      if (is_euler(cp)) {
        find_segments(segs, CurveKind::RotationEuler, ob, cp, pt.frame);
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

static SegVec seg_union(const SegVec &a, const SegVec &b)
{
  SegVec r;
  std::set_union(a.begin(), a.end(), b.begin(), b.end(), std::back_inserter(r));
  return r;
}
static SegVec seg_difference(const SegVec &a, const SegVec &b)
{
  SegVec r;
  std::set_difference(a.begin(), a.end(), b.begin(), b.end(), std::back_inserter(r));
  return r;
}
static SegVec seg_intersection(const SegVec &a, const SegVec &b)
{
  SegVec r;
  std::set_intersection(a.begin(), a.end(), b.begin(), b.end(), std::back_inserter(r));
  return r;
}

/** \} */

/* -------------------------------------------------------------------- */
/** \name Solver
 * \{ */

struct Target {
  FramePoint pt;
  float3 target = float3(0.0f);
  SegVec all_segs;
  SegVec pri_segs;
  SegVec igr_segs;

  Target(const bContext *C, const FramePoint &point, const float3 &target_pos)
      : pt(point), target(target_pos)
  {
    all_segs = all_segments(C, pt);
    pri_segs = primary_segments(C, pt);
    igr_segs = seg_difference(all_segs, pri_segs);
  }
};

struct Solver {
  /** 1: relax points between two keyframes, 2: drag one point. */
  int mode = 0;
  std::vector<Target> targets;
  std::vector<Target> pins;
  std::vector<Target> active_pins;
  SegVec segs;

  void reset()
  {
    mode = 0;
    targets.clear();
    pins.clear();
    active_pins.clear();
    segs.clear();
  }

  void add_target(const bContext *C, const FramePoint &pt, const float3 &target)
  {
    targets.emplace_back(C, pt, target);
  }
  void add_pin(const bContext *C, const FramePoint &pt, const float3 &target)
  {
    pins.emplace_back(C, pt, target);
  }

  void end_add();
  void update_target_interactive(const bContext *C, const wmEvent *event);
  void solve(bContext *C);
};
static Solver g_solver;

void Solver::end_add()
{
  SegVec all;
  SegVec ignored;
  for (const Target &tar : targets) {
    all = seg_union(all, tar.all_segs);
    ignored = seg_union(ignored, tar.igr_segs);
  }

  /* Pins that sit in the parents of the dragged chain are pure constraints: ignore. */
  std::vector<bool> pin_disabled(pins.size(), false);
  for (size_t i = 0; i < pins.size(); i++) {
    const SegVec &pin_all = pins[i].all_segs;
    if (std::includes(all.begin(), all.end(), pin_all.begin(), pin_all.end()) &&
        all.size() > pin_all.size())
    {
      ignored = seg_union(ignored, pin_all);
      pin_disabled[i] = true;
    }
  }

  SegVec total_primary;
  for (Target &tar : targets) {
    tar.pri_segs = seg_difference(tar.pri_segs, ignored);
    total_primary = seg_union(total_primary, tar.pri_segs);
  }
  segs = total_primary;

  /* Pins in children/siblings: keep them only if they share curves with the targets. */
  for (size_t i = 0; i < pins.size(); i++) {
    if (pin_disabled[i]) {
      continue;
    }
    const SegVec reduced = seg_difference(pins[i].all_segs, ignored);
    if (seg_intersection(all, reduced).empty()) {
      pin_disabled[i] = true;
      continue;
    }
    /* "Rigid": rotations always, location only if the user is moving a head. */
    SegVec rigid;
    for (const CurveSegment &seg : reduced) {
      if (seg.kind == CurveKind::RotationEuler) {
        rigid.push_back(seg);
      }
      else if (targets[0].pt.type == PointType::Head &&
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
  for (const Target &pin : active_pins) {
    segs = seg_union(segs, pin.pri_segs);
  }
}

void Solver::update_target_interactive(const bContext *C, const wmEvent *event)
{
  const ARegion *region = CTX_wm_region(C);
  const float3 ref_pos = point_position(targets[0].pt);
  const float zfac = ED_view3d_calc_zfac(static_cast<const RegionView3D *>(region->regiondata),
                                         ref_pos);
  const float mval_delta[2] = {float(event->xy[0] - event->prev_xy[0]),
                               float(event->xy[1] - event->prev_xy[1])};
  float3 delta(0.0f);
  ED_view3d_win_to_delta(region, mval_delta, zfac, delta);
  targets[0].target = ref_pos + delta;
}

void Solver::solve(bContext *C)
{
  if (segs.empty()) {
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
    CurveSegment &seg = segs[i_s];
    const int o = offset[i_s];
    if (seg.key_num == 1) {
      J.col(o) = dir;
      return;
    }
    J.col(o + 0) = dir * curve_derivative(seg, 0, 0, frame);
    J.col(o + 1) = dir * curve_derivative(seg, 0, 1, frame);
    J.col(o + 2) = dir * curve_derivative(seg, 1, 0, frame);
    J.col(o + 3) = dir * curve_derivative(seg, 1, 1, frame);
  };

  /* Target Jacobians (3 x N each). */
  std::vector<Eigen::Matrix3Xd> J(targets.size(), Eigen::Matrix3Xd::Zero(3, N));
  for (size_t t = 0; t < targets.size(); t++) {
    const Target &tar = targets[t];
    const float3 tar_pos = point_position(tar.pt);
    size_t i_ts = 0;
    for (size_t i_s = 0; i_s < segs.size() && i_ts < tar.pri_segs.size(); i_s++) {
      if (!(tar.pri_segs[i_ts] == segs[i_s])) {
        continue;
      }
      i_ts++;
      const CurveSegment &seg = segs[i_s];
      const FrameData &fd = frame_data(seg.ob_name, seg.pchan_name, tar.pt.frame);
      const int axis = seg.fcu->array_index;

      Eigen::Vector3d dir = Eigen::Vector3d::Zero();
      if (seg.kind == CurveKind::RotationEuler) {
        /* Tail control only applies to chain rotation. */
        if (tar.pt.type == PointType::Tail) {
          dir = to_eigen(math::cross(fd.gimbal[axis], tar_pos - fd.head));
        }
      }
      else if (tar.pt.type == PointType::Head && seg.pchan_name == tar.pt.pchan_name) {
        /* Head control only applies to the selected bone's own location. */
        dir = to_eigen(fd.local[axis]);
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
    float3 ds = targets[t].target - point_position(targets[t].pt);
    if (mode == 1 && math::length(ds) > 0.01f) {
      ds = math::normalize(ds) * 0.01f;
    }
    c += -2.0 * w1 * (J[t].transpose() * to_eigen(ds));
  }

  /* Pin constraints: |pin.target - (pos + Jc x)|^2 <= eps. */
  std::vector<Eigen::Matrix3Xd> Jc;
  std::vector<Eigen::Vector3d> dP;
  for (const Target &pin : active_pins) {
    const float3 cur = point_position(pin.pt);
    dP.push_back(to_eigen(pin.target - cur));

    Eigen::Matrix3Xd jc = Eigen::Matrix3Xd::Zero(3, N);
    size_t i_ps = 0;
    for (size_t i_s = 0; i_s < segs.size() && i_ps < pin.pri_segs.size(); i_s++) {
      if (!(pin.pri_segs[i_ps] == segs[i_s])) {
        continue;
      }
      i_ps++;
      const CurveSegment &seg = segs[i_s];
      const FrameData &fd = frame_data(seg.ob_name, seg.pchan_name, pin.pt.frame);
      const int axis = seg.fcu->array_index;

      Eigen::Vector3d dir = Eigen::Vector3d::Zero();
      if (seg.kind == CurveKind::RotationEuler) {
        dir = to_eigen(math::cross(fd.gimbal[axis], pin.target - fd.head));
      }
      else {
        dir = to_eigen(fd.local[axis]);
      }
      set_columns(jc, i_s, dir, pin.pt.frame);
    }
    Jc.push_back(jc);
  }

  Eigen::VectorXd x = Eigen::VectorXd::Zero(N);
  solve_qp(Q, c, Jc, dP, x);

  for (size_t i_s = 0; i_s < segs.size(); i_s++) {
    CurveSegment &seg = segs[i_s];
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

  Object *ob = find_object(C, targets[0].pt.ob_name);
  if (ob) {
    DEG_id_tag_update(&ob->id, ID_RECALC_ANIMATION);
    if (ob->adt && ob->adt->action) {
      DEG_id_tag_update(&ob->adt->action->id, ID_RECALC_ANIMATION);
    }
  }
  G.is_updated = false;
  ED_region_tag_redraw(CTX_wm_region(C));
}

/** \} */

/* -------------------------------------------------------------------- */
/** \name Drawing
 * \{ */

static const uchar COL_RED[4] = {255, 0, 0, 255};
static const uchar COL_GREEN[4] = {0, 255, 0, 255};
static const uchar COL_BLUE[4] = {0, 0, 255, 255};
static const uchar COL_YELLOW[4] = {255, 255, 0, 255};
static const uchar COL_PURPLE[4] = {255, 0, 255, 255};

void MotionCurve::draw(const int select_id) const
{
  const bool selecting = (select_id != -1);
  if (selecting) {
    GPU_select_load_id(select_id);
  }

  const uchar *col_start = is_highlight ? COL_GREEN : COL_YELLOW;
  const uchar *col_end = is_highlight ? COL_BLUE : COL_PURPLE;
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
      immVertex3fv(pos, point_position(points[size_t(i)]));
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
      const FramePoint &p = points[size_t(i)];
      uchar color[4];
      blend_color_interpolate_byte(
          color, col_start, col_end, (num > 1) ? float(i) / float(num - 1) : 0.0f);
      const uchar *final_col = color;

      float point_size = 4.0f;
      if (frame_data(p).is_keyframe) {
        point_size = 8.0f;
      }
      if (i == highlight_pt && is_highlight) {
        point_size = 12.0f;
      }
      if (G.pins.count(p)) {
        final_col = COL_RED;
        point_size = 20.0f;
      }
      if (selecting) {
        point_size = 10.0f;
      }

      immAttr4ubv(col, final_col);
      immAttr1f(size, point_size);
      immVertex3fv(pos, point_position(p));
    }
    immEnd();
    immUnbindProgram();
    GPU_program_point_size(false);
  }
}

/** \} */

/* -------------------------------------------------------------------- */
/** \name Cache baking (gizmo group refresh)
 * \{ */

static void rebuild_curves(const Vector<PointerRNA> &selected)
{
  G.curves.clear();
  for (const PointerRNA &sel : selected) {
    Object *ob = reinterpret_cast<Object *>(sel.owner_id);
    bPoseChannel *pchan = static_cast<bPoseChannel *>(sel.data);
    if (!ob || !pchan) {
      continue;
    }
    const auto &bone_frames = G.frames[ob->id.name][pchan->name];
    if (bone_frames.empty()) {
      continue;
    }

    PointerRNA ptr = pose_bone_ptr(ob, pchan);
    const bool show_head = RNA_boolean_get(&ptr, "show_head_curve");
    const bool show_tail = RNA_boolean_get(&ptr, "show_tail_curve");
    /* Connected bones share their head with the parent's tail: only draw the tail. */
    const int num_curves = is_connected(ob, pchan) ? 1 : 2;

    for (int i_curve = 0; i_curve < num_curves; i_curve++) {
      const PointType type = (i_curve == 0) ? PointType::Tail : PointType::Head;
      if ((type == PointType::Tail && !show_tail) || (type == PointType::Head && !show_head)) {
        continue;
      }

      MotionCurve curve;
      curve.ob_name = ob->id.name;
      curve.pchan_name = pchan->name;
      for (const auto &item : bone_frames) {
        FramePoint p;
        p.ob_name = curve.ob_name;
        p.pchan_name = curve.pchan_name;
        p.frame = item.first;
        p.type = type;
        /* Skip frames where the bone does not move (keeps the path light). */
        if (!curve.points.empty() &&
            point_position(curve.points.back()) == point_position(p))
        {
          continue;
        }
        curve.points.push_back(p);
      }
      G.curves.push_back(curve);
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
  if (bToolRef *tref = WM_toolsystem_ref_from_context(C)) {
    PointerRNA gzg_ptr;
    WM_toolsystem_ref_properties_ensure_from_gizmo_group(tref, gzgroup->type, &gzg_ptr);
    range = std::max(RNA_int_get(&gzg_ptr, "range"), 1);
  }
  if (range != G.last_range) {
    G.last_range = range;
    G.is_updated = false;
  }
  if (G.is_updated) {
    return;
  }

  Vector<PointerRNA> selected;
  CTX_data_selected_pose_bones(C, &selected);

  std::set<Object *> objects;
  for (const PointerRNA &sel : selected) {
    objects.insert(reinterpret_cast<Object *>(sel.owner_id));
  }
  G.frames.clear();
  if (objects.empty()) {
    G.curves.clear();
    return;
  }

  const int cfra_saved = scene->r.cfra;

  for (Object *ob : objects) {
    if (!ob || !ob->pose) {
      continue;
    }
    const std::vector<float> keys = collect_key_times(ob);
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
    std::map<std::string, BoneInfo> bone_info;
    for (bPoseChannel &pchan : ob->pose->chanbase) {
      bone_info[pchan.name] = read_bone_info(ob, &pchan);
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
        G.frames[ob->id.name][pchan.name][float(frame)] = capture_pose_channel(
            ob_eval, &pchan, bone_info[pchan.name], is_key);
      }
    }
    DEG_graph_free(depsgraph);
  }
  scene->r.cfra = cfra_saved;

  rebuild_curves(selected);
  G.is_updated = true;
}

/** \} */

/* -------------------------------------------------------------------- */
/** \name Gizmo
 * \{ */

/** Index of the curve point at (or just before) `cfra`. */
static int point_index_at_frame(const MotionCurve &curve, const float cfra)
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

static int point_index_nearest(const ARegion *region, const MotionCurve &curve, const int mval[2])
{
  const float2 mouse_ss = float2(float(mval[0]), float(mval[1]));
  float best = std::numeric_limits<float>::max();
  int best_i = 0;
  for (int i = 0; i < int(curve.points.size()); i++) {
    float co_ss_arr[2];
    ED_view3d_project_float_global(
        region, point_position(curve.points[size_t(i)]), co_ss_arr, V3D_PROJ_TEST_NOP);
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
static FramePoint selected_point_at_frame(const MotionCurve &curve, const float cfra)
{
  const int i = point_index_at_frame(curve, cfra);
  FramePoint sel = curve.points[size_t(i)];
  if (cfra <= sel.frame) {
    return sel;
  }
  if (i < int(curve.points.size()) - 1) {
    const FramePoint &next = curve.points[size_t(i) + 1];
    sel.frame = (cfra >= next.frame) ? next.frame - 1.0f : cfra;
  }
  else {
    sel.frame = cfra;
  }
  return sel;
}

static void gizmo_setup(wmGizmo *gz)
{
  WM_gizmo_set_flag(gz, WM_GIZMO_DRAW_MODAL | WM_GIZMO_EVENT_HANDLE_ALL, true);
}

static wmOperatorStatus gizmo_invoke(bContext *C, wmGizmo *gz, const wmEvent *event)
{
  Scene *scene = CTX_data_scene(C);
  if (gz->highlight_part < 0 || gz->highlight_part >= int(G.curves.size())) {
    return OPERATOR_PASS_THROUGH;
  }
  MotionCurve &curve = G.curves[size_t(gz->highlight_part)];
  Object *ob = find_object(C, curve.ob_name);
  if (!ob || !ob->adt || !ob->adt->action) {
    G.is_updated = false;
    return OPERATOR_FINISHED;
  }

  const bool use_shift = (event->modifier & KM_SHIFT) != 0;
  const bool use_ctrl = (event->modifier & KM_CTRL) != 0;
  const bool use_alt = (event->modifier & KM_ALT) != 0;

  /* Drop pins whose bone/object no longer exists. */
  for (auto it = G.pins.begin(); it != G.pins.end();) {
    Object *pin_ob = find_object(C, it->ob_name);
    bool found = false;
    if (pin_ob && pin_ob->pose) {
      found = BKE_pose_channel_find_name(pin_ob->pose, it->pchan_name.c_str()) != nullptr;
    }
    it = found ? std::next(it) : G.pins.erase(it);
  }

  FramePoint pt;
  if (use_ctrl || use_alt) {
    pt = curve.points[size_t(point_index_nearest(CTX_wm_region(C), curve, event->mval))];
  }
  else {
    pt = selected_point_at_frame(curve, float(scene->r.cfra));
  }
  G.selected = pt;

  if (use_shift) {
    /* Relax the points between the surrounding keyframes onto a straight path. */
    if (frame_data(pt).is_keyframe) {
      return OPERATOR_FINISHED;
    }
    g_solver.reset();
    g_solver.mode = 1;
    int i_last = 0;
    int i_cur = 0;
    for (int i = 0; i < int(curve.points.size()); i++) {
      if (frame_data(curve.points[size_t(i)]).is_keyframe) {
        i_last = i_cur;
        i_cur = i;
      }
      if (curve.points[size_t(i_cur)].frame > pt.frame) {
        const float3 start = point_position(curve.points[size_t(i_last)]);
        const float3 end = point_position(curve.points[size_t(i_cur)]);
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
    for (const FramePoint &pin : G.pins) {
      g_solver.add_pin(C, pin, pin.cached_pos);
    }
    g_solver.end_add();
    return OPERATOR_RUNNING_MODAL;
  }

  if (use_ctrl) {
    if (G.pins.count(pt)) {
      G.pins.erase(pt);
    }
    else {
      pt.cached_pos = point_position(pt);
      G.pins.insert(pt);
    }
    G.selected = pt;
    return OPERATOR_RUNNING_MODAL;
  }

  if (use_alt) {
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

  /* Plain drag: only the point on the playhead can be edited. */
  if (pt.frame == float(scene->r.cfra)) {
    g_solver.reset();
    g_solver.mode = 2;
    g_solver.add_target(C, pt, point_position(pt));
    for (const FramePoint &pin : G.pins) {
      g_solver.add_pin(C, pin, pin.cached_pos);
    }
    g_solver.end_add();
    g_solver.solve(C);
    return OPERATOR_RUNNING_MODAL;
  }
  return OPERATOR_FINISHED;
}

static wmOperatorStatus gizmo_modal(bContext *C,
                                    wmGizmo *gz,
                                    const wmEvent *event,
                                    eWM_GizmoFlagTweak /*tweak_flag*/)
{
  if (gz->highlight_part < 0 || gz->highlight_part >= int(G.curves.size())) {
    return OPERATOR_FINISHED;
  }
  const MotionCurve &curve = G.curves[size_t(gz->highlight_part)];

  if (event->modifier & KM_CTRL) {
    /* Pin / unpin the whole curve, following the state of the picked point. */
    if (G.pins.count(G.selected)) {
      for (FramePoint p : curve.points) {
        p.cached_pos = point_position(p);
        G.pins.insert(p);
      }
    }
    else {
      for (const FramePoint &p : curve.points) {
        G.pins.erase(p);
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

static void gizmo_exit(bContext *C, wmGizmo * /*gz*/, const bool cancel)
{
  if (!cancel) {
    ED_undo_push(C, "Edit Motion Curve");
  }
}

static void gizmo_draw(const bContext *C, wmGizmo *gz)
{
  const Scene *scene = CTX_data_scene(C);
  const ARegion *region = CTX_wm_region(C);
  const wmWindow *win = CTX_wm_window(C);
  const bool is_gizmo_highlight = (gz->state & WM_GIZMO_STATE_HIGHLIGHT) != 0;

  for (int i = 0; i < int(G.curves.size()); i++) {
    MotionCurve &curve = G.curves[size_t(i)];
    curve.is_highlight = is_gizmo_highlight && gz->highlight_part == i;
    if (curve.is_highlight) {
      int idx = point_index_at_frame(curve, float(scene->r.cfra));
      const wmEvent *ev = (win && win->runtime) ? win->runtime->eventstate : nullptr;
      if (ev && (ev->modifier & (KM_ALT | KM_CTRL))) {
        const int mval[2] = {ev->xy[0] - region->winrct.xmin, ev->xy[1] - region->winrct.ymin};
        idx = point_index_nearest(region, curve, mval);
      }
      curve.highlight_pt = idx;
    }
    curve.draw(-1);
  }
}

static void gizmo_draw_select(const bContext *C, wmGizmo *gz, const int select_id)
{
  if (gz->state & WM_GIZMO_STATE_HIGHLIGHT) {
    ED_region_tag_redraw_editor_overlays(CTX_wm_region(C));
  }
  for (int i = 0; i < int(G.curves.size()); i++) {
    G.curves[size_t(i)].draw(select_id | i);
  }

  /* first line of gizmo_draw_select */
  printf("mc draw_select id=%d curves=%d\n", select_id, int(G.curves.size()));

  /* in gizmo_draw, inside if (curve.is_highlight) */
  printf("mc highlight part=%d\n", gz->highlight_part);

  /* first line of gizmo_invoke */
  printf("mc invoke mod=%d\n", int(event->modifier));
}

void POSE_GT_motion_curve_item(wmGizmoType *gzt)
{
  gzt->idname = "POSE_GT_motion_curve_item";
  gzt->setup = gizmo_setup;
  gzt->draw = gizmo_draw;
  gzt->draw_select = gizmo_draw_select;
  gzt->invoke = gizmo_invoke;
  gzt->modal = gizmo_modal;
  gzt->exit = gizmo_exit;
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
  gzgt->setup = gzgroup_setup;
  gzgt->setup_keymap = WM_gizmogroup_setup_keymap_generic;
  gzgt->refresh = motion_curve_refresh;
  gzgt->draw_prepare = gzgroup_draw_prepare;
  gzgt->message_subscribe = gzgroup_message_subscribe;

  PropertyRNA *prop = RNA_def_property(gzgt->srna, "range", PROP_INT, PROP_UNSIGNED);
  RNA_def_property_ui_range(prop, 1, 10, 1, 0);
  RNA_def_property_int_default(prop, 1);
  RNA_def_property_ui_text(
      prop, "Motion Curve Range", "Range of keyframes in both directions to gather anim data");
  RNA_def_property_clear_flag(prop, PROP_ANIMATABLE);
}

/** \} */

/* -------------------------------------------------------------------- */
/** \name Registration
 * \{ */

static void frame_changed_cb(Main * /*bmain*/, PointerRNA ** /*pointers*/, int /*num*/, void * /*arg*/)
{
  G.is_updated = false;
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
