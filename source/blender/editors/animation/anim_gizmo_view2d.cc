/* SPDX-FileCopyrightText: 2026 Blender Authors
 *
 * SPDX-License-Identifier: GPL-2.0-or-later */

/** \file
 * \ingroup edanimation
 *
 * BFA - this is a Bforartists exclusive feature.
 *
 * Transform (cage) gizmo groups for animation editors:
 * - Graph Editor: translate (XY / X / Y), rotate, scale + transform cage.
 * - Dope Sheet:   move + scale (time only) via a cage strip.
 *
 * The single-purpose Move / Rotate / Scale tool gizmos stay in space_graph.cc and
 * space_action.cc and use the shared code in transform_gizmo_2d.cc. This file also
 * exports the small helpers that code needs for these editors:
 * #ED_anim_gizmo2d_is_enabled and #ED_anim_gizmo2d_calc_bounds.
 */

#include "MEM_guardedalloc.h"

#include "DNA_action_types.h"
#include "DNA_anim_types.h"
#include "DNA_curve_types.h"
#include "DNA_screen_types.h"
#include "DNA_space_types.h"
#include "DNA_userdef_types.h"
#include "DNA_vec_types.h"

#include "BLI_listbase.hh"
#include "BLI_math_base.hh"
#include "BLI_math_base_c.hh"
#include "BLI_math_matrix.hh"
#include "BLI_math_matrix_c.hh"
#include "BLI_math_vector.hh"
#include "BLI_rect.hh"

#include "BKE_context.hh"
#include "BKE_nla.hh"

#include "ED_anim_api.hh"
#include "ED_gizmo_library.hh"
#include "ED_gizmo_utils.hh"
#include "ED_transform.hh"

#include "RNA_access.hh"
#include "RNA_define.hh"

#include "UI_interface.hh"
#include "UI_resources.hh"
#include "UI_view2d.hh"

#include "WM_api.hh"
#include "WM_types.hh"

namespace blender {

/* Defined in space_graph/graph_view.cc (declared in graph_intern.hh, which is not
 * visible from this directory). VERIFY: if the linker reports it as unresolved, the
 * function lives in a namespace in your tree; move this declaration to match. */
void get_graph_keyframe_extents(bAnimContext *ac,
                                float *xmin,
                                float *xmax,
                                float *ymin,
                                float *ymax,
                                bool do_sel_only,
                                bool include_handles);

/* -------------------------------------------------------------------- */
/** \name Cage Part Ids
 *
 * VERIFY: these mirror the ED_GIZMO_CAGE2D_PART_* enum of the 2D cage gizmo
 * (not exported by ED_gizmo_library.hh):
 *   grep -rn "ED_GIZMO_CAGE2D_PART_SCALE_MIN_X" source/blender/editors
 * \{ */

enum CagePart {
  CAGE_PART_TRANSLATE = 0,
  CAGE_PART_SCALE_MIN_X = 1,
  CAGE_PART_SCALE_MAX_X = 2,
  CAGE_PART_SCALE_MIN_Y = 3,
  CAGE_PART_SCALE_MAX_Y = 4,
  CAGE_PART_SCALE_MIN_X_MIN_Y = 5,
  CAGE_PART_SCALE_MIN_X_MAX_Y = 6,
  CAGE_PART_SCALE_MAX_X_MIN_Y = 7,
  CAGE_PART_SCALE_MAX_X_MAX_Y = 8,
};

/** \} */

/* -------------------------------------------------------------------- */
/** \name Shared Helpers
 * \{ */

/** Exported: `show_gizmo` state of the current Graph Editor / Dope Sheet. */
bool ED_anim_gizmo2d_is_enabled(const bContext *C)
{
  const ScrArea *area = CTX_wm_area(C);
  if (area == nullptr) {
    return false;
  }
  switch (area->spacetype) {
    case SPACE_GRAPH: {
      const SpaceGraph *sipo = CTX_wm_space_graph(C);
      return sipo && (sipo->flag & SIPO_GIZMO_HIDE) == 0;
    }
    case SPACE_ACTION: {
      const SpaceAction *saction = CTX_wm_space_action(C);
      return saction && (saction->flag & SACTION_GIZMO_HIDE) == 0;
    }
    default:
      return false;
  }
}

static void gizmo_operator_set(wmGizmo *gz,
                               const int part,
                               const char *idname,
                               const bool constraint_axis[3] = nullptr)
{
  wmOperatorType *ot = WM_operatortype_find(idname, true);
  PointerRNA *ptr = WM_gizmo_operator_set(gz, part, ot, nullptr);
  RNA_boolean_set(ptr, "release_confirm", true);
  if (constraint_axis) {
    PropertyRNA *prop = RNA_struct_find_property(ptr, "constraint_axis");
    RNA_property_boolean_set_array(ptr, prop, constraint_axis);
  }
}

static void gizmo_time_operator_set(wmGizmo *gz,
                                    const int part,
                                    const int mode,
                                    const float *pivot_frame = nullptr)
{
  wmOperatorType *ot = WM_operatortype_find("TRANSFORM_OT_transform", true);
  PointerRNA *ptr = WM_gizmo_operator_set(gz, part, ot, nullptr);
  RNA_enum_set(ptr, "mode", mode);
  RNA_boolean_set(ptr, "release_confirm", true);
  if (pivot_frame) {
    /* VERIFY: transform_mode_timescale must read t->center_global[0]
     * instead of scene->r.cfra for this to take effect. */
    const float center[3] = {*pivot_frame, 0.0f, 0.0f};
    RNA_float_set_array(ptr, "center_override", center);
  }
}

static const bool *cage_part_constraint(const int part)
{
  static const bool x_only[3] = {true, false, false};
  static const bool y_only[3] = {false, true, false};
  switch (part) {
    case CAGE_PART_SCALE_MIN_X:
    case CAGE_PART_SCALE_MAX_X:
      return x_only;
    case CAGE_PART_SCALE_MIN_Y:
    case CAGE_PART_SCALE_MAX_Y:
      return y_only;
    default:
      return nullptr;
  }
}

static void gizmo_place(wmGizmo *gz, const float loc[2], const float angle, const float size_px)
{
  unit_m4(gz->matrix_basis);
  rotate_m4(gz->matrix_basis, 'Z', angle);
  gz->matrix_basis[3][0] = loc[0];
  gz->matrix_basis[3][1] = loc[1];
  WM_gizmo_set_scale(gz, size_px);
}

static void gizmo_set_theme_colors(wmGizmo *gz, const bool highlight = false)
{
  ui::theme::get_color_3fv(TH_GIZMO_PRIMARY, gz->color);
  if (highlight) {
    ui::theme::get_color_3fv(TH_GIZMO_HI, gz->color_hi);
  }
}

static void gizmo_button_style(wmGizmo *gz)
{
  RNA_enum_set(gz->ptr, "icon", ICON_NONE);
  RNA_enum_set(
      gz->ptr, "draw_options", ED_GIZMO_BUTTON_SHOW_OUTLINE | ED_GIZMO_BUTTON_SHOW_BACKDROP);
}

static void gizmo_cage_style(wmGizmo *gz)
{
  RNA_enum_set(
      gz->ptr, "transform", ED_GIZMO_CAGE_XFORM_FLAG_TRANSLATE | ED_GIZMO_CAGE_XFORM_FLAG_SCALE);
  RNA_enum_set(gz->ptr, "draw_style", ED_GIZMO_CAGE2D_STYLE_BOX);
  gizmo_set_theme_colors(gz, true);
}

static void gizmo_group_set_hidden(wmGizmoGroup *gzgroup, const bool hidden)
{
  for (wmGizmo &gz : gzgroup->gizmos) {
    WM_gizmo_set_flag(&gz, WM_GIZMO_HIDDEN, hidden);
  }
}

static void gizmo_cage_place(wmGizmo *cage, const float mid[2], const float dims[2])
{
  RNA_float_set_array(cage->ptr, "dimensions", dims);
  unit_m4(cage->matrix_basis);
  cage->matrix_basis[3][0] = mid[0];
  cage->matrix_basis[3][1] = mid[1];
}

/** View-space rectangle -> region-space center + half size, never smaller than min_size. */
static void bounds_to_region(const View2D *v2d,
                             const rctf &bounds,
                             const float min_size,
                             float r_mid[2],
                             float *r_half_w,
                             float *r_half_h)
{
  float x0, y0, x1, y1;
  ui::view2d_view_to_region_fl(v2d, bounds.xmin, bounds.ymin, &x0, &y0);
  ui::view2d_view_to_region_fl(v2d, bounds.xmax, bounds.ymax, &x1, &y1);
  r_mid[0] = (x0 + x1) * 0.5f;
  r_mid[1] = (y0 + y1) * 0.5f;
  *r_half_w = max_ff(fabsf(x1 - x0), min_size) * 0.5f;
  *r_half_h = max_ff(fabsf(y1 - y0), min_size) * 0.5f;
}

static void group_data_free(void *customdata)
{
  /* Plain-old-data structs, allocated with MEM_new_zeroed. */
  MEM_delete_void(customdata);
}

/**
 * Shared creation + styling of the two gizmos both editors use:
 * a center translate button and the cage (translate + scale).
 *
 * \param time_mode: true for the Dope Sheet (TFM_TIME_*),
 * false for the Graph Editor (TRANSFORM_OT_translate / resize).
 */
static void gizmo_setup_cage_and_center(wmGizmoGroup *gzgroup,
                                        wmGizmo **r_center,
                                        wmGizmo **r_cage,
                                        const bool time_mode)
{
  *r_center = WM_gizmo_new_ptr(WM_gizmotype_find("GIZMO_GT_button_2d", true), gzgroup, nullptr);
  *r_cage = WM_gizmo_new_ptr(WM_gizmotype_find("GIZMO_GT_cage_2d", true), gzgroup, nullptr);

  gizmo_set_theme_colors(*r_center);
  gizmo_button_style(*r_center);
  gizmo_cage_style(*r_cage);

  if (time_mode) {
    gizmo_time_operator_set(*r_center, 0, ed::transform::TFM_TIME_TRANSLATE);
    gizmo_time_operator_set(*r_cage, CAGE_PART_TRANSLATE, ed::transform::TFM_TIME_TRANSLATE);
    /* Scale pivots are assigned in refresh (they depend on the current bounds). */
  }
  else {
    gizmo_operator_set(*r_center, 0, "TRANSFORM_OT_translate");
    gizmo_operator_set(*r_cage, CAGE_PART_TRANSLATE, "TRANSFORM_OT_translate");
    for (int part = CAGE_PART_SCALE_MIN_X; part <= CAGE_PART_SCALE_MAX_X_MAX_Y; part++) {
      gizmo_operator_set(*r_cage, part, "TRANSFORM_OT_resize", cage_part_constraint(part));
    }
  }
}

static void gizmo_group_type_init(wmGizmoGroupType *gzgt,
                                  const char *name,
                                  const char *idname,
                                  const int spaceid,
                                  bool (*poll)(const bContext *, wmGizmoGroupType *),
                                  void (*setup)(const bContext *, wmGizmoGroup *),
                                  void (*refresh)(const bContext *, wmGizmoGroup *),
                                  void (*draw_prepare)(const bContext *, wmGizmoGroup *))
{
  gzgt->name = name;
  gzgt->idname = idname;

  gzgt->flag |= (WM_GIZMOGROUPTYPE_DRAW_MODAL_EXCLUDE | WM_GIZMOGROUPTYPE_TOOL_FALLBACK_KEYMAP |
                 WM_GIZMOGROUPTYPE_DELAY_REFRESH_FOR_TWEAK | WM_GIZMOGROUPTYPE_2D_TOOL);

  gzgt->gzmap_params.spaceid = spaceid;
  gzgt->gzmap_params.regionid = RGN_TYPE_WINDOW;

  gzgt->poll = poll;
  gzgt->setup = setup;
  gzgt->refresh = refresh;
  gzgt->draw_prepare = draw_prepare;
  gzgt->setup_keymap = WM_gizmogroup_setup_keymap_generic_maybe_drag;
}

/** \} */

/* -------------------------------------------------------------------- */
/** \name Graph Editor Transform Gizmo
 * \{ */

struct GraphGizmoGroup {
  wmGizmo *translate_xy; /* Center button. */
  wmGizmo *cage;
  wmGizmo *translate_x;
  wmGizmo *translate_y;
  wmGizmo *rotate;

  rctf bounds; /* View space: (frame, value). */
  bool has_bounds;
};

static bool graph_gizmo_calc_bounds(const bContext *C, rctf *r_bounds)
{
  bAnimContext ac;
  if (!ANIM_animdata_get_context(C, &ac)) {
    return false;
  }
  /* Initialise to an "empty" range so a no-selection result is detectable.
   * VERIFY: if get_graph_keyframe_extents overwrites these with a fallback range
   * when nothing is selected, add a "has selected keys" check here. */
  float xmin = FLT_MAX, xmax = -FLT_MAX, ymin = FLT_MAX, ymax = -FLT_MAX;
  get_graph_keyframe_extents(&ac, &xmin, &xmax, &ymin, &ymax, true, false);
  if (xmin > xmax || ymin > ymax) {
    return false;
  }
  BLI_rctf_init(r_bounds, xmin, xmax, ymin, ymax);
  return true;
}

static bool graph_gizmo2d_poll(const bContext *C, wmGizmoGroupType *gzgt)
{
  if (!ED_anim_gizmo2d_is_enabled(C)) {
    return false;
  }
  return ED_gizmo_poll_or_unlink_delayed_from_tool(C, gzgt);
}

static void graph_gizmo2d_setup(const bContext * /*C*/, wmGizmoGroup *gzgroup)
{
  GraphGizmoGroup *ggd = static_cast<GraphGizmoGroup *>(
      MEM_new_zeroed(sizeof(GraphGizmoGroup), __func__));
  gzgroup->customdata = ggd;
  gzgroup->customdata_free = group_data_free;

  gizmo_setup_cage_and_center(gzgroup, &ggd->translate_xy, &ggd->cage, false);

  const wmGizmoType *gzt_arrow = WM_gizmotype_find("GIZMO_GT_arrow_2d", true);
  const wmGizmoType *gzt_button = WM_gizmotype_find("GIZMO_GT_button_2d", true);

  ggd->translate_x = WM_gizmo_new_ptr(gzt_arrow, gzgroup, nullptr);
  ggd->translate_y = WM_gizmo_new_ptr(gzt_arrow, gzgroup, nullptr);
  ggd->rotate = WM_gizmo_new_ptr(gzt_button, gzgroup, nullptr);

  ui::theme::get_color_3fv(TH_AXIS_X, ggd->translate_x->color);
  ui::theme::get_color_3fv(TH_AXIS_Y, ggd->translate_y->color);
  gizmo_set_theme_colors(ggd->rotate);
  gizmo_button_style(ggd->rotate);

  static const bool x_only[3] = {true, false, false};
  static const bool y_only[3] = {false, true, false};
  gizmo_operator_set(ggd->translate_x, 0, "TRANSFORM_OT_translate", x_only);
  gizmo_operator_set(ggd->translate_y, 0, "TRANSFORM_OT_translate", y_only);
  gizmo_operator_set(ggd->rotate, 0, "TRANSFORM_OT_rotate");
}

static void graph_gizmo2d_refresh(const bContext *C, wmGizmoGroup *gzgroup)
{
  GraphGizmoGroup *ggd = static_cast<GraphGizmoGroup *>(gzgroup->customdata);
  ggd->has_bounds = graph_gizmo_calc_bounds(C, &ggd->bounds);
  gizmo_group_set_hidden(gzgroup, !ggd->has_bounds);
}

static void graph_gizmo2d_draw_prepare(const bContext *C, wmGizmoGroup *gzgroup)
{
  GraphGizmoGroup *ggd = static_cast<GraphGizmoGroup *>(gzgroup->customdata);
  if (!ggd->has_bounds) {
    return;
  }
  const ARegion *region = CTX_wm_region(C);

  float mid[2], half_w, half_h;
  bounds_to_region(&region->v2d, ggd->bounds, 24.0f * UI_SCALE_FAC, mid, &half_w, &half_h);

  const float handle_px = 11.0f * UI_SCALE_FAC;
  const float offset = 28.0f * UI_SCALE_FAC;

  const float dims[2] = {half_w * 2.0f, half_h * 2.0f};
  gizmo_cage_place(ggd->cage, mid, dims);
  gizmo_place(ggd->translate_xy, mid, 0.0f, handle_px);

  /* VERIFY: arrow_2d points along local +Y. */
  const float loc_x[2] = {mid[0] + half_w + offset, mid[1]};
  const float loc_y[2] = {mid[0], mid[1] + half_h + offset};
  const float loc_rot[2] = {mid[0] - half_w - offset, mid[1] + half_h + offset};
  gizmo_place(ggd->translate_x, loc_x, -float(M_PI_2), handle_px);
  gizmo_place(ggd->translate_y, loc_y, 0.0f, handle_px);
  gizmo_place(ggd->rotate, loc_rot, 0.0f, handle_px);
}

void GRAPH_GGT_gizmo2d(wmGizmoGroupType *gzgt)
{
  gizmo_group_type_init(gzgt,
                        "Graph Editor Transform Gizmo",
                        "GRAPH_GGT_gizmo2d",
                        SPACE_GRAPH,
                        graph_gizmo2d_poll,
                        graph_gizmo2d_setup,
                        graph_gizmo2d_refresh,
                        graph_gizmo2d_draw_prepare);
}

/** \} */

/* -------------------------------------------------------------------- */
/** \name Dope Sheet / Action Editor Transform Gizmo
 * \{ */

struct ActionGizmoGroup {
  wmGizmo *move; /* Center button. */
  wmGizmo *cage;

  float frame_min, frame_max;
  bool has_bounds;
};

/**
 * Frame range of selected keyframes (NLA-mapped, like the Dope Sheet draws them).
 *
 * Only the frame range is computed: mapping selected keys to channel rows needs the
 * channel list offsets and breaks with groups / collapsed channels, so the strip is
 * docked at the top of the region instead (see draw_prepare).
 */
static bool action_gizmo_calc_range(const bContext *C, float *r_min, float *r_max)
{
  bAnimContext ac;
  if (!ANIM_animdata_get_context(C, &ac)) {
    return false;
  }

  ListBaseT<bAnimListElem> anim_data = {nullptr, nullptr};
  const eAnimFilter_Flags filter = (ANIMFILTER_DATA_VISIBLE | ANIMFILTER_NODUPLIS |
                                    ANIMFILTER_FCURVESONLY);
  ANIM_animdata_filter(&ac, &anim_data, filter, ac.data, eAnimCont_Types(ac.datatype));

  float xmin = FLT_MAX;
  float xmax = -FLT_MAX;

  for (bAnimListElem &ale : anim_data) {
    FCurve *fcu = static_cast<FCurve *>(ale.key_data);
    if (fcu == nullptr || fcu->bezt == nullptr) {
      continue;
    }
    /* NOTE: `ale.data` is the F-Curve itself, the owner's animation data is `ale.adt`. */
    AnimData *adt = ale.adt;

    for (int i = 0; i < fcu->totvert; i++) {
      const BezTriple *bezt = &fcu->bezt[i];
      if ((bezt->f2 & SELECT) == 0) {
        continue;
      }
      float frame = bezt->vec[1][0];
      if (adt) {
        frame = BKE_nla_tweakedit_remap(adt, frame, NLATIME_CONVERT_MAP);
      }
      xmin = min_ff(xmin, frame);
      xmax = max_ff(xmax, frame);
    }
  }

  ANIM_animdata_freelist(&anim_data);

  if (xmin > xmax) {
    return false;
  }
  *r_min = xmin;
  *r_max = xmax;
  return true;
}

static bool action_gizmo2d_poll(const bContext *C, wmGizmoGroupType *gzgt)
{
  if (!ED_anim_gizmo2d_is_enabled(C)) {
    return false;
  }
  return ED_gizmo_poll_or_unlink_delayed_from_tool(C, gzgt);
}

static void action_gizmo2d_setup(const bContext * /*C*/, wmGizmoGroup *gzgroup)
{
  ActionGizmoGroup *ggd = static_cast<ActionGizmoGroup *>(
      MEM_new_zeroed(sizeof(ActionGizmoGroup), __func__));
  gzgroup->customdata = ggd;
  gzgroup->customdata_free = group_data_free;

  gizmo_setup_cage_and_center(gzgroup, &ggd->move, &ggd->cage, true);
}

static void action_gizmo2d_refresh(const bContext *C, wmGizmoGroup *gzgroup)
{
  ActionGizmoGroup *ggd = static_cast<ActionGizmoGroup *>(gzgroup->customdata);
  ggd->has_bounds = action_gizmo_calc_range(C, &ggd->frame_min, &ggd->frame_max);
  gizmo_group_set_hidden(gzgroup, !ggd->has_bounds);
  if (!ggd->has_bounds) {
    return;
  }

  /* Scaling from the left handle pivots on the right edge, and vice versa. */
  gizmo_time_operator_set(
      ggd->cage, CAGE_PART_SCALE_MIN_X, ed::transform::TFM_TIME_SCALE, &ggd->frame_max);
  gizmo_time_operator_set(
      ggd->cage, CAGE_PART_SCALE_MAX_X, ed::transform::TFM_TIME_SCALE, &ggd->frame_min);
  /* Y handles and corners intentionally have no operator: no vertical transform here. */
}

static void action_gizmo2d_draw_prepare(const bContext *C, wmGizmoGroup *gzgroup)
{
  ActionGizmoGroup *ggd = static_cast<ActionGizmoGroup *>(gzgroup->customdata);
  if (!ggd->has_bounds) {
    return;
  }
  const ARegion *region = CTX_wm_region(C);
  const View2D *v2d = &region->v2d;

  float x0, x1, unused;
  ui::view2d_view_to_region_fl(v2d, ggd->frame_min, 0.0f, &x0, &unused);
  ui::view2d_view_to_region_fl(v2d, ggd->frame_max, 0.0f, &x1, &unused);

  const float strip_h = 16.0f * UI_SCALE_FAC;
  const float scrub_margin = 23.0f * UI_SCALE_FAC; /* Time scrub area height. */
  const float min_w = 24.0f * UI_SCALE_FAC;

  const float mid[2] = {(x0 + x1) * 0.5f, float(region->winy) - scrub_margin - strip_h};
  const float dims[2] = {max_ff(x1 - x0, min_w), strip_h};
  gizmo_cage_place(ggd->cage, mid, dims);

  unit_m4(ggd->move->matrix_basis);
  ggd->move->matrix_basis[3][0] = mid[0];
  ggd->move->matrix_basis[3][1] = mid[1];
  WM_gizmo_set_scale(ggd->move, 6.0f * UI_SCALE_FAC);
}

void ACTION_GGT_gizmo2d(wmGizmoGroupType *gzgt)
{
  gizmo_group_type_init(gzgt,
                        "Dope Sheet Transform Gizmo",
                        "ACTION_GGT_gizmo2d",
                        SPACE_ACTION,
                        action_gizmo2d_poll,
                        action_gizmo2d_setup,
                        action_gizmo2d_refresh,
                        action_gizmo2d_draw_prepare);
}

/** \} */

/* -------------------------------------------------------------------- */
/** \name Bounds for the Shared 2D Gizmos (transform_gizmo_2d.cc)
 * \{ */

/**
 * Exported: bounds of the selected keyframes in view space, for the Move / Rotate / Scale
 * tool gizmos in transform_gizmo_2d.cc. In the Dope Sheet only the frame range is
 * meaningful, so the bounds are flat and sit at the vertical middle of the view.
 */
bool ED_anim_gizmo2d_calc_bounds(const bContext *C, float r_min[2], float r_max[2])
{
  const ScrArea *area = CTX_wm_area(C);
  if (area == nullptr) {
    return false;
  }

  rctf bounds;
  switch (area->spacetype) {
    case SPACE_GRAPH:
      if (!graph_gizmo_calc_bounds(C, &bounds)) {
        return false;
      }
      break;
    case SPACE_ACTION: {
      float frame_min, frame_max;
      if (!action_gizmo_calc_range(C, &frame_min, &frame_max)) {
        return false;
      }
      const ARegion *region = CTX_wm_region(C);
      const float y = region ? BLI_rctf_cent_y(&region->v2d.cur) : 0.0f;
      BLI_rctf_init(&bounds, frame_min, frame_max, y, y);
      break;
    }
    default:
      return false;
  }

  r_min[0] = bounds.xmin;
  r_min[1] = bounds.ymin;
  r_max[0] = bounds.xmax;
  r_max[1] = bounds.ymax;
  return true;
}

/** \} */

}  // namespace blender