/* SPDX-FileCopyrightText: 2026 Blender Foundation
 *
 * SPDX-License-Identifier: GPL-2.0-or-later */

/** \file
 * \ingroup edinterface
 */

#include <fmt/format.h>

#include "ANIM_armature_iter.hh"

#include "BKE_armature.hh"
#include "BKE_context.hh"
#include "BKE_deform.hh"

#include "BKE_modifier.hh"
#include "BKE_object.hh"
#include "BKE_object_deform.h"
#include "BLI_listbase.hh"
#include "BLI_set.hh"
#include "BLI_vector.hh"
#include "BLT_translation.hh"

#include "UI_interface.hh"
#include "UI_interface_layout.hh"
#include "UI_tree_view.hh"

#include "RNA_access.hh"
#include "RNA_prototypes.hh"

#include "DEG_depsgraph.hh"

#include "DNA_armature_types.h"
#include "DNA_modifier_types.h"
#include "DNA_object_types.h"

#include "WM_api.hh"
#include "WM_types.hh"

#include "ED_object.hh"
#include "ED_undo.hh"

#include "interface_intern.hh"
#include "object_intern.hh"

namespace blender::ed::object::vgroup {

/* -------------------------------------------------------------------- */
/** \name Helpers
 * \{ */

/**
 * Collect the names of all deform bones (no #BONE_NO_DEFORM) of every armature modifier
 * on the object.
 */
static void deform_bone_names_collect(Object &ob, Set<StringRef> &r_deform)
{
  const Object *armature_ob = BKE_modifiers_is_deformed_by_armature(&ob);
  if (armature_ob == nullptr || armature_ob->data == nullptr) {
    return;
  }
  const bArmature &arm = *id_cast<bArmature *>(armature_ob->data);
  BKE_armature_foreach_bone(arm, [&](const int /*index*/, const Bone &bone) {
    if ((bone.flag & BONE_NO_DEFORM) == 0) {
      r_deform.add(bone.name);
    }
  });
}

/** \} */

/* -------------------------------------------------------------------- */
/** \name Data carrier
 * \{ */

struct VertexGroupData {
  Object *object;
  bDeformGroup *dg;
  int index; /* 0-based index in defbase */
  /** True if dg->name matches a deform bone of an armature modifier. */
  bool is_bone;
};

/** \} */

/* -------------------------------------------------------------------- */
/** \name Tree View
 * \{ */

class VertexGroupTreeView : public ui::AbstractTreeView {
 protected:
  Object &object_;

 public:
  VertexGroupTreeView(Object &ob) : object_(ob) {}

  void build_tree() override;

  void build_display_options(ui::Layout &layout) override;
};

/** \} */

/* -------------------------------------------------------------------- */
/** \name Drag Controller
 * \{ */

class VertexGroupDragController : public ui::AbstractViewItemDragController {
 private:
  VertexGroupData drag_vg_;

 public:
  VertexGroupDragController(VertexGroupTreeView &view, VertexGroupData drag_vg)
      : AbstractViewItemDragController(view), drag_vg_(drag_vg)
  {
  }

  std::optional<eWM_DragDataType> get_drag_type() const override
  {
    return WM_DRAG_VERTEX_GROUP;
  }

  void *create_drag_data() const override
  {
    const ListBaseT<bDeformGroup> *defbase = BKE_object_defgroup_list(drag_vg_.object);

    int selected_count = 0;
    for (const bDeformGroup *dg = defbase->first(); dg; dg = dg->next) {
      selected_count += (dg->flag & DG_SEL) != 0;
    }

    bDeformGroup **selected_groups = MEM_new_array_zeroed<bDeformGroup *>(selected_count + 1,
                                                                          "Selected Def Groups");
    selected_count = 0;
    for (bDeformGroup *dg = defbase->first(); dg; dg = dg->next) {
      if (dg->flag & DG_SEL) {
        selected_groups[selected_count++] = dg;
      }
    }
    return selected_groups;
  }
};

/** \} */

/* -------------------------------------------------------------------- */
/** \name Drop Target
 * \{ */

class VertexGroupDropTarget : public ui::TreeViewItemDropTarget {
 private:
  bDeformGroup &drop_dg_;
  int drop_index_;

 public:
  VertexGroupDropTarget(ui::AbstractTreeViewItem &item,
                        ui::DropBehavior behavior,
                        bDeformGroup &drop_dg,
                        int index)
      : TreeViewItemDropTarget(item, behavior), drop_dg_(drop_dg), drop_index_(index)
  {
  }

  bool can_drop(const wmDrag &drag, const char ** /*r_disabled_hint*/) const override
  {
    if (drag.type != WM_DRAG_VERTEX_GROUP) {
      return false;
    }
    const bDeformGroup **drag_groups = static_cast<const bDeformGroup **>(drag.poin);
    return drag_groups && drag_groups[0];
  }

  std::string drop_tooltip(const ui::DragInfo &drag_info) const override
  {
    const StringRef drag_name = TIP_("Selected Groups");
    const StringRef drop_name = drop_dg_.name;

    switch (drag_info.drop_location) {
      case ui::DropLocation::Before:
        return fmt::format(fmt::runtime(TIP_("Move {} above {}")), drag_name, drop_name);
      case ui::DropLocation::After:
        return fmt::format(fmt::runtime(TIP_("Move {} below {}")), drag_name, drop_name);
      default:
        break;
    }
    return "";
  }

  bool on_drop(bContext *C, const ui::DragInfo &drag_info) const override
  {
    const bDeformGroup **drag_groups = static_cast<const bDeformGroup **>(
        drag_info.drag_data.poin);

    Object *object = CTX_data_active_object(C);
    const ListBaseT<bDeformGroup> *defbase = BKE_object_defgroup_list(object);

    const int first_drag_index = BLI_findindex(defbase, drag_groups[0]);
    int drop_index = BLI_findindex(defbase, &drop_dg_);

    switch (drag_info.drop_location) {
      case ui::DropLocation::Into:
        BLI_assert_unreachable();
        break;
      case ui::DropLocation::Before:
        drop_index -= int(first_drag_index < drop_index);
        break;
      case ui::DropLocation::After:
        drop_index += int(first_drag_index > drop_index);
        break;
    }

    for (int8_t i = 0; drag_groups[i] != nullptr; i++) {
      const int drag_index = BLI_findindex(defbase, drag_groups[i]);
      if (drag_index == -1) {
        continue;
      }
      if (i > 0) {
        drop_index += int(drag_index > drop_index);
      }
      object_defgroup_move(object, drag_index, drop_index);
    }

    DEG_id_tag_update(&object->id, ID_RECALC_GEOMETRY);
    WM_event_add_notifier(C, NC_GEOM | ND_VERTEX_GROUP, object);
    ED_undo_push(C, "Drop Vertex Group");

    return true;
  }
};

/** \} */

/* -------------------------------------------------------------------- */
/** \name Tree View Item
 * \{ */

class VertexGroupItem : public ui::AbstractTreeViewItem {
 private:
  VertexGroupData vg_data_;

 public:
  VertexGroupItem(Object *object, bDeformGroup *dg, int index, bool is_bone)
  {
    label_ = dg->name;
    vg_data_.object = object;
    vg_data_.dg = dg;
    vg_data_.index = index;
    vg_data_.is_bone = is_bone;
  }

  void build_row(ui::Layout &row) override
  {
    const BIFIconID vg_icon = vg_data_.is_bone ? ICON_BONE_DATA : ICON_GROUP_VERTEX;
    uiItemL_ex(&row, this->label_, vg_icon, false, false);

    // I'm trying to access bone from the vertex group
    if (vg_data_.is_bone) {
      if (Object *armature_ob = BKE_modifiers_is_deformed_by_armature(vg_data_.object)) {
        bArmature *arm = id_cast<bArmature *>(armature_ob->data);

        if (const Bone *bone = BKE_armature_find_bone_name(arm, vg_data_.dg->name)) {
          ui::Layout &sub_color = row.row(true);
          PointerRNA bone_ptr = RNA_pointer_create_discrete(
              &arm->id, RNA_Bone, const_cast<Bone *>(bone));
          sub_color.use_property_decorate_set(false);
          sub_color.emboss_set(ui::EmbossType::Emboss);
          sub_color.scale_x_set(2.0f);
          sub_color.prop(&bone_ptr, "weight_color", UI_ITEM_NONE, std::nullopt, ICON_NONE);

          Block *block = sub_color->block();
          uiDefButR(block,
                    ButtonType::Color,
                    "",
                    0,
                    0,
                    UI_UNIT_X,
                    UI_UNIT_Y,
                    &bone_ptr,
                    "weight_color",
                    -1,
                    0.0,
                    1.0,
                    "");
        }
      }
    }
    ui::Layout &sub = row.row(true);
    sub.use_property_decorate_set(false);
    PointerRNA vg_ptr = RNA_pointer_create_discrete(
        &vg_data_.object->id, RNA_VertexGroup, vg_data_.dg);
    const BIFIconID icon = (vg_data_.dg->flag & DG_LOCK_WEIGHT) ? ICON_LOCKED : ICON_UNLOCKED;
    sub.prop(&vg_ptr, "lock_weight", ui::ITEM_R_ICON_ONLY, std::nullopt, icon);
  }

  std::optional<bool> should_be_active() const override
  {
    return BKE_object_defgroup_active_index_get(vg_data_.object) == vg_data_.index + 1;
  }

  void on_activate(bContext &C) override
  {
    BKE_object_defgroup_active_index_set(vg_data_.object, vg_data_.index + 1);
    DEG_id_tag_update(&vg_data_.object->id, ID_RECALC_GEOMETRY);
    WM_event_add_notifier(&C, NC_GEOM | ND_VERTEX_GROUP, vg_data_.object);
    ED_undo_push(&C, "Set Active Vertex Group");
  }

  std::optional<bool> should_be_selected() const override
  {
    return vg_data_.dg->flag & DG_SEL;
  }

  void set_selected(const bool select) override
  {
    AbstractViewItem::set_selected(select);
    SET_FLAG_FROM_TEST(vg_data_.dg->flag, select, DG_SEL);
  }

  bool supports_renaming() const override
  {
    return true;
  }

  bool rename(const bContext &C, StringRefNull new_name) override
  {
    PointerRNA vg_ptr = RNA_pointer_create_discrete(
        &vg_data_.object->id, RNA_VertexGroup, vg_data_.dg);
    RNA_string_set(&vg_ptr, "name", new_name.c_str());
    label_ = vg_data_.dg->name;
    ED_undo_push(const_cast<bContext *>(&C), "Rename Vertex Group");
    return true;
  }

  StringRef get_rename_string() const override
  {
    return label_;
  }

  void delete_item(bContext *C) override
  {
    /* Delegate to the operator so OPTYPE_UNDO handles undo registration
     * cleanly — pushing undo from inside the tree view redraw cycle crashes. */
    WM_operator_name_call(
        C, "OBJECT_OT_vertex_group_remove", wm::OpCallContext::InvokeDefault, nullptr, nullptr);
  }

  void build_context_menu(bContext &C, ui::Layout &layout) const override
  {
    MenuType *mt = WM_menutype_find("OBJECT_MT_vertex_group_tree_context_menu", true);
    if (!mt) {
      return;
    }
    ui::menutype_draw(&C, mt, &layout);
  }

  std::unique_ptr<ui::AbstractViewItemDragController> create_drag_controller() const override
  {
    return std::make_unique<VertexGroupDragController>(
        static_cast<VertexGroupTreeView &>(get_tree_view()), vg_data_);
  }

  std::unique_ptr<ui::TreeViewItemDropTarget> create_drop_target() override
  {
    return std::make_unique<VertexGroupDropTarget>(
        *this, ui::DropBehavior::Reorder, *vg_data_.dg, vg_data_.index);
  }
};

/** \} */

/* -------------------------------------------------------------------- */
/** \name build_tree
 * \{ */

void VertexGroupTreeView::build_tree()
{
  const ListBaseT<bDeformGroup> *defbase = BKE_object_defgroup_list(&object_);

  Set<StringRef> deform_names;
  deform_bone_names_collect(object_, deform_names);

  /* With the filter on, only groups named after a deform bone are listed. Without any
   * deform bone (no armature modifier) the filter is ignored rather than showing an
   * empty list. */
  const bool deform_only = object_.defgroup_hide_non_deform != 0 && !deform_names.is_empty();

  /* Deform-bone groups are listed first, then the remaining groups, each in defbase order.
   * Hidden rows keep their defbase index, so drag reordering stays correct. */
  struct FlatItem {
    bDeformGroup *dg;
    int index;
  };
  Vector<FlatItem> bone_items;
  Vector<FlatItem> plain_items;

  int index = 0;
  for (bDeformGroup *dg = defbase->first(); dg; dg = dg->next, index++) {
    if (deform_names.contains(dg->name)) {
      bone_items.append({dg, index});
    }
    else if (!deform_only) {
      plain_items.append({dg, index});
    }
    else {
      /* Hidden by the filter: drop the selection so multi-select drag and remove
       * never act on rows the user cannot see. */
      dg->flag &= ~DG_SEL;
    }
  }

  for (const FlatItem &item : bone_items) {
    this->add_tree_item<VertexGroupItem>(&object_, item.dg, item.index, true);
  }
  for (const FlatItem &item : plain_items) {
    this->add_tree_item<VertexGroupItem>(&object_, item.dg, item.index, false);
  }
}

void VertexGroupTreeView::build_display_options(ui::Layout &layout)
{
  PointerRNA ob_ptr = RNA_pointer_create_discrete(&object_.id, RNA_Object, &object_);
  layout.separator();
  layout.prop(&ob_ptr, "use_vertex_group_hide_non_deform", ui::ITEM_R_ICON_ONLY, "", ICON_FILTER);
}

/** \} */

/* -------------------------------------------------------------------- */
/** \name Public Template Entry Point
 * \{ */

void template_tree(ui::Layout *layout, bContext *C)
{
  Object *ob = CTX_data_active_object(C);
  if (ob == nullptr) {
    return;
  }

  if (!OB_TYPE_SUPPORT_VGROUP(ob->type)) {
    return;
  }

  ui::Block *block = layout->block();

  ui::AbstractTreeView *tree_view = block_add_view(
      *block, "Vertex Group Tree View", std::make_unique<VertexGroupTreeView>(*ob));

  tree_view->set_context_menu_title("Vertex Group");
  tree_view->set_default_rows(4);
  tree_view->allow_multiselect_items();

  ui::TreeViewBuilder::build_tree_view(*C, *tree_view, *layout);
}

/** \} */

}  // namespace blender::ed::object::vgroup
