# SPDX-License-Identifier: GPL-2.0-or-later

# <pep8 compliant>

import bpy
from bpy.types import Panel

from bl_ui.space_toolsystem_common import (
    Separator,
    OperatorEntry,
    draw_entries,
)

from bl_ui.anim_common_tabs import *

class GraphChannelsToolsystemPanel(Panel):
    bl_space_type = 'GRAPH_EDITOR'
    bl_region_type = 'TOOLS'
    bl_category = "Channels"

    # just show when the toolshelf tabs toggle in the view menu is on.
    @classmethod
    def poll(cls, context):
        view = context.space_data
        return view.show_toolshelf_tabs == True

class GraphKeyToolsystemPanel(Panel):
    bl_space_type = 'GRAPH_EDITOR'
    bl_region_type = 'TOOLS'
    bl_category = "Keys"

    # just show when the toolshelf tabs toggle in the view menu is on.
    @classmethod
    def poll(cls, context):
        view = context.space_data
        return view.show_toolshelf_tabs == True


class GRAPH_PT_Group(GraphChannelsToolsystemPanel):
    bl_label = "Group"
    bl_options = {'HIDE_BG', 'DEFAULT_CLOSED'}

    def draw(self, context):
        layout = self.layout

        entries = [            
            OperatorEntry("anim.channels_group", icon="NEW_GROUP"),
            OperatorEntry("anim.channels_ungroup", icon="REMOVE_FROM_ALL_GROUPS"),
        ]

        draw_entries(layout, context, entries)


class GRAPH_PT_Transform(GraphKeyToolsystemPanel):
    bl_label = "Transform"
    bl_options = {'HIDE_BG', 'DEFAULT_CLOSED'}

    def draw(self, context):
        layout = self.layout

        entries = [            
            OperatorEntry("transform.translate", icon="TRANSFORM_MOVE", props={"release_confirm": True}),
            OperatorEntry("transform.transform", text="Extend", icon='SHRINK_FATTEN', props={"mode": 'TIME_EXTEND'}),
            OperatorEntry("transform.rotate", icon="TRANSFORM_ROTATE"),
            OperatorEntry("transform.resize",  icon="TRANSFORM_SCALE"),
        ]

        draw_entries(layout, context, entries)


classes = (ME
    GRAPH_PT_Group,
    GRAPH_PT_Transform,
)


if __name__ == "__main__":  # only for live edit.
    from bpy.utils import register_class
    for cls in classes:
        register_class(cls)
