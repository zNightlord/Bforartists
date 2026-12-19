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


class GraphKeyToolsystemPanel(Panel):
    bl_space_type = 'DOPESHEET_EDITOR'
    bl_region_type = 'TOOLS'
    bl_category = "Keys"

    # just show when the toolshelf tabs toggle in the view menu is on.
    @classmethod
    def poll(cls, context):
        view = context.space_data
        return view.show_toolshelf_tabs == True



class DOPESHEET_PT_Transform(GraphKeyToolsystemPanel):
    bl_label = "Transform"
    bl_options = {'HIDE_BG', 'DEFAULT_CLOSED'}

    def draw(self, context):
        layout = self.layout

        entries = [            
            OperatorEntry("transform.translate", icon="TRANSFORM_MOVE", props={"release_confirm": True}),
            OperatorEntry("transform.transform", text="Extend", icon='SHRINK_FATTEN', props={"mode": 'TIME_EXTEND'}),
            OperatorEntry("transform.transform", text="Slide", icon='PUSH_PULL', props={"mode": 'TIME_SLIDE'}),
            OperatorEntry("transform.resize",  icon="TRANSFORM_SCALE"),
        ]

        draw_entries(layout, context, entries)


classes = (
    DOPESHEET_PT_Transform,
)


if __name__ == "__main__":  # only for live edit.
    from bpy.utils import register_class
    for cls in classes:
        register_class(cls)
