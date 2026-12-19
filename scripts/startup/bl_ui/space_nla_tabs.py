# SPDX-License-Identifier: GPL-2.0-or-later

# <pep8 compliant>

import bpy
from bpy.types import Panel

from bl_ui.space_toolsystem_common import (
    Separator,
    OperatorEntry,
    draw_entries,
)


class NLAStripToolsystemPanel(Panel):
    bl_space_type = 'NLA_EDITOR'
    bl_region_type = 'TOOLS'
    bl_category = "Strip"

    # just show when the toolshelf tabs toggle in the view menu is on.
    @classmethod
    def poll(cls, context):
        view = context.space_data
        return view.show_toolshelf_tabs == True



class NLA_PT_Transform(NLAStripToolsystemPanel):
    bl_label = "Transform"
    bl_options = {'HIDE_BG', 'DEFAULT_CLOSED'}

    def draw(self, context):
        layout = self.layout

        entries = [            
            OperatorEntry("transform.translate", icon="TRANSFORM_MOVE", props={"release_confirm": True}),
            OperatorEntry("transform.transform", text="Extend", icon='SHRINK_FATTEN', props={"mode": 'TIME_EXTEND'}),
            OperatorEntry("transform.resize",  icon="TRANSFORM_SCALE"),
        ]

        draw_entries(layout, context, entries)


classes = (
    NLA_PT_Transform,
)


if __name__ == "__main__":  # only for live edit.
    from bpy.utils import register_class
    for cls in classes:
        register_class(cls)
