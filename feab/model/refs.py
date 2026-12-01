"""Which fields of a feature name other objects of the project (a selection, a load case, an analysis, a material, a part, a frame
node or member). The one list: the references of `remove_*` and `rename`, the setup check, the forms and the tree of the window, the
setup markers of the viewer all read it, so a new kind of feature with a field of a known name is understood everywhere."""
from __future__ import annotations

import dataclasses as dc

SELECTION_FIELDS = ("selection", "head", "nut", "slave", "master")       # one selection name (also every `*_selection`)
SELECTION_LIST_FIELDS = ("selections",)
CASE_FIELDS = ("case", "load_case", "preload_case")                       # a load case (of this analysis or of the source)
PART_FIELDS = ("part",)
PART_LIST_FIELDS = ("parts",)
CSYS_FIELDS = ("csys", "orientation")                                    # a coordinate system


def field_role(name: str) -> str:
    """What a feature field names, from the field name: selection, selections, case, analysis, material, part, parts,
    node, member, members, csys or '' (a plain value)."""
    if name in SELECTION_FIELDS or name.endswith("_selection"):
        return "selection"
    for role, names in (("selections", SELECTION_LIST_FIELDS), ("case", CASE_FIELDS), ("analysis", ("source",)),
                        ("material", ("material",)), ("part", PART_FIELDS), ("parts", PART_LIST_FIELDS),
                        ("node", ("node",)), ("member", ("member",)), ("members", ("members",)), ("csys", CSYS_FIELDS)):
        if name in names:
            return role
    return ""


def selection_names(f, edges: bool = True) -> list[str]:
    """Names of the selections a feature uses (its selection fields in the order of the feature, and with `edges` the pairs of
    `edges` of a weld)."""
    out: list[str] = []
    for fld in dc.fields(f):
        v = getattr(f, fld.name, None)
        role = field_role(fld.name)
        if role == "selection" and isinstance(v, str) and v:
            out.append(v)
        elif role == "selections" and isinstance(v, (list, tuple)):
            out += [x for x in v if isinstance(x, str) and x]
        elif edges and fld.name == "edges" and isinstance(v, (list, tuple)):
            out += [x for pair in v if isinstance(pair, (list, tuple)) for x in pair if isinstance(x, str) and x]
    return out
