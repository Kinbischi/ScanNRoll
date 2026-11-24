"""Group the runs held in one profile list for the 2D analysis plots: "compare by: material / run".

`dataAnalysisSetup.load_runs` hands the plots ONE list in which every profile is tagged with its run key
and its material (`profileData.experiment` / `.material`). A plot either pools the whole list or splits it
into groups — one per **material** (the runs of a mix pooled) or one per **run** — and draws one colour per
group. This module names the two modes, forms the groups and assigns the colours, so that a group has the
same colour in every plot: each material has a base colour, and in run mode the runs of a material are
shades of it.

A list without tags (or holding one run) is one group; the plots then look exactly as for a single run.
"""
from dataclasses import dataclass

import numpy as np
from matplotlib import colormaps

from profilePointsClass import profileData

COMPARE_BY: tuple[str, ...] = ("material", "run")  # the grouping modes, as shown on the plots' radio
_TAG_FIELD = {"material": "material", "run": "experiment"}  # mode -> the profileData tag that defines a group
_MATERIAL_COLOURS = colormaps["tab10"].colors  # base colour per material, in order of first appearance
_RUN_SHADE_MAX = 0.55  # run mode: how far a material's last run is lightened towards white (0 = base colour)


@dataclass(frozen=True)
class Group:
    """One group of a comparison: the profiles of one material or of one run."""
    label: str                           # legend label: the material ("W/C 1.375, VMA 0 %") or the run key
    colour: tuple[float, float, float]   # RGB 0-1
    mask: np.ndarray                     # one bool per profile of the list: True = belongs to this group


def run_count(profiles: list[profileData]) -> int:
    """Number of different runs in the list (by their `experiment` tag; an untagged list counts as one)."""
    return len({p.experiment for p in profiles})


def compare_groups(profiles: list[profileData], by: str) -> list[Group]:
    """Split the list into groups by `by` ("material" or "run"), in order of first appearance.

    Every profile belongs to exactly one group. The colours are the same whichever plot asks: material
    i gets the i-th base colour; in run mode the runs of a material get shades of its base colour (the
    first run the base colour itself, later runs lighter).
    """
    if by not in COMPARE_BY:
        raise ValueError(f"compare by one of {COMPARE_BY}, got {by!r}")
    materials = [p.material for p in profiles]
    material_order = list(dict.fromkeys(materials))
    base = {m: _MATERIAL_COLOURS[i % len(_MATERIAL_COLOURS)] for i, m in enumerate(material_order)}
    if by == "material":
        tags = np.array([material_order.index(m) for m in materials])
        return [Group(label=m or "", colour=tuple(base[m]), mask=tags == i)
                for i, m in enumerate(material_order)]

    runs = [p.experiment for p in profiles]
    run_order = list(dict.fromkeys(runs))
    material_of = {run: material for run, material in zip(runs, materials)}  # a run has one material
    tags = np.array([run_order.index(r) for r in runs])
    groups = []
    for i, run in enumerate(run_order):
        siblings = [r for r in run_order if material_of[r] == material_of[run]]  # this material's runs, in order
        shade = _RUN_SHADE_MAX * siblings.index(run) / max(len(siblings) - 1, 1)
        colour = tuple(float(c + (1.0 - c) * shade) for c in base[material_of[run]])
        groups.append(Group(label=run or "", colour=colour, mask=tags == i))
    return groups


def group_index(groups: list[Group]) -> np.ndarray:
    """Per profile, the index of the group it belongs to (from the groups' masks)."""
    index = np.full(groups[0].mask.shape[0], -1, dtype=int)
    for i, group in enumerate(groups):
        index[group.mask] = i
    return index
