import logging
import textwrap
from collections.abc import Callable, Iterable
from dataclasses import dataclass, field
from typing import cast

import numpy as np
import pyvista as pv
from plcData import ALL_PLC_COLUMNS, PLC_GROUPS
from profilePointsClass import profileData
from profileProcessingAlgorithms import _is_segment, capture_ids, channel_levels, profile_advance_distances
from vtkmodules.util.numpy_support import numpy_to_vtk
from vtkmodules.vtkCommonDataModel import vtkCellArray
from segmentShape import _SECTION_BODY, _SECTION_RUPTURE

logger = logging.getLogger(__name__)

# Print-path layout (profile units, 1 unit = 0.01 mm), see compute_print_path_and_angle. "snake" folds the long
# along-track strip into rows: straights of PATH_STRAIGHT_LENGTH joined by semicircular U-turns of PATH_TURN_RADIUS
# (each row offset by 2 x radius); "linear" lays every profile along one straight strip (an endless straight).
PATH_TURN_RADIUS = 5000.0      # U-turn radius (50 mm)
PATH_STRAIGHT_LENGTH = 80000   # straight length between U-turns (800 mm)
PATH_LAYOUTS = ("snake", "linear")  # plottingClass(path=...) choices

# Cloud colour per sensor of a three-sensor capture: the same red / blue / green as the 2D cross-section viewer
# (sensorOverlay) and rawProfileViewer.
SENSOR_CLOUD_COLOURS: dict[str, str] = {"centre": "#d62728", "left": "#1f77b4", "right": "#2ca02c"}
# `profileData.pointSensor` code of each sensor in a three-sensor twin's merged cloud (as sensorMerge.SENSOR_CODES)
SENSOR_LAYER_CODES: dict[str, int] = {"centre": 0, "left": 1, "right": 2}
SENSOR_TINT_LAYER = "by sensor"   # preprocessing view: the tick that colours a twin's points by their sensor
# Preprocessing view of a three-sensor capture: one layer per sensor with everything that sensor sees (not only
# the points a merge kept), in the sensor's colour. They are loaded per run, on request — the button
# SENSOR_LOAD_LABEL stands in their place until then (`plottingClass.plot_preprocessing(sensor_views=...)`).
SENSOR_VIEW_LAYERS: dict[str, str] = {"centre": "centre sensor", "left": "left sensor", "right": "right sensor"}
SENSOR_LOAD_LABEL = "load sensor views"
SENSOR_NONE_LABEL = "no side sensors in this run"
SENSOR_VIEW_OWN_CLOUD = ("floor", "filament")   # a one-laser run's own layers that ARE the centre sensor's view

# segmentSection phase codes (set by segmentShape.measure_segment_shape, on KEPT segments only) by display name, in
# along-segment order; the start ramp and the body->rupture shoulder carry no code ("unclassified").
SEGMENT_SECTIONS: dict[str, float] = {"body": _SECTION_BODY, "rupture": _SECTION_RUPTURE}
_SECTION_NAMES: dict[float | None, str] = {code: name for name, code in SEGMENT_SECTIONS.items()}  # code -> name (None / NaN: unclassified)

# The fields only a three-sensor twin carries (`sensorMerge.merge_profiles`; unset on a one-laser run): the
# one-laser values kept beside the merged ones, then what the merge adds. One list for every plot: the "Sensors"
# selector category, the heat map's `mergeValues` button, and what the workbench cells add to their feature lists
# when a twin is among the runs shown (`dataAnalysisSetup.sensor_features`).
SENSOR_FEATURES: tuple[str, ...] = ("areaTopDown", "widthTopDown", "contactWidth", "sideViews", "isLifted",
                                    "mergeMismatch")

# Heat-map feature display: feature -> (group, unit factor, unit label). 1 profile unit = 0.01 mm,
# so lengths scale to mm and areas to mm^2. Features sharing a group share one colour range (clim),
# so paired measures are directly comparable; grouping also sets the button order.
FEATURE_DISPLAY = {
    "widthFlank":       ("width",  0.01, "mm"),
    "widthOuter":       ("width",  0.01, "mm"),
    "heightP95":       ("height", 0.01, "mm"),
    "heightSmooth": ("height", 0.01, "mm"),
    "areaSimpson":      ("area",   1e-4, "mm^2"),
    "areaShoelace":     ("area",   1e-4, "mm^2"),
    # Three-sensor twin only (sensorMerge.merge_profiles; unset on a one-laser run): the one-laser values kept
    # beside the merged ones — same colour groups as their merged counterparts — and what the merge adds.
    "areaTopDown":      ("area",   1e-4, "mm^2"),          # the one-laser areaShoelace of the same profile
    "widthTopDown":     ("width",  0.01, "mm"),            # the one-laser widthOuter of the same profile
    "contactWidth":     ("width",  0.01, "mm"),            # width on which the bead touches the floor
    "sideViews":        ("sideViews", 1.0, ""),            # side sensors the merged outline uses (0, 1 or 2)
    "isLifted":         ("isLifted", 1.0, ""),             # 1 = the bead does not touch the floor here
    "mergeMismatch":    ("mergeMismatch", 0.01, "mm"),     # side vs centre where the outline changes sensor
    # segmentVolume: area-unit * distance-unit -> cm^3 (1e-4 mm^2 * 0.01 mm = 1e-6 mm^3 = 1e-9 cm^3), its own
    # colour group. (sliceVolume, the per-profile slab, is a backend-only field — not shown in any plot.)
    "segmentVolume":    ("segmentVolume", 1e-9, "cm^3"),
    # Run lengths along the print path: profile units -> mm (0.01). Own colour groups (a macro cm-scale
    # length, unlike the mm-scale bead widths). defectLength lives on pure-floor profiles, so it only
    # shows in a floor-category heat-map (`plot_feature_heatmap(..., category="floor")`).
    "segmentLength":    ("segmentLength", 0.01, "mm"),
    "defectLength":     ("defectLength",  0.01, "mm"),
    # Break features of the stepwise plot only (featurePlcTrends computes them per ~1 m belt piece; no profile
    # field, no heat map): breaks per metre of belt and per second of printing.
    "breakDensity":     ("breakDensity",   1.0, "breaks/m"),
    "breakFrequency":   ("breakFrequency", 1.0, "breaks/s"),
    "filamentShare":    ("filamentShare",  1.0, "%"),   # % of the belt covered by filament, per belt piece too
    "massBalance":      ("massBalance",    1.0, "%"),   # filament volume / pumped volume, per belt piece too
    "massBalanceTotal": ("massBalanceTotal", 1.0, "%"),  # the same per run and speed level (all its belt added up)
    # Per-segment shape features (measure_segment_shape), broadcast over the segment. Already in physical
    # units (factor 1.0), each its own colour group. NaN off a rupture / on a too-short segment.
    # Body thinning family: the taper measured on area / width (widthOuter) / height (heightP95) — a rate
    # (%/mm; each its own colour scale) + a steadiness (Spearman, -1..1). In the heat-map selector these six
    # sit behind the `bodyThinning` parent (EXPANDER_GROUPS); in the 2D plots they are ordinary features.
    "segmentBodyAreaThinning":    ("segmentBodyAreaThinning", 1.0, "%/mm"),
    "segmentBodyWidthThinning":   ("segmentBodyWidthThinning", 1.0, "%/mm"),
    "segmentBodyHeightThinning":  ("segmentBodyHeightThinning", 1.0, "%/mm"),
    "segmentBodyAreaSteadiness":  ("segmentBodyAreaSteadiness", 1.0, ""),
    "segmentBodyWidthSteadiness": ("segmentBodyWidthSteadiness", 1.0, ""),
    "segmentBodyHeightSteadiness":("segmentBodyHeightSteadiness", 1.0, ""),
    "segmentCriticalArea":      ("segmentCriticalArea", 1.0, "mm^2"),
    "segmentCriticalWidth":     ("segmentCriticalWidth", 1.0, "mm"),
    "segmentRuptureLength":     ("segmentRuptureLength", 1.0, "mm"),
    "segmentSection":           ("segmentSection", 1.0, ""),   # per-profile phase code (1/2/3); debug view
    "segmentShapeStatus":       ("segmentShapeStatus", 1.0, ""),  # per-segment sort-out reason (0-6); debug view
    # Per-profile 0/1 segmentation flags (share one 0-1 colour group; 1 = filament/segment = high colour):
    # isNotFlat = raw "has filament points", isSegment = in a cleaned segment, isContinuousZone = a stretch
    # printed as continuous filament (an occasional rupture included). Coloured over ALL points so bridged
    # floor-only gaps are visible.
    # In the heat-map selector they sit behind the `segFlags` parent (EXPANDER_GROUPS); in the 2D plots they
    # are ordinary Segment features.
    "isNotFlat":            ("segFlag", 1.0, ""),
    "isSegment":            ("segFlag", 1.0, ""),
    "isContinuousZone":     ("segFlag", 1.0, ""),
    # PLC machine-log channels (joined by timestamp) + derived ones (e.g. pipePressureDifference):
    # each its own colour group, since their magnitudes differ widely. Shown in the PLC's native
    # engineering units (factor 1.0; the unit label is left blank as the units aren't recorded in the CSV).
    **{name: (name, 1.0, "") for name in ALL_PLC_COLUMNS},
    # PLC channels whose real units ARE known -> label them (overrides the blank above). Beyond nicer axis
    # labels, this lets the "keep units" overlay put same-unit features on one real axis: rollerbandSpeed
    # shares m/s with extrusionSpeed, and the pump flows share a convertible flow family (see shared_unit).
    "extrusionSpeed": ("extrusionSpeed", 1.0, "m/s"),  # total pump flow / nozzle area (m/s; comparable to rollerbandSpeed)
    "drawRatio": ("drawRatio", 1.0, ""),               # belt speed / extrusion speed (dimensionless)
    "rollerbandSpeed": ("rollerbandSpeed", 1.0, "m/s"),
    # mortarPumpFlow (read at deposition, like every channel): 0 marks the run-out tail laid down after pump-off,
    # which the per-speed statistics leave out (profileProcessingAlgorithms.printing_mask).
    "mortarPumpFlow": ("mortarPumpFlow", 1.0, "L/min"),
    "viscoPump1_VMAflow": ("viscoPump1_VMAflow", 1.0, "mL/min"),
    "viscoPump2_AcceleratorFlow": ("viscoPump2_AcceleratorFlow", 1.0, "mL/min"),
}

# What each feature IS, in one short line — shown by every plot for the feature selected last (the line above the
# 2D plots, `feature_explanation`; the line under the heat map's title). One entry per FEATURE_DISPLAY key, at most
# EXPLANATION_MAX_CHARS long so it stays one line above a 2D plot; no unit (the axis / colour bar carries it).
EXPLANATION_MAX_CHARS = 110
_AT_DEPOSITION = "when this cross-section left the nozzle"   # every PLC channel is the machine state at deposition
FEATURE_EXPLANATION: dict[str, str] = {
    "widthFlank": "filament width between the feet of its two outermost flanks (steepest slopes of the smoothed profile)",
    "widthOuter": "filament width between its two outermost points (three-sensor twin: of the merged outline)",
    "heightP95": "filament height above the floor: 95th percentile of its points, so a single spike does not count",
    "heightSmooth": "filament height above the floor: highest point of the median-smoothed profile",
    "areaSimpson": "filament cross-section above the floor, by Simpson integration of its height (one-laser runs only)",
    "areaShoelace": "filament cross-section above the floor, as the area of its outline (three-sensor twin: merged outline)",
    "areaTopDown": "cross-section as one laser sees it from above: the undercut below the widest point counts as material",
    "widthTopDown": "width as one laser sees it from above (the one-laser widthOuter of the same profile)",
    "contactWidth": "width on which the bead touches the floor, between the floor contacts the two side sensors see",
    "sideViews": "side sensors the merged outline uses here: 2 = both flanks measured, 0 = the top-down outline alone",
    "isLifted": "1 = the bead does not touch the floor here (a lifted end: the side sensors see under it)",
    "mergeMismatch": "largest height difference between a side sensor and the centre sensor where the outline changes sensor",
    "segmentVolume": "volume of the whole segment: its cross-sections added up along the belt",
    "segmentLength": "length of the segment along the belt (a segment = filament between two gaps)",
    "defectLength": "length of the gap along the belt: bare floor between two pieces of filament",
    "breakDensity": "breaks per metre of belt, one value per belt piece of about 1 m",
    "breakFrequency": "breaks per second of printing, one value per belt piece of about 1 m",
    "filamentShare": "share of the belt covered by filament (the rest is gaps), one value per belt piece of about 1 m",
    "massBalance": "filament volume found on a belt piece of about 1 m / volume pumped for it (100 % = all of it is found)",
    "massBalanceTotal": "filament volume / pumped volume over all the belt of one run on one speed level (the table's number)",
    "segmentBodyAreaThinning": "how the body's cross-section changes along the segment, per mm (negative = it gets thinner)",
    "segmentBodyWidthThinning": "how the body's width changes along the segment, per mm (negative = it gets narrower)",
    "segmentBodyHeightThinning": "how the body's height changes along the segment, per mm (negative = it gets flatter)",
    "segmentBodyAreaSteadiness": "how steadily the body's cross-section changes along the segment (-1 = thinner all the way)",
    "segmentBodyWidthSteadiness": "how steadily the body's width changes along the segment (-1 = narrower all the way)",
    "segmentBodyHeightSteadiness": "how steadily the body's height changes along the segment (-1 = flatter all the way)",
    "segmentCriticalArea": "cross-section where the segment's end rupture begins",
    "segmentCriticalWidth": "outer width where the segment's end rupture begins",
    "segmentRuptureLength": "length of the end rupture, from where it begins to the segment's end (short = abrupt)",
    "segmentSection": "phase of a profile within a kept segment: body or rupture (start ramp and shoulder: none)",
    "segmentShapeStatus": "whether the shape analysis kept the segment, or why not (too short, continuous filament, ...)",
    "isNotFlat": "1 = the profile has filament points (raw: before short gaps are bridged and specks dropped)",
    "isSegment": "1 = the profile belongs to a filament segment (short gaps bridged, specks dropped)",
    "isContinuousZone": "1 = printed as continuous filament here, judged over 1 m of belt (0 = breaking zone)",
    "rollerbandSpeed": f"belt speed {_AT_DEPOSITION}",
    "drawRatio": "belt speed / speed of the material leaving the nozzle: above 1 the belt stretches the filament",
    "extrusionSpeed": "speed of the material leaving the nozzle: total pump flow / nozzle cross-section",
    "mortarPumpFlow": f"flow of the mortar pump {_AT_DEPOSITION} (0 = pump off)",
    "viscoPump1_VMAflow": f"flow of dosing pump 1 (VMA) {_AT_DEPOSITION}",
    "viscoPump2_AcceleratorFlow": f"flow of dosing pump 2 (accelerator) {_AT_DEPOSITION}",
    "pressurePipeStart": f"pressure at the start of the delivery pipe {_AT_DEPOSITION}",
    "pressurePipeEnd": f"pressure at the end of the delivery pipe {_AT_DEPOSITION}",
    "pipePressureDifference": f"pressure drop along the delivery pipe (start - end) {_AT_DEPOSITION}",
    "pressurePrintHead": f"pressure in the print head {_AT_DEPOSITION}",
    "printHeadMixxingSpeed": f"speed of the mixer in the print head {_AT_DEPOSITION}",
    "printHeadTorque": f"torque of the mixer in the print head {_AT_DEPOSITION}",
    "rollerbandHeight": f"height of the belt {_AT_DEPOSITION}",
}


# Heat map: the explanation of the active feature, centred under the title (under the run line when several runs
# are held). Wrapped so it stays clear of the selector column on a narrow window.
_EXPLANATION_WRAP_3D = 72                 # characters per line
_EXPLANATION_FONT_3D = 10                 # font size (as PyVista counts it)
_EXPLANATION_TOP_3D = (0.945, 0.905)      # top of the text (viewport fraction of the height): one run / several runs


def feature_explanation(feature: "str | None") -> str:
    """The one-line explanation of a feature as the 2D plots show it: `<feature> — <what it is>`. Empty for None
    or a feature without an entry in `FEATURE_EXPLANATION`."""
    text = FEATURE_EXPLANATION.get(feature) if feature else None
    return f"{feature} — {text}" if text else ""


# Discrete/categorical features: their values are CODES for distinct categories, not a continuous scale, so
# they are drawn with a distinct-colour (categorical) colormap + a checkbox panel instead of the gradient
# colour bar (a viridis ramp over the codes would imply a false ordering). Map: feature -> {code: label}.
# Codes are assumed contiguous (lo..hi); the palette below colours code `lo+i` with entry i.
CATEGORICAL_FEATURES: dict[str, dict[int, str]] = {
    "segmentShapeStatus":   {0: "kept", 1: "too short", 2: "continuous", 3: "degenerate",
                             4: "tiny body", 5: "erratic width", 6: "thickEndPaperSlip"},
    # Only `segmentShapeStatus` (the sort-out reason) uses the multicolour checkbox grey-out panel — its
    # values are unordered category codes. Everything else (incl. the 0/1 flags, the phase code, and the
    # bodyThinning members) keeps the plain gradient rendering (viridis + colour bar) and is NOT listed here.
}
# Distinct qualitative colours (RGB 0-1), one per category index; entry 0 (green) reads as the "normal" code
# (segmentShapeStatus 0 = kept). Off-category points (NaN) render grey (the LUT's nan_color).
_CATEGORICAL_PALETTE = [
    (0.20, 0.63, 0.17), (0.89, 0.10, 0.11), (0.22, 0.49, 0.72), (1.00, 0.55, 0.00),
    (0.60, 0.31, 0.64), (0.55, 0.34, 0.16), (0.95, 0.80, 0.20), (0.30, 0.75, 0.75),
]
# A categorical feature is shown with a checkbox panel (one toggle per code, coloured to match) in place of
# the gradient colour bar; unchecking a code greys those points out (its code is replaced by NaN when the
# colours are filled in). Slot j always represents the j-th code, so its fixed button colour = palette[j]
# for every feature.
_MAX_CATEGORIES = max(len(v) for v in CATEGORICAL_FEATURES.values())

# Discrete features that keep the gradient but get LABELLED TICKS on the colour bar in place of the numeric ones
# (linear scale mode only), so a colour reads as an exact value instead of being guessed between ticks. Three
# kinds: fixed labels per code; the plateau levels of the run shown (stepwise belt-speed channels, which also pass
# through ramp values between the levels); the distinct values of the run shown (on/off or constant channels),
# when there are at most _MAX_VALUE_TICKS of them — otherwise the bar keeps its numeric ticks.
_TICK_LABELS: dict[str, dict[float, str]] = {
    **{flag: {0.0: "no", 1.0: "yes"} for flag in ("isNotFlat", "isSegment", "isContinuousZone", "isLifted")},
    "segmentSection": {code: name for name, code in SEGMENT_SECTIONS.items()},  # head / body / rupture
    "sideViews": {0.0: "none", 1.0: "one", 2.0: "both"},   # side sensors the merged outline uses
}
_TICK_LEVEL_FEATURES = frozenset({"rollerbandSpeed", "drawRatio"})
_TICK_VALUE_FEATURES = frozenset({"mortarPumpFlow", "printHeadMixxingSpeed",
                                  "rollerbandHeight", "viscoPump1_VMAflow", "viscoPump2_AcceleratorFlow"})
_MAX_VALUE_TICKS = 6  # more distinct values than this -> numeric ticks (labels would crowd the bar)

# Heat-map colour-scale modes, cycled live by the scale button (see plottingClass._add_scale_button).
# "linear" (default) keeps the full min-max range; the others tame an outlier that would otherwise
# squash every smaller value into one end of the colormap. (Ignored for CATEGORICAL_FEATURES.)
_SCALE_MODES = ("linear", "log", "clip", "rank")
CLIP_PERCENTILES = (2.0, 98.0)  # "clip" mode maps this percentile range to the colormap (outliers saturate)

# How a heat-map cloud stores its colours. Every feature is ONE value per profile, so a point does not carry
# every feature's value: it carries the row number of its profile, and the scalar being coloured is filled
# in from that run's per-profile table whenever the feature, the scale mode or the run changes
# (`plottingClass._fill_values`). That keeps a run's clouds small enough to prebuild several runs.
_INDEX_ARRAY = "profileIndex"  # per-point array: row of the run's value tables the point belongs to (= its profile)
_VALUE_ARRAY = "value"         # per-point array: the scalar coloured right now (value, rank or masked category code)

# Heat-map point set per feature: the unified heat-map prebuilds one cloud per distinct point set and
# swaps the visible one when the active feature changes. These features live on floor/gap profiles (no
# filament points) so they are coloured over ALL points; every other feature colours the filament points.
# `segmentSection` (phase) and `segmentShapeStatus` (sortout) colour the filament points like the other segment
# features: coloured over all points, a segment's floor took its colour too and blended into the floor-only
# profiles around it, so a segment's start could not be told from the gap before it (2026-12).
_ALL_POINT_FEATURES = frozenset({"isSegment", "isNotFlat", "isContinuousZone", "defectLength"})


def _feature_pointset(feature: str) -> "str | None":
    """Which points a feature is coloured on: None = all points, "profile" = filament points."""
    return None if feature in _ALL_POINT_FEATURES else "profile"


# Heat-map selector "expander" groups: a parent button (left panel) that, when active, reveals its member
# features as a plain-gradient radio sub-panel at the bottom-centre. Each member is rendered exactly like a
# normal gradient feature — same green/grey button style and its own colour scale — NOT the categorical
# grey-out panel (which stays exclusive to segmentShapeStatus, the only CATEGORICAL_FEATURES member; that
# path rebuilds a mask on every toggle and is laggier). The members are ordinary features elsewhere: the 2D
# plots list them individually under their category (Segment / Sensors; they are in SELECTOR_CATEGORIES); only
# the 3D heat-map selector collapses each group to its parent button. Member order here sets the sub-panel's
# top-to-bottom order.
EXPANDER_GROUPS: dict[str, tuple[str, ...]] = {
    "bodyThinning": ("segmentBodyAreaThinning", "segmentBodyWidthThinning", "segmentBodyHeightThinning",
                     "segmentBodyAreaSteadiness", "segmentBodyWidthSteadiness", "segmentBodyHeightSteadiness"),
    "segFlags": ("isNotFlat", "isSegment", "isContinuousZone"),
    "mergeValues": SENSOR_FEATURES,   # a three-sensor twin's own fields: one button instead of six rows
}
_MEMBER_TO_PARENT = {m: p for p, members in EXPANDER_GROUPS.items() for m in members}
_MAX_MEMBERS = max(len(v) for v in EXPANDER_GROUPS.values())
# Short sub-panel button labels (member -> label; a member without one shows its own name, as the three-sensor
# fields do); the parent button itself carries the group name.
_MEMBER_LABEL = {
    "segmentBodyAreaThinning": "areaThinning", "segmentBodyWidthThinning": "widthThinning",
    "segmentBodyHeightThinning": "heightThinning", "segmentBodyAreaSteadiness": "areaSteadiness",
    "segmentBodyWidthSteadiness": "widthSteadiness", "segmentBodyHeightSteadiness": "heightSteadiness",
    "isNotFlat": "notFlat", "isSegment": "isSeg", "isContinuousZone": "contZone",
}


def _method_label(feature: str) -> str:
    """Short button label for a paired feature: the method suffix after its colour-group name
    (widthFlank -> 'flank', areaSimpson -> 'simpson'), or the full name when it has no such prefix."""
    group = FEATURE_DISPLAY[feature][0]
    if feature.lower().startswith(group.lower()) and len(feature) > len(group):
        suffix = feature[len(group):]
        return suffix[0].lower() + suffix[1:]
    return feature


def _selector_tokens(feats: list[str]) -> list[str]:
    """Collapse expander-group members in `feats` to a single parent token at the first member's position,
    leaving non-member features unchanged. Used only by the 3D heat-map selector so a group of members
    (e.g. the bodyThinning family) shows as ONE parent button that reveals its members at the bottom-centre."""
    tokens: list[str] = []
    seen: set[str] = set()
    for f in feats:
        parent = _MEMBER_TO_PARENT.get(f)
        if parent is None:
            tokens.append(f)
        elif parent not in seen:
            seen.add(parent)
            tokens.append(parent)
    return tokens


# Feature-selector button-panel categories (grouping + headers only; independent of the FEATURE_DISPLAY
# colour groups and the point-set groups above). Features not in any list fall under "Other". Public so the
# 2D feature-comparison selector (featureComparison.py) groups identically — single source of truth (§11).
SELECTOR_CATEGORIES: tuple[tuple[str, tuple[str, ...]], ...] = (
    ("Geometry", ("widthFlank", "widthOuter", "heightP95", "heightSmooth", "areaSimpson", "areaShoelace")),
    # NOTE the body-thinning members and the 0/1 flags are listed here individually (so the 2D plots group
    # them under Segment), but the 3D heat-map selector collapses each EXPANDER_GROUP to a single parent
    # button (bodyThinning / segFlags / mergeValues) via `_selector_tokens`. Member ORDER here places the parent
    # button.
    ("Segment", ("segmentVolume", "segmentLength", "defectLength",                    # run aggregates (top row)
                 "breakDensity", "breakFrequency", "filamentShare", "massBalance",     # per belt piece (stepwise only)
                 "massBalanceTotal",                                                   # per run and level (stepwise only)
                 "segmentBodyAreaThinning", "segmentBodyWidthThinning", "segmentBodyHeightThinning",       # body thinning \
                 "segmentBodyAreaSteadiness", "segmentBodyWidthSteadiness", "segmentBodyHeightSteadiness",  # + steadiness -> bodyThinning parent
                 "segmentCriticalArea", "segmentCriticalWidth", "segmentRuptureLength",  # rupture phase
                 "isNotFlat", "isSegment", "isContinuousZone",  # seg flags -> segFlags parent
                 "segmentShapeStatus", "segmentSection")),                            # debug: sortout / phase
    # a three-sensor twin's own fields (unset on a one-laser run); in the 3D heat-map selector they sit behind
    # the `mergeValues` parent button
    ("Sensors", SENSOR_FEATURES),
    ("PLC", ALL_PLC_COLUMNS),
)

# Selector UI overrides, decoupled from the FEATURE_DISPLAY colour groups (which set each feature's heat-map
# clim). feature -> (row group, short button label): features in the same row group render on ONE row
# `rowlabel [btn:label] [btn:label] …` (like the width/area pairs) but keep their OWN colour scale. Used to
# pack the many segment-shape features into per-phase rows so the panel doesn't overflow the window.
FEATURE_UI: dict[str, tuple[str, str]] = {
    "segmentVolume":            ("runs", "seg vol"),     # run aggregates -> top row of the Segment category
    "segmentLength":            ("runs", "seg len"),
    "defectLength":             ("runs", "defect"),
    "bodyThinning":             ("body", "Thinning"),      # parent token -> expands to the thinning/steadiness members ("body" is the row label)
    "segmentCriticalArea":      ("rupture", "critArea"),   # cross-section at the rupture start
    "segmentCriticalWidth":     ("rupture", "critWidth"),  # outer width at the same rupture profile
    "segmentRuptureLength":     ("rupture", "length"),     # (did it rupture at all? -> `sortout`, status 6)
    "segFlags":                 ("debug", "segFlags"),    # parent token -> expands to notFlat/isSeg/contZone
    "mergeValues":              ("merge", "values"),      # parent token -> expands to the three-sensor twin's fields
    "segmentShapeStatus":       ("debug", "sortout"),     # per-segment sort-out reason (0-6)
    "segmentSection":           ("debug", "phase"),       # per-profile phase code (1/2/3)
}
# PLC channels are packed a few per row with short labels so the (many) channels don't overflow the panel.
_PLC_LABEL: dict[str, str] = {
    "mortarPumpFlow": "mortarFlow", "pressurePipeEnd": "pPipeEnd", "pressurePipeStart": "pPipeStart",
    "pressurePrintHead": "pPrintHead", "printHeadMixxingSpeed": "mixSpeed", "printHeadTorque": "torque",
    "rollerbandHeight": "rbHeight", "rollerbandSpeed": "rbSpeed", "viscoPump1_VMAflow": "visco1",
    "viscoPump2_AcceleratorFlow": "visco2", "pipePressureDifference": "pPipeDiff",
    "drawRatio": "drawRatio",
}
_PLC_PER_ROW = 2       # PLC channels packed this many per selector row
_SELECTOR_CHAR_PX = 11  # approx px per character (button labels, font 10) for sizing each row's button pitch
_RUN_LABEL_CHAR_PX = 13  # px per character reserved for a run label (font 10; run keys are capital-heavy, so wider)


def group_by_category(keys: "tuple[str, ...] | list[str]") -> list[tuple[str, list[str]]]:
    """Group `keys` under the SELECTOR_CATEGORIES headers (category member order within each; empty
    categories skipped), with any unlisted key collected under a trailing 'Other'. Shared grouping for
    the 2D selector panels (featureComparison + featurePlcTrends), matching the 3D heat-map layout."""
    present = set(keys)
    listed = {m for _, members in SELECTOR_CATEGORIES for m in members}
    groups: list[tuple[str, list[str]]] = []
    for name, members in SELECTOR_CATEGORIES:
        members_present = [m for m in members if m in present]
        if members_present:
            groups.append((name, members_present))
    other = [k for k in keys if k not in listed]
    if other:
        groups.append(("Other", other))
    return groups


@dataclass
class _HeatmapRun:
    """One run's prebuilt heat map: its clouds (one per point set, each with its mapper and actor) and the
    per-profile tables their colours are filled from. Only the active run's actor is visible."""
    label: str                                    # run key, shown on the run selector ("" for an untagged list)
    material: str                                 # material label, shown in the title next to the run
    clouds: dict = field(default_factory=dict)    # point set -> cloud (points + _INDEX_ARRAY + _VALUE_ARRAY)
    mappers: dict = field(default_factory=dict)   # point set -> the cloud's mapper
    actors: dict = field(default_factory=dict)    # point set -> the cloud's actor
    luts: dict = field(default_factory=dict)      # point set -> the mapper's gradient lookup table
    values: dict = field(default_factory=dict)    # feature -> per-profile value in display units (NaN = unset)
    ranks: dict = field(default_factory=dict)     # feature -> per-profile dense rank 0-1 among the profiles drawn
    clim: dict = field(default_factory=dict)      # feature -> {scale mode: [lo, hi] or None}, of this run alone
    filled: dict = field(default_factory=dict)    # point set -> what its _VALUE_ARRAY holds now (see `_fill_values`)
    ticks: dict = field(default_factory=dict)     # discrete feature -> {value: label} for the colour bar (`_discrete_ticks`)


@dataclass
class _PreprocessingRun:
    """One run of the preprocessing view (`plottingClass.plot_preprocessing`): its name for the run buttons and
    the title, and the box enclosing its layers."""
    label: str      # run key ("" for an untagged list)
    material: str   # material label, shown in the title next to the run
    bounds: tuple   # (xmin, xmax, ymin, ymax, zmin, zmax) of its actors
    path_points: list = field(default_factory=list, repr=False)  # its print path (one point per profile) and
    rotations: list = field(default_factory=list, repr=False)    # tilts: where a layer added later is drawn
    sensor_views: "bool | None" = None  # its sensor-view layers: None = not asked for, True = loaded, False = none


class plottingClass:
    def __init__(self, profiles: "list[profileData] | None" = None, voxel_size: float | None = None,
                 path: str = "snake"):
        """Build the 3D print path from the profiles' physical along-track advance (see
        profile_advance_distances). `profiles` must be the same list (order/length) later passed to
        `plot()`, so each profile lands at its path point. Prefer the processed (PLC-joined) profiles,
        which carry `rollerbandSpeedAtScan`; without it the layout falls back to a uniform gap. A list holding
        several runs lays each run out from the origin. `profiles` may be left out when only the heat map
        is drawn: `plot_feature_heatmap` lays out every run it is given itself.

        `path` picks the layout (PATH_LAYOUTS): "snake" (default) folds the strip into rows joined by U-turns;
        "linear" lays every profile along one straight strip (no segment is bent around a turn, but the strip
        is very long and thin, so zoom in along it).

        `voxel_size` (default None = off) downsamples the dense clouds to one point per cube of a 3-D
        grid — cube edge = `voxel_size` in profile units (1 unit = 0.01 mm) — cutting the point count
        (and overdraw/memory) to keep large sets responsive. It bins all axes INCLUDING height, so it
        is not a uniform on-screen spacing: steep features (filament flanks) keep points stacked
        ~`voxel_size` apart in height. Off ⇒ renders identically to before.
        """
        if path not in PATH_LAYOUTS:
            raise ValueError(f"path must be one of {PATH_LAYOUTS}, got {path!r}")
        self.plotter = pv.Plotter(window_size=[1280, 860])  # roomy default so the tall left feature panel fits
        self._voxel_size = voxel_size
        # "linear" = the snake with an endless straight (it never turns): one straight strip along +z
        self._straight_length = PATH_STRAIGHT_LENGTH if path == "snake" else np.inf
        self.pathPoints: list = []          # one path point per profile of `profiles` (empty without profiles)
        self.rotation_matrices: list = []   # one tilt rotation per profile
        if profiles is not None:
            self.pathPoints, self.rotation_matrices = _path_and_rotations(profiles, self._straight_length)

    def _maybe_voxel(self, cloud: "pv.DataSet") -> "pv.DataSet":
        """Downsample a point cloud to one point per `self._voxel_size` voxel (off when None).

        Bins points on a grid and keeps the first point in each occupied voxel. `extract_points`
        carries every point-data array along, so a heat-map cloud's per-feature scalars stay aligned.

        The 3-D voxel index is flattened to a single int64 key (a bijection via `ravel_multi_index`)
        so uniqueness is a fast 1-D sort instead of a 3-column lexsort. Output is identical to the
        row-wise `np.unique(axis=0)` — same first point per voxel — because the flatten is one-to-one
        and `np.unique(return_index=True)` returns first occurrences. Falls back to the row-wise
        unique in the pathological case where the flattened index space would overflow int64.
        """
        if not self._voxel_size or cloud.n_points == 0:
            return cloud
        key = np.floor(cloud.points / self._voxel_size).astype(np.int64)
        key -= key.min(axis=0)  # shift to a non-negative grid so ravel_multi_index is valid
        dims = key.max(axis=0) + 1
        if int(dims[0]) * int(dims[1]) * int(dims[2]) < 2**63:  # flat index fits -> fast 1-D unique
            flat = np.ravel_multi_index((key[:, 0], key[:, 1], key[:, 2]), dims)
            _, idx = np.unique(flat, return_index=True)
        else:  # pathological extent: exact row-wise fallback
            _, idx = np.unique(key, axis=0, return_index=True)
        return cast("pv.DataSet", cloud.extract_points(np.sort(idx)))

    def show(self):
        widget = self.plotter.add_camera_orientation_widget()
        try:  # default anchor is upper-right, which now clashes with the sub-panels -> move it to upper-left
            widget.GetRepresentation().AnchorToUpperLeft()
        except AttributeError:
            pass
        self.plotter.show()

    def plot(self, profiles: list[profileData], plotSubject:str, colour:str, size: int = 5,
             profile_step: int = 1, point_step: int = 1, flat_colour: str | None = None,
             category: str | None = None, spheres: bool = False,
             section: str | None = None, sensor: int | None = None) -> "object | None":
        """Add one subject to the 3D scene: "profile", "baseline", "zeroBaseline",
        "widthFlankPoints" (slope-peak method, uses `widthFlankIdx`), or "widthOuterPoints" (outer-filament-
        point method, uses `widthOuterIdx`).

        profile_step / point_step subsample the dense "profile" cloud so interaction
        stays responsive on very large datasets: plot every profile_step-th profile and
        every point_step-th point. Both default to 1 (plot everything) and only affect
        "profile". size / spheres set point size and sphere rendering for the point subjects
        (enlarge + spheres=True on the width markers so the chosen points stand out).

        flat_colour (profiles only): if set, gap profiles (not in a cleaned filament segment,
        `~isSegment`) are drawn in this colour and the rest in
        `colour`; if None, every profile uses `colour`.

        category (profiles only): "floor" or "profile" draws only points of that category
        (uses `floorMask`); None draws all points. Call twice with different category +
        colour to show floor vs filament in two colours.

        section (profiles only): "body" or "rupture" draws only the profiles in that segment
        phase (their `segmentSection` code, see SEGMENT_SECTIONS; only KEPT segments carry one), and
        "unclassified" the profiles with no phase code; None draws every profile. Combine with
        category="profile" for that phase's filament points.

        sensor (profiles only): draw only the points a three-sensor twin took from that sensor (their
        `pointSensor` code: 0 centre, 1 left, 2 right); a profile without `pointSensor` draws nothing then.

        Returns the added actor (or a list of actors for the two-colour `flat_colour` case, or None if
        nothing was drawn) so the caller can toggle its visibility, e.g. via `add_layer_toggles`.
        """
        if len(self.pathPoints) != len(profiles):
            raise ValueError("plot() needs the plottingClass to be created with the same profile list "
                             f"(it has a path for {len(self.pathPoints)} profiles, got {len(profiles)})")
        match plotSubject:
            case "profile":
                if flat_colour is None:
                    return self.add_3d_points_to_plot(
                        get_profile_points_for_plot(profiles, profile_step, point_step, category=category,
                                                    section=section, sensor=sensor), colour, size)
                actors = [
                    self.add_3d_points_to_plot(
                        get_profile_points_for_plot(profiles, profile_step, point_step, want_flat=False, category=category,
                                                    section=section), colour, size),
                    self.add_3d_points_to_plot(
                        get_profile_points_for_plot(profiles, profile_step, point_step, want_flat=True, category=category,
                                                    section=section), flat_colour, size),
                ]
                return [a for a in actors if a is not None]
            case "baseline":
                return self.add_lines_to_plot(line_points_from_floorSides(profiles), colour)
            case "zeroBaseline":
                # flat z = 0 reference on each profile (the uniform leveling target)
                return self.add_lines_to_plot(line_points_from_zero(profiles), colour)
            case "widthFlankPoints":
                # slope-peak width method: mark the two flank-foot points (from `widthFlankIdx`)
                return self.add_3d_points_to_plot(width_point_arrays(profiles, "widthFlankIdx"), colour, size, spheres=spheres)
            case "widthOuterPoints":
                # filament-edge width method: mark the two outer filament points (from `widthOuterIdx`)
                return self.add_3d_points_to_plot(width_point_arrays(profiles, "widthOuterIdx"), colour, size, spheres=spheres)
        return None

    def add_3d_points_to_plot(self, points: list, colour: str = 'green', point_size: int = 5,
                              spheres: bool = False) -> "object | None":
        # Collect every profile's transformed points and add them as a single actor, placed along the
        # shared physical print path (self.pathPoints, built in __init__). One add_points call instead
        # of one per profile is far faster for many profiles. Returns the actor (None if no points).
        transformed = []
        for i, prof in enumerate(points):
            if prof.shape[0] > 0:
                prof = prof @ self.rotation_matrices[i].T  # rotate to match path direction
                transformed.append(self.pathPoints[i] + prof)

        if transformed:
            cloud = pv.PolyData(np.vstack(transformed))
            if not spheres:  # dense cloud: downsample; markers (spheres) stay full so both show
                cloud = self._maybe_voxel(cloud)
            return self.plotter.add_points(cloud, color=colour, point_size=point_size, render_points_as_spheres=spheres)
        return None

    def add_lines_to_plot(self, linePoints: list, colour: str = 'green') -> "object | None":
        # Collect every line's two transformed endpoints and add them all as a single mesh, placed
        # along the shared physical print path. One add_mesh call is far faster for many profiles.
        # Returns the line actor (None if there were no lines).
        endpoints = []
        for i in range(len(linePoints)):
            rot_matrix = self.rotation_matrices[i]
            p0 = np.asarray(linePoints[i][0], dtype=float) @ rot_matrix.T + self.pathPoints[i]  # rotate + translate to path
            p1 = np.asarray(linePoints[i][1], dtype=float) @ rot_matrix.T + self.pathPoints[i]
            endpoints.append(p0)
            endpoints.append(p1)

        if endpoints:
            # points ordered as segment pairs (p0, p1, p0, p1, ...) -> one line per pair
            lines = pv.line_segments_from_points(np.array(endpoints))
            return self.plotter.add_mesh(lines, color = colour, line_width=5)
        return None

    def add_layer_toggles(self, layers: "list[tuple]", size: int = 26, gap: int = 10,
                          other_runs: "tuple[list[tuple], ...] | list[list[tuple]]" = ()) -> None:
        """Add a left-edge checkbox per named layer to show/hide it live (independent multi-select).

        `layers`: list of `(label, actors, colour, initial_on[, covers[, tints]])` —
        `actors` is one actor or a list of actors (as returned by `plot`; `None` entries are ignored), `colour`
        tints the label to match the layer, and `initial_on` sets both the checkbox and the actors' initial
        visibility. The optional `covers` (actor or list) are another layer's actors that this layer redraws
        in its own colour (the same points, e.g. a segment phase over its stretch of the filament): they are
        hidden while this layer is shown, since two coincident clouds z-fight (flicker as the camera moves).
        The optional `tints` are `(actor, colour)` pairs of OTHER layers' actors: while this layer is ticked each
        of them is drawn in that colour, otherwise in its own — a recolouring in place, with no points of its own.
        Bottom-anchored on the left edge (below the camera-orientation gizmo). Needs a live interactor
        (interactive window only).

        `other_runs`: the same layers of further runs — one list per run, in the same order as `layers` (labels,
        colours and `initial_on` are taken from `layers`). Their actors are prebuilt but hidden: the checkboxes
        act on ONE run at a time, `layers` at first; `_show_layer_run` switches to another.
        """
        x, n = 12, len(layers)
        self._toggle_buttons = []  # keep the widget refs alive for the lifetime of the plotter
        self._toggle_labels = []   # the checkboxes' text labels, in the same order
        self._layer_labels = [label for label, *_ in layers]
        self._layer_on = [bool(on) for _, _, _, on, *_ in layers]   # per layer: its checkbox state (all runs)
        # per run, per layer: {"actors", "covers"}; read by _apply_layer_visibility
        self._layer_sets = [[{"actors": _actor_list(actors), "covers": _actor_list(more[0] if more else None),
                              "tints": [(actor, _actor_colour(actor), pv.Color(colour).float_rgb)
                                        for actor, colour in (more[1] if len(more) > 1 else [])]}
                             for _, actors, _, _, *more in run_layers] for run_layers in (layers, *other_runs)]
        self._layer_run = 0        # the run whose layers are shown
        for j, (label, _, colour, on, *_) in enumerate(layers):
            y = 12 + (n - 1 - j) * (size + gap)  # first layer highest
            widget = self.plotter.add_checkbox_button_widget(
                self._make_toggle_callback(j), value=on,
                position=(x, y), size=size, color_on="green", color_off="grey")
            self._toggle_buttons.append(widget)
            # shadow keeps a pale label (yellow / grey) legible against a light background
            self._toggle_labels.append(self.plotter.add_text(label, position=(x + size + 6, y + 4), font_size=12,
                                                             color=colour, shadow=True))
        self._apply_layer_visibility()

    def _make_toggle_callback(self, index: int):
        """Click handler for one layer checkbox: show/hide that layer (and un-hide what it covered)."""
        def callback(state: bool) -> None:
            self._layer_on[index] = state
            self._apply_layer_visibility()
            self.plotter.render()
        return callback

    def _apply_layer_visibility(self) -> None:
        """Show each layer's actors iff they belong to the run shown, the layer is on and no shown layer covers
        them."""
        for run, layers in enumerate(self._layer_sets):
            shown = run == self._layer_run
            covered = {id(a) for layer, on in zip(layers, self._layer_on) if on for a in layer["covers"]}
            colours: dict = {}   # actor id -> (actor, colour): its own, or the tint of a ticked layer that recolours it
            for layer, on in zip(layers, self._layer_on):
                for a in layer["actors"]:
                    a.SetVisibility(shown and on and id(a) not in covered)
                for a, own_colour, tint in layer.get("tints", ()):   # recolour in place while the layer is ticked
                    if on or id(a) not in colours:
                        colours[id(a)] = (a, tint if on else own_colour)
            for a, colour in colours.values():
                a.GetProperty().SetColor(*colour)

    def _show_layer_run(self, index: int) -> None:
        """Show another prebuilt run's layers in place of the current one, keeping the layer checkboxes and the
        camera. Only visibility changes — nothing is rebuilt."""
        if index == self._layer_run or not 0 <= index < len(self._layer_sets):
            return
        self._layer_run = index
        self._run_index, self._run = index, self._runs[index]
        self._update_sensor_controls()
        self._apply_layer_visibility()
        self._set_run_label()
        self.plotter.render()

    def plot_preprocessing(self, runs: "Iterable[tuple[list[profileData], list[profileData]]]",
                           profile_step: int = 1, point_step: int = 1,
                           sensor_views: "Callable[[str], dict[str, list[profileData]] | None] | None" = None
                           ) -> None:
        """The preprocessing view: what the processing did to each profile, as layers a left-edge checkbox shows
        or hides — the raw cloud (before levelling), each profile's floor baseline and the z = 0 reference, the
        floor and the filament points (after levelling; together they are the processed cloud), the segment
        phases body / rupture over the filament, and the two width markers.

        `runs` yields one (raw, processed) pair of profile lists per run — `raw` the same profiles before the
        levelling (`profileProcessingAlgorithms.unlevel_profiles`), index-aligned with `processed`. Only one
        run's points need to be in memory at once: each run is turned into its layers and then released. With
        several runs every run is prebuilt and ONE is shown at a time; "run" buttons (bottom right) switch
        between them at once, keeping the layer checkboxes and the camera. Each run is laid out from the origin.
        The layers of several runs take a lot of memory, so the caller thins the runs (every n-th profile; see
        `dataAnalysisSetup.iter_runs_with_raw`). `profile_step` / `point_step` subsample the clouds as in `plot`.
        Interactive-window only (buttons need a live VTK interactor).

        `sensor_views` (three-sensor captures): a function that returns, for a run's key, what each of its
        sensors sees — `{"left": profiles, "right": profiles}`, for a three-sensor twin also `"centre": profiles`
        — in the run's levelled frame, index-aligned with the run's profiles as given here (an empty profile
        where there is nothing to draw); or None for a run without side sensors. With it the view gets a button
        "load sensor views" at the top of the layer column: pressed, it loads them for the run shown and puts
        the ticks "centre sensor" / "left sensor" / "right sensor" in its place (`_load_sensor_views`). Nothing
        is read before that, per run (`dataAnalysisSetup.sensor_view_loader`).
        """
        layer_sets: list[list[tuple]] = []
        self._runs = []
        self._sensor_views = sensor_views
        self._sensor_point_step = point_step
        for raw, processed in runs:  # one run at a time: its points are only needed while its layers are built
            if not processed:
                continue
            self.pathPoints, self.rotation_matrices = _path_and_rotations(processed, self._straight_length)
            layers = self._preprocessing_layers(raw, processed, profile_step, point_step,
                                                sensor_layers=sensor_views is not None)
            actors = [a for _, drawn, *_ in layers for a in _actor_list(drawn)]
            if not actors:  # a run without a single point to draw is left out
                continue
            layer_sets.append(layers)
            self._runs.append(_PreprocessingRun(label=processed[0].experiment or "",
                                                material=processed[0].material or "",
                                                bounds=_union_bounds([a.GetBounds() for a in actors]),
                                                path_points=self.pathPoints, rotations=self.rotation_matrices))
        if not layer_sets:
            return  # nothing to draw
        if not any(layer[5] for layers in layer_sets for layer in layers if layer[0] == SENSOR_TINT_LAYER):
            # no three-sensor twin among the runs: the view has no "by sensor" tick (as before)
            layer_sets = [[layer for layer in layers if layer[0] != SENSOR_TINT_LAYER] for layers in layer_sets]
        self._run_index, self._run = 0, self._runs[0]
        self.add_layer_toggles(layer_sets[0], other_runs=layer_sets[1:])
        if sensor_views is not None:
            self._add_sensor_loader()
        if len(self._runs) > 1:  # frame the largest run, so no run is cut off when the runs are switched
            self.plotter.camera_position = self.plotter.get_default_cam_pos()  # the view a first render would pick
            self.plotter.reset_camera(bounds=_union_bounds([run.bounds for run in self._runs]))
            self._add_run_selector(base_y=12, on_select=self._show_layer_run)
            if self.plotter.iren is not None:  # keep the run buttons pinned to the right edge on resize
                self.plotter.iren.add_observer("ConfigureEvent", self._on_preprocessing_resize)
        self._set_run_label()

    def _preprocessing_layers(self, raw: list[profileData], processed: list[profileData],
                              profile_step: int, point_step: int, sensor_layers: bool = False) -> list[tuple]:
        """One run's preprocessing layers as `add_layer_toggles` takes them — (label, actor(s), label colour,
        shown at start[, actor(s) it replaces while shown]) — drawn on the current print path. Floor + filament
        are on at the start. `sensor_layers` puts the three sensor-view layers first (at the top of the column):
        empty here, they are filled when their run's sensor views are loaded (`_load_sensor_views`)."""
        step = {"profile_step": profile_step, "point_step": point_step}
        # A three-sensor twin's points know their sensor (`pointSensor`): its floor and filament are then drawn as
        # one cloud per sensor, so the "by sensor" tick can recolour them in place — no second copy of the points
        # (a copy per sensor does not fit in memory for one run in full). A one-laser run has one cloud each.
        twin = any(p.pointSensor is not None for p in processed[:: max(1, len(processed) // 200)])
        codes: dict = SENSOR_LAYER_CODES if twin else {None: None}
        tints: list[tuple] = []   # (actor, the colour "by sensor" gives it)

        def clouds(colour: str, **filters) -> list:
            """The processed points passing `filters`, as one actor per sensor (one in all for a one-laser run)."""
            actors = []
            for name, code in codes.items():
                actor = self.plot(processed, "profile", colour, sensor=code, **filters, **step)
                if actor is not None:
                    actors.append(actor)
                    if name is not None:
                        tints.append((actor, SENSOR_CLOUD_COLOURS[name]))
            return actors

        # the filament in three parts by segment phase (segmentSection; only shape-analysed segments have one), so
        # each phase layer can recolour its own stretch: while shown, it replaces that green part (overlapping
        # copies would flicker)
        parts = {section: clouds("green", category="profile", section=section)
                 for section in ("unclassified", "body", "rupture")}
        floor = clouds("saddlebrown", category="floor")
        views = [(label, None, SENSOR_CLOUD_COLOURS[name], False) for name, label in SENSOR_VIEW_LAYERS.items()]
        return [
            *(views if sensor_layers else []),
            ("raw", self.plot(raw, "profile", "grey", **step), "grey", False),
            ("baseline", self.plot(processed, "baseline", "red"), "red", False),
            ("z=0 ref", self.plot(processed, "zeroBaseline", "yellow"), "yellow", False),
            ("floor", floor, "saddlebrown", True),
            ("filament", [actor for part in parts.values() for actor in part], "green", True),
            # segment phases: shown with "filament" on, the rest (start ramp, shoulder, unanalysed segments) stays
            # green; untick "filament" for the phases alone
            ("body", self.plot(processed, "profile", "royalblue", category="profile", section="body", **step),
             "royalblue", False, parts["body"]),
            ("rupture", self.plot(processed, "profile", "crimson", category="profile", section="rupture", **step),
             "crimson", False, parts["rupture"]),
            ("width flank", self.plot(processed, "widthFlankPoints", "red", size=15, spheres=True), "red", False),
            ("width outer", self.plot(processed, "widthOuterPoints", "blue", size=15, spheres=True), "blue", False),
            # no points of its own: while ticked, the floor and filament clouds of a three-sensor twin take their
            # sensor's colour (centre red, left blue, right green); empty for a one-laser run
            (SENSOR_TINT_LAYER, None, "dimgrey", False, None, tints),
        ]

    def _on_preprocessing_resize(self, *args) -> None:
        """ConfigureEvent handler of the preprocessing view: keep the run buttons at the right window edge."""
        self._reposition_run_selector()
        self.plotter.render()

    # --- the sensors of a three-sensor capture, each with everything it sees: loaded per run, on request -------
    def _add_sensor_loader(self, size: int = 26, gap: int = 10) -> None:
        """The button "load sensor views" of the preprocessing view. It stands in the lowest of the three
        sensor ticks' places (the top of the layer column, right above the next layer) as long as the run shown
        has no sensor views loaded."""
        slot = max(self._layer_labels.index(label) for label in SENSOR_VIEW_LAYERS.values())
        x, y = 12, 12 + (len(self._layer_labels) - 1 - slot) * (size + gap)
        self._sensor_button = self.plotter.add_checkbox_button_widget(
            self._load_sensor_views, value=False, position=(x, y), size=size, color_on="orange", color_off="grey")
        self._sensor_label = self.plotter.add_text(SENSOR_LOAD_LABEL, position=(x + size + 6, y + 4), font_size=12,
                                                   color="dimgrey", shadow=True)
        self._update_sensor_controls()

    @staticmethod
    def _set_checkbox_shown(button: object, label: object, shown: bool) -> None:
        """Show or hide one checkbox with its label (hidden: not drawn and not clickable, see
        `_hide_one_checkbox`)."""
        button.GetRepresentation().SetVisibility(shown)  # type: ignore[attr-defined]
        (button.On if shown else button.Off)()           # type: ignore[attr-defined]
        if label is not None:
            label.SetVisibility(shown)                   # type: ignore[attr-defined]

    def _update_sensor_controls(self) -> None:
        """For the run shown: its three sensor ticks if its sensor views are loaded, else the button "load
        sensor views" in their place — or a note that this run has none. A no-op without `sensor_views`."""
        if getattr(self, "_sensor_button", None) is None:
            return
        state = self._runs[self._layer_run].sensor_views
        for label in SENSOR_VIEW_LAYERS.values():
            j = self._layer_labels.index(label)
            self._toggle_buttons[j].GetRepresentation().SetState(1 if self._layer_on[j] else 0)
            self._set_checkbox_shown(self._toggle_buttons[j], self._toggle_labels[j], state is True)
        self._sensor_button.GetRepresentation().SetState(0)
        self._set_checkbox_shown(self._sensor_button, None, state is None)
        self._sensor_label.SetInput(SENSOR_NONE_LABEL if state is False else SENSOR_LOAD_LABEL)
        self._sensor_label.SetVisibility(state is not True)

    def _load_sensor_views(self, state: bool = True) -> None:
        """Button handler: load what each sensor sees for the run shown (`sensor_views`), draw each as a layer in
        its sensor's colour along that run's path, and put the three ticks in the button's place. The camera
        stays where it is.

        Points that a layer shows and the run's own cloud holds as well are not drawn twice in two colours
        (that flickers): while a sensor's layer is shown, the run's own points of that sensor take the sensor's
        colour. For a three-sensor twin those are the merged points it took from that sensor. A one-laser run's
        own floor and filament ARE the centre sensor's view: "centre sensor" then adds no points, it only
        colours them.
        """
        run = self._runs[self._layer_run]
        if run.sensor_views is not None:
            return
        self._sensor_label.SetInput("loading the sensor views …")
        self.plotter.render()
        try:
            views = self._sensor_views(run.label) if self._sensor_views is not None else None
        except (OSError, ValueError, KeyError) as error:   # e.g. the raw capture is not there
            logger.error("Sensor views of run %s could not be loaded: %s", run.label, error)
            self._sensor_label.SetInput("sensor views could not be loaded (see the cell's output)")
            self._sensor_button.GetRepresentation().SetState(0)
            self.plotter.render()
            return
        run.sensor_views = views is not None
        if views is not None:
            camera = self.plotter.camera_position
            self.pathPoints, self.rotation_matrices = run.path_points, run.rotations
            layers = self._layer_sets[self._layer_run]
            by_sensor = next((layer["tints"] for layer, label in zip(layers, self._layer_labels)
                              if label == SENSOR_TINT_LAYER), [])
            for name, label in SENSOR_VIEW_LAYERS.items():
                j = self._layer_labels.index(label)
                colour = pv.Color(SENSOR_CLOUD_COLOURS[name]).float_rgb
                if name in views:
                    layers[j]["actors"] = _actor_list(self.plot(views[name], "profile", SENSOR_CLOUD_COLOURS[name],
                                                                point_step=self._sensor_point_step))
                    layers[j]["tints"] = [entry for entry in by_sensor if entry[2] == colour]
                else:   # no view of its own: the run's own cloud is this sensor's (the centre of a one-laser run)
                    own = [actor for layer, own_label in zip(layers, self._layer_labels)
                           if own_label in SENSOR_VIEW_OWN_CLOUD for actor in layer["actors"]]
                    layers[j]["tints"] = [(actor, _actor_colour(actor), colour) for actor in own]
                self._layer_on[j] = True
            self.plotter.camera_position = camera
        self._update_sensor_controls()
        self._apply_layer_visibility()
        self.plotter.render()

    def plot_feature_heatmap(self, profiles: "list[profileData] | None" = None,
                             features: tuple[str, ...] = ("widthFlank", "widthOuter", "heightP95", "heightSmooth", "areaSimpson", "areaShoelace"),
                             initial: str = "widthOuter", cmap: str = "viridis",
                             point_size: int = 6, profile_step: int = 1, point_step: int = 1,
                             runs: "Iterable[list[profileData]] | None" = None) -> None:
        """Colour the cloud by a per-profile scalar feature, with a clickable button panel to switch the
        active feature live.

        Give the data either as `profiles` — one list, holding one run or several tagged runs (see
        `profileProcessingAlgorithms.capture_ids`) — or as `runs`, an iterable yielding one run's list at a
        time. With `runs` only one run's cross-section points need to be in memory at once: each run is
        turned into its clouds and then released. With several runs, every run is prebuilt and ONE is shown
        at a time; a "run" radio (bottom right, above the scale buttons) switches between them at once,
        keeping the feature, the scale mode and the camera. Each run is laid out from the origin, so the
        runs sit at the same place, and a colour means the same value in every run: each feature's colour
        range is the union of the runs' own ranges (rank mode ranks within the run shown).

        Each feature's scalar is broadcast to its points (converted to physical units per
        FEATURE_DISPLAY). Features in the same group (width / height / area) share one colour range so
        the paired measures are directly comparable, and the colour bar is labelled in mm / mm^2. A radio
        group at the bottom-right sets the colour-scale mode of the active feature live — linear (full
        min-max, default), log, clip (2-98 pct, so an outlier doesn't squash the rest), rank (dense rank
        0-1) — see `_apply_scale`.

        Features live on different point sets, so the heat-map **prebuilds one cloud per point set** and
        swaps the visible one when the active feature changes (see `_feature_pointset`): filament
        geometry + PLC channels colour the **filament** points, while the 0/1 segmentation flags and
        `defectLength` (which live on floor/gap profiles) colour **all** points. Switching within a
        point set only repoints the mapper (instant); switching across point sets swaps which cloud is
        drawn, so the displayed points change (filament-only ↔ all) while the camera is kept. NaN feature
        values render in the NaN colour. Interactive-window only (buttons need a live VTK interactor).
        Under the title a line or two say what the active feature is (`FEATURE_EXPLANATION`).

        Some features are grouped behind an EXPANDER_GROUPS parent button (bodyThinning / segFlags, and
        mergeValues for the fields of a three-sensor twin): the
        parent sits in the left panel and, when active, reveals its members as a plain-gradient radio
        sub-panel at the bottom-centre (`_add_member_selector`).
        """
        if (profiles is None) == (runs is None):
            raise ValueError("give the data either as `profiles` (one list) or as `runs` (one list per run)")
        if runs is None:
            runs = _split_runs(cast("list[profileData]", profiles))
        self._build_feature_cloud(runs, features, initial, cmap, point_size, profile_step, point_step)
        self._add_feature_selector()
        self._add_scale_selector()
        self._add_run_selector()       # run radio (only when several runs were built)
        self._add_category_selector()  # categorical grey-out checkboxes (shown only for a categorical feature)
        self._add_member_selector()    # expander sub-panel (shown only for a member of an EXPANDER_GROUPS group)

    def _build_feature_cloud(self, runs: "Iterable[list[profileData]]", features: tuple[str, ...],
                             initial: str, cmap: str, point_size: int,
                             profile_step: int, point_step: int) -> None:
        """Prebuild every run's heat map (`_build_run`: one hidden cloud per distinct point set among
        `features`, see `_feature_pointset`) and store the state the selector callbacks mutate. Only the
        active run's cloud of the active feature is shown (via `_apply_scale`). `runs` is consumed one run
        at a time. Separated from the widget wiring so it can be exercised headless."""
        if initial not in features:
            raise ValueError(f"initial feature {initial!r} not in {features}")
        self._feature_names = list(features)
        self._feature_initial = initial
        self._active_feature = initial
        self._scale_mode = "linear"
        self._feature_pointset = {f: _feature_pointset(f) for f in features}
        self._feature_unit = {f: FEATURE_DISPLAY[f][2] for f in features}
        self._runs: list[_HeatmapRun] = []   # every prebuilt run; the dicts below point at the ACTIVE run's
        self._run_index = 0
        self._run: "_HeatmapRun | None" = None
        self._clouds: dict = {}
        self._mappers: dict = {}
        self._actors: dict = {}
        self._feature_scale_clim: dict = {}  # feature -> {mode: clim}, shared by all runs (see `_shared_clim`)
        self._gradient_luts: dict = {}   # per point set: the original (viridis) LUT, restored for continuous features
        self._cat_luts: dict = {}        # per categorical feature: a cached discrete LUT
        self._scalar_bar_lut = None      # the lookup table the single scalar bar is currently tied to
        self._shared_luts: dict = {}     # per point set: ONE gradient LUT for every run's cloud (so the bar stays valid)
        self._title_text = None          # the texts currently shown, so an unchanged one is not re-created
        self._unit_text = None           # (re-creating a text or the colour bar costs a redraw each, ~40-110 ms)
        self._explanation_text = None    # the explanation of the active feature shown under the title ...
        self._explanation_actor = None   # ... and its text actor (made once, then only its text changes)
        self._visible_ps = "<none>"      # which point set's actor is currently visible
        self._run_buttons: list = []     # run radio buttons (built by _add_run_selector when several runs)
        self._run_label_actors: list = []
        self._bar_active = False         # is the gradient colour bar currently shown
        self._cat_buttons: list = []     # category-toggle checkbox widgets (built by _add_category_selector)
        self._cat_labels: list = []      # their coloured text labels
        self._cat_slot_codes: list = []  # code currently assigned to each checkbox slot (None = unused)
        self._cat_hidden: set = set()    # category codes currently greyed out
        self._cat_panel_active = False   # is the category checkbox panel currently shown
        self._sub_buttons: list = []     # expander sub-panel radio buttons (built by _add_member_selector)
        self._sub_labels: list = []      # their text labels
        self._sub_slot_features: list = []  # member feature assigned to each sub-panel slot (None = unused)
        self._member_panel_active = False   # is the expander sub-panel currently shown
        self._feature_buttons: list = []    # left-panel feature/parent buttons (built by _add_feature_selector)
        self._button_targets: list = []     # parallel to _feature_buttons: ("feature", name) | ("parent", name)
        self._group_current = {p: EXPANDER_GROUPS[p][0] for p in EXPANDER_GROUPS}  # last member picked per group

        for run_profiles in runs:  # one run at a time: its points are only needed while its clouds are built
            if not run_profiles:
                continue
            run = self._build_run(run_profiles, features, cmap, point_size, profile_step, point_step)
            if run.clouds:  # a run without a single point to draw (e.g. every profile flat) is left out
                self._runs.append(run)
        if not self._runs:
            return  # nothing to draw
        self._feature_scale_clim = _shared_clim([run.clim for run in self._runs])
        self._use_run(0)
        if self._feature_pointset[initial] not in self._clouds:  # initial's cloud is empty -> pick a built one
            self._active_feature = next(f for f in features if self._feature_pointset[f] in self._clouds)
        if len(self._runs) > 1:  # frame the largest run, so no run is cut off when the runs are switched
            self.plotter.camera_position = self.plotter.get_default_cam_pos()  # the view a first render would pick
            self.plotter.reset_camera(bounds=_union_bounds([c.bounds for run in self._runs
                                                            for c in run.clouds.values()]))
        self._set_run_label()
        self._apply_scale(self._active_feature, "linear")

    def _use_run(self, index: int) -> None:
        """Make run `index` the active one: the per-point-set state every selector works on (`_clouds`,
        `_mappers`, `_actors`, `_gradient_luts`) now points at that run's."""
        self._run_index = index
        self._run = self._runs[index]
        self._clouds, self._mappers = self._run.clouds, self._run.mappers
        self._actors, self._gradient_luts = self._run.actors, self._run.luts

    def _build_run(self, profiles: list[profileData], features: tuple[str, ...], cmap: str,
                   point_size: int, profile_step: int, point_step: int) -> _HeatmapRun:
        """Prebuild one run's heat map: its own print path from the origin (so all runs sit at the same
        place), the per-profile value table of every feature, and one hidden cloud per point set."""
        path_points, rotations = _path_and_rotations(profiles, self._straight_length)
        run = _HeatmapRun(label=profiles[0].experiment or "", material=profiles[0].material or "")
        for f in features:
            factor = FEATURE_DISPLAY[f][1]  # profile units -> physical (mm / mm^2)
            raw = [getattr(p, f) for p in profiles]
            run.values[f] = np.array([np.nan if v is None else float(v) * factor for v in raw], dtype=float)
        run.ticks = _discrete_ticks(profiles, run.values, features)
        by_pointset: dict = {}
        for f in features:
            by_pointset.setdefault(self._feature_pointset[f], []).append(f)
        for pointset, feats in by_pointset.items():
            self._build_one_cloud(run, profiles, path_points, rotations, feats, cmap, point_size,
                                  profile_step, point_step, pointset)
        return run

    def _build_one_cloud(self, run: _HeatmapRun, profiles: list[profileData], path_points: list,
                         rotations: list, features: list[str], cmap: str, point_size: int,
                         profile_step: int, point_step: int, pointset: str | None) -> None:
        """Build `run`'s cloud for `features` on `pointset` (category for get_profile_points_for_plot):
        place the points along the path, tag each with its profile's row number, voxel-downsample, add a
        hidden points actor; then derive each feature's rank table and colour ranges from the profiles that
        are drawn. Nothing is added if the point set has no points."""
        per_profile = get_profile_points_for_plot(profiles, profile_step, point_step, category=pointset)
        transformed = []
        index = []
        for i, prof_pts in enumerate(per_profile):
            if prof_pts.shape[0] == 0:  # skipped, empty, or no points of this category
                continue
            transformed.append(path_points[i] + prof_pts @ rotations[i].T)
            index.append(np.full(prof_pts.shape[0], i, dtype=np.int32))
        if not transformed:
            return

        cloud = pv.PolyData(np.vstack(transformed))
        cloud[_INDEX_ARRAY] = np.concatenate(index)
        cloud = self._maybe_voxel(cloud)  # downsample before clim/store so the reduced cloud is coloured
        cloud = _compact_point_cloud(cloud, (_INDEX_ARRAY,))  # holds less per point than the extracted grid
        drawn = np.unique(np.asarray(cloud[_INDEX_ARRAY]))  # the profiles that still have a point in the cloud

        # A feature's rank and colour range depend only on WHICH values are drawn, not on how many points
        # hold each (dense rank; min / max; percentiles over the distinct values) — so they are taken over
        # the drawn profiles, which gives exactly what the per-point values would.
        for f in features:
            rank = np.full(len(profiles), np.nan)
            rank[drawn] = _rank01(run.values[f][drawn])
            run.ranks[f] = rank
        # features in the same group share one colour range, over the group's values (all in this cloud)
        groups: dict[str, list[str]] = {}
        for f in features:
            groups.setdefault(FEATURE_DISPLAY[f][0], []).append(f)
        group_vals = {g: np.concatenate([run.values[f][drawn] for f in feats]) for g, feats in groups.items()}
        group_linear = {g: _finite_clim(v) for g, v in group_vals.items()}
        group_log = {g: _positive_clim(v) for g, v in group_vals.items()}
        group_clip = {g: _percentile_clim(v, CLIP_PERCENTILES) for g, v in group_vals.items()}
        scale_clim = {
            f: {"linear": group_linear[g], "log": group_log[g], "clip": group_clip[g], "rank": [0.0, 1.0]}
            for f, g in ((f, FEATURE_DISPLAY[f][0]) for f in features)
        }
        run.clim.update(scale_clim)

        cloud[_VALUE_ARRAY] = run.values[features[0]][np.asarray(cloud[_INDEX_ARRAY])]
        run.filled[pointset] = (features[0], "value")
        actor = self.plotter.add_points(
            cloud, scalars=_VALUE_ARRAY, cmap=cmap, clim=_widen(scale_clim[features[0]]["linear"], "linear"),
            nan_color="lightgray", point_size=point_size, render_points_as_spheres=False,
            show_scalar_bar=False,  # one shared bar is managed centrally in _apply_scale
        )
        actor.SetVisibility(False)
        # every run's cloud of a point set colours through the SAME gradient lookup table (the first run's),
        # so the colour bar tied to it stays valid when the run is switched
        actor.mapper.lookup_table = self._shared_luts.setdefault(pointset, actor.mapper.lookup_table)
        run.clouds[pointset], run.mappers[pointset], run.actors[pointset] = cloud, actor.mapper, actor
        run.luts[pointset] = actor.mapper.lookup_table  # keep the gradient LUT

    def _fill_values(self, pointset: "str | None", table: np.ndarray, content: tuple) -> None:
        """Colour the active run's `pointset` cloud by `table` (one value per profile): every point takes
        its profile's value. `content` names what the table is (feature + value / rank / masked codes): a
        cloud that already holds exactly that is left untouched, so coming back to a run with the feature
        unchanged uploads nothing again. No render (callers render)."""
        run = cast("_HeatmapRun", self._run)
        if run.filled.get(pointset) == content:
            return
        cloud = self._clouds[pointset]
        cloud[_VALUE_ARRAY] = table[np.asarray(cloud[_INDEX_ARRAY])]
        cloud.set_active_scalars(_VALUE_ARRAY)
        self._mappers[pointset].array_name = _VALUE_ARRAY
        run.filled[pointset] = content

    def _scale_label(self, feature: str, mode: str) -> str:
        """Text above the colour bar: the feature's unit annotated with the active scale mode."""
        unit = self._feature_unit[feature]
        if mode == "rank":
            return "rank 0-1"
        if mode == "log":
            return f"{unit} (log)".strip()
        if mode == "clip":
            lo, hi = CLIP_PERCENTILES
            return f"{unit} (clip {lo:g}-{hi:g}%)".strip()
        return unit  # linear

    def _apply_scale(self, feature: str, mode: str) -> None:
        """Colour `feature` live. Continuous features use the viridis gradient + the shared colour bar with
        the requested scale `mode` (linear/log/clip/rank; an unavailable mode renders linear but is kept so
        cycling advances). Categorical features (CATEGORICAL_FEATURES) use a distinct-colour discrete LUT + a
        checkbox panel instead, and the scale mode is ignored. Swaps the visible point-set actor on change."""
        self._active_feature = feature
        self._scale_mode = mode
        pointset = self._feature_pointset[feature]
        if pointset not in self._clouds:  # this feature's cloud is empty -> nothing to show
            return
        cloud, mapper = self._clouds[pointset], self._mappers[pointset]
        if self._visible_ps != pointset:  # point set changed -> show only this cloud's actor
            for ps, actor in self._actors.items():
                actor.SetVisibility(ps == pointset)
            self._visible_ps = pointset

        if feature != self._title_text:
            self.plotter.add_text(feature, name="feature_title", position="upper_edge", font_size=16)
            self._title_text = feature
        self._set_explanation(feature)
        if feature in CATEGORICAL_FEATURES:
            self._apply_categorical(feature, mapper)
        else:
            self._apply_gradient(feature, mode, cloud, mapper)
        self._sync_left_radio(feature)  # keep the left panel's parent/feature buttons in sync with the active feature
        self.plotter.render()

    def _set_explanation(self, feature: str) -> None:
        """Under the title: what the active feature is, in a line or two (`FEATURE_EXPLANATION`; the title
        above already names the feature). The text actor is made once and only its text changed afterwards —
        re-creating a text costs a redraw."""
        text = textwrap.fill(FEATURE_EXPLANATION.get(feature, ""), _EXPLANATION_WRAP_3D)
        if text == self._explanation_text:
            return
        if self._explanation_actor is None:
            top = _EXPLANATION_TOP_3D[1 if len(self._runs) > 1 else 0]
            self._explanation_actor = self.plotter.add_text(text, name="feature_explanation", position=(0.50, top),
                                                            viewport=True, font_size=_EXPLANATION_FONT_3D,
                                                            render=False)
            prop = self._explanation_actor.GetTextProperty()
            prop.SetJustificationToCentered()
            prop.SetVerticalJustificationToTop()
        else:
            self._explanation_actor.SetInput(text)
        self._explanation_text = text

    def _set_run_label(self) -> None:
        """Second title line, under the feature name: the run shown and its material. Only when several runs
        are held. Deliberately its own plain text line: appending it to the feature title makes every redraw
        slow (VTK refits that title's font to its length — 1.2 s per switch instead of 50 ms)."""
        if len(self._runs) < 2 or self._run is None:
            return
        text = f"{self._run.label}  ({self._run.material})" if self._run.material else self._run.label
        actor = self.plotter.add_text(text, name="run_title", position=(0.50, 0.915), viewport=True, font_size=13)
        actor.GetTextProperty().SetJustificationToCentered()

    def _apply_gradient(self, feature: str, mode: str, cloud, mapper) -> None:
        """Continuous feature: the viridis gradient LUT + the shared colour bar, coloured by the value (or
        rank) table with the mode's colour range and log flag. An expander-group member also shows its
        bottom-centre sub-panel; any other feature hides it."""
        self._hide_category_panel()
        if feature in _MEMBER_TO_PARENT:
            self._group_current[_MEMBER_TO_PARENT[feature]] = feature
            self._show_member_panel(feature)
        else:
            self._hide_member_panel()
        mapper.lookup_table = self._gradient_luts[self._visible_ps]  # restore the gradient LUT
        clim = self._feature_scale_clim[feature][mode]
        render_mode = mode
        if clim is None:  # mode unavailable for this feature -> render linear (mode kept for cycling)
            render_mode = "linear"
            clim = self._feature_scale_clim[feature]["linear"]
        run = cast("_HeatmapRun", self._run)
        if render_mode == "rank":
            self._fill_values(self._visible_ps, run.ranks[feature], (feature, "rank"))
        else:  # linear, log and clip colour the same values with a different range
            self._fill_values(self._visible_ps, run.values[feature], (feature, "value"))
        mapper.lookup_table.log_scale = (render_mode == "log")
        if clim is not None:
            mapper.scalar_range = clim
        self._ensure_scalar_bar(mapper)
        self._set_bar_ticks(run.ticks.get(feature) if render_mode == "linear" else None, mapper.lookup_table)
        self._set_unit_label(self._scale_label(feature, render_mode))

    def _apply_categorical(self, feature: str, mapper) -> None:
        """Categorical feature: a discrete distinct-colour LUT keyed by the integer code + a bottom-centre
        checkbox panel (one toggle per category, coloured to match). Unchecking a category greys it out
        (remapped to NaN in a companion mask array). The gradient colour bar + any expander sub-panel are hidden."""
        self._remove_scalar_bar()
        self._hide_member_panel()
        items = sorted(CATEGORICAL_FEATURES[feature].items())  # [(code, label), ...]; codes contiguous
        lo, hi = items[0][0], items[-1][0]
        mapper.lookup_table = self._categorical_lut(feature, lo, hi, len(items))
        mapper.scalar_range = (lo - 0.5, hi + 0.5)
        self._cat_hidden = set()             # all categories visible on (re)entry
        self._show_category_panel(feature)   # bottom-centre checkboxes + coloured labels
        self._set_cat_mask()                 # point the cloud at the (initially full) masked scalar
        self._set_unit_label("")             # the panel is the legend; clear the bar's unit text

    def _categorical_lut(self, feature: str, lo: int, hi: int, n: int):
        """A cached discrete LookupTable: `n` distinct colours over the code range [lo-0.5, hi+0.5], so each
        integer code renders as one solid palette colour (index = code - lo)."""
        if feature not in self._cat_luts:
            from matplotlib.colors import ListedColormap
            colors = [_CATEGORICAL_PALETTE[i % len(_CATEGORICAL_PALETTE)] for i in range(n)]
            lut = pv.LookupTable(cmap=ListedColormap(colors), n_values=n)
            lut.scalar_range = (lo - 0.5, hi + 0.5)
            lut.nan_color = "lightgray"
            self._cat_luts[feature] = lut
        return self._cat_luts[feature]

    def _ensure_scalar_bar(self, mapper) -> None:
        """Show the shared gradient colour bar tied to `mapper`'s lookup table (re-tie if the point set
        changed or it was hidden for a categorical feature; the runs share one table per point set, so a
        run switch keeps the bar)."""
        if self._bar_active and self._scalar_bar_lut is mapper.lookup_table:
            return
        if self._bar_active:
            self.plotter.remove_scalar_bar(title="")
        self.plotter.add_scalar_bar(title="", mapper=mapper, label_font_size=14,
                                    position_x=0.33, position_y=0.10, width=0.34, height=0.05)
        self._scalar_bar_lut = mapper.lookup_table
        self._bar_active = True

    def _set_bar_ticks(self, ticks: "dict[float, str] | None", lut) -> None:
        """Label the shown colour bar: `ticks` ({value: label}, a discrete feature) annotates exactly those
        values and hides the numeric ticks; None clears the annotations and brings the numeric ticks back. The
        lookup table is shared by every feature of the point set, so it is set on every colouring."""
        lut.annotations = ticks
        self.plotter.scalar_bars[""].SetDrawTickLabels(ticks is None)

    def _remove_scalar_bar(self) -> None:
        """Hide the shared gradient colour bar (for a categorical feature)."""
        if self._bar_active:
            self.plotter.remove_scalar_bar(title="")
            self._bar_active = False
            self._scalar_bar_lut = None

    # --- side sub-panels (category + expander; upper-RIGHT, top-anchored, so they clear the centre print-
    #     path cloud, the bottom-centre colour bar, and the bottom-right scale selector) -----------------
    def _side_panel_x(self) -> int:
        """Left x (pixels) of the upper-right sub-panels, leaving room for the long member labels before the
        window's right edge (tracks the current window width)."""
        return int(self.plotter.window_size[0]) - 250

    def _side_panel_top_y(self) -> int:
        """Top y (pixels, from the bottom) of the upper-right sub-panels: near the top edge, stacking
        downward, so they sit clear of the cloud and the bottom-right scale selector."""
        return int(self.plotter.window_size[1]) - 70

    def _show_category_panel(self, feature: str) -> None:
        """Assign the active categorical feature's codes to the checkbox pool: position + label the first N
        slots at the upper-right (top-anchored, first code highest) and show them, parking the rest
        off-screen. No-op until the pool exists. Slot j's fixed button colour is palette[j]."""
        if not self._cat_buttons:
            return
        items = sorted(CATEGORICAL_FEATURES[feature].items())
        n, x, size, top_y = len(items), self._side_panel_x(), self._cat_size, self._side_panel_top_y()
        for j, (btn, lbl) in enumerate(zip(self._cat_buttons, self._cat_labels)):
            if j < n:
                code, label = items[j]
                self._cat_slot_codes[j] = code
                y = top_y - j * (size + 8)  # first code highest (top-anchored, stacking downward)
                btn.GetRepresentation().PlaceWidget([x, x + size, y, y + size, 0.0, 0.0])
                btn.GetRepresentation().SetState(0 if code in self._cat_hidden else 1)
                btn.GetRepresentation().SetVisibility(True)
                btn.On()
                lbl.SetInput(label)
                lbl.SetPosition(x + size + 8, y + 4)
                lbl.GetTextProperty().SetColor(*_CATEGORICAL_PALETTE[j % len(_CATEGORICAL_PALETTE)])
                lbl.SetVisibility(True)
            else:
                self._cat_slot_codes[j] = None
                self._hide_one_checkbox(btn, lbl)
        self._cat_panel_active = True

    @staticmethod
    def _hide_one_checkbox(btn, lbl) -> None:
        """Hide one checkbox + label: SetVisibility(False) on the button rep actually hides it (Off/SetEnabled
        and an off-screen PlaceWidget both leave the rep drawn, clamped to (0,0)); Off() stops phantom clicks."""
        btn.GetRepresentation().SetVisibility(False)
        btn.Off()
        lbl.SetVisibility(False)

    def _hide_category_panel(self) -> None:
        """Hide every category checkbox + label (for a continuous feature)."""
        if not self._cat_buttons:
            return
        for btn, lbl in zip(self._cat_buttons, self._cat_labels):
            self._hide_one_checkbox(btn, lbl)
        self._cat_panel_active = False

    def _set_cat_mask(self) -> None:
        """Colour the active categorical cloud by its codes with the hidden ones masked: hidden codes -> NaN
        (grey), the rest keep their code (colour). No render (callers render)."""
        feature = self._active_feature
        pointset = self._feature_pointset[feature]
        if pointset not in self._clouds:
            return
        base = cast("_HeatmapRun", self._run).values[feature]
        masked = np.where(np.isin(base, list(self._cat_hidden)), np.nan, base) if self._cat_hidden else base
        self._fill_values(pointset, masked, (feature, "codes", frozenset(self._cat_hidden)))

    def _make_cat_callback(self, slot: int):
        """Click handler for one category checkbox: toggle whether that category's code is greyed out."""
        def callback(state: bool) -> None:
            code = self._cat_slot_codes[slot]
            if code is None:
                return
            self._cat_hidden.discard(code) if state else self._cat_hidden.add(code)
            self._set_cat_mask()
            self.plotter.render()
        return callback

    def _set_unit_label(self, text: str) -> None:
        """Centred text just above the colour bar (unit + scale mode for a gradient; empty for categorical)."""
        if text == self._unit_text:
            return
        actor = self.plotter.add_text(text, name="feature_unit", position=(0.50, 0.17),
                                       viewport=True, font_size=16)
        actor.GetTextProperty().SetJustificationToCentered()
        self._unit_text = text

    def _set_feature(self, feature: str) -> None:
        """Switch the active feature, re-applying the currently-selected colour-scale mode."""
        self._apply_scale(feature, self._scale_mode)

    def _add_feature_selector(self, size: int = 26, gap: int = 8, label_col: int = 94) -> None:
        """Add a toggle button per feature in a single left-edge column, grouped under category headers
        (Geometry / Segment / PLC / Other). Related features share one row as `rowlabel [lbl] [lbl] …`
        to save height: FEATURE_DISPLAY colour pairs (width/area) as `measure [method] [method]`, the
        segment-shape features by phase via FEATURE_UI (body / rupture / runs / flags), and the
        PLC channels by `PLC_GROUPS` (speed / flow / pressure / head / belt), `_PLC_PER_ROW` per row with short
        labels; other features get a full-name row.
        Clicking one makes it the active feature and deselects the others (radio). Bottom-anchored
        (survives a resize); reads top-to-bottom.

        `label_col` (px) is the row-label column width before the first button. Each row's button pitch is
        sized to fit its widest label (`_SELECTOR_CHAR_PX`), so short-labelled rows stay compact."""
        x = 12
        listed = {m for _, members in SELECTOR_CATEGORIES for m in members}
        other = tuple(f for f in self._feature_names if f not in listed)

        # rows top-to-bottom: a header per category, then feature rows as (row_label_or_None, [(feature, label), …])
        rows: list[tuple] = []
        for name, members in (*SELECTOR_CATEGORIES, ("Other", other)):
            # collapse any expander-group members to their single parent token (bodyThinning / segFlags / mergeValues)
            feats = _selector_tokens([f for f in members if f in self._feature_names])
            if not feats:
                continue
            rows.append(("header", name))
            if name == "PLC":  # per channel group (speed / flow / …): a row label, a few channels per row
                for group, channels in PLC_GROUPS:
                    present = [f for f in channels if f in feats]
                    for i in range(0, len(present), _PLC_PER_ROW):
                        rows.append(("features", group if i == 0 else "",  # "": indented, no label
                                     [(f, _PLC_LABEL.get(f, f)) for f in present[i:i + _PLC_PER_ROW]]))
            else:
                groups: dict[str, list[tuple[str, "str | None"]]] = {}
                for f in feats:  # group by FEATURE_UI row group, else by FEATURE_DISPLAY colour group
                    key, lbl = FEATURE_UI[f] if f in FEATURE_UI else (FEATURE_DISPLAY[f][0], None)
                    groups.setdefault(key, []).append((f, lbl))
                for key, items in groups.items():
                    if all(lbl is None for _, lbl in items):        # colour-group features (width/area/singletons)
                        if len(items) >= 2:                          # paired measures -> measure + method labels
                            rows.append(("features", key,
                                         [(f, _method_label(f)) for f, _ in items]))
                        else:                                        # singleton -> full name, no row label
                            rows.append(("features", None, [(items[0][0], items[0][0])]))
                    else:                                            # FEATURE_UI phase group -> short labels
                        rows.append(("features", key, list(items)))
            rows.append(("spacer",))
        if rows and rows[-1][0] == "spacer":
            rows.pop()  # no trailing spacer

        self._feature_buttons = []
        self._button_targets = []  # parallel: ("feature", name) | ("parent", name) — drives _sync_left_radio
        n = len(rows)
        for r, item in enumerate(rows):
            y = 12 + (n - 1 - r) * (size + gap)  # first row highest
            if item[0] == "header":
                self.plotter.add_text(f"{item[1]}:", position=(x, y + 3), font_size=15,
                                      color="cyan", shadow=True)  # bright + shadow -> visible on any bg
            elif item[0] == "features":
                _, row_label, items = item
                pitch = size + 8 + int(max(len(lbl) for _, lbl in items) * _SELECTOR_CHAR_PX) + 8
                bx0 = x + (label_col if row_label is not None else 2)  # "" = a group's further row
                if row_label:
                    self.plotter.add_text(row_label, position=(x, y + 5), font_size=12)
                for j, (feature, lbl) in enumerate(items):
                    bx = bx0 + j * pitch
                    if feature in EXPANDER_GROUPS:  # parent token: reveals its members at the bottom-centre
                        callback = self._make_parent_callback(feature)
                        on = self._active_feature in EXPANDER_GROUPS[feature]
                        target = ("parent", feature)
                    else:
                        callback = self._make_feature_callback(feature)
                        on = (feature == self._feature_initial)
                        target = ("feature", feature)
                    widget = self.plotter.add_checkbox_button_widget(
                        callback, value=on,
                        position=(bx + 2, y), size=size, color_on="green", color_off="grey",
                    )
                    self._feature_buttons.append(widget)
                    self._button_targets.append(target)
                    self.plotter.add_text(lbl, position=(bx + 2 + size + 4, y + 5), font_size=10)

    def _sync_left_radio(self, feature: str) -> None:
        """Set the left-panel buttons so exactly the active feature (or the parent whose group contains it)
        reads as selected. Called whenever the active feature changes; a no-op before the panel is built."""
        if not getattr(self, "_button_targets", None):
            return
        for widget, (kind, key) in zip(self._feature_buttons, self._button_targets):
            on = (kind == "feature" and key == feature) or (kind == "parent" and feature in EXPANDER_GROUPS[key])
            widget.GetRepresentation().SetState(1 if on else 0)

    def _make_feature_callback(self, feature: str):
        """Build the click callback for one plain feature button: switch the active feature. The left-panel
        radio is re-synced centrally by `_sync_left_radio` (via `_apply_scale`)."""
        def callback(state: bool) -> None:
            self._set_feature(feature)
        return callback

    def _member_shown(self, member: str) -> bool:
        """Can this expander-group member be shown: it is among the features given and its cloud was built.
        (A group may be given in part, e.g. one field of a three-sensor twin.)"""
        return member in self._feature_pointset and self._feature_pointset[member] in self._clouds

    def _make_parent_callback(self, parent: str):
        """Build the click callback for an expander parent button: activate the group's current member (the
        last one picked, else the first that can be shown), which reveals the member sub-panel at the
        bottom-centre."""
        def callback(state: bool) -> None:
            member = self._group_current.get(parent) or EXPANDER_GROUPS[parent][0]
            if not self._member_shown(member):  # not given, or its cloud is empty -> the first member that is
                member = next((m for m in EXPANDER_GROUPS[parent] if self._member_shown(m)), member)
            if member in self._feature_pointset:  # (a member that was not given cannot be made the feature)
                self._set_feature(member)
        return callback

    def _add_scale_selector(self, size: int = 26, gap: int = 8) -> None:
        """Add a radio group of colour-scale buttons pinned to the bottom-RIGHT corner (linear / log /
        clip / rank), single-select like the feature selector; clicking one re-scales the active feature
        live.

        The group sits bottom-right (pixels from the lower-left window corner) so it clears the tall
        left-edge feature panel. VTK button widgets take fixed pixel positions with no right-edge anchor,
        so a window-resize (`ConfigureEvent`) observer re-places the buttons + labels to track the right
        edge (`_reposition_scale_selector`). The vertical y's are bottom-anchored and never change.
        """
        n = len(_SCALE_MODES)
        self._scale_size = size
        self._scale_button_ys = [12 + (n - 1 - j) * (size + gap) for j in range(n)]  # linear top .. rank bottom
        self._scale_header_y = 12 + n * (size + gap) + 4
        x = self._scale_selector_x()
        self._scale_header_actor = self.plotter.add_text("scale:", position=(x, self._scale_header_y),
                                                         font_size=11)
        self._scale_buttons = []
        self._scale_label_actors = []
        for j, mode in enumerate(_SCALE_MODES):
            y = self._scale_button_ys[j]
            widget = self.plotter.add_checkbox_button_widget(
                self._make_scale_callback(mode, j),
                value=(mode == self._scale_mode),
                position=(x, y), size=size, color_on="blue", color_off="grey",
            )
            self._scale_buttons.append(widget)
            self._scale_label_actors.append(
                self.plotter.add_text(mode, position=(x + size + 8, y + 4), font_size=10))
        if self.plotter.iren is not None:  # keep it pinned to the corner on resize (needs an interactor)
            self.plotter.iren.add_observer("ConfigureEvent", self._on_window_resize)

    def _add_run_selector(self, size: int = 26, gap: int = 8, base_y: "int | None" = None,
                          on_select: "Callable[[int], None] | None" = None) -> None:
        """Add a radio group of run buttons at the bottom right — one per prebuilt run (`self._runs`), labelled
        with its run key, the first run highest. Nothing is added for a single run. Clicking one shows that run
        at once: `on_select(index)`, by default the heat map's `_set_run`. `base_y` is the y of the lowest
        button (pixels); by default the group sits above the heat map's scale buttons. Tracks the right window
        edge on resize (`_reposition_run_selector`)."""
        n = len(self._runs)
        if n < 2:
            return
        self._run_size = size
        self._run_select = self._set_run if on_select is None else on_select
        if base_y is None:
            base_y = self._scale_header_y + size + 14  # just above the "scale:" header
        self._run_button_ys = [base_y + (n - 1 - j) * (size + gap) for j in range(n)]
        self._run_header_y = base_y + n * (size + gap) + 4
        longest = max(len(run.label) for run in self._runs)
        self._run_selector_width = size + 8 + longest * _RUN_LABEL_CHAR_PX + 20  # button + label + right margin
        x = self._run_selector_x()
        self._run_header_actor = self.plotter.add_text("run:", position=(x, self._run_header_y), font_size=11)
        self._run_buttons = []
        self._run_label_actors = []
        for j, run in enumerate(self._runs):
            y = self._run_button_ys[j]
            widget = self.plotter.add_checkbox_button_widget(
                self._make_run_callback(j), value=(j == self._run_index),
                position=(x, y), size=size, color_on="darkorange", color_off="grey")
            self._run_buttons.append(widget)
            self._run_label_actors.append(
                self.plotter.add_text(run.label, position=(x + size + 8, y + 4), font_size=10))

    def _run_selector_x(self) -> int:
        """Left x (pixels) of the run group: right-aligned like the scale group, wide enough for the labels."""
        return int(self.plotter.window_size[0]) - max(130, int(self._run_selector_width))

    def _reposition_run_selector(self) -> None:
        """Re-place the run buttons + labels at the current window's right edge (y is unchanged)."""
        if not self._run_buttons:
            return
        x, size = self._run_selector_x(), self._run_size
        self._run_header_actor.SetPosition(x, self._run_header_y)
        for widget, actor, y in zip(self._run_buttons, self._run_label_actors, self._run_button_ys):
            widget.GetRepresentation().PlaceWidget([x, x + size, y, y + size, 0.0, 0.0])
            actor.SetPosition(x + size + 8, y + 4)

    def _make_run_callback(self, index: int):
        """Build the click callback for one run button: enforce single-selection (radio) and show that run."""
        def callback(state: bool) -> None:
            for j, widget in enumerate(self._run_buttons):
                widget.GetRepresentation().SetState(1 if j == index else 0)
            self._run_select(index)
        return callback

    def _set_run(self, index: int) -> None:
        """Show another prebuilt run in place of the current one, keeping the active feature, the scale mode,
        any greyed-out categories and the camera. Only visibility and the colours change — nothing is rebuilt."""
        if index == self._run_index or not 0 <= index < len(self._runs):
            return
        for actor in self._actors.values():  # hide the run shown so far
            actor.SetVisibility(False)
        hidden = set(self._cat_hidden)
        self._use_run(index)
        self._set_run_label()
        self._visible_ps = "<none>"  # so _apply_scale shows this run's actor
        feature = self._active_feature
        if self._feature_pointset[feature] not in self._clouds:  # this run has no such cloud -> a feature it has
            feature = next(f for f in self._feature_names if self._feature_pointset[f] in self._clouds)
        self._apply_scale(feature, self._scale_mode)
        if feature in CATEGORICAL_FEATURES and hidden:  # _apply_scale re-shows every category: grey them out again
            self._cat_hidden = hidden
            self._show_category_panel(feature)
            self._set_cat_mask()
            self.plotter.render()

    def _scale_selector_x(self) -> int:
        """Left x (pixels) of the bottom-right scale group, tracking the current window width."""
        return int(self.plotter.window_size[0]) - 130  # column width leaves room for labels to its right

    def _reposition_scale_selector(self) -> None:
        """Re-place the scale buttons + labels at the current window's right edge (y is unchanged)."""
        x, size = self._scale_selector_x(), self._scale_size
        self._scale_header_actor.SetPosition(x, self._scale_header_y)
        for widget, actor, y in zip(self._scale_buttons, self._scale_label_actors, self._scale_button_ys):
            widget.GetRepresentation().PlaceWidget([x, x + size, y, y + size, 0.0, 0.0])
            actor.SetPosition(x + size + 8, y + 4)

    def _add_category_selector(self, size: int = 26) -> None:
        """Create the reusable pool of category-toggle checkboxes (bottom-centre, one per category code, up
        to `_MAX_CATEGORIES`). All are parked off-screen; `_show_category_panel` positions + labels the ones
        the active categorical feature needs. Slot j's button colour is fixed to palette[j] (so it always
        matches the j-th category). Needs a live interactor, so it runs after the cloud + other selectors."""
        self._cat_size = size
        self._cat_buttons = []
        self._cat_labels = []
        self._cat_slot_codes = [None] * _MAX_CATEGORIES
        for j in range(_MAX_CATEGORIES):
            widget = self.plotter.add_checkbox_button_widget(
                self._make_cat_callback(j), value=True,
                position=(-100.0, -100.0), size=size,
                color_on=_CATEGORICAL_PALETTE[j % len(_CATEGORICAL_PALETTE)], color_off="darkgray")
            self._cat_buttons.append(widget)
            # shadow so the colour-matched label stays legible where it overlaps a same-colour segment
            lbl = self.plotter.add_text("", position=(-100, -100), font_size=11, shadow=True)
            lbl.SetVisibility(False)
            self._cat_labels.append(lbl)
        self._hide_category_panel()  # park the pool off-screen (else the creation position clamps to 0,0)
        if self._active_feature in CATEGORICAL_FEATURES:  # initial feature is categorical -> show + mask now
            self._show_category_panel(self._active_feature)
            self._set_cat_mask()

    # --- expander sub-panel (bottom-centre; a plain-gradient radio, shown only for an EXPANDER_GROUPS
    #     member — the members render exactly like a normal left-panel feature, unlike the categorical panel) -
    def _add_member_selector(self, size: int = 26) -> None:
        """Create the reusable pool of expander sub-panel radio buttons (bottom-centre, up to `_MAX_MEMBERS`).
        All are parked off-screen; `_show_member_panel` positions + labels the ones the active parent needs.
        Plain green/grey (same style as the left buttons). Needs a live interactor, so it runs last."""
        self._member_size = size
        self._sub_buttons = []
        self._sub_labels = []
        self._sub_slot_features = [None] * _MAX_MEMBERS
        for j in range(_MAX_MEMBERS):
            widget = self.plotter.add_checkbox_button_widget(
                self._make_member_callback(j), value=False,
                position=(-100.0, -100.0), size=size, color_on="green", color_off="grey")
            self._sub_buttons.append(widget)
            lbl = self.plotter.add_text("", position=(-100, -100), font_size=11, shadow=True)
            lbl.SetVisibility(False)
            self._sub_labels.append(lbl)
        self._hide_member_panel()  # park the pool off-screen (else the creation position clamps to 0,0)
        if self._active_feature in _MEMBER_TO_PARENT:  # initial feature is a group member -> show it now
            self._show_member_panel(self._active_feature)

    def _show_member_panel(self, feature: str) -> None:
        """Assign the active member's parent-group features to the sub-panel slots: position + label the first
        N at the upper-right (top-anchored, first member highest) with the active one selected (radio),
        parking the rest off-screen. No-op until the pool exists. Members that were not given or have no built
        cloud are skipped (`_member_shown`)."""
        if not self._sub_buttons:
            return
        parent = _MEMBER_TO_PARENT[feature]
        members = [m for m in EXPANDER_GROUPS[parent] if self._member_shown(m)]
        n, x, size, top_y = len(members), self._side_panel_x(), self._member_size, self._side_panel_top_y()
        for j, (btn, lbl) in enumerate(zip(self._sub_buttons, self._sub_labels)):
            if j < n:
                m = members[j]
                self._sub_slot_features[j] = m
                y = top_y - j * (size + 8)  # first member highest (top-anchored, stacking downward)
                btn.GetRepresentation().PlaceWidget([x, x + size, y, y + size, 0.0, 0.0])
                btn.GetRepresentation().SetState(1 if m == feature else 0)
                btn.GetRepresentation().SetVisibility(True)
                btn.On()
                lbl.SetInput(_MEMBER_LABEL.get(m, m))
                lbl.SetPosition(x + size + 8, y + 4)
                lbl.SetVisibility(True)
            else:
                self._sub_slot_features[j] = None
                self._hide_one_checkbox(btn, lbl)
        self._member_panel_active = True

    def _hide_member_panel(self) -> None:
        """Hide every expander sub-panel button + label (for a non-member / categorical feature)."""
        if not self._sub_buttons:
            return
        for btn, lbl in zip(self._sub_buttons, self._sub_labels):
            self._hide_one_checkbox(btn, lbl)
        self._member_panel_active = False

    def _make_member_callback(self, slot: int):
        """Click handler for one sub-panel button: make that member the active feature (radio within the
        group; the left parent stays selected via `_sync_left_radio`)."""
        def callback(state: bool) -> None:
            member = self._sub_slot_features[slot]
            if member is not None:
                self._set_feature(member)
        return callback

    def _on_window_resize(self, *args) -> None:
        """ConfigureEvent handler: keep the bottom-anchored selectors pinned as the window resizes."""
        self._reposition_scale_selector()
        self._reposition_run_selector()
        if self._cat_panel_active:  # re-centre the category panel at the new width
            self._show_category_panel(self._active_feature)
        if self._member_panel_active:  # re-centre the expander sub-panel at the new width
            self._show_member_panel(self._active_feature)
        self.plotter.render()

    def _make_scale_callback(self, mode: str, idx: int):
        """Build the click callback for one scale button: enforce single-selection (radio) and
        re-scale the active feature to `mode`. Setting the other buttons' state does not re-fire."""
        def callback(state: bool) -> None:
            for j, widget in enumerate(self._scale_buttons):
                widget.GetRepresentation().SetState(1 if j == idx else 0)
            self._apply_scale(self._active_feature, mode)
        return callback


def get_profile_points_for_plot(profiles: list[profileData], profile_step: int = 1,
                                point_step: int = 1, want_flat: bool | None = None,
                                category: str | None = None, section: str | None = None,
                                sensor: int | None = None) -> list[np.ndarray]:
    """Build one (N, 3) point array per profile (height goes in the plot's y slot).

    Returns one entry per profile so the result stays index-aligned with the print
    path; skipped profiles (every profile not on profile_step) and empty profiles
    contribute an empty (0, 3) array, which the plotter skips. point_step subsamples
    points within each kept profile. If want_flat is set, only profiles whose gap status
    matches it are kept — a "gap" being a profile *not* in a cleaned filament segment
    (`~isSegment`); None = no such filter. If category is "floor" or "profile", only points
    of that category are kept (uses `floorMask`; ignored when it is None). If section is
    "body" or "rupture", only profiles in that segment phase are kept (their
    `segmentSection` code, see SEGMENT_SECTIONS); "unclassified" keeps the profiles with no
    phase code; None = no such filter. If sensor is given, only the points with that `pointSensor`
    code are kept (a three-sensor twin: 0 centre, 1 left, 2 right); a profile without `pointSensor`
    contributes nothing.
    """
    if section is not None and section not in (*SEGMENT_SECTIONS, "unclassified"):
        raise ValueError(f"section must be one of {(*SEGMENT_SECTIONS, 'unclassified')}, got {section!r}")
    points = []
    for i, profile in enumerate(profiles):
        include = i % profile_step == 0 and profile.x.shape[0] > 0
        if want_flat is not None and (not _is_segment(profile)) != want_flat:  # gap = not a segment
            include = False
        if section is not None and _SECTION_NAMES.get(profile.segmentSection, "unclassified") != section:
            include = False
        if sensor is not None and profile.pointSensor is None:
            include = False
        if include:
            xs, zs = profile.x, profile.z
            keep = np.ones(xs.shape[0], dtype=bool)
            if sensor is not None:
                keep &= profile.pointSensor == sensor
            if category is not None and profile.floorMask is not None:
                keep &= profile.floorMask if category == "floor" else ~profile.floorMask
            if not keep.all():
                xs, zs = xs[keep], zs[keep]
            xs = xs[::point_step]
            zs = zs[::point_step]
            points.append(np.column_stack((xs, zs, np.zeros_like(xs))))
        else:
            points.append(np.empty((0, 3)))
    return points

def _actor_colour(actor: object) -> tuple:
    """The colour an actor is drawn in (RGB 0-1)."""
    return tuple(actor.GetProperty().GetColor())  # type: ignore[attr-defined]  (a VTK actor)


def _actor_list(actors: object) -> list:
    """One actor, a list of actors, or None (as `plot` may return) -> a list without None entries."""
    return [a for a in (actors if isinstance(actors, list) else [actors]) if a is not None]

def width_point_arrays(profiles: list[profileData], idx_attr: str):
    """One (2, 3) point array per profile from a 2-index attribute ("widthFlankIdx" or "widthOuterIdx").

    One entry per profile keeps alignment with the print path; a profile without exactly two
    indices contributes an empty (0, 3) array (skipped on plot).
    """
    out = []
    for p in profiles:
        idx = getattr(p, idx_attr)
        if idx is not None and len(idx) == 2:
            i0, i1 = int(idx[0]), int(idx[1])
            out.append(np.array([[p.x[i0], p.z[i0], 0], [p.x[i1], p.z[i1], 0]]))
        else:
            out.append(np.empty((0, 3)))
    return out

def _split_runs(profiles: list[profileData]) -> list[list[profileData]]:
    """The runs held in one list, as one list per run in their order (see `capture_ids`; an untagged list
    is one run)."""
    ids = capture_ids(profiles)
    return [[profiles[int(i)] for i in np.flatnonzero(ids == run)] for run in np.unique(ids)]


def _path_and_rotations(profiles: list[profileData], straight_length: float) -> "tuple[list, list]":
    """One print-path point and one tilt rotation matrix per profile. Each run in the list (`capture_ids`)
    is laid out from the origin, so several runs sit at the same place."""
    path_points: list = []
    rotations: list = []
    for run in _split_runs(profiles):
        points, tilt_angles = compute_print_path_and_angle(profile_advance_distances(run), straight_length)
        path_points.extend(points)
        rotations.extend(np.array([
            [np.cos(theta), 0, np.sin(theta)],
            [0, 1, 0],
            [-np.sin(theta), 0, np.cos(theta)]
        ]) for theta in tilt_angles)
    return path_points, rotations


def _shared_clim(run_clims: list[dict]) -> dict:
    """Colour ranges shared by several runs, so a colour means the same value in each: per feature and scale
    mode the union of the runs' own ranges (lowest low to highest high); None where no run has a range.
    With one run this is that run's ranges. A run where the feature is constant adds just that value; only a
    union that is still a single value is widened (`_widen`), so the colour map is not singular."""
    shared: dict = {}
    for feature in {f for clim in run_clims for f in clim}:
        shared[feature] = {}
        for mode in _SCALE_MODES:
            ranges = [clim[feature][mode] for clim in run_clims
                      if feature in clim and clim[feature][mode] is not None]
            shared[feature][mode] = (_widen([min(r[0] for r in ranges), max(r[1] for r in ranges)], mode)
                                     if ranges else None)
    return shared


def _widen(clim: "list[float] | None", mode: str) -> "list[float] | None":
    """A colour range made usable: a single value (low == high) is widened — by 1 on a linear / clip scale, by
    a factor of 10 on a log scale — so the colour map is not singular. Any other range (and None) unchanged.
    Done once, on the range actually drawn: a run's own range stays raw so a constant run does not stretch
    the range shared with other runs (e.g. May Exp2's constant 0.06 m/s would add 0.06-1.06 m/s)."""
    if clim is None or clim[0] < clim[1]:
        return clim
    low = clim[0]
    return [low, low * 10.0] if mode == "log" else [low, low + 1.0]


def _discrete_ticks(profiles: list[profileData], values: dict, features: "tuple[str, ...] | list[str]"
                    ) -> dict[str, dict[float, str]]:
    """One run's labelled colour-bar ticks for its discrete features ({value in display units: label}), see
    _TICK_LABELS / _TICK_LEVEL_FEATURES / _TICK_VALUE_FEATURES. `values` = the run's per-profile value tables
    (display units). A feature with no tick to show (no level, or too many distinct values) is left out, so
    its bar keeps the numeric ticks."""
    ticks: dict[str, dict[float, str]] = {}
    for f in features:
        if f in _TICK_LABELS:
            ticks[f] = _TICK_LABELS[f]
            continue
        if f in _TICK_LEVEL_FEATURES:
            found = channel_levels(profiles, f) * FEATURE_DISPLAY[f][1]
            label = "{:.2f}"  # belt speeds: two decimals (0.07, 0.10, ...)
        elif f in _TICK_VALUE_FEATURES:
            found = values[f]
            label = "{:g}"
        else:
            continue
        distinct = np.unique(found[np.isfinite(found)])
        if 0 < distinct.size <= (_MAX_VALUE_TICKS if f in _TICK_VALUE_FEATURES else distinct.size):
            ticks[f] = {float(v): label.format(v) for v in distinct}
    return ticks


def _compact_point_cloud(cloud: "pv.DataSet", arrays: tuple[str, ...]) -> "pv.PolyData":
    """The same points, with the point arrays named in `arrays`, as a plain point cloud (PolyData).

    The voxel downsampling returns an unstructured grid, which carries more per point than a point cloud
    needs; a point cloud draws exactly the same picture. Its cell list (one vertex per point) is stored with
    32-bit point numbers instead of pyvista's default 64-bit: 44 bytes per point all in all for a heat-map
    cloud (coordinates 24, cell list 8, profile index 4, colour value 8).
    Used for the heat-map clouds, of which several runs are held at once. (Single-precision coordinates
    would save another 12 bytes per point, but shift ~100 of 1.1 million pixels by a shade — not done.)
    """
    points = np.asarray(cloud.points)
    n_points = points.shape[0]
    compact = pv.PolyData()
    compact.points = points
    vertices = vtkCellArray()  # cell i = point i, as pv.PolyData(points) would build it
    vertices.SetData(numpy_to_vtk(np.arange(n_points + 1, dtype=np.int32), deep=True),
                     numpy_to_vtk(np.arange(n_points, dtype=np.int32), deep=True))
    compact.SetVerts(vertices)
    for name in arrays:  # only the arrays asked for (the voxel extraction adds an 8-byte id array of its own)
        compact[name] = np.asarray(cloud.point_data[name])
    return compact


def _union_bounds(bounds: list) -> tuple:
    """The box (xmin, xmax, ymin, ymax, zmin, zmax) enclosing every box in `bounds`."""
    b = np.array(bounds, dtype=float)
    return (b[:, 0].min(), b[:, 1].max(), b[:, 2].min(), b[:, 3].max(), b[:, 4].min(), b[:, 5].max())


def _finite_clim(values: np.ndarray) -> "list[float] | None":
    """[min, max] over the finite entries of `values`, or None if none are finite. Raw: a constant gives
    [v, v] (widened only where it is drawn, `_widen`)."""
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        return None
    return [float(finite.min()), float(finite.max())]

def _positive_clim(values: np.ndarray) -> "list[float] | None":
    """[smallest positive, max] over the finite entries — the range for a log10 colour scale.

    Returns None if no finite value is > 0 (the caller then falls back to a linear scale). Raw: a single
    positive value gives [v, v] (widened only where it is drawn, `_widen`).
    """
    finite = values[np.isfinite(values)]
    positive = finite[finite > 0.0]
    if positive.size == 0:
        return None
    return [float(positive.min()), float(finite.max())]

def _percentile_clim(values: np.ndarray, pct: tuple[float, float]) -> "list[float] | None":
    """[low, high] percentile range (outliers clip to the ends), over the DISTINCT finite values.

    Same robust idea as `featureComparison._scale_range`, but percentiles are taken over the distinct
    values, so each per-profile value (≈ each filament segment) counts once regardless of how many
    points hold it — otherwise one big but long segment (many points) could not be clipped out. None
    if nothing is finite; raw like `_finite_clim` (a single value is widened only where it is drawn, `_widen`).
    """
    finite = np.unique(values[np.isfinite(values)])  # unique -> per-segment weighting, size-unbiased
    if finite.size == 0:
        return None
    lo, hi = (float(v) for v in np.percentile(finite, pct))
    return [lo, hi]

def _rank01(values: np.ndarray) -> np.ndarray:
    """Dense rank of each finite value mapped to [0, 1]; NaN entries stay NaN.

    Tie-safe: identical values get an identical rank (so a profile's broadcast points keep one
    colour), and distinct values are spread evenly regardless of how many points hold them — the
    point of the rank scale. A single distinct value maps to 0.0.
    """
    out = np.full(values.shape, np.nan)
    finite = np.isfinite(values)
    v = values[finite]
    if v.size == 0:
        return out
    _, inverse = np.unique(v, return_inverse=True)  # inverse in [0, n_unique - 1], ties share an index
    n_unique = int(inverse.max()) + 1
    out[finite] = inverse / max(n_unique - 1, 1)
    return out

def line_points_from_floorSides(profiles: list[profileData]):
    """Endpoints of each profile's floor baseline from its stored fit (m, b).

    Reuses the fit cached by rotate_and_shift_uniform (no refit here). One entry per
    profile keeps alignment with the print path; a missing fit falls back to z = 0.
    """
    linesPoints = []
    for p in profiles:
        m = p.m if p.m is not None else 0.0
        b = p.b if p.b is not None else 0.0
        p0 = (p.x[0], m * p.x[0] + b, 0)
        p1 = (p.x[-1], m * p.x[-1] + b, 0)
        linesPoints.append((p0, p1))
    return linesPoints

def line_points_from_zero(profiles: list[profileData]):
    """Endpoints of the flat z = 0 line on every profile (the uniform leveling target).

    One entry per profile keeps alignment with the print path. Height (z) goes in the
    plot's y slot, so a levelled floor sitting at z = 0 lines up with this reference.
    """
    return [((p.x[0], 0.0, 0), (p.x[-1], 0.0, 0)) for p in profiles]

#TODO: currently, print path is in xz plane and profile height in y plane
# --> this is confusing --> change profile output to y for height
# also think about unit and label all unit dep. empirical constants
def compute_print_path_and_angle(distances: np.ndarray, straight_length: float = PATH_STRAIGHT_LENGTH
                                 ) -> "tuple[list[np.ndarray], list[float]]":
    """Lay the profiles out along the print path from their along-track advance `distances` (profile units).

    Returns one path point (x, 0, z) and one tilt angle (rad, rotation about the height/y axis) per profile.
    The snake runs `straight_length` along z, then a semicircular U-turn of PATH_TURN_RADIUS shifts it by
    -2 x radius in x and reverses it. `straight_length=np.inf` never turns: one straight strip along +z with
    tilt 0 (the "linear" layout).
    """

    # path parameters
    path_radius = PATH_TURN_RADIUS # radius of the U-turns (x-z plane)
    totalCurveDist = path_radius * np.pi
    totalStraightDist = straight_length

    #initializations
    cx=cz=0
    transitionPoint = np.array([0,0,0])
    currentPoint = np.array([0,0,0])
    addedStraightDist = 0
    addedAngledDist = 0
    zDir = 1
    movingStraight = True
    
    pathpoints=[]
    tiltAngles=[]

    for i in range(len(distances)):
        if movingStraight:
            addedStraightDist = addedStraightDist + distances[i]
            if addedStraightDist < totalStraightDist: # straight path points
                currentPoint = transitionPoint + np.array([0, 0, zDir*addedStraightDist])
            else: # first path point on curve
                movingStraight = False
                transitionPoint = transitionPoint + np.array([0, 0, zDir*totalStraightDist])

                addedAngledDist = addedStraightDist - totalStraightDist
                phi = (addedAngledDist / totalCurveDist) * np.pi
                cx = path_radius * np.cos(phi) - path_radius
                cz = zDir * path_radius * np.sin(phi)
                currentPoint = transitionPoint + np.array([cx, 0, cz])
        else: # curved path points
            addedAngledDist = addedAngledDist + distances[i]
            if addedAngledDist < totalCurveDist:
                phi = (addedAngledDist / totalCurveDist) * np.pi
                cx = path_radius * np.cos(phi) - path_radius
                cz = zDir*path_radius * np.sin(phi)
                currentPoint = transitionPoint + np.array([cx, 0, cz])
            else: # first path point on straight after curve
                movingStraight = True
                transitionPoint = transitionPoint - np.array([2*path_radius,0,0])
                addedStraightDist = addedAngledDist - totalCurveDist

                zDir = -zDir
                currentPoint = transitionPoint + np.array([0, 0, zDir*addedStraightDist])

        if movingStraight:
            if zDir == 1: # straight path, direction up
                alpha = 0
            else: # straight path, direction down
                alpha = np.pi 
        else:
            if zDir == 1: # curved path, clockwise
                alpha = -zDir*phi
            else: # curved path, anti-clockwise
                alpha = np.pi-zDir*phi
        
        pathpoints.append(currentPoint)
        tiltAngles.append(alpha)
    return pathpoints, tiltAngles
    