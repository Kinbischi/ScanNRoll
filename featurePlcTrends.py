"""Interactive 2D feature-vs-PLC-channel correlation plot.

Correlates per-profile geometry features and PLC machine-log channels. The plot is built for one
channel family at a time via the `kind` argument, so `dataAnalysis.py` opens it as two cells:
- `kind="stepwise"` — a discrete/setpoint channel on x (the belt speed, the draw ratio, `printHeadMixxingSpeed`,
  the two viscotec pumps): the feature is aggregated **per level** as a box or a violin. Every channel is the
  machine state when the cross-section was laid down (what shaped it; see `plcData.join_plc_to_profiles`).
- `kind="continuous"` — a **hexbin density + trend line**, with **any subject on either axis**: a shared
  pool of all features + channels feeds both a single-select x-picker and a multi-select y-panel, so you
  can plot feature-vs-channel, channel-vs-channel, or feature-vs-feature (e.g. torque vs pressure).

Live controls: toggle the y feature(s) (`show`), pick the x subject, a median/mean statistic toggle,
and — in the stepwise view — a box/violin shape toggle. In the continuous view both selectors are
category-grouped (Geometry / Segment / PLC). A line above the plot says what the subject selected last is — the
feature ticked last, or the x channel if that was picked last (`featureComparison.ExplanationLine`). Complements
`featureComparison` (feature-vs-time) and the 3D heat-map (`profile3Dplotting.plot_feature_heatmap`).

Stepwise also draws a **count strip** under the plot, on the same speed axis: per level, how many segments (or
gaps) the drawn numbers rest on — the per-run datapoints of a segment/defect feature, or the segments the
profiles of a per-profile feature come from (see `FeaturePlcPlot._level_counts`).

**Break features** (stepwise only, computed here from the cache): `breakDensity` (breaks per m of belt) and
`breakFrequency` (breaks per s of printing). Each run's stretch on one level of the x channel is cut into equal
belt pieces of about 1 m (`BREAK_PIECE_M`); one value per piece, drawn like a segment feature — but from one
piece on (`MIN_PIECES_FOR_BOX`; a piece already sums up about a metre of belt), the pieces counted in the strip
(light bar = fewer than 4). The piece that ends at a run's last filament is left out (`_break_pieces`): its belt
ends at a filament end, so it counts about half a break too few, and several runs end with a run-out. The value
of a level is the median (or mean) of its pieces, so one unusual piece — a chance gap, a long unbroken stretch —
does not move it once the level has three pieces or more.

**Filament share** (`filamentShare`, %; stepwise only): how much of the belt is covered by filament, the rest
being gaps. One value per belt piece, on the same pieces and drawn the same way as the break features
(`PIECE_FEATURES`). **Mass balance** (`massBalance`, %) is the fourth: the filament volume found on a piece
against the volume the pumps delivered while the nozzle laid it (`profileProcessingAlgorithms.mass_balance`),
with a thin line at 100 % — the balance closes there. `massBalanceTotal` is the same balance per RUN and
level instead: all the filament volume of a run's belt on one level against all the volume pumped meanwhile
(one value per run; the number of the mass-balance table). Unlike the break density it keeps falling as the
belt gets faster: above the rupturing start more speed makes longer gaps, not more breaks.

**Rupturing start speed** (stepwise, on the belt speed and the draw ratio): the value from which on the filament
ruptures regularly — occasional ruptures happen below it too. Per level, the share of the belt (all belt
pieces, each run's last included) that lies in a breaking zone (outside `isContinuousZone`); the rupturing start
is where that share reaches
50 % (`RUPTURING_START_SHARE`), on the straight line between the highest level still below it and the next level
above (`rupturing_start_speed`). The levels only bracket it — nothing was measured between them. Drawn as a dashed
line with that interval shaded, for every feature; one per group of the compare view (overlay: only the line in
the group's colour). Its value stands in the legend of the single view, along the line in the panels, and in
the log. `FeaturePlcPlot.rupturing_start_speeds()` returns the numbers. The zone
radio does not apply.

Single vs multiple features (auto-switch):
- **one** feature shown -> the rich single-feature view in real units: a box or violin per level
  (stepwise), or a hexbin density + central-per-bin trend + spread band (continuous).
- **two or more** features shown -> each collapses to one central+/-band trend line on a shared axis, since
  several boxes/densities can't overlay legibly. The **"overlay y-axis" toggle** picks the axis: "keep unit"
  (default) draws them in their real unit when they share one (e.g. mm with mm, or a convertible family like
  the pump flows — see `featureComparison.shared_unit`), else each is **normalised (0-1)** ("scale", or
  "keep unit" with mixed units). Each feature's Spearman correlation with the channel is shown in the legend.

A **median/mean toggle** switches the central statistic everywhere (median with a 25-75 IQR band, or
mean with a +/-std band); in the single stepwise view it just moves the central line on the box/violin.

What is plotted: the printing profiles (`printing_mask`); per segment, the segments the shape analysis kept, for
every segment feature (length and volume too); per gap, the gaps between two pieces of filament
(`profileProcessingAlgorithms.analysis_runs`). A **zone radio** (all / continuous / breaking) narrows it to the
continuous zones (`isContinuousZone`) or the breaking zones: per profile by its own flag, per segment / gap by
where most of its profiles lie. The break features ignore it — the zones are defined by the breaks.

Several runs (compare view): when the list holds several runs (`dataAnalysisSetup.load_runs`), a
**"compare by" radio** splits the data by **material** (the runs of a mix pooled) or by **run**, one colour
per group (`compareGroups`). Colour then means the group, so ONE feature is shown at a time (ticking another
feature replaces it). Stepwise: a **"groups as" radio** draws the groups either as lines on one axes
(central value per level + band; "overlay") or as one box/violin panel per group on a shared y-axis
("panels"). Continuous: the pooled density in grey with one trend line + band per group. One run, or one
group, draws exactly the views described above.
"""
import logging
from typing import NamedTuple

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import NullLocator, ScalarFormatter
from matplotlib.widgets import CheckButtons, RadioButtons
from scipy.stats import spearmanr

from compareGroups import COMPARE_BY, Group, compare_groups, group_index, run_count
from featureComparison import (  # shared per-profile helpers + the line that explains the selected feature
    ExplanationLine, _feature_values, _normalise, _scale_range, shared_unit,
)
from profile3Dplotting import FEATURE_DISPLAY, group_by_category  # unit factor/label + shared grouping
from profileProcessingAlgorithms import (  # printing profiles, runs + cleaned segment membership, speed levels
    BALANCE_MIN_LEVEL_BELT_M, BELT_SPEED, DRAW_RATIO, IDLE_SPEED, PERCENT, PROFILE_UNITS_TO_MM, ZONE_CHOICES,
    _contiguous_runs, _segment_mask, analysis_runs, capture_ids, channel_levels, continuous_zone_flags,
    deposited_volumes, filament_span, mass_balance, printing_mask, profile_advance_distances, pumped_volumes,
    run_in_zone, run_level_profiles, zone_mask,
)
from profilePointsClass import profileData

logger = logging.getLogger(__name__)

N_TREND_BINS = 20          # quantile bins for the continuous median-per-bin trend line
CLIP_PERCENTILE = (1.0, 99.0)  # robust range mapped to 0-1 for the normalised multi-feature overlay

# The two channel families, each opened as its own cell via `kind`. mortarPumpFlow (binary) and
# rollerbandHeight (constant here) are intentionally omitted. Constant channels (e.g. the viscotec
# pumps at 0 in the current dataset) are still shown — see the force-show note in __init__.
# The belt speed first, then the draw ratio (belt speed / extrusion speed).
STEPWISE_CHANNELS: tuple[str, ...] = (
    "rollerbandSpeed", "drawRatio", "printHeadMixxingSpeed", "viscoPump1_VMAflow", "viscoPump2_AcceleratorFlow",
)
CONTINUOUS_CHANNELS: tuple[str, ...] = (
    "pressurePrintHead", "printHeadTorque", "pressurePipeEnd", "pressurePipeStart",
)

# Per-segment shape features (measure_segment_shape): one value broadcast across a whole segment, like
# segmentVolume/segmentLength. The rupture/critical ones are NaN on segments that ended thick. The three
# body steadiness values are heat-map-only, so they are intentionally excluded here (the
# 2D feature-vs-time / feature-vs-PLC plots stay focused on the thinning rates + rupture geometry).
_SEGMENT_SHAPE_FEATURES = (
    "segmentBodyAreaThinning", "segmentBodyWidthThinning", "segmentBodyHeightThinning",
    "segmentCriticalArea", "segmentCriticalWidth", "segmentRuptureLength",
)

# Default y-features: per-profile geometry plus the broadcast segment/defect aggregates. NOTE the segment
# aggregates (segmentVolume/segmentLength/defectLength + the shape features) are one value repeated across a
# whole run, not independent per-profile samples: aggregating them per level weights each segment by its
# profile count, and a filament segment can span several speed levels. defectLength is only set on flat
# (pure-floor) profiles, so it plots on a disjoint profile subset from the filament features.
DEFAULT_FEATURES: tuple[str, ...] = (
    "widthFlank", "widthOuter", "heightP95", "heightSmooth",
    "areaSimpson", "areaShoelace",
    "segmentVolume", "segmentLength", "defectLength",
    *_SEGMENT_SHAPE_FEATURES,
)
_STATS = ("median", "mean")  # central statistic for the boxes / trend / overlay lines (stat toggle)
_SHAPES = ("box", "violin")  # single-feature stepwise distribution shape (shape toggle)

# "Run" features are one value per run — a segment, a defect, or a belt piece — so in the stepwise view they are
# aggregated per run (one datapoint each), not per profile. Everything else stays per-profile.
SEGMENT_FEATURES = ("segmentVolume", "segmentLength", *_SEGMENT_SHAPE_FEATURES)  # per filament segment
DEFECT_FEATURES = ("defectLength",)                    # per defect (run of flat / pure-floor profiles)
# Break features: how often the filament breaks, computed here from the cache (no stored field). Each run's
# stretch on one level of the x channel is cut into equal belt pieces of about BREAK_PIECE_M (`_cut_pieces`);
# one value per piece. A break = a gap with filament on both sides (`_break_starts`), as isContinuousZone counts
# them. The piece that ends at a run's last filament is no datapoint (`_break_pieces`): it counts too few breaks.
# breakFrequency is probably temporary (2026-12).
BREAK_FEATURES = ("breakDensity", "breakFrequency")  # breaks / m, breaks / s
# Filament share: how much of the belt is covered by filament — the rest is gaps. One value per belt piece like
# the break features (same pieces, drawn the same way). Unlike the break density it
# keeps falling as the belt gets faster: above the rupturing start more speed makes longer gaps, not more breaks.
FILAMENT_SHARE = "filamentShare"                     # % of the belt
# Mass balance: the filament volume found on a belt piece against the volume the pumps delivered while the nozzle
# laid it (`profileProcessingAlgorithms.mass_balance`; 100 % = it closes). One value per belt piece as well.
MASS_BALANCE = "massBalance"                         # % of the pumped volume
PIECE_FEATURES = (*BREAK_FEATURES, FILAMENT_SHARE, MASS_BALANCE)   # the features with one value per belt piece
# Mass balance of a whole level: per run, ALL the filament volume of its belt on one level against all the volume
# pumped meanwhile — one value per run and level (the number the mass-balance table prints), not per belt piece.
# It counts everything that happened on the level, so a chance gap or the run-out at a run's end lowers it; the
# per-piece `massBalance` (median of the pieces) leaves such a piece aside. A run's level needs
# BALANCE_MIN_LEVEL_BELT_M of belt, as a stretch needs for a belt piece.
MASS_BALANCE_TOTAL = "massBalanceTotal"              # % of the pumped volume
LEVEL_TOTAL_FEATURES = (MASS_BALANCE_TOTAL,)         # the features with one value per run and level
_REFERENCE_LINES = {MASS_BALANCE: PERCENT, MASS_BALANCE_TOTAL: PERCENT}   # feature -> value marked by a thin line
BREAK_PIECE_M = 1.0         # belt length of a piece (m): a stretch of L m is cut into round(L / 1 m) equal pieces
RUN_FEATURES = SEGMENT_FEATURES + DEFECT_FEATURES + PIECE_FEATURES + LEVEL_TOTAL_FEATURES
# Rupturing start speed: the value of the x channel (the belt speed, or the draw ratio) from which on the filament
# ruptures regularly; occasional ruptures happen below it too. Per level, the share of the belt (all belt pieces,
# `_belt_pieces`) that lies in a breaking zone (outside `isContinuousZone`) is taken; the rupturing start is
# where that share reaches RUPTURING_START_SHARE, linear between the highest level still below it and the next level
# above (`rupturing_start_speed`). The levels only bracket it: nothing was measured between them.
RUPTURING_START_SHARE = 0.5                          # share of a level's belt in a breaking zone that marks it
RUPTURING_START_CHANNELS = (BELT_SPEED, DRAW_RATIO)  # the x channels it is defined on (what stretches the filament)
_RUPTURING_START_COLOUR = "0.25"    # its line / label colour where one group is drawn (compare view: the group colour)
_RUPTURING_START_BAND_ALPHA = 0.10  # opacity of the shaded interval between the two levels around it
MIN_RUNS_FOR_BOX = 4       # a level needs > 3 surviving runs to draw a box/violin; else only the n= count is shown
MIN_PIECES_FOR_BOX = 1     # ... of a piece feature (and of a per-run level total): one is enough. A piece already
                           # sums up ~1 m of belt (about 8 breaks where the filament breaks regularly), unlike one
                           # segment. The median only filters out an unusual piece from 3 pieces on (count strip:
                           # light = fewer than 4)
_LAYOUTS = ("overlay", "panels")  # stepwise compare view: the groups as lines on one axes / one box-plot panel each
MAX_PANEL_COLUMNS = 4       # "panels" layout: up to this many groups in one row; more are split over two rows

# Figure layout (figure fractions). Stepwise draws a COUNT STRIP under the plot on the same speed axis: how many
# segments (or gaps) each level's numbers rest on (`_level_counts`) — the main axes then starts above it. The
# "panels" layout has no strip (its columns cannot share one axis); each panel writes its counts as n= instead.
_MAIN_RECT = (0.26, 0.12, 0.52, 0.80)          # main axes (continuous; stepwise "panels" frame)
_MAIN_ABOVE_STRIP = (0.26, 0.275, 0.52, 0.645)  # main axes above the count strip (stepwise)
_STRIP_RECT = (0.26, 0.12, 0.52, 0.12)          # the count strip
# Selector panels (`_build_grouped_panel`). A panel whose rows come out lower than _PANEL_DENSE_ROW_PT is "dense" —
# e.g. with the six fields of a three-sensor twin added to the list — and its labels would touch. It is then drawn
# with smaller labels and boxes, and every group gets one share more than it has rows: CheckButtons spreads n labels
# over n + 1 gaps, so otherwise the labels of a short group sit closer together than those of a long one.
_PANEL_DENSE_ROW_PT = 12.0                      # row height (points) below which a panel is dense
_PANEL_LABEL_PT, _PANEL_LABEL_PT_DENSE = 9, 8   # label font size (points): normal / dense
_PANEL_BOX_DENSE = 40                           # check-box size of a dense panel (points^2; normal: `box_size`)
_POINTS_PER_INCH = 72.0
_COUNT_COLOUR = "0.45"      # strip bar colour when one thing is counted (several: the line / group colours)
_COUNT_BAR_SPAN = 0.8       # share of the narrowest level gap that one level's bars fill together
_COUNT_AXIS_FLOOR = 0.7     # bottom of the strip's log count axis (just under 1, so a count of 1 shows as a bar)


class FeaturePlcPlot:
    """Interactive feature-vs-PLC plot for one `kind`: box/violin per level (stepwise) or hexbin density
    + trend (continuous), with a median/mean statistic toggle and — for stepwise — a box/violin shape
    toggle. Stepwise has feature show-toggles + a channel radio (x); continuous offers a shared
    feature+channel pool on both axes via category-grouped y (multi) and x (single) panels.

    Per-subject scale is fixed once from the values of the printing profiles, so the normalised
    multi-feature overlay stays comparable as the x subject / stat / selection change.
    """

    def __init__(self, profiles: list[profileData], kind: str, features: tuple[str, ...] = DEFAULT_FEATURES,
                 channels: tuple[str, ...] | None = None, initial_feature: str = "widthFlank",
                 initial_channel: str | None = None, profile_step: int = 1,
                 idle_speed: float = IDLE_SPEED) -> None:
        if kind not in ("stepwise", "continuous"):
            raise ValueError(f"kind must be 'stepwise' or 'continuous', got {kind!r}")
        if channels is None:
            channels = STEPWISE_CHANNELS if kind == "stepwise" else CONTINUOUS_CHANNELS
        if not features:
            raise ValueError("no features given")
        unknown = [k for k in (*features, *channels) if k not in FEATURE_DISPLAY]
        if unknown:
            raise ValueError(f"unknown features/channels (not in FEATURE_DISPLAY): {unknown}")
        if initial_feature not in features:
            raise ValueError(f"initial_feature {initial_feature!r} not in {features}")

        # only printing profiles (belt moving at the scan, pump on at the deposition — `printing_mask`), so
        # averages/trends reflect actual printing; `keep` indexes the shown profiles within the full list
        # (per-profile level arrays are built on the full list, below)
        printing = printing_mask(profiles, idle_speed)
        keep = np.flatnonzero(printing)
        if keep.size == 0:
            raise ValueError("no printing profiles (belt idle, pump off or rollerbandSpeedAtScan missing everywhere)")
        keep = keep[::profile_step]
        profs = [profiles[int(i)] for i in keep]

        # The groups compared when the list holds several runs: by material or by run (`compareGroups`); one
        # group = everything, drawn as for a single run. Membership is kept per profile of the full list (the
        # per-run tables index that) and per shown profile.
        modes = COMPARE_BY if run_count(profiles) > 1 else COMPARE_BY[:1]
        self._groups = {mode: compare_groups(profiles, mode) for mode in modes}
        self._group_full = {mode: group_index(groups) for mode, groups in self._groups.items()}
        self._group_kept = {mode: index[keep] for mode, index in self._group_full.items()}
        self._compare = modes[0]
        self._layout = _LAYOUTS[0]     # stepwise compare view: "overlay" or "panels"
        self._panel_axes: list = []    # the axes of the "panels" layout (rebuilt on every render)

        self._kind = kind
        self._stat = "median"
        self._shape = "box"
        # zone choice (all / continuous / breaking): which shown profiles count, by their isContinuousZone flag;
        # segments / gaps carry their own zone (`analysis_runs`)
        self._zone = ZONE_CHOICES[0]
        self._zone_kept = continuous_zone_flags(profs)
        self._ymode = "keep"    # multi-feature overlay y-axis: "keep" real unit when shared, else "scale" (0-1)
        self._suppress = False  # re-entrancy guard for the continuous x-panel's single-select behaviour
        # what the line above the plot explains (`_explain_selection`): the shown features in the order they were
        # ticked, and whether the x subject was picked after the last of them
        self._clicked: list[str] = [initial_feature]
        self._x_clicked = False
        self._rupturing_starts: dict = {}         # (channel, compare mode, group) -> rupturing start speed (stepwise)
        self._rupturing_logged: set = set()       # (channel, compare mode) whose rupturing start speeds were logged

        if kind == "continuous":
            # Any subject on either axis: one shared pool of features + channels. x = single-select
            # (self._channel holds the current x key, which may be a feature OR a channel), y = multi.
            subjects = tuple(dict.fromkeys((*features, *channels)))  # union, order preserved, deduped
            self._features = subjects           # the y-options drive `visible` in _render
            self._x_options = subjects
            self._y_options = subjects
            self._phys = {k: _feature_values(profs, k) for k in subjects}
            self._scale = {k: _scale_range(self._phys[k], CLIP_PERCENTILE) for k in subjects}
            self._channel = (initial_channel if initial_channel in subjects
                             else initial_feature if initial_feature in subjects else subjects[0])
            self._visible = {k: (k == initial_feature) for k in subjects}
        else:  # stepwise: discrete channels on x (box/violin per level), features on y
            self._features = tuple(features)
            self._y_options = self._features
            # per-feature physical values (None -> NaN) and a fixed robust 0-1 scale for the overlay
            self._phys = {f: _feature_values(profs, f) for f in self._features}
            self._scale = {f: _scale_range(self._phys[f], CLIP_PERCENTILE) for f in self._features}
            # per-channel physical values; force-show every configured channel (constants included), drop
            # only a channel with no finite value at all (nothing to plot).
            chan_vals = {c: _feature_values(profs, c) for c in channels}
            self._chan = {c: v for c, v in chan_vals.items() if np.isfinite(v).any()}
            self._channels = [c for c in channels if c in self._chan]
            if not self._channels:
                raise ValueError("no PLC channels with any data")
            self._x_options = tuple(self._channels)
            self._channel = initial_channel if initial_channel in self._chan else self._channels[0]
            self._visible = {f: (f == initial_feature) for f in self._features}
            # Each profile's LEVEL of every channel: its value where the channel is held, NaN on a transient
            # (a ramp step / blip held for less than MIN_LEVEL_DWELL_S), which belongs to no level. Built on
            # the FULL profile list — dwell times need the uninterrupted sequence — then cut to the shown set.
            # `channel_levels` works in the channel's raw unit; scaled to the display unit like the values.
            self._full_level = {c: channel_levels(profiles, c) * FEATURE_DISPLAY[c][1] for c in channels}
            self._level = {c: self._full_level[c][keep] for c in self._channels}
            # Precompute one datapoint per run (segment/defect) for the RUN_FEATURES, from the FULL profile
            # list (the printing filter + decimation break run contiguity). Also keep the full channel arrays
            # + printing mask so each run's channel level(s) can be looked up per active channel.
            self._build_run_table(profiles, channels, printing)
            self._seg_id = self._full_seg_id[keep]  # segment number of every shown profile (-1 = not in one)

        logger.info("Feature-vs-PLC (%s): %d printing profiles (step %d), %d x-options, %d y-options",
                    kind, len(profs), profile_step, len(self._x_options), len(self._y_options))
        self._build_figure()
        self._render()

    def _build_run_table(self, profiles: list[profileData], channels: tuple[str, ...],
                         printing: np.ndarray) -> None:
        """Precompute per-run datapoints for the RUN_FEATURES and the full-list lookups they need.

        Builds `self._runs = {"segment": [...], "defect": [...]}` where each entry is
        `(idx, {feature: display_value}, in a continuous zone)` — the kept segments and the gaps between filament
        of `analysis_runs`; `self._full_chan` (full channel arrays) and `self._full_printing` (the `printing_mask`
        over the full list). Also overwrites each run feature's normalisation scale with one derived from its
        per-run values, so the overlay 0-1 mapping matches the plot.
        """
        seg = _segment_mask(profiles)  # cleaned isSegment — segments vs defect gaps
        capture = capture_ids(profiles)  # several runs in one list: a segment / gap ends where its run ends
        self._full_seg_id = _segment_ids(seg, capture)  # for counting the segments a level's profiles come from
        self._full_chan = {c: _feature_values(profiles, c) for c in channels}
        self._full_printing = printing
        selected = analysis_runs(profiles, printing)
        self._runs = {"segment": [], "defect": []}
        for kind_key, runs, feats in (("segment", selected["segment"], SEGMENT_FEATURES),
                                      ("defect", selected["gap"], DEFECT_FEATURES)):
            for idx, continuous in runs:
                head = profiles[int(idx[0])]
                # per-feature display value; a missing feature (None / NaN — e.g. the rupture fields on a
                # segment that ended thick) becomes NaN, so that feature's runs are skipped downstream while
                # the run still contributes the features it does have (e.g. its taper).
                values = {}
                for f in feats:
                    v = getattr(head, f)
                    values[f] = (float(v) * FEATURE_DISPLAY[f][1]
                                 if v is not None and np.isfinite(float(v)) else np.nan)
                self._runs[kind_key].append((idx, values, continuous))
        # break features: where the breaks are, the belt between each run's first and last filament (the empty
        # lead-in / run-out is no print), the belt travel per profile (m) and the deposition speed (for
        # breaks / s); the belt pieces of each channel are cut on first use (`_belt_pieces`)
        self._full_capture = capture
        self._full_zone = continuous_zone_flags(profiles)  # for the share of a level's belt in a breaking zone
        self._full_break = _break_starts(seg, capture)
        self._full_span = filament_span(seg, printing, capture)
        self._full_dist_m = profile_advance_distances(profiles) * PROFILE_UNITS_TO_MM / 1000.0
        # what a belt piece is measured from, per profile of the full list (`_cut_pieces`)
        self._belt = BeltArrays(dist_m=self._full_dist_m, breaks=self._full_break,
                                speed=_feature_values(profiles, BELT_SPEED), filament=seg,
                                deposited=deposited_volumes(profiles), pumped=pumped_volumes(profiles))
        self._pieces: dict[str, list] = {}   # channel -> all belt pieces (`_belt_pieces`)
        self._totals: dict[str, list] = {}   # channel -> the per-run level totals (`_level_totals`)
        self._counted: dict[str, list] = {}  # channel -> the pieces the break features count (`_break_pieces`)
        # the last filament profile of every run's span: the piece that ends there is no datapoint of the break
        # features (see `_break_pieces`)
        last_of_span = self._full_span.copy()
        last_of_span[:-1] &= ~(self._full_span[1:] & (capture[1:] == capture[:-1]))
        self._span_ends = {int(i) for i in np.flatnonzero(last_of_span)}
        # per-run normalisation scale for the run features (break features: their pieces on the initial channel)
        for f in self._features:
            if f in PIECE_FEATURES:
                vals = np.array([v[f] for _, _, v in self._break_pieces(self._channel)], dtype=float)
            elif f in LEVEL_TOTAL_FEATURES:
                vals = np.array([v[f] for _, _, v in self._level_totals(self._channel)], dtype=float)
            elif f in RUN_FEATURES:
                bucket = "segment" if f in SEGMENT_FEATURES else "defect"
                vals = np.array([v[f] for _, v, _ in self._runs[bucket]], dtype=float)
            else:
                continue
            if vals.size:
                self._scale[f] = _scale_range(vals, CLIP_PERCENTILE)

    def _break_pieces(self, channel: str) -> list[tuple[float, np.ndarray, dict[str, float]]]:
        """The belt pieces the piece features (`PIECE_FEATURES`: break features, filament share) count on
        `channel`: the `_belt_pieces` without the piece that ends at a run's last filament (the end of its
        `filament_span`).

        That piece is left out because it counts too few breaks. Its belt ends exactly at a filament end, so it
        holds one segment more than gaps: about half a break too few where the filament breaks regularly
        (measured: 0.4-0.6 in a 1 m window). Several runs also end with a run-out — a long gap and a short stub.
        A run whose last filament lies on a stretch too short for a piece, or on a transient, loses none.
        """
        if channel not in self._counted:
            self._counted[channel] = [piece for piece in self._belt_pieces(channel)
                                      if int(piece[1][-1]) not in self._span_ends]
        return self._counted[channel]

    def _belt_pieces(self, channel: str) -> list[tuple[float, np.ndarray, dict[str, float]]]:
        """All belt pieces on `channel` (cut once per channel, then kept): every run's stretch of printing
        profiles on one level of the channel — only between the run's first and last filament
        (`filament_span`) — cut by `_cut_pieces`. Each entry is (level, profile indices into the full list,
        {piece feature: value}). The piece features count them without each run's last (`_break_pieces`); the
        rupturing start speed takes them all."""
        if channel not in self._pieces:
            level, printing = self._full_level[channel], self._full_printing & self._full_span
            pieces = []
            for lv in np.unique(level[printing & np.isfinite(level)]):
                for stretch in _contiguous_runs(printing & (level == lv), self._full_capture):
                    pieces.extend((float(lv), idx, values) for idx, values in _cut_pieces(stretch, self._belt))
            self._pieces[channel] = pieces
        return self._pieces[channel]

    # --- statistics -----------------------------------------------------------------------------
    def _spearman(self, xv: np.ndarray, yv: np.ndarray) -> float:
        """Spearman rank correlation over the pairs finite in both (NaN if too few or x is constant)."""
        m = np.isfinite(xv) & np.isfinite(yv)
        if int(np.count_nonzero(m)) < 3:
            return float("nan")
        xm, ym = xv[m], yv[m]
        if np.all(xm == xm[0]) or np.all(ym == ym[0]):  # either side constant -> undefined; skip scipy warn
            return float("nan")
        r, _ = spearmanr(xm, ym)
        return float(r)

    def _central(self, values: np.ndarray) -> tuple[float, float, float]:
        """Central statistic + spread band per the stat toggle: (mean, mean-std, mean+std) or
        (median, 25th pct, 75th pct)."""
        if self._stat == "mean":
            m, s = float(np.mean(values)), float(np.std(values))
            return m, m - s, m + s
        return (float(np.median(values)), float(np.percentile(values, 25)),
                float(np.percentile(values, 75)))

    def _levels(self, channel: str) -> np.ndarray:
        """The channel's fixed set of x-axis levels: the sorted distinct values it is HELD at over the printing
        profiles (transients — ramp steps, blips — are no level; see `plateau_levels`). Not narrowed by the zone
        choice, so the axis stays put when the zone changes."""
        lv = self._level[channel]
        return np.unique(lv[np.isfinite(lv)])

    def _in_zone(self, values: np.ndarray) -> np.ndarray:
        """`values` (one per shown profile) with NaN where the profile lies outside the zone choice, so it drops
        out of every per-profile statistic (levels, trends, correlations, counts)."""
        if self._zone == "all":
            return values
        return np.where(zone_mask(self._zone_kept, self._zone), values, np.nan)

    def _run_level_values(self, feature: str, channel: str, group: "int | None" = None) -> tuple[dict, dict]:
        """Per-run datapoints of a RUN_FEATURE grouped by the active channel's level.

        Returns `(per_level, counts)` mapping level -> list of per-run values / surviving-run count.
        The runs are the kept segments / the gaps between filament (`analysis_runs`) inside the zone choice; a
        run is dropped if it spans more than one level of `channel` over its printing profiles, touches a
        transient of it, or has no printing profile with channel data — so each surviving run sits at exactly
        one level. `group` (compare view) keeps only the segments / defects of that group of the active
        "compare by" mode. A break feature takes one value per belt piece instead (`_break_pieces`; every
        piece sits on one level by construction; the zone choice does not apply), a level total one value per
        run and level (`_level_totals`; no zone choice either).
        """
        if feature in PIECE_FEATURES:
            return self._break_level_values(feature, channel, group)
        if feature in LEVEL_TOTAL_FEATURES:
            return self._total_level_values(feature, channel, group)
        bucket = "segment" if feature in SEGMENT_FEATURES else "defect"
        chan, level, printing = self._full_chan[channel], self._full_level[channel], self._full_printing
        member = self._group_full[self._compare]
        per_level: dict[float, list[float]] = {}
        counts: dict[float, int] = {}
        for idx, values, continuous in self._runs[bucket]:
            if group is not None and member[int(idx[0])] != group:
                continue
            if not run_in_zone(continuous, self._zone):
                continue
            if not np.isfinite(values[feature]):  # this feature is absent on this run (e.g. no rupture) -> skip
                continue
            ch = level[idx][printing[idx] & np.isfinite(chan[idx])]  # the run's printing profiles with channel data
            if not np.all(np.isfinite(ch)):  # part of the run belongs to a transient of the channel
                continue
            lv = np.unique(ch)
            if lv.size != 1:  # straddles >1 level, or no printing profile with channel data
                continue
            key = float(lv[0])
            per_level.setdefault(key, []).append(values[feature])
            counts[key] = counts.get(key, 0) + 1
        return per_level, counts

    def _break_level_values(self, feature: str, channel: str, group: "int | None" = None) -> tuple[dict, dict]:
        """`_run_level_values` for a break feature: its value of every belt piece on `channel`, by level
        (`group`: only the pieces of that compare group). A piece without a value (breakFrequency of a piece
        without a valid deposition speed) is left out."""
        member = self._group_full[self._compare]
        per_level: dict[float, list[float]] = {}
        counts: dict[float, int] = {}
        for lv, idx, values in self._break_pieces(channel):
            if (group is not None and member[int(idx[0])] != group) or not np.isfinite(values[feature]):
                continue
            per_level.setdefault(lv, []).append(values[feature])
            counts[lv] = counts.get(lv, 0) + 1
        return per_level, counts

    # --- per-run level totals -----------------------------------------------------------------------
    def _level_totals(self, channel: str) -> list[tuple[float, int, dict[str, float]]]:
        """The level totals on `channel` (worked out once per channel): for every run and every level of the
        channel, over all the run's printing profiles between its first and last filament on that level
        (`run_level_profiles`), given at least `BALANCE_MIN_LEVEL_BELT_M` of belt. Each entry is (level, a
        profile index of that run — for the compare group, {level-total feature: value})."""
        if channel not in self._totals:
            counted = self._full_printing & self._full_span
            totals = []
            for _, lv, idx in run_level_profiles(self._full_level[channel], counted, self._full_capture):
                if float(self._full_dist_m[idx].sum()) < BALANCE_MIN_LEVEL_BELT_M:
                    continue
                totals.append((lv, int(idx[0]),
                               {MASS_BALANCE_TOTAL: mass_balance(self._belt.deposited, self._belt.pumped, idx)}))
            self._totals[channel] = totals
        return self._totals[channel]

    def _total_level_values(self, feature: str, channel: str, group: "int | None" = None) -> tuple[dict, dict]:
        """`_run_level_values` for a level-total feature: per level of `channel`, one value per run (`group`:
        only the runs of that compare group). A run without a value there (pumped volume unknown) is left out."""
        member = self._group_full[self._compare]
        per_level: dict[float, list[float]] = {}
        counts: dict[float, int] = {}
        for lv, first, values in self._level_totals(channel):
            if (group is not None and member[first] != group) or not np.isfinite(values[feature]):
                continue
            per_level.setdefault(lv, []).append(values[feature])
            counts[lv] = counts.get(lv, 0) + 1
        return per_level, counts

    # --- rupturing start speed --------------------------------------------------------------------
    def _breaking_share(self, channel: str, group: "int | None" = None) -> dict[float, float]:
        """Per level of `channel`, the share (0-1) of its belt that lies in a breaking zone (outside
        `isContinuousZone`), over all belt pieces (`_belt_pieces` — each run's last piece included: a share of
        belt has no counting effect at a run's end). `group`: only the pieces of that compare group. The zone
        choice does not apply."""
        member = self._group_full[self._compare]
        totals: dict[float, list[float]] = {}  # level -> [metres in a breaking zone, metres]
        for lv, idx, _ in self._belt_pieces(channel):
            if group is not None and member[int(idx[0])] != group:
                continue
            metres = self._full_dist_m[idx]
            entry = totals.setdefault(lv, [0.0, 0.0])
            entry[0] += float(metres[~self._full_zone[idx]].sum())
            entry[1] += float(metres.sum())
        return {lv: breaking / total for lv, (breaking, total) in totals.items() if total > 0}

    def _rupturing_start(self, channel: str, group: "int | None" = None) -> "tuple[float, float, float] | None":
        """The rupturing start speed on `channel` as (value, lower level, upper level) in the channel's display
        unit (`rupturing_start_speed` on `_breaking_share`); None on a channel it is not defined on
        (`RUPTURING_START_CHANNELS`) or where the levels do not bracket it. `group`: of that group of the active
        "compare by" mode. Worked out once per (channel, compare mode, group)."""
        if self._kind != "stepwise" or channel not in RUPTURING_START_CHANNELS:
            return None
        key = (channel, self._compare, group)
        if key not in self._rupturing_starts:
            shares = self._breaking_share(channel, group)
            levels = np.array(sorted(shares))
            self._rupturing_starts[key] = rupturing_start_speed(levels, np.array([shares[lv] for lv in levels]))
        return self._rupturing_starts[key]

    def rupturing_start_speeds(self) -> "dict[str, tuple[float, float, float] | None]":
        """The rupturing start speed of every group of the active "compare by" mode on the current x channel.

        Returns group label -> (rupturing start, lower level, upper level) in the channel's display unit (m/s on
        the belt speed, a ratio on the draw ratio), or None where the group's levels do not bracket it or the
        channel has none. One group (a single run, or an untagged list) has the label of that group ("" when
        untagged). Empty for the continuous kind.
        """
        if self._kind != "stepwise":
            return {}
        groups = self._groups[self._compare]
        if len(groups) == 1:
            return {groups[0].label: self._rupturing_start(self._channel)}
        return {group.label: self._rupturing_start(self._channel, number) for number, group in enumerate(groups)}

    def _log_rupturing_starts(self) -> None:
        """Log the rupturing start speed of every group, once per (x channel, compare mode) — the numbers to read
        off, one line per group."""
        key = (self._channel, self._compare)
        if self._kind != "stepwise" or self._channel not in RUPTURING_START_CHANNELS or key in self._rupturing_logged:
            return
        self._rupturing_logged.add(key)
        unit = FEATURE_DISPLAY[self._channel][2]
        for label, found in self.rupturing_start_speeds().items():
            name = label or "all profiles"
            if found is None:
                logger.info("Rupturing start (%s) %s: not bracketed by the levels", self._channel, name)
            else:
                logger.info("Rupturing start (%s) %s: %.3g %s, between %g and %g", self._channel, name,
                            found[0], unit, found[1], found[2])

    def _rupturing_start_text(self, channel: str, found: tuple[float, float, float]) -> str:
        """The label of the rupturing start line: its value with the channel's unit and the two levels around
        it."""
        unit = FEATURE_DISPLAY[channel][2]
        value = f"{found[0]:.3g} {unit}" if unit else f"{found[0]:.3g}"
        return f"rupturing start {value}  ({found[1]:g} – {found[2]:g})"

    def _draw_rupturing_start(self, ax: plt.Axes, channel: str, colour: "str | tuple", group: "int | None" = None,
                            band: bool = True, value_as: "str | None" = None) -> bool:
        """Mark the rupturing start speed (`_rupturing_start`) on `ax`: a dashed vertical line, with `band` the
        interval between the two levels around it shaded. `value_as` says where its value is written: "legend"
        (the line gets a legend entry; the caller draws the legend), "along" (small, along the line — for the
        narrow panels) or None (the caller writes it). Draws nothing where there is none; returns whether it
        drew. Call it after the y-axis is set and before the x-axis is fixed."""
        found = self._rupturing_start(channel, group)
        if found is None:
            return False
        value, lower, upper = found
        text = self._rupturing_start_text(channel, found)
        if band:
            ax.axvspan(lower, upper, color=colour, alpha=_RUPTURING_START_BAND_ALPHA, linewidth=0, zorder=0)
        ax.axvline(value, color=colour, linestyle="--", linewidth=1.3, zorder=4,
                   label=text if value_as == "legend" else "_nolegend_")
        if value_as == "along":  # x in data coords, y in axes fraction; upright, 3 points left of the line
            ax.annotate(text, xy=(value, 0.86), xycoords=ax.get_xaxis_transform(), xytext=(-3, 0),
                        textcoords="offset points", rotation=90, ha="right", va="top", fontsize=7, color=colour)
        return True

    def _binned_trend(self, xs: np.ndarray, ys: np.ndarray) -> tuple[np.ndarray, ...]:
        """Central stat (+ spread band, per the stat toggle) of ys within `N_TREND_BINS` quantile bins
        of xs; returns (bin centres, central, band_low, band_high). Empty when there are no points
        (e.g. an all-NaN x-subject leaves no finite x/y pairs — np.quantile would otherwise raise)."""
        if xs.size == 0:
            return np.array([]), np.array([]), np.array([]), np.array([])
        edges = np.unique(np.quantile(xs, np.linspace(0.0, 1.0, N_TREND_BINS + 1)))
        if edges.size < 2:
            return np.array([]), np.array([]), np.array([]), np.array([])
        idx = np.clip(np.digitize(xs, edges[1:-1]), 0, edges.size - 2)
        centres, central, low, high = [], [], [], []
        for k in range(edges.size - 1):
            sel = idx == k
            if np.any(sel):
                c, band_lo, band_hi = self._central(ys[sel])
                centres.append(float(np.median(xs[sel])))
                central.append(c); low.append(band_lo); high.append(band_hi)
        return np.array(centres), np.array(central), np.array(low), np.array(high)

    def _legend_label(self, feature: str, channel_vals: np.ndarray) -> str:
        """Overlay legend entry: feature name + its Spearman r against the current channel."""
        r = self._spearman(channel_vals, self._phys[feature])
        return f"{feature}  r={r:+.2f}" if np.isfinite(r) else f"{feature}  r=n/a"

    # --- figure / widgets -----------------------------------------------------------------------
    def _build_figure(self) -> None:
        """Lay out the main axes + colour-bar axes, the stat toggle, and the feature/channel selectors.

        Stepwise keeps two single widgets (feature checkboxes on the left, a channel radio on the right)
        plus a box/violin shape radio. Continuous instead offers a shared feature+channel pool on BOTH
        axes, via two category-grouped CheckButtons panels: y (multi-select) left, x (single-select,
        enforced in `_on_xpick`) right."""
        self.fig = plt.figure(figsize=(16, 8.5))
        self.ax = self.fig.add_axes(_MAIN_RECT)
        self._explain = ExplanationLine(self.fig, self.ax)  # what the subject selected last is, above the title
        # stepwise: the count strip under the plot, on the same speed axis (zooming one moves the other)
        self._count_ax = (self.fig.add_axes(_STRIP_RECT, sharex=self.ax) if self._kind == "stepwise" else None)
        self.cax = self.fig.add_axes((0.795, 0.12, 0.015, 0.80))  # hexbin colour bar (continuous only)
        self._stat_ax = self.fig.add_axes((0.855, 0.08, 0.065, 0.15), frame_on=True)
        self._stat_ax.set_title("stat", fontsize=11)
        self._stat_radio = RadioButtons(self._stat_ax, list(_STATS), active=_STATS.index(self._stat))
        self._stat_radio.on_clicked(self._on_stat)
        # zone choice (all / continuous / breaking), next to the stat radio
        self._zone_ax = self.fig.add_axes((0.925, 0.08, 0.07, 0.15), frame_on=True)
        self._zone_ax.set_title("zone", fontsize=11)
        self._zone_radio = RadioButtons(self._zone_ax, list(ZONE_CHOICES), active=ZONE_CHOICES.index(self._zone))
        for t in self._zone_radio.labels:
            t.set_fontsize(9)
        self._zone_radio.on_clicked(self._on_zone)

        # multi-feature overlay y-axis mode: "keep unit" (default; real unit when the shown features share
        # one) vs "scale" (normalised 0-1). Only affects the 2+-feature overlay; a lone feature is always
        # real. Bottom-right, below the stat radio (a strip free in both the stepwise and continuous layouts).
        self._ymode_ax = self.fig.add_axes((0.855, 0.005, 0.14, 0.062), frame_on=True)
        self._ymode_ax.set_title("overlay y-axis", fontsize=8)
        self._ymode_radio = RadioButtons(self._ymode_ax, ["keep unit", "scale"],
                                         active=(0 if self._ymode == "keep" else 1))
        for t in self._ymode_radio.labels:
            t.set_fontsize(9)
        self._ymode_radio.on_clicked(self._on_ymode)

        self._shape_radio = None
        if self._kind == "continuous":
            # any subject on either axis -> grouped panels, y (multi) left, x (single) right
            self._y_groups = self._build_grouped_panel(
                (0.008, 0.05, 0.165, 0.90), self._y_options, self._on_show,
                {k: self._visible[k] for k in self._y_options}, "y: show (multi)")
            self._x_groups = self._build_grouped_panel(
                (0.828, 0.26, 0.168, 0.66), self._x_options, self._on_xpick,
                {k: (k == self._channel) for k in self._x_options}, "x: pick one")
        else:
            # feature panel: category-grouped multi-select (same Geometry/Segment/PLC grouping as the heat
            # map and the continuous view), sitting above the shape radio; channel picker stays a single radio
            self._show_groups = self._build_grouped_panel(
                (0.008, 0.28, 0.165, 0.64), self._features, self._on_show,
                {f: self._visible[f] for f in self._features}, "features (show)")
            self._chan_ax = self.fig.add_axes((0.855, 0.30, 0.14, 0.60), frame_on=True)
            self._chan_ax.set_title("channel (x)", fontsize=11)
            self._chan_radio = RadioButtons(self._chan_ax, self._channels,
                                            active=self._channels.index(self._channel))
            self._chan_radio.on_clicked(self._on_channel)
            # shape (box/violin) only applies to the per-level view
            self._shape_ax = self.fig.add_axes((0.015, 0.06, 0.15, 0.16), frame_on=True)
            self._shape_ax.set_title("shape", fontsize=11)
            self._shape_radio = RadioButtons(self._shape_ax, list(_SHAPES), active=_SHAPES.index(self._shape))
            self._shape_radio.on_clicked(self._on_shape)

        # Compare view (several runs only): what to compare by and — stepwise — how to lay the groups out.
        # In the bottom strip right of the x-axis label, which is free in both kinds.
        self._compare_radio = None
        self._layout_radio = None
        if len(self._groups) > 1:
            self._compare_ax = self.fig.add_axes((0.615, 0.008, 0.08, 0.058), frame_on=True)
            self._compare_ax.set_title("compare by", fontsize=8)
            self._compare_radio = RadioButtons(self._compare_ax, list(self._groups), active=0)
            self._compare_radio.on_clicked(self._on_compare)
            radios = [self._compare_radio]
            if self._kind == "stepwise":
                self._layout_ax = self.fig.add_axes((0.705, 0.008, 0.08, 0.058), frame_on=True)
                self._layout_ax.set_title("groups as", fontsize=8)
                self._layout_radio = RadioButtons(self._layout_ax, list(_LAYOUTS), active=0)
                self._layout_radio.on_clicked(self._on_layout)
                radios.append(self._layout_radio)
            for radio in radios:
                for t in radio.labels:
                    t.set_fontsize(9)

    def _build_grouped_panel(self, region: tuple[float, float, float, float], keys: tuple[str, ...],
                             on_click, states: dict[str, bool], title: str,
                             box_size: int = 64) -> list[tuple[CheckButtons, list[str]]]:
        """Draw a category-grouped CheckButtons panel inside `region` (x, y, w, h in figure fractions):
        one CheckButtons per non-empty SELECTOR_CATEGORIES group under a bold header. Returns
        `[(CheckButtons, [keys]), ...]`; multi- vs single-select is enforced by `on_click`. Row height is
        uniform across groups (each group's axes height ∝ its key count). A panel with so many rows that the
        labels would touch is drawn dense (see `_PANEL_DENSE_ROW_PT`)."""
        groups = group_by_category(keys)
        rx, ry, rw, rh = region
        self.fig.text(rx, ry + rh + 0.012, title, fontsize=11, ha="left", fontweight="bold")
        total_rows = sum(len(g) for _, g in groups)
        n_groups = len(groups)
        h_head, gap = 0.024, 0.012
        avail = rh - n_groups * h_head - max(0, n_groups - 1) * gap
        row_h = avail / total_rows if total_rows else avail
        dense = row_h * self.fig.get_figheight() * _POINTS_PER_INCH < _PANEL_DENSE_ROW_PT
        if dense:  # one share more per group than it has rows -> the same label spacing in every group
            row_h = avail / (total_rows + n_groups)
            box_size = _PANEL_BOX_DENSE
        out: list[tuple[CheckButtons, list[str]]] = []
        top = ry + rh
        for name, gkeys in groups:
            n = len(gkeys)
            self.fig.text(rx, top - h_head / 2, name, fontsize=10, fontweight="bold",
                          va="center", ha="left", color="0.2")
            body_h = (n + 1 if dense else n) * row_h
            body_bot = top - h_head - body_h
            panel = self.fig.add_axes((rx, body_bot, rw, body_h), frame_on=False)
            panel.set_xticks([]); panel.set_yticks([])
            cb = CheckButtons(panel, list(gkeys), [states.get(k, False) for k in gkeys],
                              frame_props={"s": box_size}, check_props={"s": box_size})
            for txt in cb.labels:
                txt.set_fontsize(_PANEL_LABEL_PT_DENSE if dense else _PANEL_LABEL_PT)
            cb.on_clicked(on_click)
            out.append((cb, list(gkeys)))
            top = body_bot - gap
        return out

    def _feature_panels(self) -> list[tuple[CheckButtons, list[str]]]:
        """The grouped feature check-box panels (y-panel for continuous, feature panel for stepwise)."""
        return self._y_groups if self._kind == "continuous" else self._show_groups

    def _on_show(self, label: str) -> None:
        # multi-select over every grouped feature panel — single-select while several groups are compared
        if self._suppress:
            return
        for cb, keys in self._feature_panels():
            for k, status in zip(keys, cb.get_status()):
                self._visible[k] = bool(status)
        if len(self._groups[self._compare]) > 1:
            self._keep_one_feature(label)
        self._clicked = [f for f in self._clicked if f != label] + ([label] if self._visible.get(label) else [])
        self._x_clicked = False  # a feature was clicked last: the line above the plot explains a feature
        self._render()

    def _explain_selection(self) -> None:
        """Say above the plot what the subject selected last is: the x subject if it was picked last (or no
        feature is shown), else the shown feature ticked last."""
        shown = [f for f in self._clicked if self._visible.get(f)] or [f for f in self._features if self._visible[f]]
        self._clicked = shown
        self._explain.show(self._channel if self._x_clicked or not shown else shown[-1])

    def _keep_one_feature(self, prefer: "str | None") -> None:
        """Compare view: colour means the group, so only one feature can be shown. Untick every ticked
        feature but one — `prefer` if it is ticked, else the first ticked. (Each corrective `set_active`
        re-fires `_on_show`, hence the `_suppress` guard.)"""
        shown = [f for f in self._features if self._visible[f]]
        if len(shown) <= 1:
            return
        keep = prefer if prefer in shown else shown[0]
        self._suppress = True
        for cb, keys in self._feature_panels():
            for i, k in enumerate(keys):
                if self._visible[k] and k != keep:
                    cb.set_active(i)
                    self._visible[k] = False
        self._suppress = False

    def _on_compare(self, label: str) -> None:
        """Radio callback: switch what is compared (material / run)."""
        self._compare = label
        if len(self._groups[label]) > 1:
            self._keep_one_feature(None)
        self._render()

    def _on_layout(self, label: str) -> None:
        """Radio callback (stepwise compare view): the groups as lines on one axes, or one panel per group."""
        self._layout = label
        self._render()

    def _on_xpick(self, label: str) -> None:
        """Continuous x-panel single-select: make `label` the sole checked x key across all groups.
        Re-entrant (each corrective `set_active` re-fires this), so guard with `self._suppress`."""
        if self._suppress:
            return
        self._channel = label
        self._x_clicked = True  # the line above the plot explains the x subject
        self._suppress = True
        for cb, keys in self._x_groups:  # force exactly the clicked key checked, everything else off
            for i, (cur, want) in enumerate(zip(cb.get_status(), [k == label for k in keys])):
                if cur != want:
                    cb.set_active(i)
        self._suppress = False
        self._render()

    def _on_channel(self, label: str) -> None:
        self._channel = label
        self._x_clicked = True  # the line above the plot explains the x channel
        self._render()

    def _on_stat(self, label: str) -> None:
        self._stat = label
        self._render()

    def _on_zone(self, label: str) -> None:
        """Radio callback: which zones count — all, the continuous zones, or the breaking zones."""
        self._zone = label
        self._render()

    def _on_shape(self, label: str) -> None:
        self._shape = label
        self._render()

    def _on_ymode(self, label: str) -> None:
        """Overlay y-axis toggle: 'keep unit' draws same-unit features in their real unit, 'scale' normalises."""
        self._ymode = "keep" if label == "keep unit" else "scale"
        self._render()

    # --- rendering ------------------------------------------------------------------------------
    def _render(self) -> None:
        """Clear and rebuild the main axes for the current channel and visible features.

        The render kind is fixed by `self._kind`; the plot *type* still changes with the selection
        (single vs multiple features, box vs violin), so the axes are rebuilt from scratch each call.
        """
        for panel in self._panel_axes:  # the panels of a previous "panels" render
            panel.remove()
        self._panel_axes = []
        self.ax.clear()
        self.ax.set_frame_on(True)
        self.cax.clear()
        self.cax.set_visible(False)
        channel = self._channel
        # x from the active x key: the channel's per-profile LEVEL (stepwise; NaN on a transient, so those
        # profiles drop out of the per-level groups and the correlation) or any subject's values (continuous);
        # NaN too outside the zone choice
        x = self._in_zone(self._level[channel] if self._kind == "stepwise" else self._phys[channel])
        visible = [f for f in self._features if self._visible[f]]
        groups = self._groups[self._compare]
        what = self._kind if self._zone == "all" else f"{self._kind}, {self._zone} zones"
        in_panels = False
        # stepwise: the count strip under the plot, unless nothing is shown or the groups are drawn as panels.
        # Laid out before drawing, since the panels are placed inside the main axes' frame.
        strip = (self._count_ax is not None and bool(visible)
                 and not (len(groups) > 1 and self._layout == "panels"))
        if self._count_ax is not None:
            self._count_ax.clear()  # after the main axes: re-links the shared speed axis to it
            self._count_ax.set_visible(strip)
            self.ax.set_position(_MAIN_ABOVE_STRIP if strip else _MAIN_RECT)
        counted: list[tuple[str, "str | tuple", "int | None"]] = []  # (feature, colour, group) for the strip
        self._log_rupturing_starts()

        if not visible:
            self.ax.text(0.5, 0.5, "no feature selected", ha="center", va="center",
                         transform=self.ax.transAxes, fontsize=13, color="0.4")
        elif len(groups) > 1:  # compare view: one feature, one colour per group
            visible = visible[:1]
            in_panels = self._render_groups(x, visible[0], groups)
            what = f"{what}, by {self._compare}"
            counted = [(visible[0], group.colour, number) for number, group in enumerate(groups)]
        elif self._kind == "stepwise":
            counted = self._render_stepwise(x, visible)
        else:
            self._render_continuous(x, visible)

        chan_unit = FEATURE_DISPLAY[channel][2]
        xlabel = f"{channel} [{chan_unit}]" if chan_unit else channel
        if strip:  # the strip carries the speed ticks and the axis label
            self._draw_count_strip(counted, self._levels(channel))
            self.ax.tick_params(labelbottom=False)
            self._count_ax.set_xlabel(xlabel, fontsize=12)
        else:
            self.ax.tick_params(labelbottom=True)
            self.ax.set_xlabel(xlabel, fontsize=12)
        self.ax.set_title(f"{('  '.join(visible)) or '—'}  vs  {channel}   ({what})", fontsize=12)
        if not in_panels:  # (in the panels layout the main axes is only the frame around the panels)
            self.ax.grid(True, alpha=0.3)
        self._explain_selection()
        self.fig.canvas.draw_idle()

    # --- compare view: several groups (materials / runs), one feature ---------------------------------
    def _render_groups(self, x: np.ndarray, feature: str, groups: list[Group]) -> bool:
        """Draw `feature` for every group of the active "compare by" mode. Returns True when it drew the
        "panels" layout (the main axes is then only the frame around the panels)."""
        member = self._group_kept[self._compare]  # group number of every shown profile
        if self._kind == "continuous":
            self._draw_groups_continuous(x, feature, groups, member)
            return False
        levels = self._levels(self._channel)
        if self._layout == "panels":
            self._draw_groups_panels(x, feature, groups, member, levels)
            return True
        self._draw_groups_overlay(x, feature, groups, member, levels)
        self._apply_fixed_xaxis(levels)
        return False

    def _group_label(self, group: Group, r: float) -> str:
        """Legend / panel title of a group: its label + its own Spearman r against the x subject."""
        return f"{group.label}  r={r:+.2f}" if np.isfinite(r) else f"{group.label}  r=n/a"

    def _group_spearman(self, feature: str, x: np.ndarray, member: np.ndarray, number: int) -> float:
        """Spearman r of `feature` vs the x subject within group `number`: over its per-run points for a run
        feature in the stepwise kind, else over its profiles."""
        if self._kind == "stepwise" and feature in RUN_FEATURES:
            per_level, _ = self._run_level_values(feature, self._channel, number)
            xs = np.array([lv for lv, vals in per_level.items() for _ in vals])
            ys = np.array([v for vals in per_level.values() for v in vals])
            return self._spearman(xs, ys)
        inside = member == number
        return self._spearman(x[inside], self._phys[feature][inside])

    def _band_name(self) -> str:
        """What the shaded band around a central line is, per the stat toggle."""
        return "median, 25-75 % band" if self._stat == "median" else "mean, ±std band"

    def _set_feature_ylabel(self, feature: str) -> None:
        """y-axis label: the feature in its real unit."""
        unit = FEATURE_DISPLAY[feature][2]
        self.ax.set_ylabel(f"{feature} [{unit}]" if unit else feature, fontsize=12)

    def _draw_groups_overlay(self, x: np.ndarray, feature: str, groups: list[Group], member: np.ndarray,
                             levels: np.ndarray) -> None:
        """Stepwise compare view, "overlay": per group one line through its central value at every level
        (per profile, or per segment / defect for a run feature at levels with > 3 of them) with its band."""
        _draw_reference_line(self.ax, feature)
        for number, group in enumerate(groups):
            if feature in RUN_FEATURES:
                pos, cen, blo, bhi = self._run_level_central(feature, self._channel, number)
            else:
                pos, cen, blo, bhi = self._regular_level_central(feature, x, levels, member == number)
            label = self._group_label(group, self._group_spearman(feature, x, member, number))
            if not pos:
                continue
            self.ax.plot(pos, cen, marker="o", lw=1.8, color=group.colour, label=label)
            self.ax.fill_between(pos, blo, bhi, color=group.colour, alpha=0.15)
            # the group's rupturing start speed: only the line (the shaded intervals of several groups would lie
            # on top of each other, and the value is not written into the legend)
            self._draw_rupturing_start(self.ax, self._channel, group.colour, number, band=False)
        self._set_feature_ylabel(feature)
        if self.ax.get_legend_handles_labels()[0]:
            self.ax.legend(loc="best", fontsize=9, title=self._band_name(), title_fontsize=9)

    def _draw_groups_panels(self, x: np.ndarray, feature: str, groups: list[Group], member: np.ndarray,
                            levels: np.ndarray) -> None:
        """Stepwise compare view, "panels": one box/violin panel per group (as the single view draws it),
        laid out in a grid inside the main axes' frame and sharing one y-axis."""
        self.ax.set_frame_on(False)
        self.ax.set_xticks([])
        self.ax.set_yticks([])
        self._set_feature_ylabel(feature)
        n = len(groups)
        rows = 1 if n <= MAX_PANEL_COLUMNS else 2
        columns = -(-n // rows)  # ceil
        x0, y0, width, height = self.ax.get_position().bounds
        left, bottom, top = 0.04, 0.055, 0.035   # room inside the frame for tick labels / panel titles
        column_gap, row_gap = 0.008, 0.085
        panel_w = (width - left - (columns - 1) * column_gap) / columns
        panel_h = (height - bottom - top - (rows - 1) * row_gap) / rows
        yv = self._phys[feature]
        for number, group in enumerate(groups):
            row, column = divmod(number, columns)
            panel = self.fig.add_axes((x0 + left + column * (panel_w + column_gap),
                                       y0 + bottom + (rows - 1 - row) * (panel_h + row_gap), panel_w, panel_h),
                                      # one x- and y-axis for all panels: the groups read against each
                                      # other, and zooming one panel zooms them all
                                      sharex=self._panel_axes[0] if self._panel_axes else None,
                                      sharey=self._panel_axes[0] if self._panel_axes else None)
            self._panel_axes.append(panel)
            if feature in RUN_FEATURES:
                self._draw_run_boxes(feature, self._channel, levels, panel, number, small=True)
            else:
                data = [(float(lv), yv[(x == lv) & np.isfinite(yv) & (member == number)]) for lv in levels]
                data = [(lv, d) for lv, d in data if d.size]
                if data:
                    self._draw_box_or_violin([lv for lv, _ in data], [d for _, d in data], panel)
                _write_level_counts(panel, levels, self._level_counts(feature, levels, number)[0], small=True)
            panel.set_title(self._group_label(group, self._group_spearman(feature, x, member, number)), fontsize=9)
            panel.spines["top"].set_color(group.colour)  # the group's colour as a bar under its title (a light
            panel.spines["top"].set_linewidth(4)         # shade is hard to read as title text)
            self._draw_rupturing_start(panel, self._channel, _RUPTURING_START_COLOUR, number, value_as="along")
            self._apply_fixed_xaxis(levels, panel)
            panel.tick_params(labelsize=7, labelleft=(column == 0))
            panel.tick_params(axis="x", labelrotation=90)
            panel.grid(True, alpha=0.3)

    def _draw_groups_continuous(self, x: np.ndarray, feature: str, groups: list[Group],
                                member: np.ndarray) -> None:
        """Continuous compare view: where all the data lies as a grey density, and per group the trend
        (central value per quantile bin of x) with its band."""
        yv = self._phys[feature]
        finite = np.isfinite(x) & np.isfinite(yv)
        if np.any(finite):
            self.ax.hexbin(x[finite], yv[finite], gridsize=40, cmap="Greys", mincnt=1, alpha=0.6)
        for number, group in enumerate(groups):
            inside = finite & (member == number)
            centres, central, band_lo, band_hi = self._binned_trend(x[inside], yv[inside])
            if not centres.size:
                continue
            self.ax.fill_between(centres, band_lo, band_hi, color=group.colour, alpha=0.12)
            self.ax.plot(centres, central, color=group.colour, lw=2.0,
                         label=self._group_label(group, self._spearman(x[inside], yv[inside])))
        self._set_feature_ylabel(feature)
        if self.ax.get_legend_handles_labels()[0]:
            self.ax.legend(loc="best", fontsize=9, title=self._band_name() + " / bin", title_fontsize=9)

    def _render_stepwise(self, x: np.ndarray, visible: list[str]) -> list[tuple[str, str, None]]:
        """One channel level per x-tick. Single feature: a per-profile box/violin (regular) or a per-run
        box/violin (run features). Several: normalised central+/-band lines. The x-axis is fixed to the
        channel's full level set regardless of which levels actually have a datapoint. Returns what the count
        strip counts: (feature, colour, None) per feature drawn."""
        channel = self._channel
        xr = x  # already the per-profile level (rounded; NaN where the channel was not on a level)
        levels = self._levels(channel)
        counted: list[tuple[str, str, None]] = []
        if len(visible) == 1:
            f = visible[0]
            if f in RUN_FEATURES:
                self._draw_run_single(f, channel, levels)
            else:
                yv = self._phys[f]
                groups = [(float(lv), yv[(xr == lv) & np.isfinite(yv)]) for lv in levels]
                groups = [(lv, d) for lv, d in groups if d.size]
                if groups:
                    self._draw_box_or_violin([lv for lv, _ in groups], [d for _, d in groups])
                self._set_single_ylabel(f, self._spearman(x, yv))
            counted.append((f, _COUNT_COLOUR, None))
        else:
            scale = shared_unit(visible) if self._ymode == "keep" else None
            for f in visible:
                if f in RUN_FEATURES:
                    pos, cen, blo, bhi = self._run_level_central(f, channel)
                else:
                    pos, cen, blo, bhi = self._regular_level_central(f, xr, levels)
                if not pos:
                    continue
                pos = np.array(pos)
                y, ylo, yhi = self._overlay_y(f, np.array(cen), np.array(blo), np.array(bhi), scale)
                line, = self.ax.plot(pos, y, marker="o", lw=1.5,
                                     label=self._step_legend_label(f, channel))
                self.ax.fill_between(pos, ylo, yhi, color=line.get_color(), alpha=0.15)
                counted.append((f, line.get_color(), None))
            self._set_overlay_ylabel(scale)
        if self._draw_rupturing_start(self.ax, channel, _RUPTURING_START_COLOUR, value_as="legend"):
            # its value stands in the legend (redrawn here: the line was added after the legend of the view)
            self.ax.legend(loc="upper right" if len(visible) == 1 else "best", fontsize=9)
        self._apply_fixed_xaxis(levels)
        return counted

    def _draw_box_or_violin(self, positions: list[float], data: list[np.ndarray],
                            ax: "plt.Axes | None" = None) -> None:
        """Draw a box or violin (shape toggle) per level, its central line following the stat toggle — on
        `ax` (default: the main axes)."""
        ax = self.ax if ax is None else ax
        width = 0.6 * float(np.min(np.diff(positions))) if len(positions) > 1 else 0.5
        # a violin needs >= 2 points (KDE); a level with a single value (e.g. one belt piece) is drawn as a box
        as_violin = [self._shape == "violin" and d.size >= 2 for d in data]
        if any(as_violin):
            ax.violinplot([d for d, v in zip(data, as_violin) if v],
                          positions=[p for p, v in zip(positions, as_violin) if v], widths=width, showextrema=True,
                          showmedians=(self._stat == "median"), showmeans=(self._stat == "mean"))
        if not all(as_violin):
            box_kwargs = dict(positions=[p for p, v in zip(positions, as_violin) if not v], widths=width,
                              showfliers=True, manage_ticks=False)
            if self._stat == "mean":  # show the mean line, hide the (default) median line
                box_kwargs.update(showmeans=True, meanline=True, medianprops={"linewidth": 0})
            ax.boxplot([d for d, v in zip(data, as_violin) if not v], **box_kwargs)

    def _draw_run_boxes(self, feature: str, channel: str, levels: np.ndarray, ax: plt.Axes,
                        group: "int | None" = None, small: bool = False, counts_as_text: bool = True) -> bool:
        """A run feature on `ax`: box/violin from per-run values where a level has enough of them (`_min_for_box`:
        4 segments / gaps, 1 belt piece), plus (with
        `counts_as_text`) an n= count above every level (shown even where the box is suppressed; the single
        view has the count strip instead). `group` restricts it to one group of the compare view; `small`
        writes the counts small and upright (narrow panels). Returns whether any box was drawn."""
        per_level, counts = self._run_level_values(feature, channel, group)
        positions = [float(lv) for lv in levels if counts.get(float(lv), 0) >= _min_for_box(feature)]
        _draw_reference_line(ax, feature)
        if positions:
            self._draw_box_or_violin(positions, [np.array(per_level[p]) for p in positions], ax)
        if counts_as_text:
            _write_level_counts(ax, levels, counts, small)
        return bool(positions)

    def _draw_run_single(self, feature: str, channel: str, levels: np.ndarray) -> None:
        """Single run feature on the main axes (see `_draw_run_boxes`), with its y-label and Spearman r."""
        self._draw_run_boxes(feature, channel, levels, self.ax, counts_as_text=False)
        self._set_single_ylabel(feature, self._feature_spearman(feature, channel))

    def _level_counts(self, feature: str, levels: np.ndarray, group: "int | None" = None
                      ) -> tuple[dict[float, int], str, bool]:
        """How many segments (or gaps) `feature`'s numbers at each level rest on — exactly the ones drawn.

        A run feature: the segments / gaps `_run_level_values` keeps (kept segments / gaps between filament in
        the zone choice, on one level, a value for this feature), a break feature's belt pieces, or the runs a
        level total has a value for. A per-profile feature: the segments the shown profiles with a value (in the
        zone choice) come from (a segment spanning two levels counts at both). `group` = one group of the compare
        view. Returns (level -> count, what is counted, whether its bar is drawn light below `MIN_RUNS_FOR_BOX`)."""
        if feature in RUN_FEATURES:
            _, counts = self._run_level_values(feature, self._channel, group)
            if feature in LEVEL_TOTAL_FEATURES:  # one value per run: a material has only as many as it has runs
                return counts, "runs", False
            noun = ("belt pieces" if feature in PIECE_FEATURES else "gaps" if feature in DEFECT_FEATURES
                    else "segments")
            return counts, noun, True
        xr, yv = self._in_zone(self._level[self._channel]), self._phys[feature]
        sel = np.isfinite(yv) & (self._seg_id >= 0)
        if group is not None:
            sel &= self._group_kept[self._compare] == group
        counts = {float(lv): int(np.unique(self._seg_id[sel & (xr == lv)]).size) for lv in levels}
        return counts, "segments", False

    def _draw_count_strip(self, counted: list, levels: np.ndarray) -> None:
        """The count strip under the stepwise plot: per level, how many segments (or gaps) the drawn numbers
        rest on (`_level_counts`) — one bar per entry of `counted` ((feature, colour, group)), side by side in
        their colours. A run feature's bar is light where it has fewer than `MIN_RUNS_FOR_BOX`: no box / line
        point there for a segment or gap feature; for a piece feature a value resting on few pieces. With one
        entry each bar carries its number."""
        ax = self._count_ax
        if not counted or levels.size == 0:
            return
        gap = float(np.min(np.diff(levels))) if levels.size > 1 else 1.0
        width = _COUNT_BAR_SPAN * gap / len(counted)
        nouns, top = set(), 1
        light = {True: False, False: False}  # a light bar was drawn: for a piece feature / for another run feature
        for k, (feature, colour, group) in enumerate(counted):
            counts, noun, gated = self._level_counts(feature, levels, group)
            nouns.add(noun)
            offset = (k - (len(counted) - 1) / 2) * width
            for lv in levels:
                n = counts.get(float(lv), 0)
                dim = gated and n < MIN_RUNS_FOR_BOX
                light[feature in PIECE_FEATURES] |= dim and n > 0
                top = max(top, n)
                if n:
                    ax.bar(float(lv) + offset, n - _COUNT_AXIS_FLOOR, width=width, bottom=_COUNT_AXIS_FLOOR,
                           color=colour, alpha=0.35 if dim else 0.9)  # from the axis floor up to n
                if len(counted) == 1:
                    ax.text(float(lv), max(n, _COUNT_AXIS_FLOOR), str(n), ha="center", va="bottom", fontsize=8,
                            color="0.25")
        # log count axis: a level resting on 1 segment stays visible next to one resting on 80
        ax.set_yscale("log")
        ax.set_ylim(_COUNT_AXIS_FLOOR, top * (4.0 if len(counted) == 1 else 1.5))  # room for the numbers
        ax.set_yticks([t for t in (1, 10, 100, 1000) if t <= top * 1.5])
        ax.yaxis.set_major_formatter(ScalarFormatter())
        ax.yaxis.set_minor_locator(NullLocator())
        ax.set_ylabel(" / ".join(sorted(nouns)), fontsize=10)
        ax.tick_params(labelsize=8)
        ax.grid(True, axis="y", alpha=0.3)
        notes = []
        few = f"; light = fewer than {MIN_RUNS_FOR_BOX}"
        if any(f in SEGMENT_FEATURES + DEFECT_FEATURES for f, _, _ in counted):
            notes.append("per segment / gap: kept segments, gaps between filament, on one level"
                         + (few + " (no box)" if light[False] else ""))
        if any(f in PIECE_FEATURES for f, _, _ in counted):
            notes.append(f"per belt piece: each run's stretch on one level cut into ~{BREAK_PIECE_M:g} m pieces, "
                         "without the run's last"
                         + (", all zones" if self._zone != "all" else "") + (few if light[True] else ""))
        if any(f in LEVEL_TOTAL_FEATURES for f, _, _ in counted):
            notes.append("per run: its whole belt on one level")
        if any(f not in RUN_FEATURES for f, _, _ in counted):
            notes.append("per profile: the segments the profiles come from")
        ax.set_title("counted " + "  |  ".join(notes), fontsize=8, loc="left", color="0.35", pad=3)

    def _regular_level_central(self, feature: str, xr: np.ndarray, levels: np.ndarray,
                               within: "np.ndarray | None" = None):
        """Per-level (central, band-low, band-high) of a per-profile feature over its profiles — only those
        selected by the bool mask `within`, if given (one group of the compare view)."""
        yv = self._phys[feature]
        pos, cen, blo, bhi = [], [], [], []
        for lv in levels:
            sel = (xr == lv) & np.isfinite(yv)
            if within is not None:
                sel &= within
            if np.any(sel):
                c, band_lo, band_hi = self._central(yv[sel])
                pos.append(float(lv)); cen.append(c); blo.append(band_lo); bhi.append(band_hi)
        return pos, cen, blo, bhi

    def _run_level_central(self, feature: str, channel: str, group: "int | None" = None):
        """Per-level (central, band) of a run feature over its per-run values, at levels with enough of them
        (`_min_for_box`: 4 segments / gaps, 1 belt piece; `group`: only that group's)."""
        per_level, counts = self._run_level_values(feature, channel, group)
        pos, cen, blo, bhi = [], [], [], []
        for lv in sorted(per_level):
            if counts[lv] >= _min_for_box(feature):
                c, band_lo, band_hi = self._central(np.array(per_level[lv]))
                pos.append(lv); cen.append(c); blo.append(band_lo); bhi.append(band_hi)
        return pos, cen, blo, bhi

    def _feature_spearman(self, feature: str, channel: str) -> float:
        """Spearman r vs the channel: per-run points for a run feature, else per-profile."""
        if feature in RUN_FEATURES:
            per_level, _ = self._run_level_values(feature, channel)
            xs = np.array([lv for lv, vals in per_level.items() for _ in vals])
            ys = np.array([v for vals in per_level.values() for v in vals])
            return self._spearman(xs, ys)
        return self._spearman(self._in_zone(self._level[channel]), self._phys[feature])

    def _step_legend_label(self, feature: str, channel: str) -> str:
        """Overlay legend entry for the stepwise view: feature + its (run-aware) Spearman r."""
        r = self._feature_spearman(feature, channel)
        return f"{feature}  r={r:+.2f}" if np.isfinite(r) else f"{feature}  r=n/a"

    def _apply_fixed_xaxis(self, levels: np.ndarray, ax: "plt.Axes | None" = None) -> None:
        """Tick the channel's full level set with a fixed xlim, so the axis doesn't move between
        features or when some levels have no datapoint — on `ax` (default: the main axes)."""
        if levels.size == 0:
            return
        ax = self.ax if ax is None else ax
        ax.set_xticks(levels)
        ax.set_xticklabels([f"{lv:g}" for lv in levels])
        gap = float(np.min(np.diff(levels))) if levels.size > 1 else 1.0
        ax.set_xlim(float(levels[0]) - 0.7 * gap, float(levels[-1]) + 0.7 * gap)

    def _render_continuous(self, x: np.ndarray, visible: list[str]) -> None:
        """Hexbin density + central trend for a single feature (real units); normalised central lines
        for several. The central statistic (median/IQR or mean/std) follows the stat toggle."""
        if len(visible) == 1:
            f = visible[0]
            yv = self._phys[f]
            m = np.isfinite(x) & np.isfinite(yv)
            xs, ys = x[m], yv[m]
            hb = self.ax.hexbin(xs, ys, gridsize=40, cmap="Blues", mincnt=1)
            self.cax.set_visible(True)
            self.fig.colorbar(hb, cax=self.cax, label="count")
            centres, central, band_lo, band_hi = self._binned_trend(xs, ys)
            if centres.size:
                self.ax.fill_between(centres, band_lo, band_hi, color="crimson", alpha=0.20)
                self.ax.plot(centres, central, color="crimson", lw=2.0, label=f"{self._stat} / bin")
                self.ax.legend(loc="best", fontsize=9)
            self._set_single_ylabel(f, self._spearman(x, yv))
        else:
            scale = shared_unit(visible) if self._ymode == "keep" else None
            for f in visible:
                yv = self._phys[f]
                m = np.isfinite(x) & np.isfinite(yv)
                centres, central, _, _ = self._binned_trend(x[m], yv[m])
                if centres.size:
                    y = central * scale[1][f] if scale is not None else _normalise(central, *self._scale[f])
                    self.ax.plot(centres, y, marker=".", lw=1.5, label=self._legend_label(f, x))
            self._set_overlay_ylabel(scale)

    def _set_single_ylabel(self, feature: str, r: float) -> None:
        """y-axis label in the feature's real unit, plus a Spearman-r annotation in the corner."""
        unit = FEATURE_DISPLAY[feature][2]
        self.ax.set_ylabel(f"{feature} [{unit}]" if unit else feature, fontsize=12)
        text = f"Spearman r = {r:+.2f}" if np.isfinite(r) else "Spearman r = n/a"
        self.ax.text(0.02, 0.98, text, transform=self.ax.transAxes, va="top", ha="left",
                     fontsize=11, bbox={"facecolor": "white", "alpha": 0.7, "edgecolor": "none"})

    def _overlay_y(self, feature: str, cen: np.ndarray, blo: np.ndarray, bhi: np.ndarray,
                   scale: "tuple[str, dict[str, float]] | None") -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Map a feature's (central, band-low, band-high) to the overlay y-axis: real unit (× the shared-unit
        factor) when `scale` is given, else the feature's own normalised 0-1 range."""
        if scale is None:
            lo, hi = self._scale[feature]
            return _normalise(cen, lo, hi), _normalise(blo, lo, hi), _normalise(bhi, lo, hi)
        fac = scale[1][feature]
        return cen * fac, blo * fac, bhi * fac

    def _set_overlay_ylabel(self, scale: "tuple[str, dict[str, float]] | None" = None) -> None:
        """y-axis for the multi-feature overlay: a shared real unit ('keep' with a common unit) or the
        normalised 0-1 axis (otherwise)."""
        if scale is None:
            p_lo, p_hi = CLIP_PERCENTILE
            self.ax.set_ylabel(f"normalised per feature (robust {p_lo:g}-{p_hi:g} pct -> 0-1)", fontsize=12)
            self.ax.set_ylim(-0.03, 1.03)
        else:
            self.ax.set_ylabel(f"value [{scale[0]}]", fontsize=12)
            self.ax.relim(); self.ax.autoscale(axis="y")
        self.ax.legend(loc="best", fontsize=9)


def _segment_ids(seg: np.ndarray, capture: np.ndarray) -> np.ndarray:
    """Number of the segment every profile belongs to (0, 1, … in list order; -1 = not in a segment). Segments
    are the runs of `seg` within one capture (`_contiguous_runs`), as everywhere else."""
    ids = np.full(seg.shape[0], -1, dtype=int)
    for number, idx in enumerate(_contiguous_runs(seg, capture)):
        ids[idx] = number
    return ids


def _break_starts(seg: np.ndarray, capture: np.ndarray) -> np.ndarray:
    """True at the first profile of every BREAK: a gap (run of `~seg`) with filament on both sides within one
    capture. A gap at the start or end of a run is none (the print starts or stops there)."""
    n = seg.shape[0]
    starts = np.zeros(n, dtype=bool)
    for idx in _contiguous_runs(~seg, capture):
        first, last = int(idx[0]), int(idx[-1])
        if 0 < first and last < n - 1 and capture[first - 1] == capture[first] and capture[last + 1] == capture[last]:
            starts[first] = True
    return starts


class BeltArrays(NamedTuple):
    """What a belt piece is measured from: one value per profile of the full profile list."""
    dist_m: np.ndarray     # belt travel to the profile (m)
    breaks: np.ndarray     # bool: a break starts here (`_break_starts`)
    speed: np.ndarray      # belt speed at the deposition (m/s)
    filament: np.ndarray   # bool: the profile is filament (`_segment_mask`)
    deposited: np.ndarray  # filament volume on the belt (m^3; `deposited_volumes`)
    pumped: np.ndarray     # volume the pumps delivered meanwhile (m^3; `pumped_volumes`)


def _cut_pieces(stretch: np.ndarray, belt: BeltArrays, piece_m: float = BREAK_PIECE_M
                ) -> list[tuple[np.ndarray, dict[str, float]]]:
    """Cut one stretch (profile indices of one run on one level) into round(length / `piece_m`) equal belt pieces
    and measure each (`_piece_values`). A stretch shorter than half a piece gives none. Returns (profile indices
    of the piece, {piece feature: value}) per piece."""
    dist_m = belt.dist_m
    length = float(dist_m[stretch].sum())
    count = int(round(length / piece_m))
    if count == 0:
        return []
    begin = np.cumsum(dist_m[stretch]) - dist_m[stretch]          # belt position where each profile begins (m)
    part = np.minimum((begin / (length / count)).astype(int), count - 1)
    pieces = []
    for number in range(count):
        idx = stretch[part == number]
        values = _piece_values(idx, belt)
        if values is not None:
            pieces.append((idx, values))
    return pieces


def _piece_values(idx: np.ndarray, belt: BeltArrays) -> "dict[str, float] | None":
    """The piece features (`PIECE_FEATURES`) of the belt piece made of the profiles `idx`; None for a piece
    without belt length.

    `breakDensity` = breaks per m of belt; `breakFrequency` = breaks per s of printing (the piece's time at the
    deposition speed; NaN where that speed is not valid for all its profiles); `filamentShare` = % of its belt
    covered by filament; `massBalance` = its filament volume / the volume pumped meanwhile, in % (NaN where a
    pumped volume is unknown)."""
    travel = belt.dist_m[idx]
    metres = float(travel.sum())
    if metres <= 0.0:
        return None
    n_breaks = int(belt.breaks[idx].sum())
    v = belt.speed[idx]
    seconds = float(np.sum(travel / v)) if np.all(np.isfinite(v) & (v > 0)) else np.nan
    return {"breakDensity": n_breaks / metres,
            "breakFrequency": n_breaks / seconds,
            FILAMENT_SHARE: PERCENT * float(travel[belt.filament[idx]].sum()) / metres,
            MASS_BALANCE: mass_balance(belt.deposited, belt.pumped, idx)}


def rupturing_start_speed(levels: np.ndarray, breaking_share: np.ndarray, share: float = RUPTURING_START_SHARE
                        ) -> "tuple[float, float, float] | None":
    """The channel value from which on the filament ruptures regularly, from the share of each level's belt
    that lies in a breaking zone.

    `lower` is the highest level whose share is still below `share` and `upper` the next level above it, so
    every level above `lower` is breaking. The value lies where the share reaches `share` on the straight line
    between the two. The levels only bracket it: nothing was measured between them.

    Args:
        levels: the channel's levels, in any order and in the channel's unit (m/s for the belt speed).
        breaking_share: per level, the share (0-1) of its belt in a breaking zone.
        share: the share that marks the rupturing start.

    Returns:
        (rupturing start, lower level, upper level) in the unit of `levels`, or None when no level is below
        `share` (it lies below the lowest level), when the highest level is below `share` (it was not reached),
        or with fewer than two levels.
    """
    order = np.argsort(levels)
    lv = np.asarray(levels, dtype=float)[order]
    s = np.asarray(breaking_share, dtype=float)[order]
    below = np.flatnonzero(s < share)
    if below.size == 0 or int(below[-1]) == lv.size - 1:
        return None
    k = int(below[-1])
    value = lv[k] + (share - s[k]) / (s[k + 1] - s[k]) * (lv[k + 1] - lv[k])
    return float(value), float(lv[k]), float(lv[k + 1])


def _draw_reference_line(ax: plt.Axes, feature: str) -> None:
    """A thin horizontal line at the reference value of `feature` (`_REFERENCE_LINES`, e.g. 100 % for the mass
    balance); nothing for a feature without one."""
    if feature in _REFERENCE_LINES:
        ax.axhline(_REFERENCE_LINES[feature], color="0.45", linewidth=0.8, zorder=1)


def _min_for_box(feature: str) -> int:
    """How many datapoints of a run feature a level needs to get its box / line point: `MIN_RUNS_FOR_BOX`
    segments or gaps; `MIN_PIECES_FOR_BOX` belt pieces of a piece feature or runs of a level total."""
    return MIN_RUNS_FOR_BOX if feature in SEGMENT_FEATURES + DEFECT_FEATURES else MIN_PIECES_FOR_BOX


def _write_level_counts(ax: plt.Axes, levels: np.ndarray, counts: dict, small: bool = False) -> None:
    """Write `n=<count>` at the top of `ax` above every level (0 where a level has none); `small` = small and
    upright, for the narrow panels."""
    trans = ax.get_xaxis_transform()  # x in data coords, y in axes fraction
    for lv in levels:
        ax.text(float(lv), 0.99, f"n={counts.get(float(lv), 0)}", transform=trans, ha="center", va="top",
                fontsize=7 if small else 9, rotation=90 if small else 0, color="0.35")


def plot_feature_plc_trends(profiles: list[profileData], kind: str,
                            features: tuple[str, ...] = DEFAULT_FEATURES,
                            channels: tuple[str, ...] | None = None, initial_feature: str = "widthFlank",
                            initial_channel: str | None = None, profile_step: int = 1,
                            idle_speed: float = IDLE_SPEED, show: bool = True) -> plt.Figure:
    """Interactive feature-vs-PLC-channel correlation plot for one channel family.

    `kind="stepwise"` puts a discrete PLC channel on x and aggregates the feature per level (a box or
    violin). `kind="continuous"` draws a hexbin density + trend line and offers a **shared pool of all
    `features` + `channels` on both axes** (single-select x-picker, multi-select y-panel), so any subject
    can be x or y — feature-vs-channel, channel-vs-channel, or feature-vs-feature. One subject shown on y
    -> the rich single view in real units with a Spearman r; two or more -> normalised 0-1 trend lines
    with each subject's r in the legend. A median/mean toggle sets the central statistic (median+IQR or
    mean+std); the stepwise view also has a box/violin shape toggle. Only printing profiles are used
    (`profileProcessingAlgorithms.printing_mask`: belt moving at the scan, mortar pump on at the
    deposition). In the stepwise view a level is a value the channel is HELD at
    (`profileProcessingAlgorithms.plateau_levels`): values passed through in under `MIN_LEVEL_DWELL_S` (the
    steps of a ramp-down, a blip) are no level, profiles of such a stretch are left out, and a segment /
    defect touching one is dropped like a run that spans two levels. Every channel is read at the deposition
    of the cross-section (the belt speed `rollerbandSpeed` is the default x).

    Args:
        profiles: processed, PLC-joined profiles (need `rollerbandSpeedAtScan` + the channels).
        kind: "stepwise" (discrete channels → box/violin) or "continuous" (analogue channels → density).
        features: geometry/segment features to offer; default = per-profile geometry + the broadcast
            segment aggregates (`segmentVolume`/`segmentLength`/`defectLength` — one value per run). In
            the continuous kind these join `channels` in the shared any-axis pool (offered on x and y).
        channels: PLC channels to offer; defaults to `STEPWISE_CHANNELS` / `CONTINUOUS_CHANNELS` for the
            `kind`. Stepwise: the x-axis channels (constant channels shown, only all-NaN dropped).
            Continuous: added to the shared pool so they can sit on either axis.
        initial_feature: the subject shown first on y.
        initial_channel: the subject shown first on x (defaults to the first offered x option; in the
            continuous kind this may be a feature or a channel).
        profile_step: use every Nth printing profile (decimation for responsiveness).
        idle_speed: belt speed at the scan treated as idle/stopped and excluded.
        show: call `plt.show()` before returning (set False for headless use).

    Returns the Figure. Note: the widgets need a GUI backend (run as a script or `%matplotlib qt`);
    VS Code's inline backend renders a static image.
    """
    fp = FeaturePlcPlot(profiles, kind, features=features, channels=channels,
                        initial_feature=initial_feature, initial_channel=initial_channel,
                        profile_step=profile_step, idle_speed=idle_speed)
    fp.fig._feature_plc = fp  # keep the instance (and its widgets) alive
    if show:
        plt.show()
    return fp.fig
