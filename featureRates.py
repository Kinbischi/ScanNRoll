"""Interactive 2D bar plot of POOLED per-rollerband-speed RATES.

Unlike the feature-vs-PLC *stepwise* plot — which shows a DISTRIBUTION of per-segment values per speed level
(box/violin) and drops runs > 0.5 m + straddlers — this plot shows a single POOLED RATE per speed: a ratio of
sums over ALL profiles/runs at that speed, with no length or straddler filter. That is the right object for
sparse events (necks) and for continuous filaments: e.g. the low-speed necks live in the long continuous
filaments the stepwise plot filters out, so only a pooled rate surfaces them. It is also distance-normalised
(per metre), so a 4 m filament and a 0.2 m segment are directly comparable regardless of how much was printed.

Each profile is grouped by the belt speed its cross-section was DEPOSITED at (`depositionSpeed`), not the
speed while it was scanned: the sensor sits ~0.5 m downstream of the nozzle, so right after a speed change it
still sees material laid down at the previous speed. A "belt speed at" radio switches to the scan-time speed
(`rollerbandSpeed`, the grouping used before) for comparison. Lengths always come from the scan-time speed —
it is what spaces the profiles. Only printing profiles count (`printing_mask`: belt moving at the scan, pump
on at the deposition).

A speed level is a speed the belt is HELD at (`profileProcessingAlgorithms.plateau_levels`): the steps of a
ramp-down or a momentary blip (held for under `MIN_LEVEL_DWELL_S`) are no level, so profiles of such a
stretch add to no bar — otherwise every ramp step would become a bar of its own with a rate of "one event /
a few mm".

When the list holds several runs (`dataAnalysisSetup.load_runs`), a "compare by" radio splits the bars by
**material** (the runs of a mix pooled) or by **run**: one bar per group at every speed level, side by side
in the group's colour (`compareGroups`). One run, or one group, draws exactly the single-colour plot.

Each metric is a small function in `RATE_METRICS` mapping the shared `_RateContext` to `{speed: (value, n)}`;
add an entry to extend the plot (a reusable "channel" for any per-speed rate/fraction). Shipped metrics:
- `neckRate`         necks per metre of filament (pooled from the per-profile `segmentNeck` marker)
- `breakRate`        bead breaks (defect gaps) per metre of print (belt between each run's first and last
                     filament only — `filament_span`; the empty run-out is no print)
- `ruptureFraction`  fraction of segments that ended in a rupture

Complements `featurePlcTrends` (per-segment distributions), `featureComparison` (feature-vs-time) and the 3D
heat map. Needs the processed cache; `neckRate` reads the `segmentNeck` marker (a reprocess field) and shows 0
until the cache is reprocessed, while `breakRate` / `ruptureFraction` use fields already in the cache.
"""
import logging

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.widgets import RadioButtons

from compareGroups import COMPARE_BY, compare_groups, run_count
from profilePointsClass import profileData
from profileProcessingAlgorithms import (
    DEPOSITION_SPEED, IDLE_SPEED, LEVEL_DECIMALS, PROFILE_UNITS_TO_MM, _contiguous_runs, _segment_mask,
    capture_ids, channel_levels, filament_span, printing_mask, profile_advance_distances,
)

logger = logging.getLogger(__name__)

_BAR_COLOUR = "indianred"
_GROUP_BAR_SPAN = 0.8          # share of a level's slot filled by its groups' bars (compare view)
_MAX_GROUPS_WITH_VALUES = 3    # compare view: up to this many groups each bar is labelled "value (n=..)"; more -> only n

# The belt speed the profiles are grouped by: radio label -> profile field. "deposition" (default) = the
# speed the cross-section was laid down at, which is what shaped it; "scan" = the speed while it was scanned
# (the grouping used before the deposition speed existed), kept to compare the two.
SPEED_BASES: dict[str, str] = {"deposition": DEPOSITION_SPEED, "scan": "rollerbandSpeed"}


class _RateContext:
    """Per-profile arrays + run structure for the rate metrics, computed once and shared by all of them."""

    def __init__(self, profiles: list[profileData], speed_field: str = DEPOSITION_SPEED,
                 idle_speed: float = IDLE_SPEED) -> None:
        self.profiles = profiles
        self.speed_field = speed_field
        self.dist = profile_advance_distances(profiles)          # inter-profile advance (profile units; scan-time speed)
        self.seg = _segment_mask(profiles)                       # cleaned isSegment membership
        self.capture = capture_ids(profiles)                     # which run each profile is from (several runs in one list)
        self.neck = np.array([p.segmentNeck if p.segmentNeck is not None else 0.0 for p in profiles], float)
        self.ruptures = [p.segmentRuptures for p in profiles]    # per-profile broadcast rupture flag (0/1/None)
        self.printing = printing_mask(profiles, idle_speed)      # belt moving at the scan, pump on at the deposition
        # Each profile's speed level: the plateau of `speed_field` it belongs to; NaN when it is not printing,
        # the speed is unknown or zero, or on a transient (a ramp step / blip held for less than
        # MIN_LEVEL_DWELL_S), which belongs to no level.
        self.level = channel_levels(profiles, speed_field)
        self.level[~self.printing | (self.level == idle_speed)] = np.nan
        # The belt before a run's first and after its last filament is no print (e.g. the print stopping while
        # the pump is still logged on): no level, so its empty belt and its end gap are no break / no length.
        self.level[~filament_span(self.seg, self.printing, self.capture)] = np.nan
        self.levels = sorted({float(lv) for lv in self.level[np.isfinite(self.level)]})

    def length_m(self, mask: "np.ndarray | None" = None) -> "dict[float, float]":
        """Metres of print at each level, over the on-level profiles selected by `mask` (default: all)."""
        out = {lv: 0.0 for lv in self.levels}
        on_level = np.isfinite(self.level)
        sel = on_level if mask is None else (on_level & mask)
        for i in np.flatnonzero(sel):
            out[float(self.level[i])] += float(self.dist[i]) * PROFILE_UNITS_TO_MM / 1000.0
        return out

    def run_level(self, run: np.ndarray) -> "float | None":
        """The speed level a run belongs to: the median level of its on-level profiles. None if the run has
        none (entirely idle / transient) or is split evenly between two levels (the median is then no level)."""
        lv = self.level[run]
        lv = lv[np.isfinite(lv)]
        if lv.size == 0:
            return None
        median = round(float(np.median(lv)), LEVEL_DECIMALS)
        return median if median in set(lv.tolist()) else None


def _neck_rate(ctx: _RateContext) -> "dict[float, tuple[float, int]]":
    """Necks per metre of filament: `segmentNeck` spans (by their median speed) / filament length per speed."""
    fil = ctx.length_m(ctx.seg)
    count = {lv: 0 for lv in ctx.levels}
    for span in _contiguous_runs(ctx.neck == 1.0, ctx.capture):
        lv = ctx.run_level(span)
        if lv in count:
            count[lv] += 1
    return {lv: (count[lv] / fil[lv] if fil[lv] > 0 else np.nan, count[lv]) for lv in ctx.levels}


def _break_rate(ctx: _RateContext) -> "dict[float, tuple[float, int]]":
    """Bead breaks per metre: defect (pure-floor gap) runs by median speed / total print length per speed."""
    tot = ctx.length_m()
    count = {lv: 0 for lv in ctx.levels}
    for run in _contiguous_runs(~ctx.seg, ctx.capture):
        lv = ctx.run_level(run)
        if lv in count:
            count[lv] += 1
    return {lv: (count[lv] / tot[lv] if tot[lv] > 0 else np.nan, count[lv]) for lv in ctx.levels}


def _rupture_fraction(ctx: _RateContext) -> "dict[float, tuple[float, int]]":
    """Fraction of segments that ended in a rupture (segmentRuptures == 1 / segments with a flag), per speed."""
    rupt = {lv: 0 for lv in ctx.levels}
    total = {lv: 0 for lv in ctx.levels}
    for run in _contiguous_runs(ctx.seg, ctx.capture):
        lv = ctx.run_level(run)
        if lv not in total:
            continue
        flag = ctx.ruptures[int(run[0])]
        if flag is None:
            continue
        total[lv] += 1
        if flag == 1.0:
            rupt[lv] += 1
    return {lv: (rupt[lv] / total[lv] if total[lv] > 0 else np.nan, total[lv]) for lv in ctx.levels}


# Registry: name -> (display label, y-unit, metric fn(ctx) -> {level: (value, n)}). Add an entry to show
# another pooled per-speed rate/fraction as bars — the reusable "channel" for future bar-wise features.
RATE_METRICS: "dict[str, tuple[str, str, object]]" = {
    "neckRate":        ("neck rate", "necks / m", _neck_rate),
    "breakRate":       ("break rate", "breaks / m", _break_rate),
    "ruptureFraction": ("rupture fraction", "fraction", _rupture_fraction),
}


class FeatureRatePlot:
    """Interactive bar plot: one pooled RATE per belt-speed level. Left radios switch the metric (RATE_METRICS),
    the speed the profiles are grouped by (SPEED_BASES: at deposition / at the scan) and — when the list holds
    several runs — what is compared (COMPARE_BY: one bar per material or per run at each level)."""

    def __init__(self, profiles: list[profileData], metrics: dict = RATE_METRICS,
                 initial: str = "neckRate", idle_speed: float = IDLE_SPEED) -> None:
        if not metrics:
            raise ValueError("no rate metrics given")
        # the groups compared: by material and by run when several runs are loaded, else one group (everything)
        modes = COMPARE_BY if run_count(profiles) > 1 else COMPARE_BY[:1]
        self._groups = {mode: compare_groups(profiles, mode) for mode in modes}
        self._compare = modes[0]
        # One context + every metric per (compare mode, group, speed basis), all precomputed so each radio
        # switches at once: _results[mode, group number, basis] = {metric: {level: (value, n)}}.
        self._ctx: dict = {}
        self._results: dict = {}
        for mode, groups in self._groups.items():
            for number, group in enumerate(groups):
                members = [p for p, inside in zip(profiles, group.mask) if inside]
                for basis, field in SPEED_BASES.items():
                    ctx = _RateContext(members, field, idle_speed)
                    self._ctx[mode, number, basis] = ctx
                    self._results[mode, number, basis] = {name: fn(ctx) for name, (_, _, fn) in metrics.items()}
        # a basis without any level in any group (e.g. no deposition speed in an old cache) is not offered
        self._bases = [basis for basis in SPEED_BASES
                       if any(ctx.levels for (_, _, b), ctx in self._ctx.items() if b == basis)]
        if not self._bases:
            raise ValueError("no printing profiles on a speed level (belt idle, pump off or speed missing)")
        self._basis = self._bases[0]
        self._metrics = metrics
        self._names = list(metrics)
        self._active = initial if initial in metrics else self._names[0]
        logger.info("Feature rates: %s; %d metrics; %s",
                    ", ".join(f"{len(self._levels(modes[0], basis))} {basis}-speed levels" for basis in self._bases),
                    len(self._names),
                    ", ".join(f"{len(groups)} group(s) by {mode}" for mode, groups in self._groups.items()))
        self._build_figure()
        self._render()

    def _levels(self, mode: str, basis: str) -> list[float]:
        """Every speed level any group of `mode` has on `basis`, sorted — the bars' x positions."""
        found: set[float] = set()
        for number in range(len(self._groups[mode])):
            found.update(self._ctx[mode, number, basis].levels)
        return sorted(found)

    def _build_figure(self) -> None:
        """Main bar axes + the left radios: the metric (one entry per RATE_METRICS), the speed basis and —
        with several runs — what is compared."""
        self.fig = plt.figure(figsize=(11, 6))
        self.ax = self.fig.add_axes((0.30, 0.12, 0.66, 0.80))
        self._radio_ax = self.fig.add_axes((0.02, 0.45, 0.22, 0.32), frame_on=True)
        self._radio_ax.set_title("rate metric", fontsize=9)
        labels = [self._metrics[n][0] for n in self._names]
        self._radio = RadioButtons(self._radio_ax, labels, active=self._names.index(self._active))
        self._radio.on_clicked(self._on_pick)
        self._basis_ax = self.fig.add_axes((0.02, 0.16, 0.22, 0.20), frame_on=True)
        self._basis_ax.set_title("belt speed at", fontsize=9)
        self._basis_radio = RadioButtons(self._basis_ax, self._bases, active=0)
        self._basis_radio.on_clicked(self._on_basis)
        self._compare_radio = None
        if len(self._groups) > 1:  # several runs: choose what the bars are split by
            self._compare_ax = self.fig.add_axes((0.02, 0.80, 0.22, 0.14), frame_on=True)
            self._compare_ax.set_title("compare by", fontsize=9)
            self._compare_radio = RadioButtons(self._compare_ax, list(self._groups), active=0)
            self._compare_radio.on_clicked(self._on_compare)

    def _on_compare(self, label: str) -> None:
        """Radio callback: switch what is compared (material / run) and re-render."""
        self._compare = label
        self._render()

    def _on_pick(self, label: str) -> None:
        """Radio callback: switch the active metric by its display label and re-render."""
        for name in self._names:
            if self._metrics[name][0] == label:
                self._active = name
                break
        self._render()

    def _on_basis(self, label: str) -> None:
        """Radio callback: switch the speed the profiles are grouped by (deposition / scan) and re-render."""
        self._basis = label
        self._render()

    def _render(self) -> None:
        """Draw the active metric as one bar per speed level, annotated with its value and n (event/sample
        count) — or, with several groups compared, one bar per group side by side at each level."""
        self.ax.clear()
        display, unit, _ = self._metrics[self._active]
        groups = self._groups[self._compare]
        levels = self._levels(self._compare, self._basis)
        xs = np.arange(len(levels))
        if len(groups) == 1:
            self._draw_bars(xs, levels, 0, _BAR_COLOUR, 0.7, with_value=True)
            title = f"Per-speed {display}: pooled over all filament/runs at each speed  (n = event / sample count)"
        else:
            width = _GROUP_BAR_SPAN / len(groups)
            with_value = len(groups) <= _MAX_GROUPS_WITH_VALUES
            for number, group in enumerate(groups):
                offset = (number - (len(groups) - 1) / 2.0) * width
                self._draw_bars(xs + offset, levels, number, group.colour, width, with_value, label=group.label)
            self.ax.legend(loc="best", fontsize=8, title=f"by {self._compare}", title_fontsize=8)
            title = f"Per-speed {display} by {self._compare}  (n = event / sample count; no bar = level not in that group)"
        self.ax.set_xticks(xs)
        self.ax.set_xticklabels([f"{lv:g}" for lv in levels])
        self.ax.set_xlabel(f"{SPEED_BASES[self._basis]} (m/s)  —  belt speed at the {self._basis}")
        self.ax.set_ylabel(f"{display}  ({unit})")
        self.ax.set_title(title)
        self.ax.margins(y=0.15 if len(groups) == 1 else 0.30)  # (upright labels need more headroom)
        self.fig.canvas.draw_idle()

    def _draw_bars(self, xs: np.ndarray, levels: list[float], number: int, colour: object, width: float,
                   with_value: bool, label: "str | None" = None) -> None:
        """One group's bars at `xs` (one per level; none where the group has no such level), each annotated
        with its n — and its value when `with_value`. With a `label` (compare view: narrow bars side by
        side) the annotation is one upright line, so neighbouring bars' texts do not run into each other."""
        result = self._results[self._compare, number, self._basis][self._active]
        have = np.array([lv in result for lv in levels])
        vals = np.array([result[lv][0] if lv in result else np.nan for lv in levels], float)
        self.ax.bar(xs[have], np.where(np.isfinite(vals[have]), vals[have], 0.0), color=colour, width=width,
                    label=label)
        shown = [r[self._active] for (mode, _, basis), r in self._results.items()
                 if mode == self._compare and basis == self._basis]
        finite = [v for r in shown for v, _ in r.values() if np.isfinite(v)]
        top = max(finite) if finite else 1.0  # tallest bar on show: sets the gap between a bar and its text
        for x, lv, v in zip(xs, levels, vals):
            if lv not in result:
                continue
            n = result[lv][1]
            compare = label is not None
            if not with_value:
                txt = f"n={n}"
            elif compare:
                txt = f"{v:.1f} (n={n})" if np.isfinite(v) else f"n/a (n={n})"
            else:
                txt = f"{v:.1f}\n(n={n})" if np.isfinite(v) else f"n/a\n(n={n})"
            self.ax.text(x, (v if np.isfinite(v) else 0.0) + top * 0.02, txt, ha="center", va="bottom",
                         fontsize=7 if compare else 8, rotation=90 if compare else 0)

    def show(self) -> None:
        plt.show()


def plot_feature_rates(profiles: list[profileData], metrics: dict = RATE_METRICS,
                       initial: str = "neckRate") -> FeatureRatePlot:
    """Open the interactive per-belt-speed rate bar plot (see module docstring). Returns the plot object."""
    plot = FeatureRatePlot(profiles, metrics=metrics, initial=initial)
    plot.show()
    return plot
