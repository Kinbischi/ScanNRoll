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

Each metric is a small function in `RATE_METRICS` mapping the shared `_RateContext` to `{speed: (value, n)}`;
add an entry to extend the plot (a reusable "channel" for any per-speed rate/fraction). Shipped metrics:
- `neckRate`         necks per metre of filament (pooled from the per-profile `segmentNeck` marker)
- `breakRate`        bead breaks (defect gaps) per metre of print
- `ruptureFraction`  fraction of segments that ended in a rupture

Complements `featurePlcTrends` (per-segment distributions), `featureComparison` (feature-vs-time) and the 3D
heat map. Needs the processed cache; `neckRate` reads the `segmentNeck` marker (a reprocess field) and shows 0
until the cache is reprocessed, while `breakRate` / `ruptureFraction` use fields already in the cache.
"""
import logging

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.widgets import RadioButtons

from profilePointsClass import profileData
from profileProcessingAlgorithms import (
    DEPOSITION_SPEED, IDLE_SPEED, LEVEL_DECIMALS, PROFILE_UNITS_TO_MM, _contiguous_runs, _segment_mask,
    capture_ids, channel_levels, printing_mask, profile_advance_distances,
)

logger = logging.getLogger(__name__)

_BAR_COLOUR = "indianred"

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
    """Interactive bar plot: one pooled RATE per belt-speed level. Left radios switch the metric (RATE_METRICS)
    and the speed the profiles are grouped by (SPEED_BASES: at deposition / at the scan)."""

    def __init__(self, profiles: list[profileData], metrics: dict = RATE_METRICS,
                 initial: str = "neckRate", idle_speed: float = IDLE_SPEED) -> None:
        if not metrics:
            raise ValueError("no rate metrics given")
        # one context per speed basis; a basis without any level (e.g. no deposition speed in an old cache)
        # is not offered
        contexts = {basis: _RateContext(profiles, field, idle_speed) for basis, field in SPEED_BASES.items()}
        self._ctx = {basis: ctx for basis, ctx in contexts.items() if ctx.levels}
        if not self._ctx:
            raise ValueError("no printing profiles on a speed level (belt idle, pump off or speed missing)")
        self._bases = list(self._ctx)
        self._basis = self._bases[0]
        self._metrics = metrics
        self._names = list(metrics)
        self._active = initial if initial in metrics else self._names[0]
        # precompute every metric for every speed basis: {basis: {metric: {level: (value, n)}}}
        self._results = {basis: {name: fn(ctx) for name, (_, _, fn) in metrics.items()}
                         for basis, ctx in self._ctx.items()}
        logger.info("Feature rates: %s, %d metrics",
                    ", ".join(f"{len(ctx.levels)} {basis}-speed levels" for basis, ctx in self._ctx.items()),
                    len(self._names))
        self._build_figure()
        self._render()

    def _build_figure(self) -> None:
        """Main bar axes + two left radios: the metric (one entry per RATE_METRICS) and the speed basis."""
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
        """Draw the active metric as one bar per speed level, annotated with its value and n (event/sample count)."""
        self.ax.clear()
        display, unit, _ = self._metrics[self._active]
        ctx = self._ctx[self._basis]
        result = self._results[self._basis][self._active]
        levels = ctx.levels
        xs = np.arange(len(levels))
        vals = np.array([result[lv][0] for lv in levels], float)
        counts = [result[lv][1] for lv in levels]
        self.ax.bar(xs, np.where(np.isfinite(vals), vals, 0.0), color=_BAR_COLOUR, width=0.7)
        top = float(np.nanmax(vals)) if np.isfinite(vals).any() else 1.0
        for x, v, n in zip(xs, vals, counts):
            txt = f"{v:.1f}\n(n={n})" if np.isfinite(v) else f"n/a\n(n={n})"
            self.ax.text(x, (v if np.isfinite(v) else 0.0) + top * 0.02, txt, ha="center", va="bottom", fontsize=8)
        self.ax.set_xticks(xs)
        self.ax.set_xticklabels([f"{lv:g}" for lv in levels])
        self.ax.set_xlabel(f"{ctx.speed_field} (m/s)  —  belt speed at the {self._basis}")
        self.ax.set_ylabel(f"{display}  ({unit})")
        self.ax.set_title(f"Per-speed {display}: pooled over all filament/runs at each speed  (n = event / sample count)")
        self.ax.margins(y=0.15)
        self.fig.canvas.draw_idle()

    def show(self) -> None:
        plt.show()


def plot_feature_rates(profiles: list[profileData], metrics: dict = RATE_METRICS,
                       initial: str = "neckRate") -> FeatureRatePlot:
    """Open the interactive per-belt-speed rate bar plot (see module docstring). Returns the plot object."""
    plot = FeatureRatePlot(profiles, metrics=metrics, initial=initial)
    plot.show()
    return plot
