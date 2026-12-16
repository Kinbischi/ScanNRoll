"""Interactive 2D comparison of several per-profile features over the run.

A matplotlib line plot: each selected `profileData` feature (geometry measure or joined PLC channel)
is drawn against time. With exactly one shown it is drawn in its **real units** on a self-scaled axis.
With two or more shown, an **"overlay y-axis" toggle** decides: "keep unit" (default) keeps them in their
real unit when they share one (mm with mm, mm^2 with mm^2, or a convertible family like the pump flows —
see `shared_unit`), otherwise they are robustly normalised to 0-1 so features on very different scales
(torque, width, flow) still share one axis ("scale", or "keep unit" with mixed units). A left panel grouped by category (Geometry /
Segment / PLC) toggles each curve's visibility ("show", tinted to match its curve) and whether it is
smoothed ("smooth"); a slider sets the smoothing window. Complements the 3D filament heat-map
(`profile3Dplotting.plot_feature_heatmap`), which colours one feature at a time in space; here many
features are compared as time series. A line above the plot says what the feature ticked last is
(`ExplanationLine`; the other 2D plots show the same line).

When the list holds several runs (`dataAnalysisSetup.load_runs`), ONE run is shown at a time and a "run"
radio switches between them: a time series cannot be pooled, because every run has its own speed schedule.
The time axis restarts at each run's first profile; the 0-1 scale of each feature is fixed over all the
runs loaded, so the normalised curves of different runs are comparable.

`plot_mass_balance` is a second, fixed time plot (`MassBalancePlot`): for one run the volume the pumps delivered
and the filament volume the sensor found, both added up over the deposition time, and below them the running
balance in % (found so far / pumped so far). With several runs in the list its "all runs" view compares them: the
running balance of every run over time, and the balance per belt-speed level against the belt speed. A
three-sensor twin is drawn with both setups — its merged area and the one-laser area it keeps of the same profiles.
"""
import logging

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.widgets import CheckButtons, RadioButtons, Slider

from compareGroups import compare_groups
from profile3Dplotting import (  # unit factor/label + shared grouping + what a feature is
    FEATURE_DISPLAY, feature_explanation, group_by_category,
)
from profilePointsClass import profileData
from profileProcessingAlgorithms import (  # the mass balance: volumes per profile, printing profiles, speed levels
    BALANCE_AREA_FIELD, BALANCE_MIN_LEVEL_BELT_M, BELT_SPEED, M3_TO_LITRES, PERCENT, channel_levels,
    deposited_volumes, mass_balance_table, printing_mask, pumped_volumes,
)

logger = logging.getLogger(__name__)

_SECONDS_PER = {"s": 1.0, "min": 60.0}  # time_unit -> seconds per unit
# Selector panel (`_build_selector_panel`). A panel whose rows come out lower than _PANEL_DENSE_ROW_PT is "dense" —
# e.g. with the six fields of a three-sensor twin added to the list — and its labels would touch. It is then drawn
# with smaller labels and boxes, and every group gets one share more than it has rows: CheckButtons spreads n labels
# over n + 1 gaps, so otherwise the labels of a short group sit closer together than those of a long one.
_PANEL_DENSE_ROW_PT = 13.0                       # row height (points) below which the panel is dense
_PANEL_LABEL_PT, _PANEL_LABEL_PT_DENSE = 11, 9   # label font size (points): normal / dense
_PANEL_BOX_DENSE = 55                            # check-box size of a dense panel (points^2; normal: `box_size`)
_POINTS_PER_INCH = 72.0
# Explanation line (`ExplanationLine`): what the feature selected last is, in the band above the plot title —
# free in every 2D plot, so the line covers nothing.
EXPLANATION_Y = 0.995                   # top of the line (figure fraction of the height)
EXPLANATION_PT = 9                      # its font size (points)
# Mass-balance plot (`MassBalancePlot`)
ONE_LASER_AREA_FIELD = "areaTopDown"    # a three-sensor twin's one-laser area of the same profile (its second measure)
ALL_RUNS = "all runs"                   # the entry of the run radio that compares every run
BALANCE_SETTLE_S = 5.0                  # the y-range of a running balance is taken from this long after a run's first
                                        # deposition on (s): before, next to nothing is pumped and the ratio jumps
BALANCE_RANGE_PAD = 0.08                # ... and padded by this share of its span
_THREE_SENSOR_STYLE, _ONE_LASER_STYLE = "-", "--"   # line style of a three-sensor / a one-laser measure next to it
_BALANCE_TOP_RECT = (0.17, 0.44, 0.80, 0.48)      # top panel (figure fractions)
_BALANCE_BOTTOM_RECT = (0.17, 0.09, 0.80, 0.27)   # bottom panel
_BALANCE_RADIO_BOTTOM = 0.60                      # lower edge of the run radio; the all-runs legend hangs below it
_BALANCE_MAX_LEVEL_TICKS = 14                     # up to this many speed levels each get an x tick in the level panel


def _feature_values(profiles: list[profileData], feature: str) -> np.ndarray:
    """Per-profile feature values in physical units (None -> NaN so flat-profile gaps break lines)."""
    factor = FEATURE_DISPLAY[feature][1]
    raw = [getattr(p, feature, None) for p in profiles]
    return np.array([np.nan if v is None else float(v) * factor for v in raw], dtype=float)


def _scale_range(vals: np.ndarray, clip_percentile: tuple[float, float]) -> tuple[float, float]:
    """The (lo, hi) percentile range that maps to [0, 1]; (nan, nan) if too few finite points."""
    if np.count_nonzero(np.isfinite(vals)) < 2:
        return np.nan, np.nan
    lo, hi = np.nanpercentile(vals, clip_percentile)
    return float(lo), float(hi)


def _normalise(vals: np.ndarray, lo: float, hi: float) -> np.ndarray:
    """Scale to [0, 1] over [lo, hi] (outliers clipped); NaNs preserved; constant -> flat 0.5."""
    if not (np.isfinite(lo) and np.isfinite(hi)):
        return np.full_like(vals, np.nan)
    if hi <= lo:  # constant / degenerate feature: draw it flat rather than divide by ~0
        return np.where(np.isfinite(vals), 0.5, np.nan)
    return np.clip((vals - lo) / (hi - lo), 0.0, 1.0)


# "Keep units if possible" overlay: unit LABEL -> (family, factor from that label to the family's canonical
# display unit). A label absent here is its OWN family with factor 1.0 (so identical labels share an axis,
# different ones don't). A blank "" unit is never shareable (many PLC channels use "" for different, unknown
# quantities). List here only the cross-label conversions — e.g. mL/min -> L/min so the pump flows can share
# one flow axis (the user's example). To add a convertible family, list every member unit with its factor to
# the shared canonical unit.
_UNIT_FAMILY: dict[str, tuple[str, float]] = {
    "mL/min": ("L/min", 1e-3),   # 1 mL/min = 0.001 L/min
    "L/min":  ("L/min", 1.0),
}


def shared_unit(features: "list[str] | tuple[str, ...]") -> "tuple[str, dict[str, float]] | None":
    """Common real-unit axis for an overlay, if the features share one unit family.

    Returns `(display_unit, {feature: factor})` where each feature's physical values × its factor land in
    `display_unit` — so same-unit features (mm with mm, mm^2 with mm^2, or a convertible family like the
    pump flows) can be drawn on ONE real axis instead of the normalised 0-1 overlay. Returns None (→ keep
    normalising) if the features span different families or any has a blank/unknown unit.
    """
    if not features:
        return None
    conv: dict[str, float] = {}
    canon: "str | None" = None
    for f in features:
        unit = FEATURE_DISPLAY[f][2]
        if not unit:                       # blank/unknown unit -> not shareable
            return None
        fam, factor = _UNIT_FAMILY.get(unit, (unit, 1.0))
        if canon is None:
            canon = fam
        elif fam != canon:                 # a different unit family -> fall back to normalising
            return None
        conv[f] = factor
    return canon, conv


def _smooth(vals: np.ndarray, window: int) -> np.ndarray:
    """NaN-aware centred moving average (window in samples); window <= 1 returns vals unchanged.

    Normalised convolution: averages only the finite neighbours in each window, so NaN gaps (flat-
    profile features) don't spread and the ends aren't attenuated. Original-NaN positions stay NaN.
    Unlike `profileProcessingAlgorithms.moving_average` this is NaN-aware and edge-correct.
    """
    if window <= 1:
        return vals
    finite = np.isfinite(vals)
    kernel = np.ones(int(window))
    num = np.convolve(np.where(finite, vals, 0.0), kernel, mode="same")
    den = np.convolve(finite.astype(float), kernel, mode="same")
    out = np.full_like(vals, np.nan)
    np.divide(num, den, out=out, where=den > 0)
    out[~finite] = np.nan
    return out


class ExplanationLine:
    """One line in a light box above a plot, centred over its main axes, that says what one feature is
    (`profile3Dplotting.feature_explanation`) — the plots show the feature the user selected last. It sits in
    the band above the plot title (`EXPLANATION_Y`), which is free in every 2D plot. Hidden for no feature."""

    def __init__(self, fig: plt.Figure, ax: plt.Axes) -> None:
        box = ax.get_position()
        self.feature: "str | None" = None   # the feature explained now
        self._text = fig.text(box.x0 + box.width / 2.0, EXPLANATION_Y, "", ha="center", va="top",
                              fontsize=EXPLANATION_PT, color="0.2", visible=False,
                              bbox={"boxstyle": "round,pad=0.3", "facecolor": "0.96", "edgecolor": "0.75"})

    def show(self, feature: "str | None") -> None:
        """Explain `feature` (None, or a feature without an explanation: hide the line)."""
        text = feature_explanation(feature)
        self.feature = feature if text else None
        self._text.set_text(text)
        self._text.set_visible(bool(text))

    @property
    def text(self) -> str:
        """The line shown now ("" when hidden)."""
        return self._text.get_text() if self._text.get_visible() else ""


class FeatureComparisonPlot:
    """Several per-profile features/PLC channels on a shared time axis (real units for a lone visible
    curve, else a robust-normalised 0-1 overlay), with live controls: show/hide each curve, smooth
    selected curves (moving average), and a window slider.

    Per-feature scale is fixed from the raw values, so smoothing changes only the curve shape, not
    the axis meaning or the `scale[..]` / `true[..]` legend (which keeps flagging raw outliers).
    """

    def __init__(self, profiles: list[profileData], features: tuple[str, ...],
                 initial: tuple[str, ...] | None = None,
                 initial_smooth: tuple[str, ...] | None = None,
                 clip_percentile: tuple[float, float] = (1.0, 99.0),
                 time_unit: str = "min", profile_step: int = 1,
                 smooth_window_max: int = 151, smooth_window_init: int = 1) -> None:
        if time_unit not in _SECONDS_PER:
            raise ValueError(f"time_unit must be one of {list(_SECONDS_PER)}, got {time_unit!r}")
        if not features:
            raise ValueError("no features given to compare")
        self.features = tuple(features)
        initial = self.features if initial is None else tuple(initial)
        initial_smooth = () if initial_smooth is None else tuple(initial_smooth)

        profs = profiles[::profile_step]
        times = np.array([np.nan if p.arrivalTime is None else float(p.arrivalTime) for p in profs])
        if not np.any(np.isfinite(times)):
            raise ValueError("profiles have no arrivalTime; reprocess the cache to populate it")
        # Several runs in the list: one is shown at a time (`_select_run`). `_all_*` hold every run's
        # values; `_x` / `_phys` the shown run's.
        self._runs = compare_groups(profs, "run")
        self._run_materials = [profs[int(np.flatnonzero(run.mask)[0])].material or "" for run in self._runs]
        self._all_times = times
        self._time_unit = time_unit
        self._all_phys: dict[str, np.ndarray] = {f: _feature_values(profs, f) for f in self.features}

        # per-feature state (smoothing state + window set BEFORE the curve loop so a feature can open
        # pre-smoothed — the curves are drawn through _series, which honours _smoothed/_window)
        self._phys: dict[str, np.ndarray] = {}   # physical values of the run shown
        self._scale: dict[str, tuple[float, float]] = {}  # (lo, hi) from RAW values of all runs, fixed
        self._lines: dict[str, Line2D] = {}
        self._smoothed: dict[str, bool] = {f: f in initial_smooth for f in self.features}
        self._window = max(1, int(smooth_window_init))
        self._clip = clip_percentile  # for the normalised-overlay y-label
        self._ymode = "keep"          # overlay y-axis: "keep" real units when the shown share one, else "scale" (0-1)

        # --- figure + axes: grouped checkbox panel (smooth | show columns) on the left, plot centre,
        #     slider below, legend right. The panel is inset from the left edge (no more clipping) and
        #     built after the curves so each show-box can be tinted with its curve's colour.
        self.fig = plt.figure(figsize=(17, 8.5))
        self.ax = self.fig.add_axes((0.30, 0.17, 0.35, 0.75))  # centre; room for panel left + wide legend right
        slider_ax = self.fig.add_axes((0.30, 0.06, 0.35, 0.025))
        # the line above the plot explains the feature ticked last (`_clicked`: the shown features in the order
        # they were ticked; unticking one falls back to the one ticked before it)
        self._explain = ExplanationLine(self.fig, self.ax)
        self._clicked: list[str] = [f for f in self.features if f in initial]

        # --- curves (fixed raw scale; drawn via _series so pre-smoothed features open smoothed) ---
        labels = []
        for f in self.features:
            self._scale[f] = _scale_range(self._all_phys[f], clip_percentile)
        self._select_run(0)
        for f in self.features:
            (line,) = self.ax.plot(self._x, self._series(f), lw=2.0)
            line.set_visible(f in initial)
            self._lines[f] = line
            labels.append(self._label(f))

        self.ax.set_xlabel(f"time from start ({time_unit})", fontsize=12)
        self.ax.margins(x=0)
        self.ax.tick_params(labelsize=11)
        self.ax.grid(True, alpha=0.3)
        # the y-axis (label + limits) is set by _apply_display: real units for a lone visible curve,
        # else the shared normalised 0-1 overlay.

        # --- legend: always-visible proxy handles (colours never disappear); bold text = visible ---
        handles = [Line2D([], [], color=self._lines[f].get_color(), lw=2.5) for f in self.features]
        self._legend = self.ax.legend(handles, labels, loc="center left", bbox_to_anchor=(1.02, 0.5),
                                      borderaxespad=0.0, prop={"family": "monospace", "size": 9},
                                      frameon=False)
        self._legend_texts = dict(zip(self.features, self._legend.get_texts()))
        for f in self.features:
            self._style_legend(f)

        # --- grouped selector panel (per-category smooth/show columns) + smoothing slider ---
        self._build_selector_panel(group_by_category(self.features), initial, initial_smooth)
        self._slider = Slider(slider_ax, "smoothing window", 1, smooth_window_max,
                              valinit=self._window, valstep=1)
        self._slider.label.set_fontsize(11)
        self._slider.on_changed(self._on_window)

        # overlay y-axis mode: "keep unit" (default; real unit when the shown curves share one) vs "scale"
        ymode_ax = self.fig.add_axes((0.028, 0.005, 0.135, 0.075), frame_on=True)
        ymode_ax.set_title("overlay y-axis", fontsize=9)
        self._ymode_radio = RadioButtons(ymode_ax, ["keep unit", "scale"],
                                         active=(0 if self._ymode == "keep" else 1))
        for t in self._ymode_radio.labels:
            t.set_fontsize(9)
        self._ymode_radio.on_clicked(self._on_ymode)

        # run selector (several runs only): bottom right, in the strip below the legend
        self._run_radio = None
        if len(self._runs) > 1:
            run_ax = self.fig.add_axes((0.70, 0.005, 0.12, min(0.17, 0.02 + 0.024 * len(self._runs))),
                                       frame_on=True)
            run_ax.set_title("run", fontsize=9, pad=2)
            self._run_radio = RadioButtons(run_ax, [run.label for run in self._runs], active=0)
            for t in self._run_radio.labels:
                t.set_fontsize(8)
            self._run_radio.on_clicked(self._on_run)
            self._title_run(0)

        self._apply_display()  # set the initial y-axis (real units vs normalised) for the initial selection
        self._explain.show(self._clicked[-1] if self._clicked else None)
        logger.info("Comparing %d features over %d profiles (step %d)",
                    len(self.features), len(profs), profile_step)

    def _build_selector_panel(self, groups: list[tuple[str, list[str]]],
                              initial: tuple[str, ...], initial_smooth: tuple[str, ...],
                              box_size: int = 90) -> None:
        """Draw the left selector: a 'smooth' + 'show' CheckButtons pair per category, stacked top-to-
        bottom under bold category headers. Show-boxes are tinted with each curve's colour so the panel
        maps visually to the plot; smooth-boxes stay neutral. Each group's axes height is proportional to
        its feature count, giving a uniform row height across groups so the two columns stay row-aligned.
        A panel with so many rows that the labels would touch is drawn dense (see `_PANEL_DENSE_ROW_PT`)."""
        smooth_x, smooth_w = 0.028, 0.030   # left inset (was 0.008 -> clipped); column x + width (fig frac)
        show_x, show_w = 0.080, 0.150       # gap widened so the two column headers no longer collide
        y_top, y_bot = 0.88, 0.10
        h_head, gap = 0.028, 0.020          # per-category header height and inter-group gap

        total_rows = sum(len(feats) for _, feats in groups)
        n_groups = len(groups)
        avail = (y_top - y_bot) - n_groups * h_head - max(0, n_groups - 1) * gap
        row_h = avail / total_rows if total_rows else avail
        dense = row_h * self.fig.get_figheight() * _POINTS_PER_INCH < _PANEL_DENSE_ROW_PT
        if dense:  # one share more per group than it has rows -> the same label spacing in every group
            row_h = avail / (total_rows + n_groups)
            box_size = _PANEL_BOX_DENSE

        # column headers, one each over the smooth / show box columns (well separated so they don't merge)
        self.fig.text(smooth_x + 0.006, y_top + 0.028, "smooth", fontsize=10, ha="center", color="0.35")
        self.fig.text(show_x + 0.022, y_top + 0.028, "show", fontsize=10, ha="center", color="0.35")

        self._show_groups: list[tuple[CheckButtons, list[str]]] = []
        self._smooth_groups: list[tuple[CheckButtons, list[str]]] = []
        top = y_top
        for name, feats in groups:
            n = len(feats)
            self.fig.text(smooth_x, top - h_head / 2, name, fontsize=11, fontweight="bold",
                          va="center", ha="left", color="0.2")
            body_h = (n + 1 if dense else n) * row_h
            body_bot = top - h_head - body_h
            smooth_panel = self.fig.add_axes((smooth_x, body_bot, smooth_w, body_h), frame_on=False)
            show_panel = self.fig.add_axes((show_x, body_bot, show_w, body_h), frame_on=False)
            for a in (smooth_panel, show_panel):
                a.set_xticks([]); a.set_yticks([])
            colours = [self._lines[f].get_color() for f in feats]
            show_cb = CheckButtons(show_panel, list(feats), [f in initial for f in feats],
                                   frame_props={"s": box_size},
                                   check_props={"s": box_size, "facecolor": colours})
            smooth_cb = CheckButtons(smooth_panel, [""] * n, [f in initial_smooth for f in feats],
                                     frame_props={"s": box_size}, check_props={"s": box_size})
            for txt in show_cb.labels:
                txt.set_fontsize(_PANEL_LABEL_PT_DENSE if dense else _PANEL_LABEL_PT)
            show_cb.on_clicked(self._on_show)
            smooth_cb.on_clicked(self._on_smooth)
            self._show_groups.append((show_cb, feats))
            self._smooth_groups.append((smooth_cb, feats))
            top = body_bot - gap

    def _select_run(self, index: int) -> None:
        """Make run `index` the one shown: its values per feature and its time axis from its first profile."""
        inside = self._runs[index].mask
        t = self._all_times[inside]
        self._x = (t - np.nanmin(t)) / _SECONDS_PER[self._time_unit]
        self._phys = {f: self._all_phys[f][inside] for f in self.features}

    def _title_run(self, index: int) -> None:
        """Name the run shown (and its material) above the plot."""
        material = f"  ({self._run_materials[index]})" if self._run_materials[index] else ""
        self.ax.set_title(f"{self._runs[index].label}{material}", fontsize=12)

    def _on_run(self, label: str) -> None:
        """Run radio: show another run — same features, smoothing and y-axis mode, its own time axis."""
        index = [run.label for run in self._runs].index(label)
        self._select_run(index)
        for f in self.features:
            self._lines[f].set_xdata(self._x)  # (the y data follows in _apply_display, same length)
        self._apply_display()
        self.ax.set_xlim(0.0, float(np.nanmax(self._x)))
        self._title_run(index)
        self.fig.canvas.draw_idle()

    def _label(self, f: str) -> str:
        """Legend label: the scale range that maps to 0-1 plus the true min-max (reveals outliers) — both
        over every run loaded."""
        lo, hi = self._scale[f]
        unit = FEATURE_DISPLAY[f][2]
        suffix = f" {unit}" if unit else ""
        phys = self._all_phys[f]
        if not np.isfinite(phys).any():  # e.g. areaSimpson of a three-sensor twin (not defined on the merged outline)
            return f"{f}   no data"
        tmin, tmax = np.nanmin(phys), np.nanmax(phys)
        return f"{f}   scale[{lo:.3g}-{hi:.3g}{suffix}]   true[{tmin:.3g}-{tmax:.3g}]"

    def _phys_series(self, f: str) -> np.ndarray:
        """Physical values for f (real units), smoothed if its smooth toggle is on; no normalisation."""
        return (_smooth(self._phys[f], self._window)
                if (self._smoothed[f] and self._window > 1) else self._phys[f])

    def _series(self, f: str) -> np.ndarray:
        """The plotted normalised (0-1) series: the physical series scaled by the feature's fixed range."""
        lo, hi = self._scale[f]
        return _normalise(self._phys_series(f), lo, hi)

    def _apply_display(self) -> None:
        """Set every curve's data + the y-axis for the current selection. A lone visible curve is drawn in
        its own real units (self-scaled y-axis, labelled with its unit); two or more share the normalised
        0-1 overlay. Called on every show / smooth / window change."""
        visible = [f for f in self.features if self._lines[f].get_visible()]
        if len(visible) == 1:  # single curve -> real units on its own scale
            f = visible[0]
            yv = self._phys_series(f)
            self._lines[f].set_ydata(yv)
            unit = FEATURE_DISPLAY[f][2]
            self.ax.set_ylabel(f"{f} [{unit}]" if unit else f, fontsize=12)
            finite = yv[np.isfinite(yv)]
            if finite.size:
                lo, hi = float(np.min(finite)), float(np.max(finite))
                pad = 0.04 * (hi - lo) if hi > lo else (abs(hi) * 0.04 or 1.0)
                self.ax.set_ylim(lo - pad, hi + pad)
        else:  # 0 or 2+ curves -> real-unit overlay if they share a unit ("keep"), else normalised 0-1
            scale = shared_unit(visible) if self._ymode == "keep" else None
            if scale is not None:
                unit, conv = scale
                allv = []
                for f in self.features:
                    if f in conv:  # a shown, same-unit curve -> real values (converted to the shared unit)
                        yv = self._phys_series(f) * conv[f]
                        self._lines[f].set_ydata(yv)
                        fin = yv[np.isfinite(yv)]
                        if fin.size:
                            allv.append(fin)
                    else:          # hidden (its unit may differ) -> blank until shown
                        self._lines[f].set_ydata(np.full(self._x.shape, np.nan))
                self.ax.set_ylabel(f"value [{unit}]", fontsize=12)
                if allv:
                    cat = np.concatenate(allv)
                    lo, hi = float(cat.min()), float(cat.max())
                    pad = 0.04 * (hi - lo) if hi > lo else (abs(hi) * 0.04 or 1.0)
                    self.ax.set_ylim(lo - pad, hi + pad)
            else:
                for f in self.features:
                    self._lines[f].set_ydata(self._series(f))
                p_lo, p_hi = self._clip
                self.ax.set_ylabel(f"normalised per feature (robust {p_lo:g}-{p_hi:g} pct -> 0-1)", fontsize=12)
                self.ax.set_ylim(-0.03, 1.03)

    def _style_legend(self, f: str) -> None:
        """Bold black text for a visible curve, normal grey for a hidden one (colour swatch stays)."""
        txt = self._legend_texts[f]
        visible = self._lines[f].get_visible()
        txt.set_fontweight("bold" if visible else "normal")
        txt.set_color("black" if visible else "0.6")

    def _on_show(self, label: str) -> None:
        """Sync curve visibility from every group's show checkboxes, then re-apply the y-axis (a lone
        visible curve switches to real units, several back to the normalised overlay). The line above the plot
        then explains `label` if it was ticked — else the shown feature ticked last before it."""
        for show_cb, feats in self._show_groups:
            for vis, f in zip(show_cb.get_status(), feats):
                if vis != self._lines[f].get_visible():
                    self._lines[f].set_visible(vis)
                    self._style_legend(f)
        self._clicked = [f for f in self._clicked if f != label and self._lines[f].get_visible()]
        if label in self._lines and self._lines[label].get_visible():
            self._clicked.append(label)
        self._explain.show(self._clicked[-1] if self._clicked else None)
        self._apply_display()
        self.fig.canvas.draw_idle()

    def _on_smooth(self, _label: str) -> None:
        """Sync per-feature smoothing from every group's smooth checkboxes and re-plot."""
        for smooth_cb, feats in self._smooth_groups:
            for on, f in zip(smooth_cb.get_status(), feats):
                if on != self._smoothed[f]:
                    self._smoothed[f] = on
        self._apply_display()
        self.fig.canvas.draw_idle()

    def _on_window(self, val: float) -> None:
        """Slider moved: re-smooth (and re-scale, in the single-curve view) the plotted curves."""
        self._window = int(val)
        self._apply_display()
        self.fig.canvas.draw_idle()

    def _on_ymode(self, label: str) -> None:
        """Overlay y-axis toggle: 'keep unit' draws same-unit curves in their real unit, 'scale' normalises."""
        self._ymode = "keep" if label == "keep unit" else "scale"
        self._apply_display()
        self.fig.canvas.draw_idle()


def compare_features(profiles: list[profileData], features: tuple[str, ...],
                     initial: tuple[str, ...] | None = None,
                     initial_smooth: tuple[str, ...] | None = None,
                     clip_percentile: tuple[float, float] = (1.0, 99.0),
                     time_unit: str = "min", profile_step: int = 1,
                     smooth_window_max: int = 151, smooth_window_init: int = 1,
                     show: bool = True) -> plt.Figure:
    """Compare several per-profile features / PLC channels on a shared time axis, with live controls.

    Builds a `FeatureComparisonPlot`: with two or more curves shown each is scaled to 0-1 over its
    `clip_percentile` range (outliers clipped; `(0, 100)` = exact min-max); with exactly one shown it is
    drawn in its real units on a self-scaled y-axis. The left panel groups the
    features by category (Geometry / Segment / PLC / Other) with, per group, a "show" checkbox column
    (tinted to match each curve) and a neutral "smooth" column; the slider sets the smoothing window
    (samples, 1 = raw). Each legend entry shows both `scale[lo-hi unit]` (what maps to 0-1) and
    `true[min-max]` (real extremes, so a clipped outlier shows as true max >> scale hi), and its text is
    bold while the curve is shown. x-axis is time from the first profile (`arrivalTime`). A list holding
    several runs shows one run at a time, picked with a "run" radio (each run on its own time axis). A line
    above the plot says what the feature ticked last is (`ExplanationLine`).

    Args:
        profiles: processed profiles (need `arrivalTime`).
        features: features to build curves + checkboxes for.
        initial: which features start visible (default: all).
        initial_smooth: which features start smoothed (their smooth box pre-checked); needs
            `smooth_window_init > 1` to visibly smooth. Default none.
        clip_percentile: (low, high) percentiles mapped to 0-1.
        time_unit: "min" or "s" for the x-axis.
        profile_step: draw every Nth profile (decimation for responsiveness).
        smooth_window_max: slider's maximum smoothing window.
        smooth_window_init: initial slider position / smoothing window (samples; 1 = raw).
        show: call `plt.show()` before returning (set False for headless use).

    Returns the Figure. Note: the widgets need a GUI backend (run as a script or `%matplotlib qt`);
    VS Code's inline backend renders a static image (as with the PyVista `notebook=False` note).
    """
    fc = FeatureComparisonPlot(profiles, features, initial=initial, initial_smooth=initial_smooth,
                               clip_percentile=clip_percentile, time_unit=time_unit,
                               profile_step=profile_step, smooth_window_max=smooth_window_max,
                               smooth_window_init=smooth_window_init)
    fc.fig._feature_comparison = fc  # keep the instance (and its widgets) alive
    if show:
        plt.show()
    return fc.fig


def _running_balance(measured_l: np.ndarray, pumped_l: np.ndarray) -> np.ndarray:
    """The balance so far (%): cumulative measured volume / cumulative pumped volume x 100; NaN until something
    was pumped."""
    balance = np.full(pumped_l.shape, np.nan)
    np.divide(PERCENT * measured_l, pumped_l, out=balance, where=pumped_l > 0.0)
    return balance


class MassBalancePlot:
    """Mass balance over time — of one run, or of all the runs of the list compared.

    **One run.** Top panel: the volume the pumps delivered and the filament volume the sensor found, each added up
    over the deposition time (L). Bottom panel, same time axis: the running balance — found so far / pumped so
    far, in %, with a line at 100 %. A balance that stays the same is a level line, a change of the balance a
    drift. Thin vertical lines mark where the belt speed changes, with the new speed written at the top.

    **All runs** (several runs in the list: the first entry of the "run" radio, shown first). Top panel: the
    running balance of every run over time. Bottom panel: the balance per belt-speed level against the belt speed
    (`mass_balance_table` — the numbers of the printed table; levels with at least `BALANCE_MIN_LEVEL_BELT_M` of
    belt), which compares runs whose speed schedules differ. One colour per run (`compareGroups`), named in the
    legend under the radio.

    **Three sensors against one.** A three-sensor twin keeps the one-laser area of every profile
    (`ONE_LASER_AREA_FIELD`), so it is drawn with both setups: solid = three sensors (`area_field`, in a twin the
    merged area), dashed = one laser. The dashed line is exactly the balance of the twin's one-laser run, which
    therefore need not be loaded. In the all-runs view a one-laser run next to a twin is dashed as well: the line
    style says the setup, the colour the run.

    Counted over time are the printing profiles (`printing_mask`: belt moving at the scan, pump on at the
    deposition) from the run's first one on, so the start of the print shows as well.
    """

    def __init__(self, profiles: list[profileData], time_unit: str = "min",
                 area_field: str = BALANCE_AREA_FIELD) -> None:
        if time_unit not in _SECONDS_PER:
            raise ValueError(f"time_unit must be one of {list(_SECONDS_PER)}, got {time_unit!r}")
        self._time_unit = time_unit
        self._area_field = area_field
        deposition = np.array([np.nan if p.depositionTime is None else float(p.depositionTime) for p in profiles])
        pumped = pumped_volumes(profiles)
        # the area measures: `area_field`, and for a run that carries it (a three-sensor twin) its one-laser area
        with_one_laser = area_field != ONE_LASER_AREA_FIELD
        fields = (area_field, ONE_LASER_AREA_FIELD) if with_one_laser else (area_field,)
        measured = {field: deposited_volumes(profiles, field) for field in fields}
        carries_one_laser = np.isfinite(_feature_values(profiles, ONE_LASER_AREA_FIELD))
        level = channel_levels(profiles, BELT_SPEED)
        counted = printing_mask(profiles) & np.isfinite(pumped) & np.isfinite(deposition)
        # the balance per run and speed level (the printed table's numbers), for the all-runs view
        level_rows: dict[str, list[dict]] = {}
        for row in mass_balance_table(profiles, fields):
            if row["level"] is not None and row["belt_m"] >= BALANCE_MIN_LEVEL_BELT_M:
                level_rows.setdefault(row["run"], []).append(row)
        # per run: time from its first counted profile, the cumulative volumes (L), where the speed changes
        self._curves: list[dict] = []
        for run in compare_groups(profiles, "run"):
            idx = np.flatnonzero(run.mask & counted)
            if idx.size == 0:
                continue
            idx = idx[np.argsort(deposition[idx], kind="stable")]
            time = (deposition[idx] - deposition[idx[0]]) / _SECONDS_PER[time_unit]
            held = np.flatnonzero(np.isfinite(level[idx]))            # profiles on a held belt speed
            speeds = level[idx][held]
            first = np.flatnonzero(np.append(True, speeds[1:] != speeds[:-1]))  # first profile of every stretch
            twin = with_one_laser and bool(carries_one_laser[run.mask].any())
            volumes = {field: np.cumsum(measured[field][idx]) * M3_TO_LITRES
                       for field in (fields if twin else fields[:1])}
            rows = level_rows.get(run.label, [])
            self._curves.append({
                "label": run.label, "material": profiles[int(idx[0])].material or "", "colour": run.colour,
                "time": time, "pumped": np.cumsum(pumped[idx]) * M3_TO_LITRES,
                "measured": volumes[area_field],   # the cumulative volume by `area_field`
                "volumes": volumes,                # ... and by every measure the run is drawn with (a twin: two)
                "steps": [(float(time[held[k]]), float(speeds[k])) for k in first],
                "level_speed": np.array([row["level"] for row in rows], dtype=float),
                "level_balance": {field: np.array([row["balance"].get(field, np.nan) for row in rows], dtype=float)
                                  for field in volumes}})
        if not self._curves:
            raise ValueError("no printing profiles with a pump flow, a belt speed and a deposition time")

        self.fig = plt.figure(figsize=(14, 8))
        self.ax = self.fig.add_axes(_BALANCE_TOP_RECT)
        self.balance_ax = self.fig.add_axes(_BALANCE_BOTTOM_RECT, sharex=self.ax)  # one run: running balance, same time axis
        self.level_ax = self.fig.add_axes(_BALANCE_BOTTOM_RECT)                    # all runs: balance per speed level
        self._run_legend = None   # all-runs view: which colour is which run (+ the two line styles)
        self._run_radio = None
        self._view: "int | None" = 0   # the run shown (its index), or None = all runs
        if len(self._curves) > 1:
            self._view = None
            labels = [ALL_RUNS] + [curve["label"] for curve in self._curves]
            run_ax = self.fig.add_axes((0.01, _BALANCE_RADIO_BOTTOM, 0.115, min(0.32, 0.04 + 0.03 * len(labels))),
                                       frame_on=True)
            run_ax.set_title("run", fontsize=10)
            self._run_radio = RadioButtons(run_ax, labels, active=0)
            for text in self._run_radio.labels:
                text.set_fontsize(8)
            self._run_radio.on_clicked(self._on_run)
        self._draw(self._view)
        logger.info("Mass balance over time: %d run(s), area measure %s", len(self._curves), area_field)

    def _on_run(self, label: str) -> None:
        """Run radio: show another run, or all runs compared."""
        self._draw(None if label == ALL_RUNS else [curve["label"] for curve in self._curves].index(label))
        self.fig.canvas.draw_idle()

    def _draw(self, view: "int | None") -> None:
        """Draw run `view`, or with None all runs compared."""
        self._view = view
        for axes in (self.ax, self.balance_ax, self.level_ax):
            axes.clear()
        if self._run_legend is not None:
            self._run_legend.remove()
            self._run_legend = None
        one_run = view is not None
        self.balance_ax.set_visible(one_run)
        self.level_ax.set_visible(not one_run)
        self.ax.tick_params(labelbottom=not one_run)   # one run: the balance panel below carries the time axis
        if one_run:
            self._draw_run(view)
        else:
            self._draw_all()
        for axes in (self.ax, self.balance_ax, self.level_ax):
            axes.grid(True, alpha=0.3)

    def _balance_limits(self, lines: list[tuple[np.ndarray, np.ndarray]]) -> tuple[float, float]:
        """The y-range for running balances given as (time, balance): what they reach from `BALANCE_SETTLE_S`
        after the first deposition on (a run shorter than that: all of it), 100 % included, padded."""
        settle = BALANCE_SETTLE_S / _SECONDS_PER[self._time_unit]
        values = [PERCENT]
        for time, balance in lines:
            finite = np.isfinite(balance)
            late = balance[finite & (time >= settle)]
            if late.size == 0:
                late = balance[finite]
            if late.size:
                values += [float(late.min()), float(late.max())]
        low, high = min(values), max(values)
        pad = BALANCE_RANGE_PAD * max(high - low, 1.0)
        return low - pad, high + pad

    def _draw_run(self, index: int) -> None:
        """One run: the cumulative volumes, the running balance below them, the speed changes."""
        curve = self._curves[index]
        time, pumped = curve["time"], curve["pumped"]
        twin = len(curve["volumes"]) > 1
        self.ax.plot(time, pumped, color="0.25", lw=1.8, label="pumped")
        balances = []
        for field, volume in curve["volumes"].items():
            one_laser = twin and field == ONE_LASER_AREA_FIELD
            style = _ONE_LASER_STYLE if one_laser else _THREE_SENSOR_STYLE
            setup = (", one laser" if one_laser else ", three sensors") if twin else ""
            self.ax.plot(time, volume, style, color="tab:blue", lw=1.8, label=f"measured{setup} ({field})")
            balances.append((time, _running_balance(volume, pumped)))
            self.balance_ax.plot(time, balances[-1][1], style, color="tab:blue", lw=1.5)
        self.balance_ax.axhline(PERCENT, color="0.45", linewidth=0.8)
        label_y = self.ax.get_xaxis_transform()  # x in data coordinates, y in axes fraction
        for moment, speed in curve["steps"]:
            for axes in (self.ax, self.balance_ax):
                axes.axvline(moment, color="0.6", linewidth=0.7, linestyle=":")
            self.ax.text(moment, 0.99, f" {speed:g}", transform=label_y, ha="left", va="top", fontsize=8,
                         color="0.35")
        material = f"  ({curve['material']})" if curve["material"] else ""
        self.ax.set_title(f"Mass balance {curve['label']}{material} — belt speed in m/s at the dotted lines",
                          fontsize=12)
        self.ax.set_ylabel("cumulative volume [L]", fontsize=12)
        self.ax.legend(loc="center left", fontsize=10)
        self.balance_ax.set_ylabel("measured / pumped so far [%]", fontsize=12)
        self.balance_ax.set_ylim(*self._balance_limits(balances))
        self.balance_ax.set_xlabel(f"time since the first deposition [{self._time_unit}]", fontsize=12)
        self.ax.set_xlim(0.0, float(time[-1]) if time[-1] > 0 else 1.0)

    def _draw_all(self) -> None:
        """All runs compared: every run's running balance over time, and its balance per belt-speed level."""
        any_twin = any(len(curve["volumes"]) > 1 for curve in self._curves)
        balances = []
        for curve in self._curves:
            twin = len(curve["volumes"]) > 1
            for field, volume in curve["volumes"].items():
                # the line style says the setup: a twin's own measure is the three-sensor one, its second measure
                # and — next to a twin — the measure of a one-laser run are one-laser ones
                one_laser = (field == ONE_LASER_AREA_FIELD) if twin else any_twin
                style = _ONE_LASER_STYLE if one_laser else _THREE_SENSOR_STYLE
                balances.append((curve["time"], _running_balance(volume, curve["pumped"])))
                self.ax.plot(curve["time"], balances[-1][1], style, color=curve["colour"], lw=1.5)
                self.level_ax.plot(curve["level_speed"], curve["level_balance"][field], style,
                                   color=curve["colour"], lw=1.5, marker="o", markersize=4)
        for axes in (self.ax, self.level_ax):
            axes.axhline(PERCENT, color="0.45", linewidth=0.8, zorder=1)
        self.ax.set_title(f"Mass balance of {len(self._curves)} runs — filament volume found / volume pumped",
                          fontsize=12)
        self.ax.set_ylabel("measured / pumped so far [%]", fontsize=12)
        self.ax.set_ylim(*self._balance_limits(balances))
        self.ax.set_xlabel(f"time since the first deposition [{self._time_unit}]", fontsize=12)
        longest = max(float(curve["time"][-1]) for curve in self._curves)
        self.ax.set_xlim(0.0, longest if longest > 0 else 1.0)
        self.level_ax.set_ylabel("balance per speed level [%]", fontsize=12)
        unit = FEATURE_DISPLAY[BELT_SPEED][2]
        self.level_ax.set_xlabel(f"{BELT_SPEED} [{unit}]", fontsize=12)
        levels = np.unique(np.concatenate([curve["level_speed"] for curve in self._curves]))
        if 0 < levels.size <= _BALANCE_MAX_LEVEL_TICKS:   # a tick at every speed level
            self.level_ax.set_xticks(levels, [f"{value:g}" for value in levels])
        # which colour is which run — and, with a twin among them, which line style is which setup
        handles = [Line2D([], [], color=curve["colour"], lw=2.0) for curve in self._curves]
        names = [curve["label"] for curve in self._curves]
        if any_twin:
            handles += [Line2D([], [], color="0.3", lw=1.5, linestyle=style)
                        for style in (_THREE_SENSOR_STYLE, _ONE_LASER_STYLE)]
            names += ["three sensors", "one laser"]
        self._run_legend = self.fig.legend(handles, names, loc="upper left", fontsize=8, frameon=False,
                                           bbox_to_anchor=(0.005, _BALANCE_RADIO_BOTTOM - 0.02),
                                           handlelength=1.8, borderaxespad=0.0)


def plot_mass_balance(profiles: list[profileData], time_unit: str = "min",
                      area_field: str = BALANCE_AREA_FIELD, show: bool = True) -> plt.Figure:
    """Plot the mass balance over time (`MassBalancePlot`): for one run the cumulative pumped volume, the
    cumulative filament volume the sensor found and the running balance in %; for several runs also all of them
    compared (running balance over time, balance per belt-speed level).

    Args:
        profiles: processed profiles of one or several runs. Several: the "run" radio shows them all compared
            ("all runs", the view it opens with) or one at a time. A three-sensor twin is drawn with both
            setups (its merged area solid, the one-laser area it keeps dashed), so its one-laser run need not
            be loaded for the comparison.
        time_unit: "min" or "s" for the x-axis.
        area_field: the area measure the filament volume is built on (a `profileData` area field).
        show: call `plt.show()` before returning (set False for headless use).

    Returns the Figure. The numbers per run and belt-speed level are `profileProcessingAlgorithms
    .mass_balance_lines`. The run radio needs a GUI backend.
    """
    balance = MassBalancePlot(profiles, time_unit=time_unit, area_field=area_field)
    balance.fig._mass_balance = balance  # keep the instance (and its widgets) alive
    if show:
        plt.show()
    return balance.fig
