"""2D cross-section viewer of a three-sensor run: the three profiles of one trigger, overlaid in one frame.

For judging, profile by profile, how the two side sensors fit onto the centre sensor (`sensorMerge`): the
centre profile in red, the left sensor in blue, the right sensor in green — all in the run's levelled centre
frame, so matching surfaces lie on top of each other and the side sensors add the flanks down to the floor.
Step through the run with the slider or the arrow keys; the strip below shows the bead height over the run and
where a side sensor has no frame, and a click on it jumps there. Over the points lies the **merged outline**
(`sensorMerge.merge_profile`) in black, with the top-down and the merged area in the title. The button
"run numbers" (key `i`) merges the whole run once and shows what the merge does over it: how many profiles use
the side views, how many beads are lifted, the merged area and width against the top-down ones.

A plot module, off the pipeline: it reads the one-laser profiles and the aligned side sensors, changes nothing.
"""
import logging
import textwrap

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.widgets import Button, RadioButtons, Slider

from profilePointsClass import profileData
from profileProcessingAlgorithms import PROFILE_UNITS_TO_MM, _filament_area_shoelace
from sensorMerge import SideSensor, merge_profile, merge_profiles, merge_summary_lines

logger = logging.getLogger(__name__)

SENSOR_COLOURS = {"centre": "tab:red", "left": "tab:blue", "right": "tab:green"}  # as in rawProfileViewer
UNITS2_TO_MM2 = PROFILE_UNITS_TO_MM ** 2   # area: profile-unit^2 -> mm^2
VIEWS = ("overlay", "sensor frames")       # one common frame / each sensor's own raw frame
ZOOMS = ("bead", "full width")
FRAME_LAGS = (-1, 0, 1)                    # side frame shown with a centre frame: same trigger, or one before / after
                                           # (moved to hold the merge's frame where that lies further away)
BEAD_MARGIN_MM = 6.0                       # "bead" zoom: this much floor shown on either side of the run's beads
HEIGHT_MARGIN_MM = 3.0                     # ... and this much room above the highest bead
FLOOR_MARGIN_MM = 2.0                      # room shown below z = 0
KEY_STEPS = {"left": -1, "right": 1, "down": -10, "up": 10, "pagedown": -100, "pageup": 100}  # profiles per key
OUTLINE_KEY = "o"                          # shows / hides the merged outline
INFO_KEY = "i"                             # shows / hides the run's numbers (as the "run numbers" button does)
INFO_WRAP = 118                            # the run's numbers are wrapped to this many characters per line
POINT_SIZE = 3


def _mm(values: np.ndarray) -> np.ndarray:
    return values * PROFILE_UNITS_TO_MM


def _value(p: profileData, field: str, scale: float = 1.0) -> float:
    """A scalar field of a profile in display units; NaN if unset."""
    value = getattr(p, field, None)
    return float("nan") if value is None else float(value) * scale


def _text(value: float, digits: int) -> str:
    """A number for the title line; a dash where the profile has no such value (e.g. no bead)."""
    return f"{value:.{digits}f}" if np.isfinite(value) else "–"


def _frame_choices(merge_lag: int) -> tuple[int, ...]:
    """The side frames a "frame" radio offers: the usual window (`FRAME_LAGS`), moved just far enough to hold the
    frame the merge pairs — on a slow belt that frame lies two or more triggers away from the centre's."""
    shift = merge_lag - int(np.clip(merge_lag, FRAME_LAGS[0], FRAME_LAGS[-1]))
    return tuple(lag + shift for lag in FRAME_LAGS)


def _set_equal_limits(axes: plt.Axes, x0: float, x1: float, y0: float, y1: float) -> None:
    """Show at least [x0, x1] x [y0, y1] with the same scale on both axes: the direction that would leave the
    axes box partly empty is widened (x around its middle, y upwards), so nothing asked for is cropped."""
    box = axes.get_position()
    fig_width, fig_height = axes.figure.get_size_inches()
    shape = (box.width * fig_width) / (box.height * fig_height)  # axes box: width / height
    if (x1 - x0) < (y1 - y0) * shape:
        middle, half = 0.5 * (x0 + x1), 0.5 * (y1 - y0) * shape
        x0, x1 = middle - half, middle + half
    else:
        y1 = y0 + (x1 - x0) / shape
    axes.set_xlim(x0, x1)
    axes.set_ylim(y0, y1)


class SensorOverlayPlot:
    """The cross-section viewer (see the module docstring).

    Left panel: "view" switches between the overlay in the common frame and the three sensors' own raw frames
    (what each sensor delivers before any transform); "zoom" between the bead and the full sensor width; the two
    "frame" radios show a side sensor's frame of the trigger before or after instead of the same trigger — the
    laser lines do not meet the belt at exactly the same place, which shows at ruptures. They start at the frame
    the merge pairs (`SideSensor.merge_lag`) and offer its neighbours (`_frame_choices`), and the merged outline
    follows the choice, so its effect on the outline and the area can be seen. "run numbers" (key `i`) lays the
    numbers of the whole run over the strip (`_run_info_lines`); the first press merges the run, which takes
    about 10 s.
    """

    def __init__(self, profiles: list[profileData], sensors: dict[str, SideSensor],
                 raw: "list[profileData] | None" = None, title: str = "", start: "int | None" = None) -> None:
        if not profiles:
            raise ValueError("no profiles to show")
        self._profiles = profiles
        self._sensors = sensors
        self._raw = raw
        self._title = title
        self._n = len(profiles)
        # the frame shown per side sensor: at first the one the merge pairs; its radio offers that one and
        # its neighbours
        self._lag = {name: int(sensor.merge_lag) for name, sensor in sensors.items()}
        self._lag_choices = {name: _frame_choices(lag) for name, lag in self._lag.items()}
        self._partners = {(name, lag): sensors[name].pairing.lagged(lag) for name, lag in self._lag.items()}
        self._outline_on = True
        self._info_lines: "list[str] | None" = None   # the run's numbers, once asked for (`_toggle_info`)
        self._view, self._zoom = VIEWS[0], ZOOMS[0]

        arrival = np.array([np.nan if p.arrivalTime is None else float(p.arrivalTime) for p in profiles])
        self._time = arrival - np.nanmin(arrival) if np.isfinite(arrival).any() else np.arange(self._n, dtype=float)
        self._height = np.nan_to_num(np.array([_value(p, "heightP95", PROFILE_UNITS_TO_MM) for p in profiles]))
        self._index = int(np.argmax(self._height > 0.5 * self._height.max())) if start is None else int(start)
        self._limits = self._view_limits()
        self._raw_limits = self._raw_view_limits()

        self.fig = plt.figure(figsize=(14, 8.5))
        self.ax = self.fig.add_axes((0.19, 0.34, 0.78, 0.58))
        self._raw_axes = [self.fig.add_axes((0.19 + 0.27 * k, 0.34, 0.24, 0.58)) for k in range(3)]
        self.strip_ax = self.fig.add_axes((0.19, 0.13, 0.78, 0.13))
        self._lines = {name: self.ax.plot([], [], ".", ms=POINT_SIZE, color=SENSOR_COLOURS[name], label=name)[0]
                       for name in ("centre", *sensors)}
        self._raw_lines = {name: axes.plot([], [], ".", ms=POINT_SIZE, color=SENSOR_COLOURS[name])[0]
                           for name, axes in zip(("centre", *sensors), self._raw_axes)}
        self._outline, = self.ax.plot([], [], "-", color="k", linewidth=1.0, label="merged outline")
        self.ax.axhline(0.0, color="0.5", linewidth=0.6)
        self.ax.set_xlabel("x [mm]", fontsize=11)
        self.ax.set_ylabel("height above the floor [mm]", fontsize=11, labelpad=8)
        self.ax.legend(loc="upper right", fontsize=10, markerscale=3)
        self.ax.grid(True, alpha=0.3)
        for name, axes in zip(("centre", *sensors), self._raw_axes):
            axes.set_title(f"{name} sensor, its own frame", fontsize=10, color=SENSOR_COLOURS[name])
            axes.set_xlabel("x raw [mm]", fontsize=9)
            axes.grid(True, alpha=0.3)
        self._raw_axes[0].set_ylabel("z raw [mm]", fontsize=9)
        # the run's numbers: a text box over the strip (so the cross-section stays free), hidden until asked for
        self._info_box = self.fig.text(0.195, 0.272, "", va="top", ha="left", family="monospace", fontsize=8,
                                       zorder=20, visible=False,
                                       bbox={"boxstyle": "round", "facecolor": "white", "edgecolor": "0.5",
                                             "alpha": 0.95})
        self._draw_strip()
        self._add_controls()
        self._apply_view()
        self._show(self._index)
        self.fig.canvas.mpl_connect("key_press_event", self._on_key)
        self.fig.canvas.mpl_connect("button_press_event", self._on_click)
        self.fig.canvas.mpl_connect("resize_event", lambda event: self._apply_view())  # keep the scales equal
        manager = self.fig.canvas.manager
        if manager is not None and getattr(manager, "key_press_handler_id", None) is not None:
            # the arrow keys step through the run here, not through matplotlib's view history
            self.fig.canvas.mpl_disconnect(manager.key_press_handler_id)
        logger.info("Sensor overlay: %d profiles, side sensors %s", self._n, ", ".join(sensors))

    # ----------------------------------------------------------------------------------------- set-up
    def _view_limits(self) -> dict[str, tuple[float, float, float, float]]:
        """Fixed axis limits (mm) per zoom, so the picture does not jump from profile to profile: "bead" frames
        the lane the run's beads lie in, "full width" the whole centre profile."""
        sample = self._profiles[:: max(1, self._n // 2000)]
        xs = np.concatenate([[p.x.min(), p.x.max()] for p in sample if p.x.shape[0]])
        top = float(np.nanmax(self._height)) + HEIGHT_MARGIN_MM
        full = (float(_mm(xs.min())) - 1.0, float(_mm(xs.max())) + 1.0, -FLOOR_MARGIN_MM, top)
        edges = [(p.x[~p.floorMask].min(), p.x[~p.floorMask].max()) for p in sample
                 if p.floorMask is not None and not p.floorMask.all()]
        if not edges:
            return {ZOOMS[0]: full, ZOOMS[1]: full}
        lane = (float(_mm(np.percentile([e[0] for e in edges], 1))) - BEAD_MARGIN_MM,
                float(_mm(np.percentile([e[1] for e in edges], 99))) + BEAD_MARGIN_MM, -FLOOR_MARGIN_MM, top)
        return {ZOOMS[0]: lane, ZOOMS[1]: full}

    def _raw_view_limits(self) -> dict[str, tuple[float, float, float, float]]:
        """Fixed axis limits (mm) of each sensor's own raw frame, from a sample of its frames."""
        limits = {}
        centre = self._raw if self._raw is not None else self._profiles
        sample = [(p.x, p.z) for p in centre[:: max(1, self._n // 300)] if p.x.shape[0]]
        samples = {"centre": sample}
        for name, sensor in self._sensors.items():
            frames = sensor.frames
            samples[name] = [frames.points(i) for i in range(0, len(frames), max(1, len(frames) // 300))]
        for name, points in samples.items():
            xs = np.concatenate([[x.min(), x.max()] for x, _ in points if x.shape[0]])
            zs = np.concatenate([[z.min(), z.max()] for _, z in points if z.shape[0]])
            limits[name] = (float(_mm(xs.min())) - 1.0, float(_mm(xs.max())) + 1.0,
                            float(_mm(zs.min())) - 1.0, float(_mm(zs.max())) + 1.0)
        return limits

    def _draw_strip(self) -> None:
        """The strip under the cross-section: bead height over the run, a tick wherever a side sensor has no
        frame, and the cursor at the profile shown."""
        ax = self.strip_ax
        ax.plot(self._time, self._height, color="0.35", linewidth=0.6)
        ticks = ax.get_xaxis_transform()  # x in data coordinates, y in axes fraction
        for row, (name, sensor) in enumerate(self._sensors.items()):
            missing = sensor.pairing.partner < 0
            ax.plot(self._time[missing], np.full(int(missing.sum()), 0.93 - 0.11 * row), "|", ms=6,
                    color=SENSOR_COLOURS[name], transform=ticks)
            ax.text(1.0 - 0.13 * (len(self._sensors) - 1 - row), 1.04, f"|  no {name} frame", transform=ax.transAxes,
                    fontsize=8, color=SENSOR_COLOURS[name], ha="right", va="bottom")
        self._cursor = ax.axvline(self._time[self._index], color="k", linewidth=1.0)
        ax.set_xlim(float(self._time[0]), float(self._time[-1]) if self._time[-1] > self._time[0] else 1.0)
        ax.set_ylim(0.0, 1.35 * max(float(self._height.max()), 1.0))  # room above the curve for the ticks
        ax.set_ylabel("bead height\n[mm]", fontsize=9)
        ax.set_xlabel("time since the first profile [s] — click to jump", fontsize=9)
        ax.tick_params(labelsize=8)

    def _add_controls(self) -> None:
        """The slider under the strip and the radios of the left panel."""
        slider_ax = self.fig.add_axes((0.19, 0.035, 0.78, 0.03))
        self._slider = Slider(slider_ax, "profile", 0, self._n - 1, valinit=self._index, valstep=1)
        self._slider.valtext.set_visible(False)  # the title line names the profile
        self._slider.on_changed(lambda value: self._show(int(value)))
        self._radios = []
        y = 0.82
        for label, options, active, handler in (
                ("view", VIEWS, 0, self._on_view), ("zoom", ZOOMS, 0, self._on_zoom),
                *((f"{name} frame", tuple(f"{lag:+d}" if lag else "same trigger" for lag in self._lag_choices[name]),
                   self._lag_choices[name].index(self._lag[name]), self._lag_handler(name))
                  for name in self._sensors)):
            height = 0.035 + 0.035 * len(options)
            axes = self.fig.add_axes((0.01, y - height, 0.115, height), frame_on=True)
            axes.set_title(label, fontsize=10)
            radio = RadioButtons(axes, options, active=active)
            for text in radio.labels:
                text.set_fontsize(8)
            radio.on_clicked(handler)
            self._radios.append(radio)  # keep the widget alive
            y -= height + 0.05
        self._info_button = Button(self.fig.add_axes((0.01, 0.125, 0.115, 0.04)), f"run numbers ({INFO_KEY})")
        self._info_button.label.set_fontsize(9)
        self._info_button.on_clicked(self._toggle_info)
        self.fig.text(0.01, 0.03, "keys (click the plot first):\nleft / right = 1 profile\nup / down = 10\n"
                      f"page up / down = 100\n{OUTLINE_KEY} = merged outline on / off", fontsize=8, color="0.3")

    # ----------------------------------------------------------------------------------------- events
    def _on_view(self, label: str) -> None:
        self._view = label
        self._apply_view()
        self._show(self._index)

    def _on_zoom(self, label: str) -> None:
        self._zoom = label
        self._apply_view()
        self.fig.canvas.draw_idle()

    def _lag_handler(self, name: str):
        """Radio handler of one side sensor's "frame" choice."""
        def handler(label: str) -> None:
            lag = 0 if label == "same trigger" else int(label)
            if (name, lag) not in self._partners:
                self._partners[(name, lag)] = self._sensors[name].pairing.lagged(lag)
            self._lag[name] = lag
            self._show(self._index)
        return handler

    def _on_key(self, event) -> None:
        if event.key in KEY_STEPS:
            self._slider.set_val(int(np.clip(self._index + KEY_STEPS[event.key], 0, self._n - 1)))
        elif event.key == OUTLINE_KEY:
            self._outline_on = not self._outline_on
            self._show(self._index)
        elif event.key == INFO_KEY:
            self._toggle_info()

    def _toggle_info(self, event: object = None) -> None:
        """Button / key handler: show or hide the run's numbers. The first call works them out, which merges
        the whole run (about 10 s; a note stands in the box meanwhile)."""
        if self._info_lines is None:
            self._info_box.set_text("merging the whole run (about 10 s) …")
            self._info_box.set_visible(True)
            self.fig.canvas.draw()
            self.fig.canvas.flush_events()
            self._info_lines = self._run_info_lines()
            self._info_box.set_text("\n".join(self._info_lines))
        else:
            self._info_box.set_visible(not self._info_box.get_visible())
        self.fig.canvas.draw_idle()

    def _run_info_lines(self) -> list[str]:
        """The numbers of the whole run as text lines: per side sensor how it pairs and fits, then what the
        merge does over the run (`sensorMerge.merge_summary_lines`). Every profile is merged with the frames
        the merge pairs — as the run's three-sensor twin holds it — not with the frames chosen at the left."""
        lines = [f"{self._title or 'this run'} — the whole run, merged as its three-sensor twin holds it "
                 f"(button or key {INFO_KEY}: hide)"]
        for name, sensor in self._sensors.items():
            t, lag = sensor.transform, sensor.merge_lag
            where = "before" if lag < 0 else "after"
            paired = ("the same trigger's frame" if lag == 0 else f"the frame of the trigger {where}" if abs(lag) == 1
                      else f"the frame {abs(lag)} triggers {where}")
            measured = f"{sensor.frame_lag:+.2f} frames" if np.isfinite(sensor.frame_lag) else "not measured"
            lines.append(f"{name} sensor: a frame for {100.0 * sensor.pairing.paired_share:.2f} % of the triggers; "
                         f"merged with {paired} (measured lag {measured}); off the centre sensor by "
                         f"{t.top_residual * PROFILE_UNITS_TO_MM:.3f} mm on bead tops, "
                         f"{t.floor_residual * PROFILE_UNITS_TO_MM:.3f} mm on the floor")
        merged = merge_profiles(self._profiles, self._sensors)   # new profiles; freed again after the summary
        lines += merge_summary_lines(merged)
        return [part for line in lines for part in textwrap.wrap(line, INFO_WRAP, subsequent_indent="      ")]

    def _on_click(self, event) -> None:
        if event.inaxes is self.strip_ax and event.xdata is not None:
            self._slider.set_val(int(np.argmin(np.abs(self._time - event.xdata))))

    # ----------------------------------------------------------------------------------------- drawing
    def _apply_view(self) -> None:
        """Show the axes of the chosen view and set their limits (same scale on both axes of every panel)."""
        overlay = self._view == VIEWS[0]
        self.ax.set_visible(overlay)
        for axes in self._raw_axes:
            axes.set_visible(not overlay)
        _set_equal_limits(self.ax, *self._limits[self._zoom])
        for name, axes in zip(("centre", *self._sensors), self._raw_axes):
            _set_equal_limits(axes, *self._raw_limits[name])
        self.fig.canvas.draw_idle()

    def _side_points(self, name: str, row: int, raw: bool) -> "tuple[np.ndarray, np.ndarray] | None":
        """The side sensor's points for centre profile `row` — in the common frame, or raw — or None."""
        sensor = self._sensors[name]
        j = int(self._partners[(name, self._lag[name])][row])
        if j < 0:
            return None
        return sensor.frames.points(j) if raw else sensor.transform.apply(*sensor.frames.points(j))

    def _merged_text(self, index: int) -> str:
        """Merge profile `index` with the side frames shown, draw its outline (closed along z = 0, as the area
        is measured) and return the title's second line: the merged area against the top-down one."""
        p = self._profiles[index]
        merged = merge_profile(p, *(self._side_points(name, index, raw=False) if name in self._sensors else None
                                    for name in ("left", "right")))
        if merged is None:
            self._outline.set_data([], [])
            return "no bead in the centre profile"
        x, z = merged.outline
        if merged.lifted:   # a closed loop above the floor: it starts and ends at the same point
            self._outline.set_data(_mm(x), _mm(z))
        else:               # closed straight down to z = 0 at both ends and along the floor
            self._outline.set_data(_mm(np.concatenate([x, [x[-1], x[0], x[0]]])),
                                   _mm(np.concatenate([z, [0.0, 0.0, z[0]]])))
        area = _filament_area_shoelace(x, z) * UNITS2_TO_MM2
        top_down = _value(p, "areaShoelace", UNITS2_TO_MM2)
        share = f" = {100.0 * area / top_down:.0f} % of the top-down {top_down:.0f} mm²" if top_down > 0 else ""
        used = [name for name, on in (("left", merged.left_used), ("right", merged.right_used)) if on]
        notes = [f"side views used: {' + '.join(used) if used else 'none (top-down outline)'}"]
        if merged.lifted:
            notes.append("bead lifted off the floor")
        elif np.isfinite(merged.contact_width):
            notes.append(f"floor contact {merged.contact_width * PROFILE_UNITS_TO_MM:.1f} mm wide")
        return f"merged outline: area {area:.0f} mm²{share}   |   " + "   |   ".join(notes)

    def _show(self, index: int) -> None:
        """Draw profile `index`: the three sensors' points, the merged outline, the title, the strip cursor."""
        self._index = index
        p = self._profiles[index]
        raw = self._view != VIEWS[0]
        state = []
        if raw:
            centre = self._raw[index] if self._raw is not None else p
            self._raw_lines["centre"].set_data(_mm(centre.x), _mm(centre.z))
        else:
            self._lines["centre"].set_data(_mm(p.x), _mm(p.z))
        for name in self._sensors:
            points = self._side_points(name, index, raw)
            line = self._raw_lines[name] if raw else self._lines[name]
            line.set_data(*((_mm(points[0]), _mm(points[1])) if points is not None else ([], [])))
            lag = self._lag[name]
            state.append(f"{name} {'no frame' if points is None else 'ok'}{f' ({lag:+d})' if lag else ''}")
        text = (f"{self._title}   profile {index} of {self._n}   t = {self._time[index]:.2f} s   "
                f"belt {_text(_value(p, 'rollerbandSpeed'), 2)} m/s   "
                f"height {_text(_value(p, 'heightP95', PROFILE_UNITS_TO_MM), 1)} mm   "
                f"width {_text(_value(p, 'widthOuter', PROFILE_UNITS_TO_MM), 1)} mm   "
                f"area {_text(_value(p, 'areaShoelace', UNITS2_TO_MM2), 0)} mm²   |   {',  '.join(state)}")
        merged_text = self._merged_text(index)   # also draws the outline
        self._outline.set_visible(self._outline_on)
        self.fig.suptitle(f"{text}\n{merged_text}", fontsize=10, y=0.985)
        self._cursor.set_xdata([self._time[index], self._time[index]])
        self.fig.canvas.draw_idle()


def plot_sensor_overlay(profiles: list[profileData], sensors: dict[str, SideSensor],
                        raw: "list[profileData] | None" = None, title: str = "", start: "int | None" = None,
                        show: bool = True) -> plt.Figure:
    """Open the cross-section viewer of a three-sensor run (`SensorOverlayPlot`).

    Args:
        profiles: the run's levelled centre profiles WITH their points (the one-laser processed cache).
        sensors: its paired and aligned side sensors (`sensorMerge.load_aligned_sides`), index-aligned with
            `profiles`.
        raw: the same centre profiles before the levelling, for the "sensor frames" view (without it that view
            shows the levelled centre profile).
        title: shown before the profile's numbers, e.g. the run key.
        start: the profile shown first (default: the first one with a bead).
        show: call `plt.show()` before returning (set False for headless use).

    Returns the Figure. The slider, the radios and the keys need a GUI backend.
    """
    overlay = SensorOverlayPlot(profiles, sensors, raw=raw, title=title, start=start)
    overlay.fig._sensor_overlay = overlay  # keep the instance (and its widgets) alive
    if show:
        plt.show()
    return overlay.fig
