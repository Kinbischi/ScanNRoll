"""Preprocessing view with several runs: which layers are visible, and switching the run shown.

Only the visibility logic is exercised — with stand-in actors and no window, so no display is needed.
"""
from types import SimpleNamespace

import numpy as np

from profile3Dplotting import (
    SENSOR_CLOUD_COLOURS, SENSOR_LOAD_LABEL, SENSOR_NONE_LABEL, SENSOR_TINT_LAYER, SENSOR_VIEW_LAYERS,
    _PreprocessingRun, get_profile_points_for_plot, plottingClass,
)
from profilePointsClass import profileData


class _Actor:
    """Stand-in for a VTK actor: remembers whether it is shown."""

    def __init__(self) -> None:
        self.visible = True

    def SetVisibility(self, shown: bool) -> None:  # noqa: N802  (VTK's method name)
        self.visible = bool(shown)


def _view(runs: int = 2) -> "tuple[plottingClass, list[dict[str, _Actor]]]":
    """A plotter without a window holding `runs` runs of three layers: raw (off), filament (on) and body (off;
    while shown it replaces the filament). Returns it and, per run, its actors by layer."""
    view = object.__new__(plottingClass)  # no window: only the layer state is set up
    view.plotter = SimpleNamespace(render=lambda: None, add_text=lambda *args, **kwargs: SimpleNamespace(
        GetTextProperty=lambda: SimpleNamespace(SetJustificationToCentered=lambda: None)))
    actors = [{name: _Actor() for name in ("raw", "filament", "body")} for _ in range(runs)]
    view._layer_on = [False, True, False]
    view._layer_sets = [[{"actors": [a["raw"]], "covers": []}, {"actors": [a["filament"]], "covers": []},
                         {"actors": [a["body"]], "covers": [a["filament"]]}] for a in actors]
    view._layer_run = 0
    view._runs = [_PreprocessingRun(label=f"run{i}", material="X", bounds=(0, 1, 0, 1, 0, 1)) for i in range(runs)]
    view._run_index, view._run = 0, view._runs[0]
    view._apply_layer_visibility()
    return view, actors


def _shown(actors: dict[str, _Actor]) -> list[str]:
    return [name for name, actor in actors.items() if actor.visible]


def test_only_the_run_shown_has_visible_layers() -> None:
    view, (first, second) = _view()
    assert _shown(first) == ["filament"] and _shown(second) == []


def test_switching_the_run_keeps_the_layer_ticks() -> None:
    view, (first, second) = _view()
    view._layer_on[0] = True          # tick "raw"
    view._apply_layer_visibility()
    assert _shown(first) == ["raw", "filament"]
    view._show_layer_run(1)
    assert _shown(first) == [] and _shown(second) == ["raw", "filament"]
    assert view._run.label == "run1" and view._run_index == 1
    view._show_layer_run(5)           # no such run: nothing changes
    assert _shown(second) == ["raw", "filament"]


def test_a_layer_replaces_what_it_covers_in_the_run_shown_only() -> None:
    view, (first, second) = _view()
    view._layer_on[2] = True          # tick "body": it redraws the filament, which is hidden meanwhile
    view._apply_layer_visibility()
    assert _shown(first) == ["body"] and _shown(second) == []
    view._show_layer_run(1)
    assert _shown(first) == [] and _shown(second) == ["body"]


# --- a three-sensor twin: points by sensor ---------------------------------------------------------------------
class _ColouredActor(_Actor):
    """Stand-in actor that also remembers its colour (as a VTK actor's property does)."""

    def __init__(self, colour: tuple) -> None:
        super().__init__()
        self.colour = colour

    def GetProperty(self) -> "_ColouredActor":  # noqa: N802  (VTK's method name)
        return self

    def SetColor(self, red: float, green: float, blue: float) -> None:  # noqa: N802
        self.colour = (red, green, blue)

    def GetColor(self) -> tuple:  # noqa: N802
        return self.colour


def test_the_sensor_tick_recolours_the_points_in_place() -> None:
    brown, blue = (0.55, 0.27, 0.07), (0.12, 0.47, 0.71)
    floor = _ColouredActor(brown)
    view = object.__new__(plottingClass)
    view._layer_on = [True, False]                      # "floor" shown, "by sensor" not ticked
    view._layer_sets = [[{"actors": [floor], "covers": [], "tints": []},
                         {"actors": [], "covers": [], "tints": [(floor, brown, blue)]}]]
    view._layer_run = 0
    view._apply_layer_visibility()
    assert floor.visible and floor.colour == brown
    view._layer_on[1] = True                            # tick "by sensor": the same actor, in its sensor's colour
    view._apply_layer_visibility()
    assert floor.visible and floor.colour == blue
    view._layer_on[1] = False
    view._apply_layer_visibility()
    assert floor.colour == brown


def test_points_can_be_drawn_by_their_sensor() -> None:
    twin = profileData("twin", np.arange(6.0), np.array([0.0, 5.0, 9.0, 9.0, 5.0, 0.0]))
    twin.floorMask = np.array([True, False, False, False, False, True])
    twin.pointSensor = np.array([2, 2, 0, 0, 1, 1], dtype=np.uint8)   # right, centre, left along the outline
    one_laser = profileData("one", np.arange(3.0), np.zeros(3))
    for code, count in ((0, 2), (1, 2), (2, 2)):
        drawn = get_profile_points_for_plot([twin, one_laser], sensor=code)
        assert [len(points) for points in drawn] == [count, 0]        # a one-laser profile has no such points
    left_filament = get_profile_points_for_plot([twin], category="profile", sensor=1)[0]
    assert left_filament.tolist() == [[4.0, 5.0, 0.0]]                # sensor and floor / filament apply together
    assert len(get_profile_points_for_plot([twin])[0]) == 6           # no sensor asked for: every point, as before


# --- three-sensor captures: one layer per sensor with everything it sees, loaded on request -----------------------
class _Widget:
    """Stand-in for a VTK checkbox button (and its representation): shown or not, ticked or not, clickable or not."""

    def __init__(self) -> None:
        self.shown, self.state, self.clickable = True, 0, True

    def GetRepresentation(self) -> "_Widget":  # noqa: N802  (VTK's method name)
        return self

    def SetVisibility(self, shown: bool) -> None:  # noqa: N802
        self.shown = bool(shown)

    def SetState(self, state: int) -> None:  # noqa: N802
        self.state = state

    def On(self) -> None:  # noqa: N802
        self.clickable = True

    def Off(self) -> None:  # noqa: N802
        self.clickable = False


class _Label:
    """Stand-in for a text actor."""

    def __init__(self, text: str = "") -> None:
        self.shown, self.text = True, text

    def SetVisibility(self, shown: bool) -> None:  # noqa: N802
        self.shown = bool(shown)

    def SetInput(self, text: str) -> None:  # noqa: N802
        self.text = text


BROWN, GREEN = (0.55, 0.27, 0.07), (0.0, 0.5, 0.0)


def _rgb(name: str) -> tuple:
    import pyvista as pv

    return pv.Color(SENSOR_CLOUD_COLOURS[name]).float_rgb


def _sensor_view(twin: bool = True) -> "tuple[plottingClass, dict, list]":
    """A view without a window holding two runs of six layers — the three sensor-view layers (empty until loaded),
    floor and filament, and "by sensor" — with the button that loads the sensor views. The first run is a
    three-sensor twin (its floor is one part per sensor, as a twin is drawn) or, with `twin=False`, a one-laser
    run (one floor, one filament cloud; "by sensor" has nothing to recolour); the second run has no side sensors.
    Returns it, the first run's own actors by name, and the list of keys the loader was asked for."""
    asked: list[str] = []
    view = object.__new__(plottingClass)
    view.plotter = SimpleNamespace(render=lambda: None, camera_position="camera", add_text=lambda *a, **k: (
        SimpleNamespace(GetTextProperty=lambda: SimpleNamespace(SetJustificationToCentered=lambda: None))))
    view._layer_labels = [*SENSOR_VIEW_LAYERS.values(), "floor", "filament", SENSOR_TINT_LAYER]
    view._layer_on = [False, False, False, True, True, False]
    own: dict = {}
    view._layer_sets = []
    for run in range(2):
        if twin:
            parts = {name: _ColouredActor(BROWN) for name in ("centre", "left", "right")}
            floor, tints = list(parts.values()), [(actor, BROWN, _rgb(name)) for name, actor in parts.items()]
        else:
            parts = {"floor": _ColouredActor(BROWN)}
            floor, tints = [parts["floor"]], []
        parts["filament"] = _ColouredActor(GREEN)
        if run == 0:
            own = parts
        empty = [{"actors": [], "covers": [], "tints": []} for _ in SENSOR_VIEW_LAYERS]
        view._layer_sets.append([*empty, {"actors": floor, "covers": [], "tints": []},
                                 {"actors": [parts["filament"]], "covers": [], "tints": []},
                                 {"actors": [], "covers": [], "tints": tints}])
    view._layer_run = 0
    view._runs = [_PreprocessingRun(label=f"run{i}", material="X", bounds=(0, 1, 0, 1, 0, 1),
                                    path_points=[f"path{i}"], rotations=[f"tilt{i}"]) for i in range(2)]
    view._run_index, view._run = 0, view._runs[0]
    view._toggle_buttons = [_Widget() for _ in view._layer_labels]
    view._toggle_labels = [_Label(label) for label in view._layer_labels]
    view._sensor_button, view._sensor_label = _Widget(), _Label(SENSOR_LOAD_LABEL)
    view._sensor_point_step = 2

    def sensor_views(key: str) -> "dict | None":
        asked.append(key)
        if key != "run0":
            return None
        sides = {"left": ["left profiles"], "right": ["right profiles"]}
        return {"centre": ["centre profiles"], **sides} if twin else sides

    view._sensor_views = sensor_views
    view.plot = lambda profiles, subject, colour, **step: _ColouredActor((0.0, 0.0, 0.0))
    view._update_sensor_controls()
    view._apply_layer_visibility()
    return view, own, asked


def test_the_sensor_ticks_stand_behind_a_load_button() -> None:
    view, _, asked = _sensor_view()
    for j in range(3):                                           # the three sensor ticks: not there yet
        assert not view._toggle_buttons[j].shown and not view._toggle_buttons[j].clickable
        assert not view._toggle_labels[j].shown
    assert view._sensor_button.shown and view._sensor_button.clickable
    assert view._sensor_label.shown and view._sensor_label.text == SENSOR_LOAD_LABEL
    assert view._toggle_buttons[3].shown and asked == []         # the other ticks are there; nothing is read yet


def test_the_button_loads_the_sensor_views_of_the_run_shown() -> None:
    view, _, asked = _sensor_view()
    view._load_sensor_views(True)                                # the button
    assert asked == ["run0"] and view._runs[0].sensor_views is True
    assert view.pathPoints == ["path0"] and view.rotation_matrices == ["tilt0"]   # drawn along this run's path
    assert view.plotter.camera_position == "camera"                               # the view does not jump
    layers = view._layer_sets[0]
    assert [len(layers[j]["actors"]) for j in range(3)] == [1, 1, 1]              # centre, left, right: a cloud each
    assert view._layer_on[:3] == [True, True, True]
    assert all(layers[j]["actors"][0].visible for j in range(3))
    # the three ticks take the button's place, ticked
    assert all(view._toggle_buttons[j].shown and view._toggle_buttons[j].state == 1 for j in range(3))
    assert all(view._toggle_labels[j].shown for j in range(3))
    assert not view._sensor_button.shown and not view._sensor_button.clickable and not view._sensor_label.shown
    view._load_sensor_views(True)                                # a second press loads nothing again
    assert asked == ["run0"]
    view._make_toggle_callback(1)(False)                         # the left tick hides its layer, like any layer
    assert not layers[1]["actors"][0].visible and layers[2]["actors"][0].visible


def test_a_twins_merged_points_take_their_sensors_colour_while_that_sensor_is_shown() -> None:
    view, own, _ = _sensor_view()
    view._load_sensor_views(True)
    assert [own[name].colour for name in ("centre", "left", "right")] == [_rgb("centre"), _rgb("left"), _rgb("right")]
    view._make_toggle_callback(1)(False)                         # "left sensor" hidden: its merged points are brown again
    assert own["left"].colour == BROWN and own["centre"].colour == _rgb("centre")
    view._make_toggle_callback(5)(True)                          # "by sensor" recolours them as before
    assert own["left"].colour == _rgb("left")
    view._make_toggle_callback(1)(True)                          # both ticked: still the sensor's colour ...
    view._make_toggle_callback(5)(False)                         # ... and it stays while one of them is on
    assert own["left"].colour == _rgb("left")
    for j in range(3):
        view._make_toggle_callback(j)(False)
    assert [own[name].colour for name in ("centre", "left", "right")] == [BROWN, BROWN, BROWN]
    assert own["filament"].colour == GREEN                       # (a twin's filament parts are tinted the same way)


def test_a_one_laser_runs_own_cloud_is_the_centre_sensors_view() -> None:
    view, own, _ = _sensor_view(twin=False)
    view._load_sensor_views(True)
    layers = view._layer_sets[0]
    assert layers[0]["actors"] == [] and len(layers[1]["actors"]) == 1 and len(layers[2]["actors"]) == 1
    assert view._layer_on[:3] == [True, True, True] and view._toggle_buttons[0].shown
    # "centre sensor" adds no points: it colours the run's own floor and filament
    assert own["floor"].colour == _rgb("centre") and own["filament"].colour == _rgb("centre")
    view._make_toggle_callback(0)(False)
    assert own["floor"].colour == BROWN and own["filament"].colour == GREEN
    assert own["floor"].visible and own["filament"].visible


def test_the_sensor_views_are_loaded_per_run() -> None:
    view, _, asked = _sensor_view()
    view._load_sensor_views(True)
    view._show_layer_run(1)                                      # the other run: not loaded, the button is back
    assert view._sensor_button.shown and view._sensor_label.text == SENSOR_LOAD_LABEL
    assert not view._toggle_buttons[0].shown
    assert not view._layer_sets[0][1]["actors"][0].visible       # the first run's sensor layers went with their run
    view._load_sensor_views(True)                                # this run has no side sensors
    assert asked == ["run0", "run1"] and view._runs[1].sensor_views is False
    assert not view._sensor_button.shown and view._sensor_label.shown and view._sensor_label.text == SENSOR_NONE_LABEL
    assert view._layer_sets[1][1]["actors"] == []
    view._show_layer_run(0)                                      # back: its ticks are there, nothing is read again
    assert view._toggle_buttons[0].shown and view._toggle_buttons[0].state == 1 and not view._sensor_label.shown
    assert asked == ["run0", "run1"] and view._layer_sets[0][1]["actors"][0].visible


def test_sensor_views_that_cannot_be_loaded_leave_the_button() -> None:
    view, _, _ = _sensor_view()

    def broken(key: str) -> None:
        raise OSError("the raw capture is not there")

    view._sensor_views = broken
    view._load_sensor_views(True)
    assert view._runs[0].sensor_views is None and view._sensor_button.shown and view._sensor_button.state == 0
    assert "could not be loaded" in view._sensor_label.text
