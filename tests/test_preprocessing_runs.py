"""Preprocessing view with several runs: which layers are visible, and switching the run shown.

Only the visibility logic is exercised — with stand-in actors and no window, so no display is needed.
"""
from types import SimpleNamespace

import numpy as np

from profile3Dplotting import _PreprocessingRun, get_profile_points_for_plot, plottingClass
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
