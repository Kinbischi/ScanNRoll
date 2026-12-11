"""Preprocessing view with several runs: which layers are visible, and switching the run shown.

Only the visibility logic is exercised — with stand-in actors and no window, so no display is needed.
"""
from types import SimpleNamespace

from profile3Dplotting import _PreprocessingRun, plottingClass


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
