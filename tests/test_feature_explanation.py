"""The explanation of the feature selected last: the texts, and the line that shows them in every plot.

Synthetic profiles only — no data folder, sensor or display needed (matplotlib draws off-screen).
"""
from types import SimpleNamespace

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from dataAnalysisSetup import HEATMAP_FEATURES, PLC_FEATURES  # noqa: E402
from featureComparison import ExplanationLine, FeatureComparisonPlot  # noqa: E402
from featurePlcTrends import DEFAULT_FEATURES, FeaturePlcPlot  # noqa: E402
from featureProportion import DISABLED, PROPORTION_SUBJECTS, FeatureProportionPlot  # noqa: E402
from plcData import ALL_PLC_COLUMNS  # noqa: E402
from profile3Dplotting import (  # noqa: E402
    _EXPLANATION_WRAP_3D, EXPLANATION_MAX_CHARS, FEATURE_DISPLAY, FEATURE_EXPLANATION, SENSOR_FEATURES,
    feature_explanation, plottingClass,
)
from profilePointsClass import profileData  # noqa: E402

RATE_HZ = 100.0


def _run(key: str = "A", material: str = "X", start_s: float = 0.0) -> list[profileData]:
    """One capture scanned at RATE_HZ: 10 s at 0.1 m/s, then 10 s at 0.2 m/s; filament in three kept segments per
    speed, with gaps between them; every segment a little wider and larger than the one before."""
    profiles = []
    for i in range(2000):
        p = profileData(f"profile_{i:06d}", np.zeros(1), np.zeros(1))
        p.rollerbandSpeed = p.rollerbandSpeedAtScan = 0.1 if i < 1000 else 0.2   # scan = deposition
        p.sensorTime = p.arrivalTime = p.depositionTime = start_s + i / RATE_HZ
        p.mortarPumpFlow, p.pressurePrintHead, p.printHeadTorque = 1.0, 0.1 + 0.01 * (i % 3), 1.0 + i / 2000.0
        p.isSegment = 50 <= i % 330 < 300
        p.isContinuousZone, p.experiment, p.material = False, key, material
        if p.isSegment:
            p.widthOuter, p.areaShoelace = 1600.0 + 60.0 * (i // 330) + i % 7, 2.0e6 + 250.0 * i
            p.segmentShapeStatus, p.segmentLength = 0.0, 25000.0
        profiles.append(p)
    return profiles


def _click(panels: list, name: str) -> None:
    """Tick `name` in a grouped check-box panel, as a mouse click does."""
    for boxes, names in panels:
        if name in names:
            boxes.set_active(names.index(name))
            return
    raise KeyError(name)


# --- the texts --------------------------------------------------------------------------------------------
def test_every_feature_a_plot_can_show_has_a_short_explanation() -> None:
    assert set(FEATURE_EXPLANATION) == set(FEATURE_DISPLAY)
    offered = {*PLC_FEATURES, *HEATMAP_FEATURES, *DEFAULT_FEATURES, *ALL_PLC_COLUMNS, *SENSOR_FEATURES,
               *PROPORTION_SUBJECTS}
    assert offered <= set(FEATURE_EXPLANATION)
    for feature, text in FEATURE_EXPLANATION.items():
        assert 0 < len(text) <= EXPLANATION_MAX_CHARS, feature
        assert text == text.strip() and not text.endswith("."), feature


def test_the_line_names_the_feature_and_is_empty_without_one() -> None:
    assert feature_explanation("widthOuter") == f"widthOuter — {FEATURE_EXPLANATION['widthOuter']}"
    assert feature_explanation(None) == "" and feature_explanation("noSuchFeature") == ""
    fig = plt.figure()
    line = ExplanationLine(fig, fig.add_axes((0.2, 0.2, 0.6, 0.6)))
    assert line.text == "" and line.feature is None            # hidden until a feature is given
    line.show("pressurePrintHead")
    assert line.text.startswith("pressurePrintHead — pressure in the print head") and line.feature == "pressurePrintHead"
    line.show("noSuchFeature")
    assert line.text == "" and line.feature is None
    plt.close("all")


def test_the_longest_explanation_stays_inside_every_figure_and_above_the_title() -> None:
    longest = max(FEATURE_EXPLANATION, key=lambda f: len(feature_explanation(f)))
    profiles = _run()
    plots = (FeatureComparisonPlot(profiles, ("widthOuter", "pressurePrintHead"), initial=("widthOuter",)),
             FeaturePlcPlot(profiles, kind="stepwise", features=("widthOuter",), channels=("rollerbandSpeed",),
                            initial_feature="widthOuter"),
             FeatureProportionPlot(profiles, x_terms=(("widthOuter", 1.0),), y_terms=(("rollerbandSpeed", 1.0),),
                                   subjects=("widthOuter", "rollerbandSpeed")))
    for plot in plots:
        plot.ax.set_title("a title above the plot", fontsize=12)
        plot._explain.show(longest)
        plot.fig.canvas.draw()
        renderer = plot.fig.canvas.get_renderer()
        box = plot._explain._text.get_window_extent(renderer)
        width, height = plot.fig.canvas.get_width_height()
        assert 0 <= box.x0 and box.x1 <= width and box.y1 <= height
        assert box.y0 > plot.ax.title.get_window_extent(renderer).y1      # it covers nothing: not even the title
    plt.close("all")


# --- which feature each plot explains: the one clicked last -------------------------------------------------
def test_the_time_plot_explains_the_feature_ticked_last() -> None:
    plot = FeatureComparisonPlot(_run(), ("widthOuter", "areaShoelace", "pressurePrintHead"), initial=("widthOuter",))
    assert plot._explain.feature == "widthOuter"
    _click(plot._show_groups, "pressurePrintHead")
    assert plot._explain.feature == "pressurePrintHead"
    _click(plot._show_groups, "areaShoelace")
    assert plot._explain.feature == "areaShoelace"
    _click(plot._show_groups, "areaShoelace")              # unticked: back to the one ticked before it
    assert plot._explain.feature == "pressurePrintHead"
    plot._smooth_groups[0][0].set_active(0)                 # the smooth column selects no feature
    assert plot._explain.feature == "pressurePrintHead"
    for name in ("pressurePrintHead", "widthOuter"):
        _click(plot._show_groups, name)
    assert plot._explain.text == ""                         # nothing shown: no line
    plt.close("all")


def test_the_stepwise_plot_explains_the_feature_or_the_channel_whichever_was_clicked_last() -> None:
    plot = FeaturePlcPlot(_run(), kind="stepwise", features=("widthOuter", "areaShoelace", "pressurePrintHead"),
                          channels=("rollerbandSpeed", "drawRatio"), initial_feature="widthOuter")
    assert plot._explain.feature == "widthOuter"
    plot._chan_radio.set_active(1)
    assert plot._explain.feature == "drawRatio"            # the x channel was picked last
    plot._stat_radio.set_active(1)                          # another control: the line stays
    assert plot._explain.feature == "drawRatio"
    _click(plot._show_groups, "pressurePrintHead")
    assert plot._explain.feature == "pressurePrintHead"
    _click(plot._show_groups, "pressurePrintHead")          # unticked: the feature still shown
    assert plot._explain.feature == "widthOuter"
    _click(plot._show_groups, "widthOuter")                 # no feature left: the x channel
    assert plot._explain.feature == "drawRatio"
    plt.close("all")


def test_the_compare_view_explains_the_one_feature_it_shows() -> None:
    profiles = _run("A", "X") + _run("B", "Y", 3600.0)
    plot = FeaturePlcPlot(profiles, kind="stepwise", features=("widthOuter", "areaShoelace"),
                          channels=("rollerbandSpeed",), initial_feature="widthOuter")
    _click(plot._show_groups, "areaShoelace")               # several groups: ticking a feature replaces the other
    assert [f for f in plot._features if plot._visible[f]] == ["areaShoelace"]
    assert plot._explain.feature == "areaShoelace"
    plt.close("all")


def test_the_continuous_plot_explains_the_x_subject_when_it_is_picked() -> None:
    plot = FeaturePlcPlot(_run(), kind="continuous", features=("widthOuter", "areaShoelace"),
                          channels=("pressurePrintHead", "printHeadTorque"), initial_feature="widthOuter",
                          initial_channel="pressurePrintHead")
    assert plot._explain.feature == "widthOuter"
    _click(plot._x_groups, "printHeadTorque")
    assert plot._channel == "printHeadTorque" and plot._explain.feature == "printHeadTorque"
    _click(plot._y_groups, "areaShoelace")
    assert plot._explain.feature == "areaShoelace"
    plt.close("all")


def test_the_proportionality_plot_explains_the_term_clicked_last() -> None:
    subjects = ("widthOuter", "areaShoelace", "rollerbandSpeed")
    plot = FeatureProportionPlot(_run(), x_terms=(("areaShoelace", 2.0),),
                                 y_terms=(("rollerbandSpeed", 1.0), ("widthOuter", 1.0)), subjects=subjects)
    assert plot._explain.feature == "rollerbandSpeed"       # at first: y, term 1
    plot._feature_radios[0].set_active(0)                    # x, term 1 -> widthOuter
    assert plot._explain.feature == "widthOuter"
    plot._power_radios[3].set_active(0)                      # the power of y, term 2: that term's feature
    assert plot._explain.feature == "widthOuter" and plot._y_terms[1][0] == "widthOuter"
    plot._feature_radios[2].set_active(1)                    # y, term 1 -> areaShoelace
    assert plot._explain.feature == "areaShoelace"
    plot._feature_radios[3].set_active(0)                    # y, term 2 switched off: the axis' first term
    assert plot._feature_radios[3].labels[0].get_text() == DISABLED and plot._explain.feature == "areaShoelace"
    plt.close("all")


# --- the heat map ---------------------------------------------------------------------------------------------
def test_the_heat_map_writes_the_explanation_under_the_title_and_only_changes_its_text() -> None:
    made: list[dict] = []
    shown: list[str] = []

    def add_text(text: str, **options) -> SimpleNamespace:
        made.append({"text": text, **options})
        shown.append(text)
        return SimpleNamespace(SetInput=shown.append, GetTextProperty=lambda: SimpleNamespace(
            SetJustificationToCentered=lambda: None, SetVerticalJustificationToTop=lambda: None))

    view = object.__new__(plottingClass)   # no window: only the state the explanation needs
    view.plotter = SimpleNamespace(add_text=add_text)
    view._runs, view._explanation_text, view._explanation_actor = [object()], None, None
    view._set_explanation("areaTopDown")
    assert len(made) == 1 and made[0]["viewport"] and made[0]["render"] is False
    assert "\n" in shown[-1] and max(len(line) for line in shown[-1].split("\n")) <= _EXPLANATION_WRAP_3D
    assert shown[-1].replace("\n", " ") == FEATURE_EXPLANATION["areaTopDown"]   # the title names the feature already
    view._set_explanation("areaTopDown")                 # unchanged: nothing is touched
    assert len(shown) == 1
    view._set_explanation("isLifted")                    # another feature: the same actor, a new text
    assert len(made) == 1 and shown[-1].replace("\n", " ") == FEATURE_EXPLANATION["isLifted"]
    one_run_top = made[0]["position"][1]
    view._runs, view._explanation_text, view._explanation_actor = [object(), object()], None, None
    view._set_explanation("isLifted")                    # several runs: below the line that names the run
    assert made[-1]["position"][1] < one_run_top
