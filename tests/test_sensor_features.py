"""The fields of a three-sensor twin in the existing plots: when the cells offer them, how the heat-map selector
shows them, and the selector panels of the 2D plots once the list gets longer.

Synthetic profiles only — no data folder, sensor or display needed (matplotlib draws off-screen).
"""
from dataclasses import fields

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from dataAnalysisSetup import PLC_FEATURES, sensor_features, sensor_view_loader  # noqa: E402
from featureComparison import FeatureComparisonPlot  # noqa: E402
from featurePlcTrends import DEFAULT_FEATURES, FeaturePlcPlot  # noqa: E402
from plcData import ALL_PLC_COLUMNS  # noqa: E402
from profile3Dplotting import (  # noqa: E402
    EXPANDER_GROUPS, FEATURE_DISPLAY, SENSOR_FEATURES, _selector_tokens, group_by_category, plottingClass,
)
from profilePointsClass import profileData  # noqa: E402

RATE_HZ = 100.0


def _run(seconds: float = 20.0, speed: float = 0.1) -> list[profileData]:
    """One capture at a constant belt speed, scanned at RATE_HZ: filament with one gap in the first metre."""
    count = int(round(seconds * RATE_HZ))
    profiles = []
    for i in range(count):
        p = profileData(f"profile_{i:06d}", np.zeros(1), np.zeros(1))
        p.rollerbandSpeed = p.rollerbandSpeedAtScan = speed      # a sensor right at the nozzle: scan = deposition
        p.sensorTime = p.arrivalTime = p.depositionTime = i / RATE_HZ
        p.isSegment = not 800 <= i < 1000
        p.widthOuter = 1600.0 + i % 7
        profiles.append(p)
    return profiles


def _label_gaps(panels: list) -> list[float]:
    """Per group of a selector panel: the distance between two neighbouring labels, in figure fractions."""
    gaps = []
    for boxes, keys in panels:
        height = boxes.ax.get_position().height
        ys = sorted(label.get_position()[1] for label in boxes.labels)
        gaps.append(height * (ys[1] - ys[0]) if len(keys) > 1 else height / 2.0)
    return gaps


def _label_sizes(panels: list) -> set[float]:
    return {label.get_fontsize() for boxes, _ in panels for label in boxes.labels}


def test_the_sensor_fields_are_profile_fields_the_plots_know() -> None:
    known = {f.name for f in fields(profileData)}
    assert set(SENSOR_FEATURES) <= known and set(SENSOR_FEATURES) <= set(FEATURE_DISPLAY)
    assert group_by_category(("widthOuter", *SENSOR_FEATURES)) == [("Geometry", ["widthOuter"]),
                                                                  ("Sensors", list(SENSOR_FEATURES))]


def test_the_cells_offer_the_sensor_fields_only_with_a_twin_among_the_runs() -> None:
    assert sensor_features(("Exp1Good",)) == ()
    assert sensor_features(("MayExp1", "Exp1Ok", "Exp1Good")) == ()
    assert sensor_features(("Exp1Good_3L",)) == SENSOR_FEATURES
    assert sensor_features(("Exp1Good", "Exp1Good_3L")) == SENSOR_FEATURES   # next to its one-laser run too


def test_the_sensor_view_button_is_offered_only_for_three_sensor_captures() -> None:
    assert sensor_view_loader(("MayExp1",)) is None                  # one sensor: no button in the 3D view
    loader = sensor_view_loader(("MayExp1", "Exp1Good"))             # nothing is read until it is called
    assert callable(loader) and loader("MayExp1") is None            # ... and a run without side sensors has none
    assert callable(sensor_view_loader(("Exp1Good_3L",)))


def test_the_heat_map_keeps_the_sensor_fields_behind_one_button() -> None:
    assert EXPANDER_GROUPS["mergeValues"] == SENSOR_FEATURES
    assert _selector_tokens(list(SENSOR_FEATURES)) == ["mergeValues"]
    assert _selector_tokens(["widthOuter", "contactWidth", "isLifted", "sideViews"]) == ["widthOuter", "mergeValues"]


def test_a_group_given_in_part_offers_only_the_members_given() -> None:
    view = object.__new__(plottingClass)   # no window: only the selector state
    view._feature_pointset = {"contactWidth": "profile", "isSegment": None}
    view._clouds = {"profile": object(), None: object()}   # the filament cloud and the all-points cloud exist
    assert view._member_shown("contactWidth")
    assert not view._member_shown("isLifted")      # not given — although a cloud is stored under None
    view._clouds = {None: object()}
    assert not view._member_shown("contactWidth")  # given, but its cloud was not built
    # the parent button picks the first member that can be shown, not the group's first member
    view._clouds = {"profile": object(), None: object()}
    view._group_current = {"mergeValues": SENSOR_FEATURES[0]}
    chosen: list[str] = []
    view._set_feature = chosen.append
    view._make_parent_callback("mergeValues")(True)
    assert chosen == ["contactWidth"]


def test_the_stepwise_panel_is_drawn_dense_only_with_the_longer_list() -> None:
    profiles = _run()
    usual = FeaturePlcPlot(profiles, kind="stepwise", features=PLC_FEATURES)
    longer = FeaturePlcPlot(profiles, kind="stepwise", features=PLC_FEATURES + SENSOR_FEATURES)
    assert _label_sizes(usual._show_groups) == {9.0} and _label_sizes(longer._show_groups) == {8.0}
    # dense: the labels are equally far apart in every group; as before: a short group's labels sit closer
    dense_gaps, usual_gaps = _label_gaps(longer._show_groups), _label_gaps(usual._show_groups)
    assert [keys for _, keys in longer._show_groups][2] == list(SENSOR_FEATURES)
    assert np.allclose(dense_gaps, dense_gaps[0])
    assert usual_gaps[-1] < 0.85 * usual_gaps[1]   # PLC (3 rows) against Segment (14 rows): 3/4 against 14/15
    # nothing leaves the panel's region: the lowest group ends where it did
    assert np.isclose(min(b.ax.get_position().y0 for b, _ in longer._show_groups),
                      min(b.ax.get_position().y0 for b, _ in usual._show_groups))
    plt.close("all")


def test_the_time_plot_panel_is_drawn_dense_only_with_the_longer_list() -> None:
    profiles = _run()
    usual = FeatureComparisonPlot(profiles, DEFAULT_FEATURES + ALL_PLC_COLUMNS, initial=("widthOuter",))
    longer = FeatureComparisonPlot(profiles, DEFAULT_FEATURES + SENSOR_FEATURES + ALL_PLC_COLUMNS,
                                   initial=("widthOuter",))
    assert _label_sizes(usual._show_groups) == {11.0} and _label_sizes(longer._show_groups) == {9.0}
    gaps = _label_gaps(longer._show_groups)
    assert np.allclose(gaps, gaps[0])
    for (show, _), (smooth, _) in zip(longer._show_groups, longer._smooth_groups):   # the two columns stay in step
        assert np.isclose(show.ax.get_position().y0, smooth.ax.get_position().y0)
        assert np.isclose(show.ax.get_position().height, smooth.ax.get_position().height)
    plt.close("all")


def test_a_feature_without_any_value_says_so_in_the_legend() -> None:
    plot = FeatureComparisonPlot(_run(), ("widthOuter", "areaSimpson"), initial=("widthOuter",))
    assert plot._label("areaSimpson") == "areaSimpson   no data"       # e.g. a twin: no Simpson area
    assert plot._label("widthOuter").startswith("widthOuter   scale[16-16.1 mm]")
    plt.close("all")
