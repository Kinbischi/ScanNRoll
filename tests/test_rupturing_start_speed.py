"""Rupturing start speed: the belt speed from which on the filament ruptures regularly (stepwise plot).

Synthetic profiles only — no data folder, sensor or display needed (matplotlib draws off-screen).
"""
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pytest  # noqa: E402

from featurePlcTrends import FeaturePlcPlot, rupturing_start_speed  # noqa: E402
from profilePointsClass import profileData  # noqa: E402

RATE_HZ = 100.0
BREAKING = [True] * 40 + [False] * 10  # the filament pattern of a breaking zone: a gap every 50 profiles


# --- the rule ---------------------------------------------------------------------------------------------
def test_lies_between_the_last_continuous_and_the_first_breaking_level() -> None:
    value, lower, upper = rupturing_start_speed(np.array([0.07, 0.10, 0.11, 0.12]), np.array([0.0, 0.06, 0.97, 1.0]))
    assert (lower, upper) == (0.10, 0.11)
    assert value == pytest.approx(0.10 + (0.5 - 0.06) / (0.97 - 0.06) * 0.01)  # where the share reaches 50 %


def test_the_order_of_the_levels_does_not_matter() -> None:
    levels, shares = np.array([0.12, 0.07, 0.11, 0.10]), np.array([1.0, 0.0, 0.97, 0.06])
    assert rupturing_start_speed(levels, shares) == rupturing_start_speed(np.sort(levels), shares[np.argsort(levels)])


def test_none_where_the_levels_do_not_bracket_it() -> None:
    assert rupturing_start_speed(np.array([0.1, 0.2]), np.array([0.0, 0.2])) is None  # never breaking: not reached
    assert rupturing_start_speed(np.array([0.1, 0.2]), np.array([0.8, 1.0])) is None  # breaking from the lowest level
    assert rupturing_start_speed(np.array([0.1]), np.array([0.0])) is None            # one level
    assert rupturing_start_speed(np.array([]), np.array([])) is None


def test_a_continuous_level_higher_up_moves_it_above_that_level() -> None:
    # breaking at 0.10 (e.g. a start-up), continuous again at 0.11, breaking from 0.12 on: "from which on"
    value, lower, upper = rupturing_start_speed(np.array([0.10, 0.11, 0.12, 0.13]), np.array([0.9, 0.1, 0.9, 1.0]))
    assert (lower, upper) == (0.11, 0.12)
    assert value == pytest.approx(0.115)


# --- in the stepwise plot -----------------------------------------------------------------------------------
def _run(key: "str | None", material: "str | None", start_s: float,
         stretches: list[tuple[float, int, int]]) -> list[profileData]:
    """One capture scanned at RATE_HZ. Each stretch = (belt speed m/s, profiles in a continuous zone, profiles in
    a breaking zone): first unbroken filament flagged continuous, then filament with a gap every 50 profiles
    flagged breaking. The mixing speed follows the belt speed (a second stepwise channel)."""
    profiles = []
    for speed, continuous, breaking in stretches:
        flags = [(True, True)] * continuous + [(BREAKING[k % len(BREAKING)], False) for k in range(breaking)]
        for filament, zone in flags:
            i = len(profiles)
            p = profileData(f"profile_{i:06d}", np.zeros(1), np.zeros(1))
            p.rollerbandSpeed = p.rollerbandSpeedAtScan = speed  # a sensor right at the nozzle: scan = deposition
            p.printHeadMixxingSpeed = 1000.0 * speed
            p.sensorTime = p.arrivalTime = p.depositionTime = start_s + i / RATE_HZ
            p.isSegment, p.isContinuousZone, p.experiment, p.material = filament, zone, key, material
            profiles.append(p)
    return profiles


def _plot(profiles: list[profileData]) -> FeaturePlcPlot:
    """The stepwise plot of breakDensity vs the belt speed (and the mixing speed), drawn off-screen."""
    return FeaturePlcPlot(profiles, kind="stepwise", features=("breakDensity",),
                          channels=("rollerbandSpeed", "printHeadMixxingSpeed"), initial_feature="breakDensity")


def _dashed_lines(ax: plt.Axes) -> int:
    """Number of dashed lines on `ax` (the rupturing start lines are the only dashed ones)."""
    return sum(line.get_linestyle() == "--" for line in ax.lines)


def test_one_run_continuous_then_breaking() -> None:
    plot = _plot(_run("A", "X", 0.0, [(0.1, 2000, 0), (0.2, 0, 2000)]))  # 20 s each
    (found,) = plot.rupturing_start_speeds().values()
    assert found == pytest.approx((0.15, 0.1, 0.2))  # share 0 at 0.1 and 1 at 0.2: half way
    assert _dashed_lines(plot.ax) == 1               # drawn on the plot
    plot._on_zone("breaking")                        # the zone choice does not move it
    assert plot.rupturing_start_speeds() == {"X": pytest.approx((0.15, 0.1, 0.2))}
    plt.close("all")


def test_a_partly_breaking_level_pulls_it_towards_that_level() -> None:
    plot = _plot(_run("A", "X", 0.0, [(0.1, 1500, 500), (0.2, 0, 2000)]))  # a quarter of the 0.1 belt breaks
    value, lower, upper = plot.rupturing_start_speeds()["X"]
    assert (lower, upper) == (0.1, 0.2)
    assert value == pytest.approx(0.1 + (0.5 - 0.25) / (1.0 - 0.25) * 0.1, abs=2e-3)
    plt.close("all")


def test_not_defined_on_another_channel_and_none_without_a_breaking_level() -> None:
    plot = _plot(_run("A", "X", 0.0, [(0.1, 2000, 0), (0.2, 0, 2000)]))
    plot._on_channel("printHeadMixxingSpeed")
    assert plot.rupturing_start_speeds() == {"X": None} and _dashed_lines(plot.ax) == 0
    plt.close("all")
    never = _plot(_run("A", "X", 0.0, [(0.1, 2000, 0), (0.2, 2000, 0)]))  # continuous at every level
    assert never.rupturing_start_speeds() == {"X": None} and _dashed_lines(never.ax) == 0
    plt.close("all")


def test_a_runs_last_piece_still_counts_for_the_rupturing_start() -> None:
    # 6 s (1.2 m) at 0.2 m/s: one piece, the run's last — no datapoint of the break features, but belt all the same
    plot = _plot(_run("A", "X", 0.0, [(0.1, 2000, 0), (0.2, 0, 600)]))
    assert {lv for lv, _, _ in plot._break_pieces("rollerbandSpeed")} == {0.1}
    assert plot.rupturing_start_speeds()["X"] == pytest.approx((0.15, 0.1, 0.2))
    plt.close("all")


def test_groups_follow_the_compare_mode() -> None:
    a = _run("A", "X", 0.0, [(0.1, 2000, 0), (0.2, 0, 2000)])
    b = _run("B", "Y", 3600.0, [(0.1, 2000, 0), (0.2, 2000, 0), (0.3, 0, 2000)])
    c = _run("C", "X", 7200.0, [(0.1, 1500, 500), (0.2, 0, 2000)])
    plot = _plot(a + b + c)
    by_material = plot.rupturing_start_speeds()  # the default mode: the runs of a material pooled
    assert list(by_material) == ["X", "Y"]
    # X at 0.1 m/s: 2 m continuous (A) + 1.5 m continuous and 0.5 m breaking (C) -> share 0.125
    assert by_material["X"][0] == pytest.approx(0.1 + (0.5 - 0.125) / (1.0 - 0.125) * 0.1, abs=2e-3)
    assert by_material["Y"] == pytest.approx((0.25, 0.2, 0.3))
    assert _dashed_lines(plot.ax) == 2  # one line per group in the overlay
    plot._on_compare("run")
    by_run = plot.rupturing_start_speeds()
    assert list(by_run) == ["A", "B", "C"]
    assert by_run["A"] == pytest.approx((0.15, 0.1, 0.2)) and by_run["B"] == pytest.approx((0.25, 0.2, 0.3))
    assert by_run["C"][0] == pytest.approx(0.1 + (0.5 - 0.25) / (1.0 - 0.25) * 0.1, abs=2e-3)
    plot._on_layout("panels")           # one line in each group's panel
    assert [_dashed_lines(panel) for panel in plot._panel_axes] == [1, 1, 1]
    plot._on_layout("overlay")
    plt.close("all")
