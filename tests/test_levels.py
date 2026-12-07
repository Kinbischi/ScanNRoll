"""Speed levels: a stepwise channel's value counts as a level only where it is held (synthetic data)."""
import matplotlib

matplotlib.use("Agg")  # the stepwise plot draws off-screen

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from featurePlcTrends import FeaturePlcPlot  # noqa: E402
from profilePointsClass import profileData  # noqa: E402
from profileProcessingAlgorithms import MIN_LEVEL_DWELL_S, plateau_levels  # noqa: E402

RATE_HZ = 100.0


def _speed_series() -> tuple[np.ndarray, np.ndarray]:
    """20 s at 0.1, 20 s at 0.2, then a ramp-down 0.19 .. 0.01 in 0.1 s steps, then 10 s standing still."""
    pieces = [np.full(2000, 0.1), np.full(2000, 0.2)]
    pieces += [np.full(10, round(0.2 - 0.01 * k, 2)) for k in range(1, 20)]
    pieces.append(np.zeros(1000))
    speed = np.concatenate(pieces)
    return speed, np.arange(speed.size) / RATE_HZ


def test_held_values_are_levels_and_ramp_steps_are_not() -> None:
    speed, t = _speed_series()
    levels = plateau_levels(speed, t)
    assert set(np.unique(levels[np.isfinite(levels)])) == {0.0, 0.1, 0.2}
    assert np.all(levels[:2000] == 0.1) and np.all(levels[2000:4000] == 0.2)
    assert np.all(np.isnan(levels[4000:4190]))  # the whole ramp-down belongs to no level
    assert np.all(levels[4190:] == 0.0)         # standing still is held, so it is a level (callers drop idle)


def test_a_blip_inside_a_plateau_is_no_level_and_does_not_end_the_plateau_for_good() -> None:
    speed = np.full(3000, 0.1)
    speed[1500:1510] = 0.12  # 0.1 s blip
    levels = plateau_levels(speed, np.arange(3000) / RATE_HZ)
    assert np.all(np.isnan(levels[1500:1510]))
    assert np.all(levels[:1500] == 0.1) and np.all(levels[1510:] == 0.1)


def test_dwell_threshold_is_in_seconds_not_samples() -> None:
    short = int((MIN_LEVEL_DWELL_S - 1.0) * RATE_HZ)
    speed = np.concatenate([np.full(short, 0.3), np.full(2000, 0.1)])
    levels = plateau_levels(speed, np.arange(speed.size) / RATE_HZ)
    assert np.all(np.isnan(levels[:short]))
    slow_clock = np.arange(speed.size) / (RATE_HZ / 4)  # same samples, four times as far apart in time
    assert np.all(plateau_levels(speed, slow_clock)[:short] == 0.3)


def test_missing_values_and_missing_clock() -> None:
    speed = np.array([0.1, 0.1, np.nan, 0.1, 0.1])
    assert np.isnan(plateau_levels(speed, np.arange(5) * 10.0)[2])
    no_clock = plateau_levels(np.array([0.1, 0.2, 0.2]), np.full(3, np.nan))
    assert no_clock.tolist() == [0.1, 0.2, 0.2]  # no clock -> every value is a level


def test_values_are_grouped_after_rounding() -> None:
    speed = np.full(1000, 0.1) + np.tile([0.0, 1e-9], 500)  # float fuzz far below the rounding
    assert np.unique(plateau_levels(speed, np.arange(1000) / RATE_HZ)).tolist() == [0.1]


def test_break_pieces_lie_only_on_the_held_speeds() -> None:
    speed, t = _speed_series()
    profiles = []
    for i, (v, ti) in enumerate(zip(speed, t)):
        p = profileData(f"profile_{i:06d}", np.zeros(1), np.zeros(1))
        p.rollerbandSpeed = p.rollerbandSpeedAtScan = float(v)   # a sensor right at the nozzle: scan = deposition
        p.sensorTime = p.arrivalTime = p.depositionTime = float(ti)
        p.isSegment = True
        profiles.append(p)
    plot = FeaturePlcPlot(profiles, kind="stepwise", features=("breakDensity",), channels=("rollerbandSpeed",),
                          initial_feature="breakDensity")
    plt.close("all")
    pieces = plot._break_pieces("rollerbandSpeed")
    assert sorted({lv for lv, _, _ in pieces}) == [0.1, 0.2]  # no ramp steps, no idle
    metres = {lv: sum(float(plot._full_dist_m[idx].sum()) for level, idx, _ in pieces if level == lv)
              for lv in (0.1, 0.2)}
    assert abs(metres[0.1] - 2.0) < 0.01 and abs(metres[0.2] - 4.0) < 0.01  # 20 s at 0.1 and at 0.2 m/s
