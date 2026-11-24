"""Heat map with several runs: the pure helpers behind the run switch (no window, no rendering).

Synthetic profiles only — no data folder, sensor or display needed.
"""
import numpy as np

from profile3Dplotting import (
    PATH_STRAIGHT_LENGTH, _path_and_rotations, _rank01, _shared_clim, _split_runs, _union_bounds,
)
from profilePointsClass import profileData


def _run(key: "str | None", n: int, speed: float, start_s: float = 0.0) -> list[profileData]:
    """`n` profiles of one run, scanned at 100 Hz at a constant belt speed, tagged with the run key."""
    profiles = []
    for i in range(n):
        p = profileData(f"profile_{i:06d}", np.zeros(1), np.zeros(1))
        p.rollerbandSpeed, p.sensorTime, p.experiment = speed, start_s + i / 100.0, key
        profiles.append(p)
    return profiles


def test_runs_are_split_at_the_tag_change_and_an_untagged_list_is_one_run() -> None:
    a, b, c = _run("A", 30, 0.1), _run("B", 50, 0.1, 3600.0), _run("C", 20, 0.1, 7200.0)
    assert [len(run) for run in _split_runs(a + b + c)] == [30, 50, 20]
    assert _split_runs(a + b + c)[1][0] is b[0]
    assert [len(run) for run in _split_runs(_run(None, 40, 0.1))] == [40]


def test_every_run_is_laid_out_from_the_origin() -> None:
    a, b = _run("A", 300, 0.1), _run("B", 200, 0.2, 3600.0)
    points, rotations = _path_and_rotations(a + b, PATH_STRAIGHT_LENGTH)
    assert len(points) == len(rotations) == 500
    assert np.allclose(points[0], 0.0) and np.allclose(points[300], 0.0)       # both runs start at the origin
    alone, _ = _path_and_rotations(b, PATH_STRAIGHT_LENGTH)
    assert all(np.array_equal(p, q) for p, q in zip(points[300:], alone))        # run B lies as it would alone
    assert points[299][2] > 0.0 and points[499][2] > points[299][2]              # 0.2 m/s gets further in 2 s than 0.1 m/s in 3 s


def test_shared_colour_range_is_the_union_of_the_runs_ranges() -> None:
    run_a = {"area": {"linear": [1.0, 250.0], "log": [1.0, 250.0], "clip": [20.0, 240.0], "rank": [0.0, 1.0]},
             "neck": {"linear": [0.0, 1.0], "log": None, "clip": [0.0, 1.0], "rank": [0.0, 1.0]}}
    run_b = {"area": {"linear": [3.0, 900.0], "log": [3.0, 900.0], "clip": [15.0, 300.0], "rank": [0.0, 1.0]},
             "neck": {"linear": None, "log": None, "clip": None, "rank": [0.0, 1.0]}}
    shared = _shared_clim([run_a, run_b])
    assert shared["area"]["linear"] == [1.0, 900.0] and shared["area"]["clip"] == [15.0, 300.0]
    assert shared["area"]["rank"] == [0.0, 1.0]
    assert shared["neck"]["linear"] == [0.0, 1.0]      # run B has no range of its own: run A's stands
    assert shared["neck"]["log"] is None               # no run has one
    assert _shared_clim([run_a]) == run_a              # one run: its own ranges, unchanged


def test_rank_over_the_drawn_profiles_equals_rank_over_their_points() -> None:
    # A feature is one value per profile, so the dense rank of the per-point values (what the heat map
    # used to store) is the per-profile rank of the profiles drawn, repeated over their points.
    rng = np.random.default_rng(0)
    values = np.round(rng.normal(size=40), 1)            # per profile, with ties
    values[[3, 17]] = np.nan
    points_of = rng.integers(0, 6, size=40)              # points each profile keeps (0 = not drawn)
    index = np.repeat(np.arange(40), points_of)
    drawn = np.unique(index)
    table = np.full(40, np.nan)
    table[drawn] = _rank01(values[drawn])
    assert np.array_equal(table[index], _rank01(values[index]), equal_nan=True)


def test_union_bounds_encloses_every_box() -> None:
    assert _union_bounds([(0, 1, 0, 2, -1, 3), (-5, 0.5, 1, 9, 0, 1)]) == (-5, 1, 0, 9, -1, 3)
