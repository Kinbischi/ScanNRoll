"""Several runs in one list: nothing measured along the profile sequence may reach across a run change.

Synthetic profiles only — no data folder, sensor or display needed.
"""
import h5py
import matplotlib

matplotlib.use("Agg")  # the stepwise plot draws off-screen

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pytest  # noqa: E402

from featurePlcTrends import FeaturePlcPlot  # noqa: E402
from profileLoading import load_profiles, save_profiles  # noqa: E402
from profilePointsClass import profileData  # noqa: E402
from profileProcessingAlgorithms import (  # noqa: E402
    _contiguous_runs, capture_ids, channel_levels, profile_advance_distances,
)

RATE_HZ = 100.0


def _run(key: str, start_s: float, speeds: list[tuple[float, float]], segment: list[bool]) -> list[profileData]:
    """One capture: `speeds` = [(belt speed, seconds held), ...]; `segment` = per-profile filament flag.
    Scanned at RATE_HZ from `start_s`; tagged with the run key (None = untagged)."""
    speed = np.concatenate([np.full(int(round(seconds * RATE_HZ)), v) for v, seconds in speeds])
    assert len(segment) == speed.size
    profiles = []
    for i, (v, is_segment) in enumerate(zip(speed, segment)):
        p = profileData(f"profile_{i:06d}", np.zeros(1), np.zeros(1))
        p.rollerbandSpeed = p.rollerbandSpeedAtScan = float(v)   # a sensor right at the nozzle: scan = deposition
        p.isSegment = bool(is_segment)
        p.sensorTime = p.arrivalTime = p.depositionTime = start_s + i / RATE_HZ
        p.experiment = key
        profiles.append(p)
    return profiles


def _two_runs() -> tuple[list[profileData], list[profileData]]:
    """Run A: 20 s at 0.1 m/s then 3 s at 0.2 m/s, ending in a gap (no filament) of 1 s.
    Run B, an hour later: 3 s at 0.2 m/s then 20 s at 0.1 m/s, starting with a gap of 1 s."""
    a_segment = [True] * 1000 + [False] * 200 + [True] * 1000 + [False] * 100
    b_segment = [False] * 100 + [True] * 1200 + [False] * 300 + [True] * 700
    return (_run("A", 0.0, [(0.1, 20.0), (0.2, 3.0)], a_segment),
            _run("B", 3600.0, [(0.2, 3.0), (0.1, 20.0)], b_segment))


def test_capture_ids_count_the_runs_and_an_untagged_list_is_one_capture() -> None:
    a, b = _two_runs()
    ids = capture_ids(a + b)
    assert np.all(ids[: len(a)] == 0) and np.all(ids[len(a):] == 1)
    assert np.all(capture_ids(_run(None, 0.0, [(0.1, 1.0)], [True] * 100)) == 0)
    assert capture_ids([]).size == 0


def test_no_belt_advance_from_one_run_to_the_next() -> None:
    a, b = _two_runs()
    pooled = profile_advance_distances(a + b)
    assert pooled[len(a)] == 0.0                                  # not an hour of belt travel
    assert np.array_equal(pooled[: len(a)], profile_advance_distances(a))
    assert np.array_equal(pooled[len(a):], profile_advance_distances(b))


def test_a_gap_or_segment_ends_where_its_run_ends() -> None:
    a, b = _two_runs()
    gap = np.array([not p.isSegment for p in a + b])
    assert len(_contiguous_runs(gap)) == 3                         # run A's closing gap + run B's opening gap merge
    split = _contiguous_runs(gap, capture_ids(a + b))
    assert len(split) == 4
    assert [int(r[0]) for r in split] == [1000, 2200, 2300, 3600]  # the merged one is cut at the run change
    assert split[1][-1] == len(a) - 1 and split[2][0] == len(a)


def test_a_speed_plateau_does_not_continue_into_the_next_run() -> None:
    a, b = _two_runs()
    pooled = channel_levels(a + b, "rollerbandSpeed")
    fast = np.array([p.rollerbandSpeed == 0.2 for p in a + b])     # 3 s at the end of A + 3 s at the start of B
    assert np.all(np.isnan(pooled[fast]))                          # held 3 s each: no level in either run
    assert np.all(pooled[~fast] == 0.1)
    separate = np.concatenate([channel_levels(a, "rollerbandSpeed"), channel_levels(b, "rollerbandSpeed")])
    assert np.array_equal(pooled, separate, equal_nan=True)


def test_runs_in_one_list_give_the_belt_pieces_of_the_single_runs() -> None:
    # both runs hold 0.1 m/s for 20 s with one break each; A ends in an empty gap and B starts with one — no
    # print, so neither a break nor belt length (`filament_span`), and the two never join into one gap. Each
    # print is 1.8 m = two pieces of 0.9 m; its break lies in the first (the last piece of a run is not counted)
    a = _run("A", 0.0, [(0.1, 20.0)], [True] * 800 + [False] * 200 + [True] * 800 + [False] * 200)
    b = _run("B", 3600.0, [(0.1, 20.0)], [False] * 200 + [True] * 500 + [False] * 100 + [True] * 1200)
    density = {}
    for name, run in (("a", a), ("b", b), ("ab", a + b)):
        plot = FeaturePlcPlot(run, kind="stepwise", features=("breakDensity",), channels=("rollerbandSpeed",),
                              initial_feature="breakDensity")
        density[name] = plot._run_level_values("breakDensity", "rollerbandSpeed")[0][0.1]
    plt.close("all")
    assert density["a"] == density["b"] == pytest.approx([1 / 0.9], rel=0.01)   # one break in 0.9 m of counted belt
    assert density["ab"] == pytest.approx(density["a"] + density["b"])          # the same two pieces, nothing joined


def test_the_empty_belt_before_and_after_the_print_is_no_print() -> None:
    from profileProcessingAlgorithms import filament_span
    seg = np.array([False, True, False, True, False, False, True, True, False, True])
    printing = np.array([True] * 8 + [False, False])     # the last filament (index 9) is a blob after pump-off
    capture = np.array([0, 0, 0, 0, 0, 0, 1, 1, 1, 1])
    assert np.flatnonzero(filament_span(seg, printing, capture)).tolist() == [1, 2, 3, 6, 7]


def test_run_tags_are_not_stored_and_scalars_only_skips_the_points(tmp_path) -> None:
    profiles = []
    for i in range(5):
        p = profileData(f"profile_{i:06d}", np.arange(4.0), np.arange(4.0) * i)
        p.floorMask = np.array([True, False, False, True])
        p.widthOuter, p.rollerbandSpeed = 100.0 + i, 0.1
        p.experiment, p.material = "A", "W/C 1.375, VMA 0 %"
        profiles.append(p)
    path = str(tmp_path / "cache.h5")
    save_profiles(profiles, path, kind="processed")
    with h5py.File(path, "r") as f:
        assert "experiment" not in f["scalars"] and "material" not in f["scalars"]

    full = load_profiles(path)
    values_only = load_profiles(path, scalars_only=True)
    assert full[3].experiment is None and full[3].z.tolist() == [0.0, 3.0, 6.0, 9.0]
    assert [p.widthOuter for p in values_only] == [p.widthOuter for p in full]
    assert [p.name for p in values_only] == [p.name for p in full]
    assert values_only[3].x.size == 0 and values_only[3].z.size == 0 and values_only[3].floorMask is None


def test_segment_numbers_never_span_a_run_change() -> None:
    # the stepwise count strip counts the segments a level's profiles come from by these numbers
    from featurePlcTrends import _segment_ids
    seg = np.array([True, True, False, True, True, True])
    capture = np.array([0, 0, 0, 0, 1, 1])  # the last filament continues across the run change -> two segments
    assert _segment_ids(seg, capture).tolist() == [0, 0, -1, 1, 2, 2]
