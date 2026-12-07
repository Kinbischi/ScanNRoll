"""Which segments and gaps the 2D plots rest on (`analysis_runs`), the zone choice (all / continuous / breaking),
and the shape analysis's "continuous filament" sort-out. Synthetic profiles only — no data folder, sensor or
display needed.

The profiles are scanned at 100 Hz on a belt at 0.1 m/s, so each one advances the belt by 1 mm and the layouts
below read directly in mm.
"""
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from featurePlcTrends import FeaturePlcPlot  # noqa: E402
from profilePointsClass import profileData  # noqa: E402
from profileProcessingAlgorithms import (  # noqa: E402
    analysis_runs, continuous_zone_flags, printing_mask, run_in_zone, zone_mask,
)
from segmentShape import measure_segment_shape  # noqa: E402

KEPT, SHORT, CONTINUOUS, WIDTH = 0.0, 1.0, 2.0, 5.0  # segmentShapeStatus codes used below


def _run(pattern: list[tuple[bool, int, "float | None", bool]], key: str = "A") -> list[profileData]:
    """One capture laid out as [(filament?, length in mm, shape status, in a continuous zone?), ...], one profile
    per mm; every run carries its length like the pipeline broadcasts it (segmentLength / defectLength)."""
    profiles = []
    for filament, length, status, zone in pattern:
        for _ in range(length):
            i = len(profiles)
            p = profileData(f"profile_{i:06d}", np.zeros(1), np.zeros(1))
            p.rollerbandSpeed = p.rollerbandSpeedAtScan = 0.1   # scan = deposition (sensor at the nozzle)
            p.mortarPumpFlow = 1.0
            p.sensorTime = p.arrivalTime = p.depositionTime = i / 100.0
            p.isSegment, p.isContinuousZone, p.experiment = filament, zone, key
            p.segmentShapeStatus = status if filament else None
            p.segmentLength = length * 100.0 if filament else None  # profile units (0.01 mm)
            p.defectLength = None if filament else length * 100.0
            p.widthOuter = 1500.0 if filament else None
            profiles.append(p)
    return profiles


# lead-in | kept, breaking | gap | width change | gap | 2 m of continuous filament | occasional rupture |
# kept piece in the continuous zone | run-out
_LAYOUT = [(False, 50, None, False), (True, 100, KEPT, False), (False, 30, None, False), (True, 80, WIDTH, False),
           (False, 30, None, False), (True, 2000, CONTINUOUS, True), (False, 20, None, True),
           (True, 300, KEPT, True), (False, 100, None, False)]


def test_only_kept_segments_and_gaps_between_filament_count() -> None:
    profiles = _run(_LAYOUT)
    runs = analysis_runs(profiles, printing_mask(profiles))
    segments = [(int(idx[0]), idx.size, continuous) for idx, continuous in runs["segment"]]
    assert segments == [(50, 100, False), (2310, 300, True)]  # the sorted-out ones are gone, length and all
    gaps = [(int(idx[0]), idx.size, continuous) for idx, continuous in runs["gap"]]
    assert gaps == [(150, 30, False), (260, 30, False), (2290, 20, True)]  # no lead-in, no run-out; no length limit


def test_a_run_belongs_to_the_zone_most_of_its_profiles_lie_in() -> None:
    profiles = _run([(False, 10, None, False), (True, 100, KEPT, False), (False, 10, None, False)])
    for i in range(10, 70):      # 60 of the segment's 100 profiles in a continuous zone
        profiles[i].isContinuousZone = True
    (idx, continuous), = analysis_runs(profiles, printing_mask(profiles))["segment"]
    assert idx.size == 100 and continuous


def test_zone_choices() -> None:
    zone = np.array([True, False, True])
    assert zone_mask(zone, "all").tolist() == [True, True, True]
    assert zone_mask(zone, "continuous").tolist() == [True, False, True]
    assert zone_mask(zone, "breaking").tolist() == [False, True, False]
    assert [run_in_zone(True, c) for c in ("all", "continuous", "breaking")] == [True, True, False]
    assert [run_in_zone(False, c) for c in ("all", "continuous", "breaking")] == [True, False, True]


def test_shape_analysis_sorts_out_segments_in_a_continuous_zone_with_no_length_limit() -> None:
    # a 200 mm segment in a continuous zone, a 30 mm one in it, and a 1 m segment outside any zone
    profiles = _run([(False, 20, None, False), (True, 200, None, True), (False, 20, None, True),
                     (True, 30, None, True), (False, 20, None, False), (True, 1000, None, False),
                     (False, 20, None, False)])
    for p in profiles:
        if p.isSegment:  # a steady bead that never thins: its shape is measured, it just does not rupture
            p.areaShoelace, p.heightP95 = 2.0e6, 1300.0
    measure_segment_shape(profiles)
    status = [profiles[i].segmentShapeStatus for i in (20, 240, 290)]
    assert status == [CONTINUOUS, SHORT, 6.0]  # 6 = analysed, ended thick: a long segment alone is no reason


def test_the_zone_choice_narrows_the_stepwise_plot() -> None:
    profiles = _run([(False, 20, None, False)] + [(True, 100, KEPT, False), (False, 30, None, False)] * 6
                    + [(True, 300, KEPT, True), (False, 20, None, True), (True, 300, KEPT, True),
                       (False, 20, None, False)])
    plot = FeaturePlcPlot(profiles, kind="stepwise", features=("segmentLength", "widthOuter"),
                          channels=("rollerbandSpeed",), initial_feature="segmentLength")
    plt.close("all")
    lengths = {}
    for choice in ("all", "continuous", "breaking"):
        plot._zone = choice
        per_level, _ = plot._run_level_values("segmentLength", "rollerbandSpeed")
        lengths[choice] = sorted(per_level.get(0.1, []))
    assert lengths["breaking"] == [100.0] * 6 and lengths["continuous"] == [300.0, 300.0]
    assert lengths["all"] == sorted(lengths["breaking"] + lengths["continuous"])
    # per-profile features: only the shown profiles inside the zone keep their level
    zone = continuous_zone_flags(profiles)
    plot._zone = "continuous"
    assert int(np.isfinite(plot._in_zone(plot._level["rollerbandSpeed"])).sum()) == int(zone.sum())
