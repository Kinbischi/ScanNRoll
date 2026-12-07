"""The continuous-zone flag (`classify_continuous_zones`): continuous filament with an occasional rupture vs a
breaking zone. Synthetic profiles only — no data folder, sensor or display needed.

The profiles are scanned at 100 Hz on a belt at 0.1 m/s, so each one advances the belt by 1 mm and the layouts
below read directly in mm.
"""
import numpy as np

from profilePointsClass import profileData
from profileProcessingAlgorithms import classify_continuous_zones


def _run(pattern: list[tuple[bool, int]], key: str = "A", start_s: float = 0.0) -> list[profileData]:
    """One capture laid out as [(filament?, length in mm), ...], one profile per mm."""
    flags = np.concatenate([np.full(length, filament) for filament, length in pattern])
    profiles = []
    for i, filament in enumerate(flags):
        p = profileData(f"profile_{i:06d}", np.zeros(1), np.zeros(1))
        p.rollerbandSpeedAtScan, p.sensorTime, p.isSegment, p.experiment = 0.1, start_s + i / 100.0, bool(filament), key
        profiles.append(p)
    return profiles


def _zone(profiles: list[profileData]) -> np.ndarray:
    classify_continuous_zones(profiles)
    return np.array([p.isContinuousZone for p in profiles])


def _breaking(length_mm: int) -> list[tuple[bool, int]]:
    """A breaking zone: a gap of 30 mm, then 80 mm of filament, repeated (~9 ruptures per metre)."""
    return [(False, 30), (True, 80)] * (length_mm // 110)


def test_an_occasional_rupture_stays_continuous() -> None:
    zone = _zone(_run([(True, 1500), (False, 20), (True, 1480)]))
    assert zone.all()  # the 20 mm gap included: the stretch is continuous filament that broke once


def test_a_breaking_zone_is_not_continuous() -> None:
    assert not _zone(_run(_breaking(2200))).any()


def test_the_stretch_right_before_a_breaking_zone_stays_continuous() -> None:
    zone = _zone(_run([(True, 2000)] + _breaking(2200)))
    assert zone[:2000].all()          # not eaten away towards the breaking zone (a centred window would be)
    assert not zone[2300:].any()      # well inside the breaking zone: not continuous


def test_the_zone_ends_at_the_first_break_of_a_breaking_zone() -> None:
    # the 1 m window's 5 % gap allowance alone lets the zone take in the first 30 mm gap and the next piece
    zone = _zone(_run([(True, 2000)] + _breaking(2200)))
    assert zone[1999] and not zone[2000:].any()


def test_an_occasional_rupture_near_a_breaking_zone_is_not_cut() -> None:
    # a rupture 0.6 m before the breaking zone: more than 0.5 m back, so the piece after it stays continuous
    zone = _zone(_run([(True, 1400), (False, 20), (True, 580)] + _breaking(2200)))
    assert zone[:2000].all() and not zone[2000:].any()


def test_no_window_reaches_across_a_run_change() -> None:
    # two runs of 0.8 m of filament each: together 1.6 m, but neither run alone holds a full 1 m window
    profiles = _run([(True, 800)], "A") + _run([(True, 800)], "B", start_s=3600.0)
    assert not _zone(profiles).any()
    assert _zone(_run([(True, 1600)])).all()  # the same filament in ONE run is a continuous zone
