"""Deposition-time machine state: every PLC channel on a profile is read when its cross-section left the nozzle;
only `rollerbandSpeedAtScan` (the spacing) is read at the scan.

Synthetic PLC logs only — no data folder, sensor or display needed.
"""
import numpy as np
import pytest

from plcData import (
    PLC_COLUMNS, PlcLog, deposition_sample_indices, estimate_nozzle_distance, join_plc_to_profiles,
)
from profilePointsClass import profileData

DT = 0.02          # PLC sample interval (s)
DISTANCE_M = 0.5   # nozzle -> sensor


def _log(speed_of_time, duration_s: float = 100.0, pump: float = 1.03) -> PlcLog:
    """A PLC log sampled every DT whose belt speed is `speed_of_time(t)`."""
    t = np.arange(0.0, duration_s, DT)
    channels = {name: np.zeros_like(t) for name in PLC_COLUMNS}
    channels["rollerbandSpeed"] = np.array([speed_of_time(x) for x in t])
    channels["mortarPumpFlow"] = np.full_like(t, pump)
    return PlcLog(time=t, channels=channels)


def _deposition_time(plc: PlcLog, scan_time: float) -> float:
    index = int(deposition_sample_indices(plc, np.array([scan_time]), DISTANCE_M)[0])
    return float(plc.time[index])


def test_constant_speed_gives_a_delay_of_distance_over_speed() -> None:
    plc = _log(lambda t: 0.1)
    assert _deposition_time(plc, 20.0) == pytest.approx(15.0, abs=2 * DT)  # 0.5 m / 0.1 m/s = 5 s earlier
    faster = _log(lambda t: 0.25)
    assert _deposition_time(faster, 20.0) == pytest.approx(18.0, abs=2 * DT)  # 2 s earlier


def test_cross_sections_laid_before_the_log_began_have_no_index() -> None:
    plc = _log(lambda t: 0.1)
    index = deposition_sample_indices(plc, np.array([1.0, 4.9, 5.1, 30.0]), DISTANCE_M)
    assert index[0] == -1 and index[1] == -1  # the belt had not travelled 0.5 m since the log began
    assert index[2] >= 0 and index[3] >= 0


def test_speed_step_is_seen_only_after_the_belt_has_carried_the_new_bead_to_the_sensor() -> None:
    plc = _log(lambda t: 0.1 if t < 30.0 else 0.2)
    speed = plc.channels["rollerbandSpeed"]
    at = lambda t: float(speed[deposition_sample_indices(plc, np.array([t]), DISTANCE_M)[0]])  # noqa: E731
    assert at(29.0) == 0.1
    assert at(31.0) == 0.1  # 0.2 m travelled since the step: still the bead laid at the old speed
    assert at(32.4) == 0.1  # 0.48 m
    assert at(32.6) == 0.2  # 0.52 m: the first bead laid at the new speed has arrived
    assert _deposition_time(plc, 31.0) == pytest.approx(27.0, abs=2 * DT)  # 0.2 m at 0.2 m/s + 0.3 m at 0.1 m/s


def test_a_belt_stop_on_the_way_does_not_count_as_travel() -> None:
    plc = _log(lambda t: 0.0 if 20.0 <= t < 40.0 else 0.1)
    # scanned 2 s after the restart: 0.2 m since the restart + 0.3 m before the stop -> laid at t = 17 s
    assert _deposition_time(plc, 42.0) == pytest.approx(17.0, abs=2 * DT)
    # scanned while standing still: every profile shows the same cross-section, laid at t = 15 s
    assert _deposition_time(plc, 25.0) == pytest.approx(15.0, abs=2 * DT)
    assert _deposition_time(plc, 35.0) == pytest.approx(15.0, abs=2 * DT)


def _profiles_at(times: list[float]) -> list[profileData]:
    profiles = []
    for i, t in enumerate(times):
        p = profileData(f"profile_{i:06d}", np.zeros(1), np.zeros(1))
        p.arrivalTime = t
        profiles.append(p)
    return profiles


def test_join_reads_every_channel_at_the_deposition_and_only_the_spacing_at_the_scan() -> None:
    plc = _log(lambda t: 0.1 if t < 30.0 else 0.2)
    plc.channels["mortarPumpFlow"][plc.time >= 28.0] = 0.0  # pump switched off at t = 28 s
    plc.channels["pressurePrintHead"] = plc.time.copy()       # a channel whose value says when it was read
    early, plateau, transition, settled = join_plc_to_profiles(_profiles_at([2.0, 20.0, 31.0, 40.0]), plc)
    assert early.rollerbandSpeedAtScan == 0.1                              # the spacing is known ...
    assert early.depositionTime is None and early.rollerbandSpeed is None  # ... but it was laid before the log began
    assert early.mortarPumpFlow is None and early.pressurePrintHead is None
    assert plateau.depositionTime == pytest.approx(15.0, abs=2 * DT)       # 0.5 m at 0.1 m/s = 5 s earlier
    assert transition.depositionTime == pytest.approx(27.0, abs=2 * DT)    # 0.2 m at 0.2 m/s + 0.3 m at 0.1 m/s
    assert (plateau.rollerbandSpeedAtScan, plateau.rollerbandSpeed) == (0.1, 0.1)
    assert (transition.rollerbandSpeedAtScan, transition.rollerbandSpeed) == (0.2, 0.1)   # still old-speed material
    assert (settled.rollerbandSpeedAtScan, settled.rollerbandSpeed) == (0.2, 0.2)
    for p in (plateau, transition, settled):                               # every channel: read at the deposition
        assert p.pressurePrintHead == p.depositionTime
    # scanned at 31 s but laid at 27 s, when the pump was still on; at 40 s it shows material laid with the pump off
    assert transition.mortarPumpFlow == 1.03 and settled.mortarPumpFlow == 0.0


def test_the_bead_delay_at_a_speed_step_gives_back_the_nozzle_distance() -> None:
    # continuous bead whose cross-section follows flow / speed at deposition; the belt steps 0.07 -> 0.10 m/s at 40 s
    plc = _log(lambda t: 0.07 if t < 40.0 else 0.10, duration_s=80.0)
    profiles = join_plc_to_profiles(_profiles_at(list(np.arange(0.0, 79.0, 0.01))), plc, nozzle_to_sensor_m=0.5)
    for p in profiles:
        p.isSegment = p.rollerbandSpeed is not None
        p.areaShoelace = 1.0e5 / p.rollerbandSpeed if p.isSegment else None
    (step,) = estimate_nozzle_distance(profiles)
    assert step[0] == pytest.approx(40.0, abs=2 * DT) and (step[1], step[2]) == (0.07, 0.10)
    assert step[3] == pytest.approx(0.5, abs=0.01)
    for p in profiles:                       # a breaking bead (half of it gaps) cannot be timed: no step
        if int(p.arrivalTime) % 2:
            p.isSegment, p.areaShoelace = False, None
    assert estimate_nozzle_distance(profiles) == []
