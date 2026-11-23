"""Deposition-time machine state: what the belt was doing when the scanned cross-section left the nozzle.

Synthetic PLC logs only — no data folder, sensor or display needed.
"""
import numpy as np
import pytest

from plcData import PLC_COLUMNS, PlcLog, deposition_sample_indices, join_plc_to_profiles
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


def test_join_stores_the_deposition_state_next_to_the_scan_time_state() -> None:
    plc = _log(lambda t: 0.1 if t < 30.0 else 0.2)
    plc.channels["mortarPumpFlow"][plc.time >= 28.0] = 0.0  # pump switched off at t = 28 s
    early, plateau, transition, settled = join_plc_to_profiles(_profiles_at([2.0, 20.0, 31.0, 40.0]), plc)
    assert early.rollerbandSpeed == 0.1 and early.depositionSpeed is None and early.isSpeedTransition is None
    assert early.depositionTime is None                                    # laid down before the log began
    assert plateau.depositionTime == pytest.approx(15.0, abs=2 * DT)       # 0.5 m at 0.1 m/s = 5 s earlier
    assert transition.depositionTime == pytest.approx(27.0, abs=2 * DT)    # 0.2 m at 0.2 m/s + 0.3 m at 0.1 m/s
    assert (plateau.rollerbandSpeed, plateau.depositionSpeed, plateau.isSpeedTransition) == (0.1, 0.1, False)
    assert (transition.rollerbandSpeed, transition.depositionSpeed, transition.isSpeedTransition) == (0.2, 0.1, True)
    assert (settled.rollerbandSpeed, settled.depositionSpeed, settled.isSpeedTransition) == (0.2, 0.2, False)
    # scanned at 31 s but laid at 27 s, when the pump was still on; at 40 s it shows material laid with the pump off
    assert transition.mortarPumpFlow == 0.0 and transition.depositionPumpFlow == 1.03
    assert settled.depositionPumpFlow == 0.0
