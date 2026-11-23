"""Per-speed statistics: which profiles count as printing, and speed levels by the speed at deposition.

Synthetic PLC logs + profiles only — no data folder, sensor or display needed.
"""
import numpy as np

from featureRates import _RateContext
from plcData import PLC_COLUMNS, PlcLog, join_plc_to_profiles
from profilePointsClass import profileData
from profileProcessingAlgorithms import DEPOSITION_SPEED, deposition_levels, printing_mask

PLC_DT = 0.02    # PLC sample interval (s)
SCAN_DT = 0.01   # profile interval (s)


def _run(speed_of_time, duration_s: float, pump_of_time=lambda t: 1.03) -> list[profileData]:
    """Profiles scanned every SCAN_DT over a synthetic PLC log, joined like the pipeline does (0.5 m)."""
    t = np.arange(0.0, duration_s, PLC_DT)
    channels = {name: np.zeros_like(t) for name in PLC_COLUMNS}
    channels["rollerbandSpeed"] = np.array([speed_of_time(x) for x in t])
    channels["mortarPumpFlow"] = np.array([pump_of_time(x) for x in t])
    profiles = []
    for i, scan in enumerate(np.arange(0.0, duration_s - PLC_DT, SCAN_DT)):
        p = profileData(f"profile_{i:06d}", np.zeros(1), np.zeros(1))
        p.arrivalTime = p.sensorTime = float(scan)
        p.isSegment = True
        profiles.append(p)
    return join_plc_to_profiles(profiles, PlcLog(time=t, channels=channels))


def test_printing_needs_a_moving_belt_at_the_scan_and_a_running_pump_at_the_deposition() -> None:
    def profile(speed, deposition_pump) -> profileData:
        p = profileData("p", np.zeros(1), np.zeros(1))
        p.rollerbandSpeed, p.depositionPumpFlow = speed, deposition_pump
        return p
    profiles = [profile(0.1, 1.03), profile(0.0, 1.03), profile(None, 1.03), profile(0.1, 0.0), profile(0.1, None)]
    # moving + pump on | belt standing | speed unknown | laid down with the pump off | pump state unknown
    assert printing_mask(profiles).tolist() == [True, False, False, False, True]


def test_a_short_fast_burst_is_no_level_even_though_it_takes_long_to_pass_the_sensor() -> None:
    # 3 s at 0.25 m/s lay 0.75 m of bead, which then passes the sensor at 0.05 m/s for more than 5 s
    profiles = _run(lambda t: 0.25 if 60.0 <= t < 63.0 else 0.05, 130.0)
    burst = np.array([p.depositionSpeed == 0.25 for p in profiles])
    scan_span_s = burst.sum() * SCAN_DT
    assert scan_span_s > 5.0                                  # it is under the sensor for long ...
    assert np.all(np.isnan(deposition_levels(profiles)[burst]))  # ... but the machine held it only 3 s
    settled = np.array([p.depositionSpeed == 0.05 for p in profiles])
    assert np.all(deposition_levels(profiles)[settled] == 0.05)


def test_a_slow_plateau_is_a_level_even_though_it_passes_the_sensor_quickly() -> None:
    # 10 s at 0.02 m/s lay 0.2 m of bead, which passes the sensor at 0.25 m/s in under a second
    profiles = _run(lambda t: 0.02 if 30.0 <= t < 40.0 else 0.25, 70.0)
    slow = np.array([p.depositionSpeed == 0.02 for p in profiles])
    assert 0.0 < slow.sum() * SCAN_DT < 1.5
    assert np.all(deposition_levels(profiles)[slow] == 0.02)


def test_a_plateau_whose_bead_mostly_never_reaches_the_sensor_is_still_a_level() -> None:
    # 0.07 m/s is held for the last 10 s of the run; its bead needs 7.1 s to reach the sensor, so only what
    # was laid down in the first ~2.9 s of the plateau is ever scanned — the machine still held 0.07 for 10 s
    profiles = _run(lambda t: 0.2 if t < 30.0 else 0.07, 40.0)
    slow = np.array([p.depositionSpeed == 0.07 for p in profiles])
    laid = np.array([p.depositionTime for p in profiles])[slow]
    assert 2.0 < laid.max() - laid.min() < 3.5
    assert np.all(deposition_levels(profiles)[slow] == 0.07)


def test_profiles_without_a_deposition_reading_have_no_deposition_level() -> None:
    profiles = _run(lambda t: 0.1, 30.0)
    unknown = np.array([p.depositionSpeed is None for p in profiles])
    assert unknown.any() and not unknown.all()   # the first 5 s: laid down before the log began
    levels = deposition_levels(profiles)
    assert np.all(np.isnan(levels[unknown])) and np.all(levels[~unknown] == 0.1)


def test_rates_group_by_the_speed_at_deposition_and_leave_out_the_pump_off_tail() -> None:
    # 0.1 m/s until 40 s, then 0.2 m/s; pump off from 70 s; belt runs on until 100 s
    profiles = _run(lambda t: 0.1 if t < 40.0 else 0.2, 100.0, pump_of_time=lambda t: 1.03 if t < 70.0 else 0.0)
    times = np.array([p.arrivalTime for p in profiles])
    by_deposition = _RateContext(profiles, DEPOSITION_SPEED)
    by_scan = _RateContext(profiles, "rollerbandSpeed")
    assert by_deposition.levels == [0.1, 0.2] and by_scan.levels == [0.1, 0.2]
    # the 2.5 s after the speed step (0.5 m at 0.2 m/s) still show bead laid down at 0.1 m/s
    after_step = (times > 40.1) & (times < 42.4)
    assert np.all(by_deposition.level[after_step] == 0.1) and np.all(by_scan.level[after_step] == 0.2)
    # bead laid down after pump-off (70 s) reaches the sensor 2.5 s later: no level on either basis
    tail = times > 72.6
    assert np.all(np.isnan(by_deposition.level[tail])) and np.all(np.isnan(by_scan.level[tail]))
    still_printed = (times > 70.1) & (times < 72.4)   # scanned after pump-off, but laid down before it
    assert np.all(by_deposition.level[still_printed] == 0.2)
