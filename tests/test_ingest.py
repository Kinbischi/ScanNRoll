"""Reading captures and PLC logs: sensor selection, by-name PLC columns, clock-offset estimate.

Everything is synthetic (tiny files in pytest's tmp_path, generated profiles) — no sensor, data folder,
network or display needed.
"""
import h5py
import numpy as np
import pytest

from plcData import PLC_COLUMNS, PlcLog, estimate_plc_offset_error, load_plc_csv
from profileLoading import count_profiles, load_profiles
from profilePointsClass import profileData

FILETIME_START = 134352479005190000  # an arbitrary Windows FILETIME (100 ns ticks)
FILETIME_STEP = 200000               # 20 ms between PLC rows


def _write_plc_csv(path, columns: list[str], n_rows: int = 3) -> None:
    """A YT-Scope-style CSV whose value in column c, row r is `PLC_COLUMNS.index(c) + r / 10`
    (or -1 for a column the pipeline does not know)."""
    lines = ["Name,YT Scope Project,", "File,synthetic.csv,", "", "Name," + ",".join(columns), ""]
    for r in range(n_rows):
        values = [str(PLC_COLUMNS.index(c) + r / 10) if c in PLC_COLUMNS else "-1" for c in columns]
        lines.append(f"{FILETIME_START + r * FILETIME_STEP}," + ",".join(values))
    path.write_text("\n".join(lines) + "\n")


def _assert_channels_by_name(log: PlcLog, n_rows: int = 3) -> None:
    for i, name in enumerate(PLC_COLUMNS):
        assert np.allclose(log.channels[name], [i + r / 10 for r in range(n_rows)]), name


def test_plc_columns_are_read_by_name_in_the_original_order(tmp_path) -> None:
    path = tmp_path / "plc.csv"
    _write_plc_csv(path, list(PLC_COLUMNS))
    _assert_channels_by_name(load_plc_csv(str(path), offset_s=0.0))


def test_plc_columns_are_read_by_name_when_reordered_with_extra_columns(tmp_path) -> None:
    # the 2026-09-30 logs: three additional columns, one of them first — a positional read mis-assigns all
    columns = ["humidityAmbient", *reversed(PLC_COLUMNS), "temperatureAmbient"]
    path = tmp_path / "plc.csv"
    _write_plc_csv(path, columns)
    _assert_channels_by_name(load_plc_csv(str(path), offset_s=0.0))


def test_plc_offset_is_subtracted_from_the_timestamps(tmp_path) -> None:
    path = tmp_path / "plc.csv"
    _write_plc_csv(path, list(PLC_COLUMNS))
    plain, shifted = load_plc_csv(str(path), offset_s=0.0), load_plc_csv(str(path), offset_s=600.0)
    assert np.allclose(plain.time - shifted.time, 600.0)
    assert np.allclose(np.diff(plain.time), 0.02, atol=1e-5)  # float64 Unix seconds resolve ~0.2 us here


def test_plc_log_missing_a_channel_is_rejected(tmp_path) -> None:
    path = tmp_path / "plc.csv"
    _write_plc_csv(path, [c for c in PLC_COLUMNS if c != "rollerbandSpeed"])
    with pytest.raises(ValueError, match="rollerbandSpeed"):
        load_plc_csv(str(path), offset_s=0.0)


def test_plc_log_without_a_header_is_rejected(tmp_path) -> None:
    path = tmp_path / "plc.csv"
    path.write_text(f"{FILETIME_START}," + ",".join("1" for _ in PLC_COLUMNS) + "\n")
    with pytest.raises(ValueError, match="header"):
        load_plc_csv(str(path), offset_s=0.0)


SENSORS = ("192.168.0.102", "192.168.0.103", "192.168.0.101")  # round-robin order in a capture


def _write_three_sensor_capture(path, n_profiles: int = 9) -> None:
    """A raw capture with the three sensors interleaved; profile i has z == i everywhere."""
    with h5py.File(path, "w") as f:
        for i in range(n_profiles):
            group = f.create_group(f"profile_{i:06d}")
            group.create_dataset("x", data=np.arange(5, dtype=np.int16))
            group.create_dataset("z", data=np.full(5, i, dtype=np.uint16))
            group.attrs["source_ip"] = SENSORS[i % 3]
            group.attrs["arrival_time"] = 1000.0 + i


def test_source_ip_selects_one_sensor_of_a_capture(tmp_path) -> None:
    path = str(tmp_path / "capture.h5")
    _write_three_sensor_capture(path)
    assert count_profiles(path) == 9
    assert count_profiles(path, "192.168.0.101") == 3
    centre = load_profiles(path, source_ip="192.168.0.101")
    assert [p.name for p in centre] == ["profile_000002", "profile_000005", "profile_000008"]
    assert [float(p.z[0]) for p in centre] == [2.0, 5.0, 8.0]
    assert [p.arrivalTime for p in centre] == [1002.0, 1005.0, 1008.0]


def test_no_source_ip_reads_every_profile(tmp_path) -> None:
    path = str(tmp_path / "capture.h5")
    _write_three_sensor_capture(path)
    assert [p.name for p in load_profiles(path)] == [f"profile_{i:06d}" for i in range(9)]


def test_start_end_index_the_selected_sensor(tmp_path) -> None:
    path = str(tmp_path / "capture.h5")
    _write_three_sensor_capture(path)
    middle = load_profiles(path, 1, 2, source_ip="192.168.0.101")
    assert [p.name for p in middle] == ["profile_000005"]


def test_unknown_source_ip_is_rejected(tmp_path) -> None:
    path = str(tmp_path / "capture.h5")
    _write_three_sensor_capture(path)
    with pytest.raises(ValueError, match="192.168.0.250"):
        load_profiles(path, source_ip="192.168.0.250")


PROFILE_RATE_HZ = 100.0
RUN_SECONDS = 60.0


def _synthetic_run(moving_from_s: float, moving_until_s: float) -> list[profileData]:
    """Profiles at PROFILE_RATE_HZ: a new random cross-section per profile while the belt moves, the same
    cross-section (plus +/-1 unit of sensor noise) while it stands still."""
    rng = np.random.default_rng(0)
    profiles: list[profileData] = []
    standing_shape = rng.integers(0, 400, 60).astype(float)
    for i in range(int(RUN_SECONDS * PROFILE_RATE_HZ)):
        t = i / PROFILE_RATE_HZ
        if moving_from_s <= t < moving_until_s:
            z = rng.integers(0, 400, 60).astype(float)
            standing_shape = z  # where the belt will stop
        else:
            z = standing_shape + rng.integers(-1, 2, 60)
        profile = profileData(f"profile_{i:06d}", np.arange(60, dtype=float), z)
        profile.arrivalTime = 5000.0 + t
        profiles.append(profile)
    return profiles


def _synthetic_plc(moving_from_s: float, moving_until_s: float, clock_error_s: float) -> PlcLog:
    """A 50 Hz PLC log on the profile clock, except that it runs `clock_error_s` ahead of it."""
    t = np.arange(-20.0, RUN_SECONDS + 20.0, 0.02)
    speed = np.where((t >= moving_from_s) & (t < moving_until_s), 0.1, 0.0)
    channels = {name: np.zeros_like(t) for name in PLC_COLUMNS}
    channels["rollerbandSpeed"] = speed
    return PlcLog(time=5000.0 + t + clock_error_s, channels=channels)


@pytest.mark.parametrize("clock_error_s", [0.0, 3.2, -4.6])
def test_offset_error_is_recovered_from_belt_stop_and_start(clock_error_s: float) -> None:
    profiles = _synthetic_run(10.0, 45.0)
    result = estimate_plc_offset_error(profiles, _synthetic_plc(10.0, 45.0, clock_error_s), search_s=10.0)
    assert result is not None
    error_s, agreement = result
    assert error_s == pytest.approx(clock_error_s, abs=0.2)
    assert agreement > 0.95


def test_offset_error_is_recovered_without_a_search_window() -> None:
    profiles = _synthetic_run(10.0, 45.0)
    result = estimate_plc_offset_error(profiles, _synthetic_plc(10.0, 45.0, 7.5))
    assert result is not None
    assert result[0] == pytest.approx(7.5, abs=0.2)


def test_no_offset_estimate_when_the_belt_never_stops() -> None:
    profiles = _synthetic_run(-1.0, RUN_SECONDS + 1.0)
    assert estimate_plc_offset_error(profiles, _synthetic_plc(-100.0, 1000.0, 2.0), search_s=10.0) is None
