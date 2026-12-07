"""Load the machine PLC log (CSV) and join it to the LIDAR profiles by timestamp.

The PLC controller exports a YT-Scope CSV: a few metadata header lines, a column header,
then data rows whose first column is a Windows FILETIME timestamp and whose remaining
columns are machine signals sampled at 50 Hz. Profiles carry a Unix-epoch ``arrivalTime``
(the capture PC's wall clock). This module converts FILETIME -> Unix, corrects the PLC
clock offset, and attaches the nearest-in-time PLC sample to each profile.

Data flows one direction: this staging model (`PlcLog`) is parsed here and merged onto the
analysis `profileData`; it never touches the profile HDF5 schema. Kept separate from the
analysis model on purpose, the same way acquisition owns `ProfileDataRaw`.
"""
import csv
import logging
from dataclasses import dataclass

import numpy as np

from profilePointsClass import profileData

logger = logging.getLogger(__name__)

# The 10 PLC signal channels, in the exact order/spelling of the CSV column header. Kept
# verbatim (including the "Mixxing" typo) so the CSV column -> profileData field mapping is
# 1:1 and self-documenting. These names are also profileData field names (see the join).
PLC_COLUMNS: tuple[str, ...] = (
    "mortarPumpFlow",
    "pressurePipeEnd",
    "pressurePipeStart",
    "pressurePrintHead",
    "printHeadMixxingSpeed",
    "printHeadTorque",
    "rollerbandHeight",
    "rollerbandSpeed",
    "viscoPump1_VMAflow",
    "viscoPump2_AcceleratorFlow",
)

# Derived PLC channels: computed from the raw log columns, not parsed from the CSV. Each is a
# `profileData` @property (`drawRatio = rollerbandSpeed / extrusionSpeed`, `pipePressureDifference =
# pressurePipeStart - pressurePipeEnd`), so it needs no cache slot. `extrusionSpeed` (total pump flow / nozzle
# area) is a property too — the draw ratio is computed from it — but is not offered: the mortar pump is only
# ever off or at 1.03 L/min, so it is 0 or 0.0546-0.0578 m/s (the second pump adds a little in May Exp2 / Exp3).
DERIVED_PLC_COLUMNS: tuple[str, ...] = ("drawRatio", "pipePressureDifference")

# Deposition-time channels: the machine state when the scanned cross-section left the nozzle, not at scan
# time (see `join_plc_to_profiles`). The plots offer `depositionSpeed` and `depositionPumpFlow` (stored on
# each profile by the join), listed right after `rollerbandSpeed`. `depositionTime` is stored too — the moment
# of the deposition reading, which the speed levels are judged at (`deposition_levels`); not a plot channel.
DEPOSITION_COLUMNS: tuple[str, ...] = ("depositionSpeed", "depositionPumpFlow")
SPEED_CHANNEL = "rollerbandSpeed"   # belt speed (m/s): integrated to belt travel; also marks belt stop / start
PUMP_CHANNEL = "mortarPumpFlow"     # mortar pump flow (L/min)
NOZZLE_TO_SENSOR_DISTANCE_M = 0.5   # belt travel (m) from the nozzle to the sensor's laser line — one value for all runs
# The channels the plots offer (raw + deposition + derived), grouped by what they describe: (row label, channels).
# `PLC_COLUMNS` alone drives CSV parsing; `ALL_PLC_COLUMNS` (the groups in order) is the set the plots offer —
# use it in FEATURE_DISPLAY, the selector grouping and the plot cells; the heat map gives each group its own rows.
PLC_GROUPS: tuple[tuple[str, tuple[str, ...]], ...] = (
    ("speed", ("rollerbandSpeed", "depositionSpeed", "drawRatio")),
    ("flow", ("mortarPumpFlow", "depositionPumpFlow", "viscoPump1_VMAflow", "viscoPump2_AcceleratorFlow")),
    ("press", ("pressurePipeStart", "pressurePipeEnd", "pipePressureDifference", "pressurePrintHead")),
    ("head", ("printHeadMixxingSpeed", "printHeadTorque")),
    ("belt", ("rollerbandHeight",)),
)
ALL_PLC_COLUMNS: tuple[str, ...] = tuple(channel for _, channels in PLC_GROUPS for channel in channels)

# Windows FILETIME counts 100 ns ticks since 1601-01-01 UTC; convert to Unix seconds by
# dividing by the ticks-per-second and shifting the epoch by the 1601->1970 gap.
_FILETIME_TICKS_PER_S = 10_000_000                # 100 ns per tick
_FILETIME_UNIX_EPOCH_OFFSET_S = 11_644_473_600    # seconds between 1601-01-01 and 1970-01-01

# The PLC controller's clock runs AHEAD of the capture PC (and thus the profile arrival_time) by an offset
# that differs per experiment day. It is passed in as `offset_s` (see datasetConfig.PLC_OFFSET_S_BY_DAY) and
# subtracted from the PLC timestamps to align them to the profile clock.

# --- estimate_plc_offset_error: belt stop/start seen in the profiles vs. in the PLC speed log ---
# While the belt stands still the sensor scans the same cross-section again and again, so consecutive
# profiles are identical up to sensor noise; while it moves they differ.
MOTION_DIFF_THRESHOLD = 2.0     # median |dz| between consecutive profiles (profile units, 0.01 mm): >= this = belt moving
                                # (measured: <= 1 standing still, 3-4 moving, with or without filament)
MOTION_CENTRAL_FRACTION = 0.6   # share of each profile's points (its middle) compared between consecutive profiles
MOTION_SMOOTH_S = 0.3           # rolling-median window (s) that de-noises the per-profile moving/standing signal
OFFSET_MIN_COVERAGE = 0.6       # a candidate shift must keep at least this share of the profiles inside the PLC log
OFFSET_COARSE_STEP_S = 0.25     # scan step of the candidate shifts (s)
OFFSET_FINE_STEP_S = 0.02       # refinement step around the best coarse shift (s)
OFFSET_FINE_HALFWIDTH_S = 1.0   # refinement range around the best coarse shift (+/- s)


def filetime_to_unix(filetime: "int | np.ndarray") -> "float | np.ndarray":
    """Convert a Windows FILETIME (100 ns ticks since 1601-01-01 UTC) to a Unix timestamp (s)."""
    return filetime / _FILETIME_TICKS_PER_S - _FILETIME_UNIX_EPOCH_OFFSET_S


@dataclass
class PlcLog:
    """A parsed PLC log: one absolute time array plus one value array per signal channel.

    ``time`` is Unix-epoch seconds, already corrected for the PLC clock offset passed to
    `load_plc_csv`, so it shares the profiles' ``arrivalTime`` clock. ``channels`` maps each
    `PLC_COLUMNS` name to its value array (same length as ``time``, ordered by increasing time).
    """
    time: np.ndarray
    channels: dict[str, np.ndarray]

    def __len__(self) -> int:
        return int(self.time.shape[0])


def load_plc_csv(path: str, offset_s: float) -> PlcLog:
    """Parse a PLC YT-Scope CSV into a `PlcLog`, converting FILETIME->Unix and applying the offset.

    The column header is the row that starts with ``Name`` and names the signal channels; every
    `PLC_COLUMNS` channel is looked up **by name**, so the column order and any additional columns in the
    log do not matter (additional columns are ignored). A data row is any row whose first field is a long
    integer FILETIME (>= 17 digits); rows without a timestamp are skipped. ``offset_s`` is how far the PLC
    clock runs ahead of the capture PC (seconds); the returned times are offset-corrected Unix seconds on
    the profile clock. Raises if the header is missing or lacks a `PLC_COLUMNS` channel.
    """
    filetimes: list[int] = []
    rows: list[list[float]] = []
    columns: list[int] | None = None  # CSV field index of each PLC_COLUMNS channel, set from the header row

    with open(path, newline="") as f:
        for record in csv.reader(f):
            if not record or not record[0].strip():
                continue
            first = record[0].strip()
            if first.isdigit() and len(first) >= 17:  # data row: first field is a FILETIME
                if columns is None:
                    raise ValueError(f"PLC data row before any column header in {path}")
                if len(record) <= max(columns):
                    raise ValueError(f"PLC data row has {len(record)} fields, expected > {max(columns)}")
                filetimes.append(int(first))
                rows.append([float(record[i]) for i in columns])
            elif columns is None and first == "Name":
                names = [c.strip() for c in record]
                if not any(c in names for c in PLC_COLUMNS):
                    continue  # the file's first metadata line also starts with "Name" — not the header
                missing = [c for c in PLC_COLUMNS if c not in names]
                if missing:
                    raise ValueError(f"PLC log {path} lacks channel(s) {missing}; its header is {names[1:]}")
                columns = [names.index(c) for c in PLC_COLUMNS]
                extra = [c for c in names[1:] if c and c not in PLC_COLUMNS]
                if extra:
                    logger.info("PLC log %s: ignoring additional column(s) %s", path, extra)

    if columns is None:
        raise ValueError(f"No PLC column header found in {path}")
    if not filetimes:
        raise ValueError(f"No PLC data rows found in {path}")

    unix = filetime_to_unix(np.array(filetimes, dtype=np.int64)) - offset_s
    values = np.array(rows, dtype=float)  # shape (N, n_cols)
    channels = {name: values[:, i] for i, name in enumerate(PLC_COLUMNS)}
    logger.info("Loaded PLC log: %d rows spanning %.3f s from %s", len(unix), unix[-1] - unix[0], path)
    return PlcLog(time=unix, channels=channels)


def _nearest_index(times: np.ndarray, t: float) -> int:
    """Index of the entry in the sorted array ``times`` closest to ``t``."""
    j = int(np.searchsorted(times, t))
    if j <= 0:
        return 0
    if j >= times.shape[0]:
        return times.shape[0] - 1
    return j - 1 if (t - times[j - 1]) <= (times[j] - t) else j


def deposition_sample_indices(plc: PlcLog, scan_times: np.ndarray, distance_m: float) -> np.ndarray:
    """For each scan time, the index of the PLC sample in force when the scanned cross-section was DEPOSITED.

    The sensor's laser line is `distance_m` of belt travel downstream of the nozzle, so the material scanned
    at time t left the nozzle when the belt was `distance_m` further back. The belt position is the logged
    belt speed integrated over the log (each sample's speed held until the next sample); the deposition
    moment is when the belt passed the position `distance_m` before its position at t. That makes the delay
    depend on the speed driven in between (long at low speed, short at high speed) and handles speed changes
    and stops along the way.

    Args:
        plc: the PLC log (times on the profile clock).
        scan_times: profile scan times (s, same clock), inside the log's time span.
        distance_m: belt travel from the nozzle to the laser line (m).

    Returns:
        Integer index into the log per scan time; -1 where the cross-section was deposited before the log
        began (the log does not reach back far enough).
    """
    speed = plc.channels[SPEED_CHANNEL]
    travel = np.concatenate([[0.0], np.cumsum(speed[:-1] * np.diff(plc.time))])  # belt position (m) at each sample
    at_scan = np.clip(np.searchsorted(plc.time, scan_times, side="right") - 1, 0, len(plc) - 1)
    deposited_at = travel[at_scan] + speed[at_scan] * (scan_times - plc.time[at_scan]) - distance_m
    # first sample by which the belt had reached that position; the sample before it was in force meanwhile
    index = np.maximum(np.searchsorted(travel, deposited_at, side="left") - 1, 0)
    index[deposited_at < 0.0] = -1
    return index


def join_plc_to_profiles(profiles: list[profileData], plc: PlcLog,
                         nozzle_to_sensor_m: float = NOZZLE_TO_SENSOR_DISTANCE_M) -> list[profileData]:
    """Attach the nearest-in-time PLC sample to each profile; drop profiles outside the overlap.

    Restricts to the mutual time overlap of the two streams (either may start first / stop
    last): keeps only profiles whose ``arrivalTime`` falls inside `[plc.time[0], plc.time[-1]]`
    and, for each, sets the `PLC_COLUMNS` fields from the nearest PLC row. PLC samples outside
    the profile span are never a kept profile's nearest neighbour, so they are inherently
    dropped. Profiles must already carry ``arrivalTime`` (mapped from the raw sensor
    ``arrival_time`` in `load_profiles`); any without it is dropped. Returns the kept profiles
    (a contiguous slice when ``arrivalTime`` is monotonic, as it is for a single capture).

    Besides that machine state at SCAN time, each kept profile gets the state at the moment its
    cross-section was DEPOSITED, `nozzle_to_sensor_m` of belt travel earlier (see
    `deposition_sample_indices`): ``depositionTime`` (that moment, on the profile clock; the time of the PLC
    sample then in force), ``depositionSpeed`` (belt speed, m/s) and ``depositionPumpFlow`` (mortar pump
    flow, L/min). All three stay None where the log does not reach back that far.
    """
    if len(plc) == 0:
        raise ValueError("PLC log is empty")
    plc_start, plc_end = float(plc.time[0]), float(plc.time[-1])

    kept: list[profileData] = []
    for p in profiles:
        if p.arrivalTime is None:
            continue
        t = float(p.arrivalTime)
        if t < plc_start or t > plc_end:
            continue
        j = _nearest_index(plc.time, t)
        for name in PLC_COLUMNS:
            setattr(p, name, float(plc.channels[name][j]))
        kept.append(p)

    # machine state when each kept cross-section left the nozzle (the belt carried it to the sensor since)
    scan_times = np.array([float(p.arrivalTime) for p in kept])
    deposited = deposition_sample_indices(plc, scan_times, nozzle_to_sensor_m)
    speed, pump = plc.channels[SPEED_CHANNEL], plc.channels[PUMP_CHANNEL]
    for p, i in zip(kept, deposited):
        p.depositionTime = float(plc.time[i]) if i >= 0 else None
        p.depositionSpeed = float(speed[i]) if i >= 0 else None
        p.depositionPumpFlow = float(pump[i]) if i >= 0 else None

    logger.info("Joined PLC to profiles: kept %d, dropped %d outside overlap; %d deposited before the log began",
                len(kept), len(profiles) - len(kept), int(np.sum(deposited < 0)))
    return kept


def _rolling_median(values: np.ndarray, window: int) -> np.ndarray:
    """Centred rolling median over an odd `window` (edge values repeated at both ends)."""
    padded = np.pad(values, window // 2, mode="edge")
    return np.median(np.lib.stride_tricks.sliding_window_view(padded, window), axis=1)


def _belt_moving_from_profiles(profiles: list[profileData], times: np.ndarray) -> np.ndarray:
    """Per-profile bool, True = the belt was moving when the profile was scanned.

    Compares each profile's heights with the previous profile's over the middle `MOTION_CENTRAL_FRACTION`
    of their points: a standing belt gives the same cross-section again (median |dz| <= 1 profile unit), a
    moving one does not (3-4, with or without filament). The per-profile median |dz| is de-noised with a
    rolling median over `MOTION_SMOOTH_S` and thresholded at `MOTION_DIFF_THRESHOLD`.
    """
    n = len(profiles)
    margin = (1.0 - MOTION_CENTRAL_FRACTION) / 2.0
    diff = np.full(n, MOTION_DIFF_THRESHOLD)  # no comparison possible (first / empty profile) -> counts as moving
    for i in range(1, n):
        previous, current = profiles[i - 1].z, profiles[i].z
        m = min(previous.shape[0], current.shape[0])
        lo, hi = int(m * margin), int(m * (1.0 - margin))
        if hi > lo:
            diff[i] = float(np.median(np.abs(current[lo:hi] - previous[lo:hi])))
    dt = float(np.median(np.diff(times)))                       # seconds between profiles
    window = max(1, int(round(MOTION_SMOOTH_S / dt))) | 1       # profiles in MOTION_SMOOTH_S, made odd
    return _rolling_median(diff, window) >= MOTION_DIFF_THRESHOLD


def _moving_agreement(times: np.ndarray, moving: np.ndarray, plc: PlcLog, plc_moving: np.ndarray,
                      shift_s: float) -> float:
    """Agreement (phi correlation, -1..1) between the profiles' moving/standing signal and the PLC log's,
    with the PLC log read `shift_s` later. NaN when fewer than `OFFSET_MIN_COVERAGE` of the profiles fall
    inside the log at that shift, or when either signal has no stop/start there (nothing to align)."""
    shifted = times + shift_s
    inside = (shifted >= plc.time[0]) & (shifted <= plc.time[-1])
    if float(inside.mean()) < OFFSET_MIN_COVERAGE:
        return float("nan")
    held = np.clip(np.searchsorted(plc.time, shifted[inside], side="right") - 1, 0, len(plc) - 1)
    from_plc, from_profiles = plc_moving[held], moving[inside]
    if from_plc.all() or not from_plc.any() or from_profiles.all() or not from_profiles.any():
        return float("nan")
    return float(np.corrcoef(from_plc.astype(float), from_profiles.astype(float))[0, 1])


def estimate_plc_offset_error(profiles: list[profileData], plc: PlcLog,
                              search_s: "float | None" = None) -> "tuple[float, float] | None":
    """How many seconds the clock offset already applied to `plc` is too SMALL, judged from belt stop/start.

    A belt stop or start is visible in both streams without any transport delay: the profiles freeze /
    unfreeze (`_belt_moving_from_profiles`) and the PLC `rollerbandSpeed` goes to / leaves 0. The PLC log is
    slid against the profiles and the shift with the best agreement of the two moving/standing signals is
    returned, so `true offset ~= applied offset + returned error`. Pass a log loaded with `offset_s=0` to
    estimate an offset from scratch.

    Args:
        profiles: raw or processed profiles of ONE capture, in capture order, carrying `arrivalTime`.
        plc: the PLC log of the same run.
        search_s: half-width (s) of the shifts tried around 0; None tries every shift that keeps enough of
            the profiles inside the log (use for an unknown offset).

    Returns:
        (error_s, agreement) — agreement is the phi correlation at the best shift (1 = the two signals
        match perfectly) — or None when no shift has a belt stop/start to align (e.g. the belt never
        stopped inside the run) or the profiles carry no `arrivalTime`.
    """
    times = np.array([p.arrivalTime if p.arrivalTime is not None else np.nan for p in profiles], float)
    if len(profiles) < 2 or len(plc) < 2 or not np.all(np.isfinite(times)):
        return None
    moving = _belt_moving_from_profiles(profiles, times)
    plc_moving = plc.channels[SPEED_CHANNEL] > 0.0
    if search_s is None:
        lo, hi = float(plc.time[0] - times[-1]), float(plc.time[-1] - times[0])
    else:
        lo, hi = -float(search_s), float(search_s)

    def best_of(shifts: np.ndarray) -> "tuple[float, float] | None":
        scores = np.array([_moving_agreement(times, moving, plc, plc_moving, float(s)) for s in shifts])
        if not np.isfinite(scores).any():
            return None
        k = int(np.nanargmax(scores))
        return float(shifts[k]), float(scores[k])

    coarse = best_of(np.arange(lo, hi + OFFSET_COARSE_STEP_S, OFFSET_COARSE_STEP_S))
    if coarse is None:
        return None
    fine = best_of(np.arange(coarse[0] - OFFSET_FINE_HALFWIDTH_S, coarse[0] + OFFSET_FINE_HALFWIDTH_S,
                             OFFSET_FINE_STEP_S))
    return fine if fine is not None and fine[1] >= coarse[1] else coarse
