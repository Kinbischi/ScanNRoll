"""Process raw LIDAR profiles once and cache the result to a processed HDF5 file.

Run this whenever the raw data or the processing parameters change. The plotting
entry point (dataAnalysis.py) then loads the small processed cache instead
of re-running the (heavy raw load +) processing pipeline every time.
"""
import argparse
import logging

import numpy as np

from datasetConfig import PLC_OFFSET_S_BY_DAY, THREE_SENSOR_SUFFIX, Experiment, get_experiment
from plcData import (
    NOZZLE_TO_SENSOR_DISTANCE_M, PlcLog, estimate_nozzle_distance, estimate_plc_offset_error, join_plc_to_profiles,
    load_plc_csv,
)
from profileLoading import count_profiles, load_profiles, load_side_sensors, read_file_attrs, save_profiles
from profilePointsClass import profileData
from profileProcessingAlgorithms import (
    categorize_floor_points,
    classify_continuous_zones,
    clean_flat_runs,
    flag_flat_profiles,
    grow_profile_points,
    measure_filament_area,
    measure_filament_height,
    measure_filament_volume,
    measure_run_lengths,
    rotate_and_shift_uniform,
    width_from_filament_edges,
    width_from_smoothed_slope,
)
from segmentShape import measure_segment_shape
from sensorMerge import (
    SideSensor, align_side_sensors, compare_setups, load_aligned_sides, merge_attributes, merge_profiles,
    merge_summary_lines, save_sides, sensor_check_lines,
)

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger(__name__)

# The run to process (raw file, PLC log, cache path, PLC clock offset) comes from the datasetConfig registry:
# `python profileProcessing.py` processes datasetConfig.ACTIVE, `python profileProcessing.py <key> ...` any run(s).

# Process only the profiles in the index range [START_PROFILE:END_PROFILE) (0-based,
# END exclusive). START_PROFILE = 0 and END_PROFILE = None processes everything. The PLC
# join then trims this to the profiles overlapping the PLC log (see main).
START_PROFILE = 0
END_PROFILE = None

# Floor/filament categorisation height basis, chosen separately for the seed and grow steps.
# True: use each profile's OWN floor fit (floor sits at 0, robust to per-profile tilt/offset).
# False: use the uniform median-levelled height. The DATA stays median-levelled either way
# (relative heights kept for visualisation); only the categorisation height basis changes.
SEED_USE_PROFILE_BASELINE = True   # categorize_floor_points
GROW_USE_PROFILE_BASELINE = False  # grow_profile_points

# Per-run check of the day's PLC clock offset (see _check_plc_offset). The offset used is the day's value from
# the registry; the automatic belt-stop estimate is only logged next to it. On the May day the two are known
# to differ by about 2 s (see datasetConfig.PLC_OFFSET_S_BY_DAY), so the warning threshold sits above that: it
# is meant to catch a real mistake (a wrong day entry, a PLC log paired with the wrong capture), not that gap.
OFFSET_CHECK_SEARCH_S = 30.0     # how far (+/- s) around the day's offset the run's own estimate is searched
OFFSET_CHECK_TOLERANCE_S = 5.0   # warn when the run's own estimate differs from the day's offset by more (s)
# --check-alignment: the nozzle -> sensor distance the speed steps imply (plcData.estimate_nozzle_distance) must lie
# this close to NOZZLE_TO_SENSOR_DISTANCE_M. One step can read ~0.1 m high (a rupture right at the arrival of the new
# bead delays the visible change); a clock offset that is 1.5 s off moves it by 0.15 m at 0.1 m/s.
ALIGNMENT_DISTANCE_TOLERANCE_M = 0.15


def process_profiles(profiles: list[profileData]) -> tuple[list[profileData], float, float]:
    """Run the full per-profile processing pipeline in place; return (profiles, angle, offset).

    Order matters: level and rotate to the floor first, then smooth and measure width on the
    levelled profile. The returned (angle, offset) is the uniform leveling transform (angle in
    radians) — saved to the cache so the before/after overlay can be reconstructed by inverting it.
    """
    # uniform: one median rotation + shift for all profiles (keeps relative heights)
    level_angle, level_offset = rotate_and_shift_uniform(profiles)
    # seed floor vs filament points, then grow the filament into its connected lower flanks
    categorize_floor_points(profiles, use_profile_baseline=SEED_USE_PROFILE_BASELINE)
    grow_profile_points(profiles, use_profile_baseline=GROW_USE_PROFILE_BASELINE)
    flag_flat_profiles(profiles)  # flat = no filament points (uses floorMask; set after grow)
    # width, two ways: smoothed-slope flank feet and the outer filament points
    width_from_smoothed_slope(profiles)  # -> widthFlankIdx, widthFlank (smooths internally)
    width_from_filament_edges(profiles)      # -> widthOuterIdx, widthOuter
    measure_filament_height(profiles)        # -> heightP95, heightSmooth (robust filament heights)
    # cross-sectional filament area above the median floor, two ways (integration + shoelace)
    measure_filament_area(profiles)          # -> areaSimpson, areaShoelace
    # Optional steps in profileProcessingAlgorithms (import + call to enable): rotate_pointcloud
    # + translate_floor_to_zero (per-profile levelling).
    return profiles, level_angle, level_offset


def main(key: str | None = None, out_file: str | None = None) -> None:
    """Process one registered run (default: datasetConfig.ACTIVE) and write its processed cache.

    A three-sensor twin (key ending in `datasetConfig.THREE_SENSOR_SUFFIX`) goes through the same steps, with one
    more after the per-profile processing: the two side sensors are merged in (`merge_side_sensors`), and the
    outline measures are taken on the merged cloud. It writes its own cache — which also keeps the side sensors'
    own frames (`sensorMerge.save_sides`), so the views that show them need not read the raw capture again;
    the run's one-laser cache is not touched.

    `out_file` writes the cache somewhere else than the run's own cache path — used by
    `regressionCheck.py reprocess`, which processes into a temporary file and compares, so the existing cache
    is never touched.
    """
    exp = get_experiment(key)
    cache_file = exp.processed_file if out_file is None else out_file

    # Peek the profile count first (reads no point data) so an out-of-range request fails before the
    # slow full load. For a multi-sensor capture only the run's own sensor is counted and loaded, so
    # START_PROFILE / END_PROFILE and raw_start / raw_end index that sensor's sequence.
    total = count_profiles(exp.raw_file, exp.source_ip)
    start = START_PROFILE
    end = total if END_PROFILE is None else END_PROFILE

    logger.info("Processing run %s (%s): profiles [%d:%d] of %d%s", exp.key, exp.material, start, end, total,
                f" from sensor {exp.source_ip}" if exp.source_ip else "")
    profiles = load_profiles(exp.raw_file, start, end, source_ip=exp.source_ip)
    plc = load_plc_csv(exp.plc_file, offset_s=exp.plc_offset_s)
    _check_plc_offset(profiles, plc, exp)  # on the raw heights, before levelling
    profiles, level_angle, level_offset = process_profiles(profiles)
    sensors: dict[str, SideSensor] = {}
    if exp.three_sensor:   # the three-sensor twin: the bead's flanks from the two side sensors
        profiles, sensors = merge_side_sensors(profiles, exp, start, end)

    # Join the machine PLC log by timestamp. This keeps only the profiles the log covers — scanned inside it and
    # laid down after it began; record the surviving raw index span (a contiguous head/tail trim, arrival_time
    # being monotonic) so dataAnalysis can load the matching raw slice for the overlay cell.
    covered = [i for i, p in enumerate(profiles)
               if p.arrivalTime is not None and plc.time[0] <= p.arrivalTime <= plc.time[-1]]
    if not covered:
        raise ValueError("No profiles overlap the PLC log time window")
    scanned = profiles
    profiles = join_plc_to_profiles(profiles, plc)
    if not profiles:
        raise ValueError("No profile was laid down inside the PLC log time window")
    first = covered[-1] + 1 - len(profiles)  # those laid down before the log began are the first ones scanned
    assert profiles[0] is scanned[first] and profiles[-1] is scanned[covered[-1]], \
        "PLC coverage is not a contiguous profile block"
    raw_start, raw_end = start + first, start + covered[-1] + 1

    # Clean the segment/defect run structure before measuring it: bridge sub-5 mm floor gaps and drop
    # sub-10 mm filament blips from the noisy per-profile categorisation. Needs physical distances
    # (rollerbandSpeedAtScan, from the join), so it runs here — before the run-based measures below.
    clean_flat_runs(profiles)
    # Label the stretches printed as continuous filament, an occasional rupture included (vs breaking zones);
    # the shape analysis below skips the segments that lie in one.
    classify_continuous_zones(profiles)      # -> isContinuousZone

    # Filament-segment volume runs here (not in process_profiles) because it needs the physical
    # inter-profile distances, which depend on rollerbandSpeedAtScan — only populated by the PLC join above.
    measure_filament_volume(profiles)  # -> segmentVolume, sliceVolume
    measure_run_lengths(profiles)      # -> segmentLength (filament runs), defectLength (pure-floor runs)
    # Per-segment shape (thinning / rupture) along the print path; needs the cleaned segments
    # and the physical spacing, so it runs here alongside the other run-based measures. Analyses only
    # discrete segments: at least SEGMENT_SHAPE_MIN_LENGTH_MM long and not in a continuous zone.
    measure_segment_shape(profiles)    # -> segmentBody{Area,Width,Height}{Thinning,Steadiness}, segmentCriticalArea,
                                       #    segmentRuptureLength, segmentSection

    # Provenance of the cache: which run it is and what it was built from (file attributes only).
    provenance = {"experiment": exp.key, "material": exp.material,
                  "plc_file": exp.plc_file, "plc_offset_s": exp.plc_offset_s,
                  "nozzle_to_sensor_m": NOZZLE_TO_SENSOR_DISTANCE_M}
    if exp.source_ip is not None:  # single-sensor captures have no sensor selection to record
        provenance["source_ip"] = exp.source_ip
    if exp.three_sensor and exp.side_ips is not None:
        provenance.update(sensors="three", left_ip=exp.side_ips[0], right_ip=exp.side_ips[1],
                          **merge_attributes(sensors))
    save_profiles(profiles, cache_file, kind="processed", source_file=exp.raw_file,
                  raw_start=raw_start, raw_end=raw_end,
                  level_angle=level_angle, level_offset=level_offset, **provenance)
    if sensors:   # the side sensors' own frames, for the rows the cache holds (the sensors index all frames read)
        save_sides(cache_file, sensors, first, covered[-1] + 1)
    logger.info("Done: wrote %d processed profiles to %s (raw span [%d:%d])",
                len(profiles), cache_file, raw_start, raw_end)


def merge_side_sensors(profiles: list[profileData], exp: Experiment, start: int, end: int
                       ) -> tuple[list[profileData], dict[str, SideSensor]]:
    """The extra step of a three-sensor twin: merge the two side sensors into the processed centre profiles.

    Reads the side sensors from the run's raw capture, pairs their frames with the centre profiles (the centre
    sensor's frames [start:end) of the capture) and aligns them (`sensorMerge.align_side_sensors`), then merges
    every profile (`sensorMerge.merge_profiles`): the cloud becomes the merged one and width, heights and area are
    measured on it; the one-laser values stay as `areaTopDown` / `widthTopDown`. Returns the merged profiles and
    the paired and aligned side sensors (what the cache records of them: `sensorMerge.merge_attributes`,
    `save_sides`).
    """
    if exp.side_ips is None or exp.source_ip is None:
        raise ValueError(f"run {exp.key} has no side sensors to merge")
    centre_id, centre_arrival, frames = load_side_sensors(exp.raw_file, exp.source_ip, exp.side_ips)
    sensors = align_side_sensors(profiles, centre_id[start:end], centre_arrival[start:end], frames, exp.side_ips)
    merged = merge_profiles(profiles, sensors)
    for line in merge_summary_lines(merged):
        logger.info(line)
    return merged, sensors


def _check_plc_offset(profiles: list[profileData], plc: PlcLog, exp: Experiment) -> None:
    """Log THIS run's automatic PLC clock-offset estimate next to the offset actually used.

    For information only: the run is always joined with its day's offset from the registry; the estimate
    (belt stop/start in the profiles vs. the log) never changes the result. Warns when it differs from the
    offset used by more than `OFFSET_CHECK_TOLERANCE_S`.
    """
    result = estimate_plc_offset_error(profiles, plc, search_s=OFFSET_CHECK_SEARCH_S)
    if result is None:
        logger.info("PLC offset check: no belt stop/start inside run %s — no automatic estimate to compare "
                    "with the %.1f s used", exp.key, exp.plc_offset_s)
        return
    error_s, agreement = result
    level = logging.WARNING if abs(error_s) > OFFSET_CHECK_TOLERANCE_S else logging.INFO
    logger.log(level, "PLC offset check: run %s is joined with the day's %.1f s; its automatic estimate "
               "(belt stop/start) is %.2f s (difference %+.2f s, agreement %.3f) — for information, not used",
               exp.key, exp.plc_offset_s, exp.plc_offset_s + error_s, error_s, agreement)


def estimate_offsets(keys: list[str]) -> None:
    """Estimate the PLC clock offset of each named run from scratch and log the median per experiment day.

    For comparison with the offsets in `datasetConfig.PLC_OFFSET_S_BY_DAY` (which the pipeline uses). The
    per-day median is the robust figure: single runs can be off by a few seconds, and a run without
    a belt stop/start gives no estimate. Reads the raw files only; writes nothing.
    """
    by_day: dict[str, list[float]] = {}
    for key in keys:
        exp = get_experiment(key)
        profiles = load_profiles(exp.raw_file, source_ip=exp.source_ip)
        result = estimate_plc_offset_error(profiles, load_plc_csv(exp.plc_file, offset_s=0.0))
        if result is None:
            logger.info("%s (%s): no belt stop/start to align — no estimate", exp.key, exp.day)
            continue
        offset_s, agreement = result
        logger.info("%s (%s): PLC clock offset %.2f s (agreement %.3f)", exp.key, exp.day, offset_s, agreement)
        by_day.setdefault(exp.day, []).append(offset_s)
    for day, offsets in by_day.items():
        logger.info("%s: median %.2f s over %d run(s), spread %.2f..%.2f s — registry (used): %s", day,
                    float(np.median(offsets)), len(offsets), min(offsets), max(offsets),
                    PLC_OFFSET_S_BY_DAY.get(day, "no entry"))


def check_alignment(keys: list[str]) -> None:
    """Check how the PLC log is aligned to the profiles of each named run — both corrections the join makes.

    The clock offset (the day's value in `datasetConfig.PLC_OFFSET_S_BY_DAY`) against the run's own belt-stop
    estimate (`estimate_plc_offset_error`), and the nozzle -> sensor distance (`NOZZLE_TO_SENSOR_DISTANCE_M`)
    against what the run's clean speed steps imply (`estimate_nozzle_distance`). Reads the processed caches
    (with their points, for the belt stops) and the PLC logs; writes nothing. Logs one line per run ending in
    "OK" or "CHECK" (a warning) — run it after recording a new experiment day.
    """
    for key in keys:
        exp = get_experiment(key)
        profiles = load_profiles(exp.processed_file)
        offset = estimate_plc_offset_error(profiles, load_plc_csv(exp.plc_file, offset_s=exp.plc_offset_s),
                                           search_s=OFFSET_CHECK_SEARCH_S)
        steps = estimate_nozzle_distance(profiles)
        ok = True
        if offset is None:
            clock = f"clock offset {exp.plc_offset_s:.1f} s used, no belt stop to check it"
        else:
            ok &= abs(offset[0]) <= OFFSET_CHECK_TOLERANCE_S
            clock = (f"clock offset {exp.plc_offset_s:.1f} s used, belt stops say "
                     f"{exp.plc_offset_s + offset[0]:.2f} s ({offset[0]:+.2f} s)")
        if not steps:
            nozzle = f"nozzle->sensor {NOZZLE_TO_SENSOR_DISTANCE_M:.2f} m used, no clean speed step to check it"
        else:
            distance = float(np.median([d for *_, d in steps]))
            ok &= abs(distance - NOZZLE_TO_SENSOR_DISTANCE_M) <= ALIGNMENT_DISTANCE_TOLERANCE_M
            each = ", ".join(f"{d:.2f} m at {v0:g}->{v1:g} m/s" for _, v0, v1, d in steps)
            nozzle = f"nozzle->sensor {NOZZLE_TO_SENSOR_DISTANCE_M:.2f} m used, speed steps say {each}"
        logger.log(logging.INFO if ok else logging.WARNING, "%s (%s): %s; %s -> %s", exp.key, exp.day, clock, nozzle,
                   "OK" if ok else "CHECK")


def check_sensors(keys: list[str]) -> None:
    """Check how the two side sensors of each named run pair and align with its centre sensor.

    Per run and side sensor: the share of centre frames that have a side frame of the same trigger, the rigid
    transform into the centre frame — given as the angle between the two SENSORS (the run's own levelling taken
    off), which the mount fixes and so must come out the same in every run of a day — how well the two sensors
    then agree on the bead tops and on the floor, and the frame lag. Reads the one-laser processed caches (with
    their points) and the raw captures; writes nothing. Run it after recording a new experiment day.
    """
    for key in keys:
        exp = get_experiment(key)
        if exp.side_ips is None or exp.source_ip is None:
            logger.info("%s (%s): a single-sensor capture — no side sensors to check", exp.key, exp.day)
            continue
        profiles = load_profiles(exp.processed_file)
        attrs = read_file_attrs(exp.processed_file)
        sensors = load_aligned_sides(exp.raw_file, exp.source_ip, exp.side_ips, profiles,
                                     int(attrs["raw_start"]), int(attrs["raw_end"]))
        level_angle = float(np.degrees(float(attrs["level_angle"])))
        logger.info("%s (%s): side sensors against the centre sensor (centre levelled by %+.3f deg)\n%s",
                    exp.key, exp.day, level_angle, "\n".join(sensor_check_lines(sensors, level_angle)))


def compare_run_setups(keys: list[str]) -> None:
    """Compare each named run's one-laser cache with its three-sensor twin's cache, field by field.

    `keys` are run keys with or without the twin suffix. Per run: which per-profile values are identical in the
    two results and which changed by how much (`sensorMerge.compare_setups`). Reads the two caches (values only);
    writes nothing.
    """
    for key in keys:
        base = key[:-len(THREE_SENSOR_SUFFIX)] if key.endswith(THREE_SENSOR_SUFFIX) else key
        one = load_profiles(get_experiment(base).processed_file, scalars_only=True)
        three = load_profiles(get_experiment(base + THREE_SENSOR_SUFFIX).processed_file, scalars_only=True)
        logger.info("%s against %s\n%s", base, base + THREE_SENSOR_SUFFIX, "\n".join(compare_setups(one, three)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Process raw LIDAR profiles into the processed cache.")
    parser.add_argument("keys", nargs="*", help="run key(s) from datasetConfig.EXPERIMENTS (default: ACTIVE)")
    parser.add_argument("--estimate-offset", action="store_true",
                        help="only estimate the PLC clock offset of the named runs (no processing, writes nothing)")
    parser.add_argument("--check-alignment", action="store_true",
                        help="only check the clock offset and the nozzle->sensor distance of the named, processed "
                             "runs against the data (writes nothing)")
    parser.add_argument("--check-sensors", action="store_true",
                        help="only check how the side sensors of the named, processed runs pair and align with "
                             "the centre sensor (writes nothing)")
    parser.add_argument("--compare-setups", action="store_true",
                        help="only compare the one-laser cache of the named runs with their three-sensor twin's, "
                             "field by field (writes nothing)")
    args = parser.parse_args()
    if args.estimate_offset:
        estimate_offsets(args.keys or [get_experiment().key])
    elif args.check_alignment:
        check_alignment(args.keys or [get_experiment().key])
    elif args.check_sensors:
        check_sensors(args.keys or [get_experiment().key])
    elif args.compare_setups:
        compare_run_setups(args.keys or [get_experiment().key])
    else:
        for run_key in args.keys or [None]:
            main(run_key)
