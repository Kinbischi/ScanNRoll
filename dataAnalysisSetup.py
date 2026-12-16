"""Shared setup for the `dataAnalysis` plot workbench: imports, display config, tunable constants, and a
cached data loader — so every `dataAnalysis` cell can be run first in a fresh kernel.

Each cell starts with `from dataAnalysisSetup import load, ...` + `raw, processed = load()`. Importing this
module (once per kernel) sets the PyVista + matplotlib (Qt) display config; `load()` reads the processed
cache and reconstructs raw ("before") once and caches it, so repeated cell runs are instant. The 2D analysis
cells use `processed = load_runs()` instead: one or several runs as ONE list (`datasetConfig.ACTIVE_RUNS`),
without the point data. This is NOT a processing module — it only wires up the workbench (no
`process_profiles` here); the cache is built by `profileProcessing.py`.
"""
import importlib
import logging
import math
import os
from collections.abc import Callable, Iterator
from dataclasses import replace

import numpy as np
import pyvista as pv

import datasetConfig
import profile3Dplotting
from featureComparison import compare_features, plot_mass_balance
from featurePlcTrends import DEFAULT_FEATURES, plot_feature_plc_trends
from featureProportion import PROPORTION_SUBJECTS, plot_feature_proportion
from plcData import ALL_PLC_COLUMNS
from profileLoading import load_profiles, read_file_attrs
from profilePointsClass import profileData
from profileProcessingAlgorithms import mass_balance_lines, unlevel_profiles
from sensorMerge import load_aligned_sides, load_sides, sensor_check_lines, side_profiles
from sensorOverlay import plot_sensor_overlay

logger = logging.getLogger(__name__)

pv.global_theme.notebook = False  # show() pops the native interactive window (not a static inline image)

# Interactive matplotlib backend so the 2D plot widgets (checkboxes / radios in compare_features and
# plot_feature_plc_trends) work — otherwise the 2D cells render a static image. `IPython.get_ipython()`
# returns the running kernel (or None outside IPython), so this configures the backend even from a module.
try:
    from IPython import get_ipython
    _ip = get_ipython()
    if _ip is not None:
        _ip.run_line_magic("matplotlib", "qt")
except (ImportError, AttributeError):
    pass

PROFILE_STEP = 1   # draw every Nth profile  (3D subsampling; points ~ total / (PROFILE_STEP * POINT_STEP))
POINT_STEP = 2     # draw every Nth point
VOXEL_SIZE = 10    # keep one point per cube of this edge (profile units, 0.01 mm; None = off) — see plottingClass
# Preprocessing view with SEVERAL runs prebuilt (`iter_runs_with_raw`): keep every Nth profile of each run. The view
# holds the raw cloud, the floor and the filament per run — about 0.8 GB per 24 000 profiles drawn in full, too
# much for all runs at once. A kept profile keeps all its points; one run alone is drawn in full.
PREPROCESSING_RUNS_STEP = 4
# Sensor-view layers of the preprocessing view (`sensor_view_loader`), for a run drawn in full: every Nth profile.
# What the three sensors see is about three times the processed cloud's points; a kept profile keeps its points
# (thinned by POINT_STEP as usual). Several runs loaded together are thinned by PREPROCESSING_RUNS_STEP already.
SENSOR_VIEW_STEP = 3

# Per-segment shape features for the 2D stepwise plot (thinning / rupture; one value per segment)
# — compared per speed level. The body steadiness values are heat-map-only (see
# HEATMAP_FEATURES), so they are excluded here; the stepwise plot focuses on the thinning rates + geometry.
SEGMENT_SHAPE_FEATURES = ("segmentBodyAreaThinning", "segmentBodyWidthThinning", "segmentBodyHeightThinning",
                          "segmentCriticalArea", "segmentCriticalWidth", "segmentRuptureLength")

# y-features for the stepwise feature-vs-PLC cell (+ the print-head pressure and the derived pipePressureDifference,
# per level). Both width measures (flank/outer) and both heights (p95/smooth) are included, as in the heat map / other
# 2D plots.
# (The fields of a three-sensor twin are not listed here: the cells add `sensor_features()` when a twin is shown.)
PLC_FEATURES = ("widthFlank", "widthOuter", "heightP95", "heightSmooth", "areaSimpson", "areaShoelace",
                "segmentVolume", "segmentLength", "defectLength",
                "breakDensity", "breakFrequency",  # per ~1 m belt piece; frequency likely temporary
                "filamentShare",                   # % of the belt covered by filament, per ~1 m belt piece
                "massBalance",                     # filament volume / pumped volume in %, per ~1 m belt piece
                "massBalanceTotal",                # the same per run and speed level: all its belt added up
                "pipePressureDifference", "pressurePrintHead",   # pressures at deposition, per level
                "drawRatio",
                *SEGMENT_SHAPE_FEATURES)

# Heat-map features: geometry + PLC colour the filament points; defectLength, the 0/1 flags, the segmentSection
# phase code and segmentShapeStatus colour all points. bodyThinning + segFlags expand to sub-panels; only
# segmentShapeStatus is categorical.
HEATMAP_FEATURES = ("widthFlank", "widthOuter", "heightP95", "heightSmooth", "areaSimpson", "areaShoelace",
                    "segmentVolume", "segmentLength", "defectLength",
                    "segmentBodyAreaThinning", "segmentBodyWidthThinning", "segmentBodyHeightThinning",
                    "segmentBodyAreaSteadiness", "segmentBodyWidthSteadiness", "segmentBodyHeightSteadiness",
                    "segmentCriticalArea", "segmentCriticalWidth", "segmentRuptureLength",  # did it rupture? -> segmentShapeStatus 6
                    "isNotFlat", "isSegment", "isContinuousZone",
                    "segmentShapeStatus", "segmentSection")

_cache: dict = {}  # in-process cache of ONE loaded run (so repeated cell runs don't reload); keyed by "key"
_run_cache: dict = {}  # the runs of the latest `load_runs` call: (run key, with points?) -> its profile list
_sensor_cache: dict = {}  # the side sensors of ONE run (`load_sensors`): "key" + "sensors"


def _read_run(exp: datasetConfig.Experiment, scalars_only: bool = False) -> "tuple[list, dict]":
    """Read one run's processed cache and tag every profile with its run key + material (`experiment`,
    `material`). Returns (profiles, the cache's file attributes). Fails with the command to build the cache
    if it does not exist yet; warns if the cache was built from another raw file than the registry lists."""
    if not os.path.exists(exp.processed_file):
        raise FileNotFoundError(f"Run {exp.key} has no processed cache yet ({exp.processed_file}); "
                                f"build it with `python profileProcessing.py {exp.key}`")
    profiles = load_profiles(exp.processed_file, scalars_only=scalars_only)   # levelled columnar cache
    attrs = read_file_attrs(exp.processed_file)
    if attrs.get("source_file") != exp.raw_file:
        logger.warning("Cache %s was built from %r, but the registry lists %r for run %s — reprocess it",
                       exp.processed_file, attrs.get("source_file"), exp.raw_file, exp.key)
    for p in profiles:
        p.experiment, p.material = exp.key, exp.material
    return profiles, attrs


def load(key: str | None = None, force: bool = False) -> "tuple[list, list]":
    """Load one run's processed cache + reconstruct raw ("before"), caching the result. Returns (raw, processed).
    `raw` is what the centre sensor recorded, before the levelling (`_raw_profiles`) — also for a three-sensor
    twin, whose `processed` cloud is the merged one.

    `key` names a run in `datasetConfig.EXPERIMENTS`; the default is `datasetConfig.ACTIVE`, re-read from the
    file on every call — so switching runs is: edit `ACTIVE`, re-run the cell (no kernel restart).

    One run is cached in-process, so running any cell that calls `load()` is instant after the first load;
    asking for a different run replaces it. Pass `force=True` to re-read the cache from disk (e.g. after
    reprocessing) without restarting the kernel.
    """
    if key is None:
        importlib.reload(datasetConfig)  # pick up an edited ACTIVE / registry without restarting the kernel
    exp = datasetConfig.get_experiment(key)
    if force or _cache.get("key") != exp.key:
        processed, attrs = _read_run(exp)
        raw = _raw_profiles(exp, processed, attrs)  # "before"
        print(f"Run {exp.key} ({exp.material}): {len(raw)} raw (reconstructed) / {len(processed)} processed profiles")
        _cache.clear()
        _cache.update(key=exp.key, raw=raw, processed=processed)
    return _cache["raw"], _cache["processed"]


def _one_laser(exp: datasetConfig.Experiment) -> datasetConfig.Experiment:
    """The one-laser run of `exp`: itself, or for a three-sensor twin the run it is the twin of."""
    if not exp.three_sensor:
        return exp
    return replace(exp, key=exp.key[:-len(datasetConfig.THREE_SENSOR_SUFFIX)], three_sensor=False)


def _twin(exp: datasetConfig.Experiment) -> datasetConfig.Experiment:
    """The three-sensor twin of `exp` (itself if it is one)."""
    return exp if exp.three_sensor else replace(exp, key=exp.key + datasetConfig.THREE_SENSOR_SUFFIX,
                                                three_sensor=True)


def _centre_profiles(exp: datasetConfig.Experiment, attrs: dict) -> "list | None":
    """The centre sensor's own processed profiles (the one-laser cache, with points) for the rows of the cache
    of three-sensor twin `exp` (`attrs`: that cache's file attributes) — what the twin's merged cloud was built
    from. None if the one-laser cache is missing or holds other profiles."""
    one = _one_laser(exp)
    if not os.path.exists(one.processed_file):
        return None
    one_attrs = read_file_attrs(one.processed_file)
    if any(int(one_attrs[name]) != int(attrs[name]) for name in ("raw_start", "raw_end")):
        return None
    return _read_run(one)[0]


def _raw_profiles(exp: datasetConfig.Experiment, processed: list, attrs: dict, step: int = 1) -> list:
    """The centre sensor's profiles before the levelling ("raw"), index-aligned with `processed` — the profiles
    of the run's cache, of which the caller kept every `step`-th. Reconstructed by undoing the levelling
    (`unlevel_profiles`; `attrs`: the cache's file attributes).

    For a three-sensor twin the profiles taken back are the centre sensor's own, from the run's one-laser cache:
    the twin's cloud is the merged one, which no sensor recorded. Without a matching one-laser cache the merged
    cloud is taken back instead, and a line says so.
    """
    angle, offset = float(attrs["level_angle"]), float(attrs["level_offset"])
    if exp.three_sensor:
        centre = _centre_profiles(exp, attrs)
        if centre is not None:
            return unlevel_profiles(centre[::step], angle, offset)
        print(f"Run {exp.key}: no one-laser cache of the same profiles — 'raw' is the merged cloud before the "
              "levelling, not the centre sensor's recording")
    return unlevel_profiles(processed, angle, offset)


def load_sensors(key: str | None = None, force: bool = False) -> "tuple[list, list, dict]":
    """Load one three-sensor run for the sensor views. Returns (raw, processed, sensors).

    `raw` / `processed` are the centre sensor's profiles as `load()` gives them (the one-laser cache and the same
    profiles before the levelling). `sensors` is `{"left": SideSensor, "right": SideSensor}`: the two side
    sensors read from the run's raw capture, paired with the centre profiles frame by frame and aligned to
    them with one rigid transform each (`sensorMerge`). Prints how well they pair and align.

    The side sensors come from the run's three-sensor cache when that holds them (a second or two: paired and
    aligned exactly as the twin was merged); otherwise from the raw capture, which takes about 45 s and fits the
    alignment anew. Either way the result is cached in-process (one run), so re-running a cell is instant.
    `key` / `force` as in `load()`. Raises ValueError for a single-sensor capture.
    """
    if key is None:
        importlib.reload(datasetConfig)  # pick up an edited ACTIVE without restarting the kernel
    exp = datasetConfig.get_experiment(key)
    if exp.side_ips is None or exp.source_ip is None:
        raise ValueError(f"Run {exp.key} is a single-sensor capture — it has no side sensors to show")
    if exp.three_sensor:   # the sensor views start from the one-laser result: the twin's own run
        exp = datasetConfig.get_experiment(exp.key[:-len(datasetConfig.THREE_SENSOR_SUFFIX)])
        print(f"The sensor views show the one-laser run {exp.key} with its side sensors (asked for: its twin)")
    raw, processed = load(exp.key, force=force)
    if force or _sensor_cache.get("key") != exp.key:
        attrs = read_file_attrs(exp.processed_file)
        sensors, source = _side_sensors(exp, processed)
        _sensor_cache.clear()
        _sensor_cache.update(key=exp.key, sensors=sensors, source=source,
                             lines=sensor_check_lines(sensors, math.degrees(float(attrs["level_angle"]))))
    print(f"Run {exp.key}: side sensors against the centre sensor (from {_sensor_cache['source']})\n"
          + "\n".join(_sensor_cache["lines"]))
    return raw, processed, _sensor_cache["sensors"]


def _side_sensors(exp: datasetConfig.Experiment, centre: "list | None" = None) -> "tuple[dict, str]":
    """The paired and aligned side sensors for the rows of run `exp`'s cache (`exp`: a three-sensor capture, as
    the one-laser run or as its twin). Returns (sensors, where they come from).

    From the run's three-sensor cache when that holds them and covers the same profiles (`sensorMerge.load_sides`).
    Otherwise from the raw capture, paired and fitted on the one-laser profiles — `centre`, the one-laser
    profiles with their points, if the caller has them (else they are read).
    """
    one, twin = _one_laser(exp), _twin(exp)
    attrs = read_file_attrs(exp.processed_file)
    rows = (int(attrs["raw_start"]), int(attrs["raw_end"]))
    if os.path.exists(twin.processed_file):
        twin_attrs = read_file_attrs(twin.processed_file)
        if (int(twin_attrs["raw_start"]), int(twin_attrs["raw_end"])) == rows:
            sensors = load_sides(twin.processed_file)
            if sensors is not None:
                return sensors, f"the three-sensor cache of {twin.key}"
    if centre is None or exp.three_sensor:   # the fit needs the one-laser profiles with their points
        centre, _ = _read_run(one)
    one_attrs = read_file_attrs(one.processed_file)
    if (int(one_attrs["raw_start"]), int(one_attrs["raw_end"])) != rows:
        raise ValueError(f"the caches of {one.key} and {twin.key} do not hold the same profiles — reprocess both")
    sensors = load_aligned_sides(one.raw_file, one.source_ip, one.side_ips, centre, *rows)
    return sensors, (f"the raw capture — `python profileProcessing.py {twin.key}` stores them in the "
                     "three-sensor cache, from where they load in a second or two")


def sensor_view_loader(keys: "tuple[str, ...] | list[str] | None" = None, step: int = PREPROCESSING_RUNS_STEP
                       ) -> "Callable[[str], dict[str, list] | None] | None":
    """For the preprocessing view's button "load sensor views" (`plottingClass.plot_preprocessing(sensor_views=)`):
    a function that returns, for a run key, everything each sensor of the run sees, in the run's levelled frame —
    `{"left": profiles, "right": profiles}` for a one-laser run (its own cloud is the centre sensor's view), and
    with `"centre": profiles` first for a three-sensor twin: the centre sensor's own profiles from the run's
    one-laser cache, since the twin's cloud is the merged one. Each side frame is the one the merge pairs with
    the profile.

    The lists are index-aligned with the run as `iter_runs_with_raw(keys, step)` yields it: one run alone is
    there in full, and its sensor views fill every SENSOR_VIEW_STEP-th profile (the others are empty: three more
    clouds in full do not fit in memory); several runs are thinned to every `step`-th profile, all filled.
    Nothing is read until the function is called — per run, when the button is pressed; the side sensors come
    from the three-sensor cache where that holds them, else from the raw capture (about a minute).

    Returns None if none of the runs is a three-sensor capture (the view then has no such button); the function
    returns None for a run without side sensors.
    """
    keys = _run_keys(keys)
    if all(datasetConfig.get_experiment(key).side_ips is None for key in keys):
        return None
    run_step = 1 if len(keys) == 1 else step

    def load_sensor_views(key: str) -> "dict[str, list] | None":
        exp = datasetConfig.get_experiment(key)
        if exp.side_ips is None:
            return None
        sensors, source = _side_sensors(exp)
        print(f"Run {exp.key}: side sensors loaded from {source}")
        fill = SENSOR_VIEW_STEP if run_step == 1 else run_step
        views = {name: side_profiles(sensor, sensor.merge_partner(), step=fill)[::run_step]
                 for name, sensor in sensors.items()}
        if exp.three_sensor:
            rows = next(iter(sensors.values())).pairing.partner.shape[0]
            centre = _centre_profiles(exp, read_file_attrs(exp.processed_file))
            if centre is None:
                print(f"Run {exp.key}: no one-laser cache of the same profiles — the centre sensor's view is "
                      "limited to the points the merge kept")
            empty = np.empty(0)
            views = {"centre": [profileData(f"centre_{row:06d}", centre[row].x, centre[row].z)
                                if centre is not None and row % fill == 0
                                else profileData(f"centre_{row:06d}", empty, empty)
                                for row in range(rows)][::run_step], **views}
        return views

    return load_sensor_views


def _run_keys(keys: "tuple[str, ...] | list[str] | None") -> "tuple[str, ...]":
    """The run keys a multi-run call works on: `keys`, or by default `datasetConfig.ACTIVE_RUNS` — just the
    `ACTIVE` run when that is empty — re-read from the file (no kernel restart needed after an edit)."""
    if keys is None:
        importlib.reload(datasetConfig)  # pick up an edited ACTIVE_RUNS / ACTIVE without restarting the kernel
        keys = datasetConfig.ACTIVE_RUNS or (datasetConfig.ACTIVE,)
    keys = tuple(keys)
    if not keys:
        raise ValueError("no run keys given")
    if len(set(keys)) != len(keys):
        raise ValueError(f"a run is listed twice: {keys}")
    return keys


def sensor_features(keys: "tuple[str, ...] | list[str] | None" = None) -> "tuple[str, ...]":
    """The fields only a three-sensor twin carries (`profile3Dplotting.SENSOR_FEATURES`: the top-down area and
    width, the floor-contact width, the side views used, lifted, the mismatch between the sensors) when a twin
    is among the runs shown — else nothing.

    The cells add this to their feature lists, so the fields are offered exactly when a run has them: a view of
    one-laser runs keeps its lists as they are, and with a twin next to a one-laser run the fields are offered
    and simply stay empty for the one-laser run.

    Args:
        keys: run keys as for `load_runs` / `iter_runs`. Default: `datasetConfig.ACTIVE_RUNS`, or just the
            `ACTIVE` run when that is empty.
    """
    twin_shown = any(datasetConfig.get_experiment(key).three_sensor for key in _run_keys(keys))
    return profile3Dplotting.SENSOR_FEATURES if twin_shown else ()


def iter_runs(keys: "tuple[str, ...] | list[str] | None" = None) -> "Iterator[list]":
    """Yield the runs one at a time, each as its own tagged list of processed profiles WITH its points.

    For building something run by run — the heat map — without holding every run's points at once: a run
    with its points takes several hundred MB, and it is only needed while its clouds are built. Nothing is
    kept between runs. A single run goes through `load()` instead, so it stays cached like before and
    re-running the cell does not reload it.

    Args:
        keys: run keys from `datasetConfig.EXPERIMENTS`. Default: `datasetConfig.ACTIVE_RUNS`, or just the
            `ACTIVE` run when that is empty.
    """
    keys = _run_keys(keys)
    if len(keys) == 1:
        yield load(keys[0])[1]
        return
    for number, key in enumerate(keys, start=1):
        exp = datasetConfig.get_experiment(key)
        if _cache.get("key") == exp.key:        # already in memory from load()
            profiles = _cache["processed"]
        elif (exp.key, True) in _run_cache:     # already in memory, with points, from load_runs()
            profiles = _run_cache[(exp.key, True)]
        else:
            profiles, _ = _read_run(exp)
        print(f"Run {number} of {len(keys)}: {exp.key} ({exp.material}), {len(profiles)} processed profiles")
        yield profiles


def iter_runs_with_raw(keys: "tuple[str, ...] | list[str] | None" = None,
                       step: int = PREPROCESSING_RUNS_STEP) -> "Iterator[tuple[list, list]]":
    """Yield the runs one at a time as (raw, processed): each run's processed profiles WITH their points and what
    the centre sensor recorded for them, before the levelling (`_raw_profiles`: reconstructed from the cache's
    `level_angle` / `level_offset`; for a three-sensor twin from the run's one-laser cache).

    For the preprocessing view (`plottingClass.plot_preprocessing`), which builds its layers run by run. With
    several runs every run is thinned to every `step`-th profile before anything is built — the layers of all
    runs in full do not fit in memory; the belt travel between the kept profiles stays right, since it is
    speed x time. Nothing is kept between runs. A single run goes through `load()` instead: in full, and cached.

    Args:
        keys: run keys from `datasetConfig.EXPERIMENTS`. Default: `datasetConfig.ACTIVE_RUNS`, or just the
            `ACTIVE` run when that is empty.
        step: with several runs, keep every `step`-th profile of each.
    """
    keys = _run_keys(keys)
    if len(keys) == 1:
        yield load(keys[0])
        return
    for number, key in enumerate(keys, start=1):
        exp = datasetConfig.get_experiment(key)
        profiles, attrs = _read_run(exp)
        processed = profiles[::step]
        del profiles  # the profiles left out are not needed any more
        raw = _raw_profiles(exp, processed, attrs, step)
        print(f"Run {number} of {len(keys)}: {exp.key} ({exp.material}), {len(processed)} profiles "
              f"(every {step}{'th' if step > 3 else ('st', 'nd', 'rd')[step - 1]} one)")
        yield raw, processed


def load_runs(keys: "tuple[str, ...] | list[str] | None" = None, points: bool = False,
              force: bool = False) -> list:
    """Load one or several runs as ONE list of processed profiles, for the 2D analysis cells.

    The runs follow each other in the order given; every profile carries its run key and material
    (`experiment`, `material`), and whatever is measured along the profile sequence stops at the change from
    one run to the next (`profileProcessingAlgorithms.capture_ids`). So the list can be handed to any 2D
    plot like a single run; with several runs the plot offers to compare them by material or by run.

    Args:
        keys: run keys from `datasetConfig.EXPERIMENTS`. Default: `datasetConfig.ACTIVE_RUNS`, or just the
            `ACTIVE` run when that is empty — both re-read from the file on every call, so switching is:
            edit the line, re-run the cell (no kernel restart).
        points: also load the cross-section points (`x` / `z` / `floorMask`). Off by default — the 2D plots
            read only the per-profile values, which loads several times faster in a fraction of the memory.
        force: re-read the caches from disk (e.g. after reprocessing).

    The runs of the latest call stay cached in-process, so re-running a cell is instant; runs no longer
    asked for are dropped.
    """
    keys = _run_keys(keys)
    kept: dict = {}
    pooled: list = []
    for key in keys:
        exp = datasetConfig.get_experiment(key)
        if not exp.use and len(keys) > 1:
            logger.warning("Run %s is marked as set aside in the registry (%s) but is loaded together with "
                           "other runs", exp.key, exp.note or "no note")
        # a run already held WITH its points serves a values-only request too
        slot = (exp.key, True) if (exp.key, True) in _run_cache and not force else (exp.key, points)
        if force or slot not in _run_cache:
            _run_cache[slot], _ = _read_run(exp, scalars_only=not points)
        kept[slot] = _run_cache[slot]
        pooled.extend(kept[slot])
    _run_cache.clear()
    _run_cache.update(kept)
    materials = list(dict.fromkeys(datasetConfig.get_experiment(key).material for key in keys))
    what = f"Run {keys[0]}" if len(keys) == 1 else f"{len(keys)} runs together ({' + '.join(keys)})"
    print(f"{what}: {len(pooled)} processed profiles, {'with points' if points else 'values only'}; "
          f"material: {' | '.join(materials)}")
    return pooled


# Public workbench surface: what the dataAnalysis cells import from here (data loader + the plot entry points,
# re-exported modules/constants, and the tunable config). Declared so re-exports don't read as unused imports.
__all__ = ["load", "load_runs", "iter_runs", "iter_runs_with_raw", "profile3Dplotting", "compare_features",
           "plot_feature_plc_trends", "PREPROCESSING_RUNS_STEP",
           "load_sensors", "plot_sensor_overlay", "sensor_view_loader", "sensor_features",
           "plot_mass_balance", "mass_balance_lines",
           "plot_feature_proportion", "ALL_PLC_COLUMNS", "DEFAULT_FEATURES", "PROPORTION_SUBJECTS",
           "PROFILE_STEP", "POINT_STEP", "VOXEL_SIZE",
           "SEGMENT_SHAPE_FEATURES", "PLC_FEATURES", "HEATMAP_FEATURES"]
