"""Regression safety net for big changes: check the results of a real run against a stored baseline.

Snapshots the May Exp1 processed cache plus the headless numbers behind the 2D plots, and compares the
current state against that snapshot. Use it for every big change (CLAUDE.md §15): `save` before touching
the code, `compare` after every step. A behaviour-preserving step must report "identical"; a deliberate,
agreed rule change is followed by a new `save`. A tool, off the pipeline — nothing imports it.

    python regressionCheck.py save              # store the baseline (refuses to replace an existing one)
    python regressionCheck.py save --overwrite  # replace the baseline after an agreed change
    python regressionCheck.py compare           # current cache + plot numbers vs. the baseline
    python regressionCheck.py reprocess Exp1Good MayExp1   # process again into a temporary file, compare with the cache

The baseline lives next to the cache in the git-ignored data folder: a file copy of the cache
(`*.baseline.h5`) and the plot numbers (`*.baseline_plots.json`). New datasets / attributes in the current
cache (e.g. an added field) are reported but allowed; anything present in the baseline must be unchanged.

`reprocess` makes any run's existing cache its own baseline: it runs the pipeline of today's code for the
named run(s) into a temporary file and compares that file with the run's cache, dataset by dataset. It writes
nothing in the data folder, so it is the check for "does the code still produce this cache?" — for a run the
May Exp1 baseline does not cover (e.g. a September run), and without overwriting anything.

The plot numbers are read from the plot classes' internals on purpose (they are the values the plots draw),
so this file has to follow those classes when they are refactored.
"""
import argparse
import json
import logging
import shutil
import sys
import tempfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # headless: the plot classes build their figures off-screen (set before pyplot loads)

import h5py  # noqa: E402  (after the backend selection above)
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from dataAnalysisSetup import PLC_FEATURES  # noqa: E402
from datasetConfig import PROCESSED_FILE, get_experiment  # noqa: E402
from featurePlcTrends import RUN_FEATURES, FeaturePlcPlot  # noqa: E402
from featureProportion import FeatureProportionPlot  # noqa: E402
from profileLoading import load_profiles  # noqa: E402
from profilePointsClass import profileData  # noqa: E402

logger = logging.getLogger(__name__)

BASELINE_CACHE = Path(PROCESSED_FILE).with_suffix(".baseline.h5")
BASELINE_PLOTS = Path(PROCESSED_FILE).with_suffix(".baseline_plots.json")


def _summary(values: "np.ndarray | list[float]") -> list[float]:
    """[finite count, median, mean] of a value set — the fingerprint stored per group."""
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v)]
    if v.size == 0:
        return [0.0, float("nan"), float("nan")]
    return [float(v.size), float(np.median(v)), float(np.mean(v))]


def plot_numbers(profiles: list[profileData]) -> dict:
    """The numbers behind the two aggregating 2D plots (stepwise feature-vs-PLC, proportionality).

    Returns a JSON-serialisable nested dict: `stepwise[channel][feature][level] = [count, median, mean]`,
    `stepwise[channel]["rupturingStartSpeed"] = [value, lower level, upper level]` on the channels that have one,
    and `proportion[subject] = [count, median, mean]`.
    """
    out: dict = {"stepwise": {}, "proportion": {}}

    stepwise = FeaturePlcPlot(profiles, kind="stepwise", features=PLC_FEATURES, profile_step=1)
    for channel in stepwise._channels:
        levels = stepwise._levels(channel)
        xr = stepwise._level[channel]  # each shown profile's level of the channel (NaN on a transient)
        per_feature: dict = {}
        for feature in stepwise._features:
            if feature in RUN_FEATURES:  # one value per segment / defect run
                per_level, _ = stepwise._run_level_values(feature, channel)
                per_feature[feature] = {f"{lv:g}": _summary(per_level.get(float(lv), [])) for lv in levels}
            else:                        # one value per profile
                yv = stepwise._phys[feature]
                per_feature[feature] = {f"{lv:g}": _summary(yv[xr == lv]) for lv in levels}
        start = stepwise._rupturing_start(channel)  # the speed from which on the filament ruptures regularly
        if start is not None:
            per_feature["rupturingStartSpeed"] = [float(v) for v in start]
        out["stepwise"][channel] = per_feature

    proportion = FeatureProportionPlot(profiles)
    out["proportion"]["n_segments"] = [float(proportion._n), float("nan"), float("nan")]
    out["proportion"]["segment_speed"] = _summary(proportion._speed)
    for subject, column in proportion._table.items():
        out["proportion"][subject] = _summary(column)

    plt.close("all")
    return out


def _flatten(tree: dict, prefix: str = "") -> dict[str, list[float]]:
    """Flatten the nested plot-number dict to {"a/b/c": [numbers]} for a line-by-line comparison."""
    flat: dict[str, list[float]] = {}
    for key, value in tree.items():
        path = f"{prefix}/{key}" if prefix else str(key)
        if isinstance(value, dict):
            flat.update(_flatten(value, path))
        else:
            flat[path] = [float(v) for v in value]
    return flat


def _same_numbers(a: list[float], b: list[float]) -> bool:
    """Exact equality of two number lists, treating NaN as equal to NaN."""
    return len(a) == len(b) and bool(np.array_equal(np.array(a), np.array(b), equal_nan=True))


def compare_plot_numbers(current: dict, baseline: dict) -> list[str]:
    """Differences between two plot-number dicts as readable lines (empty = identical)."""
    cur, base = _flatten(current), _flatten(baseline)
    problems = [f"missing in current: {key}" for key in base if key not in cur]
    problems += [f"new in current: {key} = {cur[key]}" for key in cur if key not in base]
    for key in base:
        if key in cur and not _same_numbers(cur[key], base[key]):
            problems.append(f"changed: {key}: baseline {base[key]} -> current {cur[key]}")
    return problems


def _datasets(f: h5py.File) -> dict[str, h5py.Dataset]:
    """Every dataset in an HDF5 file, keyed by its path."""
    found: dict[str, h5py.Dataset] = {}

    def visit(name: str, obj: object) -> None:
        if isinstance(obj, h5py.Dataset):
            found[name] = obj

    f.visititems(visit)
    return found


def _same_array(a: np.ndarray, b: np.ndarray) -> bool:
    """Exact array equality (NaN == NaN for float data; plain equality for strings / ints / bools)."""
    if a.shape != b.shape:
        return False
    if a.dtype.kind == "f" and b.dtype.kind == "f":
        return bool(np.array_equal(a, b, equal_nan=True))
    return bool(np.array_equal(a, b))


def compare_caches(current_file: str, baseline_file: str) -> tuple[list[str], list[str]]:
    """Compare two processed caches dataset by dataset and attribute by attribute.

    Returns (problems, additions): `problems` = anything in the baseline that is missing or different in the
    current cache; `additions` = datasets / attributes only the current cache has (allowed, informational).
    """
    problems: list[str] = []
    additions: list[str] = []
    with h5py.File(current_file, "r") as cur, h5py.File(baseline_file, "r") as base:
        cur_sets, base_sets = _datasets(cur), _datasets(base)
        for name, base_ds in base_sets.items():
            if name not in cur_sets:
                problems.append(f"dataset missing: {name}")
            elif not _same_array(cur_sets[name][...], base_ds[...]):
                problems.append(f"dataset changed: {name}")
        additions += [f"new dataset: {name}" for name in cur_sets if name not in base_sets]
        for key, base_value in base.attrs.items():
            if key not in cur.attrs:
                problems.append(f"attribute missing: {key}")
            elif not _same_array(np.asarray(cur.attrs[key]), np.asarray(base_value)):
                problems.append(f"attribute changed: {key}: baseline {base_value!r} -> current {cur.attrs[key]!r}")
        additions += [f"new attribute: {key} = {cur.attrs[key]!r}" for key in cur.attrs if key not in base.attrs]
    return problems, additions


def save_baseline(overwrite: bool) -> int:
    """Store the current cache + plot numbers as the baseline. Returns a process exit code."""
    if not Path(PROCESSED_FILE).exists():
        logger.error("No processed cache at %s — run profileProcessing.py first", PROCESSED_FILE)
        return 2
    if (BASELINE_CACHE.exists() or BASELINE_PLOTS.exists()) and not overwrite:
        logger.error("A baseline already exists (%s). Pass --overwrite to replace it.", BASELINE_CACHE)
        return 2
    numbers = plot_numbers(load_profiles(PROCESSED_FILE))
    shutil.copyfile(PROCESSED_FILE, BASELINE_CACHE)
    BASELINE_PLOTS.write_text(json.dumps(numbers, indent=1))
    logger.info("Baseline saved: %s and %s", BASELINE_CACHE, BASELINE_PLOTS)
    return 0


def compare_baseline() -> int:
    """Compare the current cache + plot numbers with the baseline. Returns 0 if identical, 1 if not."""
    if not (BASELINE_CACHE.exists() and BASELINE_PLOTS.exists()):
        logger.error("No baseline found (%s) — run `python regressionCheck.py save` first", BASELINE_CACHE)
        return 2
    cache_problems, additions = compare_caches(PROCESSED_FILE, str(BASELINE_CACHE))
    plot_problems = compare_plot_numbers(plot_numbers(load_profiles(PROCESSED_FILE)),
                                         json.loads(BASELINE_PLOTS.read_text()))
    for line in additions:
        logger.info("allowed addition — %s", line)
    for line in cache_problems + plot_problems:
        logger.warning(line)
    if cache_problems or plot_problems:
        logger.warning("DIFFERENT: %d cache difference(s), %d plot-number difference(s)",
                       len(cache_problems), len(plot_problems))
        return 1
    logger.info("IDENTICAL: processed cache and plot numbers match the baseline")
    return 0


def reprocess_and_compare(keys: list[str]) -> int:
    """Process each named run again with today's code and compare the result with the run's existing cache.

    The pipeline writes into a temporary folder (removed afterwards); the cache in the data folder is only
    read. Returns 0 if every run comes out identical, 1 if one differs, 2 if a cache is missing.
    """
    from profileProcessing import main as process_run  # here, not at the top: only this action needs the pipeline

    worst = 0
    for key in keys:
        exp = get_experiment(key)
        if not Path(exp.processed_file).exists():
            logger.error("Run %s has no processed cache to compare with (%s)", key, exp.processed_file)
            worst = max(worst, 2)
            continue
        with tempfile.TemporaryDirectory(prefix="reprocess_check_") as folder:
            fresh = str(Path(folder) / Path(exp.processed_file).name)
            process_run(key, out_file=fresh)
            problems, additions = compare_caches(fresh, exp.processed_file)
        for line in additions:
            logger.info("%s: allowed addition — %s", key, line)
        for line in problems:
            logger.warning("%s: %s", key, line)
        if problems:
            logger.warning("%s: DIFFERENT — today's code does not reproduce the cache (%d difference(s))",
                           key, len(problems))
            worst = max(worst, 1)
        else:
            logger.info("%s: IDENTICAL — today's code reproduces the existing cache", key)
    return worst


def main() -> int:
    parser = argparse.ArgumentParser(description="Baseline regression check for the May Exp1 processed cache.")
    parser.add_argument("action", choices=("save", "compare", "reprocess"))
    parser.add_argument("keys", nargs="*",
                        help="with `reprocess`: run key(s) from datasetConfig.EXPERIMENTS (default: the ACTIVE run)")
    parser.add_argument("--overwrite", action="store_true", help="replace an existing baseline (with `save`)")
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    if args.action == "reprocess":
        return reprocess_and_compare(args.keys or [get_experiment().key])
    return save_baseline(args.overwrite) if args.action == "save" else compare_baseline()


if __name__ == "__main__":
    sys.exit(main())
