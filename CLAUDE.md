# CLAUDE.md

Guidance for AI assistants (and humans) working in this repository. Read this
before editing. It is written to keep behaviour **consistent across models and
sessions** (Sonnet, Opus, future versions). When in doubt, prefer the simplest
change that preserves behaviour.

> **Guiding principle: do not overcomplicate.** This is a single-developer PhD
> research codebase. Favour small, readable, incremental changes over clever
> abstractions or large rewrites. If a task seems to require a big refactor,
> stop and propose it first (see *Large refactors*).

---

## 1. Project purpose

Capture, store, process and visualise 2D laser-line **profiles** from a Baumer
OX200 LIDAR sensor for additive-manufacturing ("Rollerband") research.

**Domain primer (one read and you understand the data):**
- A **profile** = one cross-sectional scan: arrays `x` (across-track position)
  and `z` (height). Units: 1 unit ≈ 0.01 mm.
- The **baseline / floor** = the flat substrate the printed filament sits on; estimated from
  each profile's left/right edges (`get_baseline_from_profileBorder`). Leveling applies
  **one median** rotation + shift to the whole set (keeping the real relative heights
  between profiles) and stores each profile's own floor fit in `m`/`b`.
- **Floor vs filament categorization** = a per-point `floorMask` splitting each profile into the
  flat **floor** (substrate) and the raised **filament** (printed material). Most downstream
  features build on it; a profile with no filament points is **flat**.
- The **width** = how wide the filament is, measured two ways: between the two outermost
  smoothed-slope peaks, and directly as the x-span between the outer filament points.
- The **area** = the filament's cross-section above the shared `z = 0` median floor, measured two
  ways as a cross-check: Simpson integration (`area`) and the shoelace polygon (`shoelaceArea`).
- The **volume / length** = per-run aggregates along the print path (a *segment* = a run of filament
  profiles between flat ones): segment volume (`segmentVolume`, cross-section integrated over the
  segment) and per-profile slab (`sliceVolume`); segment length (`segmentLength`) and the length of
  each pure-floor gap between segments (`defectLength`). Computed after the PLC join (they need the
  physical inter-profile spacing from `rollerbandSpeedAtScan`).
- **PLC data = the machine state at deposition.** The sensor sits 0.5 m of belt downstream of the nozzle, so
  every PLC channel on a profile (`rollerbandSpeed`, `mortarPumpFlow`, pressures, …) is read when its
  cross-section left the nozzle — what shaped it (`plcData.join_plc_to_profiles`; a profile laid down before the
  log began has no machine state and is not kept). The one scan-time value is
  `rollerbandSpeedAtScan`: geometry only (the spacing between profiles), never offered in a plot. Checked
  against the data with `python profileProcessing.py --check-alignment <keys>`.
- **Continuous zone vs breaking zone** = whether a stretch was printed as continuous filament (an occasional
  rupture included; `isContinuousZone`) or ruptures every ~10 cm — decided per profile from a 1 m window of belt
  travel (`classify_continuous_zones`). A segment lying mostly in a continuous zone is a piece of continuous
  filament, not a discrete segment: the shape analysis sorts it out (`segmentShapeStatus` 2). The 2D plots offer
  the zone as a choice (all / continuous / breaking).
- **Break density** = how often the filament breaks at one speed: `breakDensity`, breaks per m of belt, one
  value per ~1 m belt piece of a run's stretch on one speed level (the piece ending at a run's last filament
  is left out). Computed in the stepwise plot only (`featurePlcTrends`), not stored.
- **Filament share** = how much of the belt is covered by filament, in %: `filamentShare`, on the same belt
  pieces as the break density. It keeps falling as the belt gets faster; the break density does not (above the
  rupturing start more speed makes longer gaps, not more breaks).
- **Mass balance** = the filament volume the sensor finds on the belt / the volume the pumps delivered while
  the nozzle laid it, in % (100 = it closes; a volume balance): `massBalance` per belt piece and
  `massBalanceTotal` per run and speed level (all its belt added up) in the stepwise plot, a table per run and
  speed level, and a plot over time (`mass_balance`, `mass_balance_lines`, `plot_mass_balance`): for one run the
  cumulative volumes and the running balance in %, for several runs all of them compared (running balance over
  time, balance per speed level); a three-sensor twin is drawn there with both setups (three sensors solid, one
  laser dashed). The area measure is a parameter. The top-down sensor over-counts (the undercut hidden
  below the bead's widest point counts as material); the pump flow is only roughly known.
- **Rupturing start speed** = the belt speed (or draw ratio) from which on the filament ruptures regularly;
  occasional ruptures happen below it too. Where the share of a speed level's belt in a breaking zone reaches
  50 %, between the highest level still below that and the next level above (`rupturing_start_speed`). The levels
  only bracket it. Per material or per run; a dashed line in the stepwise plot, not stored. Not to be confused
  with the rupture start of one segment (`segmentShape`: where its end rupture begins).
- **Segment shape** = how a segment's cross-section evolves along its length (`measure_segment_shape`):
  a start ramp, a slight **body taper** (the body starts where both the area and the width have settled), and
  usually an **abrupt end rupture**. Summarised per segment by `segmentBody{Area,Width,Height}Thinning`
  (+ `…Steadiness`) and `segmentCriticalArea` / `segmentCriticalWidth` / `segmentRuptureLength` (rupture) —
  broadcast onto every profile of the segment like the volume/length aggregates; `segmentShapeStatus` says why
  a segment was left out (0 = kept). Along-belt windows are in mm, never in profiles (the scan rate and the belt
  speed differ between runs).
- **Three sensors** = the September captures hold, per trigger, a centre profile (top-down) and one from
  each of two **side sensors** (about 46° to either side, same laser line), which see the flanks of the bead
  down to the floor — what the top-down view hides. `sensorMerge` pairs the frames of one trigger through the
  sensors' own frame counters (`pair_frames`; the sensor clocks are not reliable between sensors) and aligns
  each side sensor with ONE rigid transform per run into the levelled centre frame (`fit_sensor_transform`;
  never per profile — the mount is rigid). `merge_profile` then puts one **merged outline** together per
  profile: right sensor from its floor contact up to the hand-over, centre sensor over the middle of the
  bead, left sensor down to its floor contact (a bead whose lower ends cross is **lifted** off the floor; a
  side view that cannot be used keeps the top-down outline). The merged area is about 93 % of the top-down
  area on the round beads of the water/clay 1.375 runs (equal to it within about 1 % on the flat beads of the
  water/clay 2 runs, which have no undercut) and still an upper bound (what no sensor sees counts as
  material). The merged result is the run's
  **three-sensor twin**: key `<run>_3L` (`datasetConfig.THREE_SENSOR_SUFFIX`), built by `get_experiment` from
  the run's entry, processed by the same pipeline with the merge as one extra step, stored in its own cache
  `<raw>_processed3.h5` with the same field names (`areaShoelace` / `widthOuter` are then the merged values,
  `areaTopDown` / `widthTopDown` the one-laser ones). The twin's cache also keeps the side sensors' own frames
  with their pairing and transform (group `/sides`; `sensorMerge.save_sides` / `load_sides`), so the views that
  show them load in seconds instead of reading the raw capture (about 45 s). The one-laser caches are never
  written by it; a twin key goes wherever a run key goes (`ACTIVE`, `ACTIVE_RUNS`, the command line). The fields only a twin carries
  (`profile3Dplotting.SENSOR_FEATURES`: the two top-down values, `contactWidth`, `sideViews`, `isLifted`,
  `mergeMismatch`) are offered in the plots only when a twin is among the runs shown — the workbench cells add
  `dataAnalysisSetup.sensor_features()` to their feature lists (selector group "Sensors"; in the heat map one
  button "merge → values").
- **Registration** (legacy, dormant) = the old attempt at the same: aligning overlapping left/centre/right
  profiles in `x` per profile and joining them (`old/profileRegistration.py`; superseded by `sensorMerge`).

See [ARCHITECTURE.md](ARCHITECTURE.md) for the full pipeline and module map.

---

## 2. Folder & file structure

```
Python/
├── rawProfileUdpCapturing.py             # ACTIVE  acquisition: multi-sensor UDP → HDF5 (source_ip-tagged; warm-up pre-check)
├── rawProfileCheckCapture.py             # TOOL    capture QA: per-sensor NTP sync + dropped-frame completeness (CLI + warm-up)
├── rawProfileViewer.py                   # TOOL    standalone raw-capture 3D viewer (belt-speed slider, coloured by sensor)
├── datasetConfig.py                      # ACTIVE  run registry: one Experiment per run (files, material, day, sensors) + ACTIVE (one run) + ACTIVE_RUNS (runs loaded together) + per-day PLC clock offset + the three-sensor twin key (`<run>_3L`)
├── regressionCheck.py                    # TOOL    baseline check against a real run (May Exp1 cache + plot numbers): save before a big change, compare after every step; `reprocess <key>` = rerun any run into a temporary file and compare with its cache (§15)
├── profileProcessing.py                  # ACTIVE  process entry point: raw → processed cache
├── dataAnalysis.py                       # ACTIVE  plot workbench (# %% cells): cache → 3D plot (raw "before" reconstructed)
├── dataAnalysisSetup.py                  # ACTIVE  dataAnalysis workbench setup: imports, config, cached load() (one run) + load_runs() (several runs as one list) (any cell runnable first)
├── profilePointsClass.py                 # ACTIVE  profileData dataclass ONLY (pure data model)
├── profileProcessingAlgorithms.py        # ACTIVE  processing algorithms (rotate/level/smooth/width/flatness/runs)
├── segmentShape.py                       # ACTIVE  per-segment shape features (thinning / rupture)
├── profileLoading.py                     # ACTIVE  load_profiles/save_profiles (HDF5 columnar-cache I/O) + load_side_sensors (side sensors of a three-sensor capture)
├── sensorMerge.py                        # ACTIVE  three sensors: pair the frames of one trigger, align each side sensor to the centre frame (one rigid transform per run), merge the three views into one outline per profile
├── sensorOverlay.py                      # ACTIVE  matplotlib 2D cross-section viewer of the three sensors (centre / left / right overlaid + the merged outline, slider through the run)
├── plcData.py                            # ACTIVE  PLC machine-log CSV load + join at the deposition moment (+ the two alignment checks)
├── profile3Dplotting.py                  # ACTIVE  PyVista 3D plotting + print-path geometry
├── compareGroups.py                      # ACTIVE  groups several runs by material / run (+ fixed colours) for the comparing 2D plots
├── featureComparison.py                  # ACTIVE  matplotlib 2D feature-vs-time comparison plot
├── featurePlcTrends.py                   # ACTIVE  matplotlib 2D feature-vs-PLC correlation plot (two cells: stepwise box/violin, continuous density+trend)
├── featureProportion.py                  # ACTIVE  matplotlib 2D per-segment proportionality scatter (product-of-powers axes, y=k·x + log-log exponent)
├── printPathFromObj.py                   # SIDE PROJECT (experimental, standalone)  reconstruct print path from a Rhino OBJ mesh + clad it with profiles (numpy+pyvista; off the pipeline)
├── VideoEditing/zoomInsert/              # SIDE PROJECT (video editing)  zoom insert + smoother effects for the presentation video (see VideoEditing/README.md; videos + work/ git-ignored)
├── VideoEditing/profileArea2D/           # SIDE PROJECT (video editing, separate)  standalone 2D clip: one profile's cross-section area varying without breaking (see its README; videos git-ignored)
├── VideoEditing/DigitalTwin/             # SIDE PROJECT (video editing, separate)  3D clip of the printPathFromObj digital twin: defects, layer-by-layer print, profile point clouds (see its README; videos git-ignored)
├── tests/  pytest.ini                    # pytest suite (synthetic data only) + its config
├── HDf5data/  ProfileData/  Pics/        # data & outputs (git-ignored)
├── old/  RandomOther/  testGIthubCircleSquare/  # scratch / experiments (incl. old entry points; old/profileRegistration.py = LEGACY alignment/joining per profile, has the .y bug, superseded by sensorMerge.py)
└── *.md, requirements.txt, .gitignore    # docs & scaffolding
```

**Active vs legacy matters.** Do **not** "fix" or refactor legacy/dormant code
unless explicitly asked — it is kept for reference and is not on the live path.
If you touch legacy code, say so explicitly and explain why.

---

## 3. The one convention you must not break

**Height lives in `z`, position in `x`.** The analysis `profileData` dataclass
has fields `x` and `z` and **no `y`**. Any code reading `.y` off a `profileData`
is legacy and incorrect (it predates the rename). Never introduce new `.y` access
on `profileData`. (In 3D plotting, height is currently mapped into PyVista's y
slot — that is a plotting detail, documented in ARCHITECTURE.md, not a data field.)

There are **two** distinct profile dataclasses — keep them separate:
- `profilePointsClass.profileData` — the analysis model (`x`, `z`, derived fields).
- `rawProfileUdpCapturing.ProfileDataRaw` — the wire/storage model (packet + measurement fields).

Be explicit about which one you mean. Do not merge them in a drive-by edit.

---

## 4. Coding standards

- **Python style:** PEP 8. 4-space indent, `snake_case` functions/variables,
  `PascalCase` classes.
  - *Existing exception:* the class is named `profileData` (lowercase). Do **not**
    mass-rename it — too many call sites. New classes use PascalCase.
- **Imports:** for **new or edited** modules, use explicit imports
  (`from profilePointsClass import profileData, find_smooth_slope`) rather than
  `from x import *`. Don't do a repo-wide import rewrite unless asked; just don't
  add new wildcard imports.
- **Type hints:** add them to **new and modified** functions — parameters and
  return types. Use `list[profileData]`, `np.ndarray`, `Optional[...]`. Don't
  back-fill the entire codebase in one pass.
- **Docstrings:** required on new/modified **public** functions and classes. One
  short summary line; add Args/Returns only when not obvious. Keep math-heavy
  functions' docstrings focused on *what* and *units*, not line-by-line *how*.
- **Readability over cleverness.** Prefer a clear loop to an obscure vectorised
  one-liner unless performance demands it (see *Performance*).
- **Functions stay focused.** If a function does loading *and* parsing *and*
  plotting, that's a smell — but only split it when you're already editing it for
  another reason. No speculative refactors.

---

## 5. Magic constants

The code is full of unit-dependent empirical constants (smoothing window sizes,
peak thresholds, the `20` height/border cutoff, `30`/`50` baseline parameters,
print-path geometry `2000/5000/80000`, UDP address/port, parser byte offsets).
Units are roughly hundredths of a millimetre (the comments note "20 = 0.20 mm").

- When you **add** a tunable number, give it a named constant with a comment
  stating its **meaning and unit**, near the top of the module (or in a future
  `config.py` — see [TODO.md](TODO.md)).
- When you **touch** code containing a magic number, it is fine (encouraged) to
  lift it into a named constant — but **keep the value identical** to preserve
  behaviour.
- Do not invent new "reasonable" values for existing constants; they are tuned to
  real sensor data.

---

## 6. Error handling

- **Boundaries** (file I/O, UDP parsing, HDF5 reads) should fail loudly and
  specifically. Prefer catching concrete exceptions over bare `except Exception`.
  The existing broad `except` in `rawProfileUdpCapturing.run_udp_listener` is known debt —
  don't copy that pattern into new code.
- **Pure processing functions** may assume valid numpy input but should guard the
  documented edge cases the code already handles (e.g. empty / too-short profiles:
  see the `x.shape[0] < 10` guard). Preserve those guards when editing.
- Validate at the point of entry, not deep in the call stack.

---

## 7. Logging

- New code should use the stdlib `logging` module, not `print`. Module-level
  `logger = logging.getLogger(__name__)`.
- Existing `print` calls in `rawProfileUdpCapturing.py` are acceptable to leave; migrate
  them only when doing related work (tracked in [TODO.md](TODO.md)).
- Log levels: `DEBUG` for per-packet/per-profile detail, `INFO` for lifecycle
  ("loaded N profiles"), `WARNING` for recoverable anomalies, `ERROR` for failures.

---

## 8. Testing philosophy

- A small **pytest** suite lives under `tests/` (run `pytest` from the repo root; `pytest.ini`
  holds the config). It covers only a few functions so far — add tests there.
- Start with the **pure, deterministic functions** — highest value, easiest to
  test: `moving_average`, `get_baseline_from_profileBorder`, and width detection
  on synthetic profiles (build a known bump, assert the measured width).
- Tests must not require the sensor, a network, or a display. Generate synthetic
  `profileData` in fixtures.
- A change to processing logic should come with a test that would have caught the
  old behaviour, when practical.
- The synthetic tests do **not** show that real results stayed the same. For a big change,
  also check against a baseline of an existing, already-processed run (see §15).

---

## 9. Performance considerations

- Data is numpy arrays; profiles are modest in size. **Do not pre-optimise.**
- The known hot spot is `registerAndShiftProfiles` (in `old/profileRegistration.py`; `scipy.optimize.minimize`
  with a KDTree query per profile) — but it's dormant. Don't optimise dormant code.
- A few loops build arrays with repeated `np.append` (O(n²)); fine for current
  sizes. If you're already rewriting such a loop, prefer preallocation or list +
  single `np.array`, but don't make that the goal of an unrelated change.
- Profile correctness first, speed only when a real bottleneck is measured.

---

## 10. Architectural principles

- `profilePointsClass` is the **base layer** — it holds only the `profileData` data
  model and must not import other project modules. Keep it dependency-free internally.
- `profileProcessingAlgorithms` sits one layer up: pure processing functions that import
  only `profilePointsClass`. The `process_profiles` pipeline that composes them lives in
  the `profileProcessing.py` entry point.
- Acquisition (`rawProfileUdpCapturing.py`) stays **standalone**. Don't couple it to the
  analysis modules.
- One responsibility per module: loading, processing, plotting, registration,
  acquisition stay separate.
- Data flows one direction: acquisition → storage (HDF5) → loading → processing →
  visualisation. Don't create back-edges.

---

## 11. Avoiding duplicate functionality

- **Search before you write.** Before adding a helper, grep for an existing one
  (baseline fitting, smoothing, peak finding, path geometry all already exist).
- Baseline/floor estimation lives **only** in
  `get_baseline_from_profileBorder` (`profileProcessingAlgorithms.py`). Reuse it; do not
  reimplement a second baseline fit.
- Smoothing goes through `moving_average` (`profileProcessingAlgorithms.py`). Print-path/
  tilt geometry goes through `compute_print_path_and_angle` (`profile3Dplotting.py`).
  Don't fork these.
- What a feature **is**, in one short line, lives only in `FEATURE_EXPLANATION` (`profile3Dplotting.py`, next
  to `FEATURE_DISPLAY`): every plot shows it for the feature selected last (2D: the box above the title,
  `featureComparison.ExplanationLine`; heat map: under the title). A new feature gets its entry there — a test
  compares the two dictionaries.

---

## 12. Rules for modifying existing files

1. **Preserve behaviour** unless the task explicitly asks to change it. Numeric
   results, plot output, and HDF5 layout must stay identical otherwise.
2. Make the smallest change that satisfies the request. Don't reformat unrelated
   lines (keeps diffs reviewable).
3. If you spot debt while editing, **note it in [TODO.md](TODO.md)** rather than
   fixing it inline — unless the fix is trivial and directly related.
4. Keep one logical change per commit.

## 13. Rules for adding new modules

- Place new analysis modules at the repo root alongside the existing ones (flat
  layout — no `src/` package yet; that's a deliberate "keep it simple" choice).
- A new module must declare its dependencies with explicit imports and must not
  create a circular import (respect the layering in §10).
- Add the module to the table in [ARCHITECTURE.md](ARCHITECTURE.md).

## 14. Backwards compatibility

- The **HDF5 schema** (group naming `profile_NNNNNN`, dataset/attribute names in
  `HDF5ProfileWriter`) is a contract with already-captured data files. Don't
  rename or drop fields; only add new optional ones.
- The analysis `profileData` field names are read across modules — adding fields
  is safe (they're `Optional` with defaults); renaming/removing is a breaking
  change that requires updating every call site in the same commit.

## 15. Large refactors

Before any change spanning multiple files or altering structure, **post a short
plan first** and get agreement:
1. Your understanding of the current architecture.
2. The specific problems being addressed.
3. The proposed plan (incremental steps).
4. Expected benefits.
5. Files affected.
Then proceed step by step, keeping the project runnable after each step.

**Check against existing data — before, and after every step.** A big change must be
shown not to alter the results of runs that are already processed, except where a change
is intended. The rule is this principle, not a particular script:
- *Before* touching the code, record what real, already-processed data gives today — for
  the part of the code you are about to change.
- *After every step*, compare against that record. A behaviour-preserving step must come
  out identical.
- Where a result is *meant* to change, say so, show the old and new numbers, and only then
  replace the record.

How the record is made depends on what changes. One ready-made example is
`regressionCheck.py` (`save` before, `compare` after each step; `save --overwrite` after an
agreed change): it covers the May Exp1 processed cache and the numbers behind the
stepwise and proportionality plots. Use it when the change can affect those — a clean
result from it says nothing about anything else. `python regressionCheck.py reprocess <key> ...` covers
any other run's cache: it runs today's pipeline for the run into a temporary file and compares that file
with the run's existing cache, dataset by dataset, writing nothing in the data folder (IDENTICAL = the
code still produces that cache). For other parts (the 3D rendering, another
run, a new output) make the equivalent record first, e.g. values or screenshots from real
data, and extend the script when the check is worth keeping.

## 16. Documentation standards

- Keep [ARCHITECTURE.md](ARCHITECTURE.md) in sync when you change module
  responsibilities or the dependency graph.
- Record notable changes in [CHANGELOG.md](CHANGELOG.md) under `[Unreleased]`.
- Move completed items out of [TODO.md](TODO.md); add newly discovered debt to it.
- Docs are Markdown at the repo root. No `docs/` directory until the project is
  large enough to need it.

---

## 17. Common commands

```bash
# Environment
python -m venv .venv && .venv\Scripts\activate
pip install -r requirements.txt

# Run acquisition (sensor → HDF5)
python rawProfileUdpCapturing.py

# Process raw profiles into the processed cache (run once / when params change)
python profileProcessing.py                      # the run named by datasetConfig.ACTIVE
python profileProcessing.py Exp1Good Exp1Ok      # any registered run(s), by key
python profileProcessing.py --estimate-offset Exp1Good   # only estimate a run's PLC clock offset (writes nothing)
python profileProcessing.py --check-alignment Exp1Good   # check clock offset + nozzle->sensor distance of a processed run
python profileProcessing.py --check-sensors Exp1Good     # check how the two side sensors pair and align with the centre sensor (writes nothing)
python profileProcessing.py Exp1Good_3L                  # process a run's three-sensor twin (side sensors merged in) into its own cache
python profileProcessing.py --compare-setups Exp1Good    # one-laser cache against the twin's, field by field (writes nothing)
python regressionCheck.py reprocess Exp1Good             # does today's code still produce this run's cache? (temporary file, cache untouched)

# Run the tests (synthetic data only)
pytest

# Run the 3D visualisation from the processed cache (needs a display)
python dataAnalysis.py
```

### Build / test / lint (recommended, not yet wired up)

These tools are **not** configured yet — adding them is tracked in
[TODO.md](TODO.md). When present, the expected commands are:

```bash
ruff check .           # lint
ruff format .          # format
mypy .                 # type-check
```

Until then, the only "build" is running the scripts above.

---

## 18. Checklist for future sessions

- [ ] Read this file and [ARCHITECTURE.md](ARCHITECTURE.md) before editing.
- [ ] Confirm whether the file you're touching is **active** or **legacy** (§2).
- [ ] Preserve behaviour; keep magic-number values identical when lifting them.
- [ ] Add type hints + a docstring to anything new you write.
- [ ] No new wildcard imports; no new `.y` access on `profileData`.
- [ ] Record discovered debt in [TODO.md](TODO.md), notable changes in
      [CHANGELOG.md](CHANGELOG.md).
- [ ] For anything structural, propose a plan first (§15).
- [ ] For a big change: baseline of a real run saved first, compared after every step (§15).
- [ ] Don't overcomplicate.
