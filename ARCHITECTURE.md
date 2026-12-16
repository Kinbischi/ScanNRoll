# Architecture

This document describes how the code is structured today — the **as-is** state,
not an aspirational design. It is the reference for understanding the pipeline
before changing anything. For the conventions to follow when changing it, see
[CLAUDE.md](CLAUDE.md); for the backlog of improvements, see [TODO.md](TODO.md).

---

## 1. Overview

The system has two halves that meet at an HDF5 file:

```
 Baumer OX200 ──UDP──►  rawProfileUdpCapturing.py  ──►  HDf5data/*.h5  (raw profile store)
   sensor              (acquisition, standalone)                  │ read
                                                                  ▼
                        profileProcessing.py  ──────►  *_processed.h5  (small processed cache)
                        (process once: level →                    │ read
                         categorise floor/filament → width)           ▼
                                                            dataAnalysis.py
                                                            (plot workbench: cache → 3D)
```

- **Acquisition** (`rawProfileUdpCapturing.py`) is standalone: it shares no imports with the
  analysis code (its only project import is the dependency-light `rawProfileCheckCapture` QA util) and owns
  its own `ProfileDataRaw` dataclass tuned to the wire format. Each profile is tagged with its
  `source_ip`, so one capture file can hold several sensors (e.g. a centre/left/right LIDAR trio
  viewing the same line from different angles).
- **Analysis** (everything else) reads the HDF5 store into a different
  `profileData` dataclass and runs the processing / visualisation pipeline.

> The two dataclasses serve different layers and are now named distinctly —
> `ProfileDataRaw` (wire/storage) vs `profileData` (analysis). They share no
> fields and must not be merged.

---

## 2. Components & responsibilities

| Module | Responsibility | Status |
| ------ | -------------- | ------ |
| `rawProfileUdpCapturing.py` | Receive sensor UDP packets, parse the binary protocol (vectorised point parse), pair Z-profile + measurement blocks, write per-profile groups to HDF5 (tagged with `source_ip`, so multiple sensors share one file). Owns `MeasurementData` and a wire-format `ProfileDataRaw`. Tuned for sustained high-rate multi-sensor capture: enlarged UDP `SO_RCVBUF`, periodic (not per-profile) flush, throttled logging, optional `x`/`z` compression flag, and an automatic **warm-up pre-check** (`rawProfileCheckCapture.summarize`) that reports per-sensor NTP sync + completeness at startup. | Active (standalone) |
| `profilePointsClass.py` | Defines the analysis `profileData` dataclass **only** — the pure data model, no processing logic and no project imports. Besides the measured fields it carries two run tags, `experiment` and `material`, set when a run is loaded for analysis and never stored. | Active |
| `profileProcessingAlgorithms.py` | The processing functions that operate on lists of `profileData`: rotate, level, smooth, width detection, flatness flag, floor/filament categorisation, area, filament-segment volume, run lengths, segment-run cleanup, baseline fit, moving average (+ `FLATNESS_RMS_THRESHOLD`), the along-track spacing helper `profile_advance_distances` (shared with the 3D layout), and the shared definition of a **speed level** used by the per-speed plots: `plateau_levels(values, times)` (a stepwise channel's value counts as a level only where it is held for at least `MIN_LEVEL_DWELL_S`; ramp steps and blips are transients and belong to no level), `profile_times` (the per-profile scan clock), `channel_levels` (the per-speed plots' one entry point: a channel's levels judged on the deposition clock, the belt speed's via `deposition_levels` — on the belt-speed log around the deposition moment — and `drawRatio`'s as the belt-speed levels / the extrusion speed), and `printing_mask` — the one definition of the profiles the per-speed statistics are built on (belt moving at the scan, `IDLE_SPEED`; mortar pump on at the deposition, `PUMP_OFF_FLOW`), and `filament_span` — the belt between each run's first and last filament laid while printing (the empty belt when a print stops before the pump is logged off is no print; used by the break features), and the one **selection of the 2D plots' per-segment / per-gap statistics**, `analysis_runs` (the segments the shape analysis kept, `SEGMENT_KEPT_STATUS`; the gaps inside `filament_span`), with the zone choice (`ZONE_CHOICES`, `zone_mask`, `run_in_zone`, `in_continuous_zone` — a segment / gap belongs to the continuous zone when ≥ `CONTINUOUS_RUN_ZONE_SHARE` of its profiles do). `capture_ids` numbers the runs held in one list (from the `experiment` tag); `profile_advance_distances`, `_contiguous_runs(mask, group)` and `channel_levels` use it so that nothing measured along the profile sequence reaches from one run into the next. The **mass balance** lives here too: `deposited_volumes` (filament volume per profile, for any area field), `pumped_volumes` (what the pumps delivered meanwhile), `mass_balance` (their ratio in %), and `mass_balance_table` / `mass_balance_lines` (per run and speed level). Imports only `profilePointsClass`. | Active |
| `segmentShape.py` | `measure_segment_shape()` — per-segment shape features describing how a filament segment's cross-section evolves along the print path (start ramp → body taper → abrupt rupture): the body thinning family `segmentBody{Area,Width,Height}{Thinning,Steadiness}` (fit over the body plateau, which starts where both the area and the width have settled), `segmentCriticalArea` + `segmentCriticalWidth` + `segmentRuptureLength` (all read at the derivative-cliff **rupture start**), a per-segment sort-out code `segmentShapeStatus` (0 kept, 1–6 why not) and a per-profile `segmentSection` flag (1 body / 2 rupture; start ramp + shoulder NaN). Signals smoothed over 3 mm of belt (`SEGMENT_SHAPE_SMOOTH_MM`). Broadcast per segment like the run aggregates. Imports `profilePointsClass` + `profileProcessingAlgorithms` (run helpers + spacing). | Active |
| `profileLoading.py` | `load_profiles()` / `save_profiles()` — read/write `profileData` to HDF5. `save_profiles` writes the processed cache as a **columnar table** (padded `[N,L]` points, `[N,2]` index pairs, `[N]` scalar columns, names) for fast bulk loading; `load_profiles` reads that, and reads raw acquisition files (`x`/`z` + `arrival_time`, rest ignored), but **rejects** an old per-group *processed* cache with a "reprocess" error. `read_file_attrs()` returns file-level attributes (e.g. `raw_start`/`raw_end`). For a raw **multi-sensor** capture, `load_profiles(..., source_ip=)` / `count_profiles(..., source_ip=)` select one sensor by its `source_ip` attribute (its profiles are interleaved with the other sensors'; `start`/`end` then index that sensor's own sequence); the default None reads every profile, as for a single-sensor capture, and a sensor with no profiles in the file raises. `load_profiles(..., scalars_only=True)` reads a processed cache without its point data (per-profile values only; empty `x` / `z`) — what the 2D plots need, and light enough to hold several runs. The run tags (`experiment`, `material`) are never written. A three-sensor twin's cache also holds `/points/pointSensor` (per-point uint8, which sensor a merged point comes from) — written only when the profiles carry it, so a one-laser cache is unchanged. `load_side_sensors(file, centre_ip, side_ips)` reads the **side sensors** of a multi-sensor capture in one pass: each as a compact `SensorFrames` (points in the sensor's integer units, padded to one matrix; frame counter `block_id`; arrival time), plus the centre sensor's frame counters and arrival times — what `sensorMerge` pairs the frames with. That read is slow (one group per profile in the raw file: about 45 s per run), so a three-sensor twin's cache keeps the side sensors' frames too: `save_side_frames` / `load_side_frames` write and read them as a few large tables in a group `/sides` of the cache, which `load_profiles` never touches. | Active |
| `sensorMerge.py` | **Three-sensor merge: pairing, alignment and the merged outline.** `pair_frames` finds for every centre frame the side frame of the same trigger through the sensors' own frame counters (constant counter offset; the sensor clocks are not reliable between sensors) → `FramePairing` (`partner`, `lagged(n)` for the frame of a neighbouring trigger). `fit_sensor_transform` fits ONE rigid transform per side sensor and run (`SensorTransform`: rotation + two shifts, raw side frame → the run's levelled centre frame) on the surface both sensors see — floor beside the bead and bead top — over ~400 profile pairs, with start values from the data (side floor line → angle and height, bead caps → sideways shift) and a robust least-squares fit. `estimate_frame_lag` measures by how many frames a side sensor sees a cross-section before / after the centre. `align_side_sensors` / `load_aligned_sides` do all of it for a run → `{"left": SideSensor, "right": SideSensor}`; `side_profiles` gives a side sensor's points per centre profile in the common frame (for the 3D view); `sensor_check_lines` the text report. **The merge**: `merge_profile(centre, left, right)` puts one profile's outline together from the three views (right sensor from its floor contact up to the hand-over, centre sensor over the middle of the bead, left sensor down to its floor contact; lower ends that cross = a lifted bead, cut at the crossing; a side view that cannot be used keeps the centre's points) → `MergedProfile`; `merge_profiles(centre, sensors)` does it for a run and returns NEW profiles whose `x` / `z` / `floorMask` are the merged cloud (`pointSensor` per point), with `widthOuter`, the heights and `areaShoelace` measured again on it by the pipeline's own functions and the one-laser values kept as `areaTopDown` / `widthTopDown`, plus `contactWidth`, `sideViews`, `isLifted`, `mergeMismatch`; `merge_summary_lines` reports it. Each side sensor is paired at the whole frame nearest to its measured lag (`SideSensor.merge_lag`). `merge_attributes` are the cache attributes that record the merge (transforms, agreement, frames paired, frame lag); `compare_setups(one, three)` lists which per-profile values are identical in a run's one-laser result and its twin and which changed by how much. Imports `profileLoading` (`SensorFrames`, `load_side_sensors`), `profilePointsClass`, `profileProcessingAlgorithms` (`get_baseline_from_profileBorder`, the width / height / area measures) + `scipy.optimize`. | Active |
| `sensorOverlay.py` | `plot_sensor_overlay()` — matplotlib **2D cross-section viewer** of a three-sensor run: the centre (red), left (blue) and right (green) profile of one trigger in the common frame; slider + arrow keys through the run; a strip with the bead height over the run and ticks where a side frame is missing (click to jump); a switch to each sensor's own raw frame; per side sensor a choice of the frame of the trigger before / after (starting at the frame the merge pairs). Over the points it draws the **merged outline** of the profile shown, with the merged and the top-down area in the title (key `o` hides it). A button "run numbers" (key `i`) shows the numbers of the whole run (`merge_profiles` + `merge_summary_lines`, computed on the first press). Reads only. Imports `profilePointsClass`, `profileProcessingAlgorithms` (unit factor, `_filament_area_shoelace`) + `sensorMerge` (`SideSensor`, `merge_profile`). | Active |
| `plcData.py` | Load the machine PLC log (YT-Scope CSV) and join it to the profiles by timestamp. Owns the staging `PlcLog` dataclass, `load_plc_csv(path, offset_s)` (channels looked up **by column name**, so the log's column order and any additional columns don't matter; FILETIME→Unix, corrected by the clock offset passed in), `join_plc_to_profiles` (keeps only the profiles the log covers: scanned inside it and laid down after it began), and `estimate_plc_offset_error` (finds how far an applied clock offset is off by aligning belt stop/start in the two streams — the profiles freeze while the belt stands still, the logged `rollerbandSpeed` is 0 — which has no transport delay; logged per run for information and available to estimate a day's offset, but the pipeline joins with the day's offset from the registry). The join reads **every channel at the deposition** of the scanned cross-section, `NOZZLE_TO_SENSOR_DISTANCE_M` (0.5 m) of belt travel before the scan (`deposition_sample_indices`), under its plain name, and stores that moment as `depositionTime`; only the belt speed at the scan is kept apart, as `rollerbandSpeedAtScan` (the spacing between profiles, geometry only). `estimate_nozzle_distance` checks the 0.5 m against the data (how late the bead reacts to a speed step). `PLC_COLUMNS` = the 10 raw CSV channels (drives parsing); `ALL_PLC_COLUMNS` = those + `DERIVED_PLC_COLUMNS` (`drawRatio` = belt speed / extrusion speed, `pipePressureDifference` — `profileData` properties computed from the raw channels, no cache slot) = the channel set the plots offer, in the order of `PLC_GROUPS` (speed / flow / press / head / belt; the heat map gives each group its own labelled rows). `extrusionSpeed` (total pump flow / nozzle area, m/s) is a property too and feeds the draw ratio, but is not offered: the mortar pump is only ever off or at 1.03 L/min, so it is 0 or 0.0546 m/s (up to 0.0578 m/s where the second pump runs, May Exp2 / Exp3). `drawRatio` is empty while the mortar pump is off (no print). Imports only `profilePointsClass`. | Active |
| `profile3Dplotting.py` | `plottingClass` — PyVista 3D rendering; builds the print path (per-profile along-track advance from `rollerbandSpeed` × dt, via `profile_advance_distances`, imported from `profileProcessingAlgorithms`) & tilt angles and places each profile along it — a serpentine **snake** (default; straights of `PATH_STRAIGHT_LENGTH` joined by U-turns of `PATH_TURN_RADIUS`) or one straight **linear** strip (`path="linear"`). Points are batched into one actor per `plot()` call (filterable by `category=` floor/filament and `section=` segment phase, `SEGMENT_SECTIONS`). Owns `FEATURE_DISPLAY` (feature → unit factor + label), the heat-map's display map, and `FEATURE_EXPLANATION` (feature → what it is, in one short line; `feature_explanation()`), which every plot shows for the feature selected last — the heat map under its title. The feature heat map (`plot_feature_heatmap`) takes one run or several: every run is prebuilt (`_HeatmapRun`), one is shown at a time and a run radio switches between them; each point stores only its profile's row number and the colours are filled from per-profile tables. For a three-sensor capture the preprocessing view can also show everything each sensor sees: `plot_preprocessing(sensor_views=...)` puts a button "load sensor views" at the top of the layer column; pressed, it loads them for the run shown (per run, nothing is read before) and the ticks "centre sensor" / "left sensor" / "right sensor" take its place (`SENSOR_VIEW_LAYERS`, colours `SENSOR_CLOUD_COLOURS`: centre red, left blue, right green). A one-laser run's own floor and filament are the centre sensor's view, so there "centre sensor" only recolours them. For a **three-sensor twin** the preprocessing view draws floor and filament as one cloud per sensor (`pointSensor`; `plot(..., sensor=)`) and gets a **"by sensor"** tick that recolours those clouds in place — no second copy of the points (`add_layer_toggles`: an optional sixth layer element `tints`). `FEATURE_DISPLAY` / `SELECTOR_CATEGORIES` (group "Sensors") know the twin's fields `areaTopDown`, `widthTopDown`, `contactWidth`, `sideViews`, `isLifted`, `mergeMismatch` — `SENSOR_FEATURES`, one list for every plot; in the heat-map selector they sit behind ONE parent button (`EXPANDER_GROUPS["mergeValues"]`, shown as "Sensors: merge → values") whose sub-panel lists them, like the body-thinning family. | Active |
| `compareGroups.py` | Groups the runs held in one profile list for the comparing 2D plots: `COMPARE_BY` ("material" / "run"), `compare_groups(profiles, by)` → one `Group` (label, colour, per-profile mask) per material — its runs pooled — or per run, `group_index`, `run_count`. Also fixes the colours, so a group looks the same in every plot: each material has a base colour and, in run mode, its runs are shades of it. Imports only `profilePointsClass` + matplotlib's colour maps. | Active |
| `featureComparison.py` | `compare_features()` — matplotlib 2D comparison of per-profile features + PLC channels over time: a lone curve → its real units; several shown → an **"overlay y-axis" toggle** picks a shared real-unit axis when they share a unit (`shared_unit()`, incl. cross-family conversion like mL/min→L/min) else a robust normalised 0–1 overlay (percentile-clipped). Category-grouped, colour-matched `CheckButtons` panel to toggle/smooth curves. Owns the shared `_feature_values`/`_scale_range`/`_normalise`/`shared_unit` helpers. A list holding several runs shows one run at a time, picked with a **run radio** (each run on its own time axis; the 0–1 scales are fixed over all runs loaded). A line above the plot says what the feature ticked last is (`ExplanationLine`, shared with the other 2D plots). Also `plot_mass_balance()` (`MassBalancePlot`): for one run the cumulative pumped and measured filament volume over the deposition time and, below, the running balance in %; with several runs an **"all runs"** view first (every run's running balance over time + its balance per belt-speed level against the belt speed); a three-sensor twin is drawn with both setups (merged area solid, the one-laser area it keeps dashed). Imports `profilePointsClass` + `FEATURE_DISPLAY` + `feature_explanation` + `group_by_category` + `compareGroups` + `profileProcessingAlgorithms` (the mass-balance volumes and table). | Active |
| `featurePlcTrends.py` | `plot_feature_plc_trends()` — matplotlib 2D feature-vs-PLC correlation plot, one `kind` per call: `"stepwise"` (discrete channel on x → box/violin per level) or `"continuous"` (hexbin density + trend, with **any subject on either axis** — a shared feature+channel pool feeds a single-select x-picker and multi-select y-panel, both category-grouped, so feature-vs-channel / channel-vs-channel / feature-vs-feature all work); Spearman r; several y → central trend lines on a shared real-unit axis (`shared_unit`) or normalised 0–1 per the **"overlay y-axis" toggle**. Live median/mean statistic radio, and (stepwise) a box/violin shape radio + channel radio (the belt speed `rollerbandSpeed` — the default — the draw ratio, the mixing speed and the two pumps; all read at deposition); constant channels force-shown; only printing profiles (`printing_mask`); fixed x-axis (stepwise). Segment/defect features are aggregated **per run** in the stepwise view (one point per segment/defect) with a >3-runs box rule and >0.5 m / cross-level exclusions; a **count strip** under the stepwise plot shows per level how many segments the drawn numbers rest on (`n=` per panel in the "panels" layout). Stepwise-only **break features** (`breakDensity` breaks / m, `breakFrequency`) are computed per ~1 m belt piece of each run's stretch on one level (`_cut_pieces`; the piece ending at a run's last filament left out), one datapoint per piece, a level drawn from one piece on. The **filament share** (`filamentShare`, % of the belt covered by filament) is measured on the same pieces. The **rupturing start speed** (`rupturing_start_speed`: where the share of a level's belt in a breaking zone reaches 50 %, between two neighbouring levels) is marked as a dashed line on the belt-speed and draw-ratio axes. With several runs a **"compare by" radio** (material / run) draws one colour per group, one feature at a time: stepwise as group lines on one axes or as one box-plot panel per group (**"groups as" radio**), continuous as one trend line per group over the pooled density. A line above the plot says what the subject clicked last is — a y feature or the x channel (`featureComparison.ExplanationLine`). Reuses `featureComparison`'s value/scale helpers, `FEATURE_DISPLAY`, `group_by_category`, `compareGroups`, and `profileProcessingAlgorithms._contiguous_runs`. | Active |
| `featureProportion.py` | `plot_feature_proportion()` — matplotlib **per-segment** proportionality scatter (one point per filament segment, run-collapsed like the stepwise run features). Each axis is a **product of up to two `feature ^ power` terms**, built live from four radio columns (x·term1/2, y·term1/2 + a power radio each), so you can test relations like `rollerbandSpeed · segmentCriticalWidth ∝ segmentCriticalArea²` (the default; the belt speed at deposition, like every PLC subject). Two readouts: a through-origin fit `y = k·x` (k, R², Pearson r) and the log-log fitted exponent m (the measured power); a linear/log-log axes toggle. Per-segment scalars = nan-median over the segment's printing profiles (`printing_mask`; a broadcast feature = its constant); colour = per-segment belt speed. With several runs a **"compare by" radio** colours the points by material or run instead and fits each group on its own (one line + one readout row per group). The segments are the ones the shape analysis kept (`profileProcessingAlgorithms.analysis_runs`), narrowed by a **zone radio** (all / continuous / breaking). A line above the plot says what the feature of the term clicked last is (`featureComparison.ExplanationLine`). Reuses `featureComparison._feature_values`, `FEATURE_DISPLAY`, `compareGroups`, and `profileProcessingAlgorithms.analysis_runs`. | Active |
| `old/profileRegistration.py` | Align overlapping profiles in x (ICP / `minimize`), detect left/right/centre profiles, join them into a combined profile. Superseded by `sensorMerge.py` (one rigid transform per run instead of a fit per profile); moved to `old/` on 2026-12-12 and kept untouched for reference (it still reads the `.y` field `profileData` no longer has). | Legacy (in `old/`) |
| `datasetConfig.py` | **Run registry.** One frozen `Experiment` entry per run in `EXPERIMENTS` (raw file, PLC log, experiment day, water/clay ratio, VMA %, sensor to read, the two side sensors recorded in the same file — `side_ips`, left then right; `LEFT_SENSOR_IP` / `RIGHT_SENSOR_IP` — `use` flag, note; `three_sensor` marks a **three-sensor twin**: not an entry of its own, but what `get_experiment("<run>" + THREE_SENSOR_SUFFIX)` (e.g. `Exp1Good_3L`) builds from the run's entry — the same recording with the side sensors merged in, with its own cache `<raw>_processed3.h5` and the material label extended by ", 3 lasers"; a twin key goes wherever a run key goes), plus `PLC_OFFSET_S_BY_DAY` (how far the PLC clock runs ahead of the capture PC, one value per experiment day — the hand measurement of the day, checked against the data; how each value was arrived at is documented next to the table and in §4.1 "PLC clock offset") `ACTIVE` (the run the entry points use by default) and `ACTIVE_RUNS` (the runs the heat-map cell and the 2D analysis cells load together; empty = just `ACTIVE`). `get_experiment(key)` looks a run up; `processed_file` / `material` / `plc_offset_s` are derived properties. It holds only facts about the recording — every run is processed by the same code with the same constants. `RAW_FILE` / `PLC_FILE` / `PROCESSED_FILE` remain as fixed aliases of the May Exp1 run (`LEGACY_KEY`) for the side projects that address its profiles by index; they do **not** follow `ACTIVE`. | Active |
| `profileProcessing.py` | **Entry point (process).** Hosts the `process_profiles()` pipeline (composes the algorithm functions in order) and the run script `main(key)`: look the run up in the `datasetConfig` registry → load raw HDF5 → process → join the PLC log at the deposition of each cross-section (keeps only the profiles the log covers) → write that run's processed-HDF5 cache with provenance attributes. `python profileProcessing.py` processes `ACTIVE`; `python profileProcessing.py <key> ...` any registered run(s). Each run is joined with its day's PLC clock offset from the registry; its own automatic belt stop/start estimate is logged next to it for information only and never changes the result (a warning only when the two differ by more than 5 s — on the May day they are known to differ by about 2 s, see below). `python profileProcessing.py --estimate-offset <key> ...` only estimates the offset of the named runs from scratch and logs the median per day, for comparison with the registry; `--check-alignment <key> ...` checks both corrections of processed runs against the data — the offset with the belt stops, the 0.5 m nozzle → sensor distance with the bead delay at speed steps — and ends each run's line in OK or CHECK; `--check-sensors <key> ...` reports how the two side sensors of processed three-sensor runs pair and align with the centre sensor (share of frames paired, the angle between the sensors, the agreement on bead tops and floor, the frame lag). All three write nothing. `main(key, out_file=...)` writes the cache somewhere else than the run's own path (used by `regressionCheck.py reprocess`). For a **three-sensor twin** (`python profileProcessing.py Exp1Good_3L`) `main` takes one more step after `process_profiles`: `merge_side_sensors` reads, pairs and aligns the side sensors and merges every profile (`sensorMerge.merge_profiles`); everything after it (PLC join, segments, volume, shape) is the same code on the merged profiles, and the twin's own cache is written — the one-laser cache is not touched. `--compare-setups <key> ...` compares a run's one-laser cache with its twin's, field by field (`sensorMerge.compare_setups`; writes nothing). Run once per run / when processing params change. | Active |
| `dataAnalysis.py` | **Entry point (plot workbench).** Cell-based (`# %%`) file: each cell self-bootstraps from `dataAnalysisSetup` (`from dataAnalysisSetup import …` + `raw, processed = load()`) so any cell can be run first, then plots flexibly in 3D (PyVista, native window) — a togglable preprocessing overlay + the feature heat-map — plus the 2D feature-vs-time comparison and feature-vs-PLC correlation views. The 2D cells take `processed = load_runs()` — one or several runs as one list; with several, the stepwise, continuous and proportionality plots compare them by material or by run and the feature-vs-time plot shows one at a time — and the heat-map cell builds from `iter_runs()` (one run at a time; several runs get a run switch). The 3D preprocessing cell builds from `iter_runs_with_raw()` (raw + processed per run; several runs get the same run switch and are thinned to fit in memory). One **three-sensor** cell takes `raw, processed, sensors = load_sensors()`: the 2D cross-section viewer (`plot_sensor_overlay`); in 3D the three sensors are layers of the preprocessing cell, loaded with its button "load sensor views" (`sensor_view_loader()`). The viewer cell and the tuning cell always take the single `ACTIVE` run. No processing on this path (uses the cache, not `process_profiles`). | Active |
| `dataAnalysisSetup.py` | **Workbench setup for `dataAnalysis`.** Imports, display config (PyVista + matplotlib Qt backend), the tunable constants (`PROFILE_STEP` / feature lists), and a cached `load(key=None)` (one run's processed cache + raw reconstruction; the default run is `datasetConfig.ACTIVE`, re-read on every call so editing it switches runs without a kernel restart; `load("<key>")` loads any registered run; `load(force=True)` re-reads from disk). One run is held at a time. `load_runs(keys=None, points=False)` returns one or several runs as ONE tagged list for the 2D analysis cells (default `datasetConfig.ACTIVE_RUNS`, else the `ACTIVE` run; values only unless `points=True`; the runs of the latest call stay cached). `iter_runs(keys=None)` yields the same runs one at a time WITH their points, keeping nothing — for the heat map, which needs a run's points only while it builds that run's clouds. `load_sensors(key=None)` returns `(raw, processed, sensors)` of one three-sensor run for the sensor views: the centre profiles as `load()` gives them plus the two side sensors, paired and aligned — from the run's three-sensor cache when that holds them (`sensorMerge.load_sides`: a second or two, and exactly as the twin was merged), else read from the raw capture and fitted (`load_aligned_sides`; about 45 s for the first call of a run, then cached); it prints how they pair and align and where they came from. `sensor_view_loader(keys=None)` returns the function the preprocessing view's button "load sensor views" calls: for a run key, what its sensors see — the two side sensors, and for a twin also the centre sensor from the one-laser cache — index-aligned with the run as `iter_runs_with_raw` yields it (None when no run is a three-sensor capture). The "raw" profiles `load()` / `iter_runs_with_raw()` return are always what the centre sensor recorded, before the levelling (`_raw_profiles`): for a twin they are taken from the run's one-laser cache, not from the twin's merged cloud. `sensor_features(keys=None)` returns the fields only a three-sensor twin carries (`profile3Dplotting.SENSOR_FEATURES`) when a twin is among the runs shown, else nothing — the cells add it to their feature lists, so a view of one-laser runs keeps its lists (and looks) as before. Importable so every cell can be run first. | Active |
| `regressionCheck.py` | **Regression safety net for big changes** (see CLAUDE.md §15). `save` snapshots the May Exp1 processed cache plus the headless numbers behind the aggregating 2D plots (stepwise feature-vs-PLC incl. the pooled break values, proportionality); `compare` checks the current cache + plot numbers against that snapshot (additions allowed, changes reported). Baseline files live next to the cache in the git-ignored data folder. `reprocess <key> ...` makes any run's existing cache its own baseline: it runs today's pipeline for the run into a temporary file and compares that file with the cache dataset by dataset, writing nothing in the data folder. Imports the plot classes + `dataAnalysisSetup` constants (+ `profileProcessing` for `reprocess`); nothing imports it. | Tool (temporary) |
| `rawProfileViewer.py` | Standalone diagnostic viewer for a **raw** multi-sensor capture: stacks every profile into one 3D PyVista cloud spaced along the print axis by a hypothetical belt speed (discrete-step slider), placing each profile at its own timestamp (sensor clock when synced, else the common PC arrival clock for unsynced multi-sensor files) and colouring by sensor. Off the analysis pipeline; imports `numpy` + `pyvista` + `profileLoading`/`profilePointsClass`. | Tool (standalone) |
| `rawProfileCheckCapture.py` | Capture QA: `summarize()` / `check_capture()` report per-sensor profile count, NTP time-sync, rate, and dropped frames — drops counted on each sensor's **own** clock (so PC arrival jitter can't fake them), and the GO/NOT-READY verdict is driven by the **sync** gate. Used both as a CLI on a saved file and by `rawProfileUdpCapturing`'s warm-up pre-check. Imports only `h5py` + `numpy`. | Tool (standalone) |
| `printPathFromObj.py` | **Side project (experimental, opt-in) — NOT part of the pipeline; trying out an extra feature.** Reconstructs the print path of an arbitrary printed object from a Rhino swept-tube **OBJ mesh** (each `usemtl` group → ordered ring-centroids) and caches it to NPZ; visualises the path coloured by build height (layer-reveal slider) and an optional **cladding** that hangs real measured `profileData` cross-sections along it as ribs + a swept surface (style / colour / defect toggle buttons, reveal + bead-opacity sliders, red defect markers & pillars). Standalone `# %%` workbench; top-level imports only `numpy` + `pyvista` (lazily reads the processed cache via `profileLoading`/`datasetConfig` only to fetch sample profiles). OBJ + NPZ caches live in git-ignored `ColumnData/`. | Side project (experimental) |
| `VideoEditing/zoomInsert/` | **Side project (video editing) — NOT part of the pipeline.** Scripts that splice a zoom-into-the-point-cloud insert (and a re-rendered, smoother effects tail) into the presentation video `transitionToScanSequence_smooth.mp4`: off-screen PyVista renders of the first `dataAnalysis` cell's scene (linear path) with a camera reconstructed from the video frames, a 2D profile-line overlay, and an ffmpeg splice/encode. Reads the processed cache via `dataAnalysisSetup.load()` and uses `profile3Dplotting.get_profile_points_for_plot` + run helpers; nothing imports it. Videos + generated frames (`VideoEditing/*.mp4`, `VideoEditing/work/`) are git-ignored. See `VideoEditing/README.md`. | Side project (video) |
| `VideoEditing/profileArea2D/` | **Side project (video editing) — NOT part of the pipeline; independent of `zoomInsert/`.** One script rendering a standalone, loopable 2D clip: a real body profile (#60999) whose cross-section area varies smoothly over time without breaking (width/height scaled with the measured within-segment exponents), shading exactly the `areaShoelace` polygon with a live area readout; a second version adds a scrolling area-vs-time trace. Reads one profile via `profileLoading` + `datasetConfig` and uses `profileProcessingAlgorithms._filament_area_shoelace`; nothing imports it. Output videos git-ignored. See `VideoEditing/profileArea2D/README.md`. | Side project (video) |
| `VideoEditing/DigitalTwin/` | **Side project (video editing) — NOT part of the pipeline; independent of the other video folders.** One script rendering a 26 s continuous 3D clip of the `printPathFromObj` digital twin: whole object (height colours) → the tool's 12 defect spheres → the last layers rewound and re-printed layer by layer (blue path, nozzle) → zoom onto the newest bead dissolving into its profile point clouds. Uses only `printPathFromObj` (`load_path_npz`, `get_profile_samples`, `clad_path`) on its git-ignored `ColumnData/` caches + pyvista/opencv/scipy; nothing imports it. Output video git-ignored. See `VideoEditing/DigitalTwin/README.md`. | Side project (video) |
| `LidarProfileAnalysis_oldRegistration.py` | Previous entry point built around the registration path. | Legacy |

---

## 3. Module dependency graph

Legacy modules still use `from <module> import *`; newer/edited code uses explicit imports.

```
 profilePointsClass          base layer — the profileData model only, no project imports
   ▲    ▲    ▲    ▲
   │    │    │    └── plcData                PLC CSV load + join at deposition (imports profilePointsClass)
   │    │    └─────── profile3Dplotting      PyVista plotting (imports profilePointsClass + plcData + profileProcessingAlgorithms + segmentShape codes)
   │    │                   ▲
   │    │                   └── featureComparison   matplotlib 2D feature overlay + mass balance over time
   │    │                             │   (imports FEATURE_DISPLAY + profileProcessingAlgorithms' mass-balance volumes)
   │    │                             ▲
   │    │                             ├── featurePlcTrends   matplotlib 2D feature-vs-PLC plot
   │    │                             │   (imports featureComparison helpers + FEATURE_DISPLAY + group_by_category)
   │    │                             └── featureProportion  matplotlib 2D per-segment proportionality scatter
   │    │                                 (imports featureComparison._feature_values + FEATURE_DISPLAY + run helpers)
   │    └──────────── profileProcessingAlgorithms  processing fns + FLATNESS_RMS_THRESHOLD
   │                        ▲
   └── profileLoading ──────┘               HDF5 I/O (also imports FLATNESS_RMS_THRESHOLD)

 Entry points compose the above (both also import datasetConfig for the file paths):
   profileProcessing → profileLoading + profileProcessingAlgorithms + plcData                        (process)
   dataAnalysis      → profileLoading + profile3Dplotting + plcData + featureComparison + featurePlcTrends + featureProportion   (plot)

 (featurePlcTrends / featureProportion also take printing_mask and channel_levels
  from profileProcessingAlgorithms — the shared "printing" rule and speed-level definition)
 sensorMerge               pairs + aligns the side sensors of a three-sensor capture — imports profileLoading
                           (SensorFrames, load_side_sensors) + profilePointsClass + profileProcessingAlgorithms
                           (floor fit); imported by profileProcessing (--check-sensors), dataAnalysisSetup, sensorOverlay
 sensorOverlay             matplotlib 2D cross-section viewer of the three sensors — imports sensorMerge (SideSensor)
                           + profilePointsClass + profileProcessingAlgorithms (unit factor)
 compareGroups             groups the runs in one list by material / run, with fixed colours — imports
                           profilePointsClass (+ matplotlib colour maps); imported by the three feature* plots
 regressionCheck           TOOL (baseline check for big changes) — imports dataAnalysisSetup (feature lists) + datasetConfig +
                           featurePlcTrends / featureProportion (plot classes) + profileLoading
 old/profileRegistration   LEGACY, moved to old/ (superseded by sensorMerge) — imports profilePointsClass
                           (wildcard), off the active path
 rawProfileUdpCapturing    standalone (off analysis path) — imports stdlib + numpy + h5py + rawProfileCheckCapture (QA util)
 rawProfileCheckCapture              standalone QA util — imports only h5py + numpy; used by the capture warm-up + as a CLI
 rawProfileViewer           standalone raw-capture viewer — imports numpy + pyvista + profileLoading/profilePointsClass
 printPathFromObj          SIDE PROJECT / experimental (trying an extra feature) — standalone, off active
                           path; imports numpy + pyvista (+ lazily profileLoading/datasetConfig for samples)
 VideoEditing/zoomInsert   SIDE PROJECT / video editing — off active path; imports dataAnalysisSetup (load) +
                           profile3Dplotting + profileProcessingAlgorithms run helpers + pyvista/opencv/scipy; ffmpeg
 VideoEditing/profileArea2D SIDE PROJECT / video editing — off active path; imports profileLoading + datasetConfig +
                           profileProcessingAlgorithms (_filament_area_shoelace) + opencv/Pillow; ffmpeg
 VideoEditing/DigitalTwin  SIDE PROJECT / video editing — off active path; imports printPathFromObj +
                           pyvista/opencv/scipy/matplotlib; ffmpeg
```

Edges: `profileProcessingAlgorithms`, `profileLoading`, `profile3Dplotting`, and `plcData` each
import `profilePointsClass`; `profileLoading` also imports `profileProcessingAlgorithms`
(`FLATNESS_RMS_THRESHOLD`); `profile3Dplotting` imports `plcData` (`ALL_PLC_COLUMNS`),
`profileProcessingAlgorithms` (`profile_advance_distances`) and `segmentShape` (the `segmentSection` phase
codes); and
`featureComparison` imports `profilePointsClass` + `profile3Dplotting` (`FEATURE_DISPLAY`,
`feature_explanation`, `group_by_category`) + `profileProcessingAlgorithms` (the mass-balance volumes and table,
printing mask, speed levels); and
`featurePlcTrends` imports `featureComparison` (the `_feature_values`/`_scale_range`/`_normalise`
helpers, `ExplanationLine`) + `profile3Dplotting` (`FEATURE_DISPLAY`, `group_by_category`) + `profilePointsClass`
(and `scipy.stats.spearmanr`); and `featureProportion` imports `featureComparison` (`_feature_values`,
`ExplanationLine`) +
`profile3Dplotting` (`FEATURE_DISPLAY`) + `profileProcessingAlgorithms` (`_contiguous_runs`/`_segment_mask`) +
`profilePointsClass`; and `segmentShape` imports `profilePointsClass` +
`profileProcessingAlgorithms` (run helpers + `profile_advance_distances`) + `scipy.stats`. The entry
points compose these: `profileProcessing` imports `profileLoading` + `profileProcessingAlgorithms` +
`segmentShape` + `plcData`; `dataAnalysis` imports `profileLoading` + `profile3Dplotting` + `plcData` +
`featureComparison` + `featurePlcTrends` + `featureProportion` (+ `sensorMerge` and `sensorOverlay` for the three-sensor cells). `sensorMerge` imports `profileLoading`, `profilePointsClass` and `profileProcessingAlgorithms`; `profileProcessing` imports it for `--check-sensors`. No cycles.

- `profilePointsClass` is the foundation; everything depends on it.
- The active analysis modules now use **explicit** imports; only the legacy
  `old/profileRegistration.py` still uses `from x import *`.

---

## 4. Important execution flows

### 4.1 Active analysis pipeline — split into a process step and a plot step

Processing is decoupled from plotting via a small **processed-HDF5 cache** so the
visualisation can be re-run cheaply (the raw 810 MB load + actor build dominated; see
§7). Run the process step once, then iterate on the plot step.

**Process** (`profileProcessing.py`, run once / when params change):
```
exp = get_experiment(key)                      # datasetConfig → the run to process (default ACTIVE)
load_profiles(exp.raw_file, source_ip=exp.source_ip)  # profileLoading → list[profileData] (+ arrivalTime); one sensor of a multi-sensor capture
process_profiles(profiles)                     # geometry pipeline (see below)
join_plc_to_profiles(profiles, load_plc_csv(exp.plc_file, offset_s=exp.plc_offset_s))  # plcData: attach PLC at deposition, trim to the log
save_profiles(profiles, exp.processed_file, kind=..., raw_start=…, raw_end=…, experiment=…, material=…)  # profileLoading → processed *.h5
```

**Plot** (`dataAnalysis.py`, run freely):
```
raw, processed = load()                  # dataAnalysisSetup → the ACTIVE run's cache (load("<key>") for another)
iter_runs_with_raw()                     # preprocessing cell: (raw, processed) per run of ACTIVE_RUNS, thinned when several
processed = load_runs()                  # 2D analysis cells: the ACTIVE_RUNS as one list (values only; compared by material / run)
plottingClass(profiles, voxel_size=…, path=…)  # profile3Dplotting: precompute path ("snake"/"linear") + tilt
plotter.plot(profiles, "profile", green) # batched: one actor for all profiles
plotter.plot(profiles, "widthPoints", …) # mark width peaks
plotter.show()                           # interactive PyVista window
```

`process_profiles()` runs these steps in order:

1. `rotate_and_shift_uniform` — level **all** profiles by one **median** rotation + shift
   (derived from each profile's floor fit), preserving the real height differences between
   profiles. Also stores each profile's own floor fit in `m`/`b`.
2. `categorize_floor_points` — per-point `floorMask` (floor vs filament) by height, with a symmetric
   **positional prior** (points far from the scan centre need more height to count as filament).
3. `grow_profile_points` — hysteresis: grow the filament from confident seeds into their connected
   lower flanks, then fill small interior gaps.
4. `flag_flat_profiles` — mark a profile flat when it has **no filament points** (floor only). The
   old line-fit-residual method is kept behind `use_line_fit=True`.
5. `width_from_smoothed_slope` → `widthFlank` (+ `widthFlankIdx`) — filament width between the feet of
   the two **outermost** filament flanks: smooths z and |dz/dx| internally, finds the outer flank peaks,
   then walks each flank down to its foot near the floor (so the markers sit at the filament base).
6. `width_from_filament_edges` → `widthOuter` (+ `widthOuterIdx`) — filament width the other way: the
   x-span between the outer filament points.
7. `measure_filament_height` — robust filament height above the `z = 0` median floor, two ways: the 95th
   percentile of the filament points' z → `heightP95`, and the max of a median-smoothed profile →
   `heightSmooth` (both ignore outlier spikes).
8. `measure_filament_area` — cross-sectional filament area over the shared `z = 0` median floor, two
   ways (Simpson integration → `areaSimpson`, shoelace polygon → `areaShoelace`) as a mutual cross-check.

After the geometry pipeline, the entry point runs one more step **outside** `process_profiles`
(it needs the CSV path, and it changes the profile *set*, not just per-profile fields):
`join_plc_to_profiles` (`plcData`) attaches the machine PLC log to each profile by timestamp —
profiles carry Unix-epoch `arrivalTime` (from the raw sensor `arrival_time`), the PLC log carries
Windows FILETIME converted to Unix and corrected for the PLC clock offset of that experiment day
(`datasetConfig.PLC_OFFSET_S_BY_DAY`, passed in as `offset_s`; see "PLC clock offset" below),
and each profile takes the PLC sample in force when its cross-section was laid down (see "PLC data at
deposition" below). A profile is kept only if the log covers both its scan and its deposition — profiles
scanned outside the log, and the first ones scanned after it began whose cross-section was laid down before
it, are dropped (a contiguous head/tail trim); the surviving raw index span is
stored on the cache as `raw_start`/`raw_end` so the plot workbench can load the matching raw slice.
Then `clean_flat_runs` (`profileProcessingAlgorithms`) de-noises the segment/defect run structure —
bridging gaps shorter than `SEGMENT_MERGE_GAP_MM` (5 mm) and dropping segments shorter than
`MIN_SEGMENT_LENGTH_MM` (10 mm), so a stray flat profile no longer splits a segment and sub-mm blips are
removed (Exp1: 182 → 120 segments). It writes the cleaned result to a **dedicated `isSegment` flag**
(starting from `~isFlat`), leaving the raw `isFlat` (= "no filament points", a `floorMask` summary)
untouched — the two concepts stay separate. It must run here because it, too, needs the physical
distances. `classify_continuous_zones` then marks the
**continuous zones** (`isContinuousZone`): the stretches printed as continuous filament, an *occasional* rupture
included, as opposed to a breaking zone where the filament ruptures every ~10 cm. A profile is in one when
**some** 1 m window of belt travel containing it (`CONTINUOUS_ZONE_WINDOW_MM`) is ≥ 95 % filament
(`CONTINUOUS_ZONE_MIN_FILL`, by belt length) and holds ≤ 2 filament ends (`CONTINUOUS_ZONE_MAX_BREAKS`).
Because any window containing the profile counts — not one centred on it — the zone is not eaten away at its
edges: the stretch right before a breaking zone stays continuous. The window's 5 % gap allowance alone would
let a zone reach one segment into a breaking zone, so an **edge correction** (`_trim_zone_edges`, "dense
ahead") cuts a zone back to its last break when ≥ 2 more breaks follow it within 0.5 m
(`CONTINUOUS_ZONE_DENSE_BREAKS`, `CONTINUOUS_ZONE_DENSE_MM`), and likewise at a zone start looking back; only a
zone's outermost breaks are tested, so no holes appear inside a zone. Windows stay inside one run. Chosen from
a try-out on the eight runs (2026-12): continuous regime 72–100 % flagged, rupture regime 0 %, transition
speeds partly (e.g. Exp2Good2 0.12 m/s, 5.9 breaks/m: 12 %); a
long filament that breaks once stays one zone. The zone is also what tells a **discrete segment** from a piece of
**continuous filament**: a segment with at least half its profiles in a continuous zone
(`in_continuous_zone`, `CONTINUOUS_RUN_ZONE_SHARE`) is left out of the shape analysis below. A segment longer
than the 1 m window always lies in a zone, so no length limit is needed (until 2026-12 a separate > 600 mm rule,
`isLongSegment`, did this; on the ten runs every segment over 600 mm lies in a continuous zone).
Finally `measure_filament_volume` +
`measure_run_lengths` (`profileProcessingAlgorithms`) and
`measure_segment_shape` (`segmentShape`) run — also outside `process_profiles`, because they need the
physical inter-profile distances (`profile_advance_distances`, from `rollerbandSpeed`, populated only by
the join) — measuring the cleaned runs (segments = runs of `isSegment` via `_segment_mask`).
`measure_filament_volume` integrates `areaShoelace` along the print path over each **filament segment**
(a run of non-flat profiles between flat ones), setting `segmentVolume` (the segment total, broadcast
onto its profiles) and `sliceVolume` (each profile's own `area × gap` slab). `measure_run_lengths` sums
the advance over each run and broadcasts the total: `segmentLength` (filament-segment length) and
`defectLength` (length of a pure-floor / no-filament gap).
`measure_segment_shape` (`segmentShape.py`) characterises how each segment's cross-section evolves along
the print path — a **start** ramp, a **body** plateau (slight taper), and usually an
**abrupt terminal rupture** — broadcasting per-segment values: the **body thinning family** (the same taper
measured on area / width (widthOuter) / height (heightP95): `segmentBody{Area,Width,Height}Thinning` (%/mm) +
`segmentBody{Area,Width,Height}Steadiness` (-1..1)) and `segmentCriticalArea` + `segmentCriticalWidth` +
`segmentRuptureLength` (rupture, at the derivative-cliff **rupture start**). The signals are median-smoothed over
3 mm of belt (`SEGMENT_SHAPE_SMOOTH_MM`, at least 3 profiles — a window in mm, so every belt speed and scan rate
is smoothed alike; until 2026-12 it was 7 profiles, 2.5–9 mm). Only **discrete**
segments are analysed — at least `SEGMENT_SHAPE_MIN_LENGTH_MM` (50 mm) long (shorter ones give a noisy taper) and
not in a continuous zone (above). The **body** is the plateau that starts where the cross-section has settled —
the later of where the smoothed area stays within ±15 % of `bodyLevel` and where the outer width stays within
±10 % of its own level, each for 3 mm (a prominent head bulge skipped first: May segments start ~50 % taller) —
and ends at the last area-in-band point held a few mm (`SEGMENT_BODY_RUPTURE_MARGIN_MM`) back from the cliff /
segment end, so the pre-rupture roll-off stays out of the fit; the taper is fit there, so
the per-profile `segmentSection` flag (1 body / 2 rupture; the start ramp + the body↔rupture shoulder are NaN)
faithfully shows exactly what the features use. Weird segments are **sorted out**
of the shape analysis (their thinning features stay NaN, so
they drop from the plots) with a visible reason in `segmentShapeStatus` (0 kept; 1 too short; 2 continuous
filament; 3 degenerate; 4 tiny body — a too-short plateau that otherwise gives a wild taper; 5 erratic width —
checked over the **whole** segment before any phasing (`_erratic_width`): its 3 mm-smoothed outer width rises
above 1.5× its median anywhere, or dips below 0.5× between two stretches of normal width (≥ 0.8×), which a normal
segment — rising from its start, holding a plateau, falling into the cliff — never does; mostly the laser seeing
a second object next to the bead (a wide, abruptly ending start) or losing the bead (a hole); 6 thick end / paper
slip — the segment ended at
≥ 40 % of its body level, over its last 3 mm, instead of thinning into a rupture; rare, probably the paper
slipping on the belt). `segmentHeadOvershoot` (the start ramp's peak over the body level) was removed in 2026-12:
it came out negative on 98 % of the September segments, which start thin. The stored
length/volume/defect values stay on every run, but the 2D plots read **every** per-segment value — length and
volume included — from the kept segments only (status 0), and per-gap values from the gaps between two pieces
of filament: `profileProcessingAlgorithms.analysis_runs`, the one selection both `featurePlcTrends` and
`featureProportion` use.

The plot workbench (`dataAnalysis.py`) draws floor vs filament in two colours (`category=`), flat
profiles highlighted (`flat_colour=`), the floor baselines and a `z = 0` reference
(`"baseline"` / `"zeroBaseline"`), and both width methods' points (`"widthFlankPoints"` /
`"widthOuterPoints"`). The first 3D cell ("preprocessing", `plottingClass.plot_preprocessing`) merges the raw cloud
(before levelling), the floor / filament categories (after levelling — together the processed cloud; a separate
one-colour "processed" layer was dropped 2026-12-11), the floor baselines and the z = 0 reference, the
segment phases (body / rupture = the stored `segmentSection` codes, `section=`), and the
width-marker views into one scene with a **left-edge show/hide checkbox per layer** (`add_layer_toggles`;
`plot()` and its `add_3d_points_to_plot` / `add_lines_to_plot` helpers return the added actor so it can be
toggled). A layer may **cover** another layer's actors (an optional 5th tuple element): while shown it hides
them, so a phase layer replaces its own green stretch of the filament (built in three parts by phase) instead of
being drawn over an identical copy, which would z-fight (flicker). `PATH_LAYOUT` at the top of the cell picks
the snake or linear path. **Several runs** (`datasetConfig.ACTIVE_RUNS`): the view is built run by run from
`dataAnalysisSetup.iter_runs_with_raw()` — (raw, processed) per run, only one run's points in memory at a time —
every run's layers are prebuilt (`add_layer_toggles(..., other_runs=…)`) and ONE run is shown; the heat map's
"run" buttons (`_add_run_selector`, here with `_show_layer_run`) switch at once, keeping the layer ticks and the
camera. All runs in full do not fit in memory (about 0.8 GB per 24 000 profiles), so with several runs every run
is thinned to every `PREPROCESSING_RUNS_STEP`-th profile (4: the eight runs take about 50 s and 1.6 GB; a kept
profile keeps all its points); one run alone is drawn in full. Every cell starts with
`from dataAnalysisSetup import …`, so any cell can be
run first in a fresh kernel — `dataAnalysisSetup.load()` reads the cache + reconstructs raw once and caches it. It can
also colour the cloud by a per-profile feature with a live selector panel (`plot_feature_heatmap`; the
feature buttons are grouped under Geometry / Segment / PLC headers).
Because features live on different point sets, the heat-map **prebuilds one cloud per point set**
(`_feature_pointset`): filament geometry + PLC channels colour the **filament**
points, while `defectLength` and the 0/1 segmentation flags (which sit on
floor/gap profiles) colour **all** points. Switching within a point set only refills that cloud's colours;
crossing point sets swaps which cloud is drawn (filament-only ↔ all) while keeping the camera, and a single
shared colour bar is re-tied to the active cloud.

**How a cloud stores its colours.** Every feature is one value per profile, so a point does not carry all
41 features: it carries the row number of its profile (`_INDEX_ARRAY`) and one scalar array (`_VALUE_ARRAY`)
that is filled from the run's per-profile table (`_fill_values`) whenever the feature, the scale mode or a
category mask changes — the value table, or the rank table in rank mode. Ranks and colour ranges depend
only on which values are drawn (dense rank; min / max; percentiles over the distinct values), so they are
computed over the profiles that kept a point after the voxel downsampling and equal what per-point arrays
would give. Each cloud is a plain point cloud (`_compact_point_cloud`): 44 bytes per point (coordinates 24,
cell list 8, profile index 4, colour value 8). Measured against the earlier layout — one array per feature
and per rank on every point — on Exp1Good: built in 5 s instead of 13 s (May Exp1: 22 s instead of 67 s),
about 0.35 GB instead of 1.9 GB, practically the same feature-switch time (67 → 68 ms on the filament
cloud, 156 → 173 ms on the all-points cloud), and pixel-identical renderings (12 states compared on
Exp1Good and on May Exp1, plus every colour value and colour range).

**Several runs.** `plot_feature_heatmap(runs=…)` takes an iterable of runs (the cell passes
`dataAnalysisSetup.iter_runs()`, which loads one run at a time so that only one run's points are in memory
while its clouds are built); `plot_feature_heatmap(profiles)` with a list holding several tagged runs works
too. Every run is prebuilt as a `_HeatmapRun` — its own print path from the origin, so all runs lie at the
same place, its clouds, mappers and actors, and its value / rank tables — and exactly one run is visible.
A **run radio** (bottom right, above the scale buttons) switches: `_set_run` hides the current run's actor,
points the per-point-set state (`_clouds`, `_mappers`, `_actors`, `_gradient_luts`) at the other run and
re-applies the active feature, so the feature, the scale mode, greyed-out categories and the camera stay.
A second title line names the run shown and its material. **A colour means the same value in every run:**
each feature's colour range is the union of the runs' own ranges (`_shared_clim`; lowest low to highest
high, per scale mode; a run where the feature is constant adds just that value — only a union that is still
one value is widened, `_widen`), and the runs' clouds of a point set share one lookup table, so the colour bar stays
valid across a switch; rank mode ranks within the run shown. The camera frames the largest run, so no run
is cut off. A cloud that already holds the requested colours is not refilled (`_HeatmapRun.filled`), and
unchanged labels and the colour bar are not re-created — coming back to a run takes ≈ 80 ms on the filament
view and ≈ 270 ms on the all-points view; the first look at a run's cloud takes ≈ 150 ms / 700 ms once.
Measured on the seven W/C 1.375 runs at the workbench density (58 M points): built in 50 s; the clouds
hold 2.6 GB; drawing adds about 0.05 GB per run on the filament view and about 0.3 GB per run looked at
with an all-points feature (flags, `defectLength`, sort-out, phase). `PROFILE_STEP` / `POINT_STEP`
in the cell thin all of it proportionally. Selectable features include the geometry measures (width /
height / area, grouped and shown in mm / mm²), the filament-segment volume (`segmentVolume`, cm³; the
per-profile `sliceVolume` slab is a backend-only field, shown in no plot), the run lengths (`segmentLength` /
`defectLength` in mm), the per-segment shape features, and each joined PLC channel — set by `FEATURE_DISPLAY`
in `profile3Dplotting.py`. A bottom-right radio
group switches the colour scale (linear / log / clip / rank) live. Under the title a line or two say what the
active feature is (`FEATURE_EXPLANATION`, wrapped; one text actor whose text changes with the feature).

**What a feature is — one line in every plot.** `FEATURE_EXPLANATION` (next to `FEATURE_DISPLAY`) holds one
short line per feature: what it measures, without the unit. The 2D plots show it in a light box above the plot
title (`featureComparison.ExplanationLine`; the band above the title is free in every one of them), always for
the subject **clicked last** — a ticked curve, a y feature, the x channel, a term of the proportionality plot.
A new feature needs its entry there (a test compares the two dictionaries).

Two kinds of feature are grouped behind a **parent button** (`EXPANDER_GROUPS`): **`bodyThinning`** (the six
body area/width/height thinning + steadiness members) and **`segFlags`** (the `isNotFlat` / `isSegment` /
`isContinuousZone` flags). Selecting a parent reveals its members as a **plain-gradient radio sub-panel**
in the **upper-right** (`_add_member_selector` / `_show_member_panel`; top-anchored via `_side_panel_x` /
`_side_panel_top_y`, clear of the centre print-path cloud, the bottom-centre colour bar, and the bottom-right
scale selector), each rendered like a normal gradient feature (same button style, its own colour scale) — so a
member is "shown as before". The members are ordinary features everywhere else: the 2D plots list them
individually under Segment (they are in `SELECTOR_CATEGORIES`); only the 3D selector collapses each group to
its parent (`_selector_tokens`). The one **categorical** feature (`CATEGORICAL_FEATURES`) is
**`segmentShapeStatus`** (per-segment sort-out reason): its unordered codes are drawn with a distinct-colour
discrete colormap instead of the gradient bar, and in its place an **upper-right multicolour checkbox panel**
appears (`_add_category_selector`) — one colour-matched toggle per category; unchecking one **greys those
points out** (their codes are replaced by NaN when the colours are filled in),
so you can isolate e.g. just the tiny-body segments, and the scale-mode group is ignored. `segmentSection`
(phase) keeps the plain gradient rendering (viridis + colour bar). Both colour only the **filament** points, like
the other segment features (until 2026-12 they coloured all points: a segment's floor then took its colour and
blended into the floor-only profiles before it, so a segment's start could not be seen). **Discrete features get
labelled ticks** on that
colour bar instead of numeric ones (linear mode only; `_discrete_ticks`, per run): the 0/1 flags read
"no" / "yes", `segmentSection` "body" / "rupture" (`_TICK_LABELS`); `rollerbandSpeed` /
`drawRatio` are labelled at the shown run's plateau levels (`channel_levels`; the ramps between them stay
unlabelled); the on/off or constant channels (pumps, mixing speed, `rollerbandHeight`) at the values that occur,
when at most `_MAX_VALUE_TICKS`. Every other feature, and every feature in log / clip / rank mode, keeps the
numeric ticks. The Segment category's **debug** row holds
`segFlags` / `sortout` (`segmentShapeStatus`; code 6 = "thickEndPaperSlip") / `phase` (`segmentSection`).

For comparing features against each other (rather than one at a time in space),
`featureComparison.compare_features` (matplotlib) plots several as time series on one axis. When **two or
more** are shown they are robustly normalised to 0–1 (percentile-clipped so a spike doesn't flatten the
curve) so different scales overlay; when **exactly one** is shown it is drawn in its **real units** on a
self-scaled y-axis (`_apply_display`). The legend shows both the scale range that maps to 0–1 and the true
min–max (revealing clipped outliers). A left panel grouped by category (Geometry / Segment / PLC / Other,
via `group_by_category`) toggles each curve ("show", tinted to match its curve) and moving-average-smooths
selected curves ("smooth", with a window slider; `initial_smooth`/`smooth_window_init` open chosen curves
pre-smoothed); the legend keeps every feature's colour and bolds the shown ones. The `dataAnalysis.py`
cell offers all features + every PLC channel.

For checking whether a feature **correlates with a machine input**, `featurePlcTrends.plot_feature_plc_trends`
(matplotlib) puts a PLC channel on x and per-profile feature(s) on y. It is built for one channel family
at a time via the `kind` argument, so `dataAnalysis.py` opens it as **two cells**: `kind="stepwise"` for
the discrete/setpoint channels (`STEPWISE_CHANNELS`: the belt speed, the draw ratio, `printHeadMixxingSpeed`, the
two viscotec pumps) aggregated **per level** (`drawRatio`'s levels are the belt-speed levels divided by the
extrusion speed, rounded to 0.01), and `kind="continuous"` for a density cloud that offers **any
subject on either axis** — a shared pool of all features + every PLC channel feeds a single-select
x-picker and a multi-select y-panel (both category-grouped), so feature-vs-channel, channel-vs-channel,
and feature-vs-feature all work (discrete channels show as hexbin stripes; the stepwise cell stays the
richer view for discrete x). One subject shown on y → the rich single view in real units (a **box or violin** per
level — a box/violin shape radio — or a hexbin density + central-per-quantile-bin trend + spread band)
with a Spearman r; two or more → each collapses to one normalised-0–1 central±band trend line on a shared
axis, with each feature's Spearman r in the legend (several boxes/densities can't overlay legibly). A
median/mean radio switches the central statistic everywhere (median+IQR ↔ mean+std) and, in the single
stepwise view, moves the central line on the box/violin. Live `CheckButtons` toggle the features — **grouped
by category** under Geometry / Segment / PLC headers (`_build_grouped_panel`, the same `group_by_category`
layout used by the continuous view and `featureComparison`) — and a `RadioButtons` list picks the x-channel;
**constant channels are force-shown** (the viscotec pumps read 0 in the current cache; their Spearman shows
`n/a`). Selectable features are the per-profile geometry measures plus the broadcast segment/defect
aggregates (`segmentVolume`/`segmentLength`/`defectLength`) and the shape features; the body **steadiness**
values are **heat-map-only**, excluded from the 2D plots.
In the stepwise view those **run features** are aggregated **per run** — one datapoint per segment/defect
(`profileProcessingAlgorithms.analysis_runs` on the full profile list, since decimation would break run
contiguity: the segments the shape analysis kept, for every segment feature including length and volume, and
the gaps between two pieces of filament, no length limit), not per profile — and each level draws its
box/violin only where there are **> 3** runs, and **excludes** runs that span
more than one level of the active channel (so it generalises to the viscotec channels in future datasets).
A **zone radio** (all / continuous / breaking; `ZONE_CHOICES`) in the stepwise and continuous views — and in the
proportionality plot — narrows everything to the continuous zones (`isContinuousZone`) or the breaking zones:
per-profile values by each profile's own flag (`zone_mask`), segments / gaps by where most of their profiles
lie (`run_in_zone`). The break features ignore it, since the zones are defined by the breaks.
A **count strip** under the stepwise plot (same speed axis, log count scale) shows how many segments each
level's numbers rest on — exactly the ones drawn (`_level_counts`): for a run feature the segments / gaps kept
by the rules above (light bar = fewer than 4, so no box), for a per-profile feature the segments its shown
profiles come from (a segment spanning two levels counts at both). Several features or compare groups get one
bar each per level, in their line colours. The "panels" layout has no strip; each panel writes the counts as
`n=` above its levels instead. The **break features** (`BREAK_FEATURES`: `breakDensity` breaks / m,
`breakFrequency` breaks / s) exist only here and are computed from the cache, no
stored field: a break is a gap with filament on both sides inside one run (`_break_starts`, as
`isContinuousZone` counts them); each run's stretch of printing profiles
(only between the run's first and last filament — `filament_span`: the empty belt when a print stops before the
pump is logged off is no print, so neither breaks nor length)
on one level of the x channel is cut into round(L / 1 m) equal belt pieces (`_cut_pieces`, `BREAK_PIECE_M`), and
every piece is one datapoint — drawn like a segment feature, but from ONE piece on (`MIN_PIECES_FOR_BOX`,
`_min_for_box`): a piece already sums up about a metre of belt (around 8 breaks where the filament breaks
regularly), which one segment does not. The pieces are counted as "belt pieces" in the strip; a light bar marks
a level with fewer than 4, where the median cannot yet filter out an unusual piece (it does from 3 on). The piece that ends at a run's last filament is left out (`_break_pieces`; all pieces: `_belt_pieces`):
its belt ends exactly at a filament end, so it holds one segment more than gaps and counts about half a break too
few where the filament breaks regularly, and several runs end with a run-out (a long gap, then a short stub). A
run whose last filament lies on a stretch too short for a piece, or on a transient, loses none. The
**filament share** (`filamentShare`, %; `FILAMENT_SHARE`) is the third value measured on the same pieces
(`PIECE_FEATURES` = the break features + it): the part of a piece's belt covered by filament, the rest being
gaps. It is the measure that keeps falling with the belt speed
— the break density does not, because it equals filament share / segment length and above the rupturing start
more speed makes longer gaps while the segments stay about as long. A level's value is the median (or mean) of
its pieces and nothing else: the pooled value of a level (all breaks over all belt, a ◆) was removed on
2026-12-09 — a chance gap or a long unbroken stretch moves a pooled value, but not the median of the pieces.
The pieces follow the selected channel (cut once per channel). Breaks / s use the time at the
deposition speed.
**Mass balance** — the filament volume the sensor finds on the belt against the volume the pumps delivered while
the nozzle laid that belt; 100 % = it closes. A volume balance: it equals a mass balance while the density does
not change between pump and belt. The core is in `profileProcessingAlgorithms`: `deposited_volumes(profiles,
area_field)` (cross-section x belt advance per profile, 0 in a gap; with the default `areaShoelace` it is the
stored `sliceVolume`), `pumped_volumes` (`profileData.pumpFlow` at deposition x the time the belt took for that
advance = advance / belt speed at deposition) and `mass_balance` (sum / sum in %). The area measure is a
parameter (`BALANCE_AREA_FIELD`, `BALANCE_AREA_FIELDS`), so another one — a later three-sensor area — is checked
by naming its field. Three outputs, none stored: (1) in the stepwise plot, `massBalance` as the fourth piece
feature (`MASS_BALANCE`; one value per ~1 m piece, median per level, a thin line at 100 %) and
`massBalanceTotal` (`MASS_BALANCE_TOTAL`, `LEVEL_TOTAL_FEATURES`): one value per RUN and level — all the filament
volume of the run's belt on that level over all the volume pumped meanwhile (`run_level_profiles`,
`_level_totals`; a level needs `BALANCE_MIN_LEVEL_BELT_M` of belt; counted as "runs" in the strip; no zone
choice). It is exactly the per-level number of the table. The two differ where the print was irregular: the
total counts a chance gap or the run-out at a run's end, the median of the pieces leaves that piece aside; and
with several runs of a material the total weighs every run equally, the pieces every metre of belt; (2)
`mass_balance_table` / `mass_balance_lines`: per run and speed level the belt length, pumped litres, and per
area measure the measured litres and the balance, the whole run, and the range of the level balances over the
levels with at least `BALANCE_MIN_LEVEL_BELT_M` of belt — whether the balance is flat over the belt speed does
not depend on how well the pump flow is known; (3) `featureComparison.plot_mass_balance` (`MassBalancePlot`).
For ONE run: the cumulative pumped and measured volume over the deposition time and, below, the running balance
in % — found so far / pumped so far, a line at 100 % (speed changes marked) — drift, the start of the print and
long gaps show there. For ALL runs of the list (the "all runs" entry of the run radio, shown first): every run's
running balance over time and, below, its balance per belt-speed level against the belt speed (the numbers of
(2), levels with at least `BALANCE_MIN_LEVEL_BELT_M` of belt), one colour per run. A three-sensor twin carries
the one-laser area of every profile (`areaTopDown`), so it is drawn with both setups — solid = three sensors,
dashed = one laser, the latter exactly the balance of its one-laser run; comparing the setups needs only the
twins. The workbench cell prints (2) and draws (3).
The **rupturing start speed** is the value of the x channel from which on the filament ruptures regularly (occasional
ruptures happen below it too). It is defined on the belt speed and the draw ratio (`RUPTURING_START_CHANNELS`) and
computed here, no stored field: per level, the share of the belt — all belt pieces, each run's last included — that lies in a breaking
zone, i.e. outside `isContinuousZone` (`_breaking_share`); `rupturing_start_speed` takes the highest level whose
share is still below 50 % (`RUPTURING_START_SHARE`) and the next level above it, and places the rupturing start where
the share reaches 50 % on the straight line between the two. So every level above it is breaking, and the levels
only bracket it: nothing was measured between them, the value inside the interval is a convention. No value
where no level is below 50 % or the highest level is. It is drawn for every feature as a dashed line with the
interval between the two levels shaded and its value in the legend; in the compare view one line per group in the
group's colour (only the line: no shading, no value written) or, in the panels layout, in each group's panel
(value along the line). Each group's value is logged once per channel and compare mode;
`FeaturePlcPlot.rupturing_start_speeds()` returns them. Like the break features it ignores the zone radio.
The stepwise **x-axis is fixed** to the channel's full level set. Only **printing** profiles are used
(`profileProcessingAlgorithms.printing_mask`, see "Deposition speed" below) so trends reflect actual
printing. A **level** is a value the channel is *held* at: the
stepwise plot takes each profile's level from
`profileProcessingAlgorithms.channel_levels`, built on `plateau_levels`, which returns the channel's value
only on a stretch lasting at least `MIN_LEVEL_DWELL_S` (5 s) and NaN on a transient. The 2026-09-30 runs end with a ~2 s ramp-down
in 0.01 m/s steps plus short blips; without this every ramp step would be a "speed level" of a few
profiles (22 levels instead of 6 on Exp1Good, one of them a 47 breaks/m bar). Profiles of a
transient are left out of the per-level groups, the correlation and the per-level lengths; a segment or
defect that touches a transient is dropped in the stepwise view like a run spanning two levels. The May run has
no transients (its shortest plateau is 35 s). It reuses `featureComparison`'s value/scale helpers,
`FEATURE_DISPLAY`, and `group_by_category` (the shared category grouping). Two `dataAnalysis.py` cells
(need a GUI backend, like `compare_features`).

Key detail: `width_from_smoothed_slope` cascades box filters (`moving_average`) over `z` (locally —
no stored arrays), takes the gradient and smooths it again, runs `scipy.signal.find_peaks` on that
smoothed slope, keeps the **outermost** peaks (intermediate peaks ignored; `NaN` when fewer than
two), then walks each flank down to its foot. The per-profile alternative (`rotate_pointcloud` +
`translate_floor_to_zero`) is kept but dormant.

#### PLC clock offset — the day's value, and the two checks behind it

The PLC controller and the capture PC run on separate clocks; the PLC is ahead by roughly ten minutes, by
an amount that differs per experiment day. The join subtracts that offset from the PLC timestamps. Every
run of a day uses the same value, `datasetConfig.PLC_OFFSET_S_BY_DAY` (decisions of 2026-11-23):

- **2026-05-28: 564 s** — the hand measurement (both clocks read off on the day and written down).
- **2026-09-30: 659 s** — the hand note of that day gives the PLC clock to the minute only (at least
  657 s); 659 s is the value inside that minute that the data pin down, by the two checks below.

Two independent checks exist for an offset:

1. **Belt stops** (`plcData.estimate_plc_offset_error`). While the belt stands still the sensor scans the
   same cross-section again and again, so consecutive profiles are identical up to sensor noise (median
   |dz| ≤ 1 unit, against 3–4 when moving). A belt stop/start is therefore visible in the profiles and in
   the logged `rollerbandSpeed` with no transport delay between them; the log is slid against the profiles
   to the shift where the two moving/standing signals agree best. `profileProcessing.main` logs each run's
   estimate next to the offset used (information only — it never changes the join), and
   `python profileProcessing.py --estimate-offset <keys>` estimates from scratch; `--check-alignment <keys>`
   compares the offset used with each processed run's own estimate.
2. **Bead delay.** A cross-section is scanned one nozzle-to-sensor distance of belt travel after it was
   laid down, so the bead reacts to a speed step with a delay of distance / new speed. Measuring that
   delay at a clear step gives the distance the offset implies, to be compared with the measured ~0.5 m.
   The table below was measured by hand (2026-11); since 2026-12 the check is in the code
   (`plcData.estimate_nozzle_distance`, `--check-alignment`; see "PLC data at deposition").

| Day | Offset used | Belt-stop estimate | Distance implied by the bead delay |
| --- | --- | --- | --- |
| 2026-05-28 | 564 s | 562.2 s (Exp1 561.7 s, Exp2 562.7 s) | 0.50 m and 0.54 m at two steps (562.2 s would give 0.54 m and 0.64 m) |
| 2026-09-30 | 659 s | 659.0 s (median of 12 runs, 9 within 0.1 s) | 0.47–0.50 m at five steps (657 s would give 0.27–0.35 m) |

In September both checks agree on 659 s. In May the bead delay supports the hand-measured 564 s, while
the belt-stop estimate is ~2 s lower: under 564 s the profiles freeze about 2.1 s *after* the logged stop
in both runs that have one, i.e. the belt apparently kept moving for ~2 s after the logged stop that day.
That is why the belt-stop estimate is informative but not used on its own; single runs can also be off by
1–3 s, and a run in which the belt never stops gives none. To change a day's offset, replace its value in
`PLC_OFFSET_S_BY_DAY` and reprocess that day's runs; each cache records the offset it was joined with
(`plc_offset_s` attribute).

#### PLC data at deposition — one machine state per profile

The sensor's laser line is `plcData.NOZZLE_TO_SENSOR_DISTANCE_M` (0.5 m, one value for all runs) of belt
travel downstream of the nozzle, so a scanned cross-section left the nozzle earlier, under whatever the
machine did then. **Every PLC channel on a profile is that machine state — at deposition — under its plain
CSV name** (`rollerbandSpeed`, `mortarPumpFlow`, the pressures, the mixing speed, the pumps, the belt height):
`join_plc_to_profiles` integrates the logged belt speed to a belt position (`deposition_sample_indices`), steps
`NOZZLE_TO_SENSOR_DISTANCE_M` back from the position at scan time and reads the PLC sample in force when the
belt passed that point; `depositionTime` stores that sample's time (on the profile clock). The delay is
therefore not a fixed time: it is long at low speed (25 s at 0.02 m/s), short at high speed (2.3 s at
0.22 m/s), and follows speed changes and stops along the way. A cross-section laid down before the log began
has no recorded machine state, so the join drops it like a profile scanned outside the log: no feature is
computed on data without PLC values. That is the first 0.5 m of belt after the log starts where the capture
began less than that before it — 0.5 m in eight runs (1,193–2,772 profiles), 0.11 m in Exp1Good, none in
Exp1Ok / Exp2Good2. The derived channels (`drawRatio`, `extrusionSpeed`, `pipePressureDifference`) are
computed from these values, so they are deposition-time too.

**One value is read at the scan: `rollerbandSpeedAtScan`** (the belt speed of the PLC sample nearest the scan).
It is geometry only and never offered in a plot: the belt moving under the sensor is what separates two
scans. Its users, and only those: `profile_advance_distances` (the spacing — and through it segment length,
volume, the 1 m windows of `isContinuousZone`, the break pieces, the shape arc-length and the 3D layout), the
"belt moving at the scan" half of `printing_mask`, the scan readings of `deposition_levels` (below) and
`plcData.estimate_nozzle_distance`. Pump-to-nozzle travel needs no correction: the material is shoved through
the pipe and is almost incompressible, so a pump change reaches the nozzle at once. `rollerbandHeight` is not
changed during an experiment and is read at deposition like the rest.

**Both corrections can be checked against the data** — after recording a new experiment day, run
`python profileProcessing.py --check-alignment <keys>`: per run the day's clock offset against the run's own
belt-stop estimate (`estimate_plc_offset_error`) and the 0.5 m against the distance its clean speed steps
imply (`estimate_nozzle_distance`: at a step the bead keeps its old cross-section until bead laid at the new
speed arrives; (arrival − step) × new speed = the distance — the arrival read off the area filtered with a
rolling upper quartile over `ALIGN_SMOOTH_S` = 0.18 s of scanning, 31 profiles in September, 41 in May). It
writes nothing and ends each run's line in
OK or CHECK (offset within `OFFSET_CHECK_TOLERANCE_S`, distance within `ALIGNMENT_DISTANCE_TOLERANCE_M` =
0.15 m). A step can be timed only where the bead is continuous on both sides (in a breaking zone the segments
keep their size whatever the speed): in September the first step of the sweep, 0.07 → 0.10 m/s, gives
0.47 / 0.48 / 0.49 m (Exp1Good / Exp2Good1 / Exp3Good1) and 0.62 m in Exp3Good2, where the speed jump tore
the bead just as the new bead arrived and the next segment's start bulge kept the old size for another 1 s;
the May runs have no such step, so there only the belt stops are checked.

**The per-speed statistics group by the belt speed at deposition.** The stepwise `featurePlcTrends` and
`featureProportion` attribute each profile to the speed its cross-section was laid down at (and the stepwise
plot every other channel too). Three rules, shared by the plots through `profileProcessingAlgorithms`:

- **Lengths and the spacing between profiles** use the scan-time speed (`profile_advance_distances`,
  `rollerbandSpeedAtScan`) — the belt speed while scanning is what separates two scans.
- **Printing profiles only** (`printing_mask`): the belt was moving when the profile was scanned (a standing
  belt shows the same cross-section again and again) **and** the mortar pump was on when the cross-section
  was deposited (`mortarPumpFlow` > 0). What leaves the nozzle after pump-off is the run-out tail
  (2–8 s at the end of every log). A cross-section whose pump state is unknown (deposited before the log
  began) counts as printed. No printed profile of the ten runs was laid down while the belt stood still.
- **Levels by the machine's dwell** (`channel_levels`): a level is a value the machine held for at least
  `MIN_LEVEL_DWELL_S`, judged on the deposition clock — how long the machine held it, not how long its bead
  took to pass the sensor (0.5 m laid in 2 s at 0.25 m/s takes 10 s to pass at 0.05 m/s). For the belt speed
  (`deposition_levels`) this also covers the end of a plateau whose last bead never reached the sensor (in
  Exp3Good3Inverse only the first 4 s of the closing 11 s plateau at 0.07 m/s were scanned): each profile
  carries two readings of the belt-speed log — at its scan (`arrivalTime`, `rollerbandSpeedAtScan`) and at
  its deposition (`depositionTime`, `rollerbandSpeed`); merged by time they sample the log from the first
  deposition to the last scan, `plateau_levels` runs over that series, and each profile takes the level at
  its deposition reading. The other channels are judged on their `depositionTime` alone; `drawRatio`'s levels
  are the belt-speed levels divided by the extrusion speed.

What it changes (measured 2026-11-23 on the ten processed runs): in the speed-sweep runs 10–19 % of the
on-level profiles move to another speed level (May Exp1 13.0 %, the seven September runs 10.0–19.0 %); in
the two constant-speed May runs 0 % and 3 %. The throughput check — mean cross-section × level speed
against the pump flow of 1.03 L/min — becomes consistent across the levels of a run: Exp1Good 102–116 % →
100–105 %; May Exp1 56–108 % → 77–95 %. The levels that follow a large speed change gain most: May Exp1 at
0.02 m/s, median area 390 → 732 mm² (interquartile range 349 → 93 mm²), at 0.06 m/s the interquartile
range drops 217 → 28 mm²; Exp3Good3Inverse at 0.07 m/s, median area 193 → 248 mm² and 84 % → 101 % of
the pump flow, in line with 0.07 m/s in the other runs (245–250 mm²). The pump-off tail that is left out is
0–961 profiles per September run and 606–2,507 per May run; it is bare belt, so on May Exp1 it changes no
geometry statistic — only the break rate at 0.16 m/s (4.50 → 4.84 breaks/m, 0.44 m of bare belt no longer
counted as print length) and the two PLC-derived y-features of the stepwise plot, which lose those 606
profiles. (The grouping by the scan-time speed was kept for comparison until 2026-12, when every PLC channel
moved to the deposition.) The 0.01 m/s "level" of May Exp2 / Exp3 no longer appears: it was the belt crawling for
the last 10–12 s with the pump already off, and nothing scanned was laid down at that speed — the sensor
then saw 0.06 m/s bead (now counted at 0.06 m/s where the pump was still on when it was laid down) and
run-out tail.

#### Several runs in one list

Every run keeps its own processed cache and is processed and debugged on its own. To look at several
runs together, `dataAnalysisSetup.load_runs()` reads their caches and returns ONE `list[profileData]`:
the runs one after the other, each profile tagged with its run key and material (`experiment`,
`material` — set from the registry at load time, not stored in the cache). The list goes into the 2D
plots unchanged; they compare what it holds by material or by run (see "Comparing runs" below). Which
runs: `datasetConfig.ACTIVE_RUNS` (empty = the `ACTIVE` run alone, so the cells show one run as before).

A second run is another print, recorded at another time, so nothing measured ALONG the profile sequence
may reach across the change from one run to the next. `profileProcessingAlgorithms.capture_ids` numbers
the runs in a list (a new number wherever the `experiment` tag changes; an untagged list is one run), and
the three shared helpers respect it:

- `profile_advance_distances` — the first profile of each further run gets no advance (the minutes
  between two runs are not belt travel), so lengths and rates add up;
- `_contiguous_runs(mask, group)` — a segment or gap ends where its run ends (the gap closing one
  run and the gap opening the next are two breaks, not one);
- `channel_levels` — speed levels are found run by run, so a plateau never continues into the next run.

`load_runs` loads the caches with `load_profiles(..., scalars_only=True)`: the per-profile values
without the cross-section points, which is all the 2D plots read. Measured on the seven W/C 1.375 runs
(214,766 profiles): 8.5 s and about 0.6 GB; with the points it would be roughly 3 GB (measured on one
run, Exp1Good: 77 MB against 338 MB). `points=True` loads them when needed. Checked on Exp1Ok + Exp1Good: every count behind the stepwise and
proportionality plots (and the rates plot of the time; 492 numbers) equals the sum of the two single runs, and a values-only, tagged
load of one run gives exactly the plot numbers of the full load. The heat map shows the same runs one at
a time (see "Several runs" in the heat-map description above), and so does the 3D preprocessing cell
(thinned; see the preprocessing view above).

#### Comparing runs in the 2D plots — by material or by run

When the list holds more than one run, each aggregating 2D plot shows a **"compare by" radio**:
**material** pools the runs of each mix into one group, **run** keeps every run apart. `compareGroups`
forms the groups (`compare_groups(profiles, by)` → label, colour and a per-profile mask per group) and
fixes the colours for all plots: each material has a base colour and, in run mode, its runs are shades
of it, so a material is recognisable in both modes. Both groupings are computed when the plot is built;
the radio only redraws. A list with one run — or a mode with a single group, e.g. "material" when all
loaded runs are the same mix — draws exactly the single-run view, with everything pooled. Since colour
then means the group, one feature is shown at a time (in the feature-vs-PLC plot, ticking another
feature replaces the current one).

- **`featurePlcTrends`, stepwise** — a **"groups as" radio**: *overlay* draws, per group, a line through
  its central value at each level with its band (median + 25–75 %, or mean ± std); *panels* draws one
  box/violin panel per group, as the single view does, on a shared y-axis (zooming one zooms all).
  Segment / defect features stay per run of filament: a level needs more than three in the group. A piece
  feature (break density, filament share) is drawn from one belt piece on.
- **`featurePlcTrends`, continuous** — the pooled density in grey, and per group the trend (central value
  per quantile bin) with its band. Each group's legend entry carries its own Spearman r.
- **`featureProportion`** — the segments coloured by group instead of by speed, a fit line per group
  and one readout row per group (n, k, R², r, log-log exponent m).
- **`featureComparison` (feature-vs-time)** — no pooling: a time series belongs to one run (every run
  has its own speed schedule), so a **run radio** shows one run at a time on its own time axis. The
  0–1 scale of each feature is fixed over all runs loaded, so normalised curves of different runs are
  comparable.

Checked on six runs (three materials, two runs each): in every plot the per-run counts add up to the
per-material counts (events and print length per speed level, profiles / segments / defects per level,
segments in the proportionality scatter); May Exp1 on its own is identical to the baseline.

#### Three sensors — pairing the frames and aligning the side sensors

The September captures hold, per trigger, one profile of the centre sensor (top-down) and one of each side
sensor (`datasetConfig.LEFT_SENSOR_IP` .102, `RIGHT_SENSOR_IP` .103; about 46° to either side, same laser
line). The side sensors see the flanks of the bead down to the floor — what the top-down view hides: the bead is
nearly round and touches the floor on only about 57 % of its width. `sensorMerge` brings their points into the
centre sensor's frame and merges the three views into one outline per profile. The merged result is a
**second analysis of the same recording**, kept next to the one-laser one: the run's **three-sensor twin**
(key `<run>_3L`, cache `<raw>_processed3.h5`). The one-laser pipeline and its caches are unchanged.

- **Reading** — `profileLoading.load_side_sensors` reads both side sensors in one pass over the raw capture,
  each as a compact `SensorFrames` (about 60 MB per run and sensor), together with the centre sensor's frame
  counters and arrival times. The centre profiles themselves come from the one-laser cache: cache row `r` is
  the centre frame `raw_start + r` of the capture (checked on the arrival times).
- **Pairing** (`pair_frames`) — all three sensors are triggered together, and each numbers its frames with
  its own counter (`block_id`, +2 per frame). Two frames of one trigger therefore differ by a constant counter
  offset; it is the most frequent counter difference among the pairs nearest in arrival time. A centre frame
  whose partner counter does not exist lost its side frame. The sensor clocks are **not** used across
  sensors: the right sensor's clock drifts by up to 1.3 s within a run (Exp1Ok, Exp1Weird) and jumps by 12 s
  in Exp2Good2, although its `time_synced` flag is set. Arrival times alone are not exact either: they bunch
  whenever the capture stalls (every file flush, 0.5 % of the frames).
- **Alignment** (`fit_sensor_transform`) — ONE rigid transform per side sensor and run (a rotation and two
  shifts) takes its raw points into the run's levelled centre frame. Start values come from the data: the side
  sensor's own floor line gives the angle and, once rotated, the height; the bead caps (the part above 90 % of
  the bead height, which both sensors see completely) give the sideways shift. A robust least-squares fit then
  minimises, over about 400 profile pairs spread over the run, the height difference between the two sensors
  on the floor beside the bead (fixes angle and height) and on the bead top (fixes the shift). The transform is
  never fitted per profile: the sensors are mounted rigidly (the angle between a side sensor and the centre
  sensor is the same in every run of the day within 0.02°), a per-profile shift scatters by 0.1–0.2 mm (1 mm
  near ruptures), and 0.1 mm of shift changes the merged area by 0.7 %.
- **Frame lag** (`estimate_frame_lag`) — the three laser lines do not meet the belt at exactly the same place,
  so a side sensor shows a given cross-section a fraction of a frame before or after the centre: the left one
  about 0.5–0.9 frames before, the right one 0.2–0.5 frames after. It only matters where the cross-section
  changes within a millimetre of belt — at ruptures. Measured and reported; `FramePairing.lagged(n)` gives the
  pairing with the frame of a neighbouring trigger. The merge pairs each side sensor at the whole frame
  nearest to its measured lag (`SideSensor.merge_lag`: left −1, right 0 in the September runs). The true
  lag is a fraction of a frame and changes a little with the belt speed (left −1.0 … −0.65 frames from 0.10
  to 0.22 m/s, right +0.30 … +0.47), so up to half a frame of mismatch remains: where the cross-section
  changes along the belt, the left sensor fits best one frame earlier in 88 % of the profiles and at the
  same trigger in 11 %, the right one at the same trigger in 60 % and one frame later in 38 % (Exp1Good).
  With the nearest whole frame the side and centre sensors then differ by 0.06 mm (left) and 0.09 mm (right)
  on the bead top there (median). Interpolating between the two neighbouring frames would remove most of
  it; not done (TODO).
- **Check** — `python profileProcessing.py --check-sensors <keys>` prints per run and side sensor the share of
  frames paired, the angle to the centre SENSOR (the run's own levelling taken off: a property of the mount),
  the shifts, the agreement on bead tops and floor, and the frame lag. Writes nothing.
- **Merge** (`merge_profile`) — per profile with a bead (decided by the centre sensor as before, so the
  segments stay the same) ONE outline from the three views, ordered like a profile: the right sensor's points
  from its floor contact up the right flank to the hand-over, the centre sensor's over the middle ± 20 % of
  the bead width (`HANDOVER_FRACTION`; it sees the top squarely), the left sensor's down the left flank to
  its floor contact. A side sensor's points are already in outline order (one height per column of its own
  frame), so its piece is a slice of them: from the first point within 0.3 mm (`CONTACT_TOLERANCE`) of the
  floor beside the bead (`SIDE_FLOOR_WINDOW`: its own floor 2–6 mm outside the top-down edge) to the first
  point past the hand-over. Where the sensor cannot see lower — under the lowest part of the undercut — its
  points jump from the bead to the floor along its sight line, and the outline follows: what no sensor sees
  counts as material, so the merged area is an **upper bound** (a much tighter one than the top-down
  column). The side sensor's floor replaces the centre's from 2 mm outside the bead inwards — it sees the
  floor under the overhang.
  - *Lifted bead*: at a rupture the filament end hangs in the air; the side sensors see the floor under it
    and their two sight lines cross below the bead. Both pieces are cut at the crossing (`_cut_crossing`),
    the outline is a closed loop above the floor, `isLifted` is set. The underside itself is seen by no
    sensor.
  - *A side view that cannot be used* — no frame, the outline cannot be followed from the floor to the top
    (typically the first ~15 profiles of a segment, an overhanging head over the clay strip), or it differs
    from the centre by more than 1.5 mm at the hand-over (`MAX_HANDOVER_MISMATCH`): that side keeps the
    centre's own points, i.e. the top-down outline; `sideViews` (0–2) says how many side views a profile uses.
  - *Measures* (`merge_profiles`): the pipeline's own functions run again on the merged cloud —
    `width_from_filament_edges` (`widthOuter` = the real largest width), `measure_filament_height`,
    `measure_filament_area` (`areaShoelace` = the outline closed along z = 0, as before). Kept from the centre
    profile: levelling and floor fit, the floor / filament decision, `isFlat`, `widthFlank` (a top-down
    measure). `areaSimpson` is not kept (one height per x no longer holds; `areaTopDown` is the top-down
    reference). New:
    `areaTopDown` / `widthTopDown` (the one-laser values), `contactWidth` (between the two floor contacts),
    `isLifted`, `mergeMismatch`, per-point `pointSensor`. The input profiles are not changed.
- **Views** — `sensorOverlay.plot_sensor_overlay` (2D: the three profiles of one trigger overlaid, stepped
  through with a slider or the arrow keys, with the merged outline and both areas), fed by
  `dataAnalysisSetup.load_sensors()`; and in 3D the layers "centre sensor" / "left sensor" / "right sensor"
  of the preprocessing view — everything each sensor sees along the belt, in its colour, loaded for the run
  shown with the button "load sensor views" (`dataAnalysisSetup.sensor_view_loader`; every 3rd profile for a
  run drawn in full). For a twin the centre sensor's view comes from the run's one-laser cache: the merged
  cloud kept the centre's points only over the middle of the bead, and this brings back the ones the side
  sensors replaced. For a one-laser run the cloud already is the centre sensor's view, so "centre sensor"
  only recolours it. While a sensor's layer is shown, the run's own points of that sensor take the sensor's
  colour too: they are the same points, and two colours on them would flicker. "raw" is always the centre
  sensor's recording before the levelling, also for a twin. The 2D viewer's button "run numbers" (key `i`) merges the whole run
  once (about 10 s, in memory) and lays its numbers over the strip: per side sensor how it pairs and fits,
  then `merge_summary_lines` — side views used, lifted beads, merged area and width against the top-down
  ones. (The mass balance with both areas is in the mass-balance cell, for a twin.)
- **The three-sensor twin** — `python profileProcessing.py <run>_3L` runs the same pipeline with the merge
  as one extra step after the per-profile processing (`profileProcessing.merge_side_sensors`): the cloud of
  every profile with a bead becomes the merged one, the outline measures are taken on it, and from there on
  — PLC join, segment cleanup, zones, volume, lengths, segment shape — the code is the same as for the
  one-laser run. The twin's cache has the same layout and field names, so every plot reads it like any
  run: `ACTIVE = "Exp1Good_3L"` shows it, `ACTIVE_RUNS = ("Exp1Good", "Exp1Good_3L")` compares the two
  setups in the 2D plots (its material label ends in ", 3 lasers", so "compare by material" keeps them
  apart too). In a twin, `areaShoelace` / `widthOuter` and everything built on them (slab and segment
  volume, the segment shape features, the mass balance) are the merged values; `areaTopDown` /
  `widthTopDown` keep the one-laser values of the same profile, and the mass-balance table shows both
  areas. What the merge must not change — times, machine state, which profiles hold filament, the segments
  and their lengths — is checked with `python profileProcessing.py --compare-setups <run>`.
- **The side sensors in the twin's cache** — the raw capture stores one group per profile, so reading the two
  side sensors from it takes about 45 s per run although they are only about 170 MB of points. Processing a
  twin reads them anyway; it now also writes them into the twin's cache (`sensorMerge.save_sides`, group
  `/sides`): each side sensor's frames in its own raw frame, with its pairing (frame counters), its transform
  and its frame lag — for the profiles the cache holds. `load_sides` rebuilds the `SideSensor` objects from
  that in a fraction of a second, paired and aligned exactly as for the twin's merge (nothing is fitted
  again). The cross-section viewer and the side layers of the 3D view use it; a twin processed before
  2026-12-14 has no `/sides` and they fall back to the raw capture. Exp6_2: cache 77 → 94 MB, the side
  sensors back in 0.2 s, and a merge from them gives all 14 727 outlines of the twin again, point for point.
- **The twin in the existing plots** — it is a run like any other: the 2D plots compare it with its
  one-laser run by run or by material, the heat map switches between them with the run buttons, the
  mass-balance cell prints each run's table with the area measures that run carries. In the 3D
  preprocessing view a twin's cloud is the merged one, and a **"by sensor"** tick colours its points by
  the sensor they come from (centre red, left blue, right green): floor and filament are drawn as one
  cloud per sensor and recoloured in place, so the tick costs no memory (a copy of the points per sensor
  did not fit for one run in full: 16.9 M points, 2.0 GB as it is). A view without a twin has no such
  tick.
- **The twin's own fields in the plots** — `areaTopDown`, `widthTopDown` (the one-laser values of the same
  profiles), `contactWidth`, `sideViews`, `isLifted`, `mergeMismatch` (`profile3Dplotting.SENSOR_FEATURES`,
  selector group "Sensors"). The workbench cells add them to their feature lists only when a twin is among
  the runs shown (`dataAnalysisSetup.sensor_features()`), so a view of one-laser runs offers exactly what it
  did before; with a twin next to a one-laser run they are offered and stay empty for the one-laser run.
  Heat map: one button "Sensors: merge → values" whose sub-panel lists the six (the left panel grows by one
  row, not six); `sideViews` and `isLifted` get labelled colour-bar ticks (none / one / both, no / yes).
  Stepwise, continuous and feature-vs-time plots: a group "Sensors" in the selector — e.g. `areaShoelace`
  and `areaTopDown` ticked together draw the merged against the top-down area of the same profiles per speed
  level, and `mergeMismatch` per speed level shows how the disagreement between the sensors grows with the
  belt speed (the side sensors see a cross-section a fraction of a frame before / after the centre). With
  the longer list a selector panel is drawn dense — smaller labels, the same label spacing in every group
  (`_PANEL_DENSE_ROW_PT` in `featurePlcTrends` / `featureComparison`); a panel with the usual list is drawn
  as before. In a twin `areaSimpson` has no value (the feature-vs-time legend says "no data").

A remaining scale difference between the sensors (left 0.2 %, right 0.5 %: bead tops read 0.02 / 0.035 mm
high, floors 0.01 / 0.03 mm low after the fit) is not fitted.

How far the merged area can be trusted was checked from both sides (2026-12-12). On the round beads of the
water/clay 1.375 runs it is 6.5–8.5 % smaller than the top-down area, and the mass balance moves from
104–112 % to 94–102 %. On the wide, flat beads of the water/clay 2 runs (Exp4, Exp5, Exp6_2: floor contact on
96–98 % of the width, nothing hidden) it equals the top-down area within +0.4 … +1.1 %, and their mass
balance is 97–98 % with one laser already (Exp4, Exp5). A side sensor that delivers no frame (Exp6_2: the
right one for 6 s) leaves the top-down outline on its side; `sideViews` shows where.

### 4.2 Acquisition pipeline (`rawProfileUdpCapturing.py`)

```
run_udp_listener()
  └─ recvfrom() loop:
       parse_header()                    # block_id, frame_type, frame_index
       ├─ measurement packet  → parse_udp_packet_measure() → MeasurementData
       ├─ Z-profile start     → buffer fragment
       └─ Z-profile continuation → reassemble → parse_udp_packet_zProfile()
       pair Z-profile with its MeasurementData (by block_id ±1)
       HDF5ProfileWriter.write_profile()  # group "profile_NNNNNN" per profile
```

Profiles and measurements arrive as separate UDP blocks and are paired by adjacent
`block_id`. Unpaired blocks are buffered in in-memory dicts until their partner
arrives.

### 4.3 Legacy registration pipeline (`LidarProfileAnalysis_oldRegistration.py`)

Per group: rotate / level → `registerAndShiftProfiles()` → `generateJoinedProfile()` →
area calculations. **Dormant** — depends on a `.y` attribute the current `profileData` no
longer has, and the CSV loaders it used (`loadProfiles`/`groupProfiles`) were removed in the
cleanup. Its module `profileRegistration.py` and the entry point both live in `old/` now; the
three-sensor merge (`sensorMerge.py`, §4.1) replaces it.

---

## 5. Coordinate-system convention

- Profiles are stored as `x` (across-track position) and `z` (height).
- In the 3D plot, height is currently placed into the **y** slot of the PyVista
  point array (`column_stack((x, z, 0))`), and the print path runs in the x–z
  plane. The code's own comments flag this as confusing.
- **Authoritative rule going forward:** height lives in `z`. Anything reading `.y`
  off a `profileData` is legacy and incorrect (see debt below).

---

## 6. Data storage format (HDF5)

One group per profile, named `profile_NNNNNN`, written by `HDF5ProfileWriter`:

- Datasets: `x`, `z` (the profile points), plus `measurement_*` arrays when present.
- Attributes: `block_id`, `frame_type`, `frame_index`, `source_ip`, timing
  (`timestamp_sec`, `timestamp_usec`), `encoderValue`, `quality`,
  `measurement_rate_hz`, `profile_length`, `arrival_time`, etc.

A capture from the three-sensor trio holds all three sensors' profiles interleaved in this one file;
`load_profiles(..., source_ip=...)` keeps only the groups whose `source_ip` attribute matches (the
pipeline reads the centre sensor, `datasetConfig.CENTRE_SENSOR_IP`). The May 2026 captures are
single-sensor and are read without a filter.

`load_profiles()` takes `x`/`z` (plus any known `profileData` fields present) and maps two raw
timing attributes onto fields: `arrival_time` → `arrivalTime` (the absolute clock for the PLC join)
and `timestamp_sec` + `timestamp_usec` → `sensorTime` (the low-jitter sensor clock used for the
physical plot spacing). The rest of the rich sensor metadata is written but not yet consumed.

### Processed cache (`save_profiles` / `load_profiles`)

A second, much smaller HDF5 holds the *processed* result so plotting can skip the raw
load and the processing pipeline. It is a **columnar "table"** — every per-profile field is one
array keyed by profile index (profile *i* = row *i*), so the whole cache loads in a handful of bulk
reads instead of ~N tiny per-group reads (measured **~142 s → ~5 s** on the 90.7k Exp1 cache):

- **`/points`** (per-point arrays, padded): `x`, `z` (rotated + levelled coordinates) and `floorMask`
  (per-point floor/filament split) as `[N, L]` matrices (L = max point count), with `lengths` `[N]`
  giving each profile's valid point count; plus `widthFlankIdx` (the two flank-foot indices) and
  `widthOuterIdx` (the two outer filament-point indices) as `[N, 2]` int (`-1` = absent / None).
- **`/scalars`** — every per-profile *scalar* field as a length-N `float64` dataset (NaN = unset):
  `m`/`b` (floor fit), `widthFlank` (smoothed-slope flank-foot method, NaN when < 2 flanks), `widthOuter`
  (filament-edge method), `heightP95` / `heightSmooth` (robust filament heights, percentile vs
  median-smoothed; NaN when flat), `areaSimpson` / `areaShoelace` (filament cross-section, integration vs
  shoelace; NaN when flat), `segmentVolume` / `sliceVolume` (filament-segment total vs per-profile slab
  volume; unset for flat profiles), `segmentLength` (filament-run length; unset on flat) / `defectLength`
  (pure-floor-run length; unset on non-flat), the per-segment **shape** features
  (the body thinning family `segmentBody{Area,Width,Height}{Thinning,Steadiness}`, plus `segmentCriticalArea`,
  `segmentCriticalWidth`, `segmentRuptureLength`; broadcast per
  segment, NaN off a rupture /
  on a too-short segment or a continuous filament — `segmentCriticalArea` is the cross-section at the rupture start) plus
  `segmentSection` (per-profile phase flag
  1/2 = body/rupture, NaN elsewhere; a heat-map debug view), `segmentShapeStatus` (per-segment
  shape-analysis sort-out reason 0-6: 0 kept / 1 too short / 2 continuous / 3 degenerate / 4 tiny body /
  5 erratic width / 6 thick end, paper slip; a heat-map debug view), `isFlat` (raw "no filament points"), `isSegment`
  (cleaned "part of a real filament segment", from `clean_flat_runs`), `isContinuousZone` (in a stretch
  printed as continuous filament, occasional ruptures included, from `classify_continuous_zones`), `flatness` (line-fit RMS residual; unset for
  the default floor-based flat method), `arrivalTime` (absolute Unix capture time), `sensorTime` (sensor clock
  seconds, for inter-profile dt), the 10 joined PLC channels (`mortarPumpFlow`, `pressure*`,
  `printHead*`, `rollerband*`, `viscoPump*`) read at the deposition moment `depositionTime` (a profile laid down
  before the log began is not kept), and `rollerbandSpeedAtScan` (the belt speed at the scan — the spacing).
- **Three-sensor twin only** (`<raw>_processed3.h5`, same layout): `x` / `z` / `floorMask` are the merged
  cloud; `/points/pointSensor` (`[N, L]` uint8: 0 centre, 1 left, 2 right); scalars `areaTopDown` /
  `widthTopDown` (the one-laser values), `contactWidth`, `sideViews` (0–2), `isLifted`, `mergeMismatch`;
  `areaSimpson` unset; file attributes `sensors = "three"`, `left_ip` /
  `right_ip` and `merge_<side>_…` (the transform `angle_deg` / `tx` / `tz`, `top_residual` /
  `floor_residual`, `paired_share`, `frame_lag`, `frame_used`). A one-laser cache has none of these.
- **`/sides`** (three-sensor twin only, read on request by `profileLoading.load_side_frames`):
  `centre_frame_id` (`[N]` int64, the centre sensor's frame counter of every cache row) and per side sensor
  a group `left` / `right` with `frame_id`, `arrival`, `lengths`, `x` (`[M, L]` int16), `z` (`[M, L]` uint16)
  — its frames in its own raw frame, only those the cache's rows can pair with — and as attributes its `ip`,
  the pairing (`counter_offset`, `counter_step`, `agreement`), the transform (`angle_deg`, `tx`, `tz`,
  `top_bias`, `top_residual`, `floor_bias`, `floor_residual`, `pairs`), `frame_lag` and `lag_agreement`.
- **`/names`** — `[N]` strings.
- **File attributes**: `layout = "columnar"`, `n_profiles`, `kind = "processed"`, `source_file`
  (provenance), `experiment` / `material` / `plc_file` / `plc_offset_s` (which registry run the cache is,
  its material label, and the PLC log + clock offset it was joined with), `nozzle_to_sensor_m` (the
  distance behind the deposition-time channels), `source_ip` (the sensor read,
  only on caches built from a multi-sensor capture), `raw_start`/`raw_end` (the raw
  index span the cache covers — counted within that sensor's profiles — after the PLC trim: scanned inside
  the log and laid down after it began), and `level_angle`/`level_offset` — the uniform leveling transform. The plot workbench
  reconstructs the pre-leveling ("before") x/z by inverting it (`unlevel_profiles`) instead of
  reloading the raw file; `raw_start`/`raw_end` remain as provenance and the fallback for caches
  predating the stored transform.

`load_profiles` routes by file attribute: `layout="columnar"` → this table; a raw acquisition file
(`profile_NNNNNN` groups, no `layout`) → takes `x`/`z` + `arrival_time`/`timestamp_*`; an **old
per-group processed cache** (`kind="processed"` but no `layout`) is **rejected** with a "reprocess to
the columnar layout" error (the legacy processed-cache reader was removed — reprocess old Exp2/Exp3
caches before use). Padded storage suits the sensor's near-fixed profile width (negligible waste, gzip
squashes the padding); if profile lengths ever varied widely, `/points` would switch to concatenation
+ an offsets index. The default (floor-based) flat method caches `isFlat` directly and leaves
`flatness` unset; `load_profiles` only re-derives
`isFlat = flatness < FLATNESS_RMS_THRESHOLD` for the optional line-fit method
(`flag_flat_profiles(use_line_fit=True)`), which stores an RMS `flatness` — so that cutoff can be
retuned without reprocessing.

Example sizes: a 2000-profile slice is ~30 MB processed vs ~810 MB raw, and loads in
~1 s vs ~19 s. Switching a cache to the columnar layout requires one reprocess
(`python profileProcessing.py`); until then the old cache loads via the fallback path.

---

## 7. Known technical debt & risks

Severity is relative to *current* behaviour. Full remediation backlog in
[TODO.md](TODO.md).

| # | Issue | Risk |
| - | ----- | ---- |
| 1 | ~~**`.y` vs `.z` mismatch.** `profileRegistration.py` reads `.y`, but `profileData` only defines `x`/`z`.~~ **Closed, not fixed:** the module is superseded by `sensorMerge.py` and was moved to `old/` (2026-12-12). | — |
| 2 | ~~**Name collision** between the wire-format `ProfileData` (`rawProfileUdpCapturing.py`) and analysis `profileData` (`profilePointsClass.py`).~~ **Resolved:** the wire-format class is now `ProfileDataRaw`. | — |
| 3 | **Wildcard imports** (`from x import *`) — now confined to the legacy `old/profileRegistration.py`; the active analysis modules use explicit imports. | Low — limited to off-path legacy code. |
| 4 | **Magic constants** — many are now named in `profileProcessingAlgorithms.py` (`MIN_PROFILE_POINTS`, `FLOOR_POINT_THRESHOLD`, the positional-prior, slope-peak and smoothing-window constants). The path geometry is now named too (`PATH_TURN_RADIUS` / `PATH_STRAIGHT_LENGTH` in `profile3Dplotting.py`, the `UNIFORM_PROFILE_DISTANCE` fallback in `profileProcessingAlgorithms.py`). Still un-named: the UDP address/port and parser byte offsets (`rawProfileUdpCapturing.py`). Values are unit-dependent (1 unit ≈ 0.01 mm). | Medium — a shared `config` module is still wanted for the rest. |
| 5 | **Dead code & unused imports** (active pipeline cleared): the CSV loaders, `find_border_points`, the `borderPoints` field, and unused imports were removed. Remaining is out-of-scope legacy (`old/profileRegistration.py`); the `profilePointsClass.py` max-height block is intentionally kept for later (the area block it sat with is now implemented as `measure_filament_area`). | Low — clutter, risk of "fixing" code that never runs. |
| 6 | **Missing type hints & docstrings** on most module-level functions. | Low/Medium — slows comprehension; no static-analysis safety net. |
| 7 | **No error handling at boundaries**: HDF5 load assumes well-formed files; UDP parser uses a broad `except Exception` and unbounded buffering dicts. | Medium — silent data loss / memory growth on malformed or out-of-order packets. |
| 8 | **Hardcoded paths & IP** in the entry scripts. | Low — non-portable; blocks reuse on another machine. |
| 9 | **No tests, lint, or type-check config.** | Medium — refactors are unguarded as the codebase grows. |
| 10 | ~~**`load_profiles` reads *all* profiles, then the caller slices.**~~ **Resolved:** `load_profiles(fileName, start, end)` reads only the requested range, and `profileProcessing.py` validates the range against a fast `count_profiles()` peek. | — |

### Suggested direction (not yet done)

Incremental, behaviour-preserving steps, in priority order, are tracked in
[TODO.md](TODO.md). The highest-leverage early moves are: a small `config`/constants
module for the magic numbers, replacing wildcard imports in new/edited files, and a
`pytest` suite around the pure functions (`moving_average`,
`get_baseline_from_profileBorder`, width detection) so later cleanups are safe.
