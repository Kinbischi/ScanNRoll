# Changelog

All notable changes to this project are documented here.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).
This project does not yet use formal version numbers; changes accumulate under
`[Unreleased]` until a versioning scheme is adopted.

## [Unreleased]

### Added
- **Every plot says what the selected feature is; the mass balance of all runs compared, in %; the print-head
  pressure as a feature of the stepwise plot** (2026-12-16).
  - **Explanation of the selected feature.** `profile3Dplotting.FEATURE_EXPLANATION` holds one short line per
    feature (one entry per `FEATURE_DISPLAY` key, at most `EXPLANATION_MAX_CHARS` = 110 characters, no unit —
    the axis carries it); `feature_explanation()` gives it as `<feature> — <what it is>`. The four 2D plots
    show it in a light box above the plot title (`featureComparison.ExplanationLine`; the band above the title
    is free in all of them, so nothing is covered), the heat map in a line or two under its title
    (`plottingClass._set_explanation`: one text actor, only its text changes). Explained is the feature
    **clicked last**: in the feature-vs-time plot the curve ticked last (unticking falls back to the one ticked
    before); in the stepwise and continuous plots the y feature ticked last or the x channel / x subject,
    whichever was clicked last; in the proportionality plot the feature of the term clicked last (its feature
    or its power; a term switched off: the axis' first term); in the heat map the active feature. Nothing
    shown: no line.
  - **Mass-balance plot** (`featureComparison.MassBalancePlot`). (1) The lower panel of the one-run view is
    now the **running balance in %** (filament volume found so far / volume pumped so far, a line at 100 %) in
    place of measured − pumped in mL; its y-range is taken from 5 s after the first deposition on
    (`BALANCE_SETTLE_S`: before that next to nothing is pumped and the ratio jumps). (2) With several runs the
    run radio has a new first entry **"all runs"**, the view the plot opens with: on top every run's running
    balance over time, below it the balance per belt-speed level against the belt speed
    (`mass_balance_table` — the numbers of the printed table; levels with at least 0.5 m of belt), which
    compares runs whose speed schedules differ. One colour per run (`compareGroups`), named in a legend under
    the radio. (3) **Three sensors against one from the twin alone**: a three-sensor twin keeps the one-laser
    area of every profile (`areaTopDown`, `ONE_LASER_AREA_FIELD`), so it is drawn with both setups — solid =
    three sensors, dashed = one laser. The dashed line is exactly the balance of the twin's one-laser run
    (checked on Exp1Ok: per level 104.1 / 105.4 / 105.4 / 105.4 / 106.0 / 110.4 % from the twin and from the
    one-laser run), so only the twins need loading. In the all-runs view a one-laser run next to a twin is
    dashed too: the line style says the setup, the colour the run. The cumulative volumes, the time axis and
    the speed marks of the one-run view are unchanged.
  - **Print-head pressure**: `pressurePrintHead` is now among the y features of the stepwise plot
    (`dataAnalysisSetup.PLC_FEATURES`, next to `pipePressureDifference`), so it can be read per belt-speed /
    draw-ratio level. It was already offered in the heat map, the feature-vs-time plot, the continuous plot
    (both axes) and the proportionality plot.
  - Checked on real data (Exp1Good alone; Exp1Ok_3L + Exp1Ok; six twins), pictures of all six cells before and
    after: outside the new line the 2D plots are pixel-identical (stepwise: also outside its feature panel,
    which has one row more); the heat map differs only where the explanation stands; the mass-balance curves
    (time, pumped, measured, speed marks) are identical number for number, and for one run the upper panel is
    pixel-identical. Six twins: the all-runs view builds in 5 s. Regression check: cache identical, the only
    differences are the 17 new `pressurePrintHead` entries of the stepwise numbers — baseline re-saved. Tests:
    new `tests/test_feature_explanation.py` (9), four more in `tests/test_mass_balance.py`.
- **Three sensors, step 5: the water/clay 2 runs as the test on beads without undercut — Exp4, Exp5 and
  Exp6_2 processed, one laser and three sensors** (2026-12-12; first caches of these runs, new files only:
  `<raw>_processed.h5` and `<raw>_processed3.h5`).
  - **One laser** (never processed before): one continuous bead per run — a single segment, no gap — wide and
    flat, at 0.04 / 0.06 / 0.08 m/s. Width × height: Exp4 38.5 × 15.1, 29.6 × 12.3, 23.6 × 10.7 mm; Exp5
    35.2 × 15.6, 27.8 × 12.6, 22.1 × 11.1 mm; Exp6_2 32.6 × 16.5, 25.0 × 13.4, 21.0 × 12.1 mm (18 835 /
    22 420 / 14 727 profiles). `--check-alignment`: OK for all three — belt stops say 659.08 / 659.06 /
    659.02 s against the 659.0 s used, the speed steps a nozzle → sensor distance of 0.48–0.52 m.
  - **Twins**: the rig is where it was in the other runs (side sensors at +46.79 … +46.82° / −46.37 …
    −46.38° to the centre sensor; bead tops agree within 0.04–0.05 mm, floors 0.04–0.05 mm). Both side views
    are used on 100 % of the profiles (Exp4, Exp5), no profile is lifted, the floor contact is 96–98 % of the
    width. **Merged area = 100.4 % (Exp4), 100.5 % (Exp5), 101.1 % (Exp6_2) of the top-down area** (per
    level +0.3 … +1.4 %) — expected was within about 2 %. `widthOuter` +2.5 / +2.9 / +4.6 % (the side sensors
    follow the foot of the bead further out), `heightP95` −0.2 %. Identical in both results, as in the other
    runs: floor fit, `widthFlank`, `isFlat`, `isSegment`, `isContinuousZone`, `segmentLength`, times, machine
    channels. Mismatch between the sensors 0.06 mm (median), 0.12–0.14 mm (95 %).
  - **Mass balance**, one laser → twin: Exp4 97.5 → 97.9 % (per level 96.0 / 98.0 / 97.6 → 96.3 / 98.3 /
    98.2 %), Exp5 97.2 → 97.8 % (96.0 / 98.0 / 97.2 → 96.4 / 98.5 / 98.2 %), Exp6_2 100.5 → 101.6 % (101.8 /
    97.6 / 102.1 → 102.7 / 98.8 / 103.6 %).
  - **What it shows**: where the top-down view hides nothing, the merge leaves the area as it is; where the
    bead is round (the water/clay 1.375 runs) it takes off 6.5–8.5 %. And the two setups meet: a bead without
    undercut reads 97–98 % in the mass balance with ONE laser (Exp4, Exp5), the round beads read 104–112 %
    with one laser and 94–102 % with three (five of the seven runs at 96–98 %). So the 7 % were the hidden
    undercut; what is left below 100 % has another cause (candidates: the pump flow, clay left on the paper).
  - **A side sensor that drops out** (Exp6_2: the right sensor delivered no frame for 6.7 % of the triggers,
    most of them between 31.4 and 38.4 s): the merge keeps the top-down outline on that side — `sideViews`
    reads 1 there (three stretches of 0.55, 4.6 and 0.6 s; visible at once in the feature-vs-time plot), the
    area stays within 0.3 % of the top-down one, nothing breaks.
  - **Viewer** (`sensorOverlay`): on these slow runs the merge pairs the left sensor two frames back (−2), which
    the "frame" radio did not offer — the viewer showed −1 while the merge used −2. The radio now offers the
    usual three frames moved just far enough to hold the merge's frame (`_frame_choices`: here −2 / −1 / same
    trigger) and starts on it; for the other runs nothing changes (−1 / same / +1).
  - **Frame lag on a smooth bead**: measured left −1.67 … −1.73 frames (used −2), right −0.74 / −0.18 / 0.00
    (used −1 / 0 / 0). The right sensor's value is not well determined here — a bead that barely changes
    along the belt gives the correlation no edge to lock on (Exp4: −0.74 over the whole capture, −0.20 over
    the part inside the PLC log) — and it does not matter for such a bead. Together with the other runs the
    lag follows `a + b / belt speed` (noted in TODO for the later interpolation).
  - Test: +1 (`tests/test_sensor_merge.py`: the viewer's frame choices on a slow belt). 132 pass.
- **Three sensors, step 4 (rest): the twin's own fields in the existing plots** (`profile3Dplotting`:
  `SENSOR_FEATURES`, `EXPANDER_GROUPS["mergeValues"]`, colour-bar tick labels for `sideViews` / `isLifted`;
  `dataAnalysisSetup.sensor_features()`; the heat-map, feature-vs-time, stepwise and continuous cells).
  `areaTopDown`, `widthTopDown`, `contactWidth`, `sideViews`, `isLifted` and `mergeMismatch` are offered
  by the cells **only when a three-sensor twin is among the runs shown** — the cell adds
  `sensor_features()` to its feature list. So the lists `PLC_FEATURES` / `HEATMAP_FEATURES` stay as they
  are, a view of one-laser runs offers exactly what it did, and the regression baseline needs no new entries
  (this replaces the earlier idea of putting the fields into the default lists and re-saving the baseline).
  - **Heat map**: one button "Sensors: merge → values"; its sub-panel (upper right) lists the six fields, like
    the body-thinning family. The left panel grows by one row, not six, and still fits the default window.
    `sideViews` is labelled none / one / both on the colour bar, `isLifted` no / yes. With a one-laser run
    shown next to a twin, the fields are grey (no value).
  - **2D plots**: a group "Sensors" in the selector of the stepwise, continuous and feature-vs-time plots. A
    selector panel that gets too long for its labels is now drawn dense — smaller labels and boxes, and the
    same label spacing in every group (`_PANEL_DENSE_ROW_PT`); a panel with the usual list is drawn exactly as
    before. A feature without any value (`areaSimpson` in a twin) reads "no data" in the feature-vs-time
    legend instead of "nan-nan" (and no longer warns).
  - **Fix on the way**: a heat-map expander group given only in part (e.g. `features=... + ("contactWidth",)`)
    listed all its members in the sub-panel, and a click on one that was not given failed; the sub-panel now
    lists only the members given (`plottingClass._member_shown`).
  - **Checked** off-screen by running the real cells of `dataAnalysis.py` for Exp1Good in three selections.
    One-laser alone: the heat map, feature-vs-time, stepwise and continuous pictures are identical pixel
    for pixel before and after the change. Twin alone and twin next to its one-laser run: the fields are
    offered (heat map 29 buttons instead of 28; stepwise 28 features instead of 22; continuous 33 instead of
    27) and drawn. `regressionCheck.py compare`: IDENTICAL, no new entries.
  - **What the fields show, per belt-speed level** (seven twins, medians; stepwise plot):
    - Exp1Good, one laser → twin: `areaShoelace` 248.8 → 234.2, 186.7 → 172.7, 212.7 → 198.1, 188.5 → 174.7,
      186.2 → 171.8, 190.3 → 176.5 mm² (0.07 … 0.22 m/s); `widthOuter` +0.6 … +0.7 mm; `heightP95` −0.03 mm;
      `widthFlank` identical; `massBalance` 100.1 → 94.6, 105.0 → 96.5, 105.3 → 97.2, 105.5 → 97.1,
      104.3 → 96.5, 106.9 → 98.3 %.
    - `contactWidth`: 7.7–11.5 mm, i.e. 49–59 % of the merged width at every level of every run (69 % on the
      short 0.22 m/s stretch of Exp2Good1).
    - `mergeMismatch` grows with the belt speed in all seven runs: 0.043–0.053 mm at the slowest level,
      0.10–0.13 mm at 0.20–0.22 m/s (95 % of the profiles below 0.09–0.11 mm → 0.28–0.41 mm). The merged /
      top-down area ratio shows no such trend (0.90–0.955 at every level), so the frame pairing does not
      bias the area; it adds scatter at the hand-over, more at high speed.
    - `isLifted`: 0 % where the filament is continuous (0.07 m/s), 4–7 % of the bead profiles once it
      ruptures regularly (the lifted ends; 21 % on the short 0.22 m/s stretch of Exp2Good1); `sideViews`
      2.00 → 1.88–1.94 on average.
  - Tests: `tests/test_sensor_features.py` (7): when the cells offer the fields, one heat-map button, a group
    given in part, the dense panel in both 2D plots (and the usual panel unchanged), the "no data" legend.
    131 pass.
- **Three sensors, step 4 (first part): a twin in the 3D preprocessing view — points coloured by sensor**
  (`profile3Dplotting`: `plot(..., sensor=)`, `get_profile_points_for_plot(..., sensor=)`, the "by sensor" tick
  via `add_layer_toggles`' new optional `tints`, `SENSOR_TINT_LAYER`; display entries and the selector group
  "Sensors" for `areaTopDown`, `widthTopDown`, `contactWidth`, `sideViews`, `isLifted`, `mergeMismatch`). For a
  three-sensor twin, floor and filament are drawn as one cloud per sensor, and ticking "by sensor" recolours
  them in place (centre red, left blue, right green) — instantly and without a second copy of the points. A
  first version with one extra layer per sensor doubled the points and ran out of memory for one run in full;
  as it is, the twin in full takes what a run took before (16.9 M points, 2.0 GB, built in 13 s), and a view
  without a twin looks as before (no such tick). Checked off-screen with the Exp1Good twin from a temporary
  file: alone in full, and thinned next to its one-laser run.
  - The other existing plots need no change for a twin: the stepwise / continuous / proportionality plots
    compare it with its one-laser run (by run or by material), the heat map switches between the two with the
    run buttons, the mass-balance cell prints each run's table with its own area measures.
  - Not yet: the twin's fields in the cells' default feature lists (`PLC_FEATURES`, `HEATMAP_FEATURES`) — that
    adds entries to the regression baseline and needs a look at the heat map's left panel in a live window.
  - Tests: `tests/test_preprocessing_runs.py` +2 (recolouring in place; points by sensor). 124 pass.
- **Three sensors, step 3: the three-sensor twin — the merged result as a second cache next to the one-laser
  one** (`datasetConfig.THREE_SENSOR_SUFFIX`, `Experiment.three_sensor`, twin keys in `get_experiment`;
  `profileProcessing.merge_side_sensors`, `--compare-setups`; `sensorMerge.compare_setups`,
  `merge_attributes`; `profileLoading`: optional `/points/pointSensor`; `BALANCE_AREA_FIELDS` + `areaTopDown`).
  - **Twin key**: `get_experiment("Exp1Good_3L")` is the run `Exp1Good` with `three_sensor` set — the same
    recording, analysed with the side sensors merged in. Not a registry entry of its own; only a run recorded
    with side sensors has one. Its cache is `<raw>_processed3.h5`, its material label ends in ", 3 lasers". A
    twin key goes wherever a run key goes: `python profileProcessing.py Exp1Good_3L`, `ACTIVE`, `ACTIVE_RUNS`
    (`("Exp1Good", "Exp1Good_3L")` compares the two setups in every 2D plot).
  - **Pipeline**: one extra step after `process_profiles` — read, pair and align the side sensors and merge
    every profile (`merge_profiles`). Everything after it (PLC join, segment cleanup, zones, volume, lengths,
    segment shape) is the same code on the merged profiles. The one-laser cache is not read or written.
  - **Cache**: same layout and field names; `x` / `z` / `floorMask` are the merged cloud, `pointSensor` says
    which sensor a point comes from; `areaShoelace` / `widthOuter` and what is built on them are the merged
    values, `areaTopDown` / `widthTopDown` the one-laser ones; new `contactWidth`, `sideViews`, `isLifted`,
    `mergeMismatch`; `areaSimpson` is not kept; the file attributes record the merge (`merge_<side>_…`:
    transform, agreement, frames paired, frame lag and frame used). A one-laser cache is written exactly as
    before (`regressionCheck.py reprocess Exp1Good`: IDENTICAL).
  - **Mass-balance table**: `BALANCE_AREA_FIELDS` now names `areaTopDown` too, and a measure that no profile
    of the list carries gets no column — a one-laser run shows `areaShoelace | areaSimpson` as before, a twin
    `areaShoelace | areaTopDown` (merged | one-laser).
  - **`python profileProcessing.py --compare-setups <run>`**: the one-laser cache against the twin's, field
    by field — which per-profile values are identical and which changed by how much. Writes nothing.
  - **Checked on Exp1Good**, the twin processed into a temporary file (191 s, 145 MB against 97 MB; nothing
    written in the data folder). Identical in both results: the floor fit, `widthFlank`, `isFlat`,
    `isSegment`, `isContinuousZone`, `segmentLength`, `defectLength`, the times and all machine channels.
    Changed: `areaShoelace` −6.9 % (median of the values that differ), `sliceVolume` −6.9 %, `segmentVolume`
    −7.8 %, `widthOuter` +4.3 %, `heightP95` −0.2 %, `heightSmooth` on 496 of 15 829 profiles (+0.5 %);
    `segmentCriticalArea` −6.1 %, `segmentCriticalWidth` +5.0 %, `segmentRuptureLength` +5.9 %, the body
    thinning rates; the shape analysis sorts 126 profiles' segments differently (65 lose their shape values,
    61 gain them). Mass balance from the twin cache: 94.6–97.1 % over the speed levels, whole run 96.3 %
    (one-laser 100.1–105.4 %, 104.2 %).
  - **The twin caches**: the seven twins processed on 2026-12-12 (`<raw>_processed3.h5`, 128–215 MB each, no warnings) and
    each checked against its one-laser cache: same rows; floor fit, `widthFlank`, `isFlat`, `isSegment`,
    `isContinuousZone`, `segmentLength`, `defectLength`, times and machine channels identical in all seven;
    `areaShoelace` −6.5 … −8.5 %, `widthOuter` +3.1 … +4.3 %, `segmentVolume` −7.7 … −9.8 %, `heightP95`
    −0.2 %, `segmentCriticalArea` −4.8 … −7.9 % (medians of the values that differ); both side views on
    96.0–97.5 % of the bead profiles, 584–1193 lifted profiles per run. Whole-run mass balance, one laser →
    twin: Exp1Ok 105.9 → 97.4 %, Exp1Good 104.2 → 96.3 %, Exp2Good1 106.1 → 98.1 %, Exp2Good2 112.0 →
    101.6 %, Exp3Good1 106.6 → 96.4 %, Exp3Good2 106.6 → 96.3 %, Exp3Good3Inverse 104.2 → 93.8 %.
  - Tests: +4 (122): twin key, the merged cloud through the cache incl. `pointSensor` and the merge attributes
    (and a one-laser list written as before), the comparison report, the mass-balance columns.
- **Three sensors, step 2: the merged outline — one cross-section per profile from the three views**
  (`sensorMerge.merge_profile`, `merge_profiles`, `merge_summary_lines`, `MergedProfile`,
  `SideSensor.merge_lag` / `merge_partner`; the outline in `sensorOverlay`; a new cell in `dataAnalysis.py`; new
  optional `profileData` fields `pointSensor`, `areaTopDown`, `widthTopDown`, `contactWidth`, `sideViews`,
  `isLifted`, `mergeMismatch`). Still in memory only: nothing is stored, the one-laser caches and pipeline are
  untouched.
  - **The outline** of a profile with a bead: the right sensor's points from its floor contact up the right
    flank to the hand-over, the centre sensor's over the middle ± 20 % of the bead width, the left sensor's down
    the left flank to its floor contact. Floor contact = the first side point within 0.3 mm of the floor beside
    the bead. Where a side sensor cannot see lower, its points jump from the bead to the floor along its sight
    line and the outline follows — what no sensor sees counts as material, so the merged area is an upper bound.
    Lower ends that cross mean the bead hangs in the air (a filament end at a rupture): both pieces are cut at
    the crossing and the profile is marked lifted. A side view that is missing, cannot be followed from the
    floor to the top (mostly the first ~15 profiles of a segment), or differs from the centre by more than
    1.5 mm at the hand-over is not used: that side keeps the top-down outline.
  - **Measures on the merged cloud** by the pipeline's own functions: `widthOuter`, the heights, `areaShoelace`
    (closed along z = 0 as before); the one-laser values stay beside them as `areaTopDown` / `widthTopDown`.
    Whether a profile holds filament is still decided by the centre sensor, so the segments are the same.
  - **Frame pairing**: each side sensor is paired at the whole frame nearest to its measured lag — in all seven
    runs the left sensor's frame of the trigger before, the right sensor's of the same trigger. The true lag
    is a fraction of a frame and moves with the belt speed (Exp1Good: left −1.00 … −0.65 frames from 0.10 to
    0.22 m/s, right +0.30 … +0.47), so no whole frame fits everywhere: where the cross-section changes along
    the belt, the left sensor fits best one frame earlier in 88 % of the profiles and at the same trigger in
    11 %, the right one at the same trigger in 60 % and one frame later in 38 %. With the nearest whole frame
    the sensors then differ by 0.06 mm (left) and 0.09 mm (right) on the bead top there. Interpolating between
    the two neighbouring frames is left for later (TODO).
  - **Measured on the seven processed September runs** (in memory; study values of 2026-12-12 in brackets
    where they differ): both side views used on 96.0–97.5 % of the profiles with a bead, one on 1.4–2.5 %, none
    on 0.9–2.0 %; bead lifted in 584–1194 profiles per run; merged area 91.5–93.4 % of the top-down area;
    `widthOuter` 103.1–104.3 % of the top-down width (the centre sensor loses the last steep bit of each
    flank); floor contact on 50–55 % of the width; side against centre where the outline changes sensor
    0.05–0.07 mm (median), 0.16–0.25 mm (95 %). `heightP95` −0.2 %, `heightSmooth` unchanged (Exp1Good).
    **Mass balance, whole run, top-down → merged**: Exp1Ok 105.9 → 97.4 %, Exp1Good 104.2 → 96.4 %, Exp2Good1
    106.1 → 98.0 % (study 99.2), Exp2Good2 112.0 → 101.6 %, Exp3Good1 106.6 → 96.3 %, Exp3Good2 106.6 → 96.4 %,
    Exp3Good3Inverse 104.2 → 93.8 %. Range over the speed levels, Exp1Good: 100.1–105.4 → 94.7–97.1 %. Single
    levels stay off (Exp2Good2 at 0.16 / 0.19 m/s: 110 / 114.5 %; Exp3Good3Inverse at 0.11 m/s: 73 %), so those
    are not an area effect.
  - **Viewer**: the merged outline in black over the three sensors' points, the merged and the top-down area
    and what the outline uses in a second title line; the "frame" radios start at the frame the merge pairs and
    the outline follows them; key `o` hides the outline. **Cell** "Three sensors — the merged outline in
    numbers": the summary above and the mass-balance table with both areas for the `ACTIVE` run (10 s).
  - Tests: `tests/test_sensor_merge.py` +6 (19): the merged area of a round bead equals its analytic
    cross-section within 1.5 %, the top-down area is the undercut larger, contact width, a missing side view,
    a lifted bead closed where the sight lines cross, the input profiles untouched, the viewer's outline.
- **Three sensors, step 1: the two side sensors are read, paired and aligned — and can be looked at**
  (new `sensorMerge.py`, `sensorOverlay.py`; `profileLoading.load_side_sensors` + `SensorFrames`;
  `datasetConfig.LEFT_SENSOR_IP` / `RIGHT_SENSOR_IP` + `Experiment.side_ips`;
  `python profileProcessing.py --check-sensors <keys>`; `plottingClass.plot_sensor_clouds`;
  `dataAnalysisSetup.load_sensors`, `SENSOR_VIEW_STEP`; two new cells in `dataAnalysis.py`). The September
  captures hold, besides the centre sensor, two side sensors (about 46° to either side, same laser line) that
  see the flanks of the bead down to the floor. Until now they were not read. This step only brings them into
  the centre sensor's frame and shows them; the one-laser analysis is untouched (no cache written, the centre
  profiles loaded as before) and no merged profile exists yet.
  - **Pairing** (`pair_frames`): the frames of one trigger are found through each sensor's own frame counter
    (`block_id`, +2 per frame). The counter difference between two sensors is one constant over a run (shared by
    100 % of the frames arriving together, in all seven runs). The sensor clocks are not used: the right
    sensor's clock drifts by up to 1.3 s within a run (Exp1Ok, Exp1Weird) and jumps by 12 s in Exp2Good2,
    although `time_synced` is set; arrival times alone fail at every file flush (0.5 % of the frames).
  - **Alignment** (`fit_sensor_transform`): ONE rigid transform per side sensor and run (rotation + two
    shifts) into the run's levelled centre frame — start values from the data (side floor line → angle and
    height; bead caps → sideways shift), then a robust least-squares fit on the floor beside the bead and on
    the bead top over ~400 profile pairs. Not per profile: the mount is rigid, a per-profile shift scatters by
    0.1–0.2 mm (1 mm near ruptures), and 0.1 mm of shift changes the merged area by 0.7 %.
  - **Measured on the seven processed September runs** (`--check-sensors`): frames paired 99.81–100 % (left)
    and 99.38–100 % (right; 1–227 frames lost per run); angle of the side sensors to the centre SENSOR
    +46.81…+46.84° (left) and −46.36…−46.38° (right), i.e. the same over the day within 0.04°; shifts
    +18.96…+19.01 mm / −17.45…−17.83 mm (left) and −19.65…−19.72 mm / −19.77…−19.96 mm (right; sideways /
    height, in each run's levelled frame); after the transform the sensors agree within 0.044–0.085 mm on the
    bead tops and 0.032–0.045 mm on the floor (median of the absolute difference). The left sensor sees a
    cross-section 0.71–0.89 frames before the centre, the right one 0.16–0.41 frames after
    (`estimate_frame_lag`); this is reported, not yet used.
  - **Views**: `plot_sensor_overlay` — a 2D cross-section viewer: centre (red), left (blue) and right (green)
    profile of one trigger in one frame; slider and arrow keys through the run; a strip with the bead height
    over the run and ticks where a side frame is missing (click to jump); a switch to each sensor's own raw
    frame; per side sensor a choice of the frame of the trigger before / after. `plot_sensor_clouds` — the
    three clouds of one run along the belt in the 3D window, a checkbox per sensor (every 3rd profile; built
    in 3 s, 5.6 M points for Exp1Good). `load_sensors()` reads a run's side sensors once (about 40–50 s) and
    caches them.
  - What the side sensors show (read-only study, 2026-12-12): the bead is nearly round and touches the floor
    on only about 57 % of its width; the top-down `widthOuter` reads about 3–4 % (0.66 mm) low, because the
    centre sensor loses the last steep bit of each flank; filament ends hang in the air (the side sensors see
    the floor under the tip); the water/clay 2 runs (Exp4–6) have wide, flat beads with hardly any undercut.
    No stretch of 0.5 s or more with a blocked side sensor in the seven main runs; Exp6_2 lost the right sensor
    for 6 s (31–38 s, 7 % of its frames), Exp6 for 0.8 s.
  - Tests: `tests/test_sensor_merge.py` (13: a synthetic rig — a round bead on a floor, seen from above and
    from ±46° — for the pairing incl. lost frames and a stalled capture, the fit recovering the mounting, the
    frame lag, the reader, the two views).
- **`regressionCheck.py reprocess <key> ...`: any run's cache as its own baseline, without overwriting it**
  (`reprocess_and_compare`; `profileProcessing.main(key, out_file=…)`). Runs today's pipeline for the named
  run(s) into a temporary file and compares that file with the run's existing cache, dataset by dataset and
  attribute by attribute; nothing in the data folder is written. So far only May Exp1 had a baseline; this
  covers the September runs (three-sensor capture, 13-column PLC log) too. First run, before the three-sensor
  work touched any code: Exp1Good IDENTICAL, May Exp1 IDENTICAL.
- **3D preprocessing cell: every run of `ACTIVE_RUNS`, switched with "run" buttons**
  (`profile3Dplotting.plottingClass.plot_preprocessing`, `add_layer_toggles(..., other_runs=…)`,
  `_show_layer_run`; `dataAnalysisSetup.iter_runs_with_raw`, `PREPROCESSING_RUNS_STEP`). Until now the cell
  showed the single `ACTIVE` run. Every run's layers are prebuilt and one run is shown; the run buttons of the
  heat map (now reusable: `_add_run_selector(base_y=…, on_select=…)`) switch at once and keep the layer ticks
  and the camera. The view is built run by run, with one run's points in memory at a time.
  - Memory: the view holds the raw cloud, the floor and the filament per run — measured about 0.8 GB per
    24 000 profiles in full, about 10 GB for the eight runs, more than this machine (16.9 GB) can spare. So with
    several runs each run is thinned to every 4th profile (`PREPROCESSING_RUNS_STEP`; a kept profile keeps all
    its points, and the belt travel between kept profiles stays right): the eight runs build in about 50 s and
    take about 1.6 GB (38 M points). One run alone (`ACTIVE_RUNS` empty) is drawn in full, as before.
  - The separate one-colour "processed" layer is gone (user decision): floor + filament are the processed
    cloud. The layer list moved from the cell into `_preprocessing_layers`.
  - Tests: `tests/test_preprocessing_runs.py` (which layers are visible, switching the run; no window needed).
- **Stepwise plot: `massBalanceTotal` — the mass balance per run and speed level, all belt added up**
  (`featurePlcTrends.py`: `MASS_BALANCE_TOTAL`, `LEVEL_TOTAL_FEATURES`, `_level_totals`;
  `profileProcessingAlgorithms.run_level_profiles`, which `mass_balance_table` now uses too — its output is
  unchanged). One value per run and level of the x channel: all the filament volume of the run's belt on that
  level (printing profiles between its first and last filament) over all the volume pumped meanwhile; a level
  needs 0.5 m of belt (`BALANCE_MIN_LEVEL_BELT_M`). Drawn like the piece features (from one value on, a thin
  line at 100 %, no zone choice), counted as "runs" in the strip. On the belt speed it is exactly the per-level
  number of the mass-balance table (checked: no difference on the eight runs).
  - Against the per-piece `massBalance` (median of the ~1 m pieces), per material and level, seven September
    runs + May Exp1: within 2 points at 25 of 33 levels, above 5 points at 5, largest 11.9. Where they differ:
    (a) May Exp1 at 0.06 / 0.10 / 0.14 m/s (-8 / -5 / -12 points) — the three levels with a long gap; the total
    counts the gap, the median of the pieces leaves that piece aside; (b) VMA 0.5 % at 0.16 / 0.19 m/s (+9
    points) — its two runs disagree (Exp2Good1 104 / 106 %, Exp2Good2 121 / 126 %): the total weighs every run
    equally, the pieces every metre of belt; (c) each run's last level, where the total includes the run-out.
  - Open: Exp2Good2 reads 121 % at 0.16 m/s and 126 % at 0.19 m/s (whole run 112 %, the other September runs
    104–107 %) — not looked into.
  - Tests: two new in `tests/test_mass_balance.py`. Regression check: only the `massBalanceTotal` entries are
    new; baseline re-saved. All existing per-piece numbers, the table and the rupturing start values unchanged.
- **Mass balance: the filament volume the sensor finds against the volume the pumps delivered**
  (`profileProcessingAlgorithms.py`: `deposited_volumes`, `pumped_volumes`, `mass_balance`,
  `mass_balance_table`, `mass_balance_lines`, `BALANCE_AREA_FIELD(S)`; `profileData.pumpFlow`; computed from the
  cache, no stored field, no reprocess). 100 % = the balance closes. It is a volume balance; it equals a mass
  balance while the density does not change between pump and belt. Per profile: the volume on the belt =
  cross-section x belt advance (0 in a gap), the pumped volume = pump flow at deposition x the time the belt
  took for that advance. The area measure is a parameter, so a later three-sensor area is checked by naming its
  field. `extrusionSpeed` now builds on the new `pumpFlow` property (identical values).
  - Three outputs: `massBalance` [%] as a fourth per-piece feature of the stepwise plot (median of the ~1 m
    pieces, a thin line at 100 %); a table per run and speed level (`mass_balance_lines`: belt, pumped L,
    measured L and balance per area measure, whole run, range over the speed levels); and
    `featureComparison.plot_mass_balance` — cumulative pumped and measured volume over the deposition time and
    their difference, one run at a time. New workbench cell: prints the table, draws the plot.
  - Measured (pump flow 1.03 L/min in every run; seven September runs + May Exp1), median of the pieces per
    level: VMA 0 % 100 % at 0.07 m/s, 104–110 % above; VMA 0.5 % 100 %, 103–117 %; VMA 1 % 101 %, 105–111 %;
    May Exp1 84 / 82 / 86 / 90 / 91 / 97 / 95 % at 0.02 … 0.16 m/s. Whole runs: September 104–112 %, May Exp1
    86 %. `areaShoelace` and `areaSimpson` agree within 0.3 %. The pump flow is "theoretically calibrated, not
    fully trusted" (user), so the first thing to read is whether the balance is the same at every speed.
  - Why it is not 100 % — checked on the stored points: the field is ±33.7 mm at the floor in May and
    September, points every 0.1 mm, none missing inside the bead (the widest, 29.7 mm at May 0.02 m/s, lies
    inside). The visible outline ends at 60–67 % of the bead height on both sides, in every run; below it the
    area fills a straight column to the floor, so the hidden undercut counts as material (up to about 11 % too
    much for an elliptical bead). Beside the bead a strip of floor has no points (shadow of the diverging view:
    0.5–0.9 mm, 1.3–2.1 mm for the biggest May bead); what the view misses there is under 1 % of the area. So a
    top-down view over-counts and cannot explain May's deficit: beads of the same size read 90 % in May
    (0.08 m/s) and 100 % in September (0.07 m/s). May Exp1's deficit has two parts: three long gaps (7–11 s
    each, 424 of the 958 mL missing — without them 91.5 %), and a steady deficit, largest at 0.02–0.04 m/s
    (16 %); the pump delivering less than logged is the likely cause, the belt speed could not be tested.
    Both campaigns rise by about 10 % from the lowest to the highest speed.
  - Checks: `extrusionSpeed`, `drawRatio`, `sliceVolume`, all 828 per-piece numbers and the rupturing start
    values of the eight runs unchanged; `deposited_volumes` equals `sliceVolume`. Regression check: only the
    17 `massBalance` entries are new, baseline re-saved. Tests: `tests/test_mass_balance.py` (8); `_cut_pieces`
    now takes its per-profile arrays as one `BeltArrays` tuple and `_piece_values` replaces `_piece_totals`.
- **Stepwise plot: `filamentShare` — how much of the belt is covered by filament, in %**
  (`featurePlcTrends.py`: `FILAMENT_SHARE`, `PIECE_FEATURES` = the break features + it; `FEATURE_DISPLAY`,
  `SELECTOR_CATEGORIES`, `PLC_FEATURES`; computed from the cache, no stored field, no reprocess). One value per
  ~1 m belt piece, on the same pieces as the break features (each run's last piece left out) and drawn the same
  way: one datapoint per piece, count strip, zone radio ignored. Why: the
  break density does not say how much of the print is missing — it equals filament share / segment length, and
  above the rupturing start more speed makes longer gaps while the segments stay about as long, so it falls
  again (VMA 1 %: 8.1 breaks / m at 0.12 m/s, 5.9 at 0.22). The filament share keeps falling.
  - Measured, pooled % per level (seven September runs + May Exp1): VMA 0 % 100 (0.07 m/s), 98 (0.10), 82
    (0.12), 75 (0.13), 68 (0.16), 58 (0.19), 51 (0.22); VMA 0.5 % 100, 97 (0.10), 97 (0.11), 93 (0.12), 76
    (0.13), 66 (0.16), 61 (0.19), 47 (0.22); VMA 1 % 100, 96 (0.10), 81 (0.11), 81 (0.12), 73 (0.13), 60 (0.16),
    53 (0.19), 46 (0.22); May Exp1 100 (0.02, 0.04), 78 (0.06), 80 (0.08), 60 (0.10), 42 (0.14), 43 (0.16).
    Spearman r against the belt speed: -0.83 to -0.97 per material.
  - Code: `_cut_pieces` and `_piece_totals` take the filament flag and also return the filament belt.
    Every existing number is unchanged (368 recorded entries of eight runs, all
    rupturing start speeds); the regression check gained only the `filamentShare` entries, baseline re-saved.
    Tests: `test_break_features` (the share of a piece), `test_compare_groups` (per run, per material).
- **Stepwise plot: the rupturing start speed — the speed from which on the filament ruptures regularly**
  (`featurePlcTrends.py`: `rupturing_start_speed`, `RUPTURING_START_SHARE`, `RUPTURING_START_CHANNELS`,
  `FeaturePlcPlot.rupturing_start_speeds()`; computed from the cache, no stored field, no reprocess). Occasional
  ruptures happen below it too. Rule: per level of the x channel, the share of the belt (all belt pieces of
  the stepwise plot) that lies in a breaking zone, i.e. outside `isContinuousZone`; the rupturing start lies where
  that share reaches 50 %, on the straight line between the highest level still below 50 % and the next level
  above it. So every level above it is breaking. The levels only bracket it: nothing was measured between them,
  and the value inside the interval is a convention. Defined on the belt speed and the draw ratio; follows the
  "compare by" radio (per material = its runs pooled, or per run); ignores the zone radio.
  - Drawn for every feature: a dashed line, the interval between the two levels shaded, the value in the legend.
    Compare view: one line per group in its colour, nothing written (overlay), or line + shaded interval +
    value along the line in each group's panel (panels). Each value is also logged.
  - Measured (belt speed; all ten runs): W/C 1.375 VMA 0 % 0.110 m/s (between 0.10 and 0.12), VMA 0.5 %
    0.116 (0.11–0.12), VMA 1 % 0.105 (0.10–0.11). Per run: Exp1Good 0.115 (0.10–0.13), Exp1Ok 0.110 (0.10–0.12),
    Exp2Good1 0.115 (0.10–0.13), Exp2Good2 0.116 (0.11–0.12), Exp3Good1 0.105, Exp3Good2 0.105, Exp3Good3Inverse
    0.104 (all 0.10–0.11; stepping the speed down gives the same value as stepping it up), May Exp1 0.063
    (0.06–0.08). May Exp2 / Exp3 have one speed, so none; pooled with May Exp1 as one material they pull its
    value to 0.069, but both are set aside in the registry (water added during the run). As a draw ratio:
    about 1.9–2.1 for the September materials, 1.16 for May Exp1 (extrusion speed 0.0546 m/s in all of them).
  - What the data show (read-only study, 2026-12-08): two states. September runs: below it 0–2 breaks / m at
    irregular distances; above it 7–9 breaks / m at an almost constant 110–170 mm spacing; the switch happens
    within one speed step, and only the levels right at it are mixed (Exp2Good2 0.12 m/s: first metre 4 breaks,
    second 8).
  - Rejected: break density reaching half of its highest level value (same numbers within 0.001 m/s per
    material, but rests on small break counts and adds a second definition of "regular"); a fixed threshold in
    breaks / m (May levels off at 4.6 / m, the September materials at 8–9 / m); filament share below 95 % (the
    levels just below already sit at 96–98 %); a critical cross-section (segments start to rupture at about
    200 mm², continuous filament runs at 161–187 mm²); belt speed × filament share (nearly constant above the
    rupturing start, 0.094–0.115 m/s, because more speed makes longer gaps and not thinner filament — but it reads
    slightly low, since the pieces are thicker than the stretched filament).
  - Regression check: `stepwise/<channel>/rupturingStartSpeed` added to the plot numbers (May Exp1: 0.0634,
    0.06, 0.08 on the belt speed; 1.161, 1.1, 1.46 on the draw ratio); everything else IDENTICAL; baseline
    re-saved. Tests: `tests/test_rupturing_start_speed.py` (8).
- **New per-profile flag `isContinuousZone`: continuous filament (occasional ruptures included) vs breaking
  zones** (`profileProcessingAlgorithms.classify_continuous_zones`, run in `profileProcessing.main` after
  `classify_long_segments`; stored in the cache — all ten processed runs reprocessed). A profile is in a
  continuous zone when some 1 m window of belt travel containing it is ≥ 95 % filament and holds ≤ 2 breaks
  (`CONTINUOUS_ZONE_WINDOW_MM`, `_MIN_FILL`, `_MAX_BREAKS`). "Some window containing it" keeps the stretch right
  before a breaking zone continuous. Chosen from a try-out of eight candidate rules on the eight runs (segment
  > 600 mm, fill windows of 1 / 2 m at 90 / 95 %, break counts, joining across short gaps): continuous regime
  77–100 % flagged (today's > 600 mm rule: 71–100 %), rupture regime 0–3 %, transition speeds partly (Exp2Good2
  0.12 m/s: 20 %, Exp3Good1 0.11: 14 %, May 0.06: 60 %). Joining across short gaps was rejected (the gaps in
  breaking zones are short too), 2 m windows too (the speed plateaus are short). `isContinuousFilament` (now
  `isLongSegment`) is unchanged (it still decides which segments the shape analysis skips). Heat map: `contZone` button in the
  `segFlags` sub-panel. How to show it per speed (plot shading, a rate) is still open.
- **Stepwise plot: break features — how often the filament breaks, per speed level** (`featurePlcTrends.py`,
  `BREAK_FEATURES`, `_break_starts` / `_cut_pieces`; computed from the cache, no reprocess). Each run's stretch
  on one level is cut into equal belt pieces of about 1 m (`BREAK_PIECE_M`); one value per piece:
  `breakDensity` (breaks / m of belt) and `breakFrequency` (breaks / s at the deposition speed, probably
  temporary). A third one, `breakSpacing` (mm of belt per break), was tried and dropped: it is
  1000 / `breakDensity` per piece, and a piece without a break has no spacing, so it left out exactly the most
  continuous pieces. A break = a gap with filament on both sides, as in
  `isContinuousZone` and the rates plot's pooled `breakRate`; only the belt between each run's first and last
  filament counts (`filament_span`: when the print stops before the pump is logged off — Exp2Good1 / Exp3Good1
  end with ~1 m of empty belt at 0.22 m/s — that is no print, not "no breaks"). Chosen from a try-out of five
  ways (one value per run, ~1 m / ~0.5 m pieces, a sliding 1 m window per profile, 1 / (segment + gap)): the
  1 m pieces give boxes at almost every level and average to the pooled rate; 0.5 m pieces add no information
  but quantise the values in steps of 2/m and multiply the outliers (Sept 0.22: 16 vs 2); 1 / (segment + gap)
  was 4× too high at 0.10 m/s (a continuous stretch forms no such piece). Breaking is very regular (break counts
  per 1 m piece vary 0.29× as much as random), so one piece is good to ~±1.4/m and a pooled level to ~±0.5/m;
  the main uncertainty is between runs. W/C 1.375 (8 runs incl. Exp3Good3Inverse): ~1/m at 0.10 m/s; rupture
  starts at 0.11 (VMA 1 %: 6.8/m) or 0.12–0.13 (VMA 0 / 0.5 %), peaks at 8–9/m at 0.12–0.13 and falls to
  5.3–6.4/m at 0.22 (VMA 1 % lowest) — the gaps grow with speed (19 → 81 mm) while the segments stay 75–90 mm,
  so breaks per second still rise (~1.0 → 1.2–1.6/s). May W/C 1.3: 3–5/m from 0.06 m/s. Other plot numbers
  unchanged (baseline: only new break entries).
- **Stepwise feature-vs-PLC plot: a count strip under the plot shows how many segments each speed level
  rests on** (`featurePlcTrends.py`, `_level_counts` / `_draw_count_strip`). Same speed axis (zoom-linked),
  log count scale so a level resting on one segment stays visible next to one resting on 80. It counts exactly
  what is drawn: for a segment/gap feature the per-run datapoints (≤ 500 mm, on one level; a light bar = fewer
  than 4, so no box), for a per-profile feature the segments its profiles come from — e.g. Exp1Good's widthFlank
  box at 0.07 m/s rests on 1 segment (the continuous filament), at 0.10 on 3, at 0.13–0.22 on 31–39. Several
  features or compare groups get one bar each per level, in their colours. The "panels" layout has no strip;
  its panels write `n=` for per-profile features now too. The single view's `n=` text moved into the strip.
  Plot numbers unchanged (baseline IDENTICAL).
- **Heat map: discrete features show which colour is which value** (`profile3Dplotting.py`,
  `_discrete_ticks` / `_set_bar_ticks`). The colour bar labels the exact values instead of numeric ticks:
  0/1 flags read "no" / "yes", the phase code "head" / "body" / "rupture", the belt speeds their plateau levels
  in the run shown (e.g. 0.07 … 0.22 m/s; the ramps in between stay unlabelled), and the on/off or constant
  channels (pumps, mixing speed, belt height) the values that occur. Linear scale mode only; nothing changes
  for the other features or modes (screenshots of eight such views pixel-identical to before).

### Changed
- **Three sensors: the side sensors are kept in the three-sensor cache; in 3D they are layers of the
  preprocessing view, loaded with a button; the cell "Three sensors, 3D" is gone** (2026-12-14;
  `profileLoading.save_side_frames` / `load_side_frames`, `SensorFrames.window`; `sensorMerge.save_sides` /
  `load_sides`; `profileProcessing.main`; `dataAnalysisSetup.load_sensors`, `sensor_view_loader`,
  `_raw_profiles`; `plottingClass.plot_preprocessing(sensor_views=)`; `plot_sensor_clouds` removed).
  - **Why**: the raw capture stores one group per profile (about 72 000 per run), so reading the two side
    sensors from it takes about 45 s although they are only about 170 MB of points.
  - **Cache**: processing a twin (which reads the side sensors anyway) now also writes them into the twin's
    cache, in a group `/sides`: each side sensor's frames in its own raw frame, with its pairing, transform
    and frame lag, for the profiles the cache holds. `load_profiles` does not read that group, so loading a
    cache is as fast as before; `sensorMerge.load_sides` rebuilds the paired and aligned side sensors from it,
    exactly as they were for the twin's merge. An additive change of the layout: a twin processed earlier
    simply has no `/sides`, and everything then falls back to the raw capture.
  - **2D viewer**: `load_sensors()` takes the side sensors from the three-sensor cache when it holds them. The
    viewer then shows the twin's own alignment and frames — before, it fitted them again on the profiles
    inside the PLC log, which on a smooth bead could give another frame than the twin used (Exp4's right
    sensor).
  - **3D**: the preprocessing cell has a button "load sensor views" at the top of its layer column. Pressed,
    it loads everything each sensor sees for the run shown — per run, nothing is read before — and the ticks
    "centre sensor" (red) / "left sensor" (blue) / "right sensor" (green) take its place, all ticked; they
    toggle like every layer. For a twin the centre sensor's view comes from the run's one-laser cache — it
    brings back the centre points the merge replaced on the flanks; for a one-laser run the cloud already is
    the centre sensor's view, so "centre sensor" only recolours it. A run in full gets every 3rd profile of
    the sensor clouds (memory); a run without side sensors gets a note instead. While a sensor's layer is
    shown, the run's own points of that sensor take the sensor's colour (the same points in two colours would
    flicker). The separate cell with the three clouds and `plottingClass.plot_sensor_clouds` are removed; "by
    sensor" stays as it is.
  - **"raw" of a twin** (a fix): the "raw" layer of a three-sensor twin showed the MERGED cloud moved back to
    before the levelling — points no sensor recorded as such. It now shows what the centre sensor recorded,
    as for a one-laser run (`dataAnalysisSetup._raw_profiles`: taken from the run's one-laser cache; without
    one, the old behaviour with a line saying so). Exp1Good twin in full: 7 828 288 points before, 6 425 683
    now — the same as its one-laser run's "raw".
  - **Sensor views on real data** (off-screen, through the reprocessed caches): the button loads a run in
    2.3 s (one-laser run in full), 5.3 s (twin in full; the centre view reads the one-laser cache) and 4–6 s
    per twin with six twins together (11 s for Exp2Good1); a run's sensor views add about 0.4–0.9 GB. Six
    twins together: built in 49 s (35 s before the "raw" fix, which reads each one-laser cache), 1.8 GB, and
    4.0 GB with the sensor views of all six loaded. Simulated mouse clicks on the button, the three ticks,
    "by sensor" and the run buttons all act as they should, also across run switches.
  - **Checked on real data without writing in the data folder**: Exp6_2_3L processed into a temporary file
    (124 s) is identical to its existing cache in every dataset and attribute, plus the new `/sides` tables;
    77 → 94 MB. `load_sides`: 0.2 s. Every merged point a twin profile took from a side sensor is found again
    in that sensor's cached frame of the paired trigger (291 profiles checked, distance 0), and a merge of the
    one-laser profiles with the sensors from the cache gives all 14 727 outlines of the twin again, point for
    point. With that file standing in for the twin's cache: `load_sensors` 1.5 s (45 s from the raw capture);
    the button loads a run's side views in 1.2–1.4 s (one run in full, a one-laser run, three runs together
    incl. May Exp1, which gets the note), the camera stays. With an existing twin cache (no `/sides`):
    45 s per run from the raw capture, with a line in the cell's output saying how to make it fast.
    `regressionCheck.py reprocess Exp1Good` and `compare`: IDENTICAL.
  - **The ten twins processed again** (2026-12-14, on the user's word), each into a temporary file first and
    put in place only after it compared identical to the previous cache in every dataset and attribute (the
    new `/sides` tables aside): all ten identical. Cache sizes: Exp6_2 77 → 94 MB, Exp4 98 → 121, Exp5 109 →
    136, Exp1Ok 128 → 153, Exp1Good 145 → 175, Exp2Good2 137 → 164, Exp3Good1 150 → 180, Exp3Good2 193 → 230,
    Exp3Good3Inverse 215 → 256, Exp2Good1 198 → 248 MB (+17 … +50 MB); the side sensors load back in
    0.2–0.6 s. Through the new caches: `load_sensors()` for Exp1Good 2.4 s.
  - Tests: the cache round trip of the side sensors (incl. a sub-range of rows, a dropped frame, the neighbour
    frames, and the merge from the cache), the load button and its three ticks (a twin, a one-laser run, per
    run, a run without side sensors, a failed load), several layers recolouring the same points, when the
    button is offered, "raw" of a twin. 141 pass.
- **Three sensors: the run's numbers moved into the 2D viewer; the cell "the merged outline in numbers" is
  gone** (2026-12-14; `sensorOverlay`: button "run numbers", key `i`). The first press merges the whole run in
  memory (`merge_profiles`, about 10 s: Exp1Good 10.6 s, Exp4 12.1 s) and lays the numbers over the strip, so
  the cross-section stays free: per side sensor the share of triggers with a frame, the frame the merge pairs,
  and how far it sits off the centre sensor; then the lines of `merge_summary_lines` — side views used, lifted
  beads, merged area and width against top-down, floor contact, mismatch. A second press hides them. Removed
  with the cell: the re-exports `merge_profiles` / `merge_summary_lines` from `dataAnalysisSetup`. Not taken
  over: the mass-balance table with both areas — the mass-balance cell prints it for a twin. +1 test (133).
- **`profileRegistration.py` moved to `old/`** (2026-12-12, on the user's word; `git mv`, so its history
  stays). The legacy per-profile alignment / joining code is superseded by `sensorMerge.py`; nothing imports
  it. It is not fixed (it still reads the `.y` field `profileData` no longer has) — the TODO item about that
  is closed. The docs name it at its new place.
- **Piece features (break density, break frequency, filament share): the pooled ◆ is gone, and a level is drawn
  from one belt piece on** (`featurePlcTrends.py`; user decision 2026-12-09).
  - Removed: the pooled value of a level (all breaks / all belt, drawn as a ◆) with `_break_pooled`,
    `_draw_pooled`, `_pooled_label` and its legend entry; the regression check no longer stores `... pooled`
    entries. A level's value is the median (or mean) of its ~1 m pieces only. Why: now and then the filament
    has a chance gap (sensor, a briefly clogged nozzle) or an unusually long unbroken stretch; that moves a
    pooled value but not the median of the pieces.
  - A level of a piece feature now gets its box / line point from ONE piece on (`MIN_PIECES_FOR_BOX`,
    `_min_for_box`); segment and gap features keep four (`MIN_RUNS_FOR_BOX`). The four-piece rule had only been
    inherited from the segment features: a piece already sums up about a metre of belt. Without this the levels
    that had only a ◆ would have shown nothing: VMA 0 % 0.07 / 0.12 / 0.20 m/s, VMA 0.5 % 0.07 / 0.11 / 0.12 /
    0.22, VMA 1 % 0.07, May Exp1 0.02 / 0.04 / 0.06 — among them the levels right at the rupturing start. Limit:
    the median filters out an unusual piece only from three pieces on; the count strip shows the number of
    pieces, light = fewer than four.
  - Violin shape: a level with a single value is drawn as a box (a line) and the other levels as violins;
    before, one such level turned every level into a box. Same picture as before wherever every level has two
    or more values.
  - Checked on the seven September runs + May Exp1: all 828 recorded per-piece numbers and rupturing start
    values unchanged; which levels the segment / gap features draw unchanged. Regression check (May Exp1): only
    the 51 `... pooled` entries dropped out, baseline re-saved. Tests: the pooled-value tests rewritten on the
    per-piece values, one new (one piece is drawn, segments need four).
- **Break features: the piece that ends at a run's last filament is left out** (`featurePlcTrends.py`:
  `_break_pieces` now returns the `_belt_pieces` without it; boxes, pooled ◆ and the count strip follow). Why:
  that piece's belt ends exactly at a filament end, so it holds one segment more than gaps. Measured inside the
  seven September runs, a 1 m window ending at a filament end holds 0.4–0.6 break fewer than the level's
  average (a window starting at a filament start: about 0.1 fewer — left as it is). Three of eight runs also end
  with a run-out: a 200–240 mm gap followed by a 25–41 mm stub (Exp1Good, Exp2Good1, Exp2Good2). Together the
  last piece read 0.5–1.6 breaks / m below the other pieces of its level (five runs where it can be compared).
  - Effect, only at each run's last speed level; pooled breaks / m, before -> after: Exp1Good 0.22 m/s 6.40 ->
    6.66, Exp1Ok 0.16 8.26 -> 8.71, Exp2Good2 0.22 6.02 -> 6.42, Exp3Good2 0.22 5.67 -> 5.77, May Exp1 0.16
    4.57 -> 4.76, May Exp2 0.06 0.84 -> 0.84, May Exp3 0.06 1.50 -> 0.70 (its last piece held 13 breaks).
    Exp3Good1 has no value at 0.22 m/s any more (its only piece there, 1.3 m, was the last). Exp2Good1 and
    Exp3Good3Inverse lose none: their last filament lies on a stretch under 0.5 m, which gives no piece anyway.
  - The rupturing start speed keeps all belt pieces (a share of belt has no counting effect); all its values
    are unchanged. Regression check (May Exp1): only the break features at the last level changed (0.16 m/s:
    5 -> 4 pieces, pooled 4.57 -> 4.76; on the one-level channels 32 -> 31 pieces); baseline re-saved. Tests:
    two adapted (`test_compare_groups`, `test_pooling`: their breaks now lie outside the last piece), two new.
- **Sort-out code 5 is now "erratic width", checked over the whole segment** (`segmentShape._erratic_width`,
  `ERRATIC_WIDTH_PEAK` = 1.5, `ERRATIC_WIDTH_HOLE` = 0.5, `ERRATIC_WIDTH_NORMAL` = 0.8; all ten runs reprocessed).
  It replaces "high width change" (width range over the body > 40 %, `WIDTH_CHANGE_MAX_FRAC` removed), which was
  meant for segments the laser measured badly but caught beads still spreading at their start. A whole-segment
  variance cannot separate: every segment's width runs from thin (start) through the plateau to thin (cliff), a
  typical one spans 77 % of its median. The new check looks for what a normal segment never does — the
  3 mm-smoothed width rising above 1.5× its median anywhere (98 % of the 1,028 analysed segments stay below
  1.35×), or dipping below 0.5× between two stretches of normal width (a hole; the start ramp and the cliff are
  normal on one side only). Robust: any limit from 1.4–1.6× / 0.4–0.5× flags the same 18–20 segments. Effect:
  8 kept segments are sorted out (5 MayExp1, 2 Exp3Good2, 1 MayExp3 — all with a 1.6–2.5× wide first 5–15 mm
  that ends in an abrupt step: the laser spanning a second object next to the new strand); 2 already sorted out
  ones get code 5 instead of 4 / 6; MayExp2's wavy 290 mm segment (real variation in the water-addition run) is
  no longer caught and now shows its next reason, "thick end". Heat-map label "erratic width". Verified after the
  reprocess: every stored value of the ten runs equals the snapshot before it except the shape fields, which
  equal the dry run exactly; regression baseline re-saved (May Exp1: 104 → 99 kept segments, 1 at 0.10 m/s and 4
  at 0.14 m/s).
- **Heat map: "sortout" (`segmentShapeStatus`) and "phase" (`segmentSection`) colour only the filament points**,
  like the other segment features (`profile3Dplotting._ALL_POINT_FEATURES`). Coloured over all points, a segment's
  floor took its colour and blended into the floor-only profiles before it, so a segment's start could not be
  seen. Display only.
- **Segment phasing reworked** (`segmentShape.py`; all ten runs reprocessed).
  - *The body starts where the cross-section has settled*: the later of where the area settles into ±15 % of its
    level (as before) and where the outer width settles into ±10 % of its own level (`SEGMENT_BODY_WIDTH_BAND`),
    each for 3 mm. Width is the steadier signal (IQR 5 % of its median in the middle of a segment, area 10 %), so a
    bead still spreading at its start stays out of the body; requiring the area too keeps May's ~50 % taller start
    out of it (the head-bulge skip stays, renamed `HEAD_BULGE_FRAC`).
  - *Along-belt windows in mm*: the median smoothing is 3 mm of belt (`SEGMENT_SHAPE_SMOOTH_MM`, at least 3
    profiles) instead of 7 profiles (2.5–9 mm depending on belt speed and scan rate; 3 mm = the 7 profiles at May
    0.10 m/s, where it was tuned); the rupture check's end window 3 mm instead of 1.5 mm (it held 2 profiles at
    ≥ 0.13 m/s); the bead-delay check's filter 0.18 s of scanning (`plcData.ALIGN_SMOOTH_S`) instead of 31
    profiles — still 31 in September, 41 in May. The across-track point counts stay (same sensor geometry in both
    campaigns: 566 points, 0.111 / 0.120 mm).
  - *Sort-out code 6 renamed "thick end / paper slip"* (`_STATUS_THICK_END`, heat-map label `thickEndPaperSlip`):
    the segment ended at ≥ 40 % of its body level instead of thinning into a rupture — 7 of 1,016 analysed
    segments, 5 followed by unusually long gaps; probably the paper slipping on the belt.
  - *Effect* (dry run = reprocess, ten runs): 33 segments sorted out as "high width change" are now kept — 32 of
    them in the VMA 1 % runs, whose "width change" was the spreading start; 1 kept segment becomes "high width
    change", 1 "thick end"; plus the 16 zone changes of code 2 (below). Kept in both: September area thinning
    −0.073 → −0.100 %/mm (median), width thinning −0.130 → −0.155, width steadiness −0.39 → −0.54 — the excluded
    spreading start had diluted the taper; this comes from the body start, not the smoothing. May barely moves
    (area thinning −0.177 → −0.187). Rupture features change in 5 % (May) / 14 % (Sept) of the segments, medians
    by ≤ 0.2 mm / 1.3 mm². No September segment is sorted out as "high width change" any more (VMA 1 % runs
    before: 3 / 10 / 20). Verified after the reprocess: every stored value of all ten runs equals the snapshot
    taken before, except the shape fields, which equal the dry run exactly, and the removed columns;
    `--check-alignment` unchanged (the bead-delay filter is still 31 profiles in September); regression baseline
    re-saved (May Exp1: 107 → 104 kept segments — the two pieces in continuous zones and one now "high width").
- **One definition of "continuous filament": the continuous zone replaces the 600 mm and 500 mm length rules.**
  - *Shape analysis* (`segmentShape.measure_segment_shape`): sort-out code 2 now means "the segment lies mostly
    (≥ 50 %, `CONTINUOUS_RUN_ZONE_SHARE`) in a continuous zone" instead of "longer than 600 mm"
    (`MAX_SEGMENT_LENGTH_MM` removed). A segment longer than the zone's 1 m window always lies in a zone, so no
    length limit remains; on the ten runs every segment over 600 mm lies in a continuous zone. Dry run on the
    caches: exactly 16 segments change to code 2 (12 kept, 3 high width change, 1 didn't rupture), nothing else.
    **Needs a reprocess** — done for all ten runs together with the segment-phasing change (above).
  - *2D plots* (`featurePlcTrends`, `featureProportion`): one shared selection,
    `profileProcessingAlgorithms.analysis_runs`. Per segment: the kept segments only, for every segment value —
    `segmentLength` and `segmentVolume` too (before, every segment ≤ 500 mm counted, sorted out or not). Per gap:
    the gaps between two pieces of filament (`filament_span`), no length limit (before: ≤ 500 mm). Both
    `MAX_RUN_LENGTH_MM` constants and `plot_feature_proportion(max_run_length_mm=)` are gone. May Exp1
    (`regressionCheck`): 118 → 107 segments (the 11 sorted-out ones), median segment length within 0.3 mm except
    at 0.06 m/s (5 → 3 segments); `defectLength` gains two real ~1 m gaps (belt moving, pump on, no filament) at
    0.10 / 0.14 m/s — means 67.6 → 87.8 mm and 109 → 157 mm, medians unchanged — and loses one run-end gap at
    0.16. Per-profile features, shape features and break features unchanged. Baseline re-saved.
  - *Zone radio* (all / continuous / breaking, `ZONE_CHOICES`) in the stepwise, continuous and proportionality
    plots: per-profile values by each profile's `isContinuousZone`, segments / gaps by where most of their profiles
    lie. The break features ignore it (the zones are defined by the breaks).
- **`isContinuousZone` stops at the first break of a breaking zone** (`_trim_zone_edges`, "dense ahead"
  edge correction; `CONTINUOUS_ZONE_DENSE_MM` = 500, `CONTINUOUS_ZONE_DENSE_BREAKS` = 2). The window's 5 % gap
  allowance had let every zone that runs into a breaking zone take in that zone's first break and the piece
  after it (85–144 mm). A zone is now cut back to its last break when ≥ 2 more breaks follow within 0.5 m,
  mirrored at zone starts; breaks inside a zone are never cut. Effect (share of the printed length flagged):
  rupture levels 2–3 % → 0 %, Exp2Good2 0.12 m/s 20 → 12 %, Exp3Good1 0.11 14 → 8 %, Exp2Good2 0.10 77 → 72 %,
  Exp3Good2 0.10 100 → 95 %, Exp3Good3Inverse 0.10 95 → 86 %; May Exp1 unchanged. Chosen over a fixed 0.2 m
  edge trim (also shortens May's zones, whose edges are not breaking-zone entries) and over cutting between
  close breaks (punches holes into continuous zones). All ten runs reprocessed (2026-12-02); checked against a
  snapshot of every stored value taken before: the zone flag changed in exactly the predicted profiles (0–445
  per run), every other field and the point arrays are identical.
- **`isContinuousFilament` is renamed `isLongSegment`** (setter `classify_long_segments`; heat-map button
  `longSeg`; `segmentShapeStatus` code 2 reads "long" instead of "continuous"). The flag means "one segment
  > 600 mm" and read too much like the new `isContinuousZone`. Stored in the cache under the new name (all ten
  runs reprocessed, values identical to the old field); an old cache still loads, the flag is then unset.
- **`breakRate` (rates plot) counts only the belt between each run's first and last filament**
  (`filament_span`, also used by the stepwise break features): the empty belt when a print stops before the
  pump is logged off, and the gap after the last filament, are no print. Baseline: May Exp1 at 0.16 m/s 26 →
  25 breaks, 4.92 → 4.76/m (deposition speed); everything else identical.
- **The 3D preprocessing (debug) cell lays the profiles out on the snake path again** (`dataAnalysis.py`,
  `PATH_LAYOUT = "snake"`; the switch to `"linear"` stays). The heat-map and tuning cells were already snake.
- **`flowVelocity` is no longer offered in any plot** (`plcData.DERIVED_PLC_COLUMNS`,
  `featureProportion.PROPORTION_SUBJECTS`). The pump only ever runs off or at 1.03 L/min, so it is 0 or
  0.0546 m/s and carries no information. It stays a `profileData` property, because
  `conveyorExtrusionVelocityDifference` is computed from it.
- **New rule in CLAUDE.md (§8, §15, §18): a big change is checked against existing data;
  `regressionCheck.py` is kept as the ready-made example.** The rule is the principle — record what
  real, already-processed data gives before the change, compare after every step, show and re-record
  intended changes — and names `regressionCheck.py` (`save` / `compare`) as one way to do it, with its
  coverage spelled out; anything it does not cover gets an equivalent before/after check on real data
  first. The tool was written as a temporary
  aid for the multi-material extension, where it confirmed after each of the eight steps that the
  May Exp1 results had not moved unintentionally. Its limits (one run, three plots) are in TODO.md.
- **Feature-vs-PLC panels: a zoom on one panel now applies to all panels in both directions**
  (`featurePlcTrends.py`; the y-range was already linked, the speed axis was not).
- **Stepwise plot: the break features mark each level's pooled value (◆)** — all breaks of the level's belt
  pieces over all their belt (`breakDensity`) or printing time (`breakFrequency`), `_break_pooled`. Drawn at
  every level with a piece, also where there are too few pieces for a box, so a run with ≤ 3 pieces per level
  (Exp3Good1 in "compare by run") now shows its rate. In the single view as a crimson ◆, in the compare views in
  the group colour, in the multi-feature overlay in the line colour. It takes over the pooled `breakRate` of the
  removed rates plot: on May Exp1 identical at five speeds, one break more / less at 0.14 / 0.16 m/s (a gap at a
  level border counts where it starts, not by its median speed). `regressionCheck` records the pooled values.
- **Draw ratio replaces the conveyor-minus-extrusion velocity difference** (`profileData.drawRatio` = belt speed /
  extrusion speed, dimensionless; the property `flowVelocity` is renamed `extrusionSpeed`). 1 = the belt carries
  the material away as fast as it leaves the nozzle; > 1 = stretched. With the mortar pump at 1.03 L/min the
  extrusion speed is 0.0546 m/s, so 0.02–0.22 m/s give 0.37–4.03 (rupture starts at ~2.0–2.4); in May Exp2 /
  Exp3 the second pump (60–120 mL/min) lowers it to 0.98–1.10 at 0.06 m/s. Empty while the mortar pump is off
  (May Exp2's run-out with only the water pump running would otherwise read ~9). Offered everywhere the
  difference was (heat map, feature-vs-time, continuous, stepwise y, proportionality) and **new as a stepwise
  x channel**: its levels are the belt-speed levels divided by the extrusion speed, rounded to 0.01
  (`channel_levels`, `DRAW_RATIO_DECIMALS`), so ramps stay out as for the belt speed; the heat map labels them on
  the colour bar.
- **Heat map: a run where a feature is constant no longer stretches the colour range shared with other runs**
  (`profile3Dplotting._shared_clim` / `_widen`). A constant run's range used to be widened by +1 before the union
  (so May Exp2's constant 0.06 m/s belt speed at deposition turned the shared range into 0.06–1.06 m/s and every
  other run's speeds into one colour); now it adds just its value, and only a union that is still a single value
  is widened. Was hidden before because the scan-time belt speed of May Exp2 was not constant.
- **PLC channels grouped by what they describe** (`plcData.PLC_GROUPS`: speed / flow / press / head / belt).
  `ALL_PLC_COLUMNS` follows that order in every plot; the heat map gives each group a labelled row (or two).
- **Every PLC channel is now the machine state at deposition** (`plcData.join_plc_to_profiles`; all ten runs
  reprocessed 2026-12-07). The sensor sits 0.5 m of belt downstream of the nozzle, so each channel — belt speed, pumps,
  pressures, torque, mixing speed, belt height — is read when the scanned cross-section left the nozzle and
  stored under its plain name. Before, only the belt speed and the mortar pump had a deposition copy
  (`depositionSpeed`, `depositionPumpFlow`; both removed — `rollerbandSpeed` and `mortarPumpFlow` now hold exactly
  those values), and every other channel was 0.5 m late (25 s at 0.02 m/s, 2.3 s at 0.22 m/s). The one scan-time
  value is the new **`rollerbandSpeedAtScan`**: geometry only (the spacing between profiles), never offered in a
  plot. Audit of every use of the scan-time speed: kept where it is geometry — `profile_advance_distances` (and
  through it lengths, volumes, the 1 m windows, the break pieces, the shape arc-length, the 3D layouts incl. the
  video scripts), "belt moving at the scan" in `printing_mask`, the scan readings of `deposition_levels`;
  changed where it was not — `exportSegmentAreas` grouped the segments by the scan-time speed (the script is now
  removed, see below), `extrusionSpeed` / `drawRatio` / `pipePressureDifference` and the stepwise channels other than
  the belt speed were scan-time (now deposition, their levels judged on the deposition clock). The plots no
  longer offer the speed twice (stepwise x, proportionality subject); `regressionCheck` re-baselined. A profile
  laid down before the log began has no recorded machine state and is no longer kept (see the next entry). Checked on all ten reprocessed caches against a snapshot taken before: every field
  equal except the intended changes — `rollerbandSpeedAtScan` / `rollerbandSpeed` / `mortarPumpFlow` hold exactly
  the old `rollerbandSpeed` / `depositionSpeed` / `depositionPumpFlow`, `depositionTime` unchanged, the other
  channels re-read, the shape features changed in exactly the predicted segments (necking removal: 2 / 5 / 8 in
  May, 0 / 0 / 1 / 3 / 6 / 1 / 0 in September). May Exp1's stepwise numbers on the belt speed equal the old
  `depositionSpeed` numbers for every geometry and break feature; `pipePressureDifference` moves slightly; the
  shape features lose the two segments the neck rule had kept. `regressionCheck` baseline re-saved.
  `--check-alignment` on the ten runs: nine OK; Exp3Good1 CHECK — its belt-stop estimate is unstable (656.0 s on
  the raw data, 664.1 s on the cache; see TODO), while its bead delay (0.49 m) supports the 659 s used.
- **Profiles laid down before the PLC log began are dropped in the join** (`plcData.join_plc_to_profiles`;
  `profileProcessing.main` records the shorter raw span). Nothing recorded the machine state that shaped them,
  so no feature is computed on them — one rule for every run, like the existing trim of profiles scanned
  outside the log. It is the first 0.5 m of belt after the log starts: 0.5 m in eight runs (MayExp1 2,772,
  MayExp2 / MayExp3 1,848, Exp2Good1 1,193, Exp3Good1 1,197, Exp3Good2 1,196, Exp3Good3Inverse 379 profiles),
  0.11 m in Exp1Good (254), none in Exp1Ok / Exp2Good2 (their logs began early enough). They were already out
  of every per-speed statistic (no speed level); what changes is the first segment or gap where the cut falls
  inside it (shorter length / volume — in Exp2Good1 the 4 m continuous filament loses its first 0.5 m) and the
  first 0.5 m of the heat map / time plot. Checked on all ten reprocessed caches, profile by profile against the
  caches before: exactly the expected profiles dropped, and otherwise only the length / volume of the segment or
  gap the cut falls into (and the first profile's slice volume) changed — shape features, flags and zones are
  identical. May Exp1's plot numbers: identical on the belt speed and the draw ratio; 12 break values on the
  constant channels (mixing speed, pumps) move in the fifth decimal (the run's one stretch on them starts 0.5 m
  later, so its pieces are cut slightly differently). `regressionCheck` baseline re-saved. The bead-delay check
  now needs only its old window inside the capture (the belt speed before it is in the log), so the early
  0.07 -> 0.10 m/s steps stay measurable.
- **`python profileProcessing.py --check-alignment <keys>`: both corrections of the join checked against the
  data** — per processed run, the day's clock offset against the run's own belt-stop estimate and the 0.5 m
  nozzle → sensor distance against what its clean speed steps imply (`plcData.estimate_nozzle_distance`: the
  bead keeps its old cross-section until bead laid at the new speed arrives; (arrival − step) × new speed).
  Writes nothing; each line ends in OK or CHECK. A step can be timed only with continuous bead on both sides: in
  September the first sweep step gives 0.47 / 0.48 / 0.49 m (Exp1Good / Exp2Good1 / Exp3Good1) and 0.62 m
  (Exp3Good2, a rupture right at the arrival); the May runs have no such step.

### Removed
- **`segmentHeadOvershoot` and the "head" segment phase removed** (the stored field, `segmentSection` code 3 and
  `PEAK_MARK_HALFWIDTH`, the heat-map "overshoot" button and `startup` row, the stepwise / proportionality
  entries, the "head" layer of the 3D preprocessing cell; the video renderer in `VideoEditing/zoomInsert` draws the
  former head band as "unclassified", in the same green as before). It was the start ramp's peak over the body
  level, read only before the body start: September segments start thin and grow, so it came out negative on 98 %
  of them (Exp1Good) — it measured the ramp, not a bulge. The start ramp stays unclassified.
- **`isLongSegment` removed** (the stored per-profile "segment longer than 600 mm" flag, `classify_long_segments`,
  `MAX_SEGMENT_LENGTH_MM`, the heat-map `longSeg` button). It was identical to `segmentShapeStatus` 2 on every
  profile of the ten runs; its role passes to the continuous zone (see Changed). The heat map's "sortout" view
  labels code 2 "continuous". The loader skips the column the existing caches still hold.
- **`segmentRuptures` removed** (the stored 0/1 "did this segment end in a rupture" field; `segmentShape.py`,
  `profilePointsClass.py`, the heat-map display entry). No plot showed it any more; whether a segment ruptured is
  still visible as `segmentShapeStatus` 6 ("didn't rupture"), and the rupture test itself is unchanged (it still
  decides status 6 and where the rupture features are read). No reprocess needed: the loader skips the column the
  existing caches still hold, and the next reprocess no longer writes it.
- **Necking removed completely** (`segmentShape.py`: the neck detector `_detect_necks` / `_neck_marker` /
  `_run_neck_info` and the `NECK_*` constants; the stored per-profile `segmentNeck` marker; the heat-map `neck`
  button; the rates plot's `neckRate`). It did not work reliably. The last commit containing it is `5adf739`.
  It also ended a segment's body at the first neck, so the shape features change with the next reprocess for
  the segments that had one — counted on the ten runs: 26 of 1,047 shape-analysed segments; September 11 (all
  stay kept, only their thinning values move), May 15 (mostly in the small Exp2 / Exp3 runs). Kept segments
  991 → 988 (the three are now caught by the "high width change" sort-out); the 13 segments kept both ways move
  by a median 0.22 %/mm in area thinning, towards more thinning.
- **The per-speed rates plot (`featureRates.py`, its `dataAnalysis` cell) removed.** Its metrics: `neckRate`
  (gone with necking), `breakRate` (now the pooled ◆ of `breakDensity` in the stepwise plot) and
  `ruptureFraction` (the share of 50–600 mm segments per speed that end thin; dropped — the per-segment gate
  `segmentRuptures` stays). Its tests moved to the stepwise plot: pooling across runs, break pieces only on held
  speeds, levels by the deposition speed, per-run vs per-material counts.
- **`exportSegmentAreas.py` removed.** A one-off export (2026-08, May Exp1 only): each kept segment's
  `areaShoelace` series as CSV, one file per belt speed. Nothing imported it. The CSVs it wrote stay in the
  git-ignored `SegmentAreaCsv/` folder (the ignore entry stays with them); the script is in git history
  (`9f3e7b1`).
- **`isSpeedTransition` removed** (the `profileData` property, its heat-map button `speedTrans`). It only marked
  where the scan-time and the deposition-time belt speed differ; no calculation used it. No stored data changes.

### Added
- **"Compare by: material / run" in the 2D plots — seventh code step of the multi-material extension
  (new `compareGroups.py`; `featureRates.py`, `featurePlcTrends.py`, `featureProportion.py`,
  `featureComparison.py`, `dataAnalysis.py`).** With several runs in `datasetConfig.ACTIVE_RUNS` the
  2D plots no longer pool everything: a "compare by" radio splits the data by **material** (the runs
  of a mix pooled) or by **run**, one colour per group. One run — or one group — draws exactly the
  single-run view.
  - *Groups and colours* — new module `compareGroups.py` (`compare_groups`, `Group`, `COMPARE_BY`): each
    material has a base colour, and in run mode its runs are shades of it, the same in every plot.
  - *Rates* — one bar per group side by side at each speed level, labelled with value and n.
  - *Feature-vs-PLC, stepwise* — a "groups as" radio: lines per group on one axes (central value per
    level + band), or one box/violin panel per group on a shared y-axis.
  - *Feature-vs-PLC, continuous* — the pooled density in grey with one trend line + band per group.
  - *Proportionality* — points coloured by group, one fit and one readout row per group.
  - *Feature-vs-time* — a "run" radio shows one run at a time on its own time axis (time series are
    not pooled); its cell now takes `load_runs()` like the other 2D cells.
  - While several groups are compared, one feature is shown at a time in the feature-vs-PLC plot
    (ticking another replaces it), because colour means the group.
  - *Checked* on six runs (three materials × two runs): per-run counts add up to the per-material
    counts in every plot; May Exp1 identical to the baseline. New `tests/test_compare_groups.py`
    (5 tests); 47 tests in total.

### Added
- **Heat map: several runs, switched with a run radio — sixth code step of the multi-material extension
  (`profile3Dplotting.py`, `dataAnalysisSetup.py`, `dataAnalysis.py`).** With several runs in
  `datasetConfig.ACTIVE_RUNS` the heat-map cell prebuilds every run and shows one at a time; a "run"
  radio at the bottom right (above the scale buttons) switches between them, keeping the feature, the
  scale mode, greyed-out categories and the camera. With one run the heat map looks exactly as before.
  - *Same colours in every run.* Each feature's colour range is the union of the runs' own ranges, so a
    colour means the same value in every run (rank mode ranks within the run shown). Every run is laid
    out from the origin, so the runs lie at the same place; the camera frames the largest one. A second
    title line names the run shown and its material.
  - *Leaner colour storage (needed to hold several runs).* A point no longer carries one array per
    feature and per rank: it carries its profile's row number, and the colours are filled from per-profile
    tables on a switch. One run (Exp1Good): 5 s instead of 13 s to build, about 0.35 GB instead of 1.9 GB;
    May Exp1 builds in 22 s instead of 67 s. Feature switches take practically the same time as before
    (67 → 68 ms on the filament cloud, 156 → 173 ms on the all-points cloud). Verified pixel-identical on Exp1Good and May Exp1 (12 screenshots each across features, scale
    modes, a categorical mask), with identical colour values and ranges; the layer view of the first 3D
    cell is pixel-identical too.
  - *Loading.* `plot_feature_heatmap(runs=…)` takes an iterable of runs; new
    `dataAnalysisSetup.iter_runs()` yields the runs one at a time with their points and keeps nothing, so
    only one run's points are in memory during the build. `plottingClass()` can now be created without
    profiles for a heat-map-only window; `plot()` checks that it got the list the path was built for.
  - *Measured on the seven W/C 1.375 runs at the workbench density.* Built in 50 s; the clouds hold
    2.6 GB (58 M points). Switching to a run already looked at takes ≈ 80 ms on the filament view and
    ≈ 270 ms on the all-points view; the first look at a run takes ≈ 150 ms / 700 ms. Drawing adds about
    0.05 GB per run on the filament view and about 0.3 GB per run looked at with an all-points feature.
  - *Found on the way.* Appending the run to the feature title made every redraw take 1.2 s (VTK refits
    that title's font to its length), hence the separate title line. Unchanged labels and the colour bar
    are no longer re-created on a switch.
  - New `tests/test_heatmap_runs.py` (5 tests); 42 tests in total.

### Added
- **Several runs in one list — fifth code step of the multi-material extension (`profilePointsClass.py`,
  `profileProcessingAlgorithms.py`, `profileLoading.py`, `datasetConfig.py`, `dataAnalysisSetup.py`,
  `dataAnalysis.py`, `featureRates.py`, `featurePlcTrends.py`, `featureProportion.py`).** Runs of the same
  material can now be looked at together in the 2D analysis plots; a single run behaves exactly as before.
  - *Loading.* New `dataAnalysisSetup.load_runs(keys=None, points=False)` returns one or several runs as
    ONE `list[profileData]`, each profile tagged with its run key and material (new `profileData` fields
    `experiment` / `material`, set from the registry at load time and never stored). Which runs: the new
    `datasetConfig.ACTIVE_RUNS` (empty = just the `ACTIVE` run). The stepwise, continuous, rates and
    proportionality cells in `dataAnalysis.py` now start with `processed = load_runs()`; the
    feature-vs-time, heat-map and 3D preprocessing cells keep `load()` (one run).
  - *Values-only load.* New `load_profiles(..., scalars_only=True)` reads a processed cache without its
    point data — all the 2D plots read. The seven W/C 1.375 runs (214,766 profiles) load in 8.5 s and
    about 0.6 GB; with the points it would be roughly 3 GB (Exp1Good alone: 77 MB against 338 MB).
  - *Run boundaries.* New `capture_ids` (numbers the runs in a list from the `experiment` tag).
    `profile_advance_distances` gives no advance across a run change, `_contiguous_runs` takes an
    optional `group` so a segment / gap / neck ends where its run ends, and `channel_levels` finds speed
    levels run by run. The three aggregating plots pass the run boundaries on.
  - *Checked.* Pooling Exp1Ok + Exp1Good: all 492 counts behind the three plots equal the sum of the
    two single runs; a values-only, tagged load gives the plot numbers of the full load; May Exp1 is
    identical to the baseline. New `tests/test_pooling.py` (6 tests); 37 tests in total.
  - *Registry.* `Experiment.use = False` now only marks a run as set aside: `load_runs` warns when such
    a run is loaded together with others.

### Changed
- **The per-speed plots group by the deposition speed and use printing profiles only — fourth code step
  of the multi-material extension, part b (`profileProcessingAlgorithms.py`, `featureRates.py`,
  `featurePlcTrends.py`, `featureProportion.py`, `plcData.py`, `profilePointsClass.py`,
  `profile3Dplotting.py`, `dataAnalysis.py`, `regressionCheck.py`).** A rule change for every run, May
  included; the per-speed numbers change by design and the regression baseline was re-saved.
  - *Grouping.* `featureRates`, the stepwise `featurePlcTrends` and `featureProportion` attribute each
    profile to the belt speed its cross-section was laid down at (`depositionSpeed`) instead of the speed
    while it was scanned. The scan-time speed stays selectable in each plot for comparison: a new
    "belt speed at: deposition / scan" radio in the rates plot (`featureRates.SPEED_BASES`), the
    `rollerbandSpeed` channel in the stepwise plot (`depositionSpeed` is the new first channel) and the
    `rollerbandSpeed` subject in the proportionality plot (default y-term and point colour are now
    `depositionSpeed`). Lengths and profile spacing keep using the scan-time speed.
  - *Printing profiles only* — new `profileProcessingAlgorithms.printing_mask`, replacing the three
    plots' own idle tests: the belt was moving when the profile was scanned **and** the mortar pump was on
    when its cross-section was deposited (`depositionPumpFlow` > `PUMP_OFF_FLOW`). This leaves out the
    run-out tail laid down after pump-off (0–961 profiles per September run, 606–2,507 per May run). It
    also applies to the continuous feature-vs-PLC plot.
  - *Speed levels by the machine's dwell* — new `deposition_levels` and `channel_levels` (the plots' one
    entry point). A deposition-speed level is judged on the belt-speed log itself, as far as the profiles
    know it (their scan readings and deposition readings merged by time), so that neither the time the
    material spends under the sensor nor the part of a plateau that was scanned decides. Needed for
    Exp3Good3Inverse, where only the first 4 s of the closing 11 s plateau at 0.07 m/s reached the sensor.
  - *New stored field `depositionTime`* (when the cross-section left the nozzle, on the `arrivalTime`
    clock), written by `join_plc_to_profiles`. **Needs a reprocess** — done for all ten runs (the three
    May runs and the seven W/C 1.375 September runs); an older cache loads with the field empty. Nothing
    else in the caches changed: the column had first been added to the existing caches in place, and the
    reprocessed files are identical to those in every dataset and attribute.
  - *Heat map / other plots.* `depositionPumpFlow` is offered next to `depositionSpeed` (button
    `depFlow`, colour range shared with `mortarPumpFlow`): 0 marks the run-out tail the statistics leave
    out.
  - *Effect.* 10–19 % of the on-level profiles of a speed-sweep run move to another level. Throughput per
    level (mean area × level speed, % of the pump flow): Exp1Good 102–116 % → 100–105 %, May Exp1
    56–108 % → 77–95 %. May Exp1 at 0.02 m/s: median area 390 → 732 mm² (IQR 349 → 93); Exp3Good3Inverse
    at 0.07 m/s: 193 → 248 mm², matching the other runs. May Exp1 necks move from 0.06 m/s (6 → 2) to
    0.04 m/s (14 → 17) and 0.02 m/s (6 → 7). Grouped by the scan-time speed, May Exp1 gives the previous
    numbers except where the pump-off tail was counted (break rate at 0.16 m/s 4.50 → 4.84 breaks/m). The
    0.01 m/s "level" of May Exp2 / Exp3 (belt crawling at the end, pump off) is gone. See ARCHITECTURE.md
    §4.1 ("Deposition speed").
  - New `tests/test_printing.py` (6 tests); 31 tests in total.

### Added
- **Deposition speed: the belt speed that shaped the scanned cross-section — fourth code step of the
  multi-material extension, part a (`plcData.py`, `profilePointsClass.py`, `profile3Dplotting.py`,
  `profileProcessing.py`, `datasetConfig.py`).** The sensor's laser line is 0.5 m of belt travel downstream
  of the nozzle (`plcData.NOZZLE_TO_SENSOR_DISTANCE_M`, one value for all runs), so a profile shows material
  that left the nozzle earlier, at whatever speed the belt had then.
  - *New stored fields.* `join_plc_to_profiles` now also stores the machine state at deposition:
    `depositionSpeed` (m/s) and `depositionPumpFlow` (mortar pump, L/min). New
    `deposition_sample_indices(plc, scan_times, distance_m)` integrates the logged belt speed to a belt
    position, steps the distance back from the position at scan time and returns the PLC sample in force
    when the belt passed that point — so the delay is 25 s at 0.02 m/s and 2.3 s at 0.22 m/s, and speed
    changes and stops on the way are handled. Both fields stay unset where the log does not reach back
    (the first seconds of a run). `rollerbandSpeed` is untouched: it stays the scan-time speed that gives
    the spacing between profiles. **Needs a reprocess** (done for the three May runs and the seven
    W/C 1.375 September runs); an older cache loads with the new fields empty.
  - *Debug views.* New `profileData.isSpeedTransition` property (scan-time speed ≠ deposition speed: the
    0.5 m after each speed change in which the sensor still sees the previous speed's bead).
    `depositionSpeed` and `isSpeedTransition` are offered by all plots right after `rollerbandSpeed`
    (`plcData.ALL_PLC_COLUMNS`); in the heat map the two speeds share one colour range, so one colour is
    one speed in both views, and `isSpeedTransition` is drawn over all points. The cache records the
    distance used (`nozzle_to_sensor_m` attribute).
  - *September's PLC clock offset settled at 659 s (was briefly 657 s).* How late the bead reacts to a
    speed step gives the nozzle-to-sensor distance an offset implies: with 659 s five steps give
    0.47–0.50 m, matching the measured ~0.5 m; with the handwritten 657 s they give 0.27–0.35 m (the note
    records the PLC clock to the minute only, so 659 s is within what it allows). The belt stops say
    659.0 s too. May's hand-measured 564 s passes the same check (0.50 m and 0.54 m) and stays. See
    ARCHITECTURE.md §4.1 ("PLC clock offset").
  - *What it shows.* 16–21 % of the profiles of a run sit in a speed transition, i.e. were attributed to
    the wrong speed. Mean area × speed per level (mass balance, % of the pump flow) is flatter when
    grouped by deposition speed: Exp1Good 102–116 % → 101–105 %, Exp1Ok 95–111 % → 104–111 %, May Exp1
    56–108 % → 77–95 %; the 3 s running mean of area × speed varies less along a run (CV: Exp1Good
    0.165 → 0.063, Exp1Ok 0.116 → 0.052, May Exp1 0.418 → 0.284).
  - *Not changed yet.* The per-speed plots (`featureRates`, the stepwise `featurePlcTrends`,
    `featureProportion`) still group by the scan-time speed; switching them is the next part. May Exp1's
    existing numbers are identical to the baseline (the cache only gained the two fields).
    New `tests/test_deposition.py` (5 tests).
- **One shared definition of a "speed level" — third code step of the multi-material extension
  (`profileProcessingAlgorithms.py`, `featureRates.py`, `featurePlcTrends.py`, `featureProportion.py`).**
  New pure `plateau_levels(values, times, min_dwell_s=MIN_LEVEL_DWELL_S)`: a stepwise channel's value is
  a level only where it is held for at least 5 s (measured: transients last at most 1.7 s, the shortest
  real plateau 10.6 s); shorter stretches — the 0.01 m/s steps of the ramp-down that ends several
  2026-09-30 runs, momentary blips — are NaN and belong to no level. Plus `profile_times` (the per-profile
  clock, factored out of `profile_advance_distances`) and one `IDLE_SPEED` (it was defined three times).
  `featureRates` and the stepwise `featurePlcTrends` now take every profile's level from it instead of
  rounding the raw speed (to 4 and 6 decimals respectively): transient profiles add to no bar / box, a
  segment or defect touching a transient is dropped in the stepwise view like one spanning two levels,
  and the stepwise Spearman r is computed on the levels. Before, Exp1Good showed 22 "speed levels" in the
  rates plot (a 47 breaks/m bar from a 0.1 s blip among them); now every run shows exactly its logged
  plateaus (Exp1Good 0.07 / 0.1 / 0.13 / 0.16 / 0.19 / 0.22). Behaviour-preserving for May Exp1 (no
  transients there; plot numbers identical, `regressionCheck.py`). New `tests/test_levels.py` (6 tests).
  `exportSegmentAreas.py` keeps its own per-segment median speed (2-decimal file names) for now.
- **Reading the 2026-09-30 captures — second step of the multi-material extension (`profileLoading.py`,
  `plcData.py`, `profileProcessing.py`, `tests/`).** The September runs can now be processed; the May runs
  go through the same code unchanged.
  - *Sensor selection.* `load_profiles(..., source_ip=)` / `count_profiles(..., source_ip=)` read one sensor
    of a multi-sensor raw capture by its `source_ip` attribute (the three sensors' profiles are interleaved
    in the file). `start`/`end`, `START_PROFILE`/`END_PROFILE` and the cache's `raw_start`/`raw_end` then
    index that sensor's own sequence. Default None = every profile, so single-sensor captures load exactly
    as before; asking for a sensor that is not in the file raises with the sensors present. The pipeline
    passes each run's `source_ip` from the registry (the centre sensor for the September runs) and records
    it on the cache.
  - *PLC channels by name.* `load_plc_csv` now looks every `PLC_COLUMNS` channel up in the header row
    instead of reading by position. The September logs have 13 columns in a different order (three new
    ones, `humidityAmbient` first), which the positional read would have mis-assigned without an error
    (`rollerbandSpeed` would have received the torque). Additional columns are ignored with an INFO line; a
    missing channel or missing header raises. `offset_s` is now a required argument and the global
    `PLC_CLOCK_OFFSET_S` is gone (the offset comes from `datasetConfig.PLC_OFFSET_S_BY_DAY`).
  - *PLC clock-offset estimate.* New `plcData.estimate_plc_offset_error(profiles, plc, search_s=None)`:
    while the belt stands still consecutive profiles are identical up to sensor noise (median |dz| <= 1
    unit vs 3–4 when moving), so belt stop/start is visible in the profiles and in the logged
    `rollerbandSpeed` without any transport delay; the log is slid against the profiles and the shift with
    the best agreement of the two moving/standing signals is returned. `python profileProcessing.py
    --estimate-offset <key> ...` estimates from scratch and logs the median per day without writing
    anything. On 2026-09-30 it gives a median of 659.05 s over 12 runs (9 within 0.1 s; Exp3Good1 656.0 s,
    Exp6_2 657.8 s and Exp1Weird are off, Exp2Good2 has no belt stop); on 2026-05-28 it gives 561.7 s
    (Exp1) and 562.7 s (Exp2; Exp3 has no belt stop), median 562.2 s.
  - *The estimate informs, it does not decide (decision of 2026-11-23).* It differs from the handwritten
    offsets (657 s and 564 s) by about 2 s, in opposite directions on the two days. Every run is joined
    with its day's offset from `datasetConfig.PLC_OFFSET_S_BY_DAY`; the estimator is kept, and
    `profileProcessing.main` logs each run's estimate next to the offset used, for information only
    (WARNING only beyond 5 s, i.e. for a real mismatch such as a wrong day entry). Which value each day
    uses, and why, is in the deposition-speed entry above, the registry comment and ARCHITECTURE.md
    ("PLC clock offset").
  - *Tests.* First pytest suite: `tests/test_ingest.py` (14 tests on synthetic files — sensor selection,
    by-name PLC columns incl. the reordered 13-column layout, offset handling, the offset estimate) plus
    `pytest.ini` (blocks a broken third-party plugin of the Anaconda install that aborts every pytest run).
  - *Verified.* May Exp1 reprocessed through the new loader/parser is identical to the baseline (cache and
    plot numbers, `regressionCheck.py`); the new parser returns arrays identical to the old one on all three
    May logs; May Exp2 and Exp3 process (76,136 and 60,924 profiles). Exp1Good (joined with the
    hand-measured 657 s): 24,534 centre-sensor profiles read, all inside the PLC log, the six logged speed
    plateaus 0.07–0.22 m/s, and mean area × belt speed within 98–111 % of the pump flow on every plateau.
    All seven runs of the first scope (Exp1Ok, Exp1Good, Exp2Good1, Exp2Good2, Exp3Good1, Exp3Good2,
    Exp3Good3Inverse) process with the unchanged thresholds, and every workbench view (3D preprocessing
    layers, heat map, the five 2D plots) builds on a September run. What the per-run look found is listed
    in TODO.md.
- **Run registry — first step of the multi-material extension (`datasetConfig.py`, `profileProcessing.py`,
  `dataAnalysisSetup.py`).** `datasetConfig` is now a registry: one frozen `Experiment` entry per run
  (`EXPERIMENTS`: the three May 2026 runs + the 13 runs of the 2026-09-30 clay/water/VMA campaign) holding only
  facts about the recording — raw file, PLC log, experiment day, water/clay ratio, VMA %, sensor to read, a
  `use` flag and a note — with derived `processed_file` / `material` / `plc_offset_s`. The PLC clock offset
  moved from one global constant to `PLC_OFFSET_S_BY_DAY`, one value per experiment day
  (564 s for 2026-05-28, unchanged; 659 s for 2026-09-30 — see the deposition-speed entry above for how
  that value was settled). `ACTIVE` names the default run; `get_experiment(key)` looks one up.
  `python profileProcessing.py [key ...]` processes the active or the named run(s) and stamps the cache with
  provenance attributes (`experiment`, `material`, `plc_file`, `plc_offset_s`). The workbench
  `load(key=None, force=False)` loads any registered run, re-reads `ACTIVE` on every call (switch runs
  without a kernel restart), keeps one run in memory, and warns when a cache was built from a different raw
  file than the registry lists. Behaviour-preserving for May Exp1 (cache and plot numbers identical, checked
  with `regressionCheck.py`).
- **`regressionCheck.py` (new, temporary tool).** `save` snapshots the May Exp1 processed cache and the
  headless numbers behind the rates / stepwise / proportionality plots; `compare` checks the current state
  against it (new datasets / attributes allowed, any change reported). Used after every step of the
  multi-material refactor.
- **[Side project / video editing] DigitalTwin clip of the print-path-from-OBJ side project
  (`VideoEditing/DigitalTwin/`, new; see its README).** Separate from the pipeline and the other video folders.
  One continuous 26 s 3D shot built only from `printPathFromObj`'s functions and caches: the whole object orbiting
  in height colours, the bead dimming while the tool's 12 red defect spheres pop in, a fly-in to the top of one
  branch where the last 5 layers rewind and are printed again layer by layer (blue path leading, nozzle, current
  layer green), then a zoom onto the newest bead dissolving into its profile point clouds. `.gitignore` now also
  ignores videos in `VideoEditing/` subfolders.
- **[Side project / video editing] 2D profile clip with a varying cross-section area
  (`VideoEditing/profileArea2D/`, new; see its README).** Separate from the pipeline and from the zoom insert. A
  15 s loopable clip of one real body profile (#60999) in 2D whose cross-section area thins (two neck-like dips),
  swells and recovers (211–290 mm²) without breaking; not a real sequence (designed area curve, real shape). Width
  and height follow the measured within-segment exponents (width ∝ A^0.375, height ∝ A^0.711), the shaded region
  is exactly the `areaShoelace` polygon and the readout its area. Two versions: profile + readout + dashed mean
  outline, and the same + a scrolling area-vs-time trace. Videos are git-ignored.
- **[Side project / video editing] Zoom-into-the-point-cloud insert for the presentation video
  (`VideoEditing/zoomInsert/`, new; see `VideoEditing/README.md`).** Separate from the pipeline (imports nothing
  into it; only reads the processed cache + plotting helpers like the first `dataAnalysis` cell). Splices a 7.6 s
  zoom into `transitionToScanSequence_smooth.mp4` at 0:15 (ease in along the bead → drift → orbit to a side view →
  back to the close-up), in two versions: plain, and with a magenta line tracing one scan profile and a stack of 12
  profiles. Also re-renders the static tail of the video with smoother effects at the original times (crisp blue
  edge points sweeping in/out instead of lumpy spheres popping; soft head→tail sweeps for the body / rupture
  colours). The close-up camera of the existing video was reconstructed by fitting renders to its frames; the fit
  shows that video's 3D view draws the data ~23 % taller (and ~1.8 % longer along the belt) than true scale, which
  the insert inherits for a seamless splice. Videos and generated frames are git-ignored.
- **First 3D cell: snake/linear print-path switch + head/body/rupture phase layers (`profile3Dplotting.py`,
  `dataAnalysis.py`).** `plottingClass(..., path="snake"|"linear")`: "linear" lays every profile along one
  straight strip (no U-turns, so no segment is bent; 33 m × 68 mm on Exp1, so zoom in along it). It is the
  existing `compute_print_path_and_angle` with an endless straight (`straight_length=np.inf`), whose U-turn
  radius / straight length are now the named constants `PATH_TURN_RADIUS` / `PATH_STRAIGHT_LENGTH` (values
  unchanged; the default snake is bit-identical). Picked by `PATH_LAYOUT` at the top of the cell (edit + re-run;
  the data stays cached). A new `section=` filter on `plot()` / `get_profile_points_for_plot` ("head" / "body" /
  "rupture" = the stored `segmentSection` codes via `SEGMENT_SECTIONS`; "unclassified" = no code) drives three new
  off-by-default layers that each recolour their stretch of the filament ("head" = the overshoot-peak band, as
  stored; only shape-analysed segments are classified). Two coincident point clouds drawn together **z-fight**
  (flicker as the camera moves; measured 6-98 % of phase pixels lost), so the filament layer is built in four
  parts by phase and `add_layer_toggles` gained an optional `covers` element: while a phase is shown it hides the
  green part it replaces (instant visibility toggles, no global VTK state). VTK's coincident-topology depth offset
  was rejected: it needs a global switch that visibly changed the existing baseline / z=0 line layers (4-15 % of
  pixels). No processing change, no reprocess.
- **Multi-sensor UDP capture: support, hardening, and QA tooling (`rawProfileUdpCapturing.py`,
  `rawProfileCheckCapture.py` new, `rawProfileViewer.py` new).** The acquisition path now handles a
  centre/left/right LIDAR trio (three sensors viewing the same line from different angles) streaming
  into one HDF5 file, tagged per profile by `source_ip`. To keep up with sustained high-rate capture
  without dropping UDP packets: a 16 MB socket receive buffer (`SO_RCVBUF`), a periodic (every-N)
  flush instead of flushing every profile, throttled per-packet logging (`VERBOSE` flag + a progress
  line every N profiles), a vectorised `np.frombuffer` point parse, and a compression flag
  (`COMPRESSION`, default off for speed); a clean Ctrl+C shutdown (`atexit`) flushes the tail.
  **`rawProfileCheckCapture.py`** reports per-sensor NTP sync / rate / dropped-frame completeness — drops
  counted on each sensor's **own** clock so PC arrival jitter can't fabricate them, the GO/NOT-READY
  verdict driven by the **sync** gate — and `rawProfileUdpCapturing` runs it automatically as a
  **warm-up pre-check** at the start of every capture (warn-only). **`rawProfileViewer.py`** stacks a
  raw capture into a 3D PyVista cloud spaced by a hypothetical belt speed (discrete-step slider),
  coloured by sensor, placing each profile at its own timestamp (sensor clock when synced, else the
  common PC clock). Both new tools are standalone and off the analysis pipeline.
- **[Side project / experimental] Print-path reconstruction + profile cladding from an OBJ mesh
  (`printPathFromObj.py`, new).** An opt-in experiment **trying out an extra feature**, kept deliberately
  **separate from the core pipeline** (top-level imports only `numpy` + `pyvista`; imported by nothing; does
  not touch acquisition / processing / analysis). Reconstructs the print path of an arbitrary printed object
  from a Rhino swept-tube **OBJ** (each `usemtl` group → ordered ring-centroids) and caches it to NPZ, then
  visualises it — the path coloured by build height with a **layer-reveal slider**, and an optional
  **cladding** that lays real measured profiles along the path as ribs + a swept bead **surface** (style /
  colour / defect **toggle buttons**, a reveal + **bead-opacity slider**, and red defect **markers/pillars**
  to make injected defects easy to spot). The whole-object view uses an **opaque surface + coarse sampling**
  to stay responsive. OBJ meshes + derived NPZ caches live in the new git-ignored `ColumnData/`.
- **Necking detection (local de-trend) + the body now stops at the first neck (`segmentShape.py`).** A **neck**
  is a local cross-section dip that thins then **recovers** (unlike the terminal rupture, which stays low),
  detected by **local de-trend**: the smoothed signal is compared to a rolling-median **local baseline** (median
  over `NECK_LOCAL_BASELINE_MM` = 80 mm of arc-length — the slow bulge/taper trend), and a neck is a dip of the
  AREA *below* that baseline whose dip+recovery each exceed `NECK_AREA_PROMINENCE_FRAC` (30 %) of the **local**
  area baseline, **confirmed** by a coincident WIDTH residual dip ≥ `NECK_WIDTH_CONFIRM_FRAC` (10 %) of the local
  width baseline. Measuring against the local trend (not one global
  body level) keeps every neck span **local** — onset/recovery = where the residual returns to baseline, fixing
  a prior artifact where a dip inside a bulge spanned the whole bulge (an 884 mm "neck" on the long filament) —
  and stops a slow bulge/taper from reading as a neck. Trade-off (deliberate, for robustness on long prints): a
  broad, gentle neck the baseline can follow is absorbed. The **first neck ends the body plateau**, so the
  thinning taper is fit only over the clean pre-neck stretch instead of through the dip+recovery (which
  otherwise could flip a thinning segment to *apparent thickening*); a plateau then left < `MIN_BODY_LENGTH_MM`
  falls into the existing tiny-body sort-out. Each neck is written to the per-profile **`segmentNeck`** marker
  (0/1, 1 over the neck span — the heat-map "where are the necks" view, over all points like `segmentSection`;
  set on continuous filaments too). No per-segment neck count/density is stored: the useful summary is a
  **pooled per-rollerband-speed rate** (see `featureRates` below). **Reprocess required**
  (`python profileProcessing.py`) — one new persisted `profileData` field (`segmentNeck`); until then it loads
  as None.
- **`featureRates.py` (new) — per-rollerband-speed pooled-rate bar plot.** A new `dataAnalysis` cell (after the
  feature-vs-PLC continuous cell) shows **one bar per speed** = a ratio of sums over ALL profiles/runs at that
  speed, **no run-length / straddler filter** — so sparse events and continuous filaments count, unlike the
  stepwise per-segment box/violin (which drops the >0.5 m runs *where the low-speed necks live*, so it showed
  nothing at low speed). Distance-normalised (per metre), so a 4 m filament and a 0.2 m segment compare. Each
  metric is a small `(_RateContext) → {speed: (value, n)}` function in the **`RATE_METRICS`** registry (add one
  to extend — a reusable "channel" for future bar-wise features); ships **`neckRate`** (necks/m of filament,
  pooled from the `segmentNeck` marker → reveals necking is a **low-speed** phenomenon: 7.3/m at 0.02 → ~0 at
  0.08+), **`breakRate`** (defect gaps/m — the print fragments *more* at high speed), and **`ruptureFraction`**
  (segments that ruptured / segments — ≈universal here). A left radio switches the metric. This **replaces the
  per-segment `segmentNeckCount`/`segmentNeckDensity`** (both removed everywhere; the plots showed all-zero
  boxes and filtered out the low-speed continuous filaments). `segmentNeck` stays the heat-map necking view.
- **`exportSegmentAreas.py` (new).** Writes each KEPT segment's along-path `areaShoelace` series (mm²) to CSV,
  one file per `rollerbandSpeed` level, into `SegmentAreaCsv/` (git-ignored). Each segment is a `[time, area]`
  column pair — capture time (`arrivalTime`, s) on the left, area on the right — padded to the longest segment.
- **`conveyorExtrusionVelocityDifference` derived PLC channel (m/s).** `rollerbandSpeed - flowVelocity` —
  positive = the belt outruns extrusion (stretching), negative = material leaves the nozzle faster than the
  belt carries it away (over-supply). A `profileData` `@property` like `flowVelocity` (added to
  `DERIVED_PLC_COLUMNS`), so no cache slot / no reprocess; appears in the heat map + 2D comparison + 2D
  feature-vs-PLC-continuous plots via `ALL_PLC_COLUMNS`, and is added to the curated lists of the two other
  plots — the stepwise `PLC_FEATURES` y-list and `featureProportion`'s `PROPORTION_SUBJECTS` (which also
  gains `flowVelocity`). Shares the `m/s` unit family with `rollerbandSpeed`/`flowVelocity` in the
  keep-units overlay.
- **"Keep units" overlay for the 2D multi-feature plots.** When two or more features are overlaid,
  `featureComparison` and `featurePlcTrends` no longer *always* normalise to 0-1 — a new **"overlay y-axis"
  radio** (`keep unit` default / `scale`) keeps them on a shared **real-unit** axis whenever the shown
  features share a unit (mm with mm, mm² with mm², or a convertible family), falling back to the normalised
  0-1 overlay only for mixed/blank units or when `scale` is chosen. Backed by one shared
  `featureComparison.shared_unit(features)` helper + a small `_UNIT_FAMILY` table that also **converts across
  a family** (e.g. `mL/min → L/min`, so the pump flows share one axis). To enable that, the PLC channels with
  known units are now labelled in `FEATURE_DISPLAY` (`rollerbandSpeed` m/s, `mortarPumpFlow` L/min, the two
  viscotec pumps mL/min) — nicer axis labels, no numeric change (factor stays 1.0).
- **`flowVelocity` derived PLC channel — nozzle extrusion velocity (m/s).** Total volumetric pump flow /
  nozzle cross-section: `mortarPumpFlow` (L/min) + `viscoPump1_VMAflow` + `viscoPump2_AcceleratorFlow` (both
  mL/min), each converted to m³/s (`FLOW_TO_M3_PER_S`), divided by the round-nozzle area (`NOZZLE_AREA_M2`,
  2 cm diameter). Reported in **m/s** so it is directly comparable to `rollerbandSpeed` (mortar at 1.03 L/min
  ≈ 0.055 m/s). Implemented as a `profileData` `@property` like `pipePressureDifference` (added to
  `DERIVED_PLC_COLUMNS`), so it needs **no cache slot and no reprocess** and appears in every plot/selector
  via `ALL_PLC_COLUMNS` (with an `m/s` unit label). Per-pump unit factors are named constants — set the
  viscotec factors if a future dataset's pumps report differently. (In Exp1 the viscotec pumps read 0, so
  `flowVelocity` tracks only the mortar pump there.)
- **Per-segment proportionality plot (`featureProportion.plot_feature_proportion`) + a `dataAnalysis` cell.**
  A new matplotlib module: one point per filament **segment** (run-collapsed like the stepwise run features),
  scattering two composed expressions to test whether one is proportional to another. Each axis is a **product
  of up to two `feature ^ power` terms**, built live from four radio columns (x·term1/2, y·term1/2, each with
  a power radio); the default config is the hypothesis `rollerbandSpeed · segmentCriticalWidth ∝
  segmentCriticalArea²`. Two readouts: a **through-origin fit** `y = k·x` (k, R², Pearson r) and a **log-log
  fitted exponent** m (the *measured* power between the axes), with a linear/log-log axes toggle that draws the
  matching line. Per-segment scalars = nan-median over the segment's non-idle profiles (a broadcast feature =
  its constant value); points coloured by per-segment `rollerbandSpeed`; runs > 0.5 m dropped. Reuses
  `featureComparison._feature_values`, `FEATURE_DISPLAY`, and the `_contiguous_runs`/`_segment_mask` run
  helpers. Verified headless (synthetic segments with a planted relation recover k, R²≈1 and the log-log
  slope; layout + both axes scales screenshotted; real-cache slice smoke).
- **`segmentCriticalWidth` per-segment feature.** The outer width (`widthOuter`) at the **same rupture-onset
  profile** where `segmentCriticalArea` is measured — the width analogue of the critical area, stored in mm
  (mirrors `segmentCriticalArea` line-for-line in `segmentShape._segment_shape_values`; `None`/NaN off a
  rupture). Wired into `FEATURE_DISPLAY` / `SELECTOR_CATEGORIES` / `FEATURE_UI` (heat-map `rupture` row: critArea
  / critWidth / length), the 2D feature lists (`featurePlcTrends._SEGMENT_SHAPE_FEATURES`), and
  `dataAnalysisSetup` (`SEGMENT_SHAPE_FEATURES` + `HEATMAP_FEATURES`). **Needs a cache reprocess**
  (`python profileProcessing.py`) to populate — the old cache loads it as `None`.
- **Togglable 3D "preprocessing" cell (replaces the three static 3D cells).** One interactive `dataAnalysis`
  cell with a **left-edge show/hide checkbox per layer** — raw (grey) & processed (green) clouds, the floor
  baselines (red) + z=0 ref (yellow), the floor (brown) / filament (green) point categories, and the two
  width-marker sets (flank = red, outer = blue) — each independently togglable (opens on the floor/filament
  category view; the other layers start hidden). It subsumes the old **overlay**, **category**, and **width
  markers** cells, which were removed. Backed by a small `plottingClass.add_layer_toggles(layers)` helper;
  `plot()` and the `add_3d_points_to_plot` / `add_lines_to_plot` helpers now **return their actor** so callers
  can toggle it (existing calls ignore the return, unchanged). Verified headless (all eight actors returned,
  initial visibility + toggle callbacks, screenshots).
- **`dataAnalysisSetup.py` — any `dataAnalysis` cell can be run first.** New workbench-setup module holding the
  imports, display config (PyVista + the matplotlib Qt backend, set from the module via
  `IPython.get_ipython()`), the tunable constants (`PROFILE_STEP` / feature lists), and a **cached `load()`**
  (reads the processed cache + reconstructs raw once, in-process; `load(force=True)` re-reads after a
  reprocess). Each `dataAnalysis` cell now starts with `from dataAnalysisSetup import …` + `raw, processed =
  load()`, so **clicking any cell first in a fresh kernel works** (no more `NameError` from the setup cell not
  having run) and is instant after the first load. Replaces the earlier in-file `ensure_loaded()` guard, which
  couldn't help a truly cold kernel (its own definition lived in the un-run first cell).

### Changed
- **Heat-map body-taper parent button relabelled `bodyThinning` → `Thinning`** (the selector row is already
  labelled `body`, so the button no longer repeats it). Feature keys unchanged.

### Performance
- **Much faster processed-cache load (columnar "table" layout).** `save_profiles` now writes the
  processed cache as a columnar table — every per-profile field is one array keyed by profile index,
  instead of a `profile_NNNNNN` group each: `/points/x`, `/points/z`, `/points/floorMask` as padded
  `[N, L]` matrices (+ `/points/lengths`), `/points/peaks` & `/points/beadWidthIdx` as `[N, 2]` int
  (`-1` = absent), `/scalars/<field>` as `[N]` float64 (NaN = unset), and `/names`. Loading collapses
  from ~450k tiny per-object reads to a handful of bulk reads: **measured 20k-slice load 18.3 s →
  1.09 s (~17×), projected ~142 s → ~5 s** for the full 90.7k Exp1 cache. `load_profiles` reads this
  layout (via the `layout` file attr) and still reads the legacy per-group-attribute layout and raw
  acquisition files transparently. Padded storage fits the sensor's near-fixed profile width
  (negligible waste). Verified **byte-for-byte lossless**: all 33 fields × 23k real profiles
  identical (round-trip of a cache slice + a freshly-processed raw slice), plus edge cases (shortest
  profile, absent `peaks`/`beadWidthIdx` → None, flat profiles). Reprocess
  (`python profileProcessing.py`) to convert a cache; existing caches keep loading via the fallback.
- **Faster voxel downsampling.** `plottingClass._maybe_voxel` flattens the 3-D voxel index to one
  int64 key (bijective `ravel_multi_index`) so uniqueness is a 1-D sort instead of
  `np.unique(axis=0)`'s 3-column lexsort — **~5× faster** (6.0 s → 1.2 s on a 5.5 M-point cloud) with
  byte-identical output (same first point kept per voxel; exact row-wise fallback if the flattened
  index would overflow int64). Cuts the overlay cell's two voxel passes from ~13 s to ~2.5 s.

### Changed
- **2D plots trimmed + fully grouped; heat-map sub-panels moved off-centre.** The body **steadiness** values
  and `segmentRuptures` are now **heat-map-only** — removed from every 2D plot (feature-vs-time and both
  feature-vs-PLC views) so those stay focused on the thinning rates + rupture geometry. The **stepwise**
  feature panel is now **category-grouped** (Geometry / Segment / PLC headers via `_build_grouped_panel`),
  matching the continuous view and `featureComparison` — the last flat feature list is gone. In the 3D heat
  map, the expander member sub-panel and the `segmentShapeStatus` grey-out panel moved from the bottom-centre
  (where they stacked over the print-path cloud) to the **upper-right** (`_side_panel_x` / `_side_panel_top_y`,
  top-anchored), clear of the cloud, the colour bar, and the scale selector; the **camera-orientation gizmo**
  moved from its default upper-right to the **upper-left** (`AnchorToUpperLeft`) so it no longer clashes with
  those panels. The stepwise plot now also lists **both widths (flank/outer) and both heights (p95/smooth)**
  like the other views, and the featurePlcTrends grouped-panel **checkboxes are larger** (box size 34 → 64).
  Verified headless (heat-map screenshots of both panels top-right; grouped stepwise + continuous figures).
- **Body thinning split into area / width / height (+ steadiness); heat-map parent buttons.** The single
  body-taper feature is now a **family of six**, each measured over the same body plateau on a different
  signal: `segmentBody{Area,Width,Height}Thinning` (%/mm) + `segmentBody{Area,Width,Height}Steadiness`
  (Spearman, -1..1). This **renames** the old fields (`segmentBodyThinning` → `segmentBodyAreaThinning`,
  `segmentBodyThinningStability` → `segmentBodyAreaSteadiness`) and **adds** the width (widthOuter) and height
  (heightP95) versions — a **breaking cache-field change, so reprocess** (`python profileProcessing.py`) to
  populate them. In the 3D heat map these six sit behind a **`bodyThinning` parent button**: selecting it
  reveals the members as a **plain-gradient radio sub-panel** at the bottom-centre (`EXPANDER_GROUPS` /
  `_add_member_selector`), each rendered like a normal gradient feature (own colour scale, no lag) rather
  than the categorical grey-out panel. Labels renamed: rupture `start` → `critArea`; `steady` → `steadiness`.
- **`segFlags` reverted to three plain-gradient buttons behind a parent.** The previous combined categorical
  `segFlags` feature is removed; the flags `isNotFlat` / `isSegment` / `isContinuousFilament` are ordinary
  gradient features again, grouped behind a **`segFlags` parent button** (same expander mechanism as
  `bodyThinning`) — only `segmentShapeStatus` keeps the multicolour grey-out checkbox panel. No reprocess for
  this part (the flag fields are unchanged). The Segment panel leads with the **run aggregates** row and ends
  with a **debug** row `segFlags` / `sortout` / `phase`; the 2D plots still list every member individually
  under Segment (`_selector_tokens` collapses to parents only in the 3D selector). Verified headless (cloud
  build, parent↔member↔categorical panel transitions, radio sync, sub-panel clears the colour bar).
- **`segmentRuptures` and `sliceVolume` stay out of the heat map.** `segmentRuptures` is not a heat-map button
  (read its gate off `segmentShapeStatus` code 6, "no rupture") but remains a field + a stepwise
  feature-vs-PLC series (rupture rate per belt speed). `sliceVolume` (the per-profile slab) is shown in **no
  plot** — a backend-only field feeding `segmentVolume`.
- **`segmentShapeStatus` gets a distinct-colour scheme + an interactive checkbox panel in the heat map.** The
  `CATEGORICAL_FEATURES` registry (`profile3Dplotting.py`) maps `segmentShapeStatus` (0-6 sort-out reasons) to
  `{code: label}`; when it is the active feature the cloud is coloured by a **discrete distinct-colour LUT**
  (one solid palette colour per code, off-category points grey) and the gradient colour bar is replaced by a
  bottom-centre **checkbox panel**: one colour-matched toggle per category (a reusable widget pool,
  `_add_category_selector`), each with a shadowed label. **Unchecking a category greys those segments out** (a
  companion NaN-mask scalar), so you can isolate e.g. just the tiny-body segments. The scale-mode group
  (linear/log/clip/rank) is ignored for it. Every other feature — including `segmentSection` (phase) and the
  0/1 flags (`isSegment` / `isNotFlat` / `isContinuousFilament` / `segmentRuptures`) — keeps the plain viridis
  gradient + colour bar (e.g. phase head/peak = yellow). Fixes the misleading "7 shades of viridis" rendering
  of the multi-code sort-out feature, where the gradient falsely implied an ordering. Verified headless
  (gradient↔categorical switches, panel build, grey-out toggle, stray-widget hiding, screenshots).
- **Unified, visible sort-out of weird segments from the shape analysis (`segmentShapeStatus`).** Every
  `isSegment` run now carries a per-segment status code — 0 kept, or the reason it was sorted out of the
  thinning analysis: 1 too short (< 50 mm), 2 continuous filament (> 600 mm), 3 degenerate (no body),
  **4 tiny body** (plateau < `MIN_BODY_LENGTH_MM` = 15 mm — catches a degenerate 5 mm-body segment that
  otherwise reported a wild **+5.9 %/mm** taper), **5 high width change** (outer width swings >
  `WIDTH_CHANGE_MAX_FRAC` = 40 % of the body width across the body — a turbulent/spreading bead whose
  area-based taper misleads, e.g. the 2×-wide-but-flat pancaking segment), 6 didn't rupture. A sorted-out
  segment's 5 thinning/shape features + `segmentSection` become `None` (so it drops from the stepwise boxes),
  but `segmentRuptures` is **kept** on every valid-body segment so the rupture *rate* isn't lost. The status
  is a heat-map debug view (grouped in a new Segment "debug" row alongside `segmentSection`); the sort-out is
  **shape-analysis only** — `segmentLength` / `segmentVolume` / `defectLength` still cover every run. On Exp1:
  107 kept, sorted out 4 too-short / 2 continuous / 1 tiny-body / 2 high-width / 4 didn't-rupture; kept-taper
  range tightens from [−0.43, **+5.89**] to [−0.43, +0.37] %/mm. **Reprocess to apply.**
- **Body starts earlier for segments without a head overshoot (`_settle_index`).** The settle search used to
  pick the "overshoot peak" as the `argmax` over the whole first half of the segment and start the body
  *after* it, so a mid-segment spike or a broad dome peak shoved `body_start` late (e.g. to 0.50·L). It now
  only skips past a *prominent leading* overshoot — a bulge more than the ±band above the body level within
  the first `HEAD_OVERSHOOT_FRAC` (0.25) of the segment; otherwise the body starts at the first sustained
  band entry. No/little-overshoot segments' `body_start` drops from a median 0.39·L to 0.12·L (worst case
  0.50→0.36); genuine-overshoot segments are untouched (median |taper change| 0.000, Spearman old↔new 0.82).
  Domed segments (rise to a broad mid-peak, then decline) now span the whole dome, so ~7 of them flip from a
  small negative taper to ~0/positive — the honest reading (a dome has no net thinning; see
  `segmentBodyThinningStability`). **Reprocess to apply.**
- **Segment-shape analysis now gated to discrete segments, with the body held back from the rupture.**
  Three tuning changes to `measure_segment_shape` (`segmentShape.py`), driven by a read-only study of the
  120 Exp1 segments:
  - **Length gating in mm** replaces the old `MIN_SEGMENT_PROFILES = 40` profile-count cutoff. A segment is
    shape-analysed only if its arc-length is in [`SEGMENT_SHAPE_MIN_LENGTH_MM` = 50 mm,
    `MAX_SEGMENT_LENGTH_MM` = 600 mm]. The profile-count cutoff was speed-dependent and let 11 mm segments
    through at low speed (a −3.4 %/mm taper outlier); the mm floor removes the noisy short segments (taper
    range tightens from [−3.38, +0.78] to [−0.43, +0.46] %/mm). The 600 mm ceiling excludes the two longest
    runs (822 mm, 4242 mm), which also **fixes a latent `MemoryError`**: `scipy.stats.theilslopes` is O(n²)
    in memory and would try to allocate 3.24 GiB on the 4242 mm (20 838-point) body during reprocessing.
  - **`classify_continuous_filaments`** (`profileProcessingAlgorithms.py`) labels those over-long runs as a
    **continuous filament** in a new cached `isContinuousFilament` flag — a distinct object from a discrete
    segment (uninterrupted print, no single startup/rupture), excluded from the shape analysis and available
    for future continuous-filament features. `isSegment` is unchanged, so `segmentLength` / `segmentVolume` /
    `defectLength` still cover every run. Viewable in the heat map (grouped in the Segment "flags" row).
  - **Body-border pushback**: `body_end` is now held `SEGMENT_BODY_RUPTURE_MARGIN_MM` (3 mm) before the
    rupture cliff top (or the segment end on a non-rupturing segment), so the pre-rupture roll-off stays out
    of the taper fit (previously the body could touch the cliff top or run to the last profile). Cleans 43 of
    114 segments (the cliff-huggers) with no starved bodies.

  **Reprocess (`python profileProcessing.py`)** to populate `isContinuousFilament` and the re-gated segment
  fields; the segment-shape values change slightly and short/continuous runs now read NaN there.
- **Renamed the method-ambiguous geometry fields to `<measure><Method>`** so a name says how it was
  computed: `width`→`widthFlank` (smoothed-slope flank feet) + `peaks`→`widthFlankIdx`;
  `filamentWidth`→`widthOuter` (outer filament points) + `filamentWidthIdx`→`widthOuterIdx`;
  `filamentHeight`→`heightP95`, `filamentHeightSmooth`→`heightSmooth`; `area`→`areaSimpson` (Simpson
  integration), `shoelaceArea`→`areaShoelace`. Also renames the 3D width-marker subjects
  (`"widthPoints"`→`"widthFlankPoints"`, `"filamentWidthPoints"`→`"widthOuterPoints"`) and updates
  `FEATURE_DISPLAY`, the feature lists, and `_INDEX_PAIR_FIELDS`; the `FEATURE_DISPLAY` colour-group
  names (`width`/`height`/`area`) are kept and now also serve as the selector's measure labels. The
  heat-map feature buttons now show `measure  [method] [method]` (e.g. `area  [simpson] [shoelace]`),
  which also fixes the paired-button label overlap. **Reprocess (`python profileProcessing.py`)** — the
  cache scalar/index datasets are keyed by field name, so pre-rename caches load these fields as unset.
- **Renamed the deposited-material term `bead` → `filament`** throughout the active code and docs, to
  match the concrete-3D-printing domain. This renames the four `profileData` fields
  `beadWidth`/`beadHeight`/`beadHeightSmooth`/`beadWidthIdx` → `filamentWidth`/`filamentHeight`/
  `filamentHeightSmooth`/`filamentWidthIdx`, the functions `width_from_bead_edges` →
  `width_from_filament_edges`, `measure_bead_height` → `measure_filament_height`, `measure_bead_area`
  → `measure_filament_area`, the plot subject `"beadWidthPoints"` → `"filamentWidthPoints"`, the
  heat-map feature keys, and the `BEAD_CENTER_HALFWIDTH` constant → `FILAMENT_CENTER_HALFWIDTH`
  (value unchanged). Pure rename — no numeric or plot-output change. Because the renamed fields are
  stored under their new names in the columnar cache (`/scalars/filament*`, `/points/filamentWidthIdx`),
  **reprocess (`python profileProcessing.py`) — pre-rename caches no longer load** (they raise on the
  missing `filamentWidthIdx` dataset). The earlier changelog entries below keep the old `bead*` names
  as the record of what those features were called when introduced.
- **Physical profile spacing in the 3D layout.** `plottingClass` now places each profile along the
  print path by its real along-track advance — `rollerbandSpeed` (m/s) × the inter-profile dt — via
  the new `profile_advance_distances`, instead of a uniform 20 mm gap. dt comes from the sensor
  clock (new `profileData.sensorTime` = `timestamp_sec` + `timestamp_usec`, loaded from the raw
  file), falling back to `arrivalTime`, then to a uniform gap when neither speed nor time is present
  (e.g. raw-only profiles). `plottingClass.__init__` now takes the profiles list (not a count) so it
  can read those fields, and `add_3d_points_to_plot` / `add_lines_to_plot` share the one physical
  path instead of each rebuilding a uniform one. Reprocess to populate `sensorTime` in the cache.
- **`width_from_smoothed_slope` now reports flank feet and is self-contained.** It folds the former
  `find_smooth_slope` smoothing in as locals (so `find_smooth_slope` is gone), and after finding the
  two outermost flank peaks it walks each flank down to its **foot** near the floor
  (`FLANK_FOOT_HEIGHT`), so the width markers sit at the bead base instead of mid-flank. `width`
  values shift outward (closer to `beadWidth`); the `peaks` field now holds the two flank-foot
  indices. Reprocess to refresh.

### Removed
- **Retired the legacy per-group processed-cache reader.** Now that the processed cache is the
  columnar table, `load_profiles` reads only that (`layout="columnar"`) and raw acquisition files
  (`profile_NNNNNN` groups → `x`/`z` + `arrival_time`/`timestamp_*`, via the slimmed `_load_raw`). An
  old per-group *processed* cache (`kind="processed"`, no `layout`) is now rejected with a clear
  "reprocess to the columnar layout" error instead of loaded partially — reprocess old Exp2/Exp3
  caches before use. Also dropped `dataAnalysis`'s raw-reload fallback (every columnar cache carries
  the leveling transform, so the overlay's raw is always reconstructed) and the now-unused `RAW_FILE`
  import there.
- **Dead-code cleanup (behaviour-preserving).** Deleted the unused pre-HDF5 CSV loaders
  (`plotProfiles`, `loadProfiles`, `groupProfiles`) and `find_border_points`, the orphaned
  `profileData.borderPoints` field, and now-unused imports (`matplotlib`, `pathlib`, `os`,
  `time` in `profileLoading.py`; `h5py` in `profile3Dplotting.py`). Also fixed stale comments
  (the flatness-threshold and `FLOOR_POINT_THRESHOLD` unit notes; removed resolved `show()`
  notes), added a `MIN_PROFILE_POINTS` constant for the repeated `< 10` guard, made the two
  wildcard imports explicit, and split the categorisation toggle into `SEED_USE_PROFILE_BASELINE`
  / `GROW_USE_PROFILE_BASELINE`. No numeric or plot-output change. The
  `integrate_area`/`shoelace_area`/`find_max_height` block in `profileData` was kept for later.
- **Removed the write-only `profileData.profileNumber`** (with its buggy 1-digit `__post_init__`
  regex and `import re`) and the unused `ySlope` field. `profileNumber`'s only reader was the
  deleted `groupProfiles`; `ySlope` (raw `|dz/dx|`) was computed but never read. Old caches still
  load (both are ignored as foreign keys).
- **Dropped the stored `profileData.ySmooth` / `ySlopeSmooth` fields.** The smoothing they held is
  now computed locally inside `width_from_smoothed_slope` (see Changed); nothing else read them and
  they were never persisted (`_TRANSIENT_FIELDS` is now empty). Old caches still load.

### Added
- **Per-segment shape features (thinning / startup / rupture).** New `measure_segment_shape`
  (in the new **`segmentShape.py`** module, run in `profileProcessing.main` after `clean_flat_runs` /
  `measure_run_lengths`) characterises each filament segment's cross-section (`areaShoelace`, smoothed)
  along the print path and **broadcasts** six per-segment values onto every profile of the segment (like
  `segmentVolume`): `segmentBodyThinning` (%/mm body thinning, Theil–Sen over the body plateau),
  `segmentBodyThinningStability` (Spearman −1..1), `segmentCriticalArea` (cross-section at the rupture start,
  mm²), `segmentRuptureLength` (mm terminal cliff), `segmentHeadOvershoot` (% startup bulge), and
  `segmentRuptures` (0/1 gate — the rupture/critical fields are NaN on segments that ended thick). The
  **body** is the plateau where the smoothed area stays within a ±band of `bodyLevel` — from where the
  ramp settles in (found via the early-overshoot-peak → sustained-in-band scan) to where it leaves the band
  before the cliff — and the taper is fit there; validated on the 120 real segments to be robust to its own
  parameters (Spearman 0.99 to the band width, 0.998 to the smoothing), while faithfully representing the
  actual plateau. The rupture start is the derivative cliff top; a single-point "sharpness" was rejected as
  smoothing-fragile. The features slot into every plot via the **Segment**
  selector group and `FEATURE_DISPLAY`; in the feature-vs-PLC **stepwise** view they are aggregated
  **per segment** (added to `SEGMENT_FEATURES`), so they can be compared per `rollerbandSpeed` level
  (e.g. does the cross-section at rupture, or the rupture rate, depend on belt speed?). The feature-vs-PLC
  run table now tolerates per-feature NaN so a non-rupturing segment still contributes its taper. A
  per-profile **`segmentSection`** flag (1 body / 2 rupture / 3 the overshoot-peak band; the start ramp and
  the body↔rupture shoulder are NaN, since no feature uses them as a whole) is also set — an **all-points
  heat-map feature** that shows *exactly* the regions the features are computed over, for debugging. The
  heat-map feature selector was regrouped so the many features
  fit: segment features are laid out by **phase** (startup / body / rupture / runs / flags) via the new
  `FEATURE_UI` map (decoupled from the colour groups, so each keeps its own clim), the PLC channels are
  **packed two per row** with short labels, and each row's button pitch is sized to its labels. New
  `profileData` fields (auto-persist via the columnar
  cache). **Reprocess** to populate them.
- **`pipePressureDifference` derived PLC channel** (`pressurePipeStart - pressurePipeEnd`). A computed
  `profileData` `@property` (like `isNotFlat`), so it needs **no cache slot and no reprocess** — it reads
  the already-cached pipe pressures. Registered as a PLC channel via the new `plcData.ALL_PLC_COLUMNS`
  (raw `PLC_COLUMNS` + `DERIVED_PLC_COLUMNS`), which now feeds `FEATURE_DISPLAY`, the selector's `PLC`
  group, and the `dataAnalysis.py` plot cells — so it appears in the **3D heat-map**, **feature-vs-time**,
  and **both feature-vs-PLC** views (plus the stepwise cell's y-features). `PLC_COLUMNS` alone still drives
  CSV parsing (the derived name is not a log column). `profilePointsClass.py` + `plcData.py` +
  `profile3Dplotting.py` + `dataAnalysis.py`. Also hardened `featurePlcTrends._binned_trend` against an
  **all-NaN x-subject** (no finite pairs → `np.quantile` used to raise) — now returns an empty trend, so
  putting an unset subject on the continuous x-axis no longer crashes.
- **Feature-vs-PLC continuous view: any subject on either axis.** The `kind="continuous"` cell now
  offers a **shared pool of all features + every PLC channel on both axes** — a single-select x-picker and
  a multi-select y-panel — so you can plot feature-vs-channel, channel-vs-channel, or feature-vs-feature
  (e.g. torque vs pressure). Both selectors are **category-grouped** (Geometry / Segment / PLC / Other);
  the x-panel enforces single-select across its groups (`_on_xpick`, re-entrancy-guarded). `_render` now
  sources x from `self._phys[xkey]` for continuous (was the channel-only `self._chan`). Discrete channels
  are included — they render as vertical stripes in the hexbin (the stepwise cell remains the richer view
  for discrete x). The stepwise cell is unchanged. Grouping is factored into a shared
  `profile3Dplotting.group_by_category(keys)` reused by `featureComparison` and `featurePlcTrends`.
  `featurePlcTrends.py` + `dataAnalysis.py` (continuous cell now passes `DEFAULT_FEATURES` + `PLC_COLUMNS`).
- **Feature-vs-time comparison plot: grouped, colour-matched selector + optional initial smoothing.**
  `compare_features` now lays its left panel out **by category** (Geometry / Segment / PLC / Other,
  sharing `profile3Dplotting.SELECTOR_CATEGORIES` with the 3D heat-map) under a bold header per group,
  and **tints each "show" checkbox with its curve's colour** so the panel maps visually to the plot.
  Curves are drawn thicker (`lw` 1.0 → 2.0) and the whole panel is inset from the left edge, fixing the
  clipped checkboxes. New `initial_smooth` + `smooth_window_init` args open chosen curves **pre-smoothed**
  (the `dataAnalysis.py` cell now opens showing only the smoothed `printHeadTorque`); `PLC_FEATURES` moved
  to the config cell so either feature-vs-PLC cell runs standalone. `_SELECTOR_CATEGORIES` promoted to
  public `SELECTOR_CATEGORIES`. `featureComparison.py` + `dataAnalysis.py`; no cache change.
  - **Follow-ups:** the cell now offers **all features + every PLC channel** (`DEFAULT_FEATURES` +
    `PLC_COLUMNS`, grouped); when **exactly one curve is shown it is drawn in its real units** on a
    self-scaled y-axis (labelled with the feature's unit) instead of the normalised 0-1 overlay
    (`_apply_display`, driven by every show/smooth/window change); the checkbox tick-boxes are bigger
    (`s` 60 → 90); and the "smooth"/"show" column headers are spaced apart so they no longer collide.
- **Unified 3D heat-map with automatic point-set switching.** `plot_feature_heatmap` now **prebuilds one
  point cloud per point set** (`_build_one_cloud`) and swaps the visible one when the active feature
  changes (`_feature_pointset` / `_ALL_POINT_FEATURES`): filament geometry + PLC channels colour the
  **filament** points, while `defectLength` and the `isSegment` / `isNotFlat` flags (which live on
  floor/gap profiles) colour **all** points. Switching within a point set is instant (repoint the
  mapper); crossing point sets swaps which cloud is drawn (filament-only ↔ all) while keeping the camera,
  with a single shared colour bar re-tied to the active cloud (`add_scalar_bar(mapper=…)`). The three
  separate heat-map cells (main / defect / flags) collapse into **one** `dataAnalysis.py` cell listing
  every feature; the per-call `category` argument is gone. The **feature buttons are grouped** in a
  single left column under shadowed category headers — Geometry / Segment / PLC (/ Other), via
  `SELECTOR_CATEGORIES` — and **paired measures** (the two features sharing a FEATURE_DISPLAY colour
  group, e.g. `area` + `shoelaceArea`) sit **side by side on one row** to save height; the default 3D
  window is enlarged so the panel fits. `profile3Dplotting.py` only; no cache change.
- **Cleaned segment structure in a dedicated `isSegment` flag (was overloaded onto `isFlat`).** New
  per-profile `profileData.isSegment` (cached) holds the morphologically-cleaned "part of a real filament
  segment" result, so `isFlat` stays a faithful raw floorMask summary (`isFlat == floorMask.all()`) and
  the two concepts are separate. `clean_flat_runs` now writes `isSegment` (starting from `~isFlat`),
  leaving `isFlat` untouched; `measure_run_lengths`, `measure_filament_volume`, and `featurePlcTrends`'
  run table key off the new `_segment_mask` (the cleaned `isSegment`). The 3D flat/gap highlight
  (`plot()`'s `flat_colour` / `get_profile_points_for_plot(want_flat)`)
  now marks gaps by `~isSegment`. **View the flags in the heat map**: `isSegment` and `isNotFlat` (a
  derived property = inverse of `isFlat`, so both read 1 = filament and share the colour) are 0/1
  heat-map features (share a 0-1 colour group), shown over **all** points in the unified heat-map (see
  above) so bridged floor-only gaps are visible and the cleanup is inspectable. **Reprocess to populate
  `isSegment`.**
- **Morphological cleanup of the filament run structure (`clean_flat_runs`).** New step in
  `profileProcessingAlgorithms.py`, run in `profileProcessing.main()` after the PLC join and **before**
  `measure_filament_volume` / `measure_run_lengths`, that de-noises the segment/defect runs the
  categorisation produces: it **bridges** gaps shorter than `SEGMENT_MERGE_GAP_MM = 5 mm` (flanked by
  segment — a single stray flat profile no longer splits a segment) and then **drops** segments shorter
  than `MIN_SEGMENT_LENGTH_MM = 10 mm` (isolated non-flat blips). Bridging first, so a real segment split
  by a tiny gap is rejoined before the length test. Result stored in `isSegment` (see above); `floorMask`
  and the per-profile geometry are unchanged. Effect on Exp1: **182 → 120 filament segments**, and the
  per-speed counts match a visual count (e.g. rollerbandSpeed 0.16: 52 → 27, 0.14: 29 → 18). **Reprocess
  (`python profileProcessing.py`) to apply** — `isSegment`/`segmentVolume`/`sliceVolume`/`segmentLength`/
  `defectLength` in the cache change. Uses physical distances (`profile_advance_distances`), so it must
  run post-join.
- **Feature-vs-PLC correlation plot (`featurePlcTrends.plot_feature_plc_trends`).** New matplotlib
  module putting a PLC channel on x and per-profile feature(s) on y, to see whether a geometry feature
  tracks a machine input. Built for one channel family at a time via a `kind` argument, so it opens as
  **two `dataAnalysis.py` cells**: `kind="stepwise"` for the discrete/setpoint channels
  (`STEPWISE_CHANNELS` = `rollerbandSpeed`, `printHeadMixxingSpeed`, the two viscotec pumps) and
  `kind="continuous"` for the analogue signals (`CONTINUOUS_CHANNELS` = `pressurePrintHead`,
  `printHeadTorque`, `pressurePipeEnd`, `pressurePipeStart`); `mortarPumpFlow` and `rollerbandHeight`
  are omitted. One feature shown → the rich single-feature view in real units — a **box or violin** per
  level (stepwise; a **box/violin shape radio**) or a **hexbin density + central-per-quantile-bin trend
  + spread band** (continuous) — with a **Spearman r**; two or more → each collapses to one **normalised
  0–1** central±band trend line, with each feature's r in the legend. A **median/mean radio** switches
  the central statistic everywhere (median+IQR ↔ mean+std) and, in the single stepwise view, moves the
  central line on the box/violin. Live `CheckButtons` toggle features and a `RadioButtons` list picks
  the x-channel; **constant channels are force-shown** (the viscotec pumps read 0 in the current cache),
  and a constant channel's Spearman shows `n/a`. Offered features are the per-profile geometry measures
  plus the broadcast segment/defect aggregates (`segmentVolume`/`segmentLength`/`defectLength`). In the
  **stepwise** view these `RUN_FEATURES` are aggregated **per run** (one datapoint per segment/defect,
  via `_contiguous_runs` on the full profile list), not per profile — fixing the profile-count weighting
  — with, per level: an **`n=<count>` annotation** above every level, the box/violin drawn only where a
  level has **> 3** runs (`MIN_RUNS_FOR_BOX`) else the count alone, and runs **excluded** when longer
  than **0.5 m** (`MAX_RUN_LENGTH_MM`) or when they **span more than one level** of the active channel.
  The stepwise **x-axis is fixed** to the channel's full level set (stable across feature switches /
  empty levels). Idle profiles (`rollerbandSpeed == 0`) are excluded. Reuses `featureComparison`'s
  `_feature_values`/`_scale_range`/`_normalise` and `FEATURE_DISPLAY` (Spearman via `scipy.stats`, guarded
  for constant inputs). Needs a GUI backend (like `compare_features`). No pipeline/cache change.
- **Filament-segment length + pure-floor defect length (mm heat-map features).** New
  `measure_run_lengths()` in `profileProcessingAlgorithms.py` sums the along-path advance
  (`profile_advance_distances`) over each maximal run of like profiles and broadcasts the total onto
  every profile in the run: `segmentLength` on a filament segment (run of non-flat profiles) and
  `defectLength` on a pure-floor gap (run of flat, no-filament profiles). Both are stored in distance
  units and shown in **mm** (factor 0.01), each its own heat-map colour group. Runs in
  `profileProcessing.main()` after the PLC join (needs `rollerbandSpeed` for physical distances), next
  to `measure_filament_volume`. `segmentLength` is selectable in the filament heat-map; because
  `defectLength` lives on flat profiles (which have no filament points), `plot_feature_heatmap` gained
  a `category` argument ("profile" default / "floor") and a new `dataAnalysis.py` cell colours the
  floor points by `defectLength`. Reprocess to populate the new fields.
- **Live colour-scale modes for the feature heat-map.** `plot_feature_heatmap` gained a second radio
  group (bottom-right corner) that sets the active feature's colour scale in real time — **linear**
  (full min–max, default, unchanged), **log** (`LookupTable.log_scale`; range from the smallest
  positive value, falling back to linear for a feature with no positive values), **clip** (2–98th
  percentile over the *distinct* per-segment values, so one outlier segment saturates instead of
  squashing the rest — size-unbiased), and **rank** (dense rank 0–1, tie-safe so a profile's points
  stay one colour). Fixes a single large `segmentVolume` making the smaller segments indistinguishable.
  Each mode is precomputed per feature in `_build_feature_cloud` (a `__rank` companion array + a
  per-mode clim map) and applied by the new `_apply_scale`; the colour-bar label announces the mode.
  All in `profile3Dplotting.py`; no cache/pipeline change.
- **Filament-segment volume (two measures, cm³ heat-map features).** New `measure_filament_volume()`
  in `profileProcessingAlgorithms.py` integrates each profile's cross-section (`shoelaceArea`) along the
  print path over each **filament segment** — a run of consecutive non-flat profiles bounded by flat,
  pure-floor profiles (`isFlat`). It sets two per-profile fields (native units area-unit×distance-unit;
  `FEATURE_DISPLAY` converts by `1e-9` to **cm³**): `segmentVolume` (the segment's total, `Σ shoelaceArea
  × inter-profile advance`, broadcast onto every profile in the run so a segment reads as one colour) and
  `sliceVolume` (each profile's own slab `shoelaceArea × its gap`, so the heat-map shows variation along a
  filament). Both are selectable heat-map features, each in its own colour group (a segment total is
  ~10²–10³× a single slice, so they don't share a `clim`). It runs in `profileProcessing.main()` **after**
  the PLC join (it needs `rollerbandSpeed` for the physical inter-profile distances) rather than inside
  `process_profiles`. The distance helper `profile_advance_distances` (with `METERS_TO_PROFILE_UNITS` /
  `UNIFORM_PROFILE_DISTANCE`) moved from `profile3Dplotting.py` to `profileProcessingAlgorithms.py` so both
  the 3D layout and the volume step share it (no plotting→processing back-edge, no duplication); the layout
  imports it back and is unchanged. Reprocess to populate the new fields.
- **Store the leveling transform so the before/after overlay needs no raw reload.**
  `rotate_and_shift_uniform` now returns its uniform `(angle, offset)`, `process_profiles` passes it
  out, and `profileProcessing` saves it on the cache as `level_angle`/`level_offset`. The new
  `unlevel_profiles()` inverts that transform to reconstruct each profile's pre-leveling x/z exactly
  (the transform is uniform, applied first, and the only x/z mutator), so `dataAnalysis` builds the
  grey "before" overlay from `processed` alone — the multi-minute second load of the raw file is
  gone (with a fallback to the old raw-slice load for caches predating the attrs). Reprocess to
  populate them.
- **Optional voxel downsampling for the 3D clouds.** `plottingClass(profiles, voxel_size=...)` keeps
  one point per `voxel_size`-cubed voxel (profile units; `None` = off, default) via a new
  `_maybe_voxel` helper (`np.unique` on binned coords + `PolyData.extract_points`, which carries the
  heat-map's per-feature scalar arrays along). Cuts the point count/overdraw so the now-densely-spaced
  layout stays responsive on large sets; composes with `profile_step`/`point_step`. Wired into
  `dataAnalysis.py` via a `VOXEL_SIZE` knob. (A `points_gaussian` splat mapper was evaluated too but
  renders invisibly with solid-colour clouds in this PyVista/VTK, so it was not included.)
- **Central dataset config.** New `datasetConfig.py` holds the active experiment's `RAW_FILE` /
  `PLC_FILE` (and the derived `PROCESSED_FILE`) in one place, imported by `profileProcessing.py` and
  `dataAnalysis.py` so their paths can't drift; other datasets are kept as commented blocks for a
  one-line switch. Switched the active dataset to Exp1 (velocity alterations).
- **Interactive feature-comparison plot.** New `featureComparison.py` (`compare_features`, backed by
  a `FeatureComparisonPlot` class) overlays several per-profile features (geometry measures and/or
  joined PLC channels) as time series on one matplotlib axis, each robustly normalised to 0–1 by
  percentile clipping (`clip_percentile`, default 1–99) so an outlier spike doesn't flatten the
  curve. Each legend entry shows both `scale[lo–hi unit]` (the range that maps to 0→1) and
  `true[min–max]` (the real extremes, so a clipped outlier is visible as `true max` ≫ `scale hi`),
  and every feature's colour stays in the legend regardless of visibility (bold text marks the
  currently-shown curves). Left-panel checkboxes toggle each curve ("show") and moving-average-smooth
  selected curves ("smooth", NaN-aware, fixed scale so the legend doesn't shift), with a slider
  setting the smoothing window. The x-axis is time-from-start (from `arrivalTime`). Reuses
  `FEATURE_DISPLAY` for units; new `dataAnalysis.py` cell. Needs a GUI backend for interactivity (as
  with the PyVista window).
- **PLC machine-log join by timestamp.** New `plcData.py` loads the machine PLC log
  (`waterContenExp2PLC.csv`) — parsing Windows FILETIME → Unix, correcting the PLC clock offset
  (`PLC_CLOCK_OFFSET_S = 564 s`) — into a staging `PlcLog`, and `join_plc_to_profiles()` attaches
  the **nearest-in-time** PLC sample to each profile. The two streams run at different rates
  (~226 Hz profiles vs 50 Hz PLC), so the join is by absolute time, not index: profiles carry a new
  `arrivalTime` field (mapped from the raw sensor `arrival_time` in `load_profiles`) and the 10 PLC
  channels become flat `profileData` fields, auto-persisted by the generic I/O and selectable as
  heat-map features (each its own colour range). Profiles outside the streams' mutual overlap are
  dropped; `profileProcessing` records the surviving raw span as `raw_start`/`raw_end` file attrs
  (read via the new `read_file_attrs()`), so `dataAnalysis` loads the matching raw slice
  automatically. Runs in `profileProcessing.main` after the geometry pipeline (full range by
  default); reprocess to populate.
- **Robust bead height (two measures).** `measure_bead_height()` in `profileProcessingAlgorithms.py`
  sets `profileData.beadHeight` (95th percentile, `HEIGHT_PERCENTILE`, of the bead points' z) and
  `beadHeightSmooth` (max of a median-smoothed profile, `MEDIAN_SMOOTH_WINDOW`) above the shared
  `z = 0` median floor — both robust to outlier/noise spikes, unlike a raw max, and cross-checking.
  NaN for flat profiles. Runs in `process_profiles` and both are selectable heat-map features.
  Reprocess to populate.
- **Interactive bead feature heat-map.** New `plottingClass.plot_feature_heatmap()` in
  `profile3Dplotting.py` colours the bead cloud by a per-profile scalar (`beadWidth`, `width`,
  `area`, `shoelaceArea`) and adds a left-edge button panel to switch the active feature live.
  Every feature is attached to the cloud as its own point-data array, so a click only repoints
  the mapper and rescales the colour bar (per-feature `clim`) — no recompute. Bead points only
  (`~floorMask`); flat profiles drop out and NaN values render grey. Interactive window only;
  new `dataAnalysis.py` cell.
- **Bead cross-sectional area (two methods).** New `measure_bead_area()` in
  `profileProcessingAlgorithms.py` measures the bead's cross-section over the shared `z = 0`
  median floor (from `rotate_and_shift_uniform`, not each profile's own fit), across the bead
  span from `floorMask`. Two independent numerical schemes cross-check each other: Simpson
  integration → `profileData.area`, shoelace polygon → `profileData.shoelaceArea` (they agree to
  ~0.02% on typical beads). NaN for flat profiles. Runs in `process_profiles` and is cached via
  the generic I/O. Reprocess to populate the new fields.
- **Bead-edge width method + dual-method width visualisation.** New `width_from_bead_edges()`
  measures bead width directly as the x-span between the outer (min-x / max-x) bead points using
  `floorMask`, stored in `profileData.beadWidth` / `beadWidthIdx`. Both width methods now run in
  `process_profiles`: the slope-peak method (`find_smooth_slope` + `width_from_smoothed_slope` →
  `peaks`/`width`) and the new bead-edge method. Plotting gained a `"beadWidthPoints"` subject and
  a `spheres` argument (`plottingClass.plot` can render enlarged sphere markers), and a new
  `dataAnalysis.py` cell shows both methods' chosen points (slope-peak red, bead-edge blue).
  Reprocess to populate the new fields.
- **Floor vs profile point categorization.** `categorize_floor_points()` in
  `profileProcessingAlgorithms.py` sets a per-point boolean `floorMask` on each profile
  (`True` = floor, else bead point) by absolute-height threshold (`FLOOR_POINT_THRESHOLD`
  = 20). Non-destructive and vectorised (superseding the older `find_border_points`). Runs
  in `process_profiles` and is cached (auto-persisted by the
  generic I/O). Plotting gained a `category="floor"|"profile"` argument
  (`plottingClass.plot` / `get_profile_points_for_plot`) to draw only points of a category;
  `dataAnalysis.py` has cells for a floor/bead two-colour view and a bead-only view.
- **Positional prior for floor/bead categorization.** New `position_height_penalty()` adds a
  per-point height penalty that is 0 within a central plateau (`BEAD_CENTER_HALFWIDTH` = 0.4 of
  the half-width) and ramps linearly to `EDGE_HEIGHT_PENALTY` (400 z-units) at the profile
  edges. It is added to both the seed threshold (`categorize_floor_points`) and the grow
  threshold (`grow_profile_points`). Because the printed bead sits in the middle of the scan,
  this makes points near the edges need more height to be classed as bead, suppressing raised
  edge floor (notably the right side, which sits ~1.3 mm up) that was being mislabelled bead.
  On a 1000-profile slice, profiles with a false right-edge bead dropped 115 → 67 while the
  central bead was untouched (129068 centre points unchanged, ~3.7% fewer bead points overall).
  The hysteresis / gap-fill logic is unchanged — only the thresholds became position-aware.
  Reprocess required.
- **Per-profile floor-fit categorization option.** `categorize_floor_points` and
  `grow_profile_points` gained `use_profile_baseline` (default `False` = the existing uniform
  median-levelled height). When `True`, floor/bead thresholds are applied to each point's height
  above its OWN floor fit, `z - (m*x + b)` (via `_categorization_height`), so a profile's floor
  sits at 0 regardless of its deviation from the dataset median. The stored `x`/`z` stay
  median-levelled (relative heights kept for visualisation); only the categorisation basis
  changes. `profileProcessing.py` exposes a `USE_PROFILE_BASELINE_CATEGORIZATION` toggle. On the
  example data it gives nearly identical results to the median basis — the uniform leveling
  already lands each profile within ~5 units of its own floor (residual `|b|` median 4.7) — so
  the median method is kept for comparison. Reprocess to apply.

### Changed
- **Slope-peak width now uses the outermost peaks (+ refactor).** `width_from_smoothed_slope`
  measures the width between the two OUTERMOST slope peaks (furthest-left/right flanks) instead of
  bailing to `NaN` whenever there weren't exactly two peaks — profiles with intermediate peaks now
  get a width (coverage 123 → 257 of 300 on a test slice; the two-peak results are unchanged).
  `peaks` now holds just those two width-defining points so the markers plot. Also refactored:
  magic numbers lifted to named constants (`HEIGHT_SMOOTH_WINDOWS`, `SLOPE_SMOOTH_WINDOWS`,
  `SLOPE_PEAK_MIN_HEIGHT` / `SLOPE_PEAK_MIN_DISTANCE`), the smoothing cascade looped, the dead
  unused `ySlope` computation dropped, and type hints/docstrings added.
- **Flat detection is now floor-based.** `flag_flat_profiles` flags a profile flat when the
  categorisation found no bead points (every point is floor, via `floorMask`), replacing the
  straight-line RMS-residual test as the default; the old method is kept behind
  `use_line_fit=True` (with a `max_bead_points` tolerance, default 0). In floor-based mode
  `flatness` is left None, so `load_profiles` preserves the cached `isFlat` (no load change). Now
  run in the `process_profiles` pipeline after the grow step — reprocess to populate `isFlat`.
- **Floor baseline fit cached, reused for plotting.** `rotate_and_shift_uniform` now stores
  each profile's floor fit in the (previously unused) `profileData.m`/`.b` fields (the
  intercept is carried through the final shift). `line_points_from_floorSides`
  (`profile3Dplotting.py`) reads those instead of refitting via
  `get_baseline_from_profileBorder`, so the baseline layer no longer re-runs the fit on
  every plot; the drawn line is numerically identical (~1e-11). `m`/`b` are auto-saved in
  the processed cache — reprocess to populate them; a profile with no stored fit falls back
  to a flat line at z = 0.
- **Robust floor baseline fit.** `get_baseline_from_profileBorder` now fits the floor with
  an iterative lower-envelope (clip points above the fit down, refit, repeat) instead of
  ordinary least squares. This ignores the curled-up paper edge (whose raised border points
  biased the old fit high and over-shifted every profile down) and any bead intruding into
  the border, so the `LSerror>50` two-sided fallback was removed. Cuts the median shift by
  ~8 units (~0.08 mm); reprocess required.
- **`dataAnalysis.py` is now a cell-based (`# %%`) plot workbench.** Runs cell-by-cell in
  VS Code's Interactive Window / Jupyter (or as a plain script) with a native PyVista
  window. Cells: load raw ("before") and the processed cache ("after") — both from files,
  no processing on this path; 3D raw, 3D processed, and a raw/processed overlay (guarded
  by an assert that the two line up). Dropped the old broken commented legacy block.
  `plottingClass` and the loaders are reused unchanged.
- **Split `profilePointsClass` into data model + algorithms.** `profilePointsClass.py`
  now holds only the `profileData` dataclass (a pure, dependency-free data model). The
  processing functions (rotate/level/smooth/width/flatness/borders + `moving_average`,
  `get_baseline_from_profileBorder`, `FLATNESS_RMS_THRESHOLD`) moved to a new
  `profileProcessingAlgorithms.py`, which imports only `profilePointsClass`. The
  `process_profiles` pipeline moved into the `profileProcessing.py` entry point. Import
  sites updated (`profileLoading`, `profile3Dplotting`, `profileProcessing`);
  `import scipy.signal` added so `find_peaks` no longer relies on side-effect imports.
- **Process a profile range.** `profileProcessing.py` now takes `START_PROFILE` /
  `END_PROFILE` (index range, END exclusive) instead of `MAX_PROFILES`, and validates
  the range against a fast `count_profiles()` peek first — an out-of-range start or
  empty range fails in <1 s (before the slow load), and an over-large end is clamped
  with a warning. `load_profiles(fileName, start, end)` reads only the requested slice,
  so processing a small part is ~1 s instead of ~19 s.
- **Unified profile I/O.** Replaced `load_hdf5_profiles`, `load_processed_profiles`
  and `save_processed_profiles` with one generic pair in `profileLoading.py`:
  `save_profiles()` writes whichever `profileData` fields are set (arrays → datasets,
  scalars → attributes; bulky intermediates skipped) and `load_profiles()` restores
  whichever are present, ignoring foreign keys — so it reads both processed caches and
  raw acquisition files (taking only `x`/`z` from the latter). Call sites in
  `profileProcessing.py` and `dataAnalysis.py` updated.
- **Separated processing from plotting** to make re-plotting fast. Processing now
  runs once via the new `profileProcessing.py`, which writes a small processed-HDF5
  cache; `dataAnalysis.py` is now a plot-only entry point that loads that
  cache. On a 2000-profile slice the re-plot loop dropped from ~34 s to ~1.7 s
  (cache is ~30 MB vs ~810 MB raw; load ~1 s vs ~19 s; plot ~0.65 s vs ~14.7 s).
- **Batched 3D plotting**: `plottingClass.add_3d_points_to_plot` now merges all
  profiles into a single PyVista actor per `plot()` call instead of one actor per
  profile. Rendered output is unchanged. `add_lines_to_plot` (the `"baseline"` layer)
  was likewise batched into one `line_segments_from_points` mesh — it had kept the
  per-line `add_mesh` anti-pattern, making the baseline layer ~103 s for 7151 profiles;
  now ~0.5 s.
- **Optional plot subsampling**: `plottingClass.plot` / `get_profile_points_for_plot`
  gained `profile_step` / `point_step` (default 1 = unchanged) to decimate the dense
  "profile" cloud so interaction stays smooth on large datasets. The full example
  dataset is ~37M points; `dataAnalysis.py` defaults to `(3, 2)` ≈ 6M.
- Renamed the wire-format dataclass `ProfileData` → `ProfileDataRaw` in
  `rawProfileUdpCapturing.py` to remove the name collision with the analysis `profileData`
  (`profilePointsClass.py`). All references within the module were updated;
  behaviour and the HDF5 schema are unchanged.

### Fixed
- `find_smooth_slope` / `width_from_smoothed_slope` used `return` inside their
  per-profile loop, so the **whole** pass aborted at the first profile with `< 10`
  points. Changed to `continue` so only that profile is skipped. *Behaviour change:*
  profiles after a too-short one are now processed/measured (previously left
  untouched). Width results on a representative 2000-profile slice were unchanged
  (no early short profile there); the round-trip through the cache is identical.

### Added
- **Flatness detection.** New `flag_flat_profiles()` in `profilePointsClass.py` sets
  `isFlat` (bool) and `flatness` (the RMS residual of a straight-line fit to the whole
  profile) on each `profileData`; a flat substrate fits a line (small residual) while a
  bead deviates (large residual). `FLATNESS_RMS_THRESHOLD = 250` sits in the valley of
  the bimodal distribution (flat mode < ~200, beaded mode > ~500); this catches small
  beads ramping up just after a flat run, which an earlier value of 400 mislabelled as
  flat. Added to the `process_profiles` pipeline and persisted in the cache. On the
  example dataset 15% of profiles are flat. `load_profiles` re-derives `isFlat` from
  the cached (threshold-independent) `flatness`, so the threshold can be tuned without
  reprocessing. The border `LSerror` was evaluated and rejected — it does not separate
  flat from beaded.
- **Flat profiles drawn red.** `plottingClass.plot` gained `flat_colour`: when set,
  `isFlat` profiles use it and the rest use `colour`. `dataAnalysis.py` passes
  `flat_colour='red'`.
- Processing pipeline + processed cache:
  - `process_profiles()` in `profilePointsClass.py` — runs the pipeline
    (rotate → level → smooth → width → flatness) in order and returns the list.
  - Processed HDF5 cache written via `save_profiles()` (`profile_NNNNNN` groups with
    `x`/`z`/`peaks` datasets and `name`/`width`/`isFlat`/`flatness`/`profileNumber`
    attributes; file attrs `kind`, `source_file`).
  - `profileProcessing.py` — process entry point (raw → process → cache).
- Project documentation and scaffolding (no runtime code changed):
  - `README.md` — project overview, quickstart, data flow, documentation map.
  - `ARCHITECTURE.md` — components, module dependency graph, execution flows,
    coordinate convention, HDF5 schema, and a known-technical-debt register.
  - `CLAUDE.md` — coding standards and conventions for future AI/human sessions.
  - `TODO.md` — prioritised backlog of suggested (not-yet-applied) improvements.
  - `CHANGELOG.md` — this file.
  - `requirements.txt` — runtime dependencies derived from the source imports.
  - `.gitignore` — Python, editor, and project data/output exclusions.

### Notes
- The documentation/scaffolding files above were added without touching runtime code;
  remaining identified issues (e.g. the `.y`/`.z` mismatch in dormant registration
  code, wildcard imports, magic constants) are catalogued in `TODO.md`.
