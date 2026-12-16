# TODO / Backlog

The single home for **suggested** improvements. Nothing here has been applied yet —
this pass was documentation-only and behaviour-preserving. Work top-down; move
completed items to [CHANGELOG.md](CHANGELOG.md). Add newly discovered debt here.

Priorities: **P1** = correctness / blocks future work · **P2** = maintainability ·
**P3** = polish / nice-to-have.

---

## P1 — Correctness (do before relying on the affected code)

- [x] ~~**Fix `.y` → `.z` in the registration path.**~~ Closed without a fix (2026-12-12):
      `profileRegistration.py` (`generateJoinedProfile`, `translateInX`, `registerAndShiftProfiles`) reads a
      `.y` field that `profileData` no longer has, but the module is superseded by `sensorMerge.py` (one rigid
      transform per run instead of a fit per profile) and was moved to `old/` on the user's word. It stays
      there untouched, for reference.
- [x] ~~**Resolve the `ProfileData` / `profileData` name collision.**~~ Done — the
      wire-format class in `rawProfileUdpCapturing.py` was renamed to `ProfileDataRaw`. See
      [CHANGELOG.md](CHANGELOG.md).

## Multi-material extension (in progress — 2026-09-30 clay/water/VMA campaign)

Step-by-step work; done so far: the run registry (`datasetConfig.py`), reading the new captures (centre
sensor selection, PLC columns by name, PLC clock-offset estimate), the shared speed-level definition
(`plateau_levels`), the deposition speed (stored per profile; the per-speed plots group by it and use
printing profiles only), loading several runs as one list (`load_runs`, `ACTIVE_RUNS`; the 2D analysis
plots take them), the heat-map run switch (every run prebuilt, one shown at a time), and "compare by
material / run" in the 2D plots. That completes the planned steps for the seven W/C 1.375 runs; still
ahead: the analysis of the W/C 2 runs (Exp4, Exp5 and Exp6_2 are processed since 2026-12-12, one laser and
three-sensor twin; Exp5_2 and Exp6 have no cache yet) and Exp1Weird. Open items found along the way:

- [ ] **Compare views: things left simple.** (a) Speed levels that differ slightly between runs sit
      next to each other on the stepwise axis (0.12 / 0.13 / 0.14 m/s) — the materials were not all run
      at the same speeds, so a group's line or bars skip the levels it never ran. (b) The box-plot
      panels share the y-axis including outliers, so one run with blobs (Exp2Good1) squeezes the others;
      zoom, or use the overlay. (c) With seven runs the grouped rate bars only carry n, not the value.
      (d) Comparing against VMA % directly (material on the x-axis at a fixed speed) is not offered;
      it would suit the W/C 2 runs, whose speeds barely overlap these.

- [ ] **Heat-map memory with many runs.** The seven W/C 1.375 runs at the workbench density hold 2.6 GB
      of clouds, plus about 0.3 GB of graphics memory for every run looked at with an all-points feature
      (up to ~4.8 GB if all seven are). The all-points clouds are 85 % of the points and serve 8 of the
      41 features. Options if this gets tight, cheapest first: thin the points in the cell
      (`POINT_STEP` / `PROFILE_STEP`); single-precision coordinates (−12 of 44 bytes per point, but
      ~100 of 1.1 million pixels shift by a shade); build a run's all-points cloud only when one of those
      features is first selected. Releasing a hidden cloud's graphics resources was tried: it returns
      only a quarter of that memory and doubles the time to come back.
- [ ] **The first look at a run in the heat map is not instant** (≈ 150 ms on the filament view, ≈ 700 ms
      on the all-points view: its buffers are uploaded then); every later switch is. Drawing every run
      once at start-up would remove it, at the cost of the graphics memory above for all runs.
- [ ] **Heat-map selector label widths are estimated per character** (`_SELECTOR_CHAR_PX` = 11 px), which
      is slightly too narrow for labels with wide letters (`mixSpeed` touches its neighbour). The run
      labels use 13 px; the feature rows were left as they are.
- [ ] **Show the continuous zone per speed** (`isContinuousZone`, 2026-12). Decided to wait: options are a
      shading of the stepwise plot behind the speed levels (darker = larger continuous share) and a per-speed
      value "continuous share of the printed length" (e.g. drawn like the break features, per belt piece).
      Since 2026-12-08 the rupturing start speed marks where the zone changes (dashed line + shaded interval), the
      stepwise plot has `filamentShare` (% of the belt covered by filament, per speed level), and
      `FeaturePlcPlot._breaking_share` holds the zone share per level; showing that zone share is still open.
- [ ] **Three-sensor merge — the plan of 2026-12-12 is finished; refinements left open** (see
      ARCHITECTURE.md §4.1 "Three sensors"). Done: step 0 (`regressionCheck.py reprocess`), step 1 (side sensors read, paired by
      frame counter, aligned with one rigid transform per run; 2D cross-section viewer, 3D three-cloud view,
      `--check-sensors`), step 2 (`merge_profile` / `merge_profiles`: the merged outline, in memory — in
      the viewer and in a cell with the run's numbers) and the code of step 3 (the three-sensor twin: key
      `<run>_3L`, the merge as one more pipeline step, its own cache `<raw>_processed3.h5`,
      `--compare-setups`), and step 4 (a twin in the preprocessing view: "by sensor" tick; the twin's own
      fields in the heat map and the 2D plots, offered by the cells when a twin is among the runs shown —
      `dataAnalysisSetup.sensor_features`). The seven twins are processed and checked (2026-12-12; numbers in the
      CHANGELOG), step 5 (the water/clay 2 runs Exp4, Exp5, Exp6_2 as the test on beads without undercut:
      merged area = top-down + 0.4 … 1.1 %; a side sensor dropping out handled) and step 6 (wrap-up; the legacy
      `profileRegistration.py` moved to `old/`). Still to be
      looked at in a live window (everything was checked off-screen): the viewer, the "by sensor" tick, the
      heat map's "Sensors: merge → values" button and its sub-panel, the dense selector panels of the 2D plots.
      Open points: (a) the underside of a lifted filament end — no sensor sees it (the
      side sensors see the floor under the tip); default: an upper bound, closed along the two sight lines;
      (b) the first ~15 profiles of a segment (an overhanging head), where the side views often cannot be
      used; default: the top-down outline there, flagged; (c) the frame pairing: the merge takes the
      whole frame nearest to each sensor's measured lag (left −1, right 0), but the true lag is a fraction of
      a frame and moves with the belt speed (left −1.0 … −0.65, right +0.30 … +0.47 frames), so the right
      sensor in particular sits half-way between two frames. To remove the remaining mismatch (0.06 / 0.09 mm
      on the bead top where the cross-section changes), interpolate each side sensor between its two
      neighbouring frames at the fractional lag — in its own raw frame, where a profile is one height per
      column — with the lag as a function of the belt speed. How much there is to gain is in the twin caches:
      `mergeMismatch` per belt-speed level (stepwise plot, group "Sensors") grows from about 0.05 mm at
      0.07–0.10 m/s to 0.10–0.13 mm at 0.20–0.22 m/s in all seven runs (95 % of the profiles below 0.1 →
      0.3–0.4 mm), while the merged / top-down area ratio has no speed trend — so the gain is less scatter at
      the hand-over, not another area. For that lag model: over the eight runs with a twin the measured lag
      follows `a + b / belt speed` — left about −0.1 … −0.4 frames − 0.06 … 0.09 / v, right about +0.6 frames −
      0.03 … 0.05 / v (v in m/s; rough, from the 0.04–0.08 m/s runs against the 0.07–0.22 m/s runs). Read as:
      `a` is the order in which the sensors are triggered (left a little before the centre, right about half a
      frame after), `b` the distance along the belt between the laser lines as the sensors see them (about
      0.4–0.5 mm for the left, 0.2–0.3 mm for the right). On a smooth continuous bead the measured lag is not
      well determined (Exp4, right sensor: −0.74 over the whole capture, −0.20 over the part inside the PLC
      log — one frame apart after rounding); harmless there, but a lag taken from the model instead of each
      run's own estimate would be the same for every run;
      (d) the remaining scale difference between the sensors (left 0.2 %, right 0.5 %) is not fitted — a
      fourth fit parameter would remove the small biases on tops and floor; (e) for future campaigns: scan a
      known object (a round bar or a step gauge on the belt) once per day with all three sensors, so the
      alignment and the scale can be checked without a print.
- [ ] **Three-sensor area: what the mass balance should show** (2026-12-10; test arguments for the
      computation with the two side sensors). **Results from the seven twin caches (2026-12-12)** — a twin's
      mass-balance table shows the merged area (`areaShoelace`) and the one-laser area (`areaTopDown`) side by
      side (since 2026-12-16 the mass-balance plot draws the same comparison: all runs, a twin with both
      setups). Expectation (1), the balance becomes the same at every belt speed: **partly**. One laser → twin,
      over the speed levels with at least 0.5 m of belt: Exp1Ok 104.1–110.4 → 95.4–101.9 %, Exp1Good
      100.1–105.4 → 94.6–97.1 %, Exp2Good1 100.2–113.5 → 94.4–105.6 %, Exp2Good2 104.3–126.1 → 94.9–114.5 %,
      Exp3Good1 101.4–111.5 → 94.5–100.5 %, Exp3Good2 100.1–109.6 → 93.2–99.2 %, Exp3Good3Inverse 81.5–113.7 →
      73.2–102.7 %. The spread gets smaller (Exp1Good 5 → 2.5 points, the Exp3 runs 10 → 6), but a rise with
      the belt speed stays (Exp3Good1 / Exp3Good2: about 94 % at 0.07–0.10 m/s, 99–100 % at 0.22 m/s), and
      single levels stay off as before (Exp2Good1 at 0.10, Exp2Good2 at 0.16 / 0.19, Exp3Good3Inverse at 0.11 m/s)
      — those are not area effects. What is left of the rise is not explained yet (candidates: what no sensor
      sees still counts as material — lifted ends, segment heads — and there is more of both once the filament
      ruptures; the belt speed or the pump flow at the higher levels). Expectation (2), it moves towards 100 %:
      **yes, and past it** — whole run 104–112 % → 93.8–101.6 %, typically 96–98 %. Expectation (3), the area
      shrinks where the top-down view hides most: **yes** — on the wide, flat beads of the water/clay 2 runs
      (hardly any undercut, floor contact on 96–98 % of the width) the merged area is the top-down area
      + 0.4 % (Exp4), + 0.5 % (Exp5), + 1.1 % (Exp6_2), against −6.5 … −8.5 % on the round beads. And those
      flat beads read 97.5 % / 97.2 % in the mass balance with ONE laser (Exp4, Exp5; Exp6_2 100.5 %) — the
      level the round beads reach only with three sensors. Still open from (1): the rise with the belt speed
      that is left. Background of the expectations: the top-down
      outline ends at 60–67 % of the bead height and everything below is filled
      as a straight column (up to about 11 % too much for an elliptical bead). Not testable there: May Exp1
      (one sensor) reads 86 %; that is not a field-of-view effect (the bead lies inside the field, nothing is
      missing, and a top-down view can only over-count) but three long gaps (424 of 958 mL) plus a steady
      deficit — likely the pump delivering less than logged; the belt speed could not be checked (no clean
      speed step in May).
- [ ] **Why May Exp1's mass balance does not close (86 %)** — open; investigated 2026-12-11. NOT the floor
      reference: the floor right beside the bead lies 0.05–0.25 mm below z = 0 in May and September alike, and
      measuring the area from that floor changes it by +0–1 % (May) and +0.4–1.7 % (September); the floor is
      bowed the same way in both (0.5 mm higher at x = ±30 mm than in the middle); the levelling values are
      ordinary (May -0.36°, 8.57 mm; September -0.29 … -0.79°, 9.17–9.43 mm). Lead: the pump. The pipe-start
      pressure is pinned at its top reading (16.000) for the whole May print, against 3.0–5.4 in September
      (pipe end 0.80–1.06 against 0.32–0.63); a screw pump delivers less against a higher pressure, so the real
      flow was probably below the logged 1.03 L/min. Over the run the balance rises from 83 % in the first
      90 s to 90–98 % later (leaving out the three long gaps), while the pipe-end and print-head pressures rise
      by about 30 %. To settle it: collect and weigh the pump output for that mix at this setting.
- [ ] **Exp2Good2 reads far above the other runs in the mass balance** (seen 2026-12-11): 121 % at 0.16 m/s and
      126 % at 0.19 m/s, whole run 112 %; the other September runs 104–107 %. Not looked into (thicker bead
      there, the pump, or the levelling of that run?). With the three-sensor area (2026-12-12) the two levels
      read 110 % and 114.5 % (whole run 101.6 %): about 11 points lower like every level, the gap to the other
      levels stays — so not an effect of the hidden undercut.
- [ ] **Rupturing start speed: the interval is the speed step of the experiments** (2026-12-08). W/C 1.375 VMA 0 %
      has no 0.11 m/s level, so it is only known to lie between 0.10 and 0.12; VMA 0.5 % rests on Exp2Good2
      alone (1.6 m of belt at 0.11 m/s). A narrower interval needs finer steps (0.005 m/s) or a slow ramp between
      0.09 and 0.13 m/s. May is evaluated on May Exp1 only (0.063 m/s; decided 2026-12-08): May Exp2 / Exp3 are
      set aside in the registry and are not to be pooled with it.
- [ ] **Keep or drop `breakFrequency`** (stepwise break feature, 2026-12): added next to `breakDensity` as
      "probably temporary" (`breakSpacing` was dropped 2026-12-04). To drop it: `BREAK_FEATURES`, `_cut_pieces`,
      `PLC_FEATURES`, `FEATURE_DISPLAY`, `SELECTOR_CATEGORIES`, `tests/test_break_features.py`, the docs.
- [ ] **Break features: open points from the 2026-12-08 review** (the last piece of each run is left out since
      then; `filamentShare` added as the measure that keeps falling with speed). (1) The count depends on the
      5 mm bridging of gaps: little in September, strongly in May Exp1 (0.16 m/s: 23 bridged beside 24 counted).
      (2) A run's first piece starts at a filament start: about 0.1 break too few, left as it is. (3) A level
      with one or two pieces is drawn too (since 2026-12-09), but its median cannot filter out an unusual piece;
      only the count strip says so (light bar). Decided 2026-12-08 / 09: the value of a level is the median of
      its ~1 m pieces; the pooled ◆ was removed.
- [ ] **Stepwise plot: the box at the highest level can be cut off at the right edge** (seen 2026-12-08,
      Exp3Good2, 0.22 m/s). The box width follows the gap between the levels that have a box (0.03 m/s there),
      the x-limits the narrowest gap between all levels (0.01 m/s) — `_draw_box_or_violin` / `_apply_fixed_xaxis`.
- [ ] **The heat-map window lags / sticks when dragged between monitors with different scaling** (here:
      laptop 125 %, external 4K 150 %; Intel + NVIDIA graphics). Measured off-screen, one resize of the window
      costs ≈ 50–80 ms (the corner-annotation feature title refits its font: ≈ 15–40 ms of that; the
      `ConfigureEvent` handler adds almost nothing), so the code is not the main cause — most likely Windows
      rescaling the window at the border, possibly also copying frames between the two graphics chips. Left as
      it is (2026-12). If it becomes a nuisance: open the window directly on a chosen screen (VTK
      `SetPosition` from the monitor rectangles, so no dragging is needed).

- [ ] **A values-only run still costs ~90 MB of RAM** (seven runs: 0.6 GB, 8.5 s), because every profile
      is a Python object with ~60 attributes. Fine for the seven runs; if all 16 registered runs are ever
      loaded at once, a table-shaped (one array per field) representation for the 2D plots would be the
      next step.

- [ ] **Channels other than the belt speed are judged by the part of a plateau that was scanned.**
      `channel_levels` judges them on their `depositionTime` alone, so a plateau whose last bead never reached
      the sensor counts with its scanned part only (the belt speed is judged on the merged scan + deposition
      readings, `deposition_levels`). Matters only if a run ends shortly after stepping a pump or the mixing
      speed; not the case in the ten runs.
- [ ] **A plateau that began before a capture's first deposition reading is judged by its observed part.**
      `deposition_levels` knows the belt-speed log only from the first deposition reading to the last scan.
      If the speed changes within the first 5 s after that first reading, the material laid down before
      the change counts as a transient even when the machine had held that speed for long. Not seen in the
      ten runs so far (every capture starts inside a long plateau or with the belt standing).

- [ ] **Why did the belt keep moving ~2 s after the logged stop in May?** With May's hand-measured 564 s
      (which the bead delay confirms: 0.50 m / 0.54 m against the measured 0.5 m) the profiles freeze 2.11 s
      (Exp1) and 2.18 s (Exp2) AFTER the logged belt stop; in September, with 659 s, the freeze coincides
      with the logged stop to within 0.05 s. So the belt-stop estimate (`estimate_plc_offset_error`) reads
      ~2 s low in May (562.2 s). Probably a difference in the PLC stop sequence between the two campaigns
      (the September logs show an explicit ramp-down) — worth confirming in the PLC program, because it
      decides whether the belt-stop estimate can be trusted on its own for a future day. Until then a new
      day's offset should be checked with both the belt stops and the bead delay
      (`python profileProcessing.py --check-alignment <keys>`).
- [ ] **Per-run spread of the belt-stop offset estimate on 2026-09-30.** Exp3Good1 (656.0 s) and Exp6_2
      (657.8 s) sit away from the day's 659.0 s median, Exp1Weird's estimate is far off, and Exp2Good2 has
      no belt stop to estimate from. The day's value is used for all of them; look at why if it matters.
      Exp3Good1's estimate is unstable: 656.0 s on the raw data (agreement 0.896, the lowest), 664.1 s on its
      processed cache — so `--check-alignment` reports CHECK for it (2026-12-07), while its bead delay (0.49 m at
      0.07 → 0.10 m/s) supports the 659 s used.
- [ ] **The automatic bead-delay check finds no step in the May runs.** `estimate_nozzle_distance` times only
      steps with continuous bead on both sides; May Exp1's only candidate (0.02 → 0.06 m/s) has a long gap
      where the new bead is measured, and May Exp2 / Exp3 never step the belt. The hand measurement of
      2026-11 (0.50 / 0.54 m) stands for May. In September only the first sweep step (0.07 → 0.10) qualifies:
      0.47–0.49 m in three runs, 0.62 m in Exp3Good2 (a rupture right at the arrival of the new bead). A run
      designed for the check would hold a slow speed, then step once while the bead is still continuous.
- [ ] **Findings of the per-run look at the seven W/C 1.375 runs (2026-11-23; thresholds deliberately left
      unchanged — one shared set for all materials for now).** All seven process cleanly and look
      physically sensible (mean area × belt speed is 98–111 % of the pump flow on nearly every plateau; beads
      are 13–14 mm high against the 2.5 mm filament threshold; the filament sits 4 mm off the scan centre,
      well inside the positional prior). The sensor geometry equals May's (566 points, 120 µm spacing,
      67 mm scan width), so the rules counted in POINTS mean the same; the scan rate is 164–166 Hz against
      226 Hz in May, so the rules counted in PROFILES reached 1.37× further in mm at the same belt speed
      (resolved 2026-12-07: the segment smoothing is now 3 mm, `PEAK_MARK_HALFWIDTH` is gone).
      Things that differ from May and may deserve a per-material look later:
      - *Residue between segments stays floor.* A thin trail (1–2 mm high) is left on the paper between
        segments; it is below the 2.5 mm seed threshold, so those profiles count as flat / defect. Share of
        flat profiles with points above 1.5 mm: May 7.5 %; September 11–18 %, Exp2Good2 30 %, Exp3Good1 52 %.
      - *`widthFlank` is missing more often:* on 5.6–9.2 % of filament profiles against 1.8 % in May.
      - *"High width change" sort-out hit the VMA 1 % runs:* 3 / 10 / 20 segments in Exp3Good1 / Good2 /
        Good3Inverse. Resolved 2026-12-07/08: their "width change" was the bead still spreading at the start; the
        body now starts where the width has settled, and the rule itself was replaced by a whole-segment "erratic
        width" check (excursions above 1.5× / holes below 0.5× the median width), which sorts out 2 September
        segments (Exp3Good2) for a wide, abruptly ending start.
      - *Exp2Good1 has a disturbed stretch (≈15–45 s, the 0.10 m/s plateau):* the paper lifts by up to 5 mm
        at the scan edges, the filament wanders ~5 mm sideways and two blobs pass (up to 950 mm² against a
        normal ~190 mm²). Its last 193 s are a standing belt, and the 0.22 m/s plateau is almost empty.
      - *Throughput check differs between campaigns:* mean area × belt speed is 100–111 % of the pump flow in
        September but 85–93 % in May (56 % at 0.02 m/s) — unexplained.
      - *Segment lengths* are ~85 mm (median) in every September run against 113 mm in May.
      - *Single levels with an odd throughput (grouped by deposition speed):* Exp2Good1 0.22 m/s 15 % of
        the pump flow (the almost empty plateau), Exp3Good1 0.22 m/s 67 %, Exp3Good3Inverse 0.11 m/s 81 %,
        Exp2Good2 0.16 / 0.19 m/s 121 % / 127 %; every other September level sits at 100–114 %.
- [ ] **The floor/filament tuning cell in `dataAnalysis.py` is out of date** (its default values differ from
      the pipeline's constants and a comment still quotes the old "20 / 5"). Bring it in line before
      using it to retune anything.
- [ ] **Three PLC columns of the 2026-09-30 logs are ignored** (`humidityAmbient` — constantly 0,
      `pressureViscoStartVMA`, `temperatureAmbient`). Add them as optional channels if they become useful.
- [ ] **`count_profiles` with a sensor filter scans every group's attributes** (~11 s on a 73,600-profile
      capture) and `load_profiles` scans them again. Fine for now; return the count from the load if the
      double scan becomes annoying.
- [ ] **Confirm the May mix ratio.** The registry lists the May runs as water/clay 1.3 from the note
      "1.3 clay ratio to water" — the direction of that ratio is unconfirmed.
- [ ] **`regressionCheck.py` covers one run and three plots.** It is kept as the standing baseline check
      for big changes (CLAUDE.md §15), but its baseline is the May Exp1 run only, and it compares the
      processed cache plus the numbers of the rates, stepwise and proportionality plots. Since 2026-12-12
      `regressionCheck.py reprocess <key>` covers the processed CACHE of any run (it reprocesses into a
      temporary file and compares with the existing cache; Exp1Good and May Exp1 came out IDENTICAL). Still
      not covered: the plot numbers of a September run and the heat map (the heat-map rework was checked
      with one-off screenshot comparisons).

## P2 — Maintainability

- [ ] **Introduce a `config.py` (or constants module)** for the unit-dependent
      magic numbers, keeping values **identical**:
      smoothing windows `15/9/5/5/65/55/15/5`; peak `height=0.15`, `distance=50`;
      border/height threshold `20`; baseline `borderPoints=30`, error `50`;
      print-path geometry (now named in place: `UNIFORM_PROFILE_DISTANCE`, `PATH_TURN_RADIUS`,
      `PATH_STRAIGHT_LENGTH`); UDP `192.168.0.251:1234`.
      Document each with its meaning and unit (~0.01 mm). Also a candidate: the `FEATURE_DISPLAY`
      map (feature → unit factor + label), now defined in `profile3Dplotting.py` but imported by
      `featureComparison.py` too — a neutral config module would avoid the plotting-to-plotting
      import (which currently pulls in PyVista for the matplotlib-only comparison view).
- [ ] **Replace wildcard imports** (`from x import *`) with explicit imports,
      module by module as files are touched. Start with the entry points.
- [ ] **Add type hints + docstrings** incrementally to the processing functions in
      `profilePointsClass.py` and the plotting methods — when editing them, not in
      one giant pass.
- [ ] **Parameterise the sensor IP/port of the capture script** (CLI args or a small
      config) so `rawProfileUdpCapturing.py` runs on another machine. (The analysis side is
      done: every run's files are in the `datasetConfig.py` registry and
      `profileProcessing.py` takes run keys on the command line.)
- [ ] **Harden the UDP boundary** in `rawProfileUdpCapturing.py`: replace the broad
      `except Exception` with specific exceptions, and bound/expire the
      `measurement_dict` / `zprofile_dict` buffers so out-of-order packets can't
      grow memory without limit.

## P3 — Polish & tooling

- [x] ~~**Remove dead code & unused imports** in the active pipeline.~~ Done — deleted the CSV
      loaders (`loadProfiles`/`plotProfiles`/`groupProfiles`), `find_border_points`, the
      `borderPoints` field, and unused imports; see [CHANGELOG.md](CHANGELOG.md). Remaining
      (out of scope): dead code in legacy `old/profileRegistration.py`. The `profilePointsClass.py`
      area/max-height block is intentionally kept for later.
- [ ] **Migrate `print` → `logging`** in `rawProfileUdpCapturing.py` (and elsewhere) with a
      module-level logger.
- [ ] **Grow the `pytest` suite** under `tests/` (started: `tests/test_ingest.py` covers sensor selection,
      by-name PLC columns and the clock-offset estimate on synthetic files). Next the pure functions
      (`moving_average`, `get_baseline_from_profileBorder`, width detection on a
      synthetic bump). No sensor/network/display dependence.
- [ ] **Add lint/type-check config** (`ruff`, `mypy`) and a `pyproject.toml` once
      tooling is wanted. Wire the commands listed in [CLAUDE.md](CLAUDE.md) §17.
- [ ] **Clarify the coordinate mapping** in plotting (height → PyVista y slot) —
      either rename for clarity or document inline; see ARCHITECTURE.md §5.
- [ ] **Consume the remaining HDF5 metadata** on the analysis side (encoder, quality). The
      `arrival_time` timestamp is now consumed (mapped to `profileData.arrivalTime`, used for the
      PLC timestamp join); encoder position and quality are still written but ignored by
      `load_profiles`.
- [x] ~~**Avoid loading the whole raw file when only a slice is needed.**~~ Done —
      `load_profiles(fileName, start, end)` reads only the range and `count_profiles()`
      gives a fast pre-check. See [CHANGELOG.md](CHANGELOG.md).
- [ ] **Smoother large-cloud rendering beyond subsampling.** `plot()` supports
      `profile_step`/`point_step` decimation, and `plottingClass(voxel_size=…)` now spatially
      downsamples to one point per voxel (a fast 1-D-keyed unique) — both cut the ~37M-point lag.
      If full detail with smooth interaction is still needed, investigate a VTK level-of-detail
      actor (full resolution when still, decimated while interacting).
- [ ] **`phi` possibly-unbound in `compute_print_path_and_angle`** (`profile3Dplotting.py`): the
      static checker flags `phi` on the straight→curve tilt branch; safe at runtime (it is set
      whenever the curve branch runs) but worth initialising `phi = 0.0` to silence it.

---

## Source TODOs already living in the code (carried over)

- `profileProcessingAlgorithms.py`: several smoothing / peak-detection constants remain
  empirical (now named — `MIN_PROFILE_POINTS`, `SLOPE_PEAK_MIN_HEIGHT` / `_DISTANCE`, the
  smoothing windows).
- `profile3Dplotting.py`: the height → PyVista-y coordinate mapping is noted as confusing
  (kept as an inline design note).
- `old/profileRegistration.py` (legacy, superseded by `sensorMerge.py`): "make a class again from this?";
  joined-profile logic only handles <20% overhang; point ordering for area calc.
- `rawProfileUdpCapturing.py`: NTP time sync strategy undecided; Python-side time sync.
