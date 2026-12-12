# %% 3D preprocessing (togglable) — raw cloud, floor baselines + z=0, floor/filament, segment phases (body/rupture), width markers; a left-edge checkbox toggles each layer
# Setup lives in dataAnalysisSetup.py, so any cell can be clicked and run first in a fresh kernel.
# Several runs (datasetConfig.ACTIVE_RUNS): all prebuilt, ONE shown at a time — switch with the "run" buttons (bottom right).
# To fit in memory every run is then thinned to every PREPROCESSING_RUNS_STEP-th profile (a kept profile keeps all its
# points); one run alone (ACTIVE_RUNS empty) is drawn in full. Floor + filament together are the processed cloud.
from dataAnalysisSetup import PROFILE_STEP, POINT_STEP, VOXEL_SIZE, iter_runs_with_raw, profile3Dplotting
PATH_LAYOUT = "snake"  # print-path layout: "snake" (rows joined by U-turns) or "linear" (one straight strip); edit + re-run
pl = profile3Dplotting.plottingClass(voxel_size=VOXEL_SIZE, path=PATH_LAYOUT)
pl.plot_preprocessing(runs=iter_runs_with_raw(), profile_step=PROFILE_STEP, point_step=POINT_STEP)
pl.show()


# %% 3D heat-map — colour the cloud by any feature (Geometry / Segment / PLC selector); bodyThinning + segFlags expand to sub-panels, segmentShapeStatus is categorical
# Several runs (datasetConfig.ACTIVE_RUNS): all prebuilt, ONE shown at a time — switch with the "run" buttons (bottom right).
# A three-sensor twin among the runs (key `<run>_3L`) adds its own values behind the button "Sensors: merge -> values"
# (top-down area / width, floor-contact width, side views used, lifted, mismatch between the sensors).
from dataAnalysisSetup import ALL_PLC_COLUMNS, HEATMAP_FEATURES, PROFILE_STEP, POINT_STEP, VOXEL_SIZE, iter_runs, profile3Dplotting, sensor_features
pl = profile3Dplotting.plottingClass(voxel_size=VOXEL_SIZE)
pl.plot_feature_heatmap(runs=iter_runs(),  # one run at a time: ACTIVE_RUNS, else the ACTIVE run
                        features=HEATMAP_FEATURES + sensor_features() + ALL_PLC_COLUMNS,
                        initial="widthOuter", profile_step=PROFILE_STEP, point_step=POINT_STEP)
pl.show()


# %% 2D feature-vs-time — all features + PLC vars, category-grouped; one curve -> its real units   (needs a GUI backend)
# (A three-sensor twin among the runs adds the group "Sensors": its own values, see `sensor_features`.)
from dataAnalysisSetup import ALL_PLC_COLUMNS, DEFAULT_FEATURES, compare_features, load_runs, sensor_features
processed = load_runs()  # the runs in datasetConfig.ACTIVE_RUNS (empty = just the ACTIVE run); several -> a "run" radio
compare_features(processed, features=DEFAULT_FEATURES + sensor_features() + ALL_PLC_COLUMNS,
                 initial=("printHeadTorque",), initial_smooth=("printHeadTorque",), smooth_window_init=25,
                 time_unit="min", profile_step=5)


# %% 2D feature-vs-PLC (stepwise) — box/violin per level; toggle features, pick channel, median/mean   (needs a GUI backend)
# Every PLC channel is the machine state when the bead was laid down (0.5 m of belt before the sensor).
# One laser against three: ACTIVE_RUNS = ("Exp1Good", "Exp1Good_3L"), then "compare by" run. A twin also adds the group
# "Sensors" (in a twin `areaShoelace` / `widthOuter` are the merged values, `areaTopDown` / `widthTopDown` the one-laser ones).
from dataAnalysisSetup import PLC_FEATURES, load_runs, plot_feature_plc_trends, sensor_features
processed = load_runs()  # the runs in datasetConfig.ACTIVE_RUNS (empty = just the ACTIVE run); several -> a "compare by" radio (material / run)
plot_feature_plc_trends(processed, kind="stepwise", features=PLC_FEATURES + sensor_features(),
                        initial_feature="widthFlank", initial_channel="rollerbandSpeed", profile_step=5)


# %% 2D feature-vs-PLC (continuous) — hexbin density + trend; ANY subject on either axis   (needs a GUI backend)
# Shared pool of all features + every PLC channel, grouped by category: x = pick one, y = toggle several.
# (A three-sensor twin among the runs adds the group "Sensors", e.g. x = areaTopDown against y = areaShoelace.)
from dataAnalysisSetup import ALL_PLC_COLUMNS, DEFAULT_FEATURES, load_runs, plot_feature_plc_trends, sensor_features
processed = load_runs()  # the runs in datasetConfig.ACTIVE_RUNS (empty = just the ACTIVE run); several -> a "compare by" radio (material / run)
plot_feature_plc_trends(processed, kind="continuous", features=DEFAULT_FEATURES + sensor_features(), channels=ALL_PLC_COLUMNS,
                        initial_feature="widthFlank", initial_channel="pressurePrintHead", profile_step=5)


# %% 2D per-segment proportionality — one point per segment; build x/y each as a product of feature^power terms, fit y=k·x + log-log exponent
# Default tests: rollerbandSpeed · segmentCriticalWidth  vs  segmentCriticalArea²  (change the term radios for any other relation)
from dataAnalysisSetup import load_runs, plot_feature_proportion
processed = load_runs()  # the runs in datasetConfig.ACTIVE_RUNS (empty = just the ACTIVE run); several -> a "compare by" radio (material / run)
plot_feature_proportion(processed, x_terms=(("segmentCriticalArea", 2.0),),
                        y_terms=(("rollerbandSpeed", 1.0), ("segmentCriticalWidth", 1.0)))


# %% Mass balance — pumped vs measured filament volume over time, one run at a time; prints the table per run and speed level   (needs a GUI backend)
# 100 % = the sensor finds exactly the volume the pumps delivered. The pump flow is only roughly known, so look
# first at whether the balance stays the same over the belt speeds (last line of each run's table).
from dataAnalysisSetup import load_runs, mass_balance_lines, plot_mass_balance
processed = load_runs()  # the runs in datasetConfig.ACTIVE_RUNS (empty = just the ACTIVE run); several -> a "run" radio
print("\n".join(mass_balance_lines(processed)))
plot_mass_balance(processed, time_unit="min")


# %% Three sensors, 2D — cross-section viewer: the centre (red), left (blue) and right (green) profile of one trigger in ONE frame   (needs a GUI backend)
# For judging how the side sensors fit onto the centre sensor, profile by profile. Slider or arrow keys step through
# the run (left / right 1, up / down 10, page up / down 100); a click on the strip below jumps there. "view" switches to
# each sensor's own raw frame; a "frame" radio shows a side sensor's frame of the trigger before / after.
# The black line is the MERGED OUTLINE (right sensor up from its floor contact, centre sensor over the middle, left
# sensor down to its floor contact; key "o" hides it); the title gives its area next to the top-down area.
# The ACTIVE run (it must be a three-sensor capture); the first call reads its raw file (about 40 s), then it is cached.
from dataAnalysisSetup import load_sensors, plot_sensor_overlay
raw, processed, sensors = load_sensors()  # prints how the side sensors pair and align
plot_sensor_overlay(processed, sensors, raw=raw, title=processed[0].experiment or "")


# %% Three sensors, 3D — the three sensors' clouds of ONE run along the belt, a left-edge checkbox per sensor
# Centre red, left blue, right green, all in the centre sensor's levelled frame: where they see the same surface the
# clouds coincide, and the side sensors add the flanks of the bead down to the floor.
# Every SENSOR_VIEW_STEP-th profile is drawn (three clouds are a lot of points); the ACTIVE run, as in the cell above.
from dataAnalysisSetup import POINT_STEP, SENSOR_VIEW_STEP, VOXEL_SIZE, load_sensors, profile3Dplotting, side_profiles
raw, processed, sensors = load_sensors()
pl = profile3Dplotting.plottingClass(voxel_size=VOXEL_SIZE, path="snake")
pl.plot_sensor_clouds(processed, {name: side_profiles(sensor, step=SENSOR_VIEW_STEP) for name, sensor in sensors.items()},
                      profile_step=SENSOR_VIEW_STEP, point_step=POINT_STEP)
pl.show()


# %% Three sensors — the merged outline in numbers: how many profiles use the side views, the area against top-down, the mass balance with both
# Computed in memory for the ACTIVE run (about 10 s after the side sensors are loaded); nothing is written.
# In the table, `areaShoelace` is the MERGED area and `areaTopDown` the one-laser area of the same profiles.
from dataAnalysisSetup import load_sensors, mass_balance_lines, merge_profiles, merge_summary_lines
raw, processed, sensors = load_sensors()
merged = merge_profiles(processed, sensors)   # new profiles; `processed` stays the one-laser result
print("\n".join(merge_summary_lines(merged)))
print("\n".join(mass_balance_lines(merged, area_fields=("areaShoelace", "areaTopDown"))))


# %% [TUNING — safe to delete] dial the floor/filament split live (shallow copies; pipeline untouched)
import copy as _copy

from dataAnalysisSetup import PROFILE_STEP, POINT_STEP, VOXEL_SIZE, load, profile3Dplotting
from profileProcessingAlgorithms import categorize_floor_points, grow_profile_points

raw, processed = load()

# raise GROW_THRESHOLD / lower FILL_GAP to trim filament bleed into the floor (cache built with 20 / 5)
GROW_THRESHOLD    = 150     # z (0.01 mm) to grow the filament down to (HIGHER = less edge bleed)
FILL_GAP          = 3       # bridge interior floor gaps up to this many points (LOWER = less bleed)
SEED_THRESHOLD    = 300     # z to seed a confident filament point (HIGHER = fewer seeds)
MIN_SEED_LEN      = 3       # a filament core must span >= this many points
SEED_USE_BASELINE = True    # seed above each profile's own floor fit (as the pipeline does)
GROW_USE_BASELINE = False   # grow ref: False = uniform median z (cache); True = each profile's own floor fit
TUNE_SLICE        = slice(None)  # focus a range for a snappier re-plot, e.g. slice(0, 8000)

_tuned = [_copy.copy(p) for p in processed[TUNE_SLICE]]  # shallow: own floorMask, shares x/z/m/b
categorize_floor_points(_tuned, threshold=SEED_THRESHOLD, use_profile_baseline=SEED_USE_BASELINE)
grow_profile_points(_tuned, low_threshold=GROW_THRESHOLD, min_seed_length=MIN_SEED_LEN,
                    max_gap=FILL_GAP, use_profile_baseline=GROW_USE_BASELINE)
_filament = sum(int((~p.floorMask).sum()) for p in _tuned if p.floorMask is not None)
_orig = sum(int((~p.floorMask).sum()) for p in processed[TUNE_SLICE] if p.floorMask is not None)
print(f"filament points over {len(_tuned)} profiles:  tuned {_filament:,}  vs  cache {_orig:,}")

_pl = profile3Dplotting.plottingClass(_tuned, voxel_size=VOXEL_SIZE)
_pl.plot(_tuned, "profile", "saddlebrown", category="floor", profile_step=PROFILE_STEP, point_step=POINT_STEP)
_pl.plot(_tuned, "profile", "green", category="profile", profile_step=PROFILE_STEP, point_step=POINT_STEP)
_pl.show()

# Apply settled values in the pipeline, then reprocess: SEED/GROW_USE_BASELINE -> *_USE_PROFILE_BASELINE
# (profileProcessing.py); SEED_THRESHOLD/GROW_THRESHOLD/MIN_SEED_LEN/FILL_GAP -> FLOOR_POINT_THRESHOLD/
# PROFILE_GROW_THRESHOLD/MIN_SEED_LENGTH/PROFILE_FILL_GAP (profileProcessingAlgorithms.py).

# %%
