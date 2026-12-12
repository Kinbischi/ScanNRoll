"""Per-profile processing algorithms for LIDAR profiles.

Pure functions that operate in place on lists of `profileData` (defined in
profilePointsClass): rotate/level to the floor, categorise floor/filament points, smooth,
measure width, flag flatness, plus the shared `moving_average` and
`get_baseline_from_profileBorder` helpers. The `process_profiles` pipeline in
profileProcessing.py composes these in order.

Units: x and z are in profile units where 1 unit = 0.01 mm (so 20 = 0.2 mm, 100 = 1 mm).
"""
import numpy as np
import scipy as sp
import scipy.signal    # ensure sp.signal.find_peaks is available without relying on side-effect imports
import scipy.integrate # ensure sp.integrate.simpson is available (filament area)
import scipy.ndimage   # ensure sp.ndimage.median_filter is available (smoothed height)

from profilePointsClass import profileData

# Profiles with fewer than this many points are too short for a reliable slope/width fit.
MIN_PROFILE_POINTS = 10

# RMS residual (profile units, ~0.01 mm) of a straight-line fit to the whole profile: below
# this the profile is "flat" (substrate only), above it a filament is present. Set in the valley
# of the bimodal flat-vs-filament residual distribution.
FLATNESS_RMS_THRESHOLD = 350

def flag_flat_profiles(profiles: list[profileData], use_line_fit: bool = False,
                       threshold: float = FLATNESS_RMS_THRESHOLD, max_filament_points: int = 0) -> None:
    """Flag each profile as flat (substrate only) or not, setting `isFlat`.

    Default (floor-based): flat when categorisation found essentially no filament points — at most
    `max_filament_points` of them. Uses `floorMask`, so run categorize_floor_points +
    grow_profile_points first; `flatness` is left None (it is a line-fit-only metric). With
    use_line_fit=True the old method is used instead: a straight line is fit to all points and
    `flatness` is set to the RMS residual (small for a substrate-only profile, large for a
    filament), `isFlat` = residual < threshold. Too-short profiles are treated as flat.
    """
    for p in profiles:
        if p.x.shape[0] < MIN_PROFILE_POINTS:
            p.flatness = 0.0
            p.isFlat = True
            continue
        if use_line_fit:
            coeffs, residuals, rank, singular_values, rcond = np.polyfit(p.x, p.z, 1, full=True)
            rms = float(np.sqrt(residuals[0] / p.x.shape[0])) if residuals.size > 0 else 0.0
            p.flatness = rms
            p.isFlat = rms < threshold
        else:
            filament_count = 0 if p.floorMask is None else int((~p.floorMask).sum())
            p.flatness = None
            p.isFlat = filament_count <= max_filament_points

# Cascaded box-smoothing windows (points): first smooth the height, then the |slope|.
HEIGHT_SMOOTH_WINDOWS = (15, 9, 5, 5)
SLOPE_SMOOTH_WINDOWS = (65, 55, 15, 5)
# Peak detection on the smoothed |dz/dx| (each filament flank shows up as a peak):
SLOPE_PEAK_MIN_HEIGHT = 0.15   # min smoothed-slope height to count as a flank peak
SLOPE_PEAK_MIN_DISTANCE = 50   # min points between two peaks
FLANK_FOOT_HEIGHT = 100        # smoothed height (~1 mm above the z=0 floor) marking a flank foot

def _flank_foot(x: np.ndarray, y_smooth: np.ndarray, peak_idx: int, threshold: float,
                toward_smaller_x: bool) -> int:
    """Index of the flank foot: the point nearest the peak, moving toward the filament edge, where the
    smoothed height first drops to `threshold`. Falls back to the extreme edge point on that side if
    the height never gets that low (e.g. raised edge floor)."""
    if toward_smaller_x:
        cand = np.flatnonzero((x < x[peak_idx]) & (y_smooth <= threshold))
        return int(cand[np.argmax(x[cand])]) if cand.size else int(np.argmin(x))
    cand = np.flatnonzero((x > x[peak_idx]) & (y_smooth <= threshold))
    return int(cand[np.argmin(x[cand])]) if cand.size else int(np.argmax(x))

def width_from_smoothed_slope(profiles: list[profileData]) -> None:
    """Filament width between the feet of the two OUTERMOST filament flanks.

    Smooths the height and its |dz/dx| with cascaded box filters (locally — no stored arrays), finds
    the flank peaks in the smoothed slope, keeps the furthest-left and furthest-right (intermediate
    peaks from surface texture are ignored), then walks each flank down to its foot near the floor so
    the width sits at the filament base rather than mid-flank. Sets `widthFlank` and `widthFlankIdx`
    (the two flank-foot indices); NaN / None when fewer than two flank peaks are found or the profile
    is too short.
    """
    for p in profiles:
        p.widthFlankIdx = None
        if p.x.shape[0] < MIN_PROFILE_POINTS:
            p.widthFlank = np.nan
            continue
        y_smooth = p.z
        for window in HEIGHT_SMOOTH_WINDOWS:
            y_smooth = moving_average(y_smooth, window)
        slope = np.abs(np.gradient(y_smooth, p.x))
        for window in SLOPE_SMOOTH_WINDOWS:
            slope = moving_average(slope, window)

        peaks, _ = sp.signal.find_peaks(slope, height=SLOPE_PEAK_MIN_HEIGHT,
                                        distance=SLOPE_PEAK_MIN_DISTANCE)
        if peaks.size < 2:
            p.widthFlank = np.nan
            continue
        left_peak = peaks[np.argmin(p.x[peaks])]    # flank at smallest x
        right_peak = peaks[np.argmax(p.x[peaks])]   # flank at largest x
        left_foot = _flank_foot(p.x, y_smooth, left_peak, FLANK_FOOT_HEIGHT, toward_smaller_x=True)
        right_foot = _flank_foot(p.x, y_smooth, right_peak, FLANK_FOOT_HEIGHT, toward_smaller_x=False)
        p.widthFlankIdx = np.array([left_foot, right_foot])
        p.widthFlank = float(np.round(abs(p.x[right_foot] - p.x[left_foot]), decimals=2))

def width_from_filament_edges(profiles: list[profileData]) -> None:
    """Filament width from the outer filament points: the x-span between the leftmost and rightmost
    filament point (uses `floorMask`). Sets `widthOuter` and `widthOuterIdx` (the two point indices).
    Run after grow_profile_points; NaN / None when a profile has fewer than two filament points.
    """
    for p in profiles:
        if p.floorMask is None:
            p.widthOuter = np.nan
            p.widthOuterIdx = None
            continue
        filament_idx = np.flatnonzero(~p.floorMask)
        if filament_idx.size < 2:
            p.widthOuter = np.nan
            p.widthOuterIdx = None
            continue
        left = int(filament_idx[np.argmin(p.x[filament_idx])])   # filament point at smallest x
        right = int(filament_idx[np.argmax(p.x[filament_idx])])  # filament point at largest x
        p.widthOuterIdx = np.array([left, right])
        p.widthOuter = float(np.round(abs(p.x[right] - p.x[left]), decimals=2))

HEIGHT_PERCENTILE = 95     # filament height = this percentile of the filament-point heights (robust to spikes)
MEDIAN_SMOOTH_WINDOW = 15  # median-filter window (points) for the smoothed-height measure

def measure_filament_height(profiles: list[profileData], percentile: float = HEIGHT_PERCENTILE) -> None:
    """Robust filament height above the shared median floor (z = 0 after rotate_and_shift_uniform), two ways.

    `heightP95` is the `percentile`-th percentile of the filament points' z (uses `floorMask`), so a lone
    outlier/noise spike above that percentile is ignored. `heightSmooth` is the max of a
    median-smoothed profile over the filament points — a median filter removes single-point spikes, so its
    peak is robust too; the two cross-check each other. Units: profile units (1 unit = 0.01 mm). NaN
    when a profile has no filament points (no floorMask, or flat). Run after grow_profile_points.
    """
    for p in profiles:
        p.heightP95 = np.nan
        p.heightSmooth = np.nan
        if p.floorMask is None:
            continue
        filament = ~p.floorMask
        filament_z = p.z[filament]
        if filament_z.size == 0:
            continue
        p.heightP95 = float(np.round(np.percentile(filament_z, percentile), decimals=2))
        z_smooth = sp.ndimage.median_filter(p.z, size=MEDIAN_SMOOTH_WINDOW, mode="nearest")
        p.heightSmooth = float(np.round(z_smooth[filament].max(), decimals=2))

def _filament_area_integration(x: np.ndarray, h: np.ndarray) -> float:
    """Filament cross-section by Simpson integration of the filament height h over x.

    abs() so the result is independent of x direction (profiles are stored with x
    decreasing in index, which would otherwise flip the integral's sign).

    Known issue: Simpson fits parabolas through point triples, so on the rare profile whose
    filament-span x is unevenly spaced, non-monotonic, or has near-coincident points (LIDAR jitter
    at the flanks), the fit overshoots and this area spikes to a wrong value (~1 in 3000 profiles
    seen >50% off). `areaShoelace` is piecewise-linear and immune, so it is the robust cross-check.
    """
    return abs(float(sp.integrate.simpson(h, x=x)))

def _filament_area_shoelace(x: np.ndarray, h: np.ndarray) -> float:
    """Filament cross-section by the shoelace formula on the closed polygon: the filament surface
    (x, h) plus the floor baseline (h = 0) that connects its two ends."""
    px = np.concatenate([x, [x[-1], x[0]]])   # close along the baseline (two h = 0 corners)
    ph = np.concatenate([h, [0.0, 0.0]])
    return 0.5 * float(abs(np.dot(px, np.roll(ph, 1)) - np.dot(ph, np.roll(px, 1))))

def measure_filament_area(profiles: list[profileData]) -> None:
    """Cross-sectional filament area, two ways, above the shared median floor (z = 0 after
    rotate_and_shift_uniform levels every profile to it — deliberately NOT each profile's own fit).

    Across the filament span (leftmost to rightmost filament point of floorMask) the height above the
    median floor is simply z. `areaSimpson` integrates it with Simpson's rule; `areaShoelace` is the
    shoelace area of the polygon bounded by the filament surface and the z = 0 baseline. The two use
    different numerical schemes and should agree closely (a cross-check). Units: profile-unit^2
    (1 unit = 0.01 mm, so 1 area unit = 1e-4 mm^2). NaN when a profile has fewer than two filament
    points (no floorMask, or flat). Run after grow_profile_points.
    """
    for p in profiles:
        p.areaSimpson = np.nan
        p.areaShoelace = np.nan
        if p.floorMask is None:
            continue
        filament_idx = np.flatnonzero(~p.floorMask)
        if filament_idx.size < 2:
            continue
        sl = slice(int(filament_idx.min()), int(filament_idx.max()) + 1)  # contiguous filament span, edge to edge
        x, h = p.x[sl], p.z[sl]                                    # h = height above the z = 0 median floor
        p.areaSimpson = float(np.round(_filament_area_integration(x, h), decimals=2))
        p.areaShoelace = float(np.round(_filament_area_shoelace(x, h), decimals=2))

# Along-track spacing of profiles. 1 profile unit = 0.01 mm, so 1 m = 1e5 units. Each profile
# advances rollerbandSpeedAtScan (m/s) * dt (s) along the print path (see profile_advance_distances);
# when speed/time data is missing, profiles fall back to a uniform gap.
METERS_TO_PROFILE_UNITS = 1e5
UNIFORM_PROFILE_DISTANCE = 2000.0  # fallback along-track gap when speed/time is unavailable
PROFILE_UNITS_TO_MM = 0.01         # 1 profile unit = 0.01 mm

# Morphological cleanup of the filament/floor run structure (clean_flat_runs), thresholds in physical mm.
SEGMENT_MERGE_GAP_MM = 5.0     # pure-floor gaps shorter than this between two segments are bridged (filled)
MIN_SEGMENT_LENGTH_MM = 10.0   # filament segments shorter than this (after bridging) are dropped to floor
# Continuous ZONE (classify_continuous_zones): where the print is continuous filament with at most an occasional
# rupture — as opposed to a breaking zone, where the filament ruptures every ~10 cm. A profile is in one when
# SOME belt window of CONTINUOUS_ZONE_WINDOW_MM containing it is at least CONTINUOUS_ZONE_MIN_FILL filament and
# holds at most CONTINUOUS_ZONE_MAX_BREAKS filament ends. Chosen on the 8 runs (2026-12): continuous regime
# flagged 72-100 %, rupture regime 0 % (with the edge correction below); the stretch right before a breaking
# zone stays continuous.
CONTINUOUS_ZONE_WINDOW_MM = 1000.0  # belt length of the window (mm)
CONTINUOUS_ZONE_MIN_FILL = 0.95     # share of that belt length that must be filament (isSegment)
CONTINUOUS_ZONE_MAX_BREAKS = 2      # filament ends (ruptures / breaks) allowed in the window
# Zone edge correction ("dense ahead", 2026-12): the window's gap allowance lets a zone reach one segment into a
# breaking zone (its first break and the piece after it). When CONTINUOUS_ZONE_DENSE_BREAKS more breaks follow a
# zone's last break within CONTINUOUS_ZONE_DENSE_MM, a breaking zone follows and the zone is cut back to that
# break; the same at a zone start, looking back. Breaks inside a zone are never cut, so no holes appear.
CONTINUOUS_ZONE_DENSE_MM = 500.0    # belt length after a zone's last break that is looked at (mm)
CONTINUOUS_ZONE_DENSE_BREAKS = 2    # that many breaks in it = a breaking zone follows
# Which part of the print an analysis looks at — the zone choice of the 2D plots: every printing profile, only the
# continuous zones (`isContinuousZone`), or only the breaking zones (the rest). A segment or gap belongs to the
# continuous zone when at least CONTINUOUS_RUN_ZONE_SHARE of its profiles lie in one; the shape analysis sorts such
# a segment out (segmentShape, code 2: a piece of continuous filament, not a discrete segment).
ZONE_CHOICES = ("all", "continuous", "breaking")
CONTINUOUS_RUN_ZONE_SHARE = 0.5     # share of a segment's / gap's profiles in a continuous zone that puts it there
SEGMENT_KEPT_STATUS = 0.0           # segmentShapeStatus of a segment the shape analysis kept (see segmentShape)

# Speed levels (plateau_levels): the belt speed is set in steps, and results are compared per step.
IDLE_SPEED = 0.0          # belt speed (m/s) meaning "machine stopped" — excluded from per-speed statistics
PUMP_OFF_FLOW = 0.0       # mortarPumpFlow (L/min, read at deposition) at or below this = the mortar pump was off
                          # when the cross-section was laid down (the run-out tail) — excluded from per-speed statistics
MIN_LEVEL_DWELL_S = 5.0   # a stepwise channel's value held for less than this (s) is a transient (a ramp step, a
                          # blip), not a level. Measured: transients last <= 1.7 s, the shortest real plateau 10.6 s
LEVEL_DECIMALS = 6        # rounding that groups a stepwise channel's values into levels
BELT_SPEED = "rollerbandSpeed"  # the belt speed when a cross-section was laid down; its levels: deposition_levels
DRAW_RATIO = "drawRatio"  # belt speed / extrusion speed (a profileData property); its levels: the belt-speed levels / it
DRAW_RATIO_DECIMALS = 2   # drawRatio levels rounded to 0.01 — a ratio of two held values; a finer step means nothing

# Mass balance: the filament volume the sensor finds on the belt against the volume the pumps delivered while the
# nozzle laid that belt (`deposited_volumes` / `pumped_volumes`, `mass_balance`). A VOLUME balance — it equals a
# mass balance as long as the density does not change between pump and belt. 100 % = it closes. The area measure
# is a parameter, so another one (e.g. a three-sensor area) is checked by naming its field.
BALANCE_AREA_FIELD = "areaShoelace"                    # area measure of the balance (`sliceVolume` is built on it)
# Area measures the table reports side by side; one that no profile of the list carries is left out — a
# one-laser run has no `areaTopDown`, a three-sensor twin (where `areaShoelace` is the merged area and
# `areaTopDown` the one-laser area of the same profile) no `areaSimpson` on its merged profiles.
BALANCE_AREA_FIELDS = ("areaShoelace", "areaSimpson", "areaTopDown")
BALANCE_MIN_LEVEL_BELT_M = 0.5   # belt (m) a speed level needs for its balance to count in the range over the
                                 # levels — as much as the shortest stretch that gives a belt piece in the plots
PROFILE_UNITS3_TO_M3 = 1e-15   # volume: 1 profile-unit^3 = (0.01 mm)^3 = 1e-6 mm^3 = 1e-15 m^3
M3_TO_LITRES = 1e3             # m^3 -> L
PERCENT = 100.0                # share (0-1) -> %


def profile_times(profiles: list[profileData]) -> np.ndarray:
    """Per-profile time (s) for inter-profile intervals: the sensor clock (`sensorTime`, monotonic and
    low-jitter), or the capture-PC clock (`arrivalTime`) when no profile carries a sensor time (e.g. an old
    cache). NaN where a profile has neither; all NaN when the list has no clock at all."""
    t = np.array([p.sensorTime if p.sensorTime is not None else np.nan for p in profiles], float)
    if not np.any(np.isfinite(t)):  # no sensor clock (e.g. old cache) -> capture-PC clock
        t = np.array([p.arrivalTime if p.arrivalTime is not None else np.nan for p in profiles], float)
    return t


def _field_values(profiles: list[profileData], field: str) -> np.ndarray:
    """One float per profile from a scalar field (None -> NaN)."""
    return np.array([getattr(p, field) if getattr(p, field) is not None else np.nan for p in profiles], float)


def capture_ids(profiles: list[profileData]) -> np.ndarray:
    """Per-profile index of the capture (run) the profile belongs to, when several runs are held in one list.

    0 for the first capture, one more each time the `experiment` tag changes from one profile to the next
    (so each run's profiles must sit together, in capture order). A list without tags is one capture (all 0).
    Whatever is measured ALONG the profile sequence — belt advance, segments and gaps, speed plateaus — must
    not reach across such a change: the next run is another print, recorded at another time.
    """
    ids = np.zeros(len(profiles), dtype=int)
    for i in range(1, len(profiles)):
        ids[i] = ids[i - 1] + (profiles[i].experiment != profiles[i - 1].experiment)
    return ids


def printing_mask(profiles: list[profileData], idle_speed: float = IDLE_SPEED) -> np.ndarray:
    """Per-profile bool: True where the profile shows regularly printed material.

    These are the profiles every per-speed statistic is built on. Two conditions:
    - the belt was moving when the profile was scanned (`rollerbandSpeedAtScan` known and not `idle_speed`) — a
      standing belt shows the same cross-section again and again;
    - the mortar pump was running when the cross-section was deposited (`mortarPumpFlow`, read at deposition,
      above `PUMP_OFF_FLOW`) — what leaves the nozzle after pump-off is the run-out tail, not a printed bead.
      A cross-section whose pump state is unknown counts as printed (the PLC join keeps no such profile; this
      covers lists that were not joined).
    """
    moving = np.array([p.rollerbandSpeedAtScan is not None and p.rollerbandSpeedAtScan != idle_speed
                       for p in profiles], bool)
    pump_off = np.array([p.mortarPumpFlow is not None and p.mortarPumpFlow <= PUMP_OFF_FLOW for p in profiles], bool)
    return moving & ~pump_off


def filament_span(seg: np.ndarray, printing: np.ndarray, capture: np.ndarray) -> np.ndarray:
    """Per-profile bool: True from the first to the last filament profile laid down while printing, per run.

    The belt before the first and after the last filament is no print — e.g. the print stopping (material run
    out) while the pump is still logged on — so it is neither a break nor belt length to count breaks over.
    A filament blob after pump-off (`printing` False) does not extend the span. `seg` = filament flag
    (`_segment_mask`), `printing` = `printing_mask`, `capture` = `capture_ids`.
    """
    span = np.zeros(seg.shape[0], dtype=bool)
    for run in np.unique(capture):
        filament = np.flatnonzero((capture == run) & seg & printing)
        if filament.size:
            span[filament[0]:filament[-1] + 1] = True
    return span


def continuous_zone_flags(profiles: list[profileData]) -> np.ndarray:
    """Per-profile bool: the stored `isContinuousZone` flag (None -> False)."""
    return np.array([bool(p.isContinuousZone) for p in profiles], dtype=bool)


def in_continuous_zone(zone: np.ndarray, idx: np.ndarray) -> bool:
    """Whether the run of profiles `idx` (a segment or a gap) belongs to the continuous zone: at least
    `CONTINUOUS_RUN_ZONE_SHARE` of its profiles lie in one (`zone` = `continuous_zone_flags`)."""
    return bool(idx.size) and float(zone[idx].mean()) >= CONTINUOUS_RUN_ZONE_SHARE


def zone_mask(zone: np.ndarray, choice: str) -> np.ndarray:
    """Per-profile bool: inside the zone `choice` (one of `ZONE_CHOICES`) — every profile, those in a continuous
    zone, or those outside one (the breaking zones). `zone` = `continuous_zone_flags`."""
    if choice not in ZONE_CHOICES:
        raise ValueError(f"zone choice must be one of {ZONE_CHOICES}, got {choice!r}")
    if choice == "all":
        return np.ones(zone.shape, dtype=bool)
    return zone.copy() if choice == "continuous" else ~zone


def run_in_zone(continuous: bool, choice: str) -> bool:
    """Whether a segment or gap is inside the zone `choice` (one of `ZONE_CHOICES`); `continuous` = it belongs to
    the continuous zone (`in_continuous_zone`)."""
    if choice not in ZONE_CHOICES:
        raise ValueError(f"zone choice must be one of {ZONE_CHOICES}, got {choice!r}")
    return choice == "all" or continuous == (choice == "continuous")


def analysis_runs(profiles: list[profileData], printing: np.ndarray) -> dict[str, list[tuple[np.ndarray, bool]]]:
    """The segments and gaps the per-segment / per-gap statistics of the 2D plots rest on.

    Returns `{"segment": [...], "gap": [...]}`, each entry (profile indices into `profiles`, whether the run
    belongs to the continuous zone — `in_continuous_zone`). Runs never reach from one capture into the next
    (`capture_ids`).
    - A segment counts when the shape analysis kept it (`segmentShapeStatus` == `SEGMENT_KEPT_STATUS`): long
      enough to measure, not a piece of continuous filament, a shape that could be measured. The same set for
      every per-segment value — its length and volume as well as its shape features.
    - A gap counts when it lies between two pieces of filament laid while printing (inside `filament_span`): the
      empty belt before the first / after the last filament of a run is no gap. No length limit.
    `printing` = `printing_mask` of the same list.
    """
    seg = _segment_mask(profiles)
    capture = capture_ids(profiles)
    zone = continuous_zone_flags(profiles)
    span = filament_span(seg, printing, capture)
    runs: dict[str, list[tuple[np.ndarray, bool]]] = {"segment": [], "gap": []}
    for idx in _contiguous_runs(seg, capture):
        status = profiles[int(idx[0])].segmentShapeStatus
        if status is not None and float(status) == SEGMENT_KEPT_STATUS:
            runs["segment"].append((idx, in_continuous_zone(zone, idx)))
    for idx in _contiguous_runs(~seg, capture):
        if span[idx].all():
            runs["gap"].append((idx, in_continuous_zone(zone, idx)))
    return runs


def plateau_levels(values: np.ndarray, times: np.ndarray, min_dwell_s: float = MIN_LEVEL_DWELL_S,
                   decimals: int = LEVEL_DECIMALS) -> np.ndarray:
    """Per-sample LEVEL of a stepwise channel (e.g. the belt speed): its value where it is held, NaN elsewhere.

    The samples must be consecutive in time (one capture, in order). A stretch of equal values (rounded to
    `decimals`) is a level only if it lasts at least `min_dwell_s` from its first to its last sample; shorter
    stretches — the steps of a ramp-down, a momentary blip — and missing values give NaN, so they belong to
    no level. Without any clock (`times` all NaN) every stretch counts as a level.

    Args:
        values: the channel per sample (same unit as the returned levels).
        times: the sample times in seconds (see `profile_times`).

    Returns:
        Array like `values`: the rounded value on a level, NaN on a transient or a missing value.
    """
    v = np.round(np.asarray(values, dtype=float), decimals)
    t = np.asarray(times, dtype=float)
    levels = np.full(v.shape, np.nan)
    n = v.shape[0]
    if n == 0:
        return levels
    have_clock = bool(np.isfinite(t).any())
    new_stretch = np.ones(n, dtype=bool)
    new_stretch[1:] = v[1:] != v[:-1]  # NaN != NaN, so every missing value is a stretch of its own
    starts = np.flatnonzero(new_stretch)
    for a, b in zip(starts, np.append(starts[1:], n)):
        if not np.isfinite(v[a]):
            continue
        if have_clock:
            span = t[a:b][np.isfinite(t[a:b])]
            if span.size == 0 or float(span[-1] - span[0]) < min_dwell_s:
                continue  # held too briefly: a transient, not a level
        levels[a:b] = v[a]
    return levels


def deposition_levels(profiles: list[profileData]) -> np.ndarray:
    """Per-profile LEVEL of the belt speed at deposition: `rollerbandSpeed` where the machine held that speed
    for at least `MIN_LEVEL_DWELL_S` around the deposition moment, NaN on a transient or where unknown.

    The dwell that counts is the machine's. It is neither the time the material takes to pass the sensor
    (0.5 m laid in 2 s at 0.25 m/s passes for 10 s at 0.05 m/s) nor only the part of a plateau whose material
    was scanned (the last 0.5 m laid down before the belt stops never reaches the sensor). So the levels are
    found on the belt-speed log itself, as far as the profiles know it: every profile carries two readings of
    that log — at its scan (`arrivalTime`, `rollerbandSpeedAtScan`) and at its deposition (`depositionTime`,
    `rollerbandSpeed`). Merged by time, they sample the log from the first deposition to the last scan;
    `plateau_levels` runs over that merged series and each profile takes the level at its deposition
    reading. The profiles must be one capture, in order.
    """
    dep_t, dep_v = _field_values(profiles, "depositionTime"), _field_values(profiles, BELT_SPEED)
    scan_t, scan_v = _field_values(profiles, "arrivalTime"), _field_values(profiles, "rollerbandSpeedAtScan")
    laid = np.isfinite(dep_t) & np.isfinite(dep_v)       # profiles with a deposition reading
    scanned = np.isfinite(scan_t) & np.isfinite(scan_v)  # profiles with a scan reading
    t = np.concatenate([dep_t[laid], scan_t[scanned]])
    v = np.concatenate([dep_v[laid], scan_v[scanned]])
    order = np.argsort(t, kind="stable")
    merged = np.empty(t.shape[0])
    merged[order] = plateau_levels(v[order], t[order])   # back in the order of `t`: deposition readings first
    levels = np.full(len(profiles), np.nan)
    levels[laid] = merged[: int(laid.sum())]
    return levels


def channel_levels(profiles: list[profileData], channel: str) -> np.ndarray:
    """Per-profile LEVEL of a stepwise PLC channel (in the channel's unit) — the one entry point of the
    per-speed plots: the channel's value where the machine held it for at least `MIN_LEVEL_DWELL_S`, NaN on
    a transient (a ramp step, a blip) or where unknown.

    Every channel is read at deposition, so its dwell is judged on the deposition clock (`plateau_levels` over
    `depositionTime`) — how long the machine held the value, not how long its bead took to pass the sensor.
    The belt speed is judged on the belt-speed log around the deposition moment (`deposition_levels`), which
    also sees the end of a plateau whose last bead never reached the sensor; `drawRatio` takes those belt-speed
    levels divided by each profile's extrusion speed (rounded to `DRAW_RATIO_DECIMALS`), so a ramp step or blip
    of the belt is no ratio level either. In a list holding several runs (`capture_ids`) each run is judged on
    its own, so a plateau never continues from the end of one run into the start of the next.
    """
    levels = np.full(len(profiles), np.nan)
    ids = capture_ids(profiles)
    for capture in np.unique(ids):
        index = np.flatnonzero(ids == capture)
        run = [profiles[int(i)] for i in index]
        if channel == BELT_SPEED:
            levels[index] = deposition_levels(run)
        elif channel == DRAW_RATIO:
            ratio = _ratio_levels(deposition_levels(run), _field_values(run, "extrusionSpeed"))
            ratio[~np.isfinite(_field_values(run, DRAW_RATIO))] = np.nan  # no ratio (e.g. mortar pump off): no level
            levels[index] = ratio
        else:
            levels[index] = plateau_levels(_field_values(run, channel), _field_values(run, "depositionTime"))
    return levels


def _ratio_levels(belt_levels: np.ndarray, extrusion: np.ndarray) -> np.ndarray:
    """drawRatio levels: belt-speed levels / extrusion speed (m/s / m/s), rounded to `DRAW_RATIO_DECIMALS`; NaN
    where the belt is on no level or the pumps are off."""
    ratio = np.full(belt_levels.shape, np.nan)
    ok = np.isfinite(belt_levels) & np.isfinite(extrusion) & (extrusion > 0.0)
    ratio[ok] = np.round(belt_levels[ok] / extrusion[ok], DRAW_RATIO_DECIMALS)
    return ratio


def deposited_volumes(profiles: list[profileData], area_field: str = BALANCE_AREA_FIELD) -> np.ndarray:
    """Per profile, the filament volume it stands for on the belt (m^3): its cross-section x the belt advance
    to it (`profile_advance_distances`). 0 where the profile is no filament (`_segment_mask`) or has no area —
    a gap holds no material. `area_field` names the area measure (a `profileData` area in profile-unit^2); with
    the default it is the stored `sliceVolume`."""
    area = _field_values(profiles, area_field)
    filament = _segment_mask(profiles) & np.isfinite(area)
    return np.where(filament, area, 0.0) * profile_advance_distances(profiles) * PROFILE_UNITS3_TO_M3


def pumped_volumes(profiles: list[profileData]) -> np.ndarray:
    """Per profile, the volume the pumps delivered while the nozzle laid the belt this profile stands for (m^3):
    the pump flow at deposition (`profileData.pumpFlow`, m^3/s) x the time the belt took for that advance — the
    advance (`profile_advance_distances`) / the belt speed at deposition (`rollerbandSpeed`). The belt between
    two cross-sections is as long at the nozzle as under the sensor, so the scan-time spacing serves. NaN where
    the flow or the speed is unknown or the belt stood."""
    flow = _field_values(profiles, "pumpFlow")
    speed = _field_values(profiles, BELT_SPEED)
    advance_m = profile_advance_distances(profiles) * PROFILE_UNITS_TO_MM / 1000.0
    pumped = np.full(len(profiles), np.nan)
    known = np.isfinite(flow) & np.isfinite(speed) & (speed > 0.0)
    pumped[known] = flow[known] * advance_m[known] / speed[known]
    return pumped


def mass_balance(deposited: np.ndarray, pumped: np.ndarray, idx: "np.ndarray | None" = None) -> float:
    """The mass balance (%) over the profiles `idx` (all when None): deposited volume / pumped volume x 100
    (`deposited_volumes`, `pumped_volumes`). NaN when a pumped volume in them is unknown or nothing was pumped."""
    if idx is not None:
        deposited, pumped = deposited[idx], pumped[idx]
    total = float(np.sum(pumped))  # NaN if any is unknown
    if not np.isfinite(total) or total <= 0.0:
        return float("nan")
    return PERCENT * float(np.sum(deposited)) / total


def run_level_profiles(level: np.ndarray, counted: np.ndarray, capture: np.ndarray
                       ) -> list[tuple[int, float, np.ndarray]]:
    """Every run's profiles on every level, as (run number, level, profile indices): for each run of `capture`
    (`capture_ids`) and each value of `level` (per profile; NaN = on no level) among its `counted` profiles, runs
    and levels in rising order. The belt a per-run, per-level total is formed over (the mass-balance table and
    the stepwise plot's `massBalanceTotal`)."""
    found: list[tuple[int, float, np.ndarray]] = []
    for run in np.unique(capture):
        inside = counted & (capture == run) & np.isfinite(level)
        for value in np.unique(level[inside]):
            found.append((int(run), float(value), np.flatnonzero(inside & (level == value))))
    return found


def _carried_area_fields(profiles: list[profileData], area_fields: tuple[str, ...]) -> tuple[str, ...]:
    """The area measures of `area_fields` that at least one profile carries (the first one if none does)."""
    carried = tuple(f for f in area_fields if np.isfinite(_field_values(profiles, f)).any())
    return carried or tuple(area_fields[:1])


def mass_balance_table(profiles: list[profileData], area_fields: tuple[str, ...] = BALANCE_AREA_FIELDS
                       ) -> list[dict]:
    """The mass balance per run and belt-speed level, as rows — the numbers behind `mass_balance_lines`.

    For every run in the list (`capture_ids`), over its printing profiles between its first and last filament
    (`printing_mask`, `filament_span`) that lie on a held belt speed (`channel_levels`): one row per speed level
    and one for the whole run (`level` None, the sum of its level rows). Each row holds `run` (its key, "" when
    untagged), `level` (m/s), `belt_m`, `pumped_l` (litres), and per area measure of `area_fields` the measured
    volume `measured_l[field]` and the balance `balance[field]` (%). The whole-run row also holds
    `level_range[field]`: the lowest and highest balance among the run's levels with at least
    `BALANCE_MIN_LEVEL_BELT_M` of belt — how flat the balance is over the belt speed, which does not depend on
    how well the pump flow is known. An area measure that no profile of the list carries is left out (a
    one-laser run has no `areaTopDown`; the first measure is always kept).
    """
    area_fields = _carried_area_fields(profiles, area_fields)
    capture = capture_ids(profiles)
    seg = _segment_mask(profiles)
    printing = printing_mask(profiles)
    counted = printing & filament_span(seg, printing, capture)
    level = channel_levels(profiles, BELT_SPEED)
    advance_m = profile_advance_distances(profiles) * PROFILE_UNITS_TO_MM / 1000.0
    pumped = pumped_volumes(profiles)
    deposited = {field: deposited_volumes(profiles, field) for field in area_fields}

    def row(run: str, value: "float | None", idx: np.ndarray) -> dict:
        return {"run": run, "level": value, "belt_m": float(advance_m[idx].sum()),
                "pumped_l": float(np.sum(pumped[idx])) * M3_TO_LITRES,
                "measured_l": {f: float(deposited[f][idx].sum()) * M3_TO_LITRES for f in area_fields},
                "balance": {f: mass_balance(deposited[f], pumped, idx) for f in area_fields}}

    stretches: dict[int, list[tuple[float, np.ndarray]]] = {}   # run number -> its (level, profile indices)
    for run, value, idx in run_level_profiles(level, counted, capture):
        stretches.setdefault(run, []).append((value, idx))
    rows: list[dict] = []
    for on_levels in stretches.values():
        key = profiles[int(on_levels[0][1][0])].experiment or ""
        levels = [row(key, value, idx) for value, idx in on_levels]
        whole = row(key, None, np.sort(np.concatenate([idx for _, idx in on_levels])))
        whole["level_range"] = {}
        for f in area_fields:
            values = [r["balance"][f] for r in levels
                      if np.isfinite(r["balance"][f]) and r["belt_m"] >= BALANCE_MIN_LEVEL_BELT_M]
            whole["level_range"][f] = (min(values), max(values)) if values else (float("nan"), float("nan"))
        rows.extend([*levels, whole])
    return rows


def mass_balance_lines(profiles: list[profileData], area_fields: tuple[str, ...] = BALANCE_AREA_FIELDS
                       ) -> list[str]:
    """`mass_balance_table` as text lines to print: per run a header, one line per belt-speed level (belt
    length, pumped litres, and per area measure the measured litres and the balance in %), the whole run, and
    the range of the level balances. Each run shows the area measures IT carries: a one-laser run
    `areaShoelace | areaSimpson`, a three-sensor twin `areaShoelace | areaTopDown` (merged | one-laser)."""
    lines: list[str] = []
    capture = capture_ids(profiles)
    for run in np.unique(capture):   # run by run: the runs of a list are independent, and their columns may differ
        own = [profiles[int(i)] for i in np.flatnonzero(capture == run)]
        fields = _carried_area_fields(own, area_fields)   # a measure the run does not carry is not a column
        head = f"{'speed m/s':>10s} {'belt m':>7s} {'pumped L':>9s}" + "".join(
            f" | {field + ' L':>16s} {'balance %':>9s}" for field in fields)
        new_run = True  # the next row starts the run: write its header first
        for r in mass_balance_table(own, fields):
            if new_run:
                lines += [f"Mass balance {r['run'] or '(untagged run)'}: measured filament volume / pumped volume",
                          head]
            new_run = r["level"] is None  # the whole-run row closes a run
            name = "whole run" if r["level"] is None else f"{r['level']:g}"
            lines.append(f" {name:>9s} {r['belt_m']:7.2f} {r['pumped_l']:9.3f}" + "".join(
                f" | {r['measured_l'][f]:16.3f} {r['balance'][f]:9.1f}" for f in fields))
            if r["level"] is None:
                spread = "; ".join(f"{f} {r['level_range'][f][0]:.1f} - {r['level_range'][f][1]:.1f} %"
                                   for f in fields)
                lines += [f"   balance over the speed levels with >= {BALANCE_MIN_LEVEL_BELT_M:g} m of belt: "
                          f"{spread}", ""]
    return lines


def profile_advance_distances(profiles: list[profileData]) -> np.ndarray:
    """Per-profile along-path advance (profile units) from the belt speed at the scan (`rollerbandSpeedAtScan`,
    m/s) x inter-profile dt — the belt moving under the sensor is what separates two scans.

    dt is taken from the sensor clock (`sensorTime` = timestamp_sec + timestamp_usec, monotonic and
    low-jitter), falling back to `arrivalTime`; the first profile gets 0 (path origin). Missing speed
    or a non-monotonic step yields 0 advance for that profile. If neither a time base nor
    `rollerbandSpeedAtScan` is available at all (e.g. raw profiles without the PLC join), returns a uniform
    `UNIFORM_PROFILE_DISTANCE` spacing (the pre-physical behaviour). Used by the 3D layout
    (profile3Dplotting) and by measure_filament_volume. In a list holding several runs (`capture_ids`) the
    first profile of each run gets 0 as well — the time between two runs is not belt travel.
    """
    n = len(profiles)
    if n == 0:
        return np.empty(0)
    t = profile_times(profiles)
    speed = _field_values(profiles, "rollerbandSpeedAtScan")
    if not np.any(np.isfinite(t)) or not np.any(np.isfinite(speed)):
        return np.full(n, UNIFORM_PROFILE_DISTANCE)

    dist = np.zeros(n)
    dt = np.diff(t)                             # seconds between consecutive profiles
    speed_mid = 0.5 * (speed[:-1] + speed[1:])  # mean belt speed over each interval
    dist[1:] = speed_mid * dt * METERS_TO_PROFILE_UNITS
    dist[~np.isfinite(dist)] = 0.0             # missing speed/time on a profile -> no advance
    dist[dist < 0.0] = 0.0                     # guard non-monotonic time
    dist[1:][np.diff(capture_ids(profiles)) != 0] = 0.0  # first profile of a further run: no advance from the run before
    return dist

def measure_filament_volume(profiles: list[profileData]) -> None:
    """Volume of each filament segment (a run of consecutive non-flat profiles bounded by flat ones).

    Volume is the cross-section integrated along the print path: over each segment, the sum of
    `areaShoelace` x the inter-profile advance (`profile_advance_distances`) — a left-Riemann sum of
    area x d(path). Sets two per-profile fields, both in native units (area-unit * distance-unit;
    convert to cm^3 with 1e-9 via FEATURE_DISPLAY):

    - `sliceVolume`: this profile's own slab, `areaShoelace_i * dist_i` (NaN if its area is NaN, i.e.
      a degenerate < 2-filament-point profile).
    - `segmentVolume`: the whole segment's total (NaN slices count as 0), broadcast onto every profile
      in the run so the segment reads as one value.

    Non-segment profiles (and any before/after a segment) keep both as None. Needs the PLC-joined
    `rollerbandSpeedAtScan` for physical distances (else the uniform-gap fallback); run after
    `clean_flat_runs` (segments defined by `isSegment`) and `measure_filament_area`.
    """
    dist = profile_advance_distances(profiles)
    for p in profiles:
        p.segmentVolume = None
        p.sliceVolume = None
    mask = _segment_mask(profiles)  # True = filament-segment profile (cleaned isSegment)
    idx = np.flatnonzero(mask)
    if idx.size == 0:
        return
    for run in np.split(idx, np.flatnonzero(np.diff(idx) > 1) + 1):  # maximal non-flat runs = segments
        slices = np.array([p.areaShoelace if p.areaShoelace is not None else np.nan
                           for p in (profiles[i] for i in run)], float) * dist[run]
        total = float(np.nansum(slices))  # NaN slice (degenerate area) contributes 0 to the total
        for i, s in zip(run, slices):
            profiles[i].sliceVolume = float(s)
            profiles[i].segmentVolume = total

def _contiguous_runs(mask: np.ndarray, group: "np.ndarray | None" = None) -> list[np.ndarray]:
    """List of index arrays, one per maximal run of consecutive True values in `mask`.

    `group` (optional, one value per element — e.g. `capture_ids`) also ends a run wherever it changes, so
    that a run never continues from one capture into the next.
    """
    idx = np.flatnonzero(mask)
    if idx.size == 0:
        return []
    new_run = np.diff(idx) > 1
    if group is not None:
        new_run |= np.diff(np.asarray(group)[idx]) != 0
    return np.split(idx, np.flatnonzero(new_run) + 1)

def _is_segment(p: profileData) -> bool:
    """Per-profile 'part of a filament segment' (the cleaned `isSegment` flag, set by clean_flat_runs)."""
    return bool(p.isSegment)

def _segment_mask(profiles: list[profileData]) -> np.ndarray:
    """Boolean segment-membership mask over `profiles` (True = filament segment); see `_is_segment`."""
    return np.array([bool(p.isSegment) for p in profiles], dtype=bool)

def measure_run_lengths(profiles: list[profileData]) -> None:
    """Along-path length of each filament segment and each pure-floor (defect) run.

    Sums the inter-profile advance (`profile_advance_distances`) over each maximal run of like
    profiles, broadcasting the total onto every profile in the run (so a run reads as one value):

    - `segmentLength`: length of a filament segment — a run of segment profiles (`isSegment` True).
    - `defectLength`: length of a defect gap — a run of non-segment profiles (`~isSegment`).

    Both are in distance units (0.01 mm; convert to mm with 0.01 via FEATURE_DISPLAY). Every profile
    gets exactly one of the two set (the other stays None), by segment membership. Needs the PLC-joined
    `rollerbandSpeedAtScan` for physical distances (else the uniform-gap fallback); run after
    `clean_flat_runs`.
    """
    dist = profile_advance_distances(profiles)
    for p in profiles:
        p.segmentLength = None
        p.defectLength = None
    seg = _segment_mask(profiles)
    for run in _contiguous_runs(seg):    # filament segments
        total = float(np.sum(dist[run]))
        for i in run:
            profiles[i].segmentLength = total
    for run in _contiguous_runs(~seg):   # defect (non-segment) gaps
        total = float(np.sum(dist[run]))
        for i in run:
            profiles[i].defectLength = total

def clean_flat_runs(profiles: list[profileData],
                    merge_gap_mm: float = SEGMENT_MERGE_GAP_MM,
                    min_segment_mm: float = MIN_SEGMENT_LENGTH_MM) -> None:
    """Morphologically clean the filament run structure, writing the per-profile `isSegment` flag.

    The per-profile floor/filament categorisation is noisy, so a single stray flat profile splits one
    real filament segment into several, and isolated non-flat blips create spurious sub-millimetre
    "segments". Starting from the raw membership `~isFlat`, this closes then opens the segment mask
    along the print path, in mm:

    1. **Bridge** (close): a gap flanked by segment on both sides whose along-path length is
       < `merge_gap_mm` is reclassified as segment, merging the two segments across it.
    2. **Drop** (open): a segment whose length is < `min_segment_mm` (after bridging) is reclassified as
       non-segment, removing the noise blips.

    Bridging first means a real segment split by a tiny gap is rejoined *before* the length test, so a
    genuine segment is never deleted. The result is stored in `isSegment` (True = part of a real
    segment); the raw `isFlat`, the per-point `floorMask`, and the per-profile geometry (width/area/…)
    are left unchanged, so `isFlat` stays a faithful floorMask summary. Run after the PLC join (needs the
    physical `profile_advance_distances`) and before `measure_filament_volume` / `measure_run_lengths` so
    those measure the cleaned segments. Run lengths use the same `sum(dist over run)` convention as
    `measure_run_lengths`.
    """
    if not profiles:
        return
    dist = profile_advance_distances(profiles)
    seg = np.array([not bool(p.isFlat) for p in profiles])  # start from raw membership (~isFlat)
    n = seg.shape[0]

    def run_length_mm(run: np.ndarray) -> float:
        return float(np.sum(dist[run])) * PROFILE_UNITS_TO_MM

    # 1) bridge short interior gaps (a maximal gap run is flanked by segment unless at an end)
    for run in _contiguous_runs(~seg):
        if int(run[0]) > 0 and int(run[-1]) < n - 1 and run_length_mm(run) < merge_gap_mm:
            seg[run] = True
    # 2) drop short segments (recomputed on the bridged mask)
    for run in _contiguous_runs(seg):
        if run_length_mm(run) < min_segment_mm:
            seg[run] = False

    for p, s in zip(profiles, seg):
        p.isSegment = bool(s)


def classify_continuous_zones(profiles: list[profileData], window_mm: float = CONTINUOUS_ZONE_WINDOW_MM,
                              min_fill: float = CONTINUOUS_ZONE_MIN_FILL,
                              max_breaks: int = CONTINUOUS_ZONE_MAX_BREAKS,
                              dense_mm: float = CONTINUOUS_ZONE_DENSE_MM,
                              dense_breaks: int = CONTINUOUS_ZONE_DENSE_BREAKS) -> None:
    """Write the per-profile `isContinuousZone` flag: True where the print is continuous filament, an
    occasional rupture included; False in a breaking zone, a long gap, or where no full window fits.

    A profile is in a continuous zone when SOME window of `window_mm` of belt travel that contains it is at
    least `min_fill` filament (`isSegment`, by belt length) and holds at most `max_breaks` filament ends.
    Because any window containing the profile counts (not one centred on it), the zone is not eaten away
    towards its edges: the stretch right before a breaking zone stays continuous. The window's gap allowance
    would let a zone reach one segment into a breaking zone, so a zone whose last break is followed by
    `dense_breaks` more within `dense_mm` is cut back to that break (mirrored at its start). Windows stay
    inside one run (`capture_ids`) and must have their full length. A filament that breaks now and then stays
    one zone, and a segment longer than the window always lies in one (a window inside it is all filament, no
    break) — so the zone is also what tells a discrete segment from a piece of continuous filament
    (`segmentShape`, sort-out code 2). Run after `clean_flat_runs`; needs the PLC-joined physical spacing
    (`profile_advance_distances`).
    """
    flags = np.zeros(len(profiles), dtype=bool)
    if profiles:
        dist = profile_advance_distances(profiles) * PROFILE_UNITS_TO_MM  # mm of belt per profile
        seg = _segment_mask(profiles)
        ids = capture_ids(profiles)
        for capture in np.unique(ids):
            index = np.flatnonzero(ids == capture)
            flags[index] = _continuous_zone(dist[index], seg[index], window_mm, min_fill, max_breaks,
                                            dense_mm, dense_breaks)
    for p, flag in zip(profiles, flags):
        p.isContinuousZone = bool(flag)


def _continuous_zone(dist: np.ndarray, seg: np.ndarray, window_mm: float, min_fill: float, max_breaks: int,
                     dense_mm: float = CONTINUOUS_ZONE_DENSE_MM,
                     dense_breaks: int = CONTINUOUS_ZONE_DENSE_BREAKS) -> np.ndarray:
    """`classify_continuous_zones` for one run: `dist` = belt travel per profile (mm), `seg` = filament flag.
    Every window starts at a profile and spans the profiles j .. e-1 whose travel adds up to `window_mm`."""
    n = dist.size
    start = np.concatenate([[0.0], np.cumsum(dist)])           # belt position where profile i begins (i = 0..n)
    filled = np.concatenate([[0.0], np.cumsum(dist * seg)])    # filament length up to there
    ends = np.zeros(n)
    ends[:-1] = seg[:-1] & ~seg[1:]                            # a filament ends after profile i (a break)
    breaks = np.concatenate([[0.0], np.cumsum(ends)])
    end = np.searchsorted(start, start[:n] + window_mm, side="left")  # first boundary at or past the window end
    j = np.flatnonzero(end <= n)                                       # only windows of full length
    e = end[j]
    fill = (filled[e] - filled[j]) / np.maximum(start[e] - start[j], 1e-12)
    ok = (fill >= min_fill) & (breaks[e] - breaks[j] <= max_breaks)
    covered = np.zeros(n + 1)                                  # union of the passing windows [j, e)
    np.add.at(covered, j[ok], 1)
    np.add.at(covered, e[ok], -1)
    zone = np.cumsum(covered)[:n] > 0
    return _trim_zone_edges(zone, seg, start[:n], dense_mm, dense_breaks)


def _trim_zone_edges(zone: np.ndarray, seg: np.ndarray, pos: np.ndarray, dense_mm: float,
                     dense_breaks: int) -> np.ndarray:
    """Cut each zone back to its last break when `dense_breaks` more breaks follow that break within `dense_mm`
    (`pos` = belt position per profile, mm): the zone then ends where the breaking zone begins instead of one
    piece into it. Mirrored at the zone start, looking back from its first break. A break = a gap with
    filament (`seg`) on both sides; only the zone's outermost breaks are tested, so no holes appear inside."""
    n = seg.size
    gaps = [(int(r[0]), int(r[-1])) for r in _contiguous_runs(~seg) if r[0] > 0 and r[-1] < n - 1]
    out = zone.copy()
    for run in _contiguous_runs(zone):
        a, b = int(run[0]), int(run[-1])
        inside = [g for g in gaps if a < g[0] and g[1] < b]
        if not inside:
            continue
        last, first = inside[-1], inside[0]
        ahead = [g for g in gaps if g[0] > b and pos[g[0]] - pos[last[0]] <= dense_mm]
        if len(ahead) >= dense_breaks:
            out[last[0]:b + 1] = False
        behind = [g for g in gaps if g[1] < a and pos[first[0]] - pos[g[0]] <= dense_mm]
        if len(behind) >= dense_breaks:
            out[a:first[1] + 1] = False
    return out

def translate_floor_to_zero(profiles: list[profileData]):
    for p in profiles:
        m,b = get_baseline_from_profileBorder(p.x,p.z)
        p.z = p.z-b
    return profiles

def rotate_pointcloud(profiles: list[profileData]):
    for p in profiles:
        m,b = get_baseline_from_profileBorder(p.x,p.z)

        angle_deg = np.arctan(m)*180/np.pi

        angle_rad = -np.pi/180 * angle_deg
        R = np.array([
            [np.cos(angle_rad), -np.sin(angle_rad)],
            [np.sin(angle_rad),  np.cos(angle_rad)]
        ])
        points =np.column_stack((p.x, p.z))
        rotatedPoints = points @ R.T
        p.x = rotatedPoints[:,0]
        p.z = rotatedPoints[:,1]


def rotate_and_shift_uniform(profiles: list[profileData]):
    """Level all profiles with one representative (median) rotation and shift.

    Applies the median per-profile tilt and floor offset to every profile, so the real
    height differences between profiles are preserved (only a common tilt/offset removed).
    Median is robust to the bad baseline fits of profiles containing filament. Returns the uniform transform
    as ``(angle, offset)`` (angle in radians) so it can be inverted later to recover the
    pre-leveling coordinates without reloading the raw file (see ``unlevel_profiles``).
    """
    # median tilt angle across profiles (from each floor slope)
    angles = []
    for p in profiles:
        if p.x.shape[0] < MIN_PROFILE_POINTS:  # too short for a reliable fit
            continue
        m, b = get_baseline_from_profileBorder(p.x, p.z)
        angles.append(-np.arctan(m))  # sign matches rotate_pointcloud
    angle = float(np.median(angles)) if angles else 0.0

    c, s = np.cos(angle), np.sin(angle)
    R = np.array([[c, -s], [s, c]])
    for p in profiles:
        pts = np.column_stack((p.x, p.z)) @ R.T
        p.x = pts[:, 0]
        p.z = pts[:, 1]

    # median floor height across the now-rotated profiles; also store each profile's
    # floor fit (m, b) so the baseline plot can reuse it instead of refitting
    offsets = []
    for p in profiles:
        if p.x.shape[0] < MIN_PROFILE_POINTS:  # too short for a reliable fit
            p.m = p.b = None
            continue
        m, b = get_baseline_from_profileBorder(p.x, p.z)
        p.m, p.b = m, b
        offsets.append(b)
    offset = float(np.median(offsets)) if offsets else 0.0
    for p in profiles:
        p.z = p.z - offset
        if p.b is not None:
            p.b -= offset  # keep the stored intercept in the final (shifted) coordinates

    print(f"rotate_and_shift_uniform: angle = {np.degrees(angle):.3f} deg, shift = {offset:.2f}")
    return angle, offset


def unlevel_profiles(profiles: list[profileData], angle: float, offset: float) -> list[profileData]:
    """Invert `rotate_and_shift_uniform` to recover each profile's pre-leveling (raw) x/z.

    The forward leveling is one uniform transform for every profile — rotate by `R` (from `angle`,
    radians) then subtract `offset` from z — so it is exactly invertible: add the offset back, then
    rotate by `R` (`R` is orthogonal, so `@ R` undoes the forward `@ R.T`). Returns new lightweight
    `profileData` (name + raw x/z only) — enough to draw the "before" overlay without reloading the
    raw file. Exact for the uniform leveling only; the dormant per-profile levelling would need
    per-profile parameters instead.
    """
    c, s = np.cos(angle), np.sin(angle)
    R = np.array([[c, -s], [s, c]])
    restored = []
    for p in profiles:
        pts = np.column_stack((p.x, p.z + offset)) @ R  # unshift z, then unrotate
        restored.append(profileData(p.name, pts[:, 0], pts[:, 1]))
    return restored


# z above this (100~1 mm) seeds a confident filament point; at/below it is floor.
FLOOR_POINT_THRESHOLD = 250
# grow the filament into connected points down to this height (20~0.2 mm); below stays floor.
PROFILE_GROW_THRESHOLD = 150
MIN_SEED_LENGTH = 3   # a filament core must span >= this many points (rejects lone spikes)
PROFILE_FILL_GAP = 5  # fill interior floor gaps up to this many points to solidify the filament

# Positional prior: the filament sits near the scan's middle, so points far from centre need more
# height to count as filament (suppresses raised edge floor being mislabelled). The penalty is 0
# within a central plateau, ramping to EDGE_HEIGHT_PENALTY at the edge; added to the seed and
# grow thresholds. t = |x - centre| / half-width (0 = centre, 1 = edge).
FILAMENT_CENTER_HALFWIDTH = 0.4   # central |t| with no penalty (real filaments fade out by ~0.45)
EDGE_HEIGHT_PENALTY = 400     # z units (~4 mm) added to the filament thresholds at the edge

def position_height_penalty(x: np.ndarray) -> np.ndarray:
    """Per-point height penalty (z units) rising from 0 in the centre to EDGE_HEIGHT_PENALTY
    at the profile edges, so points far from the middle need more height to be classed as filament."""
    lo, hi = float(np.min(x)), float(np.max(x))
    half = 0.5 * (hi - lo)
    if half == 0:
        return np.zeros_like(x, dtype=float)
    t = np.abs((x - 0.5 * (lo + hi)) / half)                          # 0 centre .. 1 edge
    ramp = np.clip((t - FILAMENT_CENTER_HALFWIDTH) / (1.0 - FILAMENT_CENTER_HALFWIDTH), 0.0, 1.0)
    return EDGE_HEIGHT_PENALTY * ramp

def _categorization_height(p: profileData, use_profile_baseline: bool) -> np.ndarray:
    """Point heights used for the floor/filament thresholds.

    Default: the uniform (median) levelled z, which keeps the real height differences between
    profiles (good for visualisation). With use_profile_baseline, heights are measured above
    each profile's OWN floor fit (p.m, p.b) as z - (m*x + b), so every profile's floor sits at
    0 regardless of how it deviates from the dataset median (removes residual per-profile tilt/
    offset). Falls back to z when the profile has no stored fit.
    """
    if use_profile_baseline and p.m is not None and p.b is not None:
        return p.z - (p.m * p.x + p.b)
    return p.z

def categorize_floor_points(profiles: list[profileData], threshold: float = FLOOR_POINT_THRESHOLD,
                            use_profile_baseline: bool = False):
    """Set floorMask (True = floor) by height plus a positional prior: floor where
    height <= threshold + position penalty (edge points need more height to seed filament).

    height is the uniform (median) levelled z by default, or each profile's own floor-relative
    height when use_profile_baseline is set (see _categorization_height). Non-destructive,
    vectorised. Pair with grow_profile_points (same flag) to add the filament flanks.
    """
    for p in profiles:
        height = _categorization_height(p, use_profile_baseline)
        p.floorMask = height <= threshold + position_height_penalty(p.x)


def _runs_at_least(mask: np.ndarray, min_len: int) -> np.ndarray:
    """Keep only contiguous True runs of length >= min_len."""
    out = np.zeros_like(mask)
    idx = np.flatnonzero(mask)
    if idx.size:
        for run in np.split(idx, np.flatnonzero(np.diff(idx) > 1) + 1):
            if run.size >= min_len:
                out[run] = True
    return out


def _fill_interior_gaps(filament: np.ndarray, max_gap: int) -> np.ndarray:
    """Fill floor gaps <= max_gap that are flanked by filament on both sides."""
    out = filament.copy()
    idx = np.flatnonzero(~filament)
    if idx.size:
        for run in np.split(idx, np.flatnonzero(np.diff(idx) > 1) + 1):
            lo, hi = run[0], run[-1]
            if 0 < lo and hi < filament.size - 1 and run.size <= max_gap and filament[lo - 1] and filament[hi + 1]:
                out[run] = True
    return out


def grow_profile_points(profiles: list[profileData], low_threshold: float = PROFILE_GROW_THRESHOLD,
                        min_seed_length: int = MIN_SEED_LENGTH, max_gap: int = PROFILE_FILL_GAP,
                        use_profile_baseline: bool = False):
    """Hysteresis: a run of points above the grow threshold touching a filament seed becomes filament.

    Seeds shorter than min_seed_length are ignored (lone spikes); after growing, interior
    floor gaps up to max_gap are filled. Recovers flanks and keeps the filament solid; isolated
    low bumps and true floor stay floor. The grow threshold is raised toward the edges by the
    positional prior, so the filament is not grown into raised edge floor. use_profile_baseline sets
    the grow height basis; it is usually the same as categorize_floor_points's, but may differ
    (seed on one basis, grow on another) — as configured in process_profiles. Assumes ordered
    points. Updates floorMask.
    """
    for p in profiles:
        if p.floorMask is None:
            continue
        seed = _runs_at_least(~p.floorMask, min_seed_length)   # filament cores, lone spikes dropped
        candidate = _categorization_height(p, use_profile_baseline) > low_threshold + position_height_penalty(p.x)
        filament = np.zeros(p.z.shape, dtype=bool)
        if candidate.any():
            idx = np.flatnonzero(candidate)
            for run in np.split(idx, np.flatnonzero(np.diff(idx) > 1) + 1):
                if seed[run].any():       # run touches a filament core -> whole run is filament
                    filament[run] = True
        p.floorMask = ~_fill_interior_gaps(filament, max_gap)


def moving_average(arr, window_size):
    kernel = np.ones(window_size) / window_size
    return np.convolve(arr, kernel, mode='same')

BASELINE_FIT_ITERS = 50  # lower-envelope passes; enough to descend past the curled edge

def get_baseline_from_profileBorder(x, y, borderPoints=150, iters=BASELINE_FIT_ITERS):
    """Fit the floor line (m, b) from the border points, robust to the raised paper edge.

    Iterative lower-envelope: pull points above the current fit down onto it and refit, so
    the line descends past the curled-up edge (and any filament intruding into the border) onto
    the flat floor instead of averaging through them.
    """
    n = borderPoints
    bx = np.concatenate([x[:n], x[-n:]])
    work = np.concatenate([y[:n], y[-n:]]).astype(float)
    m, b = np.polyfit(bx, work, 1)
    for _ in range(iters):
        work = np.minimum(work, m * bx + b)  # clip raised points down to the fit
        m, b = np.polyfit(bx, work, 1)
    return m, b
