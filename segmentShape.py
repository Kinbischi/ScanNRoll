"""Per-segment shape features: how a filament segment's cross-section evolves along the print path.

================================ SEGMENT PROCESSING SUMMARY ================================
A *segment* is a maximal run of `isSegment` profiles (cleaned filament, from `clean_flat_runs`). A printed
filament typically starts with a short ramp, thins slightly along a plateau, then ruptures abruptly at the end.
`measure_segment_shape` turns each segment into one signal and measures that behaviour.

THE SIGNAL
  S(s) = `areaShoelace` (filament cross-section) per profile, vs s = along-path arc-length in mm
  (cumulative `profile_advance_distances`, physical from `rollerbandSpeedAtScan`). S — and the outer width and
  the height, smoothed alike — is median-smoothed over `SEGMENT_SHAPE_SMOOTH_MM` (3 mm of belt, at least
  `SEGMENT_SHAPE_SMOOTH_MIN` profiles: a window in mm, so every belt speed and scan rate is smoothed alike — 7
  profiles at May 0.10 m/s, where the analysis was tuned, 3 at September 0.22 m/s) so a single jittery profile
  can't distort it, while the ~10-20 mm rupture cliff stays sharp (a median filter keeps a monotone cliff).
  `bodyLevel` = the median of S over the middle 20-80 % of the segment (`SEGMENT_BODYLEVEL_WINDOW`) = the
  reference "normal" cross-section, used to normalise the features.

PARTITIONING (boundaries derived on plateau bands around the body levels, so the debug flag matches exactly
what the features use). Along one segment:
  start ramp ─▶ BODY plateau ─▶ (shoulder) ─▶ RUPTURE cliff
  - body_start = where the cross-section has settled: the later of where the area settles into its band
    (±`SEGMENT_BODY_BAND`, 15 %) and where the outer width settles into ±`SEGMENT_BODY_WIDTH_BAND` (10 %) of its
    own body level, each staying there for `SETTLE_SPAN_MM` (3 mm) (`_settle_index`). For each signal a
    prominent *leading* bulge — more than its band above the level within the first `HEAD_BULGE_FRAC` of the
    segment — is skipped first (May segments start ~50 % taller; that bulge must not count as body); a signal
    with no/little bulge (or a mid-segment dome/spike) settles from the start, so the body isn't pushed late.
  - BODY = the plateau: body_start .. body_end, where body_end = the last area-in-band point held back at least
    `SEGMENT_BODY_RUPTURE_MARGIN_MM` (3 mm) before the cliff top (or the segment end if it never ruptures),
    so the pre-rupture roll-off stays out of the taper fit. The taper is fit over this plateau.
  - rupture_start = the top of the terminal cliff: the steepest descent in the segment's back half, walked
    left to where the slope is still >= `RUPTURE_START_GFRAC` of that peak steepness (`_rupture_start`).
  - A segment "ruptures" only if its end level (median of S over the last `SEGMENT_END_SPAN_MM`, 3 mm) is
    < `RUPTURE_GATE_FRAC` (40 %) of bodyLevel; otherwise it ended thick (sort-out 6).
  - The start ramp and the body->rupture shoulder are NOT used by any feature -> left unclassified.

THE FEATURES (broadcast onto every profile of the segment, like segmentVolume; physical units):
  - body thinning family                  the same taper measured on THREE body signals — area (S =
                                          areaShoelace), width (widthOuter) and height (heightP95):
      `segmentBodyAreaThinning`  / `...WidthThinning`  / `...HeightThinning`  (%/mm)
                                          Theil-Sen slope of the signal over the BODY plateau, / its body
                                          level x100 (negative = thinning). Robust median-slope fit.
      `segmentBodyAreaSteadiness`/ `...WidthSteadiness`/ `...HeightSteadiness` (-1..1)
                                          Spearman(signal, s) over the body: -1 = steadily thinning, ~0 = wavy.
  - `segmentCriticalArea` (mm^2)          S at rupture_start = the cross-section at which failure begins
                                          (a lower bound: the last cross-section still detected as filament).
  - `segmentCriticalWidth` (mm)           widthOuter at rupture_start = the outer width at that same profile
                                          (the width analogue of segmentCriticalArea).
  - `segmentRuptureLength` (mm)           arc-length rupture_start .. end = the cliff length (short = snap).
  - `segmentSection` (1/2, else NaN)      per-profile DEBUG flag (varies within the segment): 1 body,
                                          2 rupture; the start ramp + shoulder are NaN. Shows exactly the
                                          regions used above.
  (`segmentHeadOvershoot`, the start ramp's peak over the body level, was removed 2026-12: September
  segments start thin and grow, so it came out negative on 98 % of them — it measured the ramp, not a bulge.)

WEIRD-SEGMENT SORT-OUT (`segmentShapeStatus`, a per-segment 0-6 DEBUG code; the shape features above are set
only for status 0 = KEPT, so weird segments drop out of the thinning plots but you can SEE why each is out):
  0 kept | 1 too short (< 50 mm) | 2 continuous filament (mostly in a continuous zone, `isContinuousZone`) |
  3 degenerate (no body) | 4 tiny body (plateau < `MIN_BODY_LENGTH_MM` -> a steep, unreliable taper) |
  5 erratic width (checked over the WHOLE segment, before any phasing: its local width rises above
    `ERRATIC_WIDTH_PEAK` (1.5) x its median width anywhere, or dips below `ERRATIC_WIDTH_HOLE` (0.5) x between two
    stretches of normal width — what a normal segment never does; mostly the laser seeing a second object next
    to the bead, or losing the bead, so the width is not the bead's) |
  6 thick end, paper slip (it ended at >= `RUPTURE_GATE_FRAC` of its body level instead of thinning into a
    rupture: 7 of 1,016 analysed segments in 2026-12, often followed by an unusually long gap — probably the
    paper slipping on the belt, a set-up issue).
  The stored length/volume stay on every segment, but the plots read every per-segment value — length and
  volume included — from kept segments only (`profileProcessingAlgorithms.analysis_runs`).

WHY THESE CHOICES (validated on 120 real Exp1 segments):
  - The body is the *actual* plateau (band-based), not a fixed 25-75 % window: the fixed window mis-samples
    (its edges land in dips/ramps for many segments). The band-body taper is self-robust (Spearman 0.99 to
    the band width, 0.998 to the smoothing) and representative.
  - A separate "rupture sharpness" was rejected as smoothing-fragile; `segmentRuptureLength` is the
    abruptness measure. `segmentSettleLength` was dropped as soft. `segmentCriticalWidth` (the outer width
    at the same rupture profile as `segmentCriticalArea`) is kept for the per-segment proportionality checks.
  - Only *discrete* segments are analysed: at least `SEGMENT_SHAPE_MIN_LENGTH_MM` (50 mm) long and not mostly
    in a continuous zone. Below 50 mm the taper is noisy (a mm cut, not a profile-count cut, so it holds across
    belt speeds); a segment in a continuous zone is a piece of continuous filament — between occasional
    ruptures, or one long uninterrupted print — with no single startup/rupture life. There is no length limit:
    a segment longer than the zone window (1 m) always lies in a continuous zone (until 2026-12 a > 600 mm rule
    did this job; it caught no segment the zone misses).
  - The body ends `SEGMENT_BODY_RUPTURE_MARGIN_MM` before the cliff so the pre-rupture roll-off does not bias
    the taper (previously body_end could touch the cliff top, or run to the last profile on a non-rupturing run).
  - Everything is arc-length (mm) based — the smoothing window too (since 2026-12; it was 7 profiles, 2.5-9 mm
    depending on speed and scan rate) — so the features are speed-robust; a segment's median speed and the
    per-run aggregation live in the feature-vs-PLC stepwise plot (compare rupture/thinning vs belt speed).
  - The body starts where the WIDTH has settled too (2026-12): width is the steadier signal (IQR 5 % of its
    median in the middle of a segment, area 10 %), so a bead still spreading at its start stays out of the
    body; requiring the area as well keeps May's tall start out of it.
============================================================================================

Sits one layer above `profileProcessingAlgorithms` (reuses its run helpers + physical spacing); composed
by the `profileProcessing.py` entry point after the PLC join. Units: `areaShoelace` is in profile-unit^2
(1 unit = 1e-4 mm^2), arc-length in profile units (1 unit = 0.01 mm); features are stored in physical
units (mm, mm^2, %/mm, %, dimensionless).
"""
import numpy as np
from scipy.stats import spearmanr, theilslopes

from profilePointsClass import profileData
from profileProcessingAlgorithms import (
    PROFILE_UNITS_TO_MM,
    SEGMENT_KEPT_STATUS,
    _contiguous_runs,
    _segment_mask,
    continuous_zone_flags,
    in_continuous_zone,
    profile_advance_distances,
)

AREA_UNITS_TO_MM2 = 1e-4          # 1 area unit (profile-unit^2) = 1e-4 mm^2 (matches FEATURE_DISPLAY areaShoelace)
SEGMENT_SHAPE_SMOOTH_MM = 3.0     # median-filter window along the segment (mm of belt) for the area / width / height signals
SEGMENT_SHAPE_SMOOTH_MIN = 3      # ... but at least this many profiles (the window is always an odd profile count)
SEGMENT_BODYLEVEL_WINDOW = (0.20, 0.80)  # arc-length fraction the robust body level (median scalar) is taken over
SEGMENT_BODY_BAND = 0.15          # the body plateau = where |A - body| <= this fraction of body (settle-in + body-end)
SEGMENT_BODY_WIDTH_BAND = 0.10    # the width has settled when within this fraction of its own body level (quieter than area)
SETTLE_SPAN_MM = 3.0             # a signal has settled where it first stays inside its band for this many mm (sustained)
HEAD_BULGE_FRAC = 0.25            # a head bulge is a prominent peak within this leading fraction; only then does the settle search start after it (a mid-segment dome/spike is NOT a head bulge -> body starts early)
RUPTURE_START_GFRAC = 0.25        # cliff top: walk left from the steepest descent while slope <= this fraction of it
RUPTURE_GATE_FRAC = 0.40          # a segment "ruptures" if its end level < this * body level (else: thick end, sort-out 6)
SEGMENT_END_SPAN_MM = 3.0         # end level = median of the signal over the last this-many mm (a few profiles at every speed)
SEGMENT_BODY_RUPTURE_MARGIN_MM = 3.0  # the body plateau must end at least this far before the cliff top / segment end (keeps the pre-rupture roll-off out of the taper fit)
# Which segments are shape-analysed. Below SEGMENT_SHAPE_MIN_LENGTH_MM (physical arc-length) a segment is too
# short to shape-analyse stably (its taper is noisy); a segment lying mostly in a continuous zone
# (`profileProcessingAlgorithms.in_continuous_zone`) is a piece of continuous filament, not a discrete segment.
SEGMENT_SHAPE_MIN_LENGTH_MM = 50.0  # segments shorter than this are not shape-analysed (features stay None)
# Weird-segment sort-out (shape analysis only; see segmentShapeStatus). A segment whose plateau is shorter than
# MIN_BODY_LENGTH_MM gives a degenerate (steep, unreliable) taper. A segment with an ERRATIC WIDTH is checked over
# its whole length (`_erratic_width`, on the 3 mm-smoothed outer width relative to its median): a normal segment's
# width rises from its start, holds a plateau and falls into the cliff, and stays below 1.35 x its median in 98 %
# of the 1,028 analysed segments (2026-12); anything from 1.4-1.6 x / 0.4-0.5 x flags the same 18-20 segments.
# (Replaced in 2026-12 the body-based "high width change" rule — width range over the body > 40 % — which caught
# beads still spreading at their start rather than measurement trouble.)
MIN_BODY_LENGTH_MM = 15.0        # sort out if the body plateau is shorter than this (catches degenerate tapers)
ERRATIC_WIDTH_PEAK = 1.5         # erratic if the local width rises above this x the segment's median width anywhere
ERRATIC_WIDTH_HOLE = 0.5         # ... or dips below this x it between two stretches of normal width (a hole)
ERRATIC_WIDTH_NORMAL = 0.8       # "normal width" for the hole test: reached on both sides of the dip (so the start
                                 # ramp and the rupture cliff, normal on one side only, are no hole)

# segmentSection phase codes (NaN elsewhere = start ramp + shoulder, unused by any feature):
_SECTION_BODY, _SECTION_RUPTURE = 1.0, 2.0

# segmentShapeStatus codes: 0 = kept (shape-analysed); 1-6 = sorted out of the shape analysis, with the reason.
_STATUS_KEPT, _STATUS_TOO_SHORT, _STATUS_CONTINUOUS = SEGMENT_KEPT_STATUS, 1.0, 2.0
_STATUS_DEGENERATE, _STATUS_TINY_BODY, _STATUS_ERRATIC_WIDTH, _STATUS_THICK_END = 3.0, 4.0, 5.0, 6.0

_SEGMENT_SHAPE_FIELDS = ("segmentBodyAreaThinning", "segmentBodyAreaSteadiness",
                         "segmentBodyWidthThinning", "segmentBodyWidthSteadiness",
                         "segmentBodyHeightThinning", "segmentBodyHeightSteadiness",
                         "segmentCriticalArea", "segmentCriticalWidth", "segmentRuptureLength")


def _smoothing_window(spacing_mm: float) -> int:
    """Odd median-filter window (profiles) spanning `SEGMENT_SHAPE_SMOOTH_MM` of belt at a profile spacing of
    `spacing_mm` (mm), at least `SEGMENT_SHAPE_SMOOTH_MIN`."""
    if not np.isfinite(spacing_mm) or spacing_mm <= 0:
        return SEGMENT_SHAPE_SMOOTH_MIN | 1
    return max(SEGMENT_SHAPE_SMOOTH_MIN, round(SEGMENT_SHAPE_SMOOTH_MM / spacing_mm)) | 1


def _median_smooth(y: np.ndarray, window: int) -> np.ndarray:
    """Centred nan-aware median filter (window in samples): each output is the median of the finite
    values in the window, so isolated NaNs (degenerate profiles) don't spread. NaN where all-NaN."""
    n = y.shape[0]
    out = np.full(n, np.nan)
    h = window // 2
    for i in range(n):
        w = y[max(0, i - h): i + h + 1]
        w = w[np.isfinite(w)]
        if w.size:
            out[i] = float(np.median(w))
    return out

def _nearest_finite(arr: np.ndarray, i: int) -> float:
    """The value at index i, or the nearest finite value on either side; NaN if none is finite."""
    if 0 <= i < arr.size and np.isfinite(arr[i]):
        return float(arr[i])
    for d in range(1, arr.size):
        for j in (i - d, i + d):
            if 0 <= j < arr.size and np.isfinite(arr[j]):
                return float(arr[j])
    return np.nan

def _settle_index(s: np.ndarray, sig: np.ndarray, level: float, band_frac: float) -> "int | None":
    """Index where the smoothed signal `sig` has settled: the first point where it enters and stays within
    `band_frac` of its body `level` for SETTLE_SPAN_MM (where it settles onto the plateau). None if it never does.

    Only a genuine *head bulge* — a prominent peak (> the band above the level) within the leading
    HEAD_BULGE_FRAC of the segment — makes the search start *after* the bulge, so the bulge isn't counted as
    body. A signal with no/little bulge (or whose maximum is a mid-segment dome or a stray spike) is scanned from
    the start, so the body isn't pushed late by a peak that isn't a leading bulge. Used for the area and the
    outer width; the body starts where both have settled.
    """
    L = s[-1]
    finite = np.isfinite(sig)
    band = band_frac * level
    early = np.flatnonzero((s <= HEAD_BULGE_FRAC * L) & finite)
    scan_from = 0
    if early.size:
        peak = int(early[np.argmax(sig[early])])
        if sig[peak] - level > band:         # a prominent leading bulge -> settle only after it
            scan_from = peak
    for i in range(scan_from, s.size):
        if finite[i] and abs(sig[i] - level) <= band:
            j = i
            while j < s.size and s[j] - s[i] < SETTLE_SPAN_MM:
                j += 1
            window = sig[i:j][np.isfinite(sig[i:j])]
            if window.size and np.all(np.abs(window - level) <= band):
                return i
    return None

def _rupture_start(s: np.ndarray, A: np.ndarray) -> "int | None":
    """Rupture-start index = top of the terminal cliff: find the steepest descent p in the terminal half
    of the segment, then walk left while the slope is still >= RUPTURE_START_GFRAC of the peak steepness.

    (`A` is already median-smoothed, so the single steepest gradient is not a spike — a robustness check
    on the real data found it only ~11% steeper than a locally-averaged version; see the module history.)
    """
    g = np.gradient(A, s)
    idx = np.flatnonzero((s > 0.5 * s[-1]) & np.isfinite(g))
    if idx.size == 0:
        return None
    p = int(idx[np.argmin(g[idx])])
    if not np.isfinite(g[p]) or g[p] >= 0:
        return None
    k = p
    while k > 0 and np.isfinite(g[k]) and g[k] <= RUPTURE_START_GFRAC * g[p]:
        k -= 1
    return k

def _thinning_pair(sig: np.ndarray, s: np.ndarray, idx: np.ndarray, level: float) -> "tuple[float, float]":
    """(thinning rate %/mm, steadiness) of one signal over the body indices `idx`, normalised by `level`.

    Thinning = Theil-Sen slope of `sig` vs arc-length `s` over `idx`, / `level` x100 (negative = thinning).
    Steadiness = Spearman(`sig`, `s`) over the same points (-1 = steadily thinning, ~0 = wavy). Both NaN if
    fewer than 5 finite samples or `level` is non-positive. Used identically for area / width / height.
    """
    j = idx[np.isfinite(sig[idx])]
    if j.size < 5 or not np.isfinite(level) or level <= 0:
        return np.nan, np.nan
    thin = 100.0 * float(theilslopes(sig[j], s[j])[0]) / level
    r = spearmanr(s[j], sig[j])[0]
    return thin, (float(r) if np.isfinite(r) else np.nan)

def _erratic_width(W: np.ndarray) -> bool:
    """Whether a segment's smoothed outer width `W` (along its whole length) is erratic: it rises above
    ERRATIC_WIDTH_PEAK x its median anywhere, or dips below ERRATIC_WIDTH_HOLE x its median between two stretches
    that reach ERRATIC_WIDTH_NORMAL x it (a hole — the start ramp and the rupture cliff reach normal width on one
    side only). False when the segment has no width value."""
    finite = np.isfinite(W)
    if not finite.any():
        return False
    median = float(np.median(W[finite]))
    if median <= 0:
        return False
    rel = np.where(finite, W / median, np.nan)
    if float(np.nanmax(rel)) > ERRATIC_WIDTH_PEAK:
        return True
    reached = np.where(finite, rel, -np.inf)
    normal_before = np.maximum.accumulate(reached) >= ERRATIC_WIDTH_NORMAL           # normal width at or before i
    normal_after = np.maximum.accumulate(reached[::-1])[::-1] >= ERRATIC_WIDTH_NORMAL  # ... at or after i
    return bool(np.any(finite & normal_before & normal_after & (reached < ERRATIC_WIDTH_HOLE)))


def _segment_shape_values(s: np.ndarray, A: np.ndarray, W: np.ndarray, H: np.ndarray
                          ) -> "tuple[float, dict | None, np.ndarray | None]":
    """Compute the per-segment shape features (and sort-out status) from the smoothed area signal A(s),
    outer-width signal W(s) and height signal H(s) (arc-length s in mm). Returns:

    - `status`: a `segmentShapeStatus` code (`_STATUS_*`) — 0 kept, else the reason it was sorted out of
      the shape analysis (3 degenerate, 4 tiny body, 5 erratic width, 6 thick end / paper slip).
    - `values`: the thinning/shape features (physical units) — the area/width/height thinning + steadiness
      pairs and the rupture features — only for a KEPT segment, else None.
    - `sections`: the per-profile `segmentSection` phase code array — only for a KEPT segment, else None.

    Regions (detected on the plateau bands, so the flag matches what the features use): the **body** = the
    plateau from `body_start` (where both the area — ±SEGMENT_BODY_BAND — and the outer width —
    ±SEGMENT_BODY_WIDTH_BAND — have settled) to `body_end` (last area-in-band point, held
    SEGMENT_BODY_RUPTURE_MARGIN_MM before the cliff top / segment end); the **rupture** = `[rupture_start, end]`
    (cliff); the **start** ramp `[0, body_start)` and the **shoulder** `[body_end, rupture_start)` are left
    unclassified (NaN). The body levels are fixed-window (20-80%) robust median scalars.
    """
    L = float(s[-1])
    finite = np.isfinite(A)
    if L <= 0 or finite.sum() < 5:
        return _STATUS_DEGENERATE, None, None
    if _erratic_width(W):                          # whole-segment check, before any phasing
        return _STATUS_ERRATIC_WIDTH, None, None
    blo, bhi = SEGMENT_BODYLEVEL_WINDOW
    bmask = (s >= blo * L) & (s <= bhi * L) & finite
    body = float(np.median(A[bmask])) if bmask.any() else np.nan
    if not np.isfinite(body) or body <= 0:
        return _STATUS_DEGENERATE, None, None
    band = SEGMENT_BODY_BAND * body
    w_win = W[bmask][np.isfinite(W[bmask])]
    w_level = float(np.median(w_win)) if w_win.size else np.nan  # the width's own body level

    # rupture gate + cliff top (needed before the body, since the body ends where the plateau meets the cliff)
    etail = finite & (s >= L - SEGMENT_END_SPAN_MM)
    end_level = float(np.median(A[etail])) if etail.any() else np.nan
    ruptures = bool(np.isfinite(end_level) and end_level < RUPTURE_GATE_FRAC * body)
    rupture_start = _rupture_start(s, A) if ruptures else None

    # body plateau = within the band, from body_start (area AND width have settled) to body_end, held back at
    # least SEGMENT_BODY_RUPTURE_MARGIN_MM before the cliff top (or the segment end, if it never ruptures).
    # A segment without any width value settles on the area alone.
    body_start = _settle_index(s, A, body, SEGMENT_BODY_BAND)
    if body_start is not None and np.isfinite(w_level) and w_level > 0:
        width_start = _settle_index(s, W, w_level, SEGMENT_BODY_WIDTH_BAND)
        body_start = None if width_start is None else max(body_start, width_start)
    body_end = None
    if body_start is not None:
        end_bound = (s[rupture_start] if rupture_start is not None else L) - SEGMENT_BODY_RUPTURE_MARGIN_MM
        upper = rupture_start if rupture_start is not None else A.size - 1
        region = np.arange(body_start, upper + 1)
        inband = region[finite[region] & (np.abs(A[region] - body) <= band) & (s[region] <= end_bound)]
        body_end = int(inband[-1]) if inband.size else body_start
    if body_start is None or body_end is None or body_end <= body_start:
        return _STATUS_DEGENERATE, None, None
    idx = np.arange(body_start, body_end + 1)
    idx = idx[finite[idx]]
    if idx.size < 5:
        return _STATUS_DEGENERATE, None, None

    # --- weird-segment sort-out (priority: tiny body -> thick end; the erratic width was checked first) ---
    if float(s[body_end] - s[body_start]) < MIN_BODY_LENGTH_MM:
        return _STATUS_TINY_BODY, None, None       # plateau too short -> unreliable taper
    if not ruptures:
        return _STATUS_THICK_END, None, None       # ended thick (probably paper slip), not a drawn rupture

    # --- KEPT: compute the thinning family (area/width/height) + rupture + the section flag ---
    out: dict[str, float] = {}
    # body thinning family: the same taper measured on area, width (widthOuter) and height (heightP95) over the
    # body plateau `idx`, each normalised by its own body level (median over the 20-80% window `bmask`).
    out["segmentBodyAreaThinning"], out["segmentBodyAreaSteadiness"] = _thinning_pair(A, s, idx, body)
    out["segmentBodyWidthThinning"], out["segmentBodyWidthSteadiness"] = _thinning_pair(W, s, idx, w_level)
    h_win = H[bmask][np.isfinite(H[bmask])]
    out["segmentBodyHeightThinning"], out["segmentBodyHeightSteadiness"] = _thinning_pair(
        H, s, idx, float(np.median(h_win)) if h_win.size else np.nan)
    # rupture (a KEPT segment ruptured): critical cross-section + outer width at the cliff top + the cliff length
    if rupture_start is not None:
        out["segmentCriticalArea"] = _nearest_finite(A, rupture_start) * AREA_UNITS_TO_MM2    # mm^2
        out["segmentCriticalWidth"] = _nearest_finite(W, rupture_start) * PROFILE_UNITS_TO_MM  # mm
        out["segmentRuptureLength"] = L - float(s[rupture_start])                             # mm
    else:
        out["segmentCriticalArea"] = out["segmentCriticalWidth"] = out["segmentRuptureLength"] = np.nan

    # per-profile section flag: NaN start ramp / shoulder; body; rupture
    sections = np.full(s.size, np.nan)
    sections[body_start:body_end + 1] = _SECTION_BODY
    if rupture_start is not None:
        sections[rupture_start:] = _SECTION_RUPTURE
    return _STATUS_KEPT, out, sections

def measure_segment_shape(profiles: list[profileData]) -> None:
    """Per-segment shape features (thinning / startup / rupture), broadcast onto every profile of the
    segment (like segmentVolume / segmentLength). Computed on the along-path cross-section signal
    areaShoelace (smoothed).

    Every `isSegment` run gets a `segmentShapeStatus` code (0 kept, 1-6 = sorted out of the shape analysis;
    see the module constants). On a sorted-out segment the thinning/shape features + `segmentSection` stay
    None, so it drops out of the thinning plots while the status records why. The stored `segmentLength` /
    `segmentVolume` / `defectLength` still cover every run; the plots read per-segment values from kept
    segments only (`profileProcessingAlgorithms.analysis_runs`).

    Sets on each segment profile (None off-segment or on a sorted-out segment; NaN where a phase is
    absent):

    - `segmentBody{Area,Width,Height}Thinning` (%/mm)     thinning rate over the body plateau, measured on
                                         area (areaShoelace) / width (widthOuter) / height (heightP95); negative = thinning
    - `segmentBody{Area,Width,Height}Steadiness` (-1..1)  how steadily each thins (Spearman of the signal vs arc-length)
    - `segmentCriticalArea` (mm^2)       cross-section at the rupture cliff top (last detected before failure)
    - `segmentCriticalWidth` (mm)        outer width at the rupture cliff top (same profile as criticalArea)
    - `segmentRuptureLength` (mm)        arc-length of the terminal cliff (short = abrupt snap)
    - `segmentSection` (1/2, else NaN)   per-profile phase flag for the heat map: 1 body, 2 rupture; the start
                                         ramp + shoulder are NaN
    - `segmentShapeStatus` (0-6)         per-segment sort-out reason (heat-map debug): 0 kept, 1 too short,
                                         2 continuous filament, 3 degenerate, 4 tiny body, 5 erratic
                                         width, 6 thick end (paper slip)

    Needs `isSegment` (clean_flat_runs) + `isContinuousZone` (classify_continuous_zones) + areaShoelace +
    widthOuter (measure_filament_area / width) + the PLC-joined spacing (profile_advance_distances). Run after
    clean_flat_runs / classify_continuous_zones / measure_run_lengths. See the module constants for the
    (empirical) window and threshold values.
    """
    for p in profiles:
        for f in _SEGMENT_SHAPE_FIELDS:
            setattr(p, f, None)
        p.segmentSection = None       # per-profile phase code (varies within a segment)
        p.segmentShapeStatus = None   # per-segment sort-out reason (None off-segment)

    dist = profile_advance_distances(profiles)
    area = np.array([p.areaShoelace if p.areaShoelace is not None else np.nan for p in profiles], float)
    width = np.array([p.widthOuter if p.widthOuter is not None else np.nan for p in profiles], float)
    height = np.array([p.heightP95 if p.heightP95 is not None else np.nan for p in profiles], float)
    zone = continuous_zone_flags(profiles)

    for run in _contiguous_runs(_segment_mask(profiles)):
        s_mm = np.concatenate([[0.0], np.cumsum(dist[run][1:])]) * PROFILE_UNITS_TO_MM  # arc-length (mm)
        L_mm = float(s_mm[-1])
        # Is it a discrete segment at all? Sorted out before any taper fitting.
        if L_mm < SEGMENT_SHAPE_MIN_LENGTH_MM:
            status, values, sections = _STATUS_TOO_SHORT, None, None
        elif in_continuous_zone(zone, run):
            status, values, sections = _STATUS_CONTINUOUS, None, None
        else:  # smoothing window: SEGMENT_SHAPE_SMOOTH_MM of belt at this segment's profile spacing
            window = _smoothing_window(float(np.median(dist[run][1:])) * PROFILE_UNITS_TO_MM)
            A = _median_smooth(area[run], window)
            W = _median_smooth(width[run], window)
            H = _median_smooth(height[run], window)
            status, values, sections = _segment_shape_values(s_mm, A, W, H)
        for local_i, i in enumerate(run):
            profiles[i].segmentShapeStatus = float(status)         # sort-out reason (broadcast per segment)
            if values is not None and sections is not None:         # KEPT: broadcast the shape features + phase
                profiles[i].segmentSection = float(sections[local_i])
                for f, v in values.items():
                    setattr(profiles[i], f, float(v))
