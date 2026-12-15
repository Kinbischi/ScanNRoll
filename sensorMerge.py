"""Three-sensor merge: bring the two side sensors of a capture into the centre sensor's frame.

A three-sensor capture holds, per trigger, one profile from the centre sensor (top-down) and one from each
side sensor (about 46 deg to either side, same laser line). The side sensors see the flanks of the bead down
to the floor — what the top-down view hides. This module pairs the frames and aligns the sensors:

1. **Pair** (`pair_frames`): frames of the same trigger are found through each sensor's own frame counter
   (`block_id`); the counter difference between two sensors is one constant over a run. The sensor clocks are
   not used: they are not reliable between sensors (measured drifts of seconds within a run).
2. **Align** (`fit_sensor_transform`): one rigid transform per side sensor and run (a rotation and two shifts)
   takes its raw points into the run's levelled centre frame. The start values come from the data (the side
   sensor's floor line gives angle and height, the bead tops the sideways shift); a robust least-squares fit on
   the surface both sensors see (floor and bead top) refines them. The sensors are mounted rigidly, so the
   transform is fitted once per run and never per profile.

3. **Merge** (`merge_profile`, `merge_profiles`): per profile with a bead, one outline from the three views —
   the right sensor from its floor contact up to the hand-over, the centre sensor for the middle of the bead,
   the left sensor down to its floor contact. What no sensor sees still counts as material (below the lowest
   visible point the outline follows the side sensor's sight line), so the merged area is an upper bound — a
   much tighter one than the top-down view's.

A three-sensor twin's cache keeps the side sensors as they were paired and aligned for its merge (`save_sides`),
and `load_sides` rebuilds them from it — what the views that show the side sensors use, instead of reading the
raw capture again.

Units: profile units (1 unit = 0.01 mm) and degrees, like the rest of the pipeline.
"""
import copy
import logging
from dataclasses import dataclass, field, fields

import numpy as np
from scipy.optimize import least_squares

from profileLoading import SensorFrames, load_side_frames, load_side_sensors, save_side_frames
from profilePointsClass import profileData
from profileProcessingAlgorithms import (
    PROFILE_UNITS_TO_MM, get_baseline_from_profileBorder, measure_filament_area, measure_filament_height,
    width_from_filament_edges,
)

logger = logging.getLogger(__name__)

SIDE_NAMES: tuple[str, str] = ("left", "right")  # the two side sensors, in the order of `Experiment.side_ips`

# --- pairing ---
PAIR_MAX_ARRIVAL_ERROR_S = 0.003  # nearest-arrival pairs further apart than this (half a frame period at 167 Hz)
                                  # are not trusted when the counter offset between two sensors is looked for
PAIR_MIN_AGREEMENT = 0.99         # share of those pairs that must show the same counter offset (else: warning)

# --- alignment: start values ---
SIDE_BORDER_POINTS = 100     # points at either end of a side profile its floor line is fitted on (cf. the centre's 150)
MIN_SIDE_POINTS = 2 * SIDE_BORDER_POINTS + 20  # a side frame with fewer points is not used for the start values
START_SAMPLES = 120          # frames, spread over the run, the start values are taken from
START_TOP_FRACTION = 0.9     # bead points above this share of the bead height: the cap both sensors see completely
MIN_TOP_POINTS = 10          # a cap with fewer points (in either sensor) gives no shift estimate
MIN_FILAMENT_POINTS = 20     # a centre profile with fewer filament points is not used as a bead

# --- alignment: the fit ---
FIT_PROFILE_PAIRS = 400      # profile pairs, spread over the run, the transform is fitted on
FIT_ROUNDS = 3               # rounds of "choose the comparison points with the current transform, then fit"
FIT_TOP_FRACTION = 0.6       # side points above this share of the bead height count as bead top ...
FIT_TOP_HALFWIDTH = 0.3      # ... within this share of the bead width around its middle (the centre sees it well)
FIT_FLOOR_MARGIN = 300.0     # floor is compared at least this far outside the bead (units; 3 mm)
FIT_FLOOR_BAND = 150.0       # ... and only for side points within this height of z = 0 (units; 1.5 mm)
FIT_EDGE_MARGIN = 100.0      # no comparison this close to the ends of the centre profile (units; 1 mm)
FIT_MAX_GAP = 40.0           # centre points further apart than this (units; 0.4 mm) enclose a shadow: no comparison
FIT_GROUP_POINTS = 40        # at most this many comparison points per profile and surface (top / floor)
FIT_LOSS_SCALE = 10.0        # residuals beyond this (units; 0.1 mm) are down-weighted (soft-L1 loss)

# --- frame lag ---
LAG_MAX_FRAMES = 3           # the lag between a side sensor and the centre is looked for within +- this many frames
LAG_HEIGHT_PERCENTILE = 97   # a side frame's bead height: this percentile of its heights over the bead's lane
LAG_LANE_MARGIN = 200.0      # the bead's lane = where the centre's beads lie, widened by this (units; 2 mm)

# --- merge ---
SENSOR_CODES: dict[str, int] = {"centre": 0, "left": 1, "right": 2}  # `profileData.pointSensor` of a merged point
HANDOVER_FRACTION = 0.2        # the centre sensor keeps the middle +- this share of the bead width (it sees the
                               # top squarely); outside it the side sensors take over
SIDE_ON_BEAD_FRACTION = 0.4    # a side point above this share of the bead height, over the bead, is on the bead
SIDE_BEAD_MARGIN = 300.0       # "over the bead" = within the top-down bead edges widened by this (units; 3 mm)
SIDE_FLOOR_WINDOW = (200.0, 600.0)  # the floor level beside the bead: a side sensor's points this far outside the
                               # top-down bead edge (units; 2 to 6 mm)
MIN_FLOOR_POINTS = 5           # ... at least this many, else the side is not used
CONTACT_TOLERANCE = 30.0       # the floor contact: the first side point within this of that floor level (units; 0.3 mm)
SIDE_TAKEOVER = 200.0          # the side sensor's floor replaces the centre's from this far outside the top-down
                               # bead edge inwards (units; 2 mm): it sees the floor under the overhang
MIN_CHAIN_POINTS = 8           # a side sensor's piece of the outline needs at least this many points
MAX_HANDOVER_MISMATCH = 150.0  # side and centre must agree within this where one takes over (units; 1.5 mm), else
                               # the side is not used for that profile
MAX_CROSSING_SEGMENTS = 25     # how far up from the two floor contacts a crossing of the lower ends is looked for

# --- the side sensors in a twin's cache ---
SIDE_STORE_MARGIN = LAG_MAX_FRAMES + 3   # side frames kept before / after those the cache rows pair with: room for
                                         # the frame the merge pairs and the neighbours the viewer offers


@dataclass
class FramePairing:
    """Which side frame belongs to each centre frame (same trigger)."""
    partner: np.ndarray      # per centre frame: index of the side frame of the same trigger, -1 = none (dropped)
    counter_offset: int      # side frame counter minus centre frame counter, for two frames of one trigger
    counter_step: int        # counter units from one frame to the next
    agreement: float         # share of the nearest-arrival pairs that show `counter_offset` (1 = all of them)
    _centre_id: np.ndarray = field(repr=False, default_factory=lambda: np.empty(0, dtype=np.int64))
    _position: dict = field(repr=False, default_factory=dict)   # side frame counter -> side frame index

    @property
    def paired_share(self) -> float:
        """Share of the centre frames that have a side frame (1 = none dropped)."""
        return float(np.mean(self.partner >= 0)) if self.partner.size else 0.0

    def lagged(self, frame_lag: int) -> np.ndarray:
        """Like `partner`, but the side frame `frame_lag` frames later (negative: earlier) than the centre's
        trigger — for a side sensor whose laser line meets the belt a little before or after the centre's."""
        wanted = self._centre_id + self.counter_offset + frame_lag * self.counter_step
        return np.array([self._position.get(int(w), -1) for w in wanted], dtype=np.int64)


@dataclass
class SensorTransform:
    """Rigid transform of a side sensor's raw frame into the run's levelled centre frame, with the agreement
    it reaches there (residual = side height minus centre height at the same x, profile units)."""
    angle_deg: float                 # rotation, counter-clockwise (deg)
    tx: float                        # shift along x after the rotation (profile units)
    tz: float                        # shift along z after the rotation (profile units)
    top_bias: float = float("nan")       # median residual on the bead tops
    top_residual: float = float("nan")   # median |residual| on the bead tops
    floor_bias: float = float("nan")     # median residual on the floor
    floor_residual: float = float("nan")  # median |residual| on the floor
    pairs: int = 0                   # profile pairs the fit used

    def apply(self, x: np.ndarray, z: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Raw side points -> the levelled centre frame."""
        return _rigid(x, z, self.angle_deg, self.tx, self.tz)


@dataclass
class SideSensor:
    """One side sensor of a run: its frames, paired with the centre profiles and aligned to them."""
    name: str                    # "left" / "right"
    frames: SensorFrames
    pairing: FramePairing        # per centre profile of the run's list
    transform: SensorTransform
    frame_lag: float = float("nan")  # frames by which this sensor sees a cross-section later than the centre
                                     # (negative: earlier); measured, not applied to `pairing.partner`
    lag_agreement: float = float("nan")  # peak correlation of the two bead-height signals at that lag

    def profile(self, row: int, partner: "np.ndarray | None" = None) -> "tuple[np.ndarray, np.ndarray] | None":
        """The side points that belong to centre profile `row`, in the levelled centre frame; None without a
        frame. `partner` replaces the same-trigger pairing (e.g. `pairing.lagged(-1)`)."""
        j = int((self.pairing.partner if partner is None else partner)[row])
        if j < 0:
            return None
        return self.transform.apply(*self.frames.points(j))

    @property
    def merge_lag(self) -> int:
        """The whole frame the merge pairs: the one nearest to the measured `frame_lag` (0 = the same trigger).
        The true lag is a fraction of a frame and changes a little with the belt speed, so up to half a frame
        of mismatch remains — it shows only where the cross-section changes within a millimetre of belt."""
        return int(round(self.frame_lag)) if np.isfinite(self.frame_lag) else 0

    def merge_partner(self) -> np.ndarray:
        """Per centre profile the index of the side frame the merge uses (-1 = none): `pairing` at `merge_lag`."""
        return self.pairing.partner if self.merge_lag == 0 else self.pairing.lagged(self.merge_lag)


def _rigid(x: np.ndarray, z: np.ndarray, angle_deg: float, tx: float, tz: float
           ) -> tuple[np.ndarray, np.ndarray]:
    """Rotate (x, z) counter-clockwise by `angle_deg`, then shift by (tx, tz)."""
    a = np.radians(angle_deg)
    c, s = np.cos(a), np.sin(a)
    return c * x - s * z + tx, s * x + c * z + tz


def _nearest(sorted_values: np.ndarray, queries: np.ndarray) -> np.ndarray:
    """Index of the value in `sorted_values` (ascending, at least two) nearest to each query."""
    k = np.searchsorted(sorted_values, queries).clip(1, sorted_values.shape[0] - 1)
    return np.where(np.abs(sorted_values[k - 1] - queries) < np.abs(sorted_values[k] - queries), k - 1, k)


def _most_frequent(values: np.ndarray) -> tuple[int, float]:
    """The most frequent value and the share of the values it holds."""
    unique, counts = np.unique(values, return_counts=True)
    best = int(np.argmax(counts))
    return int(unique[best]), float(counts[best] / values.shape[0])


def pair_frames(centre_id: np.ndarray, centre_arrival: np.ndarray, side: SensorFrames) -> FramePairing:
    """Find, for every centre frame, the side frame of the same trigger.

    All sensors are triggered together and each numbers its frames with its own counter, so two frames of one
    trigger differ by a constant counter offset. That offset is the most frequent counter difference among the
    pairs nearest in arrival time (arrival alone is not exact: it jitters whenever the capture stalls). A centre
    frame whose partner counter does not exist lost its side frame (-1).

    Args:
        centre_id / centre_arrival: the centre frames' counters and arrival times (Unix s), in capture order.
        side: the side sensor's frames.
    """
    n = int(centre_id.shape[0])
    none = FramePairing(partner=np.full(n, -1, dtype=np.int64), counter_offset=0, counter_step=1, agreement=0.0)
    if n < 2 or len(side) < 2:
        return none
    steps = np.diff(centre_id)
    step, _ = _most_frequent(steps[steps > 0]) if np.any(steps > 0) else (1, 0.0)
    # the sensor's usual arrival offset to the centre, then the pairs nearest in arrival once it is removed
    usual = float(np.median(side.arrival - centre_arrival[_nearest(centre_arrival, side.arrival)]))
    k = _nearest(side.arrival - usual, centre_arrival)
    close = np.abs(side.arrival[k] - usual - centre_arrival) < PAIR_MAX_ARRIVAL_ERROR_S
    if not close.any():
        logger.warning("Sensor %s: no frame arrives together with a centre frame — nothing paired", side.ip)
        return none
    offset, agreement = _most_frequent(side.frame_id[k[close]] - centre_id[close])
    if agreement < PAIR_MIN_AGREEMENT:
        logger.warning("Sensor %s: only %.1f %% of the frames arriving together share one counter offset — the "
                       "frame counter may have restarted during the run; check the pairing", side.ip,
                       100.0 * agreement)
    pairing = FramePairing(partner=none.partner, counter_offset=offset, counter_step=step, agreement=agreement,
                           _centre_id=np.asarray(centre_id, dtype=np.int64),
                           _position={int(v): i for i, v in enumerate(side.frame_id)})
    pairing.partner = pairing.lagged(0)
    return pairing


def _bead(p: profileData) -> "tuple[float, float, float] | None":
    """(leftmost x, rightmost x, height) of a centre profile's filament, None if it has (almost) none. The
    height is the 95th percentile of the filament heights, like `heightP95`."""
    if p.floorMask is None:
        return None
    filament = ~p.floorMask
    if int(filament.sum()) < MIN_FILAMENT_POINTS:
        return None
    xs = p.x[filament]
    return float(xs.min()), float(xs.max()), float(np.percentile(p.z[filament], 95))


def _sample(rows: np.ndarray, count: int) -> np.ndarray:
    """At most `count` of `rows`, evenly spread."""
    if rows.shape[0] <= count:
        return rows
    return rows[np.linspace(0, rows.shape[0] - 1, count).astype(int)]


def _start_values(centre: list[profileData], side: SensorFrames, partner: np.ndarray) -> np.ndarray:
    """Start values (angle, tx, tz) of a side sensor's transform, from the data alone.

    The side sensor's floor line gives the angle (it is level in the centre frame) and, once rotated, the
    height. The sideways shift comes from the bead caps: the part above `START_TOP_FRACTION` of the bead height
    is seen completely by both sensors, so its middle is the same point of the bead.
    """
    paired = np.flatnonzero(partner >= 0)
    usable = np.array([r for r in _sample(paired, START_SAMPLES)
                       if side.lengths[partner[r]] >= MIN_SIDE_POINTS], dtype=int)
    if usable.size == 0:
        raise ValueError(f"sensor {side.ip}: no paired frame with enough points to align it")
    angles = []
    for r in usable:
        x, z = side.points(int(partner[r]))
        slope, _ = get_baseline_from_profileBorder(x, z, borderPoints=SIDE_BORDER_POINTS)
        angles.append(-np.degrees(np.arctan(slope)))
    angle = float(np.median(angles))
    floors = []
    for r in usable:
        x, z = _rigid(*side.points(int(partner[r])), angle, 0.0, 0.0)
        slope, intercept = get_baseline_from_profileBorder(x, z, borderPoints=SIDE_BORDER_POINTS)
        floors.append(intercept + slope * float(np.median(x)))
    tz = -float(np.median(floors))

    beads = np.array([r for r in paired if _bead(centre[r]) is not None], dtype=int)
    shifts = []
    for r in _sample(beads, START_SAMPLES):
        p = centre[r]
        _, _, height = _bead(p)  # type: ignore[misc]  (beads holds only profiles with a bead)
        cap = (p.z > START_TOP_FRACTION * height) & ~p.floorMask
        x, z = _rigid(*side.points(int(partner[r])), angle, 0.0, tz)
        side_cap = z > START_TOP_FRACTION * height
        if int(cap.sum()) >= MIN_TOP_POINTS and int(side_cap.sum()) >= MIN_TOP_POINTS:
            shifts.append(float(np.median(p.x[cap]) - np.median(x[side_cap])))
    if not shifts:
        raise ValueError(f"sensor {side.ip}: no bead seen by both sensors — the sideways shift cannot be found")
    return np.array([angle, float(np.median(shifts)), tz])


def _comparison_points(params: np.ndarray, pairs: list[tuple]) -> list[tuple[np.ndarray, np.ndarray]]:
    """Per profile pair, the side points that lie on surface both sensors see, chosen with the transform
    `params`: (indices on the bead top, indices on the floor). Kept fixed while that transform is refined."""
    chosen = []
    for gx, gz, g_floor, bead, xs, zs in pairs:
        x, z = _rigid(xs, zs, *params)
        near = np.searchsorted(gx, x).clip(1, gx.shape[0] - 1)
        covered = ((x > gx[0] + FIT_EDGE_MARGIN) & (x < gx[-1] - FIT_EDGE_MARGIN)
                   & (gx[near] - gx[near - 1] < FIT_MAX_GAP))     # the centre has points on both sides, no shadow
        on_floor = np.interp(x, gx, g_floor) > 0.99               # the centre sees floor on both sides
        low = np.abs(z) < FIT_FLOOR_BAND
        if bead is None:
            top = np.zeros(x.shape[0], dtype=bool)
            floor = covered & on_floor & low
        else:
            left, right, height = bead
            middle, width = 0.5 * (left + right), right - left
            top = (covered & ~on_floor & (np.abs(x - middle) < FIT_TOP_HALFWIDTH * width)
                   & (z > FIT_TOP_FRACTION * height))
            floor = covered & on_floor & low & ((x < left - FIT_FLOOR_MARGIN) | (x > right + FIT_FLOOR_MARGIN))
        groups = []
        for mask in (top, floor):
            idx = np.flatnonzero(mask)
            groups.append(idx[:: max(1, idx.shape[0] // FIT_GROUP_POINTS)])
        chosen.append((groups[0], groups[1]))
    return chosen


def _residuals(params: np.ndarray, pairs: list[tuple], chosen: list[tuple[np.ndarray, np.ndarray]]
               ) -> tuple[np.ndarray, np.ndarray]:
    """Height of the chosen side points minus the centre's height at the same x: (on the bead tops, on the
    floor)."""
    tops, floors = [], []
    for (gx, gz, _, _, xs, zs), (top, floor) in zip(pairs, chosen):
        for idx, bucket in ((top, tops), (floor, floors)):
            if idx.shape[0]:
                x, z = _rigid(xs[idx], zs[idx], *params)
                bucket.append(z - np.interp(x, gx, gz))
    return (np.concatenate(tops) if tops else np.zeros(0), np.concatenate(floors) if floors else np.zeros(0))


def fit_sensor_transform(centre: list[profileData], side: SensorFrames, partner: np.ndarray,
                         pairs_wanted: int = FIT_PROFILE_PAIRS) -> SensorTransform:
    """Fit the one rigid transform that takes a side sensor's raw points into the levelled centre frame.

    Compares, over `pairs_wanted` profile pairs spread over the run, the height of the side points with the
    centre's height at the same x — on the floor beside the bead (fixes angle and height) and on the bead top
    (fixes the sideways shift) — and minimises the differences with a robust least-squares fit.

    Args:
        centre: the run's levelled centre profiles (with `floorMask`), e.g. the one-laser cache.
        side: the side sensor's frames.
        partner: per centre profile the index of its side frame, -1 = none (`FramePairing.partner`).

    Raises ValueError if the run offers nothing to align on (no paired frames, or no bead seen by both).
    """
    params = _start_values(centre, side, partner)
    pairs = []
    for r in _sample(np.flatnonzero(partner >= 0), pairs_wanted):
        p = centre[r]
        if p.floorMask is None or p.x.shape[0] < 2:
            continue
        order = np.argsort(p.x)
        xs, zs = side.points(int(partner[r]))
        pairs.append((p.x[order], p.z[order], p.floorMask[order].astype(float), _bead(p), xs, zs))
    chosen: list[tuple[np.ndarray, np.ndarray]] = []
    for _ in range(FIT_ROUNDS):
        chosen = _comparison_points(params, pairs)
        params = least_squares(lambda q: np.concatenate(_residuals(q, pairs, chosen)), params, loss="soft_l1",
                               f_scale=FIT_LOSS_SCALE, x_scale=[0.1, 10.0, 10.0]).x
    top, floor = _residuals(params, pairs, chosen)

    def median(values: np.ndarray) -> float:
        return float(np.median(values)) if values.size else float("nan")

    return SensorTransform(angle_deg=float(params[0]), tx=float(params[1]), tz=float(params[2]),
                           top_bias=median(top), top_residual=median(np.abs(top)),
                           floor_bias=median(floor), floor_residual=median(np.abs(floor)), pairs=len(pairs))


def side_profiles(sensor: SideSensor, partner: "np.ndarray | None" = None, step: int = 1) -> list[profileData]:
    """The side sensor's points per centre profile, in the levelled centre frame, as a light `profileData` list
    (name + x/z only) — index-aligned with the centre profiles, so it can be drawn along the same print path.
    A profile is empty where the side frame is missing, and where it is not on `step` (every `step`-th profile
    is filled: a thinned 3D view does not need the others, and a full run takes ~200 MB per sensor)."""
    empty = np.empty(0)
    out = []
    for row in range(sensor.pairing.partner.shape[0]):
        points = sensor.profile(row, partner) if row % step == 0 else None
        out.append(profileData(f"{sensor.name}_{row:06d}", *(points if points is not None else (empty, empty))))
    return out


def _bead_lane(centre: list[profileData]) -> "tuple[float, float] | None":
    """The x range in which the run's beads lie (1st to 99th percentile of their edges, widened by
    `LAG_LANE_MARGIN`); None for a run without filament."""
    edges = [edge for p in centre[:: max(1, len(centre) // 2000)] if (edge := _bead(p)) is not None]
    if not edges:
        return None
    return (float(np.percentile([e[0] for e in edges], 1)) - LAG_LANE_MARGIN,
            float(np.percentile([e[1] for e in edges], 99)) + LAG_LANE_MARGIN)


def estimate_frame_lag(centre: list[profileData], sensor: SideSensor) -> tuple[float, float]:
    """By how many frames the side sensor sees a cross-section later than the centre (negative: earlier).

    The three laser lines do not meet the belt at exactly the same place, so a side sensor shows a given
    cross-section a fraction of a frame before or after the centre. Found as the lag at which the two sensors'
    bead-height signals over the run correlate best (parabola through the peak, so fractions of a frame).
    Returns (lag in frames, correlation at the peak); (nan, nan) for a run without filament.
    """
    lane = _bead_lane(centre)
    if lane is None:
        return float("nan"), float("nan")
    n = len(centre)
    centre_height = np.zeros(n)
    side_height = np.full(n, np.nan)
    for row, p in enumerate(centre):
        in_lane = (p.x > lane[0]) & (p.x < lane[1])
        if in_lane.any():
            centre_height[row] = np.percentile(p.z[in_lane], LAG_HEIGHT_PERCENTILE)
        points = sensor.profile(row)
        if points is not None:
            in_lane = (points[0] > lane[0]) & (points[0] < lane[1])
            if in_lane.any():
                side_height[row] = np.percentile(points[1][in_lane], LAG_HEIGHT_PERCENTILE)
    have = np.isfinite(side_height)
    if int(have.sum()) < 10 * LAG_MAX_FRAMES:
        return float("nan"), float("nan")
    a = np.where(have, centre_height - centre_height[have].mean(), 0.0)
    b = np.where(have, side_height - side_height[have].mean(), 0.0)
    lags = np.arange(-LAG_MAX_FRAMES, LAG_MAX_FRAMES + 1)
    corr = np.empty(lags.shape[0])
    for i, lag in enumerate(lags):   # centre at frame k against the side at frame k + lag
        u = a[max(0, -lag): n - max(0, lag)]
        v = b[max(0, lag): n - max(0, -lag)]
        norm = float(np.linalg.norm(u) * np.linalg.norm(v))
        corr[i] = float(np.dot(u, v)) / norm if norm > 0.0 else 0.0
    k = int(np.argmax(corr))
    shift = 0.0
    if 0 < k < lags.shape[0] - 1:
        curvature = corr[k - 1] - 2.0 * corr[k] + corr[k + 1]
        if curvature < 0.0:
            shift = 0.5 * (corr[k - 1] - corr[k + 1]) / curvature
    return float(lags[k] + shift), float(corr[k])


def align_side_sensors(centre: list[profileData], centre_id: np.ndarray, centre_arrival: np.ndarray,
                       frames: dict[str, SensorFrames], side_ips: tuple[str, ...]) -> dict[str, SideSensor]:
    """Pair and align every side sensor with a run's levelled centre profiles.

    Args:
        centre: the run's levelled centre profiles (with `floorMask`).
        centre_id / centre_arrival: frame counter and arrival time of exactly these profiles, in the same order.
        frames: `{ip: SensorFrames}` as `profileLoading.load_side_sensors` returns it.
        side_ips: the side sensors' IPs, left then right (`Experiment.side_ips`).

    Returns `{"left": SideSensor, "right": SideSensor}`.
    """
    if not len(centre) == centre_id.shape[0] == centre_arrival.shape[0]:
        raise ValueError(f"{len(centre)} centre profiles, but {centre_id.shape[0]} frame counters")
    sensors: dict[str, SideSensor] = {}
    for name, ip in zip(SIDE_NAMES, side_ips):
        pairing = pair_frames(centre_id, centre_arrival, frames[ip])
        transform = fit_sensor_transform(centre, frames[ip], pairing.partner)
        sensor = SideSensor(name=name, frames=frames[ip], pairing=pairing, transform=transform)
        sensor.frame_lag, sensor.lag_agreement = estimate_frame_lag(centre, sensor)
        sensors[name] = sensor
        logger.info("Side sensor %s (%s): %.2f %% of the centre frames paired; rotation %+.3f deg, shift "
                    "%+.2f / %+.2f mm; agreement on the bead tops %.3f mm, on the floor %.3f mm; frame lag %+.2f",
                    name, ip, 100.0 * pairing.paired_share, transform.angle_deg, transform.tx * PROFILE_UNITS_TO_MM,
                    transform.tz * PROFILE_UNITS_TO_MM, transform.top_residual * PROFILE_UNITS_TO_MM,
                    transform.floor_residual * PROFILE_UNITS_TO_MM, sensor.frame_lag)
    return sensors


def load_aligned_sides(raw_file: str, centre_ip: str, side_ips: tuple[str, ...], centre: list[profileData],
                       raw_start: int, raw_end: int) -> dict[str, SideSensor]:
    """Read a run's side sensors from its raw capture and pair + align them with its levelled centre profiles.

    `centre` are the centre profiles of the capture's centre sequence [raw_start:raw_end) — a processed cache
    and its `raw_start` / `raw_end` attributes. Raises ValueError if they are not those profiles (their arrival
    times must be the capture's).
    """
    centre_id, centre_arrival, frames = load_side_sensors(raw_file, centre_ip, side_ips)
    centre_id, centre_arrival = centre_id[raw_start:raw_end], centre_arrival[raw_start:raw_end]
    arrival = np.array([np.nan if p.arrivalTime is None else p.arrivalTime for p in centre], dtype=float)
    if arrival.shape[0] != centre_arrival.shape[0] or not np.allclose(arrival, centre_arrival, atol=1e-6):
        raise ValueError(f"the {len(centre)} centre profiles are not the centre frames [{raw_start}:{raw_end}) "
                         f"of {raw_file} — the cache does not belong to this capture (reprocess it)")
    return align_side_sensors(centre, centre_id, centre_arrival, frames, side_ips)


def sensor_check_lines(sensors: dict[str, SideSensor], level_angle_deg: float) -> list[str]:
    """One text line per side sensor: pairing, transform, agreement and frame lag.

    `level_angle_deg` is the run's own levelling rotation of the centre sensor; taking it off the side sensor's
    rotation gives the angle between the two SENSORS — a property of the mount, the same in every run of a day.
    """
    lines = []
    for sensor in sensors.values():
        t, pairing = sensor.transform, sensor.pairing
        lines.append(
            f"  {sensor.name:<5} ({sensor.frames.ip}): paired {100.0 * pairing.paired_share:6.2f} % "
            f"({int(np.sum(pairing.partner < 0))} without a frame; counter offset shared by "
            f"{100.0 * pairing.agreement:.1f} %) | to the centre sensor {t.angle_deg - level_angle_deg:+.3f} deg, "
            f"shift {t.tx * PROFILE_UNITS_TO_MM:+.2f} / {t.tz * PROFILE_UNITS_TO_MM:+.2f} mm | "
            f"bead tops {t.top_residual * PROFILE_UNITS_TO_MM:.3f} mm (bias {t.top_bias * PROFILE_UNITS_TO_MM:+.3f}), "
            f"floor {t.floor_residual * PROFILE_UNITS_TO_MM:.3f} mm (bias {t.floor_bias * PROFILE_UNITS_TO_MM:+.3f}), "
            f"{t.pairs} pairs | frame lag {sensor.frame_lag:+.2f} (correlation {sensor.lag_agreement:.3f})")
    return lines


# ------------------------------------------------------------------------------------------------- the merge
@dataclass
class MergedProfile:
    """One profile's merged cross-section (`merge_profile`): the centre sensor's points with the flanks of the
    bead replaced by the side sensors', ordered like a profile (x falls with the index along the floor)."""
    x: np.ndarray
    z: np.ndarray
    floor: np.ndarray        # per point: True = floor (the merged `floorMask`)
    sensor: np.ndarray       # per point: the sensor it comes from (`SENSOR_CODES`)
    left_used: bool          # the left sensor's view is part of the outline
    right_used: bool
    lifted: bool             # the bead does not touch the floor: the side sensors' sight lines cross under it
    contact_width: float     # x-distance between the two floor contacts; NaN if a side is unused or the bead lifted
    mismatch: float          # largest |height difference| side vs centre at a hand-over; NaN if no side is used

    @property
    def outline(self) -> tuple[np.ndarray, np.ndarray]:
        """The bead's outline: the merged points from the first to the last filament point (what the area is
        measured on, closed along z = 0)."""
        filament = np.flatnonzero(~self.floor)
        span = slice(int(filament[0]), int(filament[-1]) + 1)
        return self.x[span], self.z[span]


def _floor_level(x: np.ndarray, z: np.ndarray, lo: float, hi: float) -> "float | None":
    """Height of the floor in a side sensor's view between x = lo and hi; None with too few points there."""
    window = (x > lo) & (x < hi)
    return float(np.median(z[window])) if int(window.sum()) >= MIN_FLOOR_POINTS else None


def _right_chain(x: np.ndarray, z: np.ndarray, left: float, right: float, height: float, handover: float
                 ) -> "tuple[int, int, int] | None":
    """The right sensor's piece of the outline. Its points run, with the index, from its near floor (right of
    the bead) over the floor contact and up the right flank to the top and beyond. Returns (first floor index
    taken, index of the floor contact, index of the first point past the hand-over): floor = [start, contact),
    outline = [contact, past). None if the view cannot be used."""
    on_bead = np.flatnonzero((z > SIDE_ON_BEAD_FRACTION * height)
                             & (np.abs(x - 0.5 * (left + right)) < 0.5 * (right - left) + SIDE_BEAD_MARGIN))
    level = _floor_level(x, z, right + SIDE_FLOOR_WINDOW[0], right + SIDE_FLOOR_WINDOW[1])
    if on_bead.size == 0 or level is None:
        return None
    first = int(on_bead[0])
    low = np.flatnonzero(z[:first] < level + CONTACT_TOLERANCE)   # floor points before the bead
    beyond = np.flatnonzero(x[first:] < handover)
    if low.size == 0 or beyond.size == 0:
        return None
    contact, past = int(low[-1]), first + int(beyond[0])
    if past - contact < MIN_CHAIN_POINTS or z[past - 1] < 0.5 * height:   # too short, or it never reaches the top
        return None
    takeover = np.flatnonzero(x[:contact] <= right + SIDE_TAKEOVER)
    return (int(takeover[0]) if takeover.size else contact), contact, past


def _left_chain(x: np.ndarray, z: np.ndarray, left: float, right: float, height: float, handover: float
                ) -> "tuple[int, int, int] | None":
    """The left sensor's piece of the outline. Its points run, with the index, from its far floor over the top
    and down the left flank to the floor contact and its near floor (left of the bead). Returns (index of the
    first point past the hand-over, index of the floor contact, index after the last floor point taken):
    outline = [first, contact], floor = (contact, end). None if the view cannot be used."""
    on = ((z > SIDE_ON_BEAD_FRACTION * height)
          & (np.abs(x - 0.5 * (left + right)) < 0.5 * (right - left) + SIDE_BEAD_MARGIN))
    on_bead = np.flatnonzero(on)
    level = _floor_level(x, z, left - SIDE_FLOOR_WINDOW[1], left - SIDE_FLOOR_WINDOW[0])
    begin = np.flatnonzero(on & (x < handover))
    if on_bead.size == 0 or level is None or begin.size == 0:
        return None
    first, last = int(begin[0]), int(on_bead[-1])
    low = np.flatnonzero(z[last + 1:] < level + CONTACT_TOLERANCE)   # floor points after the bead
    if low.size == 0:
        return None
    contact = last + 1 + int(low[0])
    if contact - first < MIN_CHAIN_POINTS or z[first] < 0.5 * height:
        return None
    released = np.flatnonzero(x[contact + 1:] < left - SIDE_TAKEOVER)
    return first, contact, (contact + 1 + int(released[0]) if released.size else x.shape[0])


def _segment_crossing(p1: np.ndarray, p2: np.ndarray, p3: np.ndarray, p4: np.ndarray) -> "np.ndarray | None":
    """Where the segments p1-p2 and p3-p4 cross; None if they do not."""
    d1, d2 = p2 - p1, p4 - p3
    denominator = d1[0] * d2[1] - d1[1] * d2[0]
    if abs(denominator) < 1e-12:
        return None
    t = ((p3[0] - p1[0]) * d2[1] - (p3[1] - p1[1]) * d2[0]) / denominator
    u = ((p3[0] - p1[0]) * d1[1] - (p3[1] - p1[1]) * d1[0]) / denominator
    return p1 + t * d1 if 0.0 <= t <= 1.0 and 0.0 <= u <= 1.0 else None


def _cut_crossing(right: np.ndarray, left: np.ndarray) -> "tuple[np.ndarray, np.ndarray] | None":
    """Cut two outline pieces where their lower ends cross — a bead that does not touch the floor.

    `right` ([n, 2], from its floor contact upwards) and `left` ([m, 2], ending at its floor contact) are the
    side sensors' pieces. Below the lowest point a sensor sees, its piece follows its sight line down to the
    floor; under a lifted bead the two sight lines cross. Returns the two pieces shortened to the crossing point
    (the first point of `right`, the last of `left`), or None if they do not cross near their ends."""
    for i in range(min(MAX_CROSSING_SEGMENTS, right.shape[0] - 1)):
        for k in range(min(MAX_CROSSING_SEGMENTS, left.shape[0] - 1)):
            j = left.shape[0] - 1 - k
            point = _segment_crossing(right[i], right[i + 1], left[j], left[j - 1])
            if point is not None:
                return np.vstack([point, right[i + 1:]]), np.vstack([left[:j], point])
    return None


def merge_profile(centre: profileData, left: "tuple[np.ndarray, np.ndarray] | None",
                  right: "tuple[np.ndarray, np.ndarray] | None") -> "MergedProfile | None":
    """Merge one centre profile with the two side views of the same cross-section.

    The outline of the bead is put together from the three views: the right sensor from its floor contact up to
    the hand-over, the centre sensor for the middle +- `HANDOVER_FRACTION` of the bead width, the left sensor
    down to its floor contact. A side sensor's floor contact is its first point within `CONTACT_TOLERANCE` of
    the floor beside the bead; where it cannot see lower, its points jump from the bead to the floor along its
    sight line, and the outline follows. Lower ends that cross mean the bead does not touch the floor (a lifted
    filament end): both pieces are cut at the crossing. A side view that is missing, cannot be followed from the
    floor to the top, or disagrees with the centre at the hand-over by more than `MAX_HANDOVER_MISMATCH` is not
    used: that side keeps the centre's own points.

    Args:
        centre: a levelled centre profile with `floorMask`; its x falls with the index (as the sensor delivers).
        left / right: the side sensors' points of the same cross-section in the centre frame (x, z), in their own
            index order (`SideSensor.profile`), or None where there is no frame.

    Returns the merged profile, or None if the centre profile has no bead (fewer than `MIN_FILAMENT_POINTS`
    filament points) — it then stays as it is.
    """
    bead = _bead(centre)
    if bead is None:
        return None
    x_left, x_right, height = bead
    middle, width = 0.5 * (x_left + x_right), x_right - x_left
    hand_right, hand_left = middle + HANDOVER_FRACTION * width, middle - HANDOVER_FRACTION * width
    filament = np.flatnonzero(~centre.floorMask)
    first, last = int(filament[0]), int(filament[-1])   # the bead's span in the centre profile (first = right edge)
    order = np.argsort(centre.x)
    grid_x, grid_z = centre.x[order], centre.z[order]
    index = np.arange(centre.x.shape[0])
    span = (index >= first) & (index <= last)

    mismatches: list[float] = []
    right_piece = right_floor = left_piece = left_floor = None
    if right is not None:
        found = _right_chain(right[0], right[1], x_left, x_right, height, hand_right)
        if found is not None:
            start, contact, past = found
            miss = abs(float(right[1][past - 1] - np.interp(right[0][past - 1], grid_x, grid_z)))
            if miss <= MAX_HANDOVER_MISMATCH:
                right_piece = np.column_stack([right[0][contact:past], right[1][contact:past]])
                right_floor = np.column_stack([right[0][start:contact], right[1][start:contact]])
                mismatches.append(miss)
    if left is not None:
        found = _left_chain(left[0], left[1], x_left, x_right, height, hand_left)
        if found is not None:
            begin, contact, end = found
            miss = abs(float(left[1][begin] - np.interp(left[0][begin], grid_x, grid_z)))
            if miss <= MAX_HANDOVER_MISMATCH:
                left_piece = np.column_stack([left[0][begin:contact + 1], left[1][begin:contact + 1]])
                left_floor = np.column_stack([left[0][contact + 1:end], left[1][contact + 1:end]])
                mismatches.append(miss)

    lifted, contact_width = False, float("nan")
    if right_piece is not None and left_piece is not None:
        if right_piece[0, 0] < left_piece[-1, 0]:      # the right contact lies left of the left contact
            lifted = True
            cut = _cut_crossing(right_piece, left_piece)
            if cut is not None:                        # the two contact points go back to the floor they lie on
                right_floor = np.vstack([right_floor, right_piece[:1]])
                left_floor = np.vstack([left_piece[-1:], left_floor])
                right_piece, left_piece = cut
        else:
            contact_width = float(right_piece[0, 0] - left_piece[-1, 0])

    parts: list[tuple[np.ndarray, np.ndarray, np.ndarray, int]] = []   # (x, z, floor flag, sensor code)

    def take_centre(mask: np.ndarray) -> None:
        parts.append((centre.x[mask], centre.z[mask], centre.floorMask[mask], SENSOR_CODES["centre"]))

    def take_side(points: np.ndarray, floor: bool, name: str) -> None:
        parts.append((points[:, 0], points[:, 1], np.full(points.shape[0], floor), SENSOR_CODES[name]))

    if right_piece is not None:
        take_centre((index < first) & (centre.x > x_right + SIDE_TAKEOVER))
        take_side(right_floor, True, "right")
        take_side(right_piece, False, "right")
    else:
        take_centre((index < first) | (span & (centre.x > hand_right)))
    take_centre(span & (centre.x >= hand_left) & (centre.x <= hand_right))
    if left_piece is not None:
        take_side(left_piece, False, "left")
        take_side(left_floor, True, "left")
        take_centre((index > last) & (centre.x < x_left - SIDE_TAKEOVER))
    else:
        take_centre((span & (centre.x < hand_left)) | (index > last))
    return MergedProfile(
        x=np.concatenate([part[0] for part in parts]), z=np.concatenate([part[1] for part in parts]),
        floor=np.concatenate([part[2] for part in parts]).astype(bool),
        sensor=np.concatenate([np.full(part[0].shape[0], part[3], dtype=np.uint8) for part in parts]),
        left_used=left_piece is not None, right_used=right_piece is not None, lifted=lifted,
        contact_width=contact_width, mismatch=max(mismatches) if mismatches else float("nan"))


def _nearest_point(x: np.ndarray, z: np.ndarray, point_x: float, point_z: float) -> int:
    """Index of the point of (x, z) nearest to (point_x, point_z)."""
    return int(np.argmin((x - point_x) ** 2 + (z - point_z) ** 2))


def merge_profiles(centre: list[profileData], sensors: dict[str, SideSensor]) -> list[profileData]:
    """Merge every profile of a run with its side views; returns NEW profiles (the centre profiles stay as
    they are).

    Each returned profile is a copy of its centre profile whose `x` / `z` / `floorMask` are the merged cloud
    (`merge_profile`; `pointSensor` says which sensor a point comes from), with the measures that read the
    outline taken again on it by the pipeline's own functions — `widthOuter`, the heights, `areaShoelace` — and
    the one-laser values kept beside them (`areaTopDown`, `widthTopDown`). New per profile: `contactWidth`,
    `sideViews` (0 to 2 side sensors used), `isLifted`, `mergeMismatch`. Everything else is the centre profile's:
    whether a profile holds filament is decided by the centre sensor as before (so the segments are the same),
    `widthFlank` stays the top-down measure (its two marker indices are moved to the nearest merged points),
    and `areaSimpson` is not kept (it needs one height per x; the top-down reference is `areaTopDown`). A profile
    without a bead keeps the centre's points.

    Args:
        centre: the run's levelled centre profiles with `floorMask` and the one-laser measures.
        sensors: its paired and aligned side sensors (`align_side_sensors`); each is paired at its
            `SideSensor.merge_lag`.
    """
    partner = {name: sensor.merge_partner() for name, sensor in sensors.items()}
    merged_list = []
    for row, p in enumerate(centre):
        q = copy.copy(p)   # shares the arrays with the centre profile until they are replaced below
        q.areaTopDown, q.widthTopDown = p.areaShoelace, p.widthOuter
        merged = merge_profile(p, *(sensors[name].profile(row, partner[name]) if name in sensors else None
                                    for name in SIDE_NAMES))
        if merged is None:
            q.pointSensor = np.zeros(p.x.shape[0], dtype=np.uint8)
        else:
            q.x, q.z, q.floorMask, q.pointSensor = merged.x, merged.z, merged.floor, merged.sensor
            q.sideViews = float(merged.left_used) + float(merged.right_used)
            q.isLifted, q.contactWidth, q.mergeMismatch = merged.lifted, merged.contact_width, merged.mismatch
            if p.widthFlankIdx is not None:   # the flank feet of the top-down width: the nearest merged points
                q.widthFlankIdx = np.array([_nearest_point(q.x, q.z, float(p.x[i]), float(p.z[i]))
                                            for i in p.widthFlankIdx])
        merged_list.append(q)
    width_from_filament_edges(merged_list)   # -> widthOuter, widthOuterIdx on the merged outline
    measure_filament_height(merged_list)     # -> heightP95, heightSmooth
    measure_filament_area(merged_list)       # -> areaShoelace (the outline closed along z = 0), areaSimpson
    for q in merged_list:                    # Simpson's rule needs one height per x — not so under an overhang; the
        q.areaSimpson = np.nan               # top-down reference of a merged run is `areaTopDown`
    return merged_list


def merge_summary_lines(merged: list[profileData]) -> list[str]:
    """What the merge did to a run, as text: how many profiles use both / one / no side view, how many beads are
    lifted, and how the outline measures changed against the top-down view (medians over the profiles that use
    both side views). `merged` is the output of `merge_profiles`."""
    def values(field: str) -> np.ndarray:
        return np.array([np.nan if getattr(p, field) is None else float(getattr(p, field)) for p in merged])

    views, area, top_down = values("sideViews"), values("areaShoelace"), values("areaTopDown")
    width, width_top_down, contact = values("widthOuter"), values("widthTopDown"), values("contactWidth")
    mismatch = values("mergeMismatch")
    beads = np.isfinite(views)
    both = views == 2
    lifted = np.array([bool(p.isLifted) for p in merged])
    if not beads.any():
        return ["Merge: no profile with a bead"]

    def median(a: np.ndarray, mask: np.ndarray) -> float:
        a = a[mask & np.isfinite(a)]
        return float(np.median(a)) if a.size else float("nan")

    usable = both & (top_down > 0) & np.isfinite(area)
    count = int(beads.sum())
    lines = [f"Merge: {count} profiles with a bead — both side views used in {100.0 * both.sum() / count:.1f} %, "
             f"one in {100.0 * np.sum(views == 1) / count:.1f} %, none in {100.0 * np.sum(views == 0) / count:.1f} %; "
             f"bead lifted off the floor in {int(lifted.sum())} profiles"]
    if not both.any():
        return [*lines, "  no profile uses both side views"]
    return [
        *lines,
        f"  with both side views: merged area {100.0 * median(area / top_down, usable):.1f} % of the top-down area, "
        f"width {100.0 * median(width / width_top_down, usable):.1f} % of the top-down width, "
        f"floor contact on {100.0 * median(contact / width, usable):.0f} % of the width",
        f"  side against centre where the outline changes sensor: "
        f"{median(mismatch, both) * PROFILE_UNITS_TO_MM:.2f} mm (median), "
        f"{float(np.nanpercentile(mismatch[both], 95)) * PROFILE_UNITS_TO_MM:.2f} mm (95 % of the profiles below)",
    ]


# -------------------------------------------------------------------------------- one laser against three sensors
MERGE_ATTRIBUTE_PREFIX = "merge_"   # cache attributes of a three-sensor twin: how its side sensors were merged


def merge_attributes(sensors: dict[str, SideSensor]) -> dict[str, float]:
    """What a three-sensor twin's cache records about the merge, as file attributes: per side sensor its IP's
    transform (`merge_<side>_angle_deg`, `_tx`, `_tz`), the agreement it reaches (`_top_residual`,
    `_floor_residual`, profile units), the share of frames paired, the measured frame lag and the frame used."""
    attrs: dict[str, float] = {}
    for name, sensor in sensors.items():
        prefix = f"{MERGE_ATTRIBUTE_PREFIX}{name}_"
        t = sensor.transform
        attrs.update({prefix + "angle_deg": t.angle_deg, prefix + "tx": t.tx, prefix + "tz": t.tz,
                      prefix + "top_residual": t.top_residual, prefix + "floor_residual": t.floor_residual,
                      prefix + "paired_share": sensor.pairing.paired_share,
                      prefix + "frame_lag": sensor.frame_lag, prefix + "frame_used": float(sensor.merge_lag)})
    return attrs


def save_sides(cache_file: str, sensors: dict[str, SideSensor], first: int, last: int) -> None:
    """Store a run's side sensors in its three-sensor twin's cache, so they can be had again without the raw
    capture (`load_sides`): each sensor's frames in its own raw frame, with its pairing, transform and frame lag.

    The cache holds the centre profiles [first:last) of the list the sensors were aligned with (the pipeline
    drops the profiles the PLC log does not cover). Only the side frames those rows can pair with are stored,
    with `SIDE_STORE_MARGIN` frames to spare at either end.
    """
    centre_id = None
    stored: dict[str, tuple[SensorFrames, dict[str, float]]] = {}
    for name, sensor in sensors.items():
        pairing, t = sensor.pairing, sensor.transform
        centre_id = pairing._centre_id[first:last]
        paired = pairing.partner[first:last]
        paired = paired[paired >= 0]
        low = max(0, int(paired.min()) - SIDE_STORE_MARGIN) if paired.size else 0
        high = min(len(sensor.frames), int(paired.max()) + SIDE_STORE_MARGIN + 1) if paired.size else 0
        stored[name] = (sensor.frames.window(low, high), {
            "counter_offset": pairing.counter_offset, "counter_step": pairing.counter_step,
            "agreement": pairing.agreement, "angle_deg": t.angle_deg, "tx": t.tx, "tz": t.tz,
            "top_bias": t.top_bias, "top_residual": t.top_residual, "floor_bias": t.floor_bias,
            "floor_residual": t.floor_residual, "pairs": t.pairs, "frame_lag": sensor.frame_lag,
            "lag_agreement": sensor.lag_agreement})
    if centre_id is None:
        raise ValueError("no side sensors to store")
    save_side_frames(cache_file, centre_id, stored)


def load_sides(cache_file: str) -> "dict[str, SideSensor] | None":
    """The side sensors of a three-sensor twin, rebuilt from its cache (`save_sides`) — paired with the cache's
    rows and aligned exactly as they were when the twin was merged (the transform and the frame lag are the
    stored ones, nothing is fitted again). A second or two instead of reading the raw capture.

    None if the cache holds no side sensors (a twin processed before they were stored, or a one-laser cache).
    """
    loaded = load_side_frames(cache_file)
    if loaded is None:
        return None
    centre_id, stored = loaded
    sensors: dict[str, SideSensor] = {}
    for name in SIDE_NAMES:
        if name not in stored:
            continue
        frames, a = stored[name]
        pairing = FramePairing(partner=np.empty(0, dtype=np.int64), counter_offset=int(a["counter_offset"]),
                               counter_step=int(a["counter_step"]), agreement=float(a["agreement"]),
                               _centre_id=np.asarray(centre_id, dtype=np.int64),
                               _position={int(v): i for i, v in enumerate(frames.frame_id)})
        pairing.partner = pairing.lagged(0)
        transform = SensorTransform(angle_deg=float(a["angle_deg"]), tx=float(a["tx"]), tz=float(a["tz"]),
                                    top_bias=float(a["top_bias"]), top_residual=float(a["top_residual"]),
                                    floor_bias=float(a["floor_bias"]), floor_residual=float(a["floor_residual"]),
                                    pairs=int(a["pairs"]))
        sensors[name] = SideSensor(name=name, frames=frames, pairing=pairing, transform=transform,
                                   frame_lag=float(a["frame_lag"]), lag_agreement=float(a["lag_agreement"]))
    return sensors or None


def _scalar_values(profiles: list[profileData], name: str) -> "np.ndarray | None":
    """A per-profile field as floats (NaN = unset); None if the field holds arrays or text."""
    out = np.full(len(profiles), np.nan)
    for i, p in enumerate(profiles):
        value = getattr(p, name)
        if value is None:
            continue
        if isinstance(value, (np.ndarray, str)):
            return None
        out[i] = float(value)
    return out


def compare_setups(one: list[profileData], three: list[profileData]) -> list[str]:
    """Compare a run's one-laser profiles with its three-sensor twin, field by field, as text lines.

    Both lists must hold the same profiles (same raw span, so row i is the same trigger). Every per-profile value
    is either identical in the two — what the merge must not touch: times, machine state, which profiles hold
    filament, segment lengths — or it is listed with how many values differ and by how much (median over the
    values that differ, three sensors against one laser). Fields only the three-sensor result has are named.
    """
    if len(one) != len(three):
        return [f"The two results hold different profiles: {len(one)} (one laser) against {len(three)} (three "
                "sensors) — they were not built from the same raw span"]
    identical, changed, only_three = [], [], []
    for fld in fields(profileData):
        a, b = _scalar_values(one, fld.name), _scalar_values(three, fld.name)
        if a is None or b is None or not (np.isfinite(a).any() or np.isfinite(b).any()):
            continue
        if np.array_equal(a, b, equal_nan=True):
            identical.append(fld.name)
        elif not np.isfinite(a).any():
            only_three.append(fld.name)
        else:
            both = np.isfinite(a) & np.isfinite(b)
            differ = both & (a != b)
            relative = differ & (a != 0.0)
            change = (f"median {100.0 * float(np.median(b[relative] / a[relative] - 1.0)):+.1f} %"
                      if relative.any() else "—")
            unset = int(np.sum(np.isfinite(a) & ~np.isfinite(b)))
            new = int(np.sum(~np.isfinite(a) & np.isfinite(b)))
            changed.append(f"  {fld.name:<28s} {int(differ.sum()):>7d} of {int(both.sum())} values differ, {change}"
                           + (f"; {unset} no longer set" if unset else "") + (f"; {new} newly set" if new else ""))
    return [f"One laser against three sensors: {len(one)} profiles, row by row",
            f"identical ({len(identical)}): " + ", ".join(identical),
            f"changed ({len(changed)}):", *changed,
            f"only in the three-sensor result ({len(only_three)}): " + ", ".join(only_three)]
