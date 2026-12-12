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

Units: profile units (1 unit = 0.01 mm) and degrees, like the rest of the pipeline.
"""
import logging
from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import least_squares

from profileLoading import SensorFrames, load_side_sensors
from profilePointsClass import profileData
from profileProcessingAlgorithms import PROFILE_UNITS_TO_MM, get_baseline_from_profileBorder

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
