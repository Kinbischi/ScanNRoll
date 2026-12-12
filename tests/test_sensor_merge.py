"""Three-sensor merge, pairing and alignment: frames of one trigger, and the rigid transform of a side sensor.

A synthetic rig — a round bead on a flat floor, seen by a centre sensor from above and by two side sensors
rotated by about 46 deg and shifted — no data folder, sensor or display needed (matplotlib draws off-screen).
"""
import matplotlib

matplotlib.use("Agg")

import h5py  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pytest  # noqa: E402

from datasetConfig import LEFT_SENSOR_IP, RIGHT_SENSOR_IP, get_experiment  # noqa: E402
from profile3Dplotting import SENSOR_CLOUD_COLOURS, plottingClass  # noqa: E402
from profileLoading import SensorFrames, load_side_sensors  # noqa: E402
from profilePointsClass import profileData  # noqa: E402
from sensorMerge import (  # noqa: E402
    SideSensor, align_side_sensors, estimate_frame_lag, fit_sensor_transform, pair_frames, sensor_check_lines,
    side_profiles,
)
from sensorOverlay import plot_sensor_overlay  # noqa: E402

FRAME_S = 0.006                 # frame period (167 Hz)
COUNTER_STEP = 2                # the sensors count their frames in steps of 2
CENTRE_FIRST_ID = 2_377_216     # the three counters start anywhere
SIDE_FIRST_ID = {"left": 2_377_230, "right": 57_310}
# the mounting of the two side sensors: rotation (deg) and shift (units) that take their raw points into the
# centre frame — the numbers of the September rig
MOUNT = {"left": (46.3, 1900.0, -1750.0), "right": (-46.9, -1970.0, -1980.0)}
FLOOR_HALF_WIDTH = 3300.0       # the centre sensor sees the floor from -33 mm to +33 mm
BEAD_X = 450.0                  # bead centre (units)
SEED_HEIGHT = 250.0             # floor / filament split of the test profiles (as the pipeline's seed threshold)


def _scene_height(x: np.ndarray, radius: float) -> np.ndarray:
    """Top-down height of the scene at x: the flat floor (z = 0) with a round bead of `radius` whose centre sits
    0.8 radii above the floor (so it touches the floor on 60 % of its width)."""
    inside = np.abs(x - BEAD_X) < radius
    top = np.zeros_like(x)
    top[inside] = 0.8 * radius + np.sqrt(radius ** 2 - (x[inside] - BEAD_X) ** 2)
    return np.maximum(top, 0.0)


def _seen_by(angle_deg: float, tx: float, tz: float, radius: float, columns: np.ndarray
             ) -> tuple[np.ndarray, np.ndarray]:
    """What a sensor mounted with (angle, tx, tz) delivers: per column of its own frame the first surface along
    its view (the largest raw z), in its raw frame. Raw = inverse of `common = R(angle) raw + shift`."""
    a = np.radians(angle_deg)
    c, s = np.cos(a), np.sin(a)
    # sample the scene's surface densely in the common frame: floor, and the bead outline above the floor
    floor_x = np.linspace(-9000.0, 9000.0, 36001)
    phi = np.linspace(0.0, 2.0 * np.pi, 7201)
    bead_x = BEAD_X + radius * np.cos(phi)
    bead_z = 0.8 * radius + radius * np.sin(phi)
    keep = bead_z >= 0.0
    xs = np.concatenate([floor_x[np.abs(floor_x - BEAD_X) >= 0.6 * radius], bead_x[keep]]) if radius > 0 else floor_x
    zs = np.concatenate([np.zeros(int(np.sum(np.abs(floor_x - BEAD_X) >= 0.6 * radius))), bead_z[keep]]) \
        if radius > 0 else np.zeros_like(floor_x)
    raw_x = c * (xs - tx) + s * (zs - tz)       # R(-angle) (common - shift)
    raw_z = -s * (xs - tx) + c * (zs - tz)
    out_x, out_z = [], []
    ascending = np.sort(columns)
    half = 0.6   # a column reads the surface at its own x (the scene is sampled about every 0.5 units), not a band
    order = np.argsort(raw_x)
    raw_x, raw_z = raw_x[order], raw_z[order]
    lows, highs = np.searchsorted(raw_x, ascending - half), np.searchsorted(raw_x, ascending + half)
    for column, lo, hi in zip(ascending, lows, highs):
        if hi > lo:
            out_x.append(column)
            out_z.append(raw_z[lo:hi].max())
    return np.array(out_x)[::-1], np.array(out_z)[::-1]   # x falls with the index, as the sensors deliver it


def _rig(radii: np.ndarray, side_shows_frame: "dict[str, int] | None" = None,
         dropped: "dict[str, list[int]] | None" = None
         ) -> tuple[list[profileData], np.ndarray, np.ndarray, dict[str, SensorFrames]]:
    """A capture of `len(radii)` triggers: frame k shows a bead of radius `radii[k]` (0 = bare floor).

    `side_shows_frame[name]` = L makes that side sensor show, at trigger k, the cross-section the centre shows
    at trigger k - L (its laser line lies L frames of belt travel downstream). `dropped[name]` lists the
    triggers whose frame of that sensor was lost. Returns (centre profiles, their frame counters, their
    arrival times, {ip: SensorFrames})."""
    n = len(radii)
    side_shows_frame = side_shows_frame or {}
    dropped = dropped or {}
    centre_x = np.arange(FLOOR_HALF_WIDTH, -FLOOR_HALF_WIDTH - 1.0, -12.0)   # x falls with the index, 0.12 mm apart
    centre = []
    for k in range(n):
        p = profileData(f"profile_{k:06d}", centre_x.copy(), _scene_height(centre_x, float(radii[k])))
        p.floorMask = p.z <= SEED_HEIGHT
        p.arrivalTime = 1000.0 + k * FRAME_S
        p.rollerbandSpeed = p.rollerbandSpeedAtScan = 0.1
        filament = ~p.floorMask
        if filament.any():
            p.heightP95 = float(np.percentile(p.z[filament], 95))
            p.widthOuter = float(p.x[filament].max() - p.x[filament].min())
        centre.append(p)
    centre_id = CENTRE_FIRST_ID + COUNTER_STEP * np.arange(n)
    centre_arrival = np.array([p.arrivalTime for p in centre])
    frames = {}
    columns = np.arange(2400.0, -2400.0 - 1.0, -10.0)   # 481 columns, 0.1 mm apart, x falling with the index
    for name, ip, arrival_offset in (("left", LEFT_SENSOR_IP, 0.002), ("right", RIGHT_SENSOR_IP, -0.002)):
        lag = side_shows_frame.get(name, 0)
        ids, arrival, xs, zs = [], [], [], []
        for k in range(n):
            if k in dropped.get(name, []):
                continue
            shown = int(np.clip(k - lag, 0, n - 1))
            x, z = _seen_by(*MOUNT[name], float(radii[shown]), columns)
            ids.append(SIDE_FIRST_ID[name] + COUNTER_STEP * k)
            arrival.append(centre_arrival[k] + arrival_offset)
            xs.append(np.round(x))
            zs.append(np.round(z))
        lengths = np.array([len(x) for x in xs], dtype=np.int32)
        x_mat = np.zeros((len(xs), int(lengths.max())), dtype=np.int16)
        z_mat = np.zeros((len(xs), int(lengths.max())), dtype=np.uint16)
        for i, (x, z) in enumerate(zip(xs, zs)):
            x_mat[i, :len(x)] = x
            z_mat[i, :len(z)] = z
        frames[ip] = SensorFrames(ip=ip, frame_id=np.array(ids, dtype=np.int64), arrival=np.array(arrival),
                                  lengths=lengths, x=x_mat, z=z_mat)
    return centre, centre_id, centre_arrival, frames


def _radii(n: int = 240) -> np.ndarray:
    """Bead radius per trigger: beads of changing size (6.5 to 8.5 mm), with bare floor in between."""
    k = np.arange(n)
    radius = 750.0 + 100.0 * np.sin(2.0 * np.pi * k / 37.0)
    radius[(k % 60) >= 48] = 0.0     # a gap after every 48 frames of bead
    return radius


@pytest.fixture(scope="module")
def rig() -> tuple[list[profileData], np.ndarray, np.ndarray, dict[str, SensorFrames]]:
    return _rig(_radii(), dropped={"right": [10, 11, 150]})


# --- the registry ---------------------------------------------------------------------------------------------
def test_the_september_runs_name_their_side_sensors() -> None:
    assert get_experiment("Exp1Good").side_ips == (LEFT_SENSOR_IP, RIGHT_SENSOR_IP)
    assert get_experiment("MayExp1").side_ips is None   # a single-sensor capture


# --- reading the raw capture ------------------------------------------------------------------------------------
def test_the_side_sensors_are_read_with_what_pairs_them(tmp_path) -> None:
    path = str(tmp_path / "capture.h5")
    order = [("192.168.0.103", 57_310), ("192.168.0.101", 100), ("192.168.0.102", 900),
             ("192.168.0.103", 57_312), ("192.168.0.101", 102), ("192.168.0.102", 902)]
    with h5py.File(path, "w") as f:
        for i, (ip, block) in enumerate(order):
            group = f.create_group(f"profile_{i:06d}")
            group.attrs["source_ip"] = ip
            group.attrs["block_id"] = block
            group.attrs["arrival_time"] = 50.0 + 0.002 * i
            points = 3 + i   # every frame its own length
            group.create_dataset("x", data=np.arange(points, dtype=np.int16))
            group.create_dataset("z", data=np.full(points, 7 + i, dtype=np.uint16))
    centre_id, centre_arrival, frames = load_side_sensors(path, "192.168.0.101", ("192.168.0.102", "192.168.0.103"))
    assert centre_id.tolist() == [100, 102] and centre_arrival.tolist() == pytest.approx([50.002, 50.008])
    left, right = frames["192.168.0.102"], frames["192.168.0.103"]
    assert left.frame_id.tolist() == [900, 902] and right.frame_id.tolist() == [57_310, 57_312]
    assert len(right) == 2 and right.lengths.tolist() == [3, 6]
    x, z = right.points(1)          # the padding of the shorter frame is not part of it
    assert x.tolist() == [0, 1, 2, 3, 4, 5] and z.tolist() == [10.0] * 6
    assert right.points(0)[0].tolist() == [0, 1, 2]
    with pytest.raises(ValueError, match="no profiles from the side sensor"):
        load_side_sensors(path, "192.168.0.101", ("192.168.0.104",))


# --- pairing ----------------------------------------------------------------------------------------------------
def test_frames_of_one_trigger_are_paired_by_their_counters(rig) -> None:
    centre, centre_id, centre_arrival, frames = rig
    left = pair_frames(centre_id, centre_arrival, frames[LEFT_SENSOR_IP])
    assert left.partner.tolist() == list(range(len(centre)))            # nothing dropped: frame k with frame k
    assert left.paired_share == 1.0 and left.agreement == 1.0
    assert left.counter_offset == SIDE_FIRST_ID["left"] - CENTRE_FIRST_ID and left.counter_step == COUNTER_STEP
    right = pair_frames(centre_id, centre_arrival, frames[RIGHT_SENSOR_IP])
    assert np.flatnonzero(right.partner < 0).tolist() == [10, 11, 150]   # the three lost frames, and only those
    assert right.partner[9] == 9 and right.partner[12] == 10 and right.partner[151] == 148


def test_a_stalled_capture_does_not_break_the_pairing(rig) -> None:
    centre, centre_id, centre_arrival, frames = rig
    stalled = SensorFrames(**{**frames[LEFT_SENSOR_IP].__dict__})
    arrival = stalled.arrival.copy()
    arrival[80:95] = arrival[95]      # fifteen frames were read from the socket at once: they arrive together
    stalled.arrival = arrival
    pairing = pair_frames(centre_id, centre_arrival, stalled)
    assert pairing.partner.tolist() == list(range(len(centre)))


def test_the_neighbouring_frame_can_be_asked_for(rig) -> None:
    centre, centre_id, centre_arrival, frames = rig
    pairing = pair_frames(centre_id, centre_arrival, frames[LEFT_SENSOR_IP])
    assert pairing.lagged(-1)[:3].tolist() == [-1, 0, 1]      # the frame of the trigger before
    assert pairing.lagged(1)[-3:].tolist() == [len(centre) - 2, len(centre) - 1, -1]


# --- alignment --------------------------------------------------------------------------------------------------
def test_the_fit_recovers_the_mounting(rig) -> None:
    centre, centre_id, centre_arrival, frames = rig
    for name, ip in (("left", LEFT_SENSOR_IP), ("right", RIGHT_SENSOR_IP)):
        pairing = pair_frames(centre_id, centre_arrival, frames[ip])
        transform = fit_sensor_transform(centre, frames[ip], pairing.partner)
        angle, tx, tz = MOUNT[name]
        assert transform.angle_deg == pytest.approx(angle, abs=0.05)
        assert transform.tx == pytest.approx(tx, abs=5.0)       # 0.05 mm
        assert transform.tz == pytest.approx(tz, abs=3.0)
        assert transform.top_residual < 5.0 and transform.floor_residual < 2.0
        assert transform.pairs > 100


def test_the_side_points_land_on_the_bead(rig) -> None:
    centre, centre_id, centre_arrival, frames = rig
    sensors = align_side_sensors(centre, centre_id, centre_arrival, frames, (LEFT_SENSOR_IP, RIGHT_SENSOR_IP))
    radii = _radii()
    row = 20                                   # a bead; the right sensor's frame of that trigger exists
    for name in ("left", "right"):
        x, z = sensors[name].profile(row)
        on_bead = z > 300.0
        distance = np.hypot(x[on_bead] - BEAD_X, z[on_bead] - 0.8 * radii[row]) - radii[row]
        assert np.abs(distance).max() < 8.0    # within 0.08 mm of the true outline
    # the left sensor sees the left flank below the bead's widest point (0.8 radii up) — what the top-down view
    # hides: points there that lie under the overhang, i.e. inside the bead's widest extent
    x, z = sensors["left"].profile(row)
    under = (z > 100.0) & (z < 0.6 * radii[row]) & (x < BEAD_X) & (x > BEAD_X - radii[row] + 20.0)
    assert under.sum() > 5
    assert sensors["right"].profile(10) is None     # a lost frame
    lines = sensor_check_lines(sensors, level_angle_deg=0.0)
    assert len(lines) == 2 and "left" in lines[0] and "3 without a frame" in lines[1]


def test_no_bead_seen_by_both_sensors_is_an_error() -> None:
    centre, centre_id, centre_arrival, frames = _rig(np.zeros(60))   # bare floor only
    pairing = pair_frames(centre_id, centre_arrival, frames[LEFT_SENSOR_IP])
    with pytest.raises(ValueError, match="no bead seen by both sensors"):
        fit_sensor_transform(centre, frames[LEFT_SENSOR_IP], pairing.partner)


# --- frame lag --------------------------------------------------------------------------------------------------
def test_a_side_sensor_that_sees_things_later_shows_its_lag() -> None:
    centre, centre_id, centre_arrival, frames = _rig(_radii(), side_shows_frame={"left": -1, "right": 1})
    sensors = align_side_sensors(centre, centre_id, centre_arrival, frames, (LEFT_SENSOR_IP, RIGHT_SENSOR_IP))
    assert sensors["left"].frame_lag == pytest.approx(-1.0, abs=0.25)    # it shows a cross-section one frame early
    assert sensors["right"].frame_lag == pytest.approx(1.0, abs=0.25)
    in_step = _rig(_radii())
    aligned = align_side_sensors(in_step[0], in_step[1], in_step[2], in_step[3], (LEFT_SENSOR_IP, RIGHT_SENSOR_IP))
    assert aligned["left"].frame_lag == pytest.approx(0.0, abs=0.25)
    lag, correlation = estimate_frame_lag(in_step[0], aligned["right"])
    assert lag == pytest.approx(0.0, abs=0.25) and correlation > 0.95


# --- the views --------------------------------------------------------------------------------------------------
def test_side_profiles_stay_in_step_with_the_centre_profiles(rig) -> None:
    centre, centre_id, centre_arrival, frames = rig
    sensors = align_side_sensors(centre, centre_id, centre_arrival, frames, (LEFT_SENSOR_IP, RIGHT_SENSOR_IP))
    right = side_profiles(sensors["right"])
    assert len(right) == len(centre)
    assert right[10].x.shape[0] == 0 and right[12].x.shape[0] > 400      # a lost frame is an empty profile
    thinned = side_profiles(sensors["left"], step=3)
    assert [p.x.shape[0] > 0 for p in thinned[:6]] == [True, False, False, True, False, False]


def test_the_cross_section_viewer_steps_through_the_run(rig) -> None:
    centre, centre_id, centre_arrival, frames = rig
    sensors = align_side_sensors(centre, centre_id, centre_arrival, frames, (LEFT_SENSOR_IP, RIGHT_SENSOR_IP))
    fig = plot_sensor_overlay(centre, sensors, title="synthetic", show=False)
    view = fig._sensor_overlay
    assert view._index == 0                                   # the first profile with a bead
    view._slider.set_val(20)
    assert len(view._lines["left"].get_xdata()) > 400 and len(view._lines["centre"].get_xdata()) == len(centre[20].x)
    view._slider.set_val(10)                                   # the right sensor lost this frame
    assert len(view._lines["right"].get_xdata()) == 0 and "right no frame" in fig._suptitle.get_text()
    view._lag_handler("right")("+1")                           # ... but the frame of the next trigger exists
    assert len(view._lines["right"].get_xdata()) == 0          # (trigger 11 was lost as well)
    view._lag_handler("right")("-1")
    assert len(view._lines["right"].get_xdata()) > 400 and "(-1)" in fig._suptitle.get_text()
    view._on_view("sensor frames")
    assert not view.ax.get_visible() and all(axes.get_visible() for axes in view._raw_axes)
    plt.close(fig)


def test_the_three_clouds_get_a_layer_each() -> None:
    view = object.__new__(plottingClass)   # no window: only what is handed to the layer toggles is looked at
    view._straight_length = float("inf")
    drawn, toggles = [], []
    view.plot = lambda profiles, subject, colour, **step: (drawn.append((len(profiles), subject, colour, step))
                                                           or object())
    view.add_layer_toggles = lambda layers: toggles.extend(layers)
    centre = [profileData(f"p{i}", np.zeros(3), np.zeros(3)) for i in range(4)]
    sides = {"left": centre, "right": centre}
    view.plot_sensor_clouds(centre, sides, profile_step=2, point_step=3)
    assert [name for name, *_ in toggles] == ["centre", "left", "right"]
    assert [colour for _, _, colour, _ in toggles] == [SENSOR_CLOUD_COLOURS[n] for n in ("centre", "left", "right")]
    assert all(on for *_, on in toggles)
    assert drawn[0] == (4, "profile", SENSOR_CLOUD_COLOURS["centre"], {"profile_step": 2, "point_step": 3})
    assert len(view.pathPoints) == 4


def test_a_side_sensor_object_keeps_its_parts(rig) -> None:
    centre, centre_id, centre_arrival, frames = rig
    sensors = align_side_sensors(centre, centre_id, centre_arrival, frames, (LEFT_SENSOR_IP, RIGHT_SENSOR_IP))
    assert isinstance(sensors["left"], SideSensor) and sensors["left"].frames.ip == LEFT_SENSOR_IP
    assert list(sensors) == ["left", "right"]
