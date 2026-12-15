"""Three-sensor merge: frames of one trigger, the rigid transform of a side sensor, and the merged outline.

A synthetic rig — a round bead on a flat floor, seen by a centre sensor from above and by two side sensors
rotated by about 46 deg and shifted — no data folder, sensor or display needed (matplotlib draws off-screen).
"""
import copy

import matplotlib

matplotlib.use("Agg")

import h5py  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pytest  # noqa: E402

from datasetConfig import LEFT_SENSOR_IP, RIGHT_SENSOR_IP, THREE_SENSOR_SUFFIX, get_experiment  # noqa: E402
from profileLoading import SensorFrames, load_profiles, load_side_sensors, save_profiles  # noqa: E402
from profilePointsClass import profileData  # noqa: E402
from profileProcessingAlgorithms import (  # noqa: E402
    measure_filament_area, measure_filament_height, width_from_filament_edges,
)
from sensorMerge import (  # noqa: E402
    SENSOR_CODES, SIDE_STORE_MARGIN, SideSensor, align_side_sensors, compare_setups, estimate_frame_lag,
    fit_sensor_transform, load_sides, merge_attributes, merge_profile, merge_profiles, merge_summary_lines,
    pair_frames, save_sides, sensor_check_lines, side_profiles,
)
from sensorOverlay import _frame_choices, plot_sensor_overlay  # noqa: E402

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
RESTING = 0.8                   # a resting bead: its centre 0.8 radii above the floor (contact on 60 % of its width)
LIFTED = 1.6                    # a lifted bead: its centre 1.6 radii up, its underside 0.6 radii above the floor


def _scene_height(x: np.ndarray, radius: float, lift: float = RESTING) -> np.ndarray:
    """Top-down height of the scene at x: the flat floor (z = 0) with a round bead of `radius` whose centre sits
    `lift` radii above the floor (0.8: it rests on the floor on 60 % of its width; above 1: it hangs in the air)."""
    inside = np.abs(x - BEAD_X) < radius
    top = np.zeros_like(x)
    top[inside] = lift * radius + np.sqrt(radius ** 2 - (x[inside] - BEAD_X) ** 2)
    return np.maximum(top, 0.0)


def _seen_by(angle_deg: float, tx: float, tz: float, radius: float, columns: np.ndarray, lift: float = RESTING
             ) -> tuple[np.ndarray, np.ndarray]:
    """What a sensor mounted with (angle, tx, tz) delivers: per column of its own frame the first surface along
    its view (the largest raw z), in its raw frame. Raw = inverse of `common = R(angle) raw + shift`."""
    a = np.radians(angle_deg)
    c, s = np.cos(a), np.sin(a)
    # sample the scene's surface densely in the common frame: the floor (not where the bead rests on it), and
    # the bead outline above the floor
    floor_x = np.linspace(-9000.0, 9000.0, 36001)
    phi = np.linspace(0.0, 2.0 * np.pi, 7201)
    bead_x = BEAD_X + radius * np.cos(phi)
    bead_z = lift * radius + radius * np.sin(phi)
    keep = bead_z >= 0.0
    contact = radius * np.sqrt(max(1.0 - lift ** 2, 0.0))      # half the width the bead rests on (0 when lifted)
    bare = (np.abs(floor_x - BEAD_X) >= contact) if contact > 0 else np.ones(floor_x.shape[0], dtype=bool)
    xs = np.concatenate([floor_x[bare], bead_x[keep]]) if radius > 0 else floor_x
    zs = np.concatenate([np.zeros(int(bare.sum())), bead_z[keep]]) if radius > 0 else np.zeros_like(floor_x)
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
         dropped: "dict[str, list[int]] | None" = None, lifts: "np.ndarray | None" = None
         ) -> tuple[list[profileData], np.ndarray, np.ndarray, dict[str, SensorFrames]]:
    """A capture of `len(radii)` triggers: frame k shows a bead of radius `radii[k]` (0 = bare floor), its centre
    `lifts[k]` radii above the floor (default: resting, 0.8). The centre profiles carry the one-laser measures.

    `side_shows_frame[name]` = L makes that side sensor show, at trigger k, the cross-section the centre shows
    at trigger k - L (its laser line lies L frames of belt travel downstream). `dropped[name]` lists the
    triggers whose frame of that sensor was lost. Returns (centre profiles, their frame counters, their
    arrival times, {ip: SensorFrames})."""
    n = len(radii)
    side_shows_frame = side_shows_frame or {}
    dropped = dropped or {}
    lifts = np.full(n, RESTING) if lifts is None else lifts
    centre_x = np.arange(FLOOR_HALF_WIDTH, -FLOOR_HALF_WIDTH - 1.0, -12.0)   # x falls with the index, 0.12 mm apart
    centre = []
    for k in range(n):
        p = profileData(f"profile_{k:06d}", centre_x.copy(), _scene_height(centre_x, float(radii[k]), float(lifts[k])))
        p.floorMask = p.z <= SEED_HEIGHT
        p.arrivalTime = 1000.0 + k * FRAME_S
        p.rollerbandSpeed = p.rollerbandSpeedAtScan = 0.1
        centre.append(p)
    width_from_filament_edges(centre)   # the one-laser measures, by the pipeline's own functions
    measure_filament_height(centre)
    measure_filament_area(centre)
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
            x, z = _seen_by(*MOUNT[name], float(radii[shown]), columns, float(lifts[shown]))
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


def test_the_viewer_shows_the_numbers_of_the_whole_run_on_request(rig) -> None:
    centre, centre_id, centre_arrival, frames = rig
    sensors = align_side_sensors(centre, centre_id, centre_arrival, frames, (LEFT_SENSOR_IP, RIGHT_SENSOR_IP))
    fig = plot_sensor_overlay(centre, sensors, title="synthetic", show=False)
    view = fig._sensor_overlay
    assert not view._info_box.get_visible() and view._info_lines is None    # nothing is merged until asked for
    before = [(p.x.shape[0], p.areaShoelace) for p in centre]
    view._toggle_info()                                                     # the button
    text = view._info_box.get_text()
    assert view._info_box.get_visible()
    assert text.startswith("synthetic — the whole run") and "left sensor: a frame for" in text
    assert "profiles with a bead" in text and "merged area" in text
    assert [(p.x.shape[0], p.areaShoelace) for p in centre] == before       # the profiles shown are not changed
    view._on_key(type("Key", (), {"key": "i"})())                           # the key hides it again ...
    assert not view._info_box.get_visible()
    view._toggle_info()                                                     # ... and it comes back without merging
    assert view._info_box.get_visible() and view._info_box.get_text() == text
    plt.close(fig)


def test_the_viewer_offers_the_frame_the_merge_pairs_on_a_slow_belt(rig) -> None:
    # the usual three frames, moved just far enough to hold the merge's frame
    assert _frame_choices(-1) == _frame_choices(0) == _frame_choices(1) == (-1, 0, 1)
    assert _frame_choices(-2) == (-2, -1, 0) and _frame_choices(3) == (1, 2, 3)
    centre, centre_id, centre_arrival, frames = rig
    sensors = align_side_sensors(centre, centre_id, centre_arrival, frames, (LEFT_SENSOR_IP, RIGHT_SENSOR_IP))
    sensors["left"].frame_lag = -1.7    # a slow belt: the left sensor sees a cross-section almost two frames early
    assert sensors["left"].merge_lag == -2
    fig = plot_sensor_overlay(centre, sensors, title="slow", start=20, show=False)
    view = fig._sensor_overlay
    assert view._lag["left"] == -2 and view._lag_choices["left"] == (-2, -1, 0)   # starts at the merge's frame
    assert view._lag_choices["right"] == (-1, 0, 1)
    assert "left ok (-2)" in fig._suptitle.get_text()
    left_radio = view._radios[2]
    assert [text.get_text() for text in left_radio.labels] == ["-2", "-1", "same trigger"]
    assert left_radio.value_selected == "-2"
    plt.close(fig)


def test_a_side_sensor_object_keeps_its_parts(rig) -> None:
    centre, centre_id, centre_arrival, frames = rig
    sensors = align_side_sensors(centre, centre_id, centre_arrival, frames, (LEFT_SENSOR_IP, RIGHT_SENSOR_IP))
    assert isinstance(sensors["left"], SideSensor) and sensors["left"].frames.ip == LEFT_SENSOR_IP
    assert list(sensors) == ["left", "right"]


# --- the merged outline -----------------------------------------------------------------------------------------
def _merged_rig(**rig_arguments):
    """A rig, aligned and merged: (centre profiles, side sensors, merged profiles)."""
    centre, centre_id, centre_arrival, frames = _rig(_radii(), **rig_arguments)
    sensors = align_side_sensors(centre, centre_id, centre_arrival, frames, (LEFT_SENSOR_IP, RIGHT_SENSOR_IP))
    return centre, sensors, merge_profiles(centre, sensors)


def _resting_area(radius: float) -> float:
    """Cross-section of a round bead whose centre sits 0.8 radii above the floor: the circle without the cap
    below the floor."""
    return radius ** 2 * (np.pi - np.arccos(RESTING) + RESTING * np.sqrt(1.0 - RESTING ** 2))


def test_the_merged_area_is_the_beads_own_cross_section() -> None:
    centre, sensors, merged = _merged_rig()
    radii = _radii()
    for row in (5, 20, 100):                                   # beads of different size
        radius, m = radii[row], merged[row]
        assert m.sideViews == 2 and not m.isLifted
        assert m.areaShoelace == pytest.approx(_resting_area(radius), rel=0.015)
        # the top-down view fills the undercut below the widest point: 0.193 r^2 more (6.5 %)
        assert m.areaTopDown == centre[row].areaShoelace
        assert m.areaTopDown == pytest.approx(_resting_area(radius) + 0.1927 * radius ** 2, rel=0.015)
        # the bead rests on 60 % of its width; the side sensors' sight lines land 3 % further out
        assert m.contactWidth == pytest.approx(1.2 * radius, rel=0.05)
        assert m.widthOuter == pytest.approx(2.0 * radius, rel=0.01) and m.widthTopDown == centre[row].widthOuter
        assert m.heightP95 == pytest.approx(centre[row].heightP95, rel=0.01)   # the top is the same top
        assert m.mergeMismatch < 10.0                           # the sensors agree where the outline changes sensor
        assert np.isnan(m.areaSimpson)                          # one height per x no longer holds


def test_the_merged_cloud_names_its_sensors_and_leaves_the_centre_profile_alone() -> None:
    centre, sensors, merged = _merged_rig()
    p, m = centre[20], merged[20]
    assert p.pointSensor is None and p.areaTopDown is None and p.sideViews is None     # the input is untouched
    assert m.x is not p.x and len(m.x) > len(p.x)                                      # the flanks came in
    assert len(m.x) == len(m.z) == len(m.floorMask) == len(m.pointSensor)
    assert set(np.unique(m.pointSensor)) == set(SENSOR_CODES.values())
    filament = np.flatnonzero(~m.floorMask)
    codes = m.pointSensor[filament]
    # along the outline: right sensor, then the centre sensor over the middle, then the left sensor
    assert codes[0] == SENSOR_CODES["right"] and codes[-1] == SENSOR_CODES["left"]
    assert np.all(np.diff(np.flatnonzero(codes == SENSOR_CODES["centre"])) == 1)
    assert abs(m.z[filament[0]]) < 30.0 and abs(m.z[filament[-1]]) < 30.0      # it starts and ends on the floor
    flat = merged[55]                                                           # bare floor: the centre's points
    assert flat.sideViews is None and np.array_equal(flat.x, centre[55].x) and not flat.pointSensor.any()


def test_a_missing_side_view_keeps_the_top_down_outline_on_that_side() -> None:
    centre, sensors, merged = _merged_rig(dropped={"right": [20], "left": [21, 22], "both": []})
    radius = _radii()[20]
    one = merged[20]                                            # the right frame of this trigger was lost
    assert one.sideViews == 1 and np.isnan(one.contactWidth)
    assert SENSOR_CODES["right"] not in one.pointSensor and SENSOR_CODES["left"] in one.pointSensor
    # the left undercut is gone, the right one is still filled: half of the 0.193 r^2 remain
    assert one.areaShoelace == pytest.approx(_resting_area(radius) + 0.0964 * radius ** 2, rel=0.015)
    centre_only = merge_profile(centre[20], None, None)        # no side view at all: the top-down outline
    assert not centre_only.left_used and not centre_only.right_used and np.isnan(centre_only.mismatch)
    assert np.array_equal(centre_only.x, centre[20].x) and np.array_equal(centre_only.floor, centre[20].floorMask)
    assert merge_profile(centre[55], None, None) is None        # bare floor: nothing to merge


def test_a_lifted_bead_is_closed_where_the_sight_lines_cross() -> None:
    lifts = np.full(240, RESTING)
    lifts[96:144] = LIFTED                                      # one stretch of bead hangs in the air
    centre, sensors, merged = _merged_rig(lifts=lifts)
    radius, m = _radii()[130], merged[130]
    assert m.isLifted and m.sideViews == 2 and np.isnan(m.contactWidth)
    # what the three views cannot rule out: the circle plus the wedge between the two sight lines below it,
    # r^2 (tan 46 deg - 46 deg) — not the column down to the floor that the top-down view counts
    hull = np.pi * radius ** 2 + radius ** 2 * (np.tan(np.radians(46.0)) - np.radians(46.0))
    assert m.areaShoelace == pytest.approx(hull, rel=0.03)
    assert m.areaTopDown == pytest.approx(2.0 * radius * LIFTED * radius + 0.5 * np.pi * radius ** 2, rel=0.02)
    filament = np.flatnonzero(~m.floorMask)
    assert m.z[filament].min() > 0.2 * radius                   # the outline stays above the floor
    assert m.x[filament[0]] == m.x[filament[-1]] and m.z[filament[0]] == m.z[filament[-1]]   # a closed loop
    assert not merged[20].isLifted                              # a resting bead of the same run


def test_the_merge_summary_counts_the_side_views() -> None:
    centre, sensors, merged = _merged_rig(dropped={"right": [20, 21]})
    lines = merge_summary_lines(merged)
    beads = sum(p.sideViews is not None for p in merged)
    assert lines[0].startswith(f"Merge: {beads} profiles with a bead")
    assert "lifted off the floor in 0 profiles" in lines[0]
    assert "merged area 9" in lines[1] and "floor contact on 6" in lines[1]   # ~94 % of top-down, ~62 % of the width
    assert merge_summary_lines(merge_profiles(*_bare_floor())) == ["Merge: no profile with a bead"]


def _bare_floor():
    """Centre profiles and side sensors of a capture that shows only floor (the sensors aligned on a bead run)."""
    centre, centre_id, centre_arrival, frames = _rig(_radii())
    sensors = align_side_sensors(centre, centre_id, centre_arrival, frames, (LEFT_SENSOR_IP, RIGHT_SENSOR_IP))
    floor_only = [centre[k] for k in range(48, 60)]             # the gap after the first bead
    for sensor in sensors.values():
        sensor.pairing.partner = sensor.pairing.partner[48:60]
        sensor.frame_lag = 0.0
    return floor_only, sensors


def test_the_viewer_draws_the_merged_outline(rig) -> None:
    centre, centre_id, centre_arrival, frames = rig
    sensors = align_side_sensors(centre, centre_id, centre_arrival, frames, (LEFT_SENSOR_IP, RIGHT_SENSOR_IP))
    fig = plot_sensor_overlay(centre, sensors, title="synthetic", show=False)
    view = fig._sensor_overlay
    view._slider.set_val(20)
    second_line = fig._suptitle.get_text().split("\n")[1]
    assert second_line.startswith("merged outline: area") and "side views used: left + right" in second_line
    assert "floor contact" in second_line and len(view._outline.get_xdata()) > 200 and view._outline.get_visible()
    view._slider.set_val(55)                                    # bare floor
    assert "no bead" in fig._suptitle.get_text() and len(view._outline.get_xdata()) == 0

    class Key:
        key = "o"

    view._slider.set_val(20)
    view._on_key(Key())
    assert not view._outline.get_visible()
    plt.close(fig)


# --- the three-sensor twin: its key, its cache, the comparison with the one-laser result ----------------------------
def test_a_three_sensor_capture_has_a_twin_with_its_own_cache() -> None:
    run, twin = get_experiment("Exp1Good"), get_experiment("Exp1Good" + THREE_SENSOR_SUFFIX)
    assert twin.key == "Exp1Good_3L" and twin.three_sensor and not run.three_sensor
    assert twin.raw_file == run.raw_file and twin.plc_file == run.plc_file and twin.plc_offset_s == run.plc_offset_s
    assert twin.processed_file.endswith("_processed3.h5") and run.processed_file.endswith("_processed.h5")
    assert twin.material == run.material + ", 3 lasers"         # the plots keep the two setups apart
    with pytest.raises(KeyError, match="single-sensor capture"):
        get_experiment("MayExp1" + THREE_SENSOR_SUFFIX)
    with pytest.raises(KeyError, match="unknown experiment"):
        get_experiment("NoSuchRun" + THREE_SENSOR_SUFFIX)


def test_the_merged_cloud_survives_the_cache(tmp_path) -> None:
    centre, sensors, merged = _merged_rig()
    path = str(tmp_path / "twin_processed3.h5")
    save_profiles(merged, path, kind="processed", **merge_attributes(sensors))
    loaded = load_profiles(path)
    m, back = merged[20], loaded[20]
    assert np.array_equal(back.pointSensor, m.pointSensor) and back.pointSensor.dtype == np.uint8
    assert np.array_equal(back.x, m.x) and np.array_equal(back.z, m.z) and np.array_equal(back.floorMask, m.floorMask)
    assert back.areaTopDown == m.areaTopDown and back.widthTopDown == m.widthTopDown
    assert back.contactWidth == pytest.approx(m.contactWidth) and back.sideViews == 2 and not back.isLifted
    assert np.array_equal(back.widthOuterIdx, m.widthOuterIdx)
    assert not loaded[55].pointSensor.any() and len(loaded[55].pointSensor) == len(loaded[55].x)   # bare floor
    values_only = load_profiles(path, scalars_only=True)        # what the 2D plots read
    assert values_only[20].pointSensor is None and values_only[20].areaTopDown == m.areaTopDown
    with h5py.File(path, "r") as f:                             # how the side sensors were merged in
        assert f.attrs["merge_left_angle_deg"] == pytest.approx(MOUNT["left"][0], abs=0.05)
        assert f.attrs["merge_right_paired_share"] == 1.0 and f.attrs["merge_left_frame_used"] == 0.0

    one_laser = str(tmp_path / "one_processed.h5")              # a one-laser list is written as before
    save_profiles(centre, one_laser, kind="processed")
    with h5py.File(one_laser, "r") as f:
        assert "pointSensor" not in f["points"] and "areaTopDown" not in f["scalars"]
    assert load_profiles(one_laser)[20].pointSensor is None

    some = [copy.copy(p) for p in merged[:3]]
    some[1].pointSensor = None
    with pytest.raises(ValueError, match="all or on none"):
        save_profiles(some, str(tmp_path / "mixed.h5"))


def test_the_side_sensors_come_back_from_the_twins_cache(tmp_path, rig) -> None:
    centre, centre_id, centre_arrival, frames = rig
    sensors = align_side_sensors(centre, centre_id, centre_arrival, frames, (LEFT_SENSOR_IP, RIGHT_SENSOR_IP))
    sensors["left"].frame_lag = -0.8             # as on the rig: the merge pairs the left frame of the trigger before
    merged = merge_profiles(centre, sensors)
    first, last = 30, 200                        # the cache holds the rows the PLC log covers, not every frame
    path = str(tmp_path / "twin_processed3.h5")
    save_profiles(merged[first:last], path, kind="processed")
    assert load_sides(path) is None              # a twin written before the side sensors were stored
    save_sides(path, sensors, first, last)

    back = load_sides(path)
    assert back is not None and list(back) == ["left", "right"]
    for name, sensor in sensors.items():
        again = back[name]
        assert again.frames.ip == sensor.frames.ip and again.pairing.partner.shape[0] == last - first
        assert again.merge_lag == sensor.merge_lag and again.frame_lag == sensor.frame_lag
        assert again.transform == sensor.transform and again.pairing.agreement == sensor.pairing.agreement
        for lag in (-1, 0, 1):                   # the same frames pair with every row, the neighbours included
            want, got = sensor.pairing.lagged(lag)[first:last], again.pairing.lagged(lag)
            assert np.array_equal(want >= 0, got >= 0)
            for row in (0, 77, last - first - 1):
                if want[row] >= 0:
                    assert np.array_equal(sensor.frames.points(int(want[row]))[1],
                                          again.frames.points(int(got[row]))[1])
        # only the frames these rows can pair with are stored, with a few to spare
        assert len(again.frames) <= (last - first) + 2 * SIDE_STORE_MARGIN + 1 < len(sensor.frames)
    assert back["right"].pairing.partner[150 - first] == -1          # a dropped frame stays dropped
    assert sensor_check_lines(back, 0.0)[0].split("|")[1:] == sensor_check_lines(sensors, 0.0)[0].split("|")[1:]
    # merging the cache's own centre rows with the sensors from the cache gives the twin's outlines again
    again_merged = merge_profiles(centre[first:last], back)
    assert all(np.array_equal(a.x, b.x) and np.array_equal(a.z, b.z)
               for a, b in zip(again_merged, merged[first:last]))
    # the profiles are read as before, and adding the side sensors again replaces them
    assert len(load_profiles(path)) == last - first
    save_sides(path, sensors, first, last)
    with h5py.File(path, "r") as f:
        assert sorted(f["sides"]) == ["centre_frame_id", "left", "right"] and "x" in f["sides/left"]
    with pytest.raises(ValueError, match="not a processed cache"):
        raw_like = str(tmp_path / "raw.h5")
        h5py.File(raw_like, "w").close()
        save_sides(raw_like, sensors, first, last)


def test_raw_of_a_twin_is_what_the_centre_sensor_recorded(tmp_path, rig) -> None:
    import os
    from dataclasses import replace

    import dataAnalysisSetup as setup
    from profileLoading import read_file_attrs
    from profileProcessingAlgorithms import unlevel_profiles

    centre, centre_id, centre_arrival, frames = rig
    sensors = align_side_sensors(centre, centre_id, centre_arrival, frames, (LEFT_SENSOR_IP, RIGHT_SENSOR_IP))
    merged = merge_profiles(centre, sensors)
    run = replace(get_experiment("Exp1Good"), key="Fake", raw_file=str(tmp_path / "fake.h5"))
    twin = replace(run, key="Fake" + THREE_SENSOR_SUFFIX, three_sensor=True)
    attrs = {"kind": "processed", "source_file": run.raw_file, "raw_start": 0, "raw_end": len(centre),
             "level_angle": 0.01, "level_offset": 5.0}
    save_profiles(centre, run.processed_file, **attrs)
    save_profiles(merged, twin.processed_file, **attrs)
    twin_profiles, twin_attrs = load_profiles(twin.processed_file), read_file_attrs(twin.processed_file)
    recorded = unlevel_profiles(centre, 0.01, 5.0)       # the centre sensor's profiles before the levelling

    raw = setup._raw_profiles(twin, twin_profiles, twin_attrs)
    assert len(raw) == len(centre)
    assert all(a.x.shape == b.x.shape and np.allclose(a.x, b.x) and np.allclose(a.z, b.z)
               for a, b in zip(raw, recorded))
    assert any(len(r.x) != len(m.x) for r, m in zip(raw, twin_profiles))   # not the merged cloud taken back
    thinned = setup._raw_profiles(twin, twin_profiles[::4], twin_attrs, step=4)   # the caller kept every 4th
    assert len(thinned) == len(twin_profiles[::4]) and np.allclose(thinned[5].z, recorded[20].z)
    # a one-laser run: its own profiles taken back, as before
    own = setup._raw_profiles(run, load_profiles(run.processed_file), read_file_attrs(run.processed_file))
    assert np.allclose(own[20].x, recorded[20].x) and np.allclose(own[20].z, recorded[20].z)
    # the centre sensor's own profiles are also what the 3D view's "centre sensor" layer of a twin shows
    assert len(setup._centre_profiles(twin, twin_attrs)) == len(centre)
    # without a one-laser cache of the same profiles the merged cloud is taken back (and a line says so)
    os.remove(run.processed_file)
    assert setup._centre_profiles(twin, twin_attrs) is None
    fallback = setup._raw_profiles(twin, twin_profiles, twin_attrs)
    assert [len(r.x) for r in fallback] == [len(m.x) for m in twin_profiles]


def test_the_comparison_names_what_changed_and_what_did_not() -> None:
    centre, sensors, merged = _merged_rig()
    lines = compare_setups(centre, merged)
    assert lines[0] == "One laser against three sensors: 240 profiles, row by row"
    assert lines[1].startswith("identical (") and "arrivalTime" in lines[1] and "rollerbandSpeed" in lines[1]
    assert "areaShoelace" not in lines[1]
    area = next(line for line in lines if line.strip().startswith("areaShoelace"))
    assert "192 of 192 values differ, median -5." in area       # the undercut is no longer counted (5 to 6 %)
    assert lines[-1].startswith("only in the three-sensor result (") and "areaTopDown" in lines[-1]
    assert "contactWidth" in lines[-1] and "sideViews" in lines[-1]
    assert compare_setups(centre[:5], merged)[0].startswith("The two results hold different profiles: 5")
