import numpy as np
import h5py
from dataclasses import dataclass, fields
from typing import cast

from profilePointsClass import profileData
from profileProcessingAlgorithms import FLATNESS_RMS_THRESHOLD  # explicit: used in load_profiles


# The three per-point array fields (same length as x/z per profile), stored padded in `/points`.
_POINT_ARRAY_FIELDS = ("x", "z", "floorMask")
# Fixed-length-2 index-pair fields, stored as `[N, 2]` int with -1 = absent (None).
_INDEX_PAIR_FIELDS = ("widthFlankIdx", "widthOuterIdx")
# Per-point small-integer fields only some caches have (same length as x/z per profile), stored padded as uint8
# in `/points/<field>` when every profile carries it: `pointSensor` of a three-sensor twin (sensorMerge).
_OPTIONAL_POINT_FIELDS = ("pointSensor",)
# Run tags: set when a run is loaded for analysis (which run / material a profile belongs to), never stored —
# a cache holds one run, and its file attributes say which.
_RUN_TAG_FIELDS = ("experiment", "material")
_NO_POINTS = np.empty(0)  # x / z of a profile loaded with `scalars_only` (one shared, empty array)
# Group of a three-sensor twin's cache that holds the side sensors' own frames (`save_side_frames`). It is read
# only on request (`load_side_frames`): `load_profiles` never touches it, so loading a cache stays as fast.
SIDES_GROUP = "sides"


def _gzip(arr: np.ndarray) -> "str | None":
    """gzip compression only for non-empty arrays (h5py can't chunk a zero-size dataset)."""
    return "gzip" if arr.size > 0 else None


def save_profiles(profiles: list[profileData], fileName: str, **file_attrs) -> None:
    """Write profileData objects to an HDF5 file as a columnar "table" (processed-cache layout).

    Every per-profile field is one array keyed by profile index (profile *i* = row *i*), so the
    whole cache loads in a handful of bulk reads instead of ~N tiny per-group reads:

    - `/points/x`, `/points/z`, `/points/floorMask` — padded `[N, L]` matrices (L = max point count);
      `/points/lengths` `[N]` gives each profile's valid point count.
    - `/points/widthFlankIdx`, `/points/widthOuterIdx` — `[N, 2]` int (`-1` = absent / None).
    - `/points/pointSensor` — padded `[N, L]` uint8, only when the profiles carry it (a three-sensor twin: which
      sensor each merged point comes from). A one-laser cache has no such dataset.
    - `/scalars/<field>` — one `[N]` float64 per scalar field (NaN = unset).
    - `/names` — `[N]` strings.

    File-level attributes `layout="columnar"` and `n_profiles` mark the format; any extra keywords
    (e.g. `kind="processed"`, `raw_start=...`) are stored as file attributes too. `load_profiles`
    reads this layout and still understands the legacy per-group-attribute layout (older caches and
    raw acquisition files). Only called on processed profiles, which always carry `floorMask`; a
    None `floorMask` is rejected here (it is only representable in the legacy per-group layout).
    """
    n = len(profiles)
    if any(p.floorMask is None for p in profiles):
        raise ValueError("columnar layout requires floorMask on every profile "
                         "(run categorize_floor_points); a None floorMask needs the legacy layout")

    # scalar fields = every persisted field that isn't a point array, index pair, run tag, or the name
    handled = (set(_POINT_ARRAY_FIELDS) | set(_INDEX_PAIR_FIELDS) | set(_OPTIONAL_POINT_FIELDS)
               | set(_RUN_TAG_FIELDS) | {"name"})
    scalar_fields: list[str] = []
    for fld in fields(profileData):
        if fld.name in handled:
            continue
        first = next((getattr(p, fld.name) for p in profiles if getattr(p, fld.name) is not None), None)
        if first is None:
            continue  # unset on every profile -> don't persist
        if isinstance(first, np.ndarray):  # guards against a new array field silently truncating
            raise TypeError(f"array field {fld.name!r} not handled by the columnar layout")
        scalar_fields.append(fld.name)

    lengths = np.array([p.x.shape[0] for p in profiles], dtype=np.int32)
    length = int(lengths.max()) if n else 0
    x_mat = np.zeros((n, length), dtype=np.float64)
    z_mat = np.zeros((n, length), dtype=np.float64)
    fmask = np.zeros((n, length), dtype=bool)
    pair_mats = {name: np.full((n, 2), -1, dtype=np.int32) for name in _INDEX_PAIR_FIELDS}
    for i, p in enumerate(profiles):
        li = int(lengths[i])
        x_mat[i, :li] = p.x
        z_mat[i, :li] = p.z
        fmask[i, :li] = p.floorMask
        for name, mat in pair_mats.items():
            value = getattr(p, name)
            if value is not None:
                mat[i] = value
    optional_mats: dict[str, np.ndarray] = {}   # per-point fields only some caches have: all profiles or none
    for name in _OPTIONAL_POINT_FIELDS:
        carried = [getattr(p, name) is not None for p in profiles]
        if not any(carried):
            continue
        if not all(carried):
            raise ValueError(f"{name!r} is set on {sum(carried)} of {n} profiles — it must be on all or on none")
        mat = np.zeros((n, length), dtype=np.uint8)
        for i, p in enumerate(profiles):
            mat[i, :int(lengths[i])] = getattr(p, name)
        optional_mats[name] = mat

    with h5py.File(fileName, "w") as f:
        for key, value in file_attrs.items():
            f.attrs[key] = value
        f.attrs["layout"] = "columnar"
        f.attrs["n_profiles"] = n
        points = f.create_group("points")
        points.create_dataset("x", data=x_mat, compression=_gzip(x_mat))
        points.create_dataset("z", data=z_mat, compression=_gzip(z_mat))
        points.create_dataset("floorMask", data=fmask, compression=_gzip(fmask))
        points.create_dataset("lengths", data=lengths, compression=_gzip(lengths))
        for name, mat in {**pair_mats, **optional_mats}.items():
            points.create_dataset(name, data=mat, compression=_gzip(mat))
        scalars = f.create_group("scalars")
        for name in scalar_fields:
            col = np.full(n, np.nan, dtype=np.float64)
            for j, p in enumerate(profiles):
                value = getattr(p, name)
                if value is not None:
                    col[j] = float(value)
            scalars.create_dataset(name, data=col, compression=_gzip(col))
        names = np.array([p.name for p in profiles], dtype=object)
        f.create_dataset("names", data=names, dtype=h5py.string_dtype(encoding="utf-8"))
    print(f"Wrote {len(profiles)} profiles to {fileName}")


def _raw_profile_names(f: "h5py.File", source_ip: "str | None") -> list[str]:
    """Sorted `profile_NNNNNN` group names of a raw acquisition file (= capture order).

    `source_ip=None` returns every profile (a single-sensor capture). Otherwise only the profiles whose
    `source_ip` attribute equals it — one sensor out of a multi-sensor capture, whose profiles are
    interleaved in the file. Raises if that sensor has no profiles in the file.
    """
    names = sorted(name for name in f.keys() if name.startswith("profile_"))  # noqa: SIM118 (h5py typing)
    if source_ip is None:
        return names
    present: dict[str, int] = {}
    kept: list[str] = []
    for name in names:
        ip = cast("h5py.Group", f[name]).attrs.get("source_ip")
        ip = ip.decode() if isinstance(ip, bytes) else str(ip)
        present[ip] = present.get(ip, 0) + 1
        if ip == source_ip:
            kept.append(name)
    if not kept:
        raise ValueError(f"no profiles from sensor {source_ip!r} in {f.filename}; sensors present: {present}")
    return kept


def count_profiles(fileName: str, source_ip: "str | None" = None) -> int:
    """Return the number of profiles in an HDF5 file (reads no point data).

    Handles both the columnar layout (from `n_profiles`) and the legacy per-group layout
    (counts `profile_` groups — raw acquisition files and older caches). For a raw multi-sensor capture,
    `source_ip` counts only that sensor's profiles (this scans every group's attributes, so it is no longer
    instant); it is ignored for a processed cache, which holds one sensor.
    """
    with h5py.File(fileName, "r") as f:
        if f.attrs.get("layout") == "columnar":
            points = cast("h5py.Group", f["points"])
            return int(cast("h5py.Dataset", points["lengths"]).shape[0])
        return len(_raw_profile_names(f, source_ip))


def read_file_attrs(fileName: str) -> dict:
    """Return an HDF5 file's file-level attributes (e.g. kind, source_file, raw_start/raw_end)."""
    with h5py.File(fileName, "r") as f:
        return {key: f.attrs[key] for key in f.attrs}


def load_profiles(fileName: str, start: int = 0, end: int | None = None,
                  source_ip: "str | None" = None, scalars_only: bool = False) -> list[profileData]:
    """Load profileData objects from an HDF5 file into a list.

    Reads two kinds of file, routed by their file-level attributes:
      * a columnar "table" processed cache (`layout="columnar"`, written by `save_profiles`) — every
        field is one `[N, ...]` array, read in a handful of bulk reads (fast);
      * a raw acquisition file (`profile_NNNNNN` groups, no `layout`) — takes `x`/`z` plus
        `arrival_time`/`timestamp_*`, ignoring the rest of the sensor metadata.
    An old per-group *processed* cache (`kind="processed"` but no `layout`) is rejected — reprocess it
    to the columnar layout. `isFlat` is re-derived from the cached `flatness` so its threshold can be
    tuned without reprocessing.

    Only profiles in the index range [start:end) are read, so a sub-range can be loaded without
    reading the whole file. Defaults load everything.

    `source_ip` (raw files only) selects one sensor of a multi-sensor capture: only profiles with that
    `source_ip` attribute are loaded, and [start:end) then indexes that sensor's own sequence. The default
    None loads every profile, as for a single-sensor capture. Ignored for a processed cache.

    `scalars_only` (processed cache only) skips the point data: every profile gets its scalar fields
    (features, times, PLC channels) but empty `x` / `z` and no `floorMask` / width indices. That is all the
    2D analysis plots read, and it loads several times faster in a fraction of the memory — meant for
    holding several runs at once. Not for anything that draws or re-measures the cross-sections.
    """
    with h5py.File(fileName, "r") as f:
        if f.attrs.get("layout") == "columnar":
            known = {fld.name for fld in fields(profileData)}
            profiles = _load_columnar(f, start, end, known, scalars_only)
        elif f.attrs.get("kind") == "processed":
            raise ValueError(
                f"{fileName} is an old per-group processed cache; reprocess it to the columnar "
                "layout with `python profileProcessing.py` (the legacy processed-cache reader "
                "was removed).")
        elif scalars_only:
            raise ValueError(f"scalars_only needs a processed cache, but {fileName} is a raw acquisition file")
        else:
            profiles = _load_raw(f, start, end, source_ip)
    print(f"Loaded {len(profiles)} profiles from {fileName}")
    return profiles


def _load_columnar(f: "h5py.File", start: int, end: "int | None", known: set[str],
                   scalars_only: bool = False) -> list[profileData]:
    """Load the columnar-table layout: bulk-read the `[start:end]` slice of every `[N, ...]` array,
    then rebuild each profileData from row `i` (sliced to its stored length). With `scalars_only` the
    point matrices and index pairs are not read at all (see `load_profiles`)."""
    points = cast("h5py.Group", f["points"])
    sl = slice(start, end)
    lengths = cast("h5py.Dataset", points["lengths"])[sl]
    if scalars_only:
        x_mat = z_mat = fmask = None
        pairs = {}
    else:
        x_mat = cast("h5py.Dataset", points["x"])[sl]
        z_mat = cast("h5py.Dataset", points["z"])[sl]
        fmask = cast("h5py.Dataset", points["floorMask"])[sl]
        pairs = {name: cast("h5py.Dataset", points[name])[sl] for name in _INDEX_PAIR_FIELDS}
    optional = {} if scalars_only else {name: cast("h5py.Dataset", points[name])[sl]
                                        for name in _OPTIONAL_POINT_FIELDS if name in points}
    names_col = cast("h5py.Dataset", f["names"])[sl] if "names" in f else None
    scalar_cols: dict[str, np.ndarray] = {}
    if "scalars" in f:
        sg = cast("h5py.Group", f["scalars"])
        scalar_cols = {key: cast("h5py.Dataset", sg[key])[sl] for key in sg if key in known}

    profiles = []
    for r in range(lengths.shape[0]):
        li = int(lengths[r])
        x = _NO_POINTS if x_mat is None else np.array(x_mat[r, :li], dtype=float)
        z = _NO_POINTS if z_mat is None else np.array(z_mat[r, :li], dtype=float)
        if names_col is not None:
            nm = names_col[r]
            name = nm.decode() if isinstance(nm, bytes) else str(nm)
        else:
            name = f"profile_{start + r:06d}"
        prof = profileData(str(name), x, z)
        if fmask is not None:
            prof.floorMask = np.array(fmask[r, :li], dtype=bool) if li > 0 else None
        for field_name, mat in pairs.items():
            if int(mat[r, 0]) >= 0:  # -1 = absent (None); real indices are >= 0
                setattr(prof, field_name, np.array(mat[r], dtype=int))
        for field_name, mat in optional.items():
            setattr(prof, field_name, np.array(mat[r, :li], dtype=np.uint8))
        for key, col in scalar_cols.items():
            val = col[r]
            if not np.isnan(val):  # NaN = unset -> leave the field's default (None)
                setattr(prof, key, val)
        if prof.flatness is not None and np.isfinite(prof.flatness):
            prof.isFlat = prof.flatness < FLATNESS_RMS_THRESHOLD
        profiles.append(prof)
    return profiles


def _load_raw(f: "h5py.File", start: int, end: "int | None",
              source_ip: "str | None" = None) -> list[profileData]:
    """Load a raw acquisition file: one `profile_NNNNNN` group each, taking `x`/`z` plus the two
    timing attributes the analysis uses. The rest of the sensor metadata is ignored.

    `arrival_time` -> `arrivalTime` (absolute capture clock, for the PLC join); `timestamp_sec`(+usec)
    -> `sensorTime` (low-jitter sensor clock, for the physical plot spacing). The full geometry /
    scalar fields are produced by processing, not read here. `source_ip` keeps one sensor's profiles
    (see `_raw_profile_names`); None keeps all.
    """
    profiles = []
    profile_names = _raw_profile_names(f, source_ip)
    for group_name in profile_names[start:end]:
        group = cast("h5py.Group", f[group_name])
        if "x" not in group or "z" not in group:
            continue
        x = cast("h5py.Dataset", group["x"])[:].astype(float)
        z = cast("h5py.Dataset", group["z"])[:].astype(float)
        prof = profileData(group_name, x, z)
        if "arrival_time" in group.attrs:
            prof.arrivalTime = float(group.attrs["arrival_time"])
        if "timestamp_sec" in group.attrs:
            usec = float(group.attrs.get("timestamp_usec", 0))
            prof.sensorTime = float(group.attrs["timestamp_sec"]) + usec / 1e6
        profiles.append(prof)
    return profiles


@dataclass
class SensorFrames:
    """One sensor's raw frames of a multi-sensor capture, kept compact: the sensor's own integer units
    (1 unit = 0.01 mm), padded to one matrix — a run's side sensor takes about 60 MB instead of the ~200 MB of a
    `profileData` list. Frames are in capture order."""
    ip: str                # the sensor's source IP
    frame_id: np.ndarray   # [N] int64 — the sensor's own frame counter (`block_id`); pairs the frames of one trigger
    arrival: np.ndarray    # [N] float64 — capture-PC arrival time (Unix s)
    lengths: np.ndarray    # [N] int32 — valid points per frame
    x: np.ndarray          # [N, L] int16 — across-track position, padded with 0
    z: np.ndarray          # [N, L] uint16 — height, padded with 0

    def __len__(self) -> int:
        return int(self.frame_id.shape[0])

    def points(self, i: int) -> tuple[np.ndarray, np.ndarray]:
        """The (x, z) points of frame `i` as float arrays, in the sensor's raw frame (profile units)."""
        n = int(self.lengths[i])
        return self.x[i, :n].astype(float), self.z[i, :n].astype(float)

    def window(self, start: int, stop: int) -> "SensorFrames":
        """The frames [start:stop) as `SensorFrames` of their own (views of the same arrays, nothing copied)."""
        return SensorFrames(ip=self.ip, frame_id=self.frame_id[start:stop], arrival=self.arrival[start:stop],
                            lengths=self.lengths[start:stop], x=self.x[start:stop], z=self.z[start:stop])


def _attr_text(value: object) -> str:
    """An HDF5 string attribute as str (h5py returns bytes or str depending on how it was written)."""
    return value.decode() if isinstance(value, bytes) else str(value)


def load_side_sensors(fileName: str, centre_ip: str, side_ips: tuple[str, ...]
                      ) -> tuple[np.ndarray, np.ndarray, dict[str, SensorFrames]]:
    """Read the side sensors of a raw multi-sensor capture, plus what pairs them with the centre sensor.

    One pass over the file. Returns `(centre_frame_id, centre_arrival, frames)`:
      * `centre_frame_id` / `centre_arrival` — the centre sensor's frame counter and arrival time, one per centre
        profile in the order `load_profiles(..., source_ip=centre_ip)` loads them (so index = that sequence);
      * `frames` — `{side ip: SensorFrames}` with each side sensor's points and its own frame counter.
    The centre sensor's points are not read here (the pipeline loads them with `load_profiles`).

    Raises ValueError if the file is not a raw capture, or holds no profile of the centre or of a side sensor.
    """
    side_ips = tuple(side_ips)
    centre_id: list[int] = []
    centre_arrival: list[float] = []
    collected: dict[str, dict[str, list]] = {ip: {"id": [], "arrival": [], "x": [], "z": []} for ip in side_ips}
    with h5py.File(fileName, "r") as f:
        if f.attrs.get("layout") == "columnar":
            raise ValueError(f"{fileName} is a processed cache; the side sensors are read from the raw capture")
        for name in sorted(name for name in f.keys() if name.startswith("profile_")):  # noqa: SIM118 (h5py typing)
            group = cast("h5py.Group", f[name])
            ip = _attr_text(group.attrs.get("source_ip"))
            if ip == centre_ip:
                centre_id.append(int(group.attrs["block_id"]))
                centre_arrival.append(float(group.attrs["arrival_time"]))
            elif ip in collected and "x" in group and "z" in group:
                store = collected[ip]
                store["id"].append(int(group.attrs["block_id"]))
                store["arrival"].append(float(group.attrs["arrival_time"]))
                store["x"].append(cast("h5py.Dataset", group["x"])[:])
                store["z"].append(cast("h5py.Dataset", group["z"])[:])
    if not centre_id:
        raise ValueError(f"no profiles from the centre sensor {centre_ip!r} in {fileName}")
    frames: dict[str, SensorFrames] = {}
    for ip, store in collected.items():
        if not store["id"]:
            raise ValueError(f"no profiles from the side sensor {ip!r} in {fileName}")
        lengths = np.array([a.shape[0] for a in store["x"]], dtype=np.int32)
        x = np.zeros((len(lengths), int(lengths.max())), dtype=np.int16)
        z = np.zeros((len(lengths), int(lengths.max())), dtype=np.uint16)
        for i, (xi, zi) in enumerate(zip(store["x"], store["z"])):
            x[i, :xi.shape[0]] = xi
            z[i, :zi.shape[0]] = zi
        frames[ip] = SensorFrames(ip=ip, frame_id=np.array(store["id"], dtype=np.int64),
                                  arrival=np.array(store["arrival"], dtype=float), lengths=lengths, x=x, z=z)
        store.clear()  # the per-frame arrays are not needed any more
    print(f"Loaded side sensors from {fileName}: " + ", ".join(f"{ip} {len(fr)} frames" for ip, fr in frames.items())
          + f" (centre {len(centre_id)})")
    return np.array(centre_id, dtype=np.int64), np.array(centre_arrival, dtype=float), frames


def save_side_frames(fileName: str, centre_frame_id: np.ndarray,
                     sides: "dict[str, tuple[SensorFrames, dict[str, float]]]") -> None:
    """Add the side sensors' frames to an existing processed cache (a three-sensor twin's), so that what shows
    them — the cross-section viewer, the side layers of the 3D view — need not read the raw capture again
    (one group per profile there: about 45 s per run; here a few large tables: a second or two).

    - `/sides/centre_frame_id` — `[N]` int64: the centre sensor's frame counter of every cache row. It is what
      pairs a side frame with a row (`sensorMerge.pair_frames`).
    - `/sides/<name>/frame_id`, `arrival`, `lengths`, `x`, `z` — one side sensor's frames as in `SensorFrames`:
      the points in the sensor's own raw frame and integer units, padded to one matrix. The group's attributes
      hold the sensor's IP and whatever the second tuple entry gives (its alignment; plain numbers).

    A `/sides` group that is already there is replaced. Everything else in the file is left as it is.
    """
    with h5py.File(fileName, "a") as f:
        if f.attrs.get("layout") != "columnar":
            raise ValueError(f"{fileName} is not a processed cache — the side sensors are added to one")
        if SIDES_GROUP in f:
            del f[SIDES_GROUP]
        group = f.create_group(SIDES_GROUP)
        centre_frame_id = np.asarray(centre_frame_id, dtype=np.int64)
        group.create_dataset("centre_frame_id", data=centre_frame_id, compression=_gzip(centre_frame_id))
        for name, (frames, attrs) in sides.items():
            sub = group.create_group(name)
            sub.attrs["ip"] = frames.ip
            for key, value in attrs.items():
                sub.attrs[key] = value
            for field, array in (("frame_id", frames.frame_id), ("arrival", frames.arrival),
                                 ("lengths", frames.lengths), ("x", frames.x), ("z", frames.z)):
                # byte shuffle: the points are 16-bit integers that change little from one to the next
                sub.create_dataset(field, data=array, compression=_gzip(array), shuffle=array.size > 0)
    print(f"Added the side sensors ({', '.join(f'{name}: {len(frames)} frames' for name, (frames, _) in sides.items())})"
          f" to {fileName}")


def load_side_frames(fileName: str) -> "tuple[np.ndarray, dict[str, tuple[SensorFrames, dict]]] | None":
    """Read what `save_side_frames` wrote: `(centre_frame_id, {name: (SensorFrames, attributes)})`.

    None if the cache holds no side sensors — a one-laser cache, or a three-sensor twin processed before they
    were stored (process it again to add them)."""
    with h5py.File(fileName, "r") as f:
        if SIDES_GROUP not in f:
            return None
        group = cast("h5py.Group", f[SIDES_GROUP])
        centre_frame_id = cast("h5py.Dataset", group["centre_frame_id"])[...]
        sides: dict[str, tuple[SensorFrames, dict]] = {}
        for name in group:
            sub = group[name]
            if not isinstance(sub, h5py.Group):
                continue
            attrs = {key: sub.attrs[key] for key in sub.attrs if key != "ip"}
            frames = SensorFrames(ip=_attr_text(sub.attrs["ip"]), frame_id=sub["frame_id"][...],
                                  arrival=sub["arrival"][...], lengths=sub["lengths"][...],
                                  x=sub["x"][...], z=sub["z"][...])
            sides[name] = (frames, attrs)
    return centre_frame_id, sides
