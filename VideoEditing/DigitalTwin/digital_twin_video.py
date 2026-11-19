"""DigitalTwin clip for the presentation video: the print-path-from-OBJ digital twin (`printPathFromObj.py`).
Side project, off the analysis pipeline (see README.md next to this file); it only uses printPathFromObj's cached
print path (ColumnData/PrintPath/level1_typeA_path.npz) and real-profile pool, through its own functions.

Three shots, one continuous camera move (26 s, 1920x1080, 30 fps):
  1. whole object, slowly orbiting, coloured by build height; the bead dims to grey and the red defect spheres
     (the tool's 12 injected defects, `defect_markers`) pop in, then fade out again
  2. focused view on top of one branch: the last layers rewind and are printed again, layer by layer (blue print
     path leading, a nozzle, the new bead in green) -> how subsequent layers are added
  3. zoom onto the newest bead, looking along it: the surface fades and the profile point clouds it is built from
     (one measured cross-section per rib) appear

Usage (Python 3.11, from anywhere):  digital_twin_video.py preview | render
"""
import os
import subprocess
import sys
import time

import cv2
import matplotlib
import numpy as np
import pyvista as pv
from scipy.interpolate import PchipInterpolator

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
WORK = os.path.join(os.path.dirname(HERE), "work", "DigitalTwin")   # preview stills (git-ignored)
OUT = os.path.join(HERE, "digitalTwin_printPath.mp4")               # git-ignored (VideoEditing/**/*.mp4)
os.chdir(REPO)                       # printPathFromObj's default cache paths are relative to the repo root
sys.path.insert(0, REPO)
pv.OFF_SCREEN = True

import printPathFromObj as ppo  # noqa: E402

_ANACONDA_FFMPEG = r"C:\Users\zimme\anaconda3\pkgs\ffmpeg-4.2.2-he774522_0\Library\bin\ffmpeg.exe"
FFMPEG = os.environ.get("FFMPEG") or __import__("shutil").which("ffmpeg") or _ANACONDA_FFMPEG  # needs libx264

# --- clip ---
W, H, FPS, SS = 1920, 1080, 30, 2   # rendered at 2x and area-downsampled (smooth edges, no shimmer)
DURATION = 26.0                      # s
VIEW_ANGLE = 30.0                    # vertical field of view (deg)

# --- geometry (obj units = metres) ---
N_NEW = 5                            # top layers that are rewound and printed again in shot 2
BASE_SPACING, BASE_POINTS = 0.02, 12  # rest of the object: rib every 2 cm, 12 points per profile
N_NEAR = 12                          # ... except the layers right below the new ones (seen up close in shot 3):
NEAR_SPACING, NEAR_POINTS = 0.0075, 32
NEW_SPACING, NEW_POINTS = 0.0075, 64  # the new layers: rib every 7.5 mm, the pool's full 64 points per profile
POINT_RADIUS = (0.06, 0.13)          # shot 3: profile points shown fully within 6 cm of the zoom spot, gone by 13 cm
N_DEFECTS = 12                       # as the tool's whole-object cell (positions: its coarse clad)
LEAD = 0.45                          # blue print path drawn this far ahead of the nozzle

# --- timeline (s) ---
GREY_IN = (3.0, 4.4)                 # height colours -> dim grey bead
DIM_OPACITY = 0.12
SPHERES_IN, SPHERE_POP, SPHERE_STAGGER = 4.2, 0.45, 0.13
DEFECTS_OUT = (8.4, 9.5)             # spheres fade, bead back to opaque
REWIND = (10.2, 12.2)                # last N_NEW layers un-print (top first)
PRINT = (12.4, 18.6)                 # ... and print again, one layer after the other
POINTS_IN = (20.2, 21.8)             # newest layer's surface fades to a ghost, its profile point clouds appear
SURFACE_DIM = 0.12
POINT_PX = 6.0                       # profile point size (px at 1080p)

# --- look (RGB 0-255) ---
GREY = np.array([200, 200, 200])
NEW_C = (96, 172, 96)                # new bead surface (green, the filament colour family)
POINT_C = (0, 100, 0)                # profile points (the 3D view's filament green, a touch darker)
PATH_C = (30, 91, 255)               # print path (blue, as in the tool + the 3D video's edge points)
NOZZLE_C = (70, 70, 70)
DEFECT_C = (220, 20, 30)


def ramp(t: float, t0: float, t1: float) -> float:
    """0 -> 1 between t0 and t1 with zero-slope ends (smootherstep)."""
    u = min(max((t - t0) / (t1 - t0), 0.0), 1.0)
    return u * u * u * (u * (6 * u - 15) + 10)


# ------------------------------------------------------------------------------------------------- scene data ---
path = ppo.load_path_npz(ppo.DEFAULT_NPZ)
pool = ppo.get_profile_samples()
AX = path.layer_axis
UP = np.eye(3)[AX]
heights = np.round([float(s[:, AX].mean()) for s in path.strokes], 4)
top_levels = np.unique(heights)[-N_NEW:]
near_levels = np.unique(heights)[-N_NEW - N_NEAR:-N_NEW]
new_ids = [i for i in range(path.n_strokes) if heights[i] in top_levels]
near_ids = [i for i in range(path.n_strokes) if heights[i] in near_levels]
base_ids = [i for i in range(path.n_strokes) if heights[i] not in top_levels and heights[i] not in near_levels]

# defect spheres: the tool's 12 defects (same clad + centre logic as visualise_cladding's whole-object cell)
_c = ppo.clad_path(path, pool, arc_spacing=0.06, profile_points=6, n_defects=N_DEFECTS)
_rib_def = _c.defect.reshape(-1, 6)[:, 0] > 0
_rib_ctr = _c.points.reshape(-1, 6, 3).mean(axis=1)
_di = np.flatnonzero(_rib_def)
DEFECTS = np.array([_rib_ctr[r].mean(axis=0) for r in np.split(_di, np.flatnonzero(np.diff(_di) > 1) + 1)])
DEFECTS = DEFECTS[np.argsort(DEFECTS[:, AX])]                # pop in bottom -> top
SPHERE_R = 8.0 * path.bead_radius                            # the tool's marker radius

_b = ppo.clad_path(path, pool, strokes=base_ids, arc_spacing=BASE_SPACING, profile_points=BASE_POINTS,
                   build_surface=True)
_n = ppo.clad_path(path, pool, strokes=near_ids, arc_spacing=NEAR_SPACING, profile_points=NEAR_POINTS,
                   build_surface=True)
_nq = _n.faces.reshape(-1, 5).copy()
_nq[:, 1:] += _b.points.shape[0]
base_mesh = pv.PolyData(np.vstack([_b.points, _n.points]), np.hstack([_b.faces, _nq.ravel()]))
base_mesh = base_mesh.compute_normals(cell_normals=False, split_vertices=False, auto_orient_normals=False)
HMIN, HMAX = float(_b.points[:, AX].min()), float(path.bbox()[1][AX])
_vir = (matplotlib.colormaps["viridis"](np.linspace(0, 1, 256))[:, :3] * 255).astype(np.float32)


def height_rgb(pts: np.ndarray) -> np.ndarray:
    return _vir[np.clip(((pts[:, AX] - HMIN) / (HMAX - HMIN) * 255).astype(int), 0, 255)]


BASE_VIR = height_rgb(base_mesh.points)
base_mesh["rgb"] = BASE_VIR.astype(np.uint8)


class NewStroke:
    """One stroke of the rewound/re-printed top layers at full detail: its ribs can be revealed as a prefix."""

    def __init__(self, i: int, offset: int):
        c = ppo.clad_path(path, pool, strokes=[i], arc_spacing=NEW_SPACING, profile_points=NEW_POINTS,
                          build_surface=True)
        self.points, self.offset = c.points, offset
        self.rib_along = c.along[::NEW_POINTS]
        self.quads = c.faces.reshape(-1, 5).copy()
        self.quads[:, 1:] += offset
        self.cen = path.strokes[i]
        self.s = ppo._arclength(self.cen)
        self.length = float(self.s[-1])
        self.level = int(np.searchsorted(top_levels, heights[i]))

    def faces(self, frac: float) -> np.ndarray:
        """Quads of the ribs printed so far (fraction of the stroke's length)."""
        k = int(np.searchsorted(self.rib_along, frac * self.length, side="right"))
        return self.quads[:max(k - 1, 0) * (NEW_POINTS - 1)]

    def at(self, d: float) -> np.ndarray:
        d = min(max(d, 0.0), self.length)
        return np.array([np.interp(d, self.s, self.cen[:, k]) for k in range(3)])

    def lead(self, frac: float) -> np.ndarray:
        d0 = frac * self.length
        ds = np.linspace(d0, min(d0 + LEAD, self.length), 40)
        return np.array([self.at(d) for d in ds])


class NewGroup:
    """Some of the new strokes as one mesh (points, precomputed normals, height colours); faces set per frame."""

    def __init__(self, ids: list[int]):
        self.strokes, off = [], 0
        for i in ids:
            ns = NewStroke(i, off)
            self.strokes.append(ns)
            off += ns.points.shape[0]
        self.points = np.vstack([ns.points for ns in self.strokes])
        self.level = np.concatenate([np.full(ns.points.shape[0], ns.level) for ns in self.strokes])
        full = pv.PolyData(self.points, np.hstack([ns.quads.ravel() for ns in self.strokes]))
        self.normals = full.compute_normals(cell_normals=False, split_vertices=False,
                                            auto_orient_normals=False).point_data["Normals"]
        self.vir = height_rgb(self.points)


# the newest layer gets its own mesh: in shot 3 only its surface dissolves into its profile point clouds
LOWER = NewGroup([i for i in new_ids if heights[i] != top_levels[-1]])
TOP = NewGroup([i for i in new_ids if heights[i] == top_levels[-1]])
new_strokes = LOWER.strokes + TOP.strokes

# focus: the top of the branch on the +z side; zoom: a point on its outer contour, seen along the bead at ~45 deg
_top = [ns for ns in new_strokes if ns.level == N_NEW - 1]
FOCUS_STROKE = max(_top, key=lambda ns: ns.cen[:, 2].mean())
BRANCH_C = FOCUS_STROKE.cen.mean(axis=0)


def level_frac(t: float, level: int) -> float:
    """How much of layer `level` (0 = lowest new layer) is printed at time t (rewind top-first, print bottom-first)."""
    if t < REWIND[0]:
        return 1.0
    if t < PRINT[0]:
        step = (REWIND[1] - REWIND[0]) / N_NEW
        t0 = REWIND[0] + (N_NEW - 1 - level) * step
        return 1.0 - min(max((t - t0) / step, 0.0), 1.0)
    step = (PRINT[1] - PRINT[0]) / N_NEW
    return min(max((t - PRINT[0] - level * step) / step, 0.0), 1.0)


def layer_greying(level: int) -> tuple[float, float]:
    """When a printed layer turns from green to grey: as the next one starts (the newest stays green)."""
    if level == N_NEW - 1:
        return (1e9, 2e9)
    end = PRINT[0] + (level + 1) * (PRINT[1] - PRINT[0]) / N_NEW
    return (end, end + 0.6)


# ------------------------------------------------------------------------------------------------------ camera ---
def _outer_point(az_deg: float) -> tuple[int, float]:
    """Index of the newest layer's outermost centreline point toward azimuth az (= on the outer contour), and how
    much the bead turns within +-6 cm of it (deg), or inf near the stroke's start/end."""
    cen, s = FOCUS_STROKE.cen, FOCUS_STROKE.s
    d = np.array([np.sin(np.radians(az_deg)), 0.0, np.cos(np.radians(az_deg))])
    k = int(np.argmax((cen - BRANCH_C) @ d))
    if s[k] < 0.3 or s[-1] - s[k] < 0.3:
        return k, np.inf
    a, b = FOCUS_STROKE.at(s[k] - 0.06) - cen[k], FOCUS_STROKE.at(s[k] + 0.06) - cen[k]
    a[AX] = b[AX] = 0
    return k, 180.0 - np.degrees(np.arccos(np.clip(a @ b / np.linalg.norm(a) / np.linalg.norm(b), -1, 1)))


def _zoom_point(az_deg: float, oblique: float = 55.0) -> tuple[np.ndarray, float, np.ndarray]:
    """A straight stretch of the newest layer's outer contour that can be seen along the bead (`oblique` deg off
    its outward normal, so the profiles read as receding arcs) from close to azimuth az. Returns the point, that
    camera azimuth (unwrapped near az) and the bead direction away from the camera."""
    best = None
    for a in np.arange(0.0, 360.0, 5.0):
        k, turn = _outer_point(a)
        if not np.isfinite(turn):
            continue
        cen = FOCUS_STROKE.cen
        n = cen[k] - BRANCH_C
        n[AX] = 0
        n /= np.linalg.norm(n)
        t = FOCUS_STROKE.at(FOCUS_STROKE.s[k] + 0.03) - FOCUS_STROKE.at(FOCUS_STROKE.s[k] - 0.03)
        t[AX] = 0
        t /= np.linalg.norm(t)
        for sg in (1, -1):
            d = n * np.cos(np.radians(oblique)) + sg * t * np.sin(np.radians(oblique))
            az = az_deg + ((np.degrees(np.arctan2(d[0], d[2])) - az_deg + 180) % 360 - 180)
            cost = abs(turn) + 0.5 * abs(az - az_deg)
            if best is None or cost < best[0]:
                best = (cost, cen[k].copy(), az, -sg * t)
    return best[1], best[2], best[3]


C0 = 0.5 * (path.bbox()[0] + path.bbox()[1])
ZP, AZ_ZOOM, BEAD_DIR = _zoom_point(155.0)
ZT = ZP - UP * 0.004                                          # aim at the newest bead, a little below its top
TOP_T = BRANCH_C - UP * 0.05
#            t      target                            az          el    dist
KEYS = [(0.0, C0, 62.0, 10.0, 7.5),
        (5.0, C0, 92.0, 11.0, 7.4),
        (9.4, C0, 118.0, 13.0, 7.2),
        (11.0, 0.5 * (C0 + TOP_T) + UP * 0.45, 126.0, 26.0, 3.2),
        (12.4, TOP_T, 132.0, 38.0, 1.30),
        (18.6, TOP_T + UP * 0.01, 152.0, 34.0, 1.10),
        (20.2, 0.4 * (TOP_T + UP * 0.01) + 0.6 * ZT, 0.5 * (152.0 + AZ_ZOOM), 26.0, 0.33),
        (21.8, ZT, AZ_ZOOM, 27.0, 0.16),
        (26.0, ZT + BEAD_DIR * 0.03, AZ_ZOOM + 5.0, 23.0, 0.14)]    # drift along the bead
_kt = np.array([k[0] for k in KEYS])
_interp = PchipInterpolator(_kt, np.array([[*k[1], k[2], k[3], np.log(k[4])] for k in KEYS]), axis=0)


def camera(t: float) -> tuple[np.ndarray, np.ndarray]:
    """(position, focal point) at time t: an orbit around a moving target, smoothly interpolated (C1)."""
    v = _interp(min(max(t, 0.0), DURATION))
    target, az, el, dist = v[:3], np.radians(v[3]), np.radians(v[4]), np.exp(v[5])
    off = np.array([np.cos(el) * np.sin(az), np.sin(el), np.cos(el) * np.cos(az)])
    return target + dist * off, target


# -------------------------------------------------------------------------------------------------- rendering ---
class Renderer:
    """One off-screen plotter; every frame updates the dynamic actors + camera and grabs the image."""

    def __init__(self):
        pl = pv.Plotter(off_screen=True, window_size=[W * SS, H * SS])
        pl.set_background("white")
        pl.enable_depth_peeling(number_of_peels=8, occlusion_ratio=0.0)
        self.pl = pl
        self.base = pl.add_mesh(base_mesh, scalars="rgb", rgb=True, smooth_shading=False)
        self.base.prop.interpolation = "gouraud"
        self.groups = []                                     # (NewGroup, mesh, actor): lower new layers, newest layer
        for grp in (LOWER, TOP):
            m = pv.PolyData(grp.points, np.hstack([ns.quads.ravel() for ns in grp.strokes]))
            m.point_data["Normals"] = grp.normals
            m.point_data.active_normals_name = "Normals"
            m["rgb"] = grp.vir.astype(np.uint8)
            a = pl.add_mesh(m, scalars="rgb", rgb=True, smooth_shading=False)
            a.prop.interpolation = "gouraud"
            self.groups.append((grp, m, a))
        self.cloud = pv.PolyData(TOP.points)                 # the newest layer's profile points
        self.cloud["rgba"] = np.zeros((TOP.points.shape[0], 4), np.uint8)
        self.cloud["rgba"][:, :3] = POINT_C
        u = np.clip((np.linalg.norm(TOP.points - ZP, axis=1) - POINT_RADIUS[0]) /
                    (POINT_RADIUS[1] - POINT_RADIUS[0]), 0.0, 1.0)
        self.cloud_alpha = 1 - u * u * u * (u * (6 * u - 15) + 10)   # fade with distance from the zoom spot
        self.points = pl.add_mesh(self.cloud, scalars="rgba", rgba=True, point_size=POINT_PX * SS,
                                  render_points_as_spheres=True)
        sph = pv.Sphere(radius=SPHERE_R, theta_resolution=48, phi_resolution=48)
        self.spheres = []
        for c in DEFECTS:
            a = pl.add_mesh(sph, color=DEFECT_C, smooth_shading=True)
            a.position = c
            self.spheres.append(a)
        noz = pv.Cylinder(center=(0, 0, 0), direction=tuple(UP), radius=0.011, height=0.10, resolution=48)
        noz = noz.translate(UP * (0.008 + 0.05)).triangulate()
        self.nozzle = pl.add_mesh(noz, color=NOZZLE_C, smooth_shading=True)
        self.lead_mesh = None
        pl.camera.up = tuple(UP)
        pl.camera.view_angle = VIEW_ANGLE

    def frame(self, t: float) -> np.ndarray:
        pl = self.pl
        # shot 1: height colours -> dim grey + defect spheres -> opaque grey
        g = ramp(t, *GREY_IN)
        out = ramp(t, *DEFECTS_OUT)
        rgb = ((1 - g) * BASE_VIR + g * GREY).astype(np.uint8)
        base_mesh["rgb"][:] = rgb
        base_mesh.Modified()
        dim = g * (1 - out)
        self.base.prop.opacity = 1 - dim * (1 - DIM_OPACITY)
        for j, a in enumerate(self.spheres):
            s = ramp(t, SPHERES_IN + j * SPHERE_STAGGER, SPHERES_IN + j * SPHERE_STAGGER + SPHERE_POP)
            a.scale = (max(s, 1e-3),) * 3
            a.visibility = s > 0 and out < 1
            a.prop.opacity = 1 - out
        # the new layers: part of the object in shot 1, rewound, then printed in green
        printing = t >= PRINT[0]
        p = ramp(t, *POINTS_IN)
        for grp, m, a in self.groups:
            faces = [ns.faces(level_frac(t, ns.level)) for ns in grp.strokes]
            faces = [f for f in faces if f.size]
            a.visibility = bool(faces)
            if faces:
                m.faces = np.vstack(faces).ravel()
            if printing:                                     # green while printed, grey once the next layer starts
                done = np.array([ramp(t, *layer_greying(k)) for k in range(N_NEW)])[grp.level][:, None]
                m["rgb"][:] = ((1 - done) * np.array(NEW_C) + done * GREY).astype(np.uint8)
            else:
                m["rgb"][:] = ((1 - g) * grp.vir + g * GREY).astype(np.uint8)
            m.Modified()
            fade = p * (1 - SURFACE_DIM) if grp is TOP else 0.0     # shot 3: only the newest layer dissolves
            a.prop.opacity = (1 - dim * (1 - DIM_OPACITY)) * (1 - fade)
        self.points.visibility = p > 0
        if p > 0:
            self.cloud["rgba"][:, 3] = np.round(255 * p * self.cloud_alpha).astype(np.uint8)
            self.cloud.Modified()
        # nozzle + leading blue print path on the layer being printed
        active = None
        if PRINT[0] <= t < PRINT[1] + 0.6:
            lvl = min(int((t - PRINT[0]) / ((PRINT[1] - PRINT[0]) / N_NEW)), N_NEW - 1)
            active = [ns for ns in new_strokes if ns.level == lvl]
        noz_a = ramp(t, PRINT[0] - 0.4, PRINT[0]) * (1 - ramp(t, PRINT[1], PRINT[1] + 0.5))
        self.nozzle.visibility = noz_a > 0
        self.nozzle.prop.opacity = noz_a
        if self.lead_mesh is not None:
            pl.remove_actor(self.lead_mesh, render=False)
            self.lead_mesh = None
        if active:
            focus = next((ns for ns in active if ns.cen[:, 2].mean() > 0), active[0])
            fr = level_frac(t, focus.level)
            self.nozzle.position = focus.at(fr * focus.length)
            lines = [ns.lead(level_frac(t, ns.level)) for ns in active if level_frac(t, ns.level) < 1]
            if lines:
                pts = np.vstack(lines)
                cells, o = [], 0
                for ln in lines:
                    cells += [len(ln), *range(o, o + len(ln))]
                    o += len(ln)
                lm = pv.PolyData(pts)
                lm.lines = np.array(cells)
                self.lead_mesh = pl.add_mesh(lm, color=PATH_C, line_width=4.5 * SS, opacity=noz_a)
        pos, foc = camera(t)
        pl.camera.position, pl.camera.focal_point = tuple(pos), tuple(foc)
        pl.camera.up = tuple(UP)
        pl.camera.view_angle = VIEW_ANGLE
        pl.reset_camera_clipping_range()
        pl.render()
        img = pl.screenshot(return_img=True)
        return cv2.resize(img, (W, H), interpolation=cv2.INTER_AREA)


def encode() -> None:
    """Render every frame and encode (H.264 CRF 16, yuv420p, 30 fps, no audio)."""
    n = int(round(DURATION * FPS))
    r = Renderer()
    enc = subprocess.Popen([FFMPEG, "-v", "error", "-y", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", f"{W}x{H}",
                            "-r", str(FPS), "-i", "-", "-c:v", "libx264", "-preset", "slow", "-crf", "16",
                            "-pix_fmt", "yuv420p", "-movflags", "+faststart", OUT], stdin=subprocess.PIPE)
    t0 = time.perf_counter()
    for k in range(n):
        enc.stdin.write(np.ascontiguousarray(r.frame(k / FPS)).tobytes())
        if k % 100 == 0:
            print(f"  frame {k}/{n}  {time.perf_counter() - t0:.0f} s", flush=True)
    enc.stdin.close()
    enc.wait()
    print(f"{n} frames ({n / FPS:.1f} s) -> {OUT} in {time.perf_counter() - t0:.0f} s")


if __name__ == "__main__":
    print(f"{len(base_ids) + len(near_ids)} base strokes ({base_mesh.n_points} pts), {len(new_ids)} new strokes "
          f"({LOWER.points.shape[0] + TOP.points.shape[0]} pts) on {N_NEW} layers, {len(DEFECTS)} defects; "
          f"zoom az {AZ_ZOOM:.1f}")
    if (sys.argv[1] if len(sys.argv) > 1 else "preview") == "preview":
        os.makedirs(WORK, exist_ok=True)
        r = Renderer()
        times = [float(a) for a in sys.argv[2:]] or [0.0, 3.5, 6.5, 9.0, 11.0, 13.5, 16.0, 19.0, 21.0, 25.0]
        for tt in times:
            cv2.imwrite(os.path.join(WORK, f"dt_{tt:05.2f}.png"), cv2.cvtColor(r.frame(tt), cv2.COLOR_RGB2BGR))
        print("preview stills ->", WORK)
    else:
        encode()
