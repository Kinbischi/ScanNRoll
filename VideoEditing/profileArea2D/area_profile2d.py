"""2D profile clip for the presentation video: one laser scan profile whose filament cross-section area varies
smoothly over time (thins and swells, like necks) without ever breaking. Side project, off the analysis pipeline
(see README.md next to this file); it only reads one profile from the processed cache.

The shape is a real body profile (TEMPLATE, the one version B of the zoom insert traces). Its width and height are
scaled with the within-segment exponents measured on the kept-segment bodies, so a thinner cross-section looks like
a real thinner one (mostly lower, slightly narrower). The shaded region is exactly the pipeline's `areaShoelace`
polygon (filament points + the z = 0 floor), and the readout is that area of the drawn points. Not a real
sequence: the area-over-time curve is designed (AREA_BUMPS / AREA_WANDER) and loops seamlessly.

Usage (Python 3.11):  area_profile2d.py A | B | preview
  A = profile + area readout,  B = A + a scrolling area-vs-time trace,  preview = a few stills of both into work/
"""
import os
import shutil
import subprocess
import sys
import time

import cv2
import numpy as np
from PIL import Image, ImageDraw, ImageFont

HERE = os.path.dirname(os.path.abspath(__file__))
VIDEO_DIR = os.path.dirname(HERE)                         # VideoEditing/ (output videos, git-ignored)
REPO = os.path.dirname(VIDEO_DIR)
WORK = os.path.join(VIDEO_DIR, "work", "profileArea2D")   # preview stills (git-ignored)
sys.path.insert(0, REPO)

from datasetConfig import PROCESSED_FILE  # noqa: E402
from profileLoading import load_profiles  # noqa: E402
from profileProcessingAlgorithms import _filament_area_shoelace  # noqa: E402

_ANACONDA_FFMPEG = r"C:\Users\zimme\anaconda3\pkgs\ffmpeg-4.2.2-he774522_0\Library\bin\ffmpeg.exe"
FFMPEG = os.environ.get("FFMPEG") or shutil.which("ffmpeg") or _ANACONDA_FFMPEG  # needs libx264
NAMES = {"A": "profileAreaVariation2D.mp4", "B": "profileAreaVariation2D_areaTrace.mp4"}

# --- clip ---
W, H, FPS = 1920, 1080, 30
DURATION = 15.0      # s; everything below is periodic in DURATION, so the clip loops seamlessly
SS = 2               # supersampling: drawn at 2x with 1/16 px precision, area-downsampled -> smooth sub-pixel motion

# --- shape (profile units: 1 unit = 0.01 mm) ---
TEMPLATE = 60999                     # real body profile: segment 49, 0.1 m/s, 274 mm2 (zoomInsert version B's line)
WIDTH_EXP, HEIGHT_EXP = 0.375, 0.711  # within-segment log-log slopes of widthOuter / heightP95 vs areaShoelace
#                                       (kept-segment bodies, measured 2026-10-09): a thinner bead is mostly lower
SHADOW_L, SHADOW_R = 0.039, 0.053    # floor hidden beside the filament (laser shadow): x gap / filament height (median)
DX = 12.0                            # sensor point spacing
FLOOR_HALF = 3700.0                  # floor drawn this far either side of the filament centre (runs off both frame
#                                      edges; the real sensor range, 6760 wide, sits 240 off-centre)
POINT_STEP = 2                       # draw every 2nd point, as the 3D viewer does
MEAN_OUTLINE = True                  # dashed outline of the mean cross-section (makes the variation readable in a still)
FLOOR_TEXTURE = 4.0                  # static floor roughness (1 sigma)
NOISE = 2.5                          # slowly varying measurement noise on every point (1 sigma) -> a live sensor look
NOISE_KEY = 5                        # frames between noise keyframes (cubic B-spline in between: smooth, no flicker)

# --- area over time: factor on A0 (the template's area with its floor re-levelled to z = 0; printed at start) ---
AREA_BUMPS = ((2.7, -0.17, 0.55), (6.3, 0.07, 0.9), (9.7, -0.19, 0.6), (12.9, -0.09, 0.5))  # (centre s, amp, sigma s)
AREA_WANDER = ((1, 0.025, 0.4), (3, 0.012, 1.3), (7, 0.006, 2.1))   # (cycles per clip, amplitude, phase)

# --- look (RGB) ---
WHITE = (255, 255, 255)
FLOOR_C = (139, 69, 19)      # saddlebrown, the floor colour of the 3D view
FIL_C = (0, 128, 0)          # green, the filament colour of the 3D view
FILL_ALPHA = 0.22
TEXT_C = (40, 40, 40)
LABEL_C = (115, 115, 115)
GRID_C = (226, 226, 226)
REF_C = (150, 150, 150)
DOT_R = 2.6                  # dot radius (px)
FONT = r"C:\Windows\Fonts\segoeui.ttf"
FONT_LIGHT = r"C:\Windows\Fonts\segoeuisl.ttf"

# layouts: profile centre x, floor y (px), scale (px per profile unit); B adds the trace panel
LAYOUT = {"A": dict(cx=960, fy=850, s=0.40),
          "B": dict(cx=960, fy=640, s=0.29)}
PANEL = (300, 790, 1680, 1000)     # B: area trace box (x0, y0, x1, y1) px
TRACE_WINDOW = 6.0                 # s of history shown; "now" at the right edge
TRACE_RANGE = (180.0, 320.0)       # mm2 shown on the trace's y axis


# ---------------------------------------------------------------------------------------------------- template ---
def _template() -> dict:
    """Arch (filament points) of the TEMPLATE profile in normalised form + its floor model."""
    p = load_profiles(os.path.join(REPO, PROCESSED_FILE))[TEMPLATE]
    o = np.argsort(p.x)
    x, z, floor = p.x[o], p.z[o], p.floorMask[o]
    fit = np.polyfit(x[floor], z[floor], 2)                 # gently bowed belt
    xa, za = x[~floor], z[~floor]
    xc, half = (xa[0] + xa[-1]) / 2, (xa[-1] - xa[0]) / 2
    z0 = np.polyval(fit, xc)                                 # floor level under the filament -> z = 0
    h0 = np.percentile(za - z0, 95)                          # like heightP95
    return dict(u=(xa - xc) / half, v=(za - z0) / h0, half=half, h0=h0, floor_coef=fit, xc=xc, z0=z0)


T = _template()
_rng = np.random.default_rng(7)
FLOOR_X = np.arange(-FLOOR_HALF, FLOOR_HALF + DX / 2, DX)    # fixed sensor grid, relative to the filament centre
FLOOR_Z = np.polyval(T["floor_coef"], FLOOR_X + T["xc"]) - T["z0"] + _rng.normal(0, FLOOR_TEXTURE, FLOOR_X.size)
N_ARCH = T["u"].size
N_KEYS = int(round(DURATION * FPS / NOISE_KEY))
_NOISE_FLOOR = _rng.normal(0, NOISE / 0.69, (N_KEYS, FLOOR_X.size))   # /0.69: B-spline averaging shrinks sigma
_NOISE_ARCH = _rng.normal(0, NOISE / 0.69, (N_KEYS, N_ARCH))
ARCH_SHOW = np.unique(np.round(np.linspace(0, N_ARCH - 1, N_ARCH // POINT_STEP + 1)).astype(int))
FLOOR_SHOW = np.arange(0, FLOOR_X.size, POINT_STEP)
A0 = _filament_area_shoelace(T["u"] * T["half"], T["v"] * T["h0"]) * 1e-4   # template area after re-levelling, mm2


def _scales(a: float) -> tuple[float, float]:
    """Width and height factors for area factor a (the change split by the measured exponents; product = a)."""
    norm = WIDTH_EXP + HEIGHT_EXP
    return a ** (WIDTH_EXP / norm), a ** (HEIGHT_EXP / norm)


def area_factor(t: "float | np.ndarray") -> "float | np.ndarray":
    """Designed area-over-time curve (factor on A0): gentle wander + necks/swells as wrapped Gaussians."""
    t = np.asarray(t, float)
    a = np.ones_like(t)
    for c, amp, sig in AREA_BUMPS:
        d = (t - c + DURATION / 2) % DURATION - DURATION / 2      # periodic distance
        a = a + amp * np.exp(-0.5 * (d / sig) ** 2)
    for n, amp, ph in AREA_WANDER:
        a = a + amp * np.sin(2 * np.pi * n * t / DURATION + ph)
    return a


def _bspline_noise(keys: np.ndarray, t: float) -> np.ndarray:
    tau = t * FPS / NOISE_KEY
    i, f = int(np.floor(tau)), tau - np.floor(tau)
    w = np.array([(1 - f) ** 3, 3 * f ** 3 - 6 * f ** 2 + 4, -3 * f ** 3 + 3 * f ** 2 + 3 * f + 1, f ** 3]) / 6
    return sum(w[j] * keys[(i - 1 + j) % N_KEYS] for j in range(4))


def profile_at(t: float) -> dict:
    """The synthetic scan at time t: arch (all filament points), floor points + their visibility (0..1), area."""
    a = float(area_factor(t))
    fw, fh = _scales(a)
    half, h = T["half"] * fw, T["h0"] * fh
    ax = T["u"] * half
    az = T["v"] * h + _bspline_noise(_NOISE_ARCH, t)
    fz = FLOOR_Z + _bspline_noise(_NOISE_FLOOR, t)
    edge_l, edge_r = -half - SHADOW_L * h, half + SHADOW_R * h   # floor is hidden between these (shadow + filament)
    fade = DX * POINT_STEP                                        # a floor point fades in/out over this much travel
    vis = np.clip(np.maximum((edge_l - FLOOR_X) / fade, (FLOOR_X - edge_r) / fade) + 0.5, 0.0, 1.0)
    area = _filament_area_shoelace(ax, az) * 1e-4                 # mm2, exactly the pipeline formula
    return dict(ax=ax, az=az, fz=fz, vis=vis, area=area)


MEAN_FACTOR = float(area_factor(np.arange(int(round(DURATION * FPS))) / FPS).mean())
A_MEAN = A0 * MEAN_FACTOR                                         # mean area over the clip (the dashed reference)


# ----------------------------------------------------------------------------------------------------- drawing ---
def _blend(canvas: np.ndarray, mask: np.ndarray, colour: tuple, alpha: float = 1.0) -> None:
    """Composite a uint8 coverage mask in `colour` onto the float RGB canvas (only within the mask's bbox)."""
    x, y, w, h = cv2.boundingRect(mask)
    if w == 0 or h == 0:
        return
    a = mask[y:y + h, x:x + w, None].astype(np.float32) * (alpha / 255.0)
    sub = canvas[y:y + h, x:x + w]
    sub *= 1 - a
    sub += a * np.array(colour, np.float32)


def _fx(v: np.ndarray) -> np.ndarray:
    """1x pixel coordinates -> cv2 fixed point at SS scale (4 fractional bits)."""
    return np.round(np.asarray(v) * SS * 16).astype(np.int32)


def _dots(canvas: np.ndarray, px: np.ndarray, py: np.ndarray, colour: tuple, alpha: "np.ndarray | None" = None,
          r: float = DOT_R) -> None:
    mask = np.zeros(canvas.shape[:2], np.uint8)
    rr = int(round(r * SS * 16))
    for k, (u, v) in enumerate(zip(_fx(px), _fx(py))):
        c = 255 if alpha is None else int(round(255 * alpha[k]))
        if c > 0:
            cv2.circle(mask, (int(u), int(v)), rr, c, -1, cv2.LINE_AA, shift=4)
    _blend(canvas, mask, colour)


def _polyline(canvas: np.ndarray, px: np.ndarray, py: np.ndarray, colour: tuple, width: float) -> None:
    mask = np.zeros(canvas.shape[:2], np.uint8)
    pts = np.column_stack((_fx(px), _fx(py))).reshape(-1, 1, 2)
    cv2.polylines(mask, [pts], False, 255, max(1, int(round(width * SS))), cv2.LINE_AA, shift=4)
    _blend(canvas, mask, colour)


def _dashed(canvas: np.ndarray, px: np.ndarray, py: np.ndarray, colour: tuple, width: float,
            dash: float = 10.0, gap: float = 8.0, alpha: float = 1.0) -> None:
    """Dashed polyline along a path (dash/gap in 1x px of arc length)."""
    P = np.column_stack((px, py)).astype(float)
    cum = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
    mask = np.zeros(canvas.shape[:2], np.uint8)
    s = 0.0
    while s < cum[-1]:
        e = min(s + dash, cum[-1])
        inner = P[(cum > s) & (cum < e)]
        ends = [np.array([np.interp(v, cum, P[:, 0]), np.interp(v, cum, P[:, 1])]) for v in (s, e)]
        pts = np.vstack([ends[0], inner, ends[1]])
        cv2.polylines(mask, [np.column_stack((_fx(pts[:, 0]), _fx(pts[:, 1]))).reshape(-1, 1, 2)], False, 255,
                      max(1, int(round(width * SS))), cv2.LINE_AA, shift=4)
        s = e + gap
    _blend(canvas, mask, colour, alpha)


def _fill(canvas: np.ndarray, px: np.ndarray, py: np.ndarray, colour: tuple, alpha: float) -> None:
    mask = np.zeros(canvas.shape[:2], np.uint8)
    pts = np.column_stack((_fx(px), _fx(py))).reshape(-1, 1, 2)
    cv2.fillPoly(mask, [pts], 255, cv2.LINE_AA, shift=4)
    _blend(canvas, mask, colour, alpha)


_fonts: dict = {}


def _font(size: int, light: bool = False) -> ImageFont.FreeTypeFont:
    key = (size, light)
    if key not in _fonts:
        _fonts[key] = ImageFont.truetype(FONT_LIGHT if light else FONT, size)
    return _fonts[key]


def _mean_shape() -> tuple[np.ndarray, np.ndarray]:
    """Outline of the mean cross-section (smoothed template arch at MEAN_FACTOR + the two sides down to z = 0)."""
    fw, fh = _scales(MEAN_FACTOR)
    u = np.linspace(-1, 1, 200)
    x, z = u * T["half"] * fw, np.polyval(np.polyfit(T["u"], T["v"], 8), u) * T["h0"] * fh
    return np.r_[x[0], x, x[-1]], np.r_[0.0, z, 0.0]


MEAN_SHAPE = _mean_shape()


def render(t: float, version: str) -> np.ndarray:
    """One 1920x1080 RGB frame at time t (s) for version A or B."""
    L = LAYOUT[version]
    cx, fy, s = L["cx"], L["fy"], L["s"]
    P = profile_at(t)
    canvas = np.full((H * SS, W * SS, 3), 255.0, np.float32)

    def to_px(x: np.ndarray, z: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        return cx + np.asarray(x) * s, fy - np.asarray(z) * s

    # cross-section area: filament points + straight down to the z = 0 floor (the areaShoelace polygon)
    ax, az = P["ax"], P["az"]
    px, py = to_px(np.r_[ax, ax[-1], ax[0]], np.r_[az, 0.0, 0.0])
    _fill(canvas, px, py, FIL_C, FILL_ALPHA)
    if MEAN_OUTLINE:
        ox, oy = to_px(*MEAN_SHAPE)
        _dashed(canvas, ox, oy, REF_C, 1.6)
    # points: floor (fading in/out at the shadow edges) + filament
    fx, fz = to_px(FLOOR_X[FLOOR_SHOW], P["fz"][FLOOR_SHOW])
    _dots(canvas, fx, fz, FLOOR_C, P["vis"][FLOOR_SHOW])
    ux, uy = to_px(ax[ARCH_SHOW], az[ARCH_SHOW])
    _dots(canvas, ux, uy, FIL_C)

    if version == "B":
        _trace(canvas, t, P)

    img = cv2.resize(canvas, (W, H), interpolation=cv2.INTER_AREA)
    pil = Image.fromarray(np.clip(np.round(img), 0, 255).astype(np.uint8))
    d = ImageDraw.Draw(pil)
    d.text((120, 118), "cross-section area", font=_font(36), fill=LABEL_C, anchor="ls")
    d.text((114, 200), f"{P['area']:.0f} mm²", font=_font(80, light=True), fill=TEXT_C, anchor="ls")
    if MEAN_OUTLINE:   # label at the outline's right shoulder, clear of the largest arch
        lx, ly = to_px(MEAN_SHAPE[0][-1] + 120, MEAN_SHAPE[1][-2])
        d.text((lx, ly), "mean", font=_font(26), fill=REF_C, anchor="lm")
    # scale bar: 10 mm, bottom right of the profile view
    bar, xr = 1000 * s, 1800
    yb = fy + (110 if version == "A" else 70)
    d.line([(xr - bar, yb), (xr, yb)], fill=TEXT_C, width=3)
    d.text((xr - bar / 2, yb + 34), "10 mm", font=_font(28), fill=LABEL_C, anchor="ms")
    if version == "B":
        _trace_labels(d)
    return np.asarray(pil)


def _trace_y(area: "np.ndarray | float") -> "np.ndarray | float":
    x0, y0, x1, y1 = PANEL
    lo, hi = TRACE_RANGE
    return y1 - (np.asarray(area) - lo) / (hi - lo) * (y1 - y0)


def _trace(canvas: np.ndarray, t: float, P: dict) -> None:
    """Scrolling area-vs-time trace: the last TRACE_WINDOW s, now at the right edge, older part fading out."""
    x0, y0, x1, y1 = PANEL
    for a in (200, 250, 300):
        _polyline(canvas, np.array([x0, x1]), np.full(2, _trace_y(a)), GRID_C, 1.5)
    _dashed(canvas, np.array([x0, x1]), np.full(2, _trace_y(A_MEAN)), REF_C, 1.5, dash=9.0, gap=7.0)
    ts = t - np.linspace(TRACE_WINDOW, 0.0, int(TRACE_WINDOW * FPS * 4) + 1)
    # area of the drawn polygon for past times = A0 * factor (the noise moves it by < 0.3 %)
    areas = A0 * area_factor(ts)
    areas[-1] = P["area"]
    px = x1 - (t - ts) / TRACE_WINDOW * (x1 - x0)
    mask = np.zeros(canvas.shape[:2], np.uint8)
    pts = np.column_stack((_fx(px), _fx(_trace_y(areas)))).reshape(-1, 1, 2)
    cv2.polylines(mask, [pts], False, 255, int(round(3.0 * SS)), cv2.LINE_AA, shift=4)
    ramp = np.clip((np.arange(W * SS) / SS - x0) / 220.0, 0.0, 1.0)     # fade the oldest 220 px
    mask = (mask * ramp[None, :]).astype(np.uint8)
    _blend(canvas, mask, FIL_C)
    yd = float(_trace_y(P["area"]))
    _dots(canvas, np.array([x1]), np.array([yd]), WHITE, r=9.0)
    _dots(canvas, np.array([x1]), np.array([yd]), FIL_C, r=6.5)


def _trace_labels(d: ImageDraw.ImageDraw) -> None:
    x0, y0, x1, y1 = PANEL
    for a in (200, 250, 300):
        d.text((x0 - 16, _trace_y(a) + 9), f"{a}", font=_font(26), fill=LABEL_C, anchor="rs")
    d.text((x0 - 16, y0 - 18), "mm²", font=_font(26), fill=LABEL_C, anchor="rs")
    d.text((x1, y1 + 40), "time →", font=_font(28), fill=LABEL_C, anchor="rs")
    d.text((x1 + 18, _trace_y(A_MEAN) + 9), "mean", font=_font(26), fill=REF_C, anchor="ls")


# ------------------------------------------------------------------------------------------------------ output ---
def encode(version: str) -> None:
    """Render all frames of version A or B and encode them (H.264 CRF 16, yuv420p, no audio) into VideoEditing/."""
    n = int(round(DURATION * FPS))
    out = os.path.join(VIDEO_DIR, NAMES[version])
    enc = subprocess.Popen([FFMPEG, "-v", "error", "-y", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", f"{W}x{H}",
                            "-r", str(FPS), "-i", "-", "-c:v", "libx264", "-preset", "slow", "-crf", "16",
                            "-pix_fmt", "yuv420p", "-movflags", "+faststart", out], stdin=subprocess.PIPE)
    t0 = time.perf_counter()
    for k in range(n):
        enc.stdin.write(render(k / FPS, version).tobytes())
    enc.stdin.close()
    enc.wait()
    print(f"version {version}: {n} frames ({n / FPS:.1f} s) -> {NAMES[version]} in {time.perf_counter() - t0:.0f} s")


if __name__ == "__main__":
    arg = sys.argv[1] if len(sys.argv) > 1 else "preview"
    ts = np.arange(int(round(DURATION * FPS))) / FPS
    fac = area_factor(ts)
    print(f"template #{TEMPLATE}: A0 {A0:.1f} mm2, mean {A_MEAN:.1f} mm2, area over the clip "
          f"{A0 * fac.min():.0f}-{A0 * fac.max():.0f} mm2 ({fac.min():.2f}-{fac.max():.2f} x A0)")
    if arg == "preview":
        os.makedirs(WORK, exist_ok=True)
        for v in ("A", "B"):
            for tt in (0.0, 2.7, 6.3, 9.7):
                img = render(tt, v)
                cv2.imwrite(os.path.join(WORK, f"{v}_{tt:04.1f}.png"), cv2.cvtColor(img, cv2.COLOR_RGB2BGR))
        print("preview stills ->", WORK)
    else:
        encode(arg)
