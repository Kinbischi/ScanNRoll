# profileArea2D — 2D profile with a varying cross-section area (video side project)

**Separate side thing, not part of the analysis pipeline**, and independent of the zoom insert in `../zoomInsert/`
(see `../README.md`). Nothing imports it; it only reads one profile from the processed cache.

A 15 s clip (1920x1080, 30 fps, no audio) of one laser scan profile seen in 2D (across the belt x height). Its
filament cross-section area varies smoothly over time: it thins in two neck-like dips, swells, and recovers, but it
never breaks. It is **not a real sequence**: the area-over-time curve is designed, while the shape is real.

| File (in `VideoEditing/`, git-ignored) | Content |
|---|---|
| `profileAreaVariation2D.mp4` | A: profile + shaded area + live area readout + dashed outline of the mean cross-section |
| `profileAreaVariation2D_areaTrace.mp4` | B: the same, smaller, plus a scrolling area-vs-time trace below (last 6 s, dashed mean) |

Both **loop seamlessly** (everything is periodic in the 15 s), so in the editor they can be cut or looped to any
length.

## What is shown (and what is real)

- **Shape:** the real body profile **#60999** (segment 49, 0.1 m/s, 274 mm²; the profile the magenta line in
  zoom-insert version B traces), with its floor re-levelled to z = 0 (267.5 mm²). Brown = floor, green = filament
  (the 3D view's colours), every 2nd point as in the 3D viewer. The sensor only sees the top of the round bead, so
  the floor right beside it is hidden (laser shadow; gap/height ratios taken from the data).
- **Shaded region = exactly the pipeline's `areaShoelace` polygon** (filament points + straight down to the z = 0
  floor), and the readout is `_filament_area_shoelace` of the drawn points.
- **How the shape changes with the area:** width ∝ A^0.375 and height ∝ A^0.711. These are the within-segment
  log-log slopes of `widthOuter` / `heightP95` against `areaShoelace` over the kept-segment bodies (measured
  2026-10-09), so a thinner bead gets mostly lower and only slightly narrower, as in the real data.
- **Range:** 211–290 mm² (mean 259). For comparison, real body areas span ~204–292 mm² (p5–p95), and ruptures start
  around a critical area of 196 mm² (median of `segmentCriticalArea`; p90 228), so the dips stay clear of a break.
- A small, slowly varying measurement noise (2.5 units, cubic B-spline in time) gives a live-sensor look without
  flicker, and floor points fade in/out at the shadow edge instead of popping. All motion is drawn at 2x with
  sub-pixel precision and area-downsampled.

## How to run (Python 3.11)

```bash
py -3.11 VideoEditing/profileArea2D/area_profile2d.py preview   # a few stills of both -> work/profileArea2D/
py -3.11 VideoEditing/profileArea2D/area_profile2d.py A         # version A (~2 min)
py -3.11 VideoEditing/profileArea2D/area_profile2d.py B         # version B (~2 min)
```

Needs `numpy`, `opencv-python`, `Pillow`, the Windows Segoe UI fonts and an ffmpeg with libx264 (`FFMPEG` env var,
else `ffmpeg` on PATH, else the Anaconda package-cache copy, as in `zoomInsert`). Encode: H.264 CRF 16, yuv420p.

Everything tunable is a named constant at the top of `area_profile2d.py`: the area curve (`AREA_BUMPS` = neck dips /
swells, `AREA_WANDER` = slow drift), `DURATION`, the two layouts, `MEAN_OUTLINE`, colours, noise, `TEMPLATE`.
