# DigitalTwin — print-path-from-OBJ clip (video side project)

**Separate side thing, not part of the analysis pipeline**, and independent of the other video projects in
`VideoEditing/` (see `../README.md`). It shows the `printPathFromObj.py` side project (the digital twin of a printed
object: print path reconstructed from the Rhino OBJ, clad with real measured profiles) as one continuous 26 s shot.
Nothing imports it.

Output: `digitalTwin_printPath.mp4` in this folder (1920x1080, 30 fps, no audio; git-ignored).

## Timeline

| Time | What |
|---|---|
| 0–3 s | Whole object (Y-shaped twin column, 333 layers, 2.65 m), slowly orbiting, coloured by build height (the tool's view) |
| 3–9.5 s | The bead dims to a translucent grey and the 12 red defect spheres pop in one after the other (the tool's injected defects + `defect_markers`, no pillars), then fade out again |
| 9.5–12.4 s | Camera flies to the top of one branch; the last 5 layers rewind (top first) |
| 12.4–18.6 s | The 5 layers are printed again, one after the other: the blue print path leads, a nozzle follows, the layer being printed is green and turns grey once the next one starts |
| 18.6–21.8 s | Zoom onto a straight stretch of the newest layer's outer contour; its surface dissolves into its profile point clouds (one measured cross-section per rib, 64 points each) |
| 21.8–26 s | Slow drift along the bead: rows of profile arcs on the outer contour and the inner star |

## What is used

- Path + profiles come only through `printPathFromObj`: `load_path_npz` (the cached `ColumnData/PrintPath/
  level1_typeA_path.npz`), `get_profile_samples` (the 300-profile pool) and `clad_path` (ribs + swept surface).
  Nothing is re-implemented; the defect positions are the tool's (`n_defects=12` on its coarse whole-object clad).
- Detail levels: the rest of the object rib every 2 cm / 12 points per profile, the 12 layers below the new ones
  every 7.5 mm / 32 points, the 5 new layers every 7.5 mm / all 64 pool points.
- Rendering: off-screen PyVista at 2x (3840x2160), area-downsampled; one continuous camera (orbit around a moving
  target, PCHIP-interpolated keyframes, so no stops or jumps). Needs the `ColumnData/` caches (git-ignored; built by
  `printPathFromObj.py`'s first cell + `get_profile_samples`).

## How to run (Python 3.11, from anywhere)

```bash
py -3.11 VideoEditing/DigitalTwin/digital_twin_video.py preview [t1 t2 ...]   # stills -> VideoEditing/work/DigitalTwin/
py -3.11 VideoEditing/DigitalTwin/digital_twin_video.py render                # full video (~6 min)
```

Needs `pyvista`, `opencv-python`, `scipy`, `matplotlib` and an ffmpeg with libx264 (`FFMPEG` env var, else `ffmpeg`
on PATH, else the Anaconda package-cache copy). Encode: H.264 CRF 16, yuv420p.

Tunables are named constants at the top of `digital_twin_video.py`: the timeline (`GREY_IN`, `REWIND`, `PRINT`,
`POINTS_IN`, ...), `N_NEW` (layers re-printed), detail levels, colours; the camera is the `KEYS` list (time, target,
azimuth, elevation, distance).
