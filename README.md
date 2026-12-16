# Rollerband — LIDAR Profile Analysis

Tools for capturing, storing, processing and visualising 2D laser-line profiles
from a **Baumer OX200** LIDAR sensor, as part of a PhD research project on
"Rollerband" additive-manufacturing prints.

A *profile* is a single cross-sectional scan: a row of `(x, z)` points where `x`
is the position across the sensor's field of view and `z` is the measured height.
Many profiles taken along a print path reconstruct the 3D shape of a printed filament.
Processing splits each profile into the flat **floor** (the substrate) and the raised
**filament** (the printed material), and measures the filament's width, cross-sectional area,
per-segment volume, and segment/defect lengths. (Units: 1 unit ≈ 0.01 mm.)

---

## What the project does

1. **Capture** — listen for UDP packets from the sensor and write each profile
   (plus its measurement metadata) into an HDF5 file.
2. **Process** — level every profile against the substrate (one median rotation + shift
   for the whole set), categorise each point as **floor** or **filament**, flag substrate-only
   ("flat") profiles, measure the filament **width** two ways (from the smoothed-slope peaks
   and from the outer filament points), its cross-sectional **area** two ways (integration and
   the shoelace formula), and — per filament segment along the print path — its **volume** and
   **length** (plus the **defect length** of each pure-floor gap). Cached to a small processed HDF5.
3. **Visualise** — lay the profiles out along a computed print path and render them as an
   interactive 3D point cloud (floor vs filament in colour, flat profiles highlighted, width
   markers, baselines), plus a feature heat-map coloured by any per-profile measure with a live
   feature selector and colour-scale modes (linear / log / clip / rank). Additional 2D matplotlib views
   compare features — over **time**, and against a **PLC machine input** (a stepwise cell with box/violin
   per level for setpoint channels like rollerband speed — including how often the filament breaks per
   metre of belt, how much of the belt is covered by filament, the mass balance against the pump flow, and the speed from which on it ruptures regularly — and a continuous cell with a density cloud +
   trend + Spearman r for analogue channels like pressures/torque) to spot correlations. Every plot says in
   one line what the feature selected last is.
4. **Compare runs** — several experiment runs (e.g. different materials) can be loaded together: the
   heat-map shows one run at a time with a run switch, and the 2D views compare the runs by **material**
   or by **run**. The mass-balance plot compares all runs in % (over time and per belt speed), with one
   laser and three sensors side by side.

The September captures also hold two **side sensors** (about 46° to either side of the centre sensor), which
see the flanks of the bead down to the floor. They can be looked at together with the centre sensor — a 2D
cross-section viewer and a 3D view with one cloud per sensor — after `sensorMerge` has paired the frames of
each trigger and aligned the side sensors to the centre frame. It also merges the three views into one
outline per profile (shown in the viewer, with the merged area next to the top-down one — about 7 % smaller).
The merged result is a second analysis of the same recording, the run's **three-sensor twin**: process it
with `python profileProcessing.py Exp1Good_3L` (its own cache; the one-laser cache is not touched) and use
the key `Exp1Good_3L` like any run key — e.g. `ACTIVE_RUNS = ("Exp1Good", "Exp1Good_3L")` compares the
two setups in the 2D plots. With a twin among the runs shown, the plots also offer its own values in a
group "Sensors" (top-down area and width, floor-contact width, side views used, lifted, mismatch between
the sensors). See [ARCHITECTURE.md](ARCHITECTURE.md).
(`old/profileRegistration.py` is the old, dormant attempt at this.)

---

## Quickstart

```bash
# 1. Create and activate a virtual environment
python -m venv .venv
.venv\Scripts\activate          # Windows (PowerShell:  .venv\Scripts\Activate.ps1)
# source .venv/bin/activate     # Linux / macOS

# 2. Install dependencies
pip install -r requirements.txt
```

### Capture profiles from the sensor

```bash
python rawProfileUdpCapturing.py
```
Listens on the UDP address/port set at the top of `rawProfileUdpCapturing.py`
(`192.168.0.251:1234` by default) and appends to an HDF5 file.

### Process, then visualise stored profiles

Processing is decoupled from plotting so the view can be re-run cheaply. Run the
process step once (writes a processed cache), then the plot step as often as you like:

```bash
python profileProcessing.py             # the run named by datasetConfig.ACTIVE: raw HDF5 → processed cache (run once)
python profileProcessing.py Exp1Good    # or any registered run(s), by key
python dataAnalysis.py                  # processed cache → interactive views (run freely)
```
Every experiment run is registered in `datasetConfig.py`: its raw capture, its PLC machine log, the
material printed, the day and the sensor to read. Each run gets its own processed cache next to its raw
file. The machine log is joined to each profile at the moment its cross-section left the nozzle (the sensor
sits 0.5 m of belt downstream); `python profileProcessing.py --check-alignment <run>` checks that alignment
against the data, and `--check-sensors <run>` how the two side sensors of a three-sensor capture pair and
align with the centre sensor. Two lines in that file choose what the scripts work on:

- `ACTIVE` — the one run processed and plotted by default;
- `ACTIVE_RUNS` — several runs to look at together (empty = just `ACTIVE`). The heat-map then shows one
  run at a time with a run switch, and the 2D plots get a "compare by: material / run" switch.

`dataAnalysis.py` is a cell-based workbench (`# %%` cells): run the cells one at a time in an interactive
window (VS Code / Jupyter). It opens PyVista 3D windows and matplotlib plots, so it needs a display.

```bash
pytest                                  # the test suite (synthetic data only; no sensor or display needed)
```

> **Note:** the sensor's UDP address and port are still set at the top of `rawProfileUdpCapturing.py`.

---

## Data flow

```
 Baumer OX200 ──UDP──> rawProfileUdpCapturing.py ──> HDf5data/*.h5 (raw)
                                              │
                                              ▼
                                  profileProcessing.py ──> *_processed.h5 (cache)
                                                              │
                                                              ▼
                                                        dataAnalysis.py
                                                        (load cache(s) → 3D + 2D plots)
```

## Where things live

| Path                  | Contents                                              |
| --------------------- | ----------------------------------------------------- |
| `*.py` (root)         | Source modules and entry-point scripts                |
| `HDf5data/`           | Captured profile data (HDF5) — not version-controlled |
| `ProfileData/`        | Older CSV profile exports (unused; the CSV loaders were removed) |
| `Pics/`               | Saved figures / screenshots                           |
| `old/`, `RandomOther/`, `testGIthubCircleSquare/` | Scratch / legacy experiments      |
| `Baumer_OX200_EN.pdf` | Sensor datasheet & UDP protocol reference             |

---

## Documentation map

| File                                 | Purpose                                                  |
| ------------------------------------ | -------------------------------------------------------- |
| [ARCHITECTURE.md](ARCHITECTURE.md)   | Components, module dependencies, execution flows, risks  |
| [CLAUDE.md](CLAUDE.md)               | Conventions & guidance for AI / future contributors      |
| [TODO.md](TODO.md)                   | Prioritised backlog of suggested improvements            |
| [CHANGELOG.md](CHANGELOG.md)         | Notable changes over time                                |

---

## Entry points at a glance

| Script                              | Role                                              |
| ----------------------------------- | ------------------------------------------------- |
| `rawProfileUdpCapturing.py`                   | Acquisition: sensor → HDF5                         |
| `datasetConfig.py`                  | Run registry: every run's files + material, and which run(s) are active |
| `profileProcessing.py`                | **Active** process step: raw → processed cache     |
| `dataAnalysis.py`                   | **Active** plot step: processed cache(s) → 3D + 2D views |
| `LidarProfileAnalysis_oldRegistration.py` | Legacy analysis using the registration path  |
