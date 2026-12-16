# Onboarding — taking over the Rollerband LIDAR project

This guide gets you from an empty Windows PC to running every script, and points you to the
right places to understand the code. It assumes you know some Python but not this codebase.
For what the project *is*, start with [README.md](README.md); for the domain vocabulary
(profile, floor, filament, segment, …), read §1 of [CLAUDE.md](CLAUDE.md).

---

## 1. What you get, and from where

| Part | Where it comes from | Size |
| ---- | ------------------- | ---- |
| Code + docs | GitHub: `https://github.com/Kinbischi/ScanNRoll` (public: no account needed to clone or pull) | ~35 MB |
| Experiment data (raw captures, PLC logs, processed caches) | handed over separately (drive / cloud copy) — **not** in git | ~11 GB |
| Python packages | installed from `requirements.txt` (pinned versions) | ~1.5 GB |
| AI assistant | Claude Code with **your own** Claude account | — |

The data folders you should receive, to be placed inside your clone as `HDf5data\` (exact layout below):

- `HDf5data\RealExperiments\ClayWaterVMAChange_2026_09_30\` — the September 2026 campaign (13 runs)
- `HDf5data\RealExperiments\ClayAndWater_2026_05_28\` — the May 2026 runs (incl. the regression baseline files)

Optional, only for side projects: `ColumnData\` (Rhino OBJ + caches for `printPathFromObj.py`) and the
videos for `VideoEditing\` (see the READMEs there).

---

## 2. Set up the PC (once)

1. **Install** (all free):
   - [Git for Windows](https://git-scm.com/download/win) (Claude Code on Windows needs it too).
   - [Python 3.11, 64-bit](https://www.python.org/downloads/windows/) — tick *"Add python.exe to PATH"*; the
     `py` launcher comes with it. Use 3.11: the pinned packages are tested on it.
   - [VS Code](https://code.visualstudio.com/) with the extensions **Python** and **Jupyter** (Microsoft).
   - Optional, only for the video side projects: ffmpeg (`winget install Gyan.FFmpeg`).

2. **Clone the code** (PowerShell, in the folder where you want the project):
   ```powershell
   git clone https://github.com/Kinbischi/ScanNRoll.git
   cd ScanNRoll
   ```

3. **Put the data in place** — copy the received `HDf5data` folder into the clone, so that it looks like:
   ```
   ScanNRoll\
   ├── datasetConfig.py, profileProcessing.py, dataAnalysis.py, …
   └── HDf5data\
       └── RealExperiments\
           ├── ClayAndWater_2026_05_28\       (Exp1, Exp2, Exp3, experimentDescription.txt)
           └── ClayWaterVMAChange_2026_09_30\ (Exp1Good, …, Exp6_2, experimentDescription_VMAchanges.txt)
   ```
   All data paths in the code are relative to the project folder, so nothing needs editing — but scripts
   must be run **from the project folder** (VS Code does that when you open the folder).

4. **Create the Python environment** (in the project folder):
   ```powershell
   py -3.11 -m venv .venv
   .venv\Scripts\Activate.ps1          # if PowerShell refuses: Set-ExecutionPolicy -Scope CurrentUser RemoteSigned
   pip install -r requirements.txt
   ```
   Keep the pinned versions — newer ones (e.g. NumPy 2) are untested and partly break the code.

5. **Check that everything works:**
   ```powershell
   pytest                              # all tests pass (synthetic data, ~10 s)
   python regressionCheck.py compare   # the May Exp1 results match the stored baseline -> "IDENTICAL"
   python regressionCheck.py reprocess Exp1Good   # optional, 2-3 min: today's code reproduces that run's cache -> "IDENTICAL"
   ```

6. **Open the project in VS Code** (*File → Open Folder* → the clone). When asked, choose the `.venv`
   interpreter (or *Ctrl+Shift+P → Python: Select Interpreter → .venv*).

---

## 3. Using the scripts

**Choose the run(s)** in [datasetConfig.py](datasetConfig.py): every experiment run is registered there with
its files, material and remarks. Two lines choose what the scripts work on:
`ACTIVE` (the one run processed and plotted by default) and `ACTIVE_RUNS` (several runs loaded together for
comparing; empty = just `ACTIVE`).

**Process** (raw capture → processed cache, written next to the raw file):
```powershell
python profileProcessing.py                 # the ACTIVE run
python profileProcessing.py Exp4 Exp5       # any registered runs, by key
python profileProcessing.py --check-alignment Exp1Good   # check the PLC time alignment of a processed run
python profileProcessing.py --check-sensors Exp1Good     # check how the side sensors pair and align with the centre sensor
```
The caches you received are ready; you only need to process when the processing code changes or for runs
without a cache (Exp5_2, Exp6 and Exp1Weird have none yet). One run takes a few minutes (May Exp1 ~8 min)
and needs several GB of free RAM — close the browser for long jobs and process one run at a time.

**Plot**: open [dataAnalysis.py](dataAnalysis.py). It is a *cell* workbench: each block starting with
`# %%` has a **Run Cell** link above it (runs in VS Code's interactive window). Any cell can be run first.
3D views open as PyVista windows, 2D plots as separate interactive windows (radio buttons / checkboxes).
Each plot says in one line what the feature you clicked last is (above the plot title; in the heat map under it).
Loading several runs into the 3D heat map takes RAM (seven runs ≈ 3 GB) — 16 GB or more is recommended.
The 3D preprocessing cell shows the same runs (switch with the "run" buttons); with several runs it draws
every 4th profile of each to fit in memory (`PREPROCESSING_RUNS_STEP` in `dataAnalysisSetup.py`).

---

## 4. Using Claude to understand the code

1. Install the **Claude Code** extension in VS Code (publisher: Anthropic) and sign in with your own Claude
   account. Open the Claude panel with the project folder open.
2. Claude reads [CLAUDE.md](CLAUDE.md) automatically: the project's vocabulary, conventions and rules. It does
   **not** know anything else from earlier work — the history and the *reasons* behind decisions are in
   [CHANGELOG.md](CHANGELOG.md) and [ARCHITECTURE.md](ARCHITECTURE.md), and Claude can read them for you.
3. Claude asks before it edits a file or runs a command. If you only want explanations, say so
   ("explain, don't change anything").

Questions that work well to start with:

- *"Explain what happens to one profile from the raw HDF5 file to the processed cache, step by step, with
  the file and function names."*
- *"Which experiment runs exist, which are processed, which are set aside, and why?"*
- *"What is a segment, a continuous zone and the rupturing start speed? Show me where each is computed."*
- *"Walk me through the stepwise plot: what is one data point, and which filters apply?"*
- *"Why is the PLC clock offset 659 s for September? Where is that decided?"*
- *"Draw the module dependency graph and describe each module in one sentence."*

---

## 5. Getting updates

The code changes on GitHub; your copy updates when you **pull**. The easiest way is to ask Claude:

> *"Pull the latest changes from GitHub and summarize what changed. Keep my local edits in datasetConfig.py."*

or by hand:
```powershell
git stash        # only needed if you edited files (e.g. your ACTIVE / ACTIVE_RUNS choice)
git pull
git stash pop
```
After pulling, check two things (Claude can do this for you):
- **`requirements.txt` changed?** → run `pip install -r requirements.txt` again.
- **The processing changed?** The new entries in [CHANGELOG.md](CHANGELOG.md) say when a change needs a
  *reprocess*. Then either run `python profileProcessing.py <keys>` for the runs you use, or ask for freshly
  processed cache files. Until then the plots show results of the old processing.

Your copy is read-only towards GitHub (you can pull, not push), so you cannot break the shared repository.

---

## 6. Background you will not find in the code at a glance

- **Units:** profile coordinates are in 0.01 mm (`x` across the belt, `z` = height).
- **Sensors:** the September captures hold three sensors (centre / left / right, IPs .101 / .102 / .103);
  the analysis reads the **centre** one. The two side sensors look at the same laser line from about 46° on
  either side and see the flanks of the bead down to the floor; `sensorMerge.py` pairs their frames with the
  centre's (by the sensors' frame counters — their clocks are not reliable between sensors) and aligns them
  to the centre frame, merges the three views into one outline per profile, and the workbench shows it in
  2D (the cross-section viewer cell: the three views with the merged outline and, on a button, the run's
  numbers) and in 3D (the preprocessing cell: "load sensor views", then the ticks "centre sensor" / "left sensor" / "right sensor"). The merged result is stored
  as the run's **three-sensor twin**: key `<run>_3L` (e.g. `Exp1Good_3L`), processed with
  `python profileProcessing.py Exp1Good_3L` into its own cache `<raw>_processed3.h5`; the one-laser cache
  stays as it is, and a twin key works wherever a run key does. With a twin among the runs shown, the plots
  offer its own values too (selector group "Sensors"; in the heat map the button "merge → values"). The May
  captures are from one sensor.
- **Machine log (PLC):** its clock runs ahead of the capture PC's clock; the offset per day (May 564 s,
  September 659 s) and how it was determined are explained in `datasetConfig.py`. The sensor sits ~0.5 m of
  belt behind the nozzle, so every PLC value on a profile is the one from when that material was laid down.
- **Material** (water/clay ratio, VMA %) is not in the machine log — VMA was premixed — it comes from the
  experiment descriptions (`experimentDescription*.txt` in the data folders) into the registry.
- **Same rules for all runs:** the registry only holds facts about a recording; every run goes through the
  same code and constants, so runs and materials stay comparable.
- **Runs set aside:** May Exp2 / Exp3 (water added during the run — chaotic) and Exp1Weird are registered with
  `use=False` and not evaluated; of May, only Exp1 is used. Of the Water/Clay 2 runs, Exp4, Exp5 and Exp6_2
  are processed (one laser and three-sensor twin, since 2026-12-12; a continuous, wide and flat bead at 0.04 /
  0.06 / 0.08 m/s) — they served as the test of the three-sensor merge on beads without undercut and are not
  analysed further yet; Exp5_2 and Exp6 are registered but not processed.
- **Big code changes are checked against real data:** `regressionCheck.py` stores a baseline of the May Exp1
  results, and `regressionCheck.py reprocess <key>` checks that today's code still produces any other run's
  cache (it processes into a temporary file; the cache is not touched); see CLAUDE.md §15.
- **Not usable away from the rig:** `rawProfileUdpCapturing.py` (live sensor capture) and its QA tools need
  the sensors on the lab network. `old/profileRegistration.py` is old, dormant code (superseded by `sensorMerge.py`).

---

## 7. Suggested reading order

1. [README.md](README.md) — what the project does, entry points.
2. [CLAUDE.md](CLAUDE.md) §1 — domain primer; §2 — file map.
3. [datasetConfig.py](datasetConfig.py) — the runs.
4. [ARCHITECTURE.md](ARCHITECTURE.md) §1–3 (overview, modules, dependencies), then §4.1 (the pipeline in detail).
5. [profileProcessing.py](profileProcessing.py) → follow the function calls into
   [profileProcessingAlgorithms.py](profileProcessingAlgorithms.py), [plcData.py](plcData.py) and
   [segmentShape.py](segmentShape.py) (its top docstring summarises the segment analysis).
6. [dataAnalysis.py](dataAnalysis.py) — run the cells and look at the results.
7. [TODO.md](TODO.md) for open questions, [CHANGELOG.md](CHANGELOG.md) for the history and reasons.
