"""Run registry: every experiment run the pipeline knows, in one place.

One `Experiment` entry per run holds only FACTS ABOUT THE RECORDING — where its files are, what material was
printed, on which day, and which sensor to read. Every run goes through the same processing code with the
same constants; nothing here changes a computational rule.

- `ACTIVE` is the run the entry points use by default: `python profileProcessing.py` processes it and the
  `dataAnalysis` cells plot it. Edit it to switch runs (the workbench re-reads it on every `load()`).
- `ACTIVE_RUNS` names several runs for the 2D analysis cells to load together (empty = just `ACTIVE`).
- `python profileProcessing.py <key> [<key> ...]` processes any registered run(s) regardless of `ACTIVE`.
- Each run's processed cache sits next to its raw file (`<raw>_processed.h5`).
- A three-sensor capture has a **three-sensor twin**: the same recording analysed with the two side sensors
  merged in (`sensorMerge`). Its key is the run's key + `THREE_SENSOR_SUFFIX` (e.g. `Exp1Good_3L`); it is not a
  registry entry of its own — `get_experiment` builds it from the run — and it has its own cache
  (`<raw>_processed3.h5`), so the one-laser cache is never touched. Use the twin's key wherever a run key goes:
  `python profileProcessing.py Exp1Good_3L`, `ACTIVE = "Exp1Good_3L"`, `ACTIVE_RUNS = ("Exp1Good", "Exp1Good_3L")`.
"""
from dataclasses import dataclass, replace

_DATA = "HDf5data/RealExperiments"
_MAY = f"{_DATA}/ClayAndWater_2026_05_28"
_SEP = f"{_DATA}/ClayWaterVMAChange_2026_09_30"

# Centre sensor of the three-sensor trio (centre / left / right = .101 / .102 / .103) — the one the one-laser
# analysis reads.
CENTRE_SENSOR_IP = "192.168.0.101"
# The two side sensors: they look at the same laser line from about 46 deg on either side and see the flanks of
# the bead down to the floor (`sensorMerge`). "Left" / "right" are named by what they see on the centre sensor's
# x axis: .102 the flank at smaller x, .103 the flank at larger x (measured on the data, 2026-12-12).
LEFT_SENSOR_IP = "192.168.0.102"
RIGHT_SENSOR_IP = "192.168.0.103"
# Key suffix of a run's three-sensor twin (the same recording with the side sensors merged in), e.g. "Exp1Good_3L".
THREE_SENSOR_SUFFIX = "_3L"
THREE_SENSOR_LABEL = "3 lasers"   # added to the twin's material label, so the plots keep the two setups apart

# How far the PLC controller's clock runs AHEAD of the capture PC's clock (seconds), per experiment day.
# Subtracted from the PLC timestamps so the PLC log shares the profiles' `arrivalTime` clock. It is a property
# of the day (two free-running clocks), not of a single run.
#
# THE VALUES USED (decisions of 2026-11-23) — the hand measurement of the day (both clocks read off and
# written down), checked against the data:
#   2026-05-28: 564 s — the hand measurement (9 min 24 s).
#   2026-09-30: 659 s — the hand note gives the PLC clock to the minute only (PLC 10:46 vs PC 10:35:03, so
#               at least 657 s); 659 s is the value inside that minute that the data pin down, two ways:
#               (1) belt stops: the profiles freeze when the logged belt speed goes to 0 (9 of 12 runs
#                   within 0.1 s of 659.0 s; with 657 s the belt would freeze 2 s BEFORE its logged stop);
#               (2) bead delay: how late the bead reacts to a speed step gives the nozzle -> sensor distance
#                   — 0.47-0.50 m at five steps with 659 s, matching the measured ~0.5 m (0.27-0.35 m with
#                   657 s).
# May's 564 s passes check (2) as it stands (0.50 m and 0.54 m at two steps).
#
# The belt-stop estimate is kept in the code — `plcData.estimate_plc_offset_error`; every processed run logs
# its own estimate next to the value used, and `python profileProcessing.py --estimate-offset <keys>`
# estimates from scratch — but it is for information only and never changes the join. It reproduces
# September's 659.0 s (median of 12 runs) and gives 562.2 s for May (Exp1 561.7 s, Exp2 562.7 s; Exp3 has no
# belt stop): under May's 564 s the profiles freeze about 2.1 s AFTER the logged stop, in both runs. Check (2)
# says 564 s is right there (562.2 s would need 0.54-0.64 m), so in May the belt apparently kept moving for
# ~2 s after the logged stop — which is why the belt-stop estimate is not used on its own.
# To change a day's offset, replace its value here and reprocess that day's runs.
PLC_OFFSET_S_BY_DAY: dict[str, float] = {
    "2026-05-28": 564.0,
    "2026-09-30": 659.0,
}


@dataclass(frozen=True)
class Experiment:
    """One experiment run: its files plus the facts needed to read and label it."""
    key: str                      # unique short name, used on the command line and in the workbench
    raw_file: str                 # raw sensor capture (HDF5, `profile_NNNNNN` groups)
    plc_file: str                 # PLC machine log of the same run (YT-Scope CSV)
    day: str                      # experiment day (ISO date) — selects the PLC clock offset
    water_clay: float             # water / clay mass ratio of the mix
    vma_pct: float                # viscosity-modifying admixture, % (premixed — not visible in the PLC log)
    source_ip: str | None = None  # sensor to read from a multi-sensor capture; None = single-sensor file (all profiles)
    side_ips: tuple[str, str] | None = None  # (left, right) side sensors recorded in the same file; None = none
    use: bool = True              # False = registered but set aside (see `note`); loading it together with other runs warns
    note: str = ""                # remarks from the experiment description
    three_sensor: bool = False    # True = the run's three-sensor twin (side sensors merged in); set by `get_experiment`

    @property
    def processed_file(self) -> str:
        """Path of this run's processed cache (next to the raw file); the three-sensor twin has its own."""
        return self.raw_file.replace(".h5", "_processed3.h5" if self.three_sensor else "_processed.h5")

    @property
    def material(self) -> str:
        """Material label shared by all runs of the same mix, e.g. 'W/C 1.375, VMA 0.5 %'. A three-sensor twin
        carries the setup too ('W/C 1.375, VMA 0.5 %, 3 lasers'), so comparing by material keeps it apart from the
        one-laser runs of the same mix."""
        label = f"W/C {self.water_clay:g}, VMA {self.vma_pct:g} %"
        return f"{label}, {THREE_SENSOR_LABEL}" if self.three_sensor else label

    @property
    def plc_offset_s(self) -> float:
        """PLC-minus-PC clock offset (s) of this run's day (see `PLC_OFFSET_S_BY_DAY`)."""
        return PLC_OFFSET_S_BY_DAY[self.day]


def _sep(key: str, folder: str, raw: str, plc: str, water_clay: float, vma_pct: float,
         use: bool = True, note: str = "") -> Experiment:
    """A run of the 2026-09-30 campaign (three-sensor capture -> read the centre sensor; the two side sensors
    are in the same file)."""
    return Experiment(key, f"{_SEP}/{folder}/{raw}", f"{_SEP}/{folder}/{plc}", "2026-09-30",
                      water_clay, vma_pct, source_ip=CENTRE_SENSOR_IP,
                      side_ips=(LEFT_SENSOR_IP, RIGHT_SENSOR_IP), use=use, note=note)


_RUNS: tuple[Experiment, ...] = (
    # --- 2026-05-28: clay + water, single sensor. The ratio is noted as "1.3 clay ratio to water". ---
    Experiment("MayExp1", f"{_MAY}/Exp1/velocityAlterationsExperiment28_05_26_sensor.h5",
               f"{_MAY}/Exp1/velocityAlterationsExpPLC_28_05_26.csv", "2026-05-28", 1.3, 0.0,
               note="belt-speed sweep 0.02-0.16 m/s; belt slipped at the higher speeds"),
    Experiment("MayExp2", f"{_MAY}/Exp2/watercontentExperimentSensor_28_05_26.h5",
               f"{_MAY}/Exp2/waterContenExperimentPLC_28_05_26.csv", "2026-05-28", 1.3, 0.0, use=False,
               note="0.06 m/s; water added 0-120 mL/min DURING the run (inlet low -> poor mixing)"),
    Experiment("MayExp3", f"{_MAY}/Exp3/watercontentchangeExp2Sensor.h5",
               f"{_MAY}/Exp3/waterContenExp2PLC.csv", "2026-05-28", 1.3, 0.0, use=False,
               note="0.06 m/s; water added 0-120 mL/min DURING the run (inlet high -> better mixing)"),

    # --- 2026-09-30: clay + water + VMA, three sensors. Water/Clay 1.375, belt-speed sweeps 0.07-0.22 m/s ---
    _sep("Exp1Weird", "Exp1Weird", "Exp1_weird.h5", "Exp1WeirdData.csv", 1.375, 0.0, use=False,
         note="first run of the day; set aside for now (profiles look frozen for ~8 s while the PLC "
              "reports the belt moving — not yet looked into)"),
    _sep("Exp1Ok", "Exp1Ok", "Exp1Ok.h5", "Exp1Ok.csv", 1.375, 0.0,
         note="speeds 0.1, 0.14, 0.18, 0.2, 0.12, 0.16"),
    _sep("Exp1Good", "Exp1Good", "Exp1Good.h5", "Exp1Good.csv", 1.375, 0.0,
         note="speeds 0.07, 0.1, 0.13, 0.16, 0.19, 0.22"),
    _sep("Exp2Good1", "Exp2Good1", "Exp2Good1.h5", "Exp2Good1.csv", 1.375, 0.5,
         note="speeds 0.07-0.22; description says 'no 0.22' (the log holds 0.22 for 14 s)"),
    _sep("Exp2Good2", "Exp2Good2", "Exp2Good2.h5", "Exp2Good2.csv", 1.375, 0.5,
         note="speeds 0.1-0.22; pressure loss at 0.22; the log ends without a belt stop"),
    _sep("Exp3Good1", "Exp3Good1", "Exp3Good1.h5", "Exp3Good1.csv", 1.375, 1.0,
         note="speeds 0.07-0.22"),
    _sep("Exp3Good2", "Exp3Good2", "Exp3Good2.h5", "Exp3Good2.csv", 1.375, 1.0,
         note="speeds 0.07-0.22"),
    _sep("Exp3Good3Inverse", "Exp3Good3Inverse", "Exp3Good3.h5", "Exp3Good3.csv", 1.375, 1.0,
         note="speeds descending 0.22 -> 0.07"),

    # --- 2026-09-30, Water/Clay 2 (water compensated), speeds 0.06 / 0.04 / 0.08 m/s; pumping visible in shape ---
    _sep("Exp4", "Exp4", "udp_profiles.h5", "Exp4.csv", 2.0, 0.0),
    _sep("Exp5", "Exp5", "Exp5.h5", "Exp5.csv", 2.0, 0.5),
    _sep("Exp5_2", "Exp5_2", "Exp5_2.h5", "Exp5_2.csv", 2.0, 0.5),
    _sep("Exp6", "Exp6", "Exp6.h5", "Exp6.csv", 2.0, 1.0, note="started when already mixed"),
    _sep("Exp6_2", "Exp6_2", "Exp6_2.h5", "Exp6_2.csv", 2.0, 1.0, note="some problems with the paper"),
)

EXPERIMENTS: dict[str, Experiment] = {run.key: run for run in _RUNS}
if len(EXPERIMENTS) != len(_RUNS):
    raise ValueError("duplicate experiment key in datasetConfig._RUNS")

# The run the entry points use when no key is given. Edit to switch runs.
ACTIVE = "Exp1Good" #"MayExp1"

# The runs the heat-map cell and the 2D analysis cells load TOGETHER (`dataAnalysisSetup.load_runs` /
# `iter_runs`). Empty = just the ACTIVE run, i.e. every cell shows that one run. With several runs the heat
# map shows one at a time (run buttons), the 2D plots compare them by material or by run ("compare by"
# radio), and the feature-vs-time plot shows one at a time (run radio).
ACTIVE_RUNS: tuple[str, ...] = ()
# ACTIVE_RUNS = ("Exp1Ok", "Exp1Good")                           # W/C 1.375, VMA 0 %
# ACTIVE_RUNS = ("Exp2Good1", "Exp2Good2")                       # W/C 1.375, VMA 0.5 %
# ACTIVE_RUNS = ("Exp3Good1", "Exp3Good2", "Exp3Good3Inverse")   # W/C 1.375, VMA 1 %


def get_experiment(key: str | None = None) -> Experiment:
    """Return the registry entry for `key` (default: the `ACTIVE` run).

    A key ending in `THREE_SENSOR_SUFFIX` names the three-sensor twin of the run before the suffix: the same
    entry with `three_sensor` set and that key (its own cache file and material label). Only a run recorded with
    side sensors has one."""
    key = ACTIVE if key is None else key
    if key in EXPERIMENTS:
        return EXPERIMENTS[key]
    base = key[:-len(THREE_SENSOR_SUFFIX)] if key.endswith(THREE_SENSOR_SUFFIX) else None
    if base in EXPERIMENTS:
        if EXPERIMENTS[base].side_ips is None:
            raise KeyError(f"run {base!r} is a single-sensor capture — it has no three-sensor twin {key!r}")
        return replace(EXPERIMENTS[base], key=key, three_sensor=True)
    raise KeyError(f"unknown experiment {key!r}; registered runs: {', '.join(EXPERIMENTS)} "
                   f"(+ '{THREE_SENSOR_SUFFIX}' for the three-sensor twin of a three-sensor capture)")


# Fixed aliases for the code written against the May Exp1 run — the side projects (video clips, print-path
# cladding) and tools that address its profiles / segments by index. They do NOT follow `ACTIVE`.
LEGACY_KEY = "MayExp1"
RAW_FILE = EXPERIMENTS[LEGACY_KEY].raw_file
PLC_FILE = EXPERIMENTS[LEGACY_KEY].plc_file
PROCESSED_FILE = EXPERIMENTS[LEGACY_KEY].processed_file
