"""Run registry: every experiment run the pipeline knows, in one place.

One `Experiment` entry per run holds only FACTS ABOUT THE RECORDING — where its files are, what material was
printed, on which day, and which sensor to read. Every run goes through the same processing code with the
same constants; nothing here changes a computational rule.

- `ACTIVE` is the run the entry points use by default: `python profileProcessing.py` processes it and the
  `dataAnalysis` cells plot it. Edit it to switch runs (the workbench re-reads it on every `load()`).
- `python profileProcessing.py <key> [<key> ...]` processes any registered run(s) regardless of `ACTIVE`.
- Each run's processed cache sits next to its raw file (`<raw>_processed.h5`).
"""
from dataclasses import dataclass

_DATA = "HDf5data/RealExperiments"
_MAY = f"{_DATA}/ClayAndWater_2026_05_28"
_SEP = f"{_DATA}/ClayWaterVMAChange_2026_09_30"

# Centre sensor of the three-sensor trio (centre / left / right = .101 / .102 / .103) — the only one analysed.
CENTRE_SENSOR_IP = "192.168.0.101"

# How far the PLC controller's clock runs AHEAD of the capture PC's clock (seconds), per experiment day.
# Subtracted from the PLC timestamps so the PLC log shares the profiles' `arrivalTime` clock. It is a property
# of the day (two free-running clocks), not of a single run.
#
# THE VALUES USED ARE THE HAND MEASUREMENTS — both clocks read off on the day (decision of 2026-11-23):
#   2026-05-28: 564 s  (9 min 24 s)
#   2026-09-30: 657 s  (PLC 10:46 vs PC 10:35:03 = 10 min 57 s; see experimentDescription_VMAchanges.txt)
#
# An automatic estimate exists as well and is kept in the code, but it is NOT used for the join for now:
# `plcData.estimate_plc_offset_error` aligns belt stop/start seen in the profiles (they freeze while the belt
# stands still) with the logged belt speed. Every processed run logs its own estimate next to the value used,
# and `python profileProcessing.py --estimate-offset <keys>` estimates from scratch. Its results:
#   2026-05-28: 562.2 s  (median of Exp1 561.7 s and Exp2 562.7 s; Exp3 has no belt stop)
#   2026-09-30: 659.0 s  (median of 12 runs, 9 of them within 0.1 s)
# So it sits about 2 s BELOW the hand value in May and about 2 s ABOVE it in September. The reason is not
# understood: a fixed machine delay (e.g. the belt halting slightly after the logged stop) would shift both
# days the same way, so it cannot explain both. Until that is resolved the hand measurements are the default.
# To switch a day to the estimate, replace its value here and reprocess that day's runs.
PLC_OFFSET_S_BY_DAY: dict[str, float] = {
    "2026-05-28": 564.0,
    "2026-09-30": 657.0,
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
    use: bool = True              # include in the default multi-run loads (False = registered but set aside)
    note: str = ""                # remarks from the experiment description

    @property
    def processed_file(self) -> str:
        """Path of this run's processed cache (next to the raw file)."""
        return self.raw_file.replace(".h5", "_processed.h5")

    @property
    def material(self) -> str:
        """Material label shared by all runs of the same mix, e.g. 'W/C 1.375, VMA 0.5 %'."""
        return f"W/C {self.water_clay:g}, VMA {self.vma_pct:g} %"

    @property
    def plc_offset_s(self) -> float:
        """PLC-minus-PC clock offset (s) of this run's day — the hand measurement (see `PLC_OFFSET_S_BY_DAY`)."""
        return PLC_OFFSET_S_BY_DAY[self.day]


def _sep(key: str, folder: str, raw: str, plc: str, water_clay: float, vma_pct: float,
         use: bool = True, note: str = "") -> Experiment:
    """A run of the 2026-09-30 campaign (three-sensor capture -> read the centre sensor)."""
    return Experiment(key, f"{_SEP}/{folder}/{raw}", f"{_SEP}/{folder}/{plc}", "2026-09-30",
                      water_clay, vma_pct, source_ip=CENTRE_SENSOR_IP, use=use, note=note)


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


def get_experiment(key: str | None = None) -> Experiment:
    """Return the registry entry for `key` (default: the `ACTIVE` run)."""
    key = ACTIVE if key is None else key
    if key not in EXPERIMENTS:
        raise KeyError(f"unknown experiment {key!r}; registered runs: {', '.join(EXPERIMENTS)}")
    return EXPERIMENTS[key]


# Fixed aliases for the code written against the May Exp1 run — the side projects (video clips, print-path
# cladding) and tools that address its profiles / segments by index. They do NOT follow `ACTIVE`.
LEGACY_KEY = "MayExp1"
RAW_FILE = EXPERIMENTS[LEGACY_KEY].raw_file
PLC_FILE = EXPERIMENTS[LEGACY_KEY].plc_file
PROCESSED_FILE = EXPERIMENTS[LEGACY_KEY].processed_file
