"""PLC channels offered by the plots: the grouped channel list, the extrusion speed and the draw ratio.

Synthetic profiles only — no data folder, sensor or display needed.
"""
import numpy as np
import pytest

from plcData import ALL_PLC_COLUMNS, DERIVED_PLC_COLUMNS, PLC_COLUMNS, PLC_GROUPS
from profilePointsClass import profileData
from profileProcessingAlgorithms import channel_levels

RATE_HZ = 100.0
PUMP_L_PER_MIN = 1.03    # the mortar pump while printing
EXTRUSION_M_S = 0.05464  # 1.03 L/min through the 2 cm nozzle


def _profile(belt: "float | None", pump: "float | None", visco1: float = 0.0) -> profileData:
    p = profileData("p", np.zeros(1), np.zeros(1))
    p.rollerbandSpeed, p.mortarPumpFlow, p.viscoPump1_VMAflow = belt, pump, visco1
    p.viscoPump2_AcceleratorFlow = 0.0
    return p


def test_every_channel_is_offered_once_in_its_group() -> None:
    assert len(ALL_PLC_COLUMNS) == len(set(ALL_PLC_COLUMNS))
    assert set(ALL_PLC_COLUMNS) == set(PLC_COLUMNS) | set(DERIVED_PLC_COLUMNS)
    assert [name for name, _ in PLC_GROUPS][0] == "speed" and "drawRatio" in PLC_GROUPS[0][1]


def test_extrusion_speed_and_draw_ratio() -> None:
    p = _profile(0.13, PUMP_L_PER_MIN)
    assert p.extrusionSpeed == pytest.approx(EXTRUSION_M_S, rel=1e-3)
    assert p.drawRatio == pytest.approx(0.13 / EXTRUSION_M_S, rel=1e-3)                 # ~2.38: stretched
    assert _profile(0.13, PUMP_L_PER_MIN, visco1=120.0).drawRatio < p.drawRatio          # more flow, less stretch
    assert _profile(0.13, 0.0).drawRatio is None                                         # pumps off
    assert _profile(0.13, 0.0, visco1=120.0).drawRatio is None    # mortar pump off: no print, though water runs
    assert _profile(None, PUMP_L_PER_MIN).drawRatio is None and _profile(0.13, None).drawRatio is None


def test_draw_ratio_levels_follow_the_held_belt_speeds() -> None:
    # 20 s at 0.1 m/s, a 1 s ramp step at 0.15, 20 s at 0.2 m/s; the pump runs throughout
    speeds = np.concatenate([np.full(2000, 0.1), np.full(100, 0.15), np.full(2000, 0.2)])
    profiles = []
    for i, v in enumerate(speeds):
        p = _profile(float(v), PUMP_L_PER_MIN)
        p.rollerbandSpeedAtScan = float(v)                  # a sensor right at the nozzle: scan = deposition
        p.sensorTime = p.arrivalTime = p.depositionTime = i / RATE_HZ
        profiles.append(p)
    levels = channel_levels(profiles, "drawRatio")
    assert np.all(levels[:2000] == round(0.1 / EXTRUSION_M_S, 2))
    assert np.all(np.isnan(levels[2000:2100]))                    # the ramp step is no level
    assert np.all(levels[2100:] == round(0.2 / EXTRUSION_M_S, 2))
