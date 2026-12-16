"""Mass balance: the filament volume found on the belt against the volume the pumps delivered meanwhile.

Synthetic profiles only — no data folder, sensor or display needed (matplotlib draws off-screen).
"""
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pytest  # noqa: E402

from featureComparison import ALL_RUNS, ONE_LASER_AREA_FIELD, plot_mass_balance  # noqa: E402
from featurePlcTrends import FeaturePlcPlot  # noqa: E402
from profilePointsClass import NOZZLE_AREA_M2, profileData  # noqa: E402
from profileProcessingAlgorithms import (  # noqa: E402
    BALANCE_AREA_FIELDS, PROFILE_UNITS3_TO_M3, deposited_volumes, mass_balance, mass_balance_lines,
    mass_balance_table, measure_filament_volume, printing_mask, pumped_volumes,
)

RATE_HZ = 100.0
PUMP_L_MIN = 1.2                    # = 2e-5 m^3/s
PUMP_M3_S = PUMP_L_MIN * 1e-3 / 60.0
# the cross-section an unbroken filament has when the belt carries off exactly what the pump delivers at 0.1 m/s:
# 2e-5 m^3/s / 0.1 m/s = 2e-4 m^2 = 200 mm^2 = 2e6 profile-unit^2
BALANCED_AREA = 2e6


def _run(key: "str | None", material: "str | None", start_s: float, stretches: list[tuple[float, int]],
         area: float = BALANCED_AREA, gap_every: int = 0) -> list[profileData]:
    """One capture scanned at RATE_HZ with the pump on. Each stretch = (belt speed m/s, profiles), all filament of
    cross-section `area` (profile-unit^2) — with `gap_every` > 0 the last fifth of every `gap_every` profiles is
    a gap."""
    profiles = []
    for speed, count in stretches:
        for k in range(count):
            i = len(profiles)
            p = profileData(f"profile_{i:06d}", np.zeros(1), np.zeros(1))
            p.rollerbandSpeed = p.rollerbandSpeedAtScan = speed  # a sensor right at the nozzle: scan = deposition
            p.sensorTime = p.arrivalTime = p.depositionTime = start_s + i / RATE_HZ
            p.mortarPumpFlow = PUMP_L_MIN
            p.isSegment = not (gap_every and k % gap_every >= 0.8 * gap_every)
            p.areaShoelace = p.areaSimpson = area if p.isSegment else np.nan
            p.isContinuousZone, p.experiment, p.material = True, key, material
            profiles.append(p)
    return profiles


# --- the core ---------------------------------------------------------------------------------------------
def test_the_balance_closes_when_the_belt_carries_off_what_the_pump_delivers() -> None:
    run = _run("A", "X", 0.0, [(0.1, 2000)])
    assert mass_balance(deposited_volumes(run), pumped_volumes(run)) == pytest.approx(100.0)
    thin = _run("A", "X", 0.0, [(0.1, 2000)], area=BALANCED_AREA / 2)   # half the cross-section: half the volume
    assert mass_balance(deposited_volumes(thin), pumped_volumes(thin)) == pytest.approx(50.0)
    fast = _run("A", "X", 0.0, [(0.2, 2000)])   # the same bead laid twice as fast: twice the volume per second
    assert mass_balance(deposited_volumes(fast), pumped_volumes(fast)) == pytest.approx(200.0)


def test_gaps_hold_no_material_but_the_pump_runs_on() -> None:
    run = _run("A", "X", 0.0, [(0.1, 2000)], gap_every=100)   # a fifth of the belt is gaps
    deposited = deposited_volumes(run)
    assert np.all(deposited[[not p.isSegment for p in run]] == 0.0)
    assert mass_balance(deposited, pumped_volumes(run)) == pytest.approx(80.0, abs=0.1)
    assert mass_balance(deposited, pumped_volumes(run), np.arange(1, 80)) == pytest.approx(100.0)  # filament only


def test_the_pumped_volume_is_flow_times_the_time_the_belt_took() -> None:
    run = _run("A", "X", 0.0, [(0.1, 1000)])
    pumped = pumped_volumes(run)
    assert pumped[0] == 0.0                                            # the first profile has no belt advance
    assert pumped[1:] == pytest.approx(PUMP_M3_S / RATE_HZ)            # 0.01 s of pump flow per profile
    run[500].rollerbandSpeed = None                                    # no speed at the deposition: unknown
    assert np.isnan(pumped_volumes(run)[500])
    assert np.isnan(mass_balance(deposited_volumes(run), pumped_volumes(run)))   # ... and so is the balance
    assert mass_balance(deposited_volumes(run), pumped_volumes(run), np.arange(400)) == pytest.approx(100.0)


def test_the_default_volume_is_the_stored_slice_volume() -> None:
    run = _run("A", "X", 0.0, [(0.1, 1000)], gap_every=100)
    measure_filament_volume(run)
    stored = np.array([0.0 if p.sliceVolume is None else p.sliceVolume for p in run]) * PROFILE_UNITS3_TO_M3
    assert deposited_volumes(run) == pytest.approx(stored)


def test_the_extrusion_speed_is_the_pump_flow_over_the_nozzle_area() -> None:
    p = profileData("p", np.zeros(1), np.zeros(1))
    assert p.pumpFlow is None and p.extrusionSpeed is None
    p.mortarPumpFlow, p.viscoPump1_VMAflow = 1.03, 60.0            # L/min and mL/min
    assert p.pumpFlow == pytest.approx((1.03e-3 + 60e-6) / 60.0)   # m^3/s
    assert p.extrusionSpeed == p.pumpFlow / NOZZLE_AREA_M2


# --- the table --------------------------------------------------------------------------------------------
def test_the_table_lists_every_speed_level_and_the_whole_run() -> None:
    a = _run("A", "X", 0.0, [(0.1, 2000), (0.2, 2000)])   # 2 m at 100 %, then 4 m at 200 %
    b = _run("B", "Y", 3600.0, [(0.1, 2000)], area=BALANCED_AREA / 2)
    rows = mass_balance_table(a + b)
    assert [(r["run"], r["level"]) for r in rows] == [("A", 0.1), ("A", 0.2), ("A", None), ("B", 0.1), ("B", None)]
    first, second, whole = rows[:3]
    assert tuple(first["balance"]) == ("areaShoelace", "areaSimpson")   # the measures a one-laser run carries
    assert set(first["balance"]) < set(BALANCE_AREA_FIELDS)             # `areaTopDown` is a three-sensor twin's
    for field in first["balance"]:
        assert first["balance"][field] == pytest.approx(100.0, abs=0.1)
        assert second["balance"][field] == pytest.approx(200.0, abs=0.1)
        assert whole["balance"][field] == pytest.approx(150.0, abs=0.2)   # the same pumped volume on both levels
        assert whole["level_range"][field] == pytest.approx((100.0, 200.0), abs=0.1)
    assert first["belt_m"] == pytest.approx(2.0, abs=0.01) and second["belt_m"] == pytest.approx(4.0, abs=0.01)
    assert first["pumped_l"] == pytest.approx(PUMP_L_MIN * 20.0 / 60.0, rel=0.01)   # 20 s of pump flow
    assert whole["pumped_l"] == pytest.approx(first["pumped_l"] + second["pumped_l"])
    assert rows[3]["balance"]["areaShoelace"] == pytest.approx(50.0, abs=0.1)
    lines = mass_balance_lines(a + b)
    assert sum(line.startswith("Mass balance") for line in lines) == 2 and "areaSimpson" in lines[1]


# --- in the plots -----------------------------------------------------------------------------------------
def test_mass_balance_per_belt_piece_in_the_stepwise_plot() -> None:
    a = _run("A", "X", 0.0, [(0.1, 3000)])                              # 3 m: three pieces, the last not counted
    b = _run("B", "Y", 3600.0, [(0.1, 3000)], area=BALANCED_AREA / 2)
    plot = FeaturePlcPlot(a + b, kind="stepwise", features=("massBalance",), channels=("rollerbandSpeed",),
                          initial_feature="massBalance")
    assert plot._run_level_values("massBalance", "rollerbandSpeed", 0)[0][0.1] == pytest.approx([100.0, 100.0])
    assert plot._run_level_values("massBalance", "rollerbandSpeed", 1)[0][0.1] == pytest.approx([50.0, 50.0])
    assert any(line.get_ydata()[0] == 100.0 for line in plot.ax.lines if len(set(line.get_ydata())) == 1)
    plot._on_layout("panels")   # the reference line at 100 % is drawn in each panel, without error
    plot._on_layout("overlay")
    plt.close("all")


def test_mass_balance_total_is_one_value_per_run_and_level_as_in_the_table() -> None:
    # A: 2 m at 0.1 m/s with a fifth of the belt as gaps, then 4 m unbroken at 0.2 m/s; B: 2 m at half the area
    a = _run("A", "X", 0.0, [(0.1, 2000), (0.2, 2000)], gap_every=100)
    for p in a[2000:]:
        p.isSegment, p.areaShoelace, p.areaSimpson = True, BALANCED_AREA, BALANCED_AREA
    b = _run("B", "X", 3600.0, [(0.1, 2000)], area=BALANCED_AREA / 2)
    plot = FeaturePlcPlot(a + b, kind="stepwise", features=("massBalanceTotal", "massBalance"),
                          channels=("rollerbandSpeed",), initial_feature="massBalanceTotal")
    table = {(r["run"], r["level"]): r["balance"]["areaShoelace"] for r in mass_balance_table(a + b)}
    plot._compare = "run"
    per_level, counts = plot._run_level_values("massBalanceTotal", "rollerbandSpeed", 0)   # run A
    assert counts == {0.1: 1, 0.2: 1}                                                     # one value per level
    assert per_level[0.1] == pytest.approx([table[("A", 0.1)]]) and per_level[0.1][0] == pytest.approx(80.0, abs=0.5)
    assert per_level[0.2] == pytest.approx([table[("A", 0.2)]]) and per_level[0.2][0] == pytest.approx(200.0, abs=0.5)
    plot._compare = "material"   # both runs are material X: one value per run at 0.1 m/s
    per_level, counts = plot._run_level_values("massBalanceTotal", "rollerbandSpeed", 0)
    assert sorted(per_level[0.1]) == pytest.approx([50.0, 80.0], abs=0.5) and counts[0.1] == 2
    assert plot._level_counts("massBalanceTotal", np.array([0.1, 0.2]), 0)[1:] == ("runs", False)
    for layout in ("panels", "overlay"):   # drawn without error; the per-piece balance next to it too
        plot._on_layout(layout)
    plot._on_show("massBalance")
    plt.close("all")


def test_a_level_needs_half_a_metre_of_belt_for_its_total() -> None:
    run = _run("A", "X", 0.0, [(0.1, 2000), (0.2, 600)])   # 6 s at 0.2 m/s = 1.2 m: counts
    short = _run("A", "X", 0.0, [(0.1, 2000), (0.05, 600)])  # 6 s at 0.05 m/s = 0.3 m: too little belt
    for profiles, levels in ((run, [0.1, 0.2]), (short, [0.1])):
        plot = FeaturePlcPlot(profiles, kind="stepwise", features=("massBalanceTotal",),
                              channels=("rollerbandSpeed",), initial_feature="massBalanceTotal")
        assert sorted(plot._run_level_values("massBalanceTotal", "rollerbandSpeed")[0]) == levels
        plt.close("all")


def test_the_cumulative_plot_adds_up_to_the_volumes_of_the_printing_profiles() -> None:
    a = _run("A", "X", 0.0, [(0.1, 2000), (0.2, 2000)], gap_every=100)
    b = _run("B", "Y", 3600.0, [(0.1, 2000)])
    fig = plot_mass_balance(a + b, show=False)
    balance = fig._mass_balance
    assert [curve["label"] for curve in balance._curves] == ["A", "B"] and balance._run_radio is not None
    first = balance._curves[0]
    printing = printing_mask(a)
    assert first["pumped"][-1] == pytest.approx(np.sum(pumped_volumes(a)[printing]) * 1e3)      # litres
    assert first["measured"][-1] == pytest.approx(np.sum(deposited_volumes(a)[printing]) * 1e3)
    assert [speed for _, speed in first["steps"]] == [0.1, 0.2]   # where the belt speed changes
    assert first["time"][-1] == pytest.approx(40.0 / 60.0, abs=0.01)   # minutes
    balance._on_run("B")
    plt.close("all")
    assert plot_mass_balance(a, time_unit="s", show=False)._mass_balance._run_radio is None  # one run: no radio
    plt.close("all")


def test_an_area_measure_no_profile_carries_gets_no_column() -> None:
    run = _run("A", "X", 0.0, [(0.1, 2000)])
    head = mass_balance_lines(run)[1]                           # a one-laser run: the two top-down measures
    assert "areaShoelace" in head and "areaSimpson" in head and "areaTopDown" not in head
    for p in run:                                               # a three-sensor twin: merged area + the top-down one
        p.areaTopDown, p.areaSimpson = (p.areaShoelace / 0.93 if p.isSegment else np.nan), np.nan
    lines = mass_balance_lines(run)
    assert "areaTopDown" in lines[1] and "areaSimpson" not in lines[1]
    assert "areaShoelace 100.0 - 100.0 %; areaTopDown 107.5 - 107.5 %" in lines[-2]


# --- the plot over time: the balance in %, all runs compared, three sensors against one ------------------------
def _twin(run: list[profileData], share: float = 0.9) -> list[profileData]:
    """Make `run` a three-sensor twin: its area becomes the merged one (`share` of the one-laser area), and the
    one-laser area of every profile is kept beside it."""
    for p in run:
        p.areaTopDown = p.areaShoelace
        p.areaShoelace = p.areaShoelace * share if p.isSegment else np.nan
        p.areaSimpson = np.nan
    return run


def _data_lines(axes: plt.Axes) -> list:
    """The curves of an axes, without its straight reference lines (100 %, speed changes)."""
    return [line for line in axes.lines if len(line.get_xdata()) > 2]


def test_the_lower_panel_is_the_running_balance_in_percent() -> None:
    run = _run("A", "X", 0.0, [(0.1, 2000), (0.2, 2000)])     # 100 % at 0.1 m/s, then 200 % at 0.2 m/s
    balance = plot_mass_balance(run, show=False)._mass_balance
    assert balance._view == 0 and balance.balance_ax.get_visible() and not balance.level_ax.get_visible()
    (line,) = _data_lines(balance.balance_ax)
    curve = balance._curves[0]
    running = line.get_ydata()
    assert running[1:] == pytest.approx(100.0 * curve["measured"][1:] / curve["pumped"][1:])
    assert np.isnan(running[0])                               # nothing pumped yet at the first profile
    assert running[1500] == pytest.approx(100.0, abs=0.1) and running[-1] == pytest.approx(150.0, abs=0.2)
    assert "%" in balance.balance_ax.get_ylabel()
    low, high = balance.balance_ax.get_ylim()
    assert low < 100.0 and high > 150.0                       # everything it reaches, and the line at 100 %
    assert any(set(ref.get_ydata()) == {100.0} for ref in balance.balance_ax.lines)
    assert [text.get_text() for text in balance.ax.get_legend().get_texts()] == ["pumped", "measured (areaShoelace)"]
    plt.close("all")


def test_the_range_of_the_running_balance_leaves_out_the_first_seconds() -> None:
    run = _run("A", "X", 0.0, [(0.1, 4000)])
    for p in run[:50]:                                        # the first 0.5 s: five times the cross-section
        p.areaShoelace = 5.0 * BALANCED_AREA
    balance = plot_mass_balance(run, time_unit="s", show=False)._mass_balance
    (line,) = _data_lines(balance.balance_ax)
    assert np.nanmax(line.get_ydata()) == pytest.approx(500.0, abs=1.0)
    # 5 s after the first deposition the balance so far is (0.5 s x 5 + 4.5 s) / 5 s = 140 %: the range starts there
    assert 140.0 < balance.balance_ax.get_ylim()[1] < 150.0
    plt.close("all")


def test_several_runs_open_with_all_runs_compared() -> None:
    a = _run("A", "X", 0.0, [(0.1, 2000), (0.2, 2000)], gap_every=100)
    b = _run("B", "Y", 3600.0, [(0.1, 2000)], area=BALANCED_AREA / 2)
    balance = plot_mass_balance(a + b, show=False)._mass_balance
    assert balance._view is None and [t.get_text() for t in balance._run_radio.labels] == [ALL_RUNS, "A", "B"]
    assert balance.level_ax.get_visible() and not balance.balance_ax.get_visible()
    table = {(r["run"], r["level"]): r["balance"]["areaShoelace"] for r in mass_balance_table(a + b)}
    over_time, per_level = _data_lines(balance.ax), balance.level_ax.lines[:2]
    assert len(over_time) == 2                                # one running balance per run
    assert over_time[1].get_ydata()[-1] == pytest.approx(50.0, abs=0.1)
    assert list(per_level[0].get_xdata()) == [0.1, 0.2]       # run A: the numbers of the table, against the speed
    assert list(per_level[0].get_ydata()) == pytest.approx([table[("A", 0.1)], table[("A", 0.2)]])
    assert list(per_level[1].get_ydata()) == pytest.approx([table[("B", 0.1)]])
    assert [line.get_linestyle() for line in over_time] == ["-", "-"]             # no twin: nothing is dashed
    assert [t.get_text() for t in balance._run_legend.get_texts()] == ["A", "B"]  # which colour is which run
    assert over_time[0].get_color() != over_time[1].get_color()
    balance._run_radio.set_active(1)                          # run A alone: volumes on top, its balance below
    assert balance._view == 0 and balance.balance_ax.get_visible() and not balance.level_ax.get_visible()
    assert balance._run_legend is None and "cumulative volume" in balance.ax.get_ylabel()
    balance._run_radio.set_active(0)                          # ... and back
    assert balance._view is None and balance._run_legend is not None and len(_data_lines(balance.ax)) == 2
    plt.close("all")


def test_a_twin_is_drawn_with_both_setups_so_its_one_laser_run_need_not_be_loaded() -> None:
    stretches = [(0.1, 2000), (0.2, 2000)]
    twin = _twin(_run("A_3L", "X, 3 lasers", 0.0, stretches, gap_every=100))
    one = _run("A", "X", 0.0, stretches, gap_every=100)       # the same capture, one laser
    balance = plot_mass_balance(twin + one, show=False)._mass_balance
    of_twin, of_one = balance._curves
    assert tuple(of_twin["volumes"]) == ("areaShoelace", ONE_LASER_AREA_FIELD) and tuple(of_one["volumes"]) == ("areaShoelace",)
    assert of_twin["volumes"][ONE_LASER_AREA_FIELD] == pytest.approx(of_one["measured"])   # exactly the one-laser run
    assert of_twin["measured"] == pytest.approx(0.9 * of_one["measured"])
    assert of_twin["level_balance"][ONE_LASER_AREA_FIELD] == pytest.approx(of_one["level_balance"]["areaShoelace"])
    # all runs: the line style says the setup (solid = three sensors, dashed = one laser), the colour the run
    lines = _data_lines(balance.ax)
    assert [line.get_linestyle() for line in lines] == ["-", "--", "--"]
    assert lines[0].get_color() == lines[1].get_color() != lines[2].get_color()
    assert [line.get_linestyle() for line in balance.level_ax.lines[:3]] == ["-", "--", "--"]
    assert [t.get_text() for t in balance._run_legend.get_texts()] == ["A_3L", "A", "three sensors", "one laser"]
    balance._run_radio.set_active(1)                          # the twin alone: both measures, named in the legend
    assert [text.get_text() for text in balance.ax.get_legend().get_texts()] == [
        "pumped", "measured, three sensors (areaShoelace)", f"measured, one laser ({ONE_LASER_AREA_FIELD})"]
    assert [line.get_linestyle() for line in _data_lines(balance.balance_ax)] == ["-", "--"]
    balance._run_radio.set_active(2)                          # the one-laser run alone: as without a twin
    assert [line.get_linestyle() for line in _data_lines(balance.balance_ax)] == ["-"]
    plt.close("all")
    # the one-laser area as the measure itself: no second measure beside it
    alone = plot_mass_balance(_twin(_run("A_3L", "X", 0.0, stretches)), area_field=ONE_LASER_AREA_FIELD,
                              show=False)._mass_balance
    assert tuple(alone._curves[0]["volumes"]) == (ONE_LASER_AREA_FIELD,)
    plt.close("all")
