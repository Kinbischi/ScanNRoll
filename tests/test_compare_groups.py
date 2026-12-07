"""Comparing runs in the 2D plots: forming the groups (by material / by run) and the grouped numbers.

Synthetic profiles only — no data folder, sensor or display needed (matplotlib draws off-screen).
"""
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pytest  # noqa: E402

from compareGroups import COMPARE_BY, compare_groups, group_index, run_count  # noqa: E402
from featurePlcTrends import FeaturePlcPlot  # noqa: E402
from profilePointsClass import profileData  # noqa: E402

RATE_HZ = 100.0


def _run(key: "str | None", material: "str | None", start_s: float, segment: list[bool],
         speed: float = 0.1) -> list[profileData]:
    """One capture at a constant belt speed, scanned at RATE_HZ, tagged with its run key and material."""
    profiles = []
    for i, is_segment in enumerate(segment):
        p = profileData(f"profile_{i:06d}", np.zeros(1), np.zeros(1))
        p.rollerbandSpeed = p.rollerbandSpeedAtScan = speed      # a sensor right at the nozzle: scan = deposition
        p.sensorTime = p.arrivalTime = p.depositionTime = start_s + i / RATE_HZ
        p.isSegment, p.experiment, p.material = bool(is_segment), key, material
        profiles.append(p)
    return profiles


def _three_runs() -> list[profileData]:
    """Material X printed twice (runs A, C), material Y once (run B) — in the order A, B, C. 20 s each at
    0.1 m/s; a different number of gaps (breaks) per run."""
    a = _run("A", "X", 0.0, [True] * 800 + [False] * 200 + [True] * 1000)                              # 1 gap
    b = _run("B", "Y", 3600.0, [True] * 500 + [False] * 100 + [True] * 500 + [False] * 100 + [True] * 800)  # 2 gaps
    c = _run("C", "X", 7200.0, ([True] * 400 + [False] * 100) * 3 + [True] * 500)                      # 3 gaps
    return a + b + c


def test_groups_by_material_pool_the_runs_of_a_mix() -> None:
    profiles = _three_runs()
    by_material, by_run = compare_groups(profiles, "material"), compare_groups(profiles, "run")
    assert [g.label for g in by_material] == ["X", "Y"] and [g.label for g in by_run] == ["A", "B", "C"]
    assert [int(g.mask.sum()) for g in by_material] == [4000, 2000]
    assert [int(g.mask.sum()) for g in by_run] == [2000, 2000, 2000]
    assert np.array_equal(by_material[0].mask, by_run[0].mask | by_run[2].mask)   # X = runs A + C
    for groups in (by_material, by_run):                                          # everyone in exactly one group
        assert np.array_equal(np.sum([g.mask for g in groups], axis=0), np.ones(len(profiles)))
    assert group_index(by_run).tolist() == [0] * 2000 + [1] * 2000 + [2] * 2000
    assert run_count(profiles) == 3


def test_a_group_has_the_same_colour_family_in_both_modes() -> None:
    profiles = _three_runs()
    by_material, by_run = compare_groups(profiles, "material"), compare_groups(profiles, "run")
    assert by_material[0].colour != by_material[1].colour
    assert by_run[0].colour == by_material[0].colour      # a material's first run carries its base colour
    assert by_run[1].colour == by_material[1].colour
    lighter = by_run[2].colour                            # its further runs are lighter shades of it
    assert lighter != by_run[0].colour and all(c >= base for c, base in zip(lighter, by_run[0].colour))


def test_an_untagged_list_is_one_group() -> None:
    profiles = _run(None, None, 0.0, [True] * 50)
    assert run_count(profiles) == 1
    for mode in COMPARE_BY:
        (group,) = compare_groups(profiles, mode)
        assert group.label == "" and group.mask.all()
    with pytest.raises(ValueError):
        compare_groups(profiles, "speed")


def _break_plot(profiles: list[profileData]) -> FeaturePlcPlot:
    """The stepwise plot of breakDensity vs the belt speed, drawn off-screen."""
    return FeaturePlcPlot(profiles, kind="stepwise", features=("breakDensity",), channels=("rollerbandSpeed",),
                          initial_feature="breakDensity")


def test_pooled_breaks_per_run_add_up_to_those_per_material() -> None:
    plot = _break_plot(_three_runs())
    assert list(plot._groups) == ["material", "run"]
    pooled = {}
    for mode, groups in (("run", 3), ("material", 2)):
        plot._compare = mode
        pooled[mode] = [plot._break_pooled("breakDensity", "rollerbandSpeed", g)[0.1] for g in range(groups)]
    assert [n for _, n in pooled["run"]] == [1, 2, 3]
    assert [n for _, n in pooled["material"]] == [1 + 3, 2]          # X = runs A + C
    # every run has the same print length, so material X's pooled density is the mean of A's and C's
    assert pooled["material"][0][0] == pytest.approx((pooled["run"][0][0] + pooled["run"][2][0]) / 2)
    for mode in ("run", "material"):  # the radio callbacks redraw without error, in both layouts
        plot._on_compare(mode)
        plot._on_layout("panels")
        plot._on_layout("overlay")
    plt.close("all")


def test_one_run_offers_no_comparison() -> None:
    plot = _break_plot(_run("A", "X", 0.0, [True] * 800 + [False] * 200 + [True] * 1000))
    assert list(plot._groups) == ["material"] and len(plot._groups["material"]) == 1
    assert plot._compare_radio is None
    plt.close("all")
