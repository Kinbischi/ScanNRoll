"""Comparing runs in the 2D plots: forming the groups (by material / by run) and the grouped numbers.

Synthetic profiles only — no data folder, sensor or display needed (matplotlib draws off-screen).
"""
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pytest  # noqa: E402

from compareGroups import COMPARE_BY, compare_groups, group_index, run_count  # noqa: E402
from featurePlcTrends import FeaturePlcPlot, _min_for_box  # noqa: E402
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
    0.1 m/s (2 m of belt = two pieces); a different number of gaps (breaks) per run, all in the first metre —
    the piece that ends at a run's last filament is not counted."""
    a = _run("A", "X", 0.0, [True] * 800 + [False] * 200 + [True] * 1000)                              # 1 gap
    b = _run("B", "Y", 3600.0, [True] * 300 + [False] * 100 + [True] * 300 + [False] * 100 + [True] * 1200)  # 2 gaps
    c = _run("C", "X", 7200.0, ([True] * 200 + [False] * 100) * 3 + [True] * 1100)                     # 3 gaps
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


def _piece_values(plot: FeaturePlcPlot, feature: str, group: "int | None" = None) -> list[float]:
    """The values of the belt pieces at 0.1 m/s that `feature` is drawn from (`group`: of that compare group)."""
    return plot._run_level_values(feature, "rollerbandSpeed", group)[0].get(0.1, [])


def test_a_material_holds_the_belt_pieces_of_its_runs() -> None:
    plot = _break_plot(_three_runs())
    assert list(plot._groups) == ["material", "run"]
    plot._compare = "run"   # one counted piece of 1 m per run, with 1 / 2 / 3 breaks
    assert [_piece_values(plot, "breakDensity", g) for g in range(3)] == [pytest.approx([n], rel=0.01)
                                                                         for n in (1.0, 2.0, 3.0)]
    plot._compare = "material"
    assert sorted(_piece_values(plot, "breakDensity", 0)) == pytest.approx([1.0, 3.0], rel=0.01)  # X = runs A + C
    assert _piece_values(plot, "breakDensity", 1) == pytest.approx([2.0], rel=0.01)
    assert plot._run_level_central("breakDensity", "rollerbandSpeed", 0)[1] == pytest.approx([2.0], rel=0.01)
    for mode in ("run", "material"):  # the radio callbacks redraw without error, in both layouts
        plot._on_compare(mode)
        plot._on_layout("panels")
        plot._on_layout("overlay")
    plt.close("all")


def test_the_piece_ending_at_a_runs_last_filament_is_not_counted() -> None:
    # 30 s at 0.1 m/s = 3 m = three pieces, with a break at 0.5 m and one at 2.5 m (in the last piece)
    segment = [True] * 500 + [False] * 100 + [True] * 1900 + [False] * 100 + [True] * 400
    plot = _break_plot(_run("A", "X", 0.0, segment))
    assert len(plot._belt_pieces("rollerbandSpeed")) == 3 and len(plot._break_pieces("rollerbandSpeed")) == 2
    assert _piece_values(plot, "breakDensity") == pytest.approx([1.0, 0.0], abs=0.01)   # the last piece is none
    plt.close("all")
    both = _break_plot(_run("A", "X", 0.0, segment) + _run("B", "Y", 3600.0, segment))
    assert len(both._belt_pieces("rollerbandSpeed")) == 6 and len(both._break_pieces("rollerbandSpeed")) == 4
    plt.close("all")                                                     # every run loses its own last piece


def test_a_level_with_one_belt_piece_is_drawn_but_segments_need_four() -> None:
    assert _min_for_box("breakDensity") == _min_for_box("filamentShare") == 1
    assert _min_for_box("segmentLength") == _min_for_box("defectLength") == 4
    plot = _break_plot(_run("A", "X", 0.0, [True] * 800 + [False] * 200 + [True] * 1000))  # one counted piece
    positions, central, low, high = plot._run_level_central("breakDensity", "rollerbandSpeed")
    assert positions == [0.1] and central == low == high == pytest.approx([1.0], rel=0.01)
    plot._on_shape("violin")   # a single value cannot be a violin: drawn as a box, without error
    plt.close("all")


def test_filament_share_per_run_and_per_material() -> None:
    # the first metre of each run is the one counted piece: 0.2 m of gap in A and B, 0.3 m in C
    plot = FeaturePlcPlot(_three_runs(), kind="stepwise", features=("filamentShare",), channels=("rollerbandSpeed",),
                          initial_feature="filamentShare")
    plot._compare = "run"
    assert [_piece_values(plot, "filamentShare", g) for g in range(3)] == [pytest.approx([share], abs=0.2)
                                                                          for share in (80.0, 80.0, 70.0)]
    plot._compare = "material"
    assert sorted(_piece_values(plot, "filamentShare", 0)) == pytest.approx([70.0, 80.0], abs=0.2)  # X = A + C
    assert plot._run_level_central("filamentShare", "rollerbandSpeed", 0)[1] == pytest.approx([75.0], abs=0.2)
    for mode in ("run", "material"):  # drawn without error in both layouts
        plot._on_compare(mode)
        plot._on_layout("panels")
        plot._on_layout("overlay")
    plt.close("all")


def test_one_run_offers_no_comparison() -> None:
    plot = _break_plot(_run("A", "X", 0.0, [True] * 800 + [False] * 200 + [True] * 1000))
    assert list(plot._groups) == ["material"] and len(plot._groups["material"]) == 1
    assert plot._compare_radio is None
    plt.close("all")
