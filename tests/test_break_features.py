"""The piece features of the stepwise plot (`featurePlcTrends`): where the breaks are, and the ~1 m belt pieces
the breaks and the filament share are measured in. Synthetic arrays only — no data folder, sensor or display
needed."""
import numpy as np

from featurePlcTrends import BeltArrays, _break_starts, _cut_pieces


def test_a_break_needs_filament_on_both_sides_within_one_run() -> None:
    seg = np.array([False, True, False, False, True, True, False, True, False])
    capture = np.array([0, 0, 0, 0, 0, 0, 0, 1, 1])
    # index 0: the print starts; 2-3: a break; 6: filament follows only in the next run; 8: the print stops
    assert np.flatnonzero(_break_starts(seg, capture)).tolist() == [2]


def test_a_stretch_is_cut_into_equal_pieces_of_about_one_metre() -> None:
    dist_m = np.full(2600, 0.001)                     # 2.6 m of belt, 1 mm per profile
    breaks = np.zeros(2600, dtype=bool)
    breaks[[100, 300, 500, 2000]] = True              # 3 breaks in the first third, 1 in the last
    speed = np.full(2600, 0.1)                        # m/s at the deposition
    filament = np.ones(2600, dtype=bool)
    filament[100:300] = False                         # 0.2 m of gap in the first piece, none elsewhere
    deposited = np.where(filament, 2e-7, 0.0)         # m^3 of filament per profile (200 mm^2 x 1 mm)
    pumped = np.full(2600, 2e-7)                      # m^3 pumped while each profile was laid: the same
    pieces = _cut_pieces(np.arange(2600), BeltArrays(dist_m, breaks, speed, filament, deposited, pumped))
    assert len(pieces) == 3                           # round(2.6) pieces of 0.867 m, nothing left over
    metres = np.array([idx.size * 0.001 for idx, _ in pieces])
    assert np.isclose(metres.sum(), 2.6) and np.all(np.abs(metres - 2.6 / 3) <= 0.001)  # equal within a profile
    density = [values["breakDensity"] for _, values in pieces]
    assert np.allclose(density, np.array([3, 0, 1]) / metres)
    first = pieces[0][1]
    assert np.isclose(first["breakFrequency"], first["breakDensity"] * 0.1)   # breaks / s = breaks / m * m/s
    share = [values["filamentShare"] for _, values in pieces]                 # % of each piece covered by filament
    assert np.allclose(share, [100.0 * (1 - 0.2 / metres[0]), 100.0, 100.0])
    balance = [values["massBalance"] for _, values in pieces]                 # deposited / pumped volume, %
    assert np.allclose(balance, share)                # same volume per filament profile as pumped per profile


def test_a_stretch_under_half_a_piece_gives_none() -> None:
    dist_m = np.full(400, 0.001)
    none, flat = np.zeros(400, dtype=bool), np.zeros(400)
    assert _cut_pieces(np.arange(400), BeltArrays(dist_m, none, np.full(400, 0.1), ~none, flat, flat)) == []
