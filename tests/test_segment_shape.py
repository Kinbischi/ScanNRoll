"""Segment phasing (`segmentShape`): the smoothing window in mm, where the body starts, and the phase codes.
Synthetic signals only — no data folder, sensor or display needed.

Each segment below is sampled every 0.5 mm of belt: s = 0, 0.5, ... mm. Area / width / height are in arbitrary
units (only their shape relative to the body level matters).
"""
import numpy as np
import pytest

from segmentShape import (
    _SECTION_BODY, _SECTION_RUPTURE, _STATUS_ERRATIC_WIDTH, _STATUS_KEPT, _erratic_width, _segment_shape_values,
    _smoothing_window,
)

STEP_MM = 0.5
# the synthetic widths / heights are constant, so their steadiness (a rank correlation) is undefined — expected
pytestmark = pytest.mark.filterwarnings("ignore:An input array is constant")


def _segment(length_mm: float, area, width, height=lambda s: 1.0, cliff_mm: float = 15.0):
    """Signals along one segment: `area` / `width` / `height` as functions of s (mm), with a rupture cliff over
    the last `cliff_mm` (the area falls linearly to 10 % of its plateau)."""
    s = np.arange(0.0, length_mm + STEP_MM / 2, STEP_MM)
    cliff_top = length_mm - cliff_mm
    fall = np.clip((s - cliff_top) / cliff_mm, 0.0, 1.0)
    A = np.array([area(x) for x in s]) * (1.0 - 0.9 * fall)
    W = np.array([width(x) for x in s])
    H = np.array([height(x) for x in s])
    return s, A, W, H


def _body_start(s: np.ndarray, sections: np.ndarray) -> float:
    return float(s[np.flatnonzero(sections == _SECTION_BODY)[0]])


def test_the_smoothing_window_spans_3_mm_of_belt() -> None:
    # May 0.10 m/s (0.45 mm per profile, where the analysis was tuned with 7), Sept 0.16 / 0.22 m/s, May 0.02 m/s
    assert [_smoothing_window(mm) for mm in (0.45, 0.96, 1.32, 0.09)] == [7, 3, 3, 33]
    assert _smoothing_window(float("nan")) == 3  # no spacing known: the minimum


def test_the_body_waits_until_the_width_has_settled() -> None:
    # the area is on its plateau after 5 mm, but the bead is still spreading: 60 % -> 100 % width over 25 mm
    s, A, W, H = _segment(120.0, area=lambda x: min(1.0, 0.3 + 0.7 * x / 5.0),
                          width=lambda x: min(1.0, 0.6 + 0.4 * x / 25.0))
    status, values, sections = _segment_shape_values(s, A, W, H)
    assert status == _STATUS_KEPT
    assert abs(_body_start(s, sections) - 18.75) <= STEP_MM  # where the width enters its ±10 % band (0.9)


def test_a_tall_start_stays_out_of_the_body_even_with_a_settled_width() -> None:
    # May-like start: 50 % taller at the head, decaying to the plateau; the width is steady from the start
    s, A, W, H = _segment(150.0, area=lambda x: 1.0 + 0.5 * np.exp(-x / 8.0), width=lambda x: 1.0)
    status, values, sections = _segment_shape_values(s, A, W, H)
    assert status == _STATUS_KEPT
    head_in_band = 8.0 * np.log(0.5 / 0.15)  # where the area comes within 15 % of its plateau (~9.6 mm)
    assert _body_start(s, sections) >= head_in_band - STEP_MM


def test_erratic_width_catches_excursions_and_holes_but_not_a_normal_segment() -> None:
    s = np.arange(0.0, 100.0 + STEP_MM / 2, STEP_MM)
    # a normal width: ramp 0.3 -> 1 over 10 mm, plateau, then down into the cliff over the last 15 mm
    normal = np.minimum(0.3 + 0.7 * s / 10.0, 1.0) * np.where(s > 85.0, 1.0 - 0.8 * (s - 85.0) / 15.0, 1.0)
    assert not _erratic_width(normal)            # thin at both ends, but no hole between normal stretches
    wide_start = normal.copy()
    wide_start[(s > 2.0) & (s < 10.0)] = 1.8      # the laser spans a second object next to the new strand
    assert _erratic_width(wide_start)
    hole = normal.copy()
    hole[(s > 40.0) & (s < 45.0)] = 0.2           # the bead lost in the middle
    assert _erratic_width(hole)
    assert not _erratic_width(np.full(s.size, np.nan))  # no width at all: nothing to judge


def test_an_erratic_width_sorts_the_whole_segment_out() -> None:
    s, A, W, H = _segment(120.0, area=lambda x: min(1.0, 0.3 + 0.7 * x / 5.0),
                          width=lambda x: 2.0 if 60.0 < x < 66.0 else 1.0)  # a jump in the middle of the body
    status, values, sections = _segment_shape_values(s, A, W, H)
    assert status == _STATUS_ERRATIC_WIDTH and values is None and sections is None


def test_only_body_and_rupture_carry_a_phase_code() -> None:
    s, A, W, H = _segment(120.0, area=lambda x: min(1.0, 0.3 + 0.7 * x / 5.0), width=lambda x: 1.0)
    _, values, sections = _segment_shape_values(s, A, W, H)
    codes = set(np.unique(sections[np.isfinite(sections)]).tolist())
    assert codes == {_SECTION_BODY, _SECTION_RUPTURE}
    assert "segmentHeadOvershoot" not in values
