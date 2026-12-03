"""Tests for analysis/coast_event_length.py."""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "analysis"))
import coast_event_length as cel  # noqa: E402

HG = {"window_hr": 60, "max_window_hr": 240, "protection_fraction": 0.5, "ramp_hr": 6.0}


def test_slow_surge_exceeds_the_minimum_window_and_short_surge_gets_it():
    fig, (slow, short) = cel.draw(HG)
    cel.plt.close(fig)
    assert min(slow) > HG["window_hr"]
    assert short == (60.0, 60.0)


def test_run_length_is_ramp_plus_window_plus_travel_and_starts_calm():
    ds = cel.synthetic_surge(cel.SLOW_SURGE_HR, HG)
    hours, level, peak_hr, end_hr = cel.run_boundary(ds, 75.0, 100.0)
    assert np.isclose(end_hr, 6.0 + 75.0 + 100.0 + cel.SURGE_TRAVEL_HR)
    assert np.isclose(level[0], 0.0)
    assert np.isclose(hours[np.argmax(level)], peak_hr)
