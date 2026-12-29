"""Tests for analysis/coast_event_length.py."""

import coast_event_length as cel
import numpy as np

HG = {"window_hr": 60, "max_window_hr": 240, "ramp_hr": 6.0}
END = {"after_protection_hr": 24, "min_after_peak_hr": 48, "max_after_peak_hr": 240}


def test_slow_surge_ends_past_the_minimum_and_short_surge_gets_it():
    fig, (slow, short) = cel.draw(HG, END)
    cel.plt.close(fig)
    assert slow[1] > END["min_after_peak_hr"]
    assert short == (60.0, 48.0)


def test_run_length_is_ramp_plus_window_plus_travel_and_starts_calm():
    ds = cel.synthetic_surge(cel.SLOW_SURGE_HR, HG)
    hours, level, peak_hr, end_hr = cel.run_boundary(ds, 75.0, 100.0)
    assert np.isclose(end_hr, 6.0 + 75.0 + 100.0 + cel.SURGE_TRAVEL_HR)
    assert np.isclose(level[0], 0.0)
    assert np.isclose(hours[np.argmax(level)], peak_hr)
