"""Tests for the exposed areas in analysis/EF_plot_families.py."""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "analysis"))

import EF_plot_families as families  # noqa: E402

DEPTH = [0.2, 0.8, 1.5, 3.0]  # m, cells of 1 km2


@pytest.mark.parametrize(
    "change, expected",
    [
        ({}, [4, 2]),
        ({"lowered": 1.0}, [2, 1]),  # 0.5 and 2.0 m left
        ({"moved_km2": 1}, [3, 1]),  # the 3.0 m cell goes first
        ({"moved_km2": 3}, [1, 0]),
    ],
)
def test_exposed_areas(monkeypatch, change, expected):
    monkeypatch.setattr(families, "DEPTH_LIMITS", [0.05, 1.0])
    assert families.exposed_areas(DEPTH, 1.0, **change) == expected


def test_protect_steps_do_not_overlap():
    x = list(families.protect_positions().values())
    assert x == sorted(set(x))
