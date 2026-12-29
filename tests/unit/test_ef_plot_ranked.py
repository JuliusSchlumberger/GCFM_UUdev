"""Smoke tests for the ranking in analysis/EF_plot_ranked.py."""

import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "analysis"))

import EF_plot_ranked as ranked  # noqa: E402


def _table(values):
    return pd.DataFrame(
        [
            dict(strategy=s, family="f", slr_m=slr, reduction_pct=v)
            for s, row in values.items()
            for slr, v in zip((0.1, 1.0), row)
        ]
    )


def test_rank_by_mean_or_one_slr():
    d = _table({"a": (100, 0), "b": (60, 60), "c": (100, 10)})
    assert list(ranked.rank_strategies(d, "mean").index) == ["a", "c", "b"]
    # tie at 0.1 m between a and c: the higher mean goes last
    assert list(ranked.rank_strategies(d, 0.1).index) == ["b", "a", "c"]


def test_mean_covers_only_levels_every_strategy_has():
    d = _table({"a": (100, 0), "b": (60, 60)})
    t = ranked.rank_strategies(d.iloc[:-1], "mean")  # b has no 1.0 m
    assert ranked.common_levels(t) == [0.1]
    assert t["mean"].to_dict() == {"b": 60, "a": 100}
    assert t.loc["a", 1.0] == 0  # kept for the plot


def test_rank_refuses_missing_levels_and_unknown_key():
    d = _table({"a": (100, 0), "b": (60, 60)})
    with pytest.raises(ValueError, match="not every strategy"):
        ranked.rank_strategies(d.iloc[:-1], 1.0)
    with pytest.raises(ValueError, match="no SLR level"):
        ranked.rank_strategies(d.iloc[[0, 3]], "mean")
    with pytest.raises(ValueError, match="RANK_BY"):
        ranked.rank_strategies(d, 0.7)
