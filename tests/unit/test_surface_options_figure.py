"""Tests for the profile figure of analysis/surface_options.py."""

import sys

import numpy as np
import pandas as pd
import surface_options


def test_profile_figure_redraws_from_saved_data_and_clips_bank_outliers(
    tmp_path, monkeypatch
):
    monkeypatch.setattr(
        surface_options,
        "analysis_path",
        lambda _b, _s, q: tmp_path / f"90_surface_options_{q}",
    )
    km = np.linspace(60.0, 0.0, 30)
    table = pd.DataFrame(
        {
            "reach_id": np.repeat([1, 2], 15),
            "dist_to_sea_km": km,
            "bank_top_m": km / 6 + 0.5,
        }
    )
    table.loc[3, "bank_top_m"] = 70.0  # outlier above the surfaces and beds
    for s, _ in surface_options.PROFILE_OPTIONS:
        table[f"{s}_surface_m"] = km / 6
        table[f"{s}_bed_m"] = km / 6 - 5
    table.to_csv(surface_options.profile_data_path("0"), index=False)

    monkeypatch.setattr(sys, "argv", ["surface_options.py", "0", "--redraw"])
    assert surface_options.main() == 0

    out = tmp_path / "90_surface_options_profile.png"
    assert out.exists() and out.with_suffix(".pdf").exists()
    caption = out.with_suffix(".txt").read_text(encoding="utf-8")
    assert "1 bank-top point(s) above the axis" in caption


def test_profile_panels_keep_their_height_without_bank_outliers(tmp_path, monkeypatch):
    import matplotlib.pyplot as plt

    monkeypatch.setattr(
        surface_options,
        "analysis_path",
        lambda _b, _s, q: tmp_path / f"90_surface_options_{q}",
    )
    km = np.linspace(60.0, 0.0, 30)
    table = pd.DataFrame(
        {
            "reach_id": np.repeat([1, 2], 15),
            "dist_to_sea_km": km,
            "bank_top_m": km / 6 + 0.5,
        }
    )
    for s, _ in surface_options.PROFILE_OPTIONS:
        table[f"{s}_surface_m"] = km / 6
        table[f"{s}_bed_m"] = km / 6 - 5
    heights = []
    monkeypatch.setattr(
        plt,
        "close",
        lambda fig: heights.extend(ax.get_position().height for ax in fig.axes),
    )
    surface_options.plot_profile("0", table)
    assert min(heights) > 0.3


def test_profile_reaches_share_their_junction_node():
    from types import SimpleNamespace

    # Reach "a" (nodes 0-2) ends at junction node 2, where reach "b" (nodes 2-4) starts.
    net = SimpleNamespace(
        reach_ids=["a", "b"], reach_nodes={"a": [0, 1, 2], "b": [2, 3, 4]}
    )
    level = np.array([5.0, 4.0, 3.0, 2.0, 1.0])
    prof = SimpleNamespace(
        net=net,
        main_path=np.ones(5, bool),
        dist_to_sea_m=level * 1e3,
        level_m=level,
        bed_m=level - 2,
    )
    profiles = {o: prof for o in surface_options.PROFILE_OPTIONS}
    table = surface_options.profile_table(profiles, level + 1)
    for r in ("a", "b"):
        assert 3.0 in table.loc[table["reach_id"] == r, "dist_to_sea_km"].to_numpy()
