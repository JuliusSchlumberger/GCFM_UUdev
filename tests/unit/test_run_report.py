import logging

import pandas as pd
from src.log import WARNING_MARK, setup_logging
from src.run_report import (
    _row,
    bifurcation_rows,
    calibration_steady_rows,
    check_table,
    flood_rows,
    format_report,
    gvf_pass_rows,
    log_warnings,
    status_above_min,
    status_below_max,
    upstream_rows,
)


def test_status_below_max_flags_near_from_fraction_of_limit():
    assert status_below_max(0.03, 0.05, 0.8) == "PASS"
    assert status_below_max(0.048, 0.05, 0.8) == "NEAR"
    assert status_below_max(0.06, 0.05, 0.8) == "FAIL"


def test_status_above_min_fails_below_limit_and_on_minus_inf():
    assert status_above_min(10.0, 5.0, 0.8) == "PASS"
    assert status_above_min(6.0, 5.0, 0.8) == "NEAR"
    assert status_above_min(4.4, 5.0, 0.8) == "FAIL"
    assert status_above_min(float("-inf"), 5.0, 0.8) == "FAIL"


def test_bifurcation_rows_report_worst_arm_as_info(tmp_path):
    path = tmp_path / "bifurcation_split.csv"
    pd.DataFrame(
        {
            "parent_reach": ["1", "1", "2", "2"],
            "arm_reach": ["11", "12", "21", "22"],
            "share_sfincs": [0.18, 0.82, 0.30, 0.70],
            "share_routed": [0.16, 0.84, 0.50, 0.50],
            "abs_error": [0.02, 0.02, 0.20, 0.20],
        }
    ).to_csv(path, index=False)
    rows = {r["scope"]: r for r in bifurcation_rows(path)}
    assert {r["status"] for r in rows.values()} == {"INFO"}
    assert rows["reach 2"]["value"] == 0.20


def test_bifurcation_rows_flag_a_split_whose_arms_miss_the_parent(tmp_path):
    path = tmp_path / "bifurcation_split.csv"
    pd.DataFrame(
        {
            "parent_reach": ["1", "1"],
            "arm_reach": ["11", "12"],
            "share_sfincs": [0.6, 0.4],
            "share_routed": [0.5, 0.5],
            "abs_error": [0.1, 0.1],
            "mass_error": [0.55, 0.55],
            "reliable": [False, False],
        }
    ).to_csv(path, index=False)
    (row,) = bifurcation_rows(path)
    assert "+55.0%" in row["note"] and "unreliable" in row["note"]


def test_bifurcation_rows_without_table_report_info(tmp_path):
    rows = bifurcation_rows(tmp_path / "missing.csv")
    assert [r["status"] for r in rows] == ["INFO"]


def test_flood_rows_fail_when_compound_floods_less_than_a_single_driver():
    metrics = {
        name: pd.Series(
            {
                "flood_extent_pct": 1.0,
                "flooded_area_km2": 1.0,
                "volume_km3": v,
                "mean_depth_m": 1.0,
                "max_depth_m": 2.0,
                "urban_exposed_km2": 0.0,
            }
        )
        for name, v in {
            "compound": 0.1,
            "river": 0.2,
            "coast": 0.05,
            "compound_slr": 0.15,
        }.items()
    }
    defs = {
        "compound": {"surge_rp_yr": 100, "river_rp_yr": 100, "slr_m": 0.0},
        "compound_slr": {"surge_rp_yr": 100, "river_rp_yr": 100, "slr_m": 0.3},
    }
    rows = flood_rows(
        metrics, ["compound", "compound_slr"], {"compound": ("river", "coast")}, defs
    )
    by_check = {(r["check"], r["scope"]): r["status"] for r in rows}
    assert by_check[("compound >= single driver", "compound")] == "FAIL"
    assert by_check[("more SLR >= less SLR", "compound_slr")] == "PASS"
    assert sum(r["check"] == "flood extent" for r in rows) == 2


def test_upstream_rows_give_one_row_per_forcing_point_with_its_worst_case():
    case = {"reach_id": "7", "x_f_km": 158.0, "rise_mouth_m": 3.6}
    table = pd.DataFrame(
        [
            case
            | {
                "case": "gvf_extreme",
                "scenario": float("nan"),
                "rise_at_forcing_m": 1.56,
                "threshold_m": 0.25,
                "x_inf_km": float("inf"),
                "margin_km": float("-inf"),
                "passes": False,
            },
            case
            | {
                "case": "sfincs_event",
                "scenario": "coast_100_0SLR",
                "rise_at_forcing_m": 0.12,
                "threshold_m": 0.18,
                "x_inf_km": 138.5,
                "margin_km": 19.5,
                "passes": True,
            },
        ]
    )
    (row,) = upstream_rows(table, 5.0, 0.8)
    assert row["status"] == "FAIL"
    assert row["scope"] == "reach 7 (158 km)"
    assert (row["value"], row["limit"]) == (1.56, 0.25)
    gvf, sfincs = row["note"].split("\n")
    assert gvf.startswith("FAIL") and "reaches the forcing point" in gvf
    assert sfincs.startswith("PASS") and "19.5 km below the forcing point" in sfincs
    assert " inf " not in row["note"] and "-inf" not in row["note"]


def test_report_indents_every_line_of_a_note():
    table = check_table([_row("boundary", "x", "s", 1.0, 2.0, "m", "PASS", "a\nb")])
    text = format_report("1", table, pd.DataFrame(columns=["log", "message", "count"]))
    assert "\n        a\n        b\n" in text


def test_setup_logging_marks_only_warnings(tmp_path):
    path = tmp_path / "rule.log"
    root = logging.getLogger()
    saved_handlers, saved_level = root.handlers[:], root.level
    try:
        log = setup_logging(str(path))
        log.info("plain")
        log.warning("watch out")
        for handler in root.handlers:
            handler.close()
    finally:
        root.handlers[:] = saved_handlers
        root.setLevel(saved_level)
    lines = path.read_text(encoding="utf-8").splitlines()
    assert lines == ["plain", WARNING_MARK + "watch out"]


def test_log_warnings_dedupes_and_drops_ignored(tmp_path):
    root = tmp_path / "logs" / "1"
    root.mkdir(parents=True)
    (root / "a.log").write_text(
        f"info line\n{WARNING_MARK}reach 5 has no depth\n{WARNING_MARK}reach 5 has no depth\n"
        "2026-12-01 12:54:10,273 WARNING  CPLE_NotSupported in COG\n"
        "2026-12-01 12:54:10,273 WARNING  Active mask differs\n",
        encoding="utf-8",
    )
    table = log_warnings([root / "a.log"], ["CPLE_"], root)
    assert table.to_dict("records") == [
        {"log": "a.log", "message": "Active mask differs", "count": 1},
        {"log": "a.log", "message": "reach 5 has no depth", "count": 2},
    ]


def test_format_report_lists_failures_first():
    rows = [
        {
            "stage": "event",
            "check": "level swing",
            "scope": "s",
            "value": 0.01,
            "limit": 1.0,
            "unit": "m",
            "status": "PASS",
            "note": "",
        },
        {
            "stage": "boundary",
            "check": "upstream distance",
            "scope": "s",
            "value": 4.4,
            "limit": 5.0,
            "unit": "km",
            "status": "FAIL",
            "note": "reach 7",
        },
    ]
    text = format_report(
        "1", check_table(rows), pd.DataFrame(columns=["log", "message", "count"])
    )
    body = [line for line in text.splitlines() if line.startswith(("FAIL", "PASS"))]
    assert body[0].startswith("FAIL")
    assert "FAIL 1  NEAR 0  PASS 1  INFO 0" in text
    text.encode("ascii")


def test_calibration_steady_row_fails_on_remaining_rise(tmp_path):
    csv = tmp_path / "steady_check.csv"
    pd.DataFrame(
        {
            "tol_m": [0.05],
            "remaining_rise_max_m": [0.2],
            "cells_rising": [3],
            "cells": [10],
            "t_steady_max_hr": [140.0],
            "run_hr": [150.0],
        }
    ).to_csv(csv, index=False)
    (row,) = calibration_steady_rows(csv, near_fraction=0.8)
    assert row["status"] == "FAIL" and row["value"] == 0.2


def test_gvf_pass_rows_report_count_and_last_change(tmp_path):
    path = tmp_path / "gvf_passes.csv"
    pd.DataFrame(
        {
            "pass": [1, 2, 3],
            "max_level_change_m": [float("nan"), 0.2, 0.002],
            "max_arm_level_difference_m": [0.5, 0.1, 0.05],
        }
    ).to_csv(path, index=False)
    (row,) = gvf_pass_rows(path)
    assert row["value"] == 3 and row["status"] == "INFO"
    assert "0.0020 m" in row["note"]
