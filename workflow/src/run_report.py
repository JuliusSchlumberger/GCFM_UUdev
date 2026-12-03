"""Collect the end-of-run checks of one basin into a table and a terminal report (rule run_report)."""

from __future__ import annotations

import re
from collections import Counter
from collections.abc import Iterable
from pathlib import Path

import pandas as pd
from src.log import WARNING_MARK

COLUMNS = ["stage", "check", "scope", "value", "limit", "unit", "status", "note"]
STATUS_ORDER = {"FAIL": 0, "NEAR": 1, "PASS": 2, "INFO": 3}
_VERBOSE_WARNING = re.compile(r"^\S+ \S+ WARNING\s+(.*)$")


def status_below_max(value: float, limit: float, near_fraction: float) -> str:
    """Return FAIL above limit, NEAR from near_fraction x limit, else PASS."""
    if value > limit:
        return "FAIL"
    return "NEAR" if value >= near_fraction * limit else "PASS"


def status_above_min(value: float, limit: float, near_fraction: float) -> str:
    """Return FAIL below limit, NEAR up to limit / near_fraction, else PASS."""
    if not value >= limit:  # NaN and -inf fail
        return "FAIL"
    return "NEAR" if value <= limit / near_fraction else "PASS"


def _row(stage, check, scope, value, limit, unit, status, note="") -> dict:
    return dict(zip(COLUMNS, [stage, check, scope, value, limit, unit, status, note]))


def bifurcation_rows(
    split_csv: Path,
    max_share_error: float,
    accepted: Iterable[str],
    near_fraction: float,
) -> list[dict]:
    """Return the worst |SFINCS share - routed share| per bifurcation of calibration round 1."""
    if not split_csv.exists():
        return [
            _row(
                "calibration",
                "bifurcation split",
                "-",
                None,
                max_share_error,
                "",
                "INFO",
                "no bifurcation on the seeds' paths",
            )
        ]
    split = pd.read_csv(split_csv, dtype={"parent_reach": str, "arm_reach": str})
    accepted = {str(a) for a in accepted}
    rows = []
    for parent, arms in split.groupby("parent_reach", sort=True):
        err = float(arms["abs_error"].max())
        status = status_below_max(err, max_share_error, near_fraction)
        note = ", ".join(
            f"{a} {s:.2f}/{r:.2f}"
            for a, s, r in zip(
                arms["arm_reach"], arms["share_sfincs"], arms["share_routed"]
            )
        )
        if parent in accepted:
            status, note = "INFO", "accepted; " + note
        rows.append(
            _row(
                "calibration",
                "bifurcation split",
                f"reach {parent}",
                err,
                max_share_error,
                "share",
                status,
                "SFINCS/routed " + note,
            )
        )
    return rows


def calibration_steady_rows(steady_csv: Path, near_fraction: float) -> list[dict]:
    """Return the round-1 steady test: largest rise of a centreline cell's mean level at the run end."""
    if not steady_csv.exists():
        return [
            _row(
                "calibration",
                "round 1 steady",
                "-",
                None,
                None,
                "",
                "INFO",
                f"{steady_csv.name} not written",
            )
        ]
    s = pd.read_csv(steady_csv).iloc[0]
    return [
        _row(
            "calibration",
            "round 1 steady",
            "river centreline",
            float(s["max_rise_m"]),
            float(s["tol_m"]),
            "m",
            status_below_max(float(s["max_rise_m"]), float(s["tol_m"]), near_fraction),
            f"{int(s['cells_rising'])}/{int(s['cells'])} cells rising; settled after "
            f"{s['t_steady_max_hr']:.0f} h of a {s['run_hr']:.0f} h run",
        )
    ]


def spinup_rows(
    stability_csv: Path,
    slr_tag: str,
    swing_max_m: float,
    steady_tol_m: float,
    max_days: float,
    near_fraction: float,
) -> list[dict]:
    """Return the spin-up's swing, steady test and length against their limits."""
    s = pd.read_csv(stability_csv).iloc[0]
    scope = f"spin-up slr {slr_tag}"
    swing = float(s["max_swing_m"])
    change = float(s["max_level_change_m"])
    hours = float(s["spinup_hr"])
    return [
        _row(
            "spin-up",
            "level swing",
            scope,
            swing,
            swing_max_m,
            "m",
            status_below_max(swing, swing_max_m, near_fraction),
            f"alpha {s['alpha']:g}; worst at x {s['x']:.0f}, y {s['y']:.0f}",
        ),
        _row(
            "spin-up",
            "steady",
            scope,
            change,
            steady_tol_m,
            "m",
            status_below_max(change, steady_tol_m, near_fraction),
            f"{int(s['cells_changing'])} cells changing",
        ),
        _row(
            "spin-up",
            "length",
            scope,
            hours,
            24.0 * max_days,
            "h",
            status_below_max(hours, 24.0 * max_days, near_fraction),
            f"{int(s['chunks'])} chunk(s)",
        ),
    ]


def event_rows(
    stability_csv: Path, scenario: str, swing_max_m: float, near_fraction: float
) -> list[dict]:
    """Return an event run's largest hourly level swing on the river network."""
    s = pd.read_csv(stability_csv).iloc[0]
    swing = float(s["max_swing_m"])
    return [
        _row(
            "event",
            "level swing",
            scenario,
            swing,
            swing_max_m,
            "m",
            status_below_max(swing, swing_max_m, near_fraction),
            f"alpha {s['alpha']:g}; worst at x {s['x']:.0f}, y {s['y']:.0f}",
        )
    ]


def forcing_rows(problems: list[str], scope: str) -> list[dict]:
    """Return one row per run: the lines of src.sfincs_run.check_forcing_smoothness."""
    return [
        _row(
            "forcing",
            "smoothness",
            scope,
            len(problems),
            0,
            "issues",
            "FAIL" if problems else "PASS",
            "; ".join(problems),
        )
    ]


def flood_rows(
    metrics: dict[str, pd.Series],
    targets: list[str],
    counterparts: dict[str, tuple[str, str]],
    scenario_defs: dict[str, dict],
) -> list[dict]:
    """Return the flood metrics per target scenario and their consistency across scenarios.

    Consistency, on flood volume: a compound target floods at least as much as
    its river-only and coastal-only counterparts (from metrics, targets or
    not); among the targets, more SLR with the same drivers floods at least as
    much.
    """
    rows = []
    for name in sorted(targets):
        m = metrics[name]
        rows.append(
            _row(
                "metrics",
                "flood extent",
                name,
                float(m["flood_extent_pct"]),
                None,
                "% land",
                "INFO",
                f"{m['flooded_area_km2']:.1f} km2, {m['volume_km3']:.3f} km3, mean depth "
                f"{m['mean_depth_m']:.2f} m, max {m['max_depth_m']:.2f} m, urban "
                f"{m['urban_exposed_km2']:.2f} km2",
            )
        )
    for name, pair in sorted(counterparts.items()):
        present = [p for p in pair if p in metrics and p != name]
        if name not in metrics or not present:
            continue
        v = float(metrics[name]["volume_km3"])
        ref = max(float(metrics[p]["volume_km3"]) for p in present)
        rows.append(
            _row(
                "metrics",
                "compound >= single driver",
                name,
                v,
                ref,
                "km3",
                "PASS" if v >= ref else "FAIL",
                ", ".join(
                    f"{p} {float(metrics[p]['volume_km3']):.3f}" for p in present
                ),
            )
        )
    groups: dict[tuple, list[tuple[float, str]]] = {}
    for name in targets:
        d = scenario_defs[name]
        key = (str(d.get("surge_rp_yr")), str(d.get("river_rp_yr")))
        groups.setdefault(key, []).append((float(d.get("slr_m", 0.0)), name))
    for members in groups.values():
        members.sort()
        for (_, lo), (_, hi) in zip(members, members[1:]):
            v_lo, v_hi = (
                float(metrics[lo]["volume_km3"]),
                float(metrics[hi]["volume_km3"]),
            )
            rows.append(
                _row(
                    "metrics",
                    "more SLR >= less SLR",
                    hi,
                    v_hi,
                    v_lo,
                    "km3",
                    "PASS" if v_hi >= v_lo else "FAIL",
                    f"vs {lo}",
                )
            )
    return rows


def upstream_rows(
    table: pd.DataFrame, margin_km: float, near_fraction: float
) -> list[dict]:
    """Return per forcing point and case the margin beyond the sea's influence."""
    rows = []
    for r in table.itertuples():
        scope = f"{r.case} {r.scenario}" if isinstance(r.scenario, str) else r.case
        status = (
            "FAIL"
            if not r.passes
            else status_above_min(r.margin_km, margin_km, near_fraction)
        )
        reach = (
            f"sea reaches {r.x_inf_km:.1f} km"
            if r.x_inf_km != float("inf")
            else "sea reaches past the forcing point"
        )
        rows.append(
            _row(
                "boundary",
                "upstream distance",
                scope,
                float(r.margin_km),
                margin_km,
                "km",
                status,
                f"reach {r.reach_id}: forcing point {r.x_f_km:.1f} km from the mouth, {reach}, "
                f"rise there {r.rise_at_forcing_m:.2f} m (mouth {r.rise_mouth_m:.2f} m); {r.deciding}",
            )
        )
    return rows


def log_warnings(
    log_paths: Iterable[Path], ignore: Iterable[str], logs_root: Path
) -> pd.DataFrame:
    """Return the distinct warning lines of the logs, with their count, ignore regexes dropped."""
    patterns = [re.compile(p) for p in ignore]
    counts: Counter = Counter()
    for path in sorted(Path(p) for p in log_paths):
        for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
            if line.startswith(WARNING_MARK):
                message = line[len(WARNING_MARK) :]
            else:
                match = _VERBOSE_WARNING.match(line)
                if match is None:
                    continue
                message = match.group(1)
            if not any(p.search(message) for p in patterns):
                counts[(path.relative_to(logs_root).as_posix(), message.strip())] += 1
    return pd.DataFrame(
        [(log, msg, n) for (log, msg), n in sorted(counts.items())],
        columns=["log", "message", "count"],
    )


def check_table(rows: list[dict]) -> pd.DataFrame:
    """Return the rows as a table, worst status first, in stage order within a status."""
    table = pd.DataFrame(rows, columns=COLUMNS)
    order = table["status"].map(STATUS_ORDER)
    return (
        table.assign(_o=order)
        .sort_values("_o", kind="stable")
        .drop(columns="_o")
        .reset_index(drop=True)
    )


def _fmt(value, unit: str) -> str:
    if value is None or (isinstance(value, float) and pd.isna(value)):
        return "-"
    if isinstance(value, float):
        text = f"{value:.3g}" if abs(value) < 1000 else f"{value:.0f}"
    else:
        text = str(value)
    return f"{text} {unit}".strip()


def format_report(
    basin_id: str, table: pd.DataFrame, warnings: pd.DataFrame, width: int = 110
) -> str:
    """Return the report as plain ASCII text: one line per check, its note indented below."""
    counts = table["status"].value_counts()
    summary = "  ".join(f"{s} {int(counts.get(s, 0))}" for s in STATUS_ORDER)
    lines = [
        "=" * width,
        f"RUN REPORT  basin {basin_id}   {summary}",
        "-" * width,
        f"{'status':6}  {'stage':11}  {'check':25}  {'scope':30}  {'value':>12}  {'limit':>10}",
    ]
    for r in table.itertuples():
        limit = "-" if r.limit is None or pd.isna(r.limit) else _fmt(float(r.limit), "")
        lines.append(
            f"{r.status:6}  {r.stage:11}  {r.check:25}  {str(r.scope):30}  "
            f"{_fmt(r.value, r.unit):>12}  {limit:>10}"
        )
        if r.note:
            lines.append(f"{'':8}{r.note}")
    lines.append("-" * width)
    if warnings.empty:
        lines.append("Log warnings: none")
    else:
        lines.append(f"Log warnings ({len(warnings)} distinct):")
        for w in warnings.itertuples():
            lines.append(f"  {w.log} (x{w.count}): {w.message[:300]}")
    lines.append("=" * width)
    return "\n".join(lines)
