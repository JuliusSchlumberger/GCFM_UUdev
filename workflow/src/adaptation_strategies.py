"""Expand adaptation strategy families into per-scale strategies (00_common.smk).

adaptation_strategies.yml holds strategy families written at scale 1; each
family expands into one strategy per entry of `scales` (0.4 -> <family>_04,
0.9 -> <family>_09, 1.0 -> <family>_1). A param is multiplied by the scale only
when measures.yml flags it `scale: true`. A param value is one of:

- number: same scale-1 value for every event type
- {coastal: .., river: .., compound: ..}: scale-1 value per scenario `event`
- one of DERIVED_PARAMS: scale-1 value read from the scenario's own baseline
  run at run time (forcing/map files don't exist yet at DAG-build time),
  resolved by src.adaptation_scaling
- current_protection: today's baseline weir crest, never scaled
- {fixed: x}: x, never scaled

A levee with elevation current_protection may give `raise_by` [m]: today's crest
plus that amount (src.adaptation_scaling).

A family may give `classes:` instead of `measures:`: {<class>: {<measure>:
{<param>: value}}}, one strategy <family>_<class> per entry (e.g. low, known,
innov), not expanded over `scales`. Class values are absolute, never scaled
(scale None): a number is used as written, still checked against measures.yml
min/max, and a DERIVED_PARAMS keyword resolves to the derived value itself
(scale 1). Besides its measures, a class entry may give `design_slr_m`: the
strategy is sized on the evaluated scenario's flood event at that SLR (e.g.
coast_100_03SLR for every coast_100_*SLR run) instead of the scenario's own
design scenario. A class family may give `feasibility_limits_m3s` ({class:
upper limit}): the post rule then assigns the basin the first class whose
limit its mean river discharge is below (feasibility_class), else infeasible.

Any family may restrict the adaptation methods its strategies run with:
`methods: [post]` (default: METHODS, both); 00_common.smk refuses a selected
strategy x method outside that list.

A measure's file params (FILE_PARAMS: `locations`, water_retention's `inlet`)
are paths under adaptation_data_root, in which `{basin_id}` stands for the
basin, or `auto/<name>`: the basin's <name>.geojson written by rule
build_adaptation_lines.
"""

import os
import re
from dataclasses import dataclass
from pathlib import Path

from src.io import require_keys

STRATEGY_EVENTS = ("coastal", "river", "compound")
METHODS = ("pre", "post")
DERIVED_PARAMS = {
    "max_coastal_water_level",
    "max_river_water_level",
    "max_discharge",
    "mean_discharge",
}
UNSCALED_DERIVED_PARAMS = {"current_protection"}
# Keys of a class entry that are options of the strategy, not measures.
CLASS_OPTIONS = ("design_slr_m",)
INFEASIBLE = "infeasible"


def feasibility_class(mean_discharge_m3s: float, limits: dict) -> str:
    """Return the first class of `limits` ({class: upper limit [m3/s]}) above the discharge.

    In the order given; INFEASIBLE if the discharge reaches every limit.
    """
    for cls, limit in limits.items():
        if mean_discharge_m3s < float(limit):
            return cls
    return INFEASIBLE


def same_design_at_every_slr(strategy_def: dict) -> bool:
    """Return whether a strategy's design does not depend on the scenario's sea level.

    True for levees and pumps given as numbers, today's crest (+ raise_by) or a river
    discharge, which an event's SLR levels share. The pre method, which sizes on the
    scenario it runs, may then run SLR levels that have a design_scenario.
    """
    return all(
        m in ("coastal_levee", "river_levee", "pumps") and "water_level" not in str(p)
        for m, p in strategy_def["measures"].items()
    )


FILE_PARAMS = ("locations", "inlet")
AUTO_LOCATIONS_PREFIX = "auto/"
BASIN_PLACEHOLDER = "{basin_id}"
# Files rule build_adaptation_lines writes per basin as <name>.geojson.
ADAPTATION_LINE_NAMES = (
    "coastal_protection_weir_PC",  # protect_closed: coast + mouth closure(s)
    "coastal_protection_weir_PO",  # grey_protect_open coastal_levee: coast only
    "river_protection_weir_PO",  # grey_protect_open river_levee: river + estuary banks
    "pump_river_mouth",  # pumps: lines perpendicular across each closure, inland -> sea
)


# Checks that the name of the strategy is one of 4 line names
def auto_line_name(location: str) -> str | None:
    """Return <name> of an `auto/<name>` locations value, else None."""
    if not location.startswith(AUTO_LOCATIONS_PREFIX):
        return None
    name = location[len(AUTO_LOCATIONS_PREFIX) :]
    if name not in ADAPTATION_LINE_NAMES:
        raise ValueError(
            f"locations {location!r}: unknown adaptation line {name!r} "
            f"(rule build_adaptation_lines writes {list(ADAPTATION_LINE_NAMES)})"
        )
    return name


# Gives the file path for a locations value.
def location_path(
    location: str, adaptation_data_root: str, lines_dir: str, basin_id: str
) -> str:
    """Return the file of a locations value: lines_dir for auto/, else adaptation_data_root."""
    name = auto_line_name(location)
    if name is not None:
        return f"{lines_dir}/{name}.geojson"
    return str(
        Path(adaptation_data_root) / location.replace(BASIN_PLACEHOLDER, str(basin_id))
    )


def resolve_locations(strategy_def: dict, lines_dir: str | Path, basin_id: str) -> dict:
    """Return strategy_def with its file params (FILE_PARAMS) resolved for one basin.

    `auto/<name>` becomes an absolute path into lines_dir: the adapt scripts join
    file params onto adaptation_data_root, and an absolute path survives that join
    unchanged. Other values keep their adaptation_data_root-relative form with
    `{basin_id}` filled in.
    """
    lines_dir = Path(os.path.abspath(lines_dir)).as_posix()

    def _resolve(param, value):
        if param not in FILE_PARAMS or not isinstance(value, str):
            return value
        name = auto_line_name(value)
        if name is not None:
            return f"{lines_dir}/{name}.geojson"
        return value.replace(BASIN_PLACEHOLDER, str(basin_id))

    return {
        **strategy_def,
        "measures": {
            m: {p: _resolve(p, v) for p, v in params.items()}
            for m, params in strategy_def["measures"].items()
        },
    }


# Changes the scale to a tag in the file name
def scale_tag(scale: float) -> str:
    """Return the strategy-name suffix of a scale: 0.4 -> '04', 1.0 -> '1'."""
    return f"{scale:g}".replace(".", "")


# Holds the results
@dataclass(frozen=True)
class StrategyExpansion:
    """Expanded strategies plus the definitions needed to resolve them per scenario."""

    families: dict
    defs: dict
    measures: dict
    scenario_defs: dict
    scalable_params: frozenset
    scenarios_file: str

    def strategy_def_for(self, strategy: str, scenario: str) -> dict:
        """Return {"measures": {...}} for one strategy in one scenario.

        Per-event values follow the scenario's `event`; scale-flagged params are
        multiplied by the strategy scale; run-time-derived params stay as
        {"from_forcing": ...} markers for src.adaptation_scaling. A class
        strategy also gets "class", and "feasibility_limits_m3s" if its family
        gives them.
        """
        event = self.scenario_defs[scenario].get("event")
        if event is not None and event not in STRATEGY_EVENTS:
            raise ValueError(
                f"scenario {scenario!r}: event must be one of {STRATEGY_EVENTS}, got {event!r}"
            )
        out = {
            "measures": self._resolve_measures(
                strategy, event, f"{strategy}/{scenario}"
            )
        }
        sdef = self.defs[strategy]
        if sdef["scale"] is None:
            out["class"] = sdef["class"]
            if sdef.get("feasibility_limits_m3s"):
                out["feasibility_limits_m3s"] = dict(sdef["feasibility_limits_m3s"])
        return out

    def _resolve_measures(self, strategy, event, where):
        sdef = self.defs[strategy]
        return {
            m: {
                p: self._resolve_param(
                    m, p, v, sdef["scale"], event, f"{where} {m}.{p}"
                )
                for p, v in params.items()
            }
            for m, params in sdef["measures"].items()
        }

    def _resolve_param(self, measure, param, value, scale, event, where):
        if isinstance(value, dict) and set(value) <= set(STRATEGY_EVENTS) and value:
            if set(value) != set(STRATEGY_EVENTS):
                raise ValueError(
                    f"{where}: per-event map must set all of {STRATEGY_EVENTS}, got {sorted(value)}"
                )
            if event is None:
                raise ValueError(
                    f"{where}: value depends on the event type, but the scenario has no "
                    f"`event:` in {self.scenarios_file}"
                )
            value = value[event]

        scalable = (measure, param) in self.scalable_params
        if isinstance(value, str) and value in UNSCALED_DERIVED_PARAMS:
            return {"from_forcing": value}
        if isinstance(value, str) and value in DERIVED_PARAMS:
            if not scalable:
                raise ValueError(
                    f"{where}: {value!r} only allowed on a param flagged `scale: true` in measures.yml"
                )
            return {"from_forcing": value, "scale": 1.0 if scale is None else scale}

        if isinstance(value, dict) and set(value) == {"fixed"}:
            value, scalable = value["fixed"], False
        elif isinstance(value, dict):
            raise ValueError(f"{where}: unrecognised value {value!r}")
        elif isinstance(value, str) and scalable:
            raise ValueError(
                f"{where}: unknown keyword {value!r} (expected a number, "
                f"{sorted(DERIVED_PARAMS | UNSCALED_DERIVED_PARAMS)} or {{fixed: x}})"
            )

        if not scalable:
            return value

        # scale None: a class strategy, whose values are absolute
        value = float(value) if scale is None else float(value) * scale
        spec = self.measures[measure]["params"][param]
        lo, hi = spec.get("min"), spec.get("max")
        if (lo is not None and value < lo) or (hi is not None and value > hi):
            raise ValueError(
                f"{where}: {param}={value:g} outside [{lo}, {hi}] from measures.yml"
            )
        return value


# Checks that the file name is all good and that the required keys are there. Collects which pairs are
# scalable, then resolves every strategy for all three flood event types once
def expand_strategies(
    strategies_raw: dict,
    measures_raw: dict,
    scenario_defs: dict,
    strategies_file: str,
    measures_file: str,
    scenarios_file: str,
) -> StrategyExpansion:
    """Expand and validate every strategy family against measures and event types.

    The *_file arguments only label error messages. Every strategy x event type
    is resolved once here, so a typo or an out-of-range value fails at
    DAG-build time instead of in a single job mid-run.
    """
    require_keys(measures_raw, ("adaptation_measures",), measures_file)
    measures = measures_raw["adaptation_measures"]

    require_keys(strategies_raw, ("scales",), strategies_file)
    scales = strategies_raw["scales"]
    for m, mdef in measures.items():
        require_keys(mdef, ("params",), f"{measures_file}: adaptation_measures.{m}")
    scalable_params = frozenset(
        (m, p)
        for m, mdef in measures.items()
        for p, spec in mdef["params"].items()
        if isinstance(spec, dict) and spec.get("scale")
    )

    families = {k: v for k, v in strategies_raw.items() if k != "scales"}
    if not families:
        raise ValueError(f"{strategies_file} defines no strategies (besides 'scales')")

    def _check_measures(where, mdefs):
        for m, mparams in mdefs.items():
            if m not in measures:
                raise ValueError(
                    f"strategy {where!r}: measure {m!r} not defined in {measures_file}"
                )
            for p in FILE_PARAMS:
                if isinstance((mparams or {}).get(p), str):
                    auto_line_name(mparams[p])

    def _add(name, entry):
        if not re.fullmatch(r"[A-Za-z0-9_-]+", name):
            raise ValueError(
                f"strategy name {name!r} invalid (use letters/digits/_/- only)"
            )
        if name in defs:
            raise ValueError(
                f"strategy name {name!r} generated twice -- check family names/scales/classes"
            )
        defs[name] = entry

    defs = {}
    for fam, fdef in families.items():
        fdef = fdef or {}
        methods = tuple(fdef.get("methods", METHODS))
        if not methods or not set(methods) <= set(METHODS):
            raise ValueError(
                f"{strategies_file}: {fam}.methods must be a non-empty subset of {list(METHODS)}, "
                f"got {list(methods)}"
            )
        if "classes" in fdef:
            if "measures" in fdef:
                raise ValueError(
                    f"{strategies_file}: {fam} gives both `measures` and `classes`; use one"
                )
            if not isinstance(fdef["classes"], dict) or not fdef["classes"]:
                raise ValueError(f"{strategies_file}: {fam}.classes is empty")
            limits = fdef.get("feasibility_limits_m3s")
            if limits is not None and (
                not isinstance(limits, dict)
                or not limits
                or not all(isinstance(v, (int, float)) for v in limits.values())
                or list(limits.values()) != sorted(limits.values())
            ):
                raise ValueError(
                    f"{strategies_file}: {fam}.feasibility_limits_m3s must map classes to "
                    f"increasing discharges, got {limits!r}"
                )
            for cls, centry in fdef["classes"].items():
                centry = dict(centry) if isinstance(centry, dict) else {}
                options = {k: centry.pop(k) for k in CLASS_OPTIONS if k in centry}
                if not centry:
                    raise ValueError(
                        f"{strategies_file}: {fam}.classes.{cls} needs a measures mapping"
                    )
                design_slr_m = options.get("design_slr_m")
                if design_slr_m is not None and (
                    not isinstance(design_slr_m, (int, float)) or design_slr_m < 0
                ):
                    raise ValueError(
                        f"{strategies_file}: {fam}.classes.{cls}.design_slr_m must be a "
                        f"number >= 0, got {design_slr_m!r}"
                    )
                _check_measures(f"{fam}_{cls}", centry)
                _add(
                    f"{fam}_{cls}",
                    {
                        "family": fam,
                        "scale": None,
                        "class": cls,
                        "methods": methods,
                        "design_slr_m": design_slr_m,
                        "feasibility_limits_m3s": limits,
                        "measures": centry,
                    },
                )
            continue
        require_keys(fdef, ("measures",), f"{strategies_file}: {fam}")
        _check_measures(fam, fdef["measures"])
        for s in scales:
            # `measures` stays the raw family definition: strategy_measure_input_paths
            # and water_retention_excess_volume_input only read measure names and
            # `locations` strings, which never vary per scale or event.
            _add(
                f"{fam}_{scale_tag(s)}",
                {
                    "family": fam,
                    "scale": float(s),
                    "methods": methods,
                    "measures": fdef["measures"],
                },
            )

    expansion = StrategyExpansion(
        families=families,
        defs=defs,
        measures=measures,
        scenario_defs=scenario_defs,
        scalable_params=scalable_params,
        scenarios_file=scenarios_file,
    )
    for strategy in defs:
        for event in STRATEGY_EVENTS:
            expansion._resolve_measures(strategy, event, f"{strategy}[{event}]")
    return expansion
