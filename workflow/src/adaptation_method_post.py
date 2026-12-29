"""Post-processing adaptation measures applied to a max flood depth raster.

Applied AFTER the SFINCS run; no model rerun. Entry point: dispatch_rules().
"""

import logging
import shutil
from pathlib import Path

import geopandas as gpd
import numpy as np
import rasterio
import rioxarray as rxr
from hydromt_sfincs import SfincsModel
from rasterio.features import geometry_mask
from shapely.ops import polygonize, unary_union
from src.adaptation_measures import _is_current_protection, validate_measure_params
from src.adaptation_scaling import _max_river_water_level
from src.grid import cell_area_m2
from src.sfincs_run import parse_sfincs_inp

log = logging.getLogger(__name__)

# Types of flooding attribution classes (used in the attribution mask)
# 1 = river-only
# 2 = coastal-only
# 3 = compound


def _crest_label(elevation) -> str:
    return (
        "current protection" if _is_current_protection(elevation) else f"{elevation}m"
    )


# Advance
def apply_offshore_barrier(
    flood_map_path: str, scenario_root: str, output_dir: str, elevation: float, **kwargs
) -> str:
    """Remove coastal and compound flooding if the barrier tops the max coastal water level.

    elevation >= max coastal water level of the scenario: classes 2 and 3 are
    cleared; otherwise full coastal flood risk remains.
    """

    out_path = Path(output_dir) / "max_flood_depth.tif"
    out_path.parent.mkdir(parents=True, exist_ok=True)

    mod = SfincsModel(root=scenario_root, mode="r")
    water_level_component = mod.get_component("water_level")
    water_level_component.read()
    max_water_level_m = float(water_level_component.data["bzs"].max())

    with rasterio.open(flood_map_path) as src:
        flood, prof = src.read(1), src.profile

    mask_path = Path(scenario_root).parent / "attribution_mask.tif"
    if not mask_path.exists():
        raise FileNotFoundError(f"Attribution mask not found at {mask_path}")

    if elevation >= max_water_level_m:
        with rasterio.open(
            mask_path
        ) as attr_src:  # opens attribution mask which labels each pixel by flood source
            flood = np.where(
                np.isin(attr_src.read(1), [2, 3]), prof["nodata"], flood
            )  # if barrier height exceeds surge, the pixels in 2 are replaced with nodata
        print(
            f"  Barrier sufficient (H={elevation}m >= Surge={max_water_level_m:.2f}m) = all coastal flooding removed"
        )
    else:  # if the barrier is overtopped, we keep all flooding
        print(
            f"  Barrier overtopped (H={elevation}m < Surge={max_water_level_m:.2f}m) = full risk"
        )

    prof.update(dtype="float32")
    with rasterio.open(out_path, "w", **prof) as dst:
        dst.write(flood.astype("float32"), 1)

    return {"method": "flood_map", "out_raster": str(out_path)}


# Grey protect-open
def apply_river_levee(
    flood_map_path: str,
    scenario_root: str,
    output_dir: str,
    elevation: float,
    locations: str,
    strategy_measures: dict = None,
    **kwargs,
) -> dict:
    """Remove river-only flooding (class 1) if the levee tops the max river water level.

    Max river water level: the run's highest zsmax along the levee's own `locations`
    line, the reference max_river_water_level sizes the levee against
    (src.adaptation_scaling), so a levee below scale 1 is overtopped.

    Class 3 (compound) is cleared only if BOTH levees hold, since either source
    alone could cause it: this function owns that joint decision (apply_coastal_levee
    defers class 3 here when a sibling river_levee exists), reading the sibling
    coastal_levee's elevation and coastal water level from strategy_measures.
    With no sibling coastal_levee, class 3 stays at full risk.
    """
    out_path = Path(output_dir) / "max_flood_depth.tif"
    out_path.parent.mkdir(parents=True, exist_ok=True)

    mod = SfincsModel(root=scenario_root, mode="r")

    # Rounded like the resolved elevation (round(scale * level, 4)), so scale 1
    # compares equal.
    inp = parse_sfincs_inp(Path(scenario_root) / "sfincs.inp")
    max_river_water_level_m = round(
        _max_river_water_level(
            Path(locations),
            Path(scenario_root) / "sfincs_map.nc",
            float(inp["dx"]),
            f"EPSG:{int(float(inp['epsg']))}",
            "river_levee (post)",
            log,
        ),
        4,
    )

    river_current = _is_current_protection(elevation)
    river_holds = (not river_current) and elevation >= max_river_water_level_m

    coastal_measure = (strategy_measures or {}).get("coastal_levee")
    if coastal_measure is not None:
        coastal_elevation = coastal_measure["elevation"]
        water_level_component = mod.get_component("water_level")
        water_level_component.read()
        max_coastal_water_level_m = float(water_level_component.data["bzs"].max())
        coastal_holds = (not _is_current_protection(coastal_elevation)) and float(
            coastal_elevation
        ) >= max_coastal_water_level_m
        compound_holds = river_holds and coastal_holds
        print(
            f"  Joint compound check: river {'holds' if river_holds else 'overtopped'} "
            f"(H={_crest_label(elevation)} vs river WL={max_river_water_level_m:.2f}m), coastal "
            f"{'holds' if coastal_holds else 'overtopped'} "
            f"(H={_crest_label(coastal_elevation)} vs surge={max_coastal_water_level_m:.2f}m) "
            f"-> compound flooding {'removed' if compound_holds else 'kept at risk'}"
        )
    else:
        compound_holds = (
            False  # no sibling coastal_levee: compound is never cleared here
        )

    classes_to_clear = [1] + ([3] if compound_holds else [])

    with rasterio.open(flood_map_path) as src:
        flood, prof = src.read(1), src.profile

    mask_path = Path(scenario_root).parent / "attribution_mask.tif"
    if not mask_path.exists():
        raise FileNotFoundError(f"Attribution mask not found at {mask_path}")

    if river_holds:
        with rasterio.open(
            mask_path
        ) as attr_src:  # opens attribution mask which labels each pixel by flood source
            flood = np.where(
                np.isin(attr_src.read(1), classes_to_clear), prof["nodata"], flood
            )
        print(
            f"  Levee sufficient (H={elevation}m >= river water level ={max_river_water_level_m:.2f}m) = all river flooding removed"
        )
    elif river_current:  # today's levee is already in the baseline flood map
        print(
            "  River levee at current protection = no change to the baseline flooding"
        )
    else:  # if the levee is overtopped, we keep all flooding
        print(
            f"  Levee overtopped (H={elevation}m < river water level={max_river_water_level_m:.2f}m) = full risk"
        )

    prof.update(dtype="float32", nodata=prof.get("nodata", np.nan))
    with rasterio.open(out_path, "w", **prof) as dst:
        dst.write(flood.astype("float32"), 1)

    return {"method": "flood_map", "out_raster": str(out_path)}


# NBS protect-open
def apply_nbs_land_reclamation(
    flood_map_path: str,
    scenario_root: str,
    output_dir: str,
    distance: float,
    attenuation_rate: float,
    hmin: float,
    attribution_codes: tuple = (2, 3),
    **kwargs,
) -> dict:
    """Lower coastal and compound flood depths for a vegetated foreshore (managed advance).

    Empirical, no rerun: a uniform water-level reduction dd = (D / 1000) * r is
    subtracted from all cells attributed to coastal and compound flooding (depth
    is water level minus bed, so this equals a uniform lowering of the surface).
    distance D: belt width [m]. attenuation_rate r: water-level (surge)
    attenuation [m per km of belt width], NOT wave attenuation: wetland/saltmarsh
    0.017-0.25 m/km (Wamsley et al. 2010), mangrove 0.05-0.50 m/km (McIvor et al. 2012).
    """
    out_path = Path(output_dir) / "max_flood_depth.tif"
    out_path.parent.mkdir(parents=True, exist_ok=True)

    # Below ~1200 m, van Zelst et al. (2021) report surge levels comparable to
    # bare tidal flats -- a linear r*D extrapolation here is unsupported.
    if distance < 1200:
        print(
            f"  WARNING: belt width {distance:.0f} m is below the 1200 m "
            f"threshold at which surge attenuation is evidenced."
        )

    # Distance [m] -> [km]; r is m per km
    reduction = (distance / 1000) * attenuation_rate
    print(
        f"  Uniform water-level reduction of {reduction:.3f} m "
        f"(D={distance:.0f} m, r={attenuation_rate} m/km)."
    )

    with rasterio.open(flood_map_path) as src:
        flood, prof = src.read(1).astype("float32"), src.profile
        src_nodata = src.nodata

    mask_path = Path(scenario_root).parent / "attribution_mask.tif"
    if not mask_path.exists():
        raise FileNotFoundError(f"Attribution mask not found at {mask_path}")
    with rasterio.open(mask_path) as attr_src:
        attr = attr_src.read(1)

    # NaN-safe valid mask: a plain `flood != nodata` comparison is wrong when
    # nodata is NaN, because NaN != NaN evaluates True -- nodata cells would be
    # treated as valid depths and reduced.
    if src_nodata is None or np.isnan(src_nodata):
        valid = np.isfinite(flood)
    else:
        valid = np.isfinite(flood) & (flood != src_nodata)

    is_coastal_flood = np.isin(attr, attribution_codes) & valid

    # Apply the reduction. Cells left at or below hmin take the same "dry" value
    # the baseline map uses (it keeps only depth > hmin), so the two are
    # directly comparable.
    dry = src_nodata if src_nodata is not None else np.nan
    reduced_depth = flood - reduction
    flood = np.where(
        is_coastal_flood,
        np.where(reduced_depth <= hmin, dry, reduced_depth),
        flood,
    )

    prof.update(dtype="float32")
    with rasterio.open(out_path, "w", **prof) as dst:
        dst.write(flood.astype("float32"), 1)

    return {"method": "flood_map", "out_raster": str(out_path)}


def apply_water_retention(
    flood_map_path: str,
    output_dir: str,
    storage_fraction: float,
    scenario_root: str,
    baseline_excess_volume: float,
    hmin: float,
    **kwargs,
) -> dict:
    """Remove storage_fraction * baseline_excess_volume from river and compound flooding.

    The volume (classes 1, 3) is taken off as a SINGLE uniform depth `tau` [m],
    solved so that sum(min(depth_i, tau)) * cell_area equals the target exactly
    (see _uniform_layer_depth), capped at the volume present; the mean depth
    target_volume / target_area would under-remove when depths are not uniform.
    storage_fraction=1 drains every target cell.

    `baseline_excess_volume` [m3] is a fixed reference from rule attribution_mask
    (compute_excess_volume, classes=(1, 3)), auto-injected by 17c_adapt_post.py and
    shared with src.adaptation_method_pre.apply_water_retention, so storage_fraction
    means the same in both methods. In a chained post-processing pipeline (see
    17c_adapt_post.py) `flood_map_path` may already reflect earlier measures; depths are
    reduced from it as given, but the volume sizing stays pinned to the baseline.
    The realized removed volume is reported next to the nominal target.
    scenario_root: the scenario's sfincs/ root; attribution_mask.tif is in its parent.
    """
    if not (0.0 <= storage_fraction <= 1.0):
        raise ValueError(f"storage_fraction must be in [0, 1], got {storage_fraction}")
    if baseline_excess_volume < 0:
        raise ValueError(
            f"baseline_excess_volume must be >= 0, got {baseline_excess_volume}"
        )

    out_path = Path(output_dir) / "max_flood_depth.tif"
    out_path.parent.mkdir(parents=True, exist_ok=True)

    if baseline_excess_volume == 0:
        # No river/compound flooding (e.g. coastal-only): pass the map through
        # unchanged, as the preprocessing sibling leaves its model unchanged.
        print(
            "  WARNING: baseline_excess_volume is 0 (no river/compound flooding in this "
            "scenario) -- water retention has nothing to store, flood map left unchanged."
        )
        if Path(flood_map_path).resolve() != out_path.resolve():
            shutil.copy2(flood_map_path, out_path)
        return {"method": "flood_map", "out_raster": str(out_path)}

    with rasterio.open(flood_map_path) as src:
        flood, prof = src.read(1), src.profile
        cell_area = cell_area_m2(src.transform)

    mask_path = Path(scenario_root).parent / "attribution_mask.tif"
    if not mask_path.exists():
        raise FileNotFoundError(f"Attribution mask not found at {mask_path}")

    with rasterio.open(mask_path) as attr_src:
        attr = attr_src.read(1)

    target_mask = (
        np.isin(attr, [1, 3]) & (flood > 0) & (flood != prof["nodata"])
    )  # river and compound

    target_volume = storage_fraction * baseline_excess_volume
    depths = flood[target_mask].astype(np.float64)
    target_area = depths.size * cell_area
    current_volume = float(depths.sum() * cell_area)

    # Solved uniform depth, not the naive target_volume/target_area mean, which
    # under-removes whenever depths aren't uniform.
    reduction_depth = _uniform_layer_depth(depths, target_volume, cell_area)
    remaining = np.maximum(depths - reduction_depth, 0.0)

    # Cells left at or below hmin must become NODATA, not their depth or 0.0:
    # downstream metrics (17c_adapt_post.py's inundation-ratio plot,
    # compute_risk_metrics' flooded_area_km2) count "flooded" via
    # da_hmax.notnull(), and the baseline map keeps only depth > hmin.
    # The volumes below stay physical (water in those cells is not removed).
    flood_new = flood.copy()
    flood_new[target_mask] = np.where(remaining <= hmin, prof["nodata"], remaining)
    realized_volume = (
        current_volume - float(remaining.sum() * cell_area) if depths.size else 0.0
    )
    cap_note = (
        " [target_volume exceeds volume present in target cells; capped at full drainage]"
        if realized_volume < target_volume - 1e-6
        else ""
    )

    prof.update(dtype="float32")
    with rasterio.open(out_path, "w", **prof) as dst:
        dst.write(flood_new.astype("float32"), 1)

    print(
        f"  Applied water retention to river+compound flooding: storage_fraction={storage_fraction:.2f}, "
        f"reduction depth={reduction_depth:.4f} m over {target_area / 1e6:.2f} km2 -> "
        f"target={target_volume:.0f} m3, realized={realized_volume:.0f} m3{cap_note} "
        f"(baseline excess volume={baseline_excess_volume:.0f} m3, "
        f"pre-measure volume in this run={current_volume:.0f} m3)."
    )

    return {"method": "flood_map", "out_raster": str(out_path)}


# Protect-closed
def apply_coastal_levee(
    flood_map_path: str,
    scenario_root: str,
    output_dir: str,
    elevation: float,
    strategy_measures: dict = None,
    **kwargs,
) -> str:
    """Remove coastal (and compound) flooding if the levee tops the max coastal water level.

    elevation >= max coastal water level: class 2 is cleared, and class 3 too
    unless a sibling "river_levee" is in strategy_measures (protect_open: coast and
    river are independent open structures, so apply_river_levee decides class 3
    jointly). Without one (protect_closed: the barrier also seals the river mouth)
    class 3 is cleared here. Otherwise full coastal flood risk remains.
    """

    out_path = Path(output_dir) / "max_flood_depth.tif"
    out_path.parent.mkdir(parents=True, exist_ok=True)

    mod = SfincsModel(root=scenario_root, mode="r")
    water_level_component = mod.get_component("water_level")
    water_level_component.read()
    max_water_level_m = float(water_level_component.data["bzs"].max())

    with rasterio.open(flood_map_path) as src:
        flood, prof = src.read(1), src.profile

    mask_path = Path(scenario_root).parent / "attribution_mask.tif"
    if not mask_path.exists():
        raise FileNotFoundError(f"Attribution mask not found at {mask_path}")

    has_sibling_river_levee = (
        bool(strategy_measures) and "river_levee" in strategy_measures
    )
    classes_to_clear = [2] if has_sibling_river_levee else [2, 3]

    if _is_current_protection(
        elevation
    ):  # today's levee is already in the baseline flood map
        print(
            "  Coastal levee at current protection = no change to the baseline flooding"
        )
    elif elevation >= max_water_level_m:
        with rasterio.open(
            mask_path
        ) as attr_src:  # opens attribution mask which labels each pixel by flood source
            flood = np.where(
                np.isin(attr_src.read(1), classes_to_clear), prof["nodata"], flood
            )  # if levee height exceeds surge, the pixels in classes_to_clear are replaced with nodata
        compound_note = (
            " (class 3/compound left for apply_river_levee's own joint check)"
            if has_sibling_river_levee
            else ""
        )
        print(
            f"  Levee sufficient (H={elevation}m >= Surge={max_water_level_m:.2f}m) = all coastal flooding removed"
            f"{compound_note}"
        )
    else:  # if the levee is overtopped, we keep all flooding
        print(
            f"  Levee overtopped (H={elevation}m < Surge={max_water_level_m:.2f}m) = full risk"
        )

    prof.update(dtype="float32")
    with rasterio.open(out_path, "w", **prof) as dst:
        dst.write(flood.astype("float32"), 1)

    return {"method": "flood_map", "out_raster": str(out_path)}


def _uniform_layer_depth(depths: np.ndarray, volume: float, cell_area: float) -> float:
    """Return the layer thickness d whose removal (min(depth, d) per cell) equals `volume`.

    Equivalent to repeatedly splitting the remaining volume evenly over the cells
    that still have water. Walks cells shallowest first: removing depth h_k costs
    (water already taken from shallower cells + h_k x cells at least that deep) x
    cell_area; the first h_k whose cost exceeds `volume` bounds d. If `volume`
    exceeds all water present, d is the deepest depth (all cells -> 0).
    """
    h = np.sort(depths)
    n = len(h)
    if n == 0 or volume <= 0:
        return 0.0
    shallower = np.concatenate(
        [[0.0], np.cumsum(h)[:-1]]
    )  # water in the cells shallower than h_k
    cost = cell_area * (shallower + (n - np.arange(n)) * h)  # volume removed if d = h_k
    k = int(np.searchsorted(cost, volume))
    if k >= n:
        return float(h[-1])
    return float((volume / cell_area - shallower[k]) / (n - k))


def _unpumped_river_volume_m3(scenario_root: str, discharge: float) -> float:
    """Return the river volume [m3] pumps of total capacity `discharge` cannot discharge.

    Integral of max(Q_river(t) - discharge, 0) dt over tstart..tstop of the
    scenario's sfincs.inp, with Q_river summed over all discharge points
    (`discharge` is the total over all pump lines). 0 without discharge forcing
    or when the pumps match its peak.
    """
    import pandas as pd

    root = Path(scenario_root)
    dis_path = root / "sfincs.dis"
    if not dis_path.exists():
        return 0.0
    inp = {
        line.split("=")[0].strip(): line.split("=", 1)[1].strip()
        for line in open(root / "sfincs.inp")
        if "=" in line
    }
    fmt = "%Y%m%d %H%M%S"
    tref = pd.to_datetime(inp["tref"], format=fmt)
    t0 = (pd.to_datetime(inp["tstart"], format=fmt) - tref).total_seconds()
    t1 = (pd.to_datetime(inp["tstop"], format=fmt) - tref).total_seconds()

    dis = np.atleast_2d(np.loadtxt(dis_path))
    t, q = dis[:, 0], dis[:, 1:].sum(axis=1)
    # 1-min grid over the event run, linear between the forcing steps (as
    # SFINCS interpolates them)
    tt = np.arange(t0, t1, 60.0)
    q_tt = np.interp(tt, t, q)
    return float(np.maximum(q_tt - discharge, 0.0).sum() * 60.0)


def _lagoon_storage_m3(coastline: str, width: float, depth: float) -> float:
    """Return the storage [m3] of a lagoon `width` [m] wide and `depth` [m] deep along `coastline`.

    Coastline length (features without geometry dropped, measured in UTM when
    the file is geographic) x width x depth.
    """
    gdf = gpd.read_file(coastline)
    gdf = gdf[gdf.geometry.notna() & ~gdf.geometry.is_empty]
    if gdf.crs is None:
        raise ValueError(f"lagoon coastline {coastline} has no CRS")
    if gdf.crs.is_geographic:
        gdf = gdf.to_crs(gdf.estimate_utm_crs())
    return float(gdf.length.sum()) * width * depth


# Advance/ Protect-closed
def apply_pumps(
    flood_map_path: str,
    scenario_root: str,
    output_dir: str,
    discharge: float,
    hmin: float,
    **kwargs,
) -> dict:
    """Limit river and compound flooding to the river volume the pumps cannot discharge.

    Assumes the barrier the pumps sit behind closes the river mouth, so all river
    discharge must be pumped and any discharge above the total capacity
    `discharge` [m3/s] floods the area behind it. The class 1 and 3 flood volume
    is limited to that unpumped volume (_unpumped_river_volume_m3); the
    difference is removed as a uniform layer (_uniform_layer_depth). Pumps
    matching the peak discharge dry those cells; well below it nothing changes.
    The flood map comes from a run with the mouth open: the rule scales its
    volume, it does not move flooding to where water would pond behind a closed
    mouth. scenario_root: sfincs/ root (sfincs.inp/.dis); attribution_mask.tif
    is in its parent.
    """
    out_path = Path(output_dir) / "max_flood_depth.tif"
    out_path.parent.mkdir(parents=True, exist_ok=True)

    unpumped_volume = _unpumped_river_volume_m3(scenario_root, discharge)

    with rasterio.open(flood_map_path) as src:
        flood, prof = src.read(1), src.profile
        cell_area = cell_area_m2(src.transform)

    mask_path = Path(scenario_root).parent / "attribution_mask.tif"
    if not mask_path.exists():
        raise FileNotFoundError(f"Attribution mask not found at {mask_path}")

    with rasterio.open(mask_path) as attr_src:
        attr = attr_src.read(1)

    target_mask = (
        np.isin(attr, [1]) & (flood > 0) & (flood != prof["nodata"])
    )  # river only. Was compound before
    depths = flood[target_mask].astype(np.float64)
    target_area = depths.size * cell_area
    current_volume = float(depths.sum() * cell_area)
    removed_volume = max(current_volume - unpumped_volume, 0.0)
    reduction_depth = _uniform_layer_depth(depths, removed_volume, cell_area)
    remaining = np.maximum(depths - reduction_depth, 0.0)

    # Cells left at or below hmin -> NODATA (see apply_water_retention).
    flood_new = flood.copy()
    flood_new[target_mask] = np.where(remaining <= hmin, prof["nodata"], remaining)
    remaining_volume = float(remaining.sum() * cell_area)

    prof.update(dtype="float32")
    with rasterio.open(out_path, "w", **prof) as dst:
        dst.write(flood_new.astype("float32"), 1)

    print(
        f"  Applied pumps to river+compound flooding: discharge={discharge:.1f} m3/s -> "
        f"unpumped river volume={unpumped_volume:.0f} m3 vs flood volume={current_volume:.0f} m3, "
        f"reduction depth={reduction_depth:.4f} m over {target_area / 1e6:.2f} km2, "
        f"remaining={remaining_volume:.0f} m3."
    )

    return {"method": "flood_map", "out_raster": str(out_path)}


# Advance
def apply_lagoon_storage(
    flood_map_path: str,
    scenario_root: str,
    output_dir: str,
    locations: str,
    width: float,
    depth: float,
    hmin: float,
    **kwargs,
) -> dict:
    """Remove the volume the lagoon behind an offshore barrier stores from all flooding left.

    The lagoon (coastline `locations` x `width` [m] x `depth` [m],
    _lagoon_storage_m3) takes river water the pumps cannot discharge and coastal
    water that overtops the barrier alike, so its one volume comes off the class
    1, 2 and 3 flooding the earlier measures (offshore_barrier, pumps) left, as a
    uniform layer (_uniform_layer_depth). List it after them in the strategy.
    scenario_root: sfincs/ root; attribution_mask.tif is in its parent.
    """
    out_path = Path(output_dir) / "max_flood_depth.tif"
    out_path.parent.mkdir(parents=True, exist_ok=True)

    lagoon_volume = _lagoon_storage_m3(locations, width, depth)

    with rasterio.open(flood_map_path) as src:
        flood, prof = src.read(1), src.profile
        cell_area = cell_area_m2(src.transform)

    mask_path = Path(scenario_root).parent / "attribution_mask.tif"
    if not mask_path.exists():
        raise FileNotFoundError(f"Attribution mask not found at {mask_path}")

    with rasterio.open(mask_path) as attr_src:
        attr = attr_src.read(1)

    target_mask = (
        np.isin(attr, [1, 2, 3]) & (flood > 0) & (flood != prof["nodata"])
    )  # river, coastal and compound
    depths = flood[target_mask].astype(np.float64)
    current_volume = float(depths.sum() * cell_area)
    reduction_depth = _uniform_layer_depth(depths, lagoon_volume, cell_area)
    remaining = np.maximum(depths - reduction_depth, 0.0)

    # Cells left at or below hmin -> NODATA (see apply_water_retention).
    flood_new = flood.copy()
    flood_new[target_mask] = np.where(remaining <= hmin, prof["nodata"], remaining)
    remaining_volume = float(remaining.sum() * cell_area)

    prof.update(dtype="float32")
    with rasterio.open(out_path, "w", **prof) as dst:
        dst.write(flood_new.astype("float32"), 1)

    print(
        f"  Lagoon storage: {width:.0f} m x {depth:.2f} m along {Path(locations).name} = "
        f"{lagoon_volume:.0f} m3 vs flood volume={current_volume:.0f} m3, "
        f"reduction depth={reduction_depth:.4f} m, remaining={remaining_volume:.0f} m3."
    )

    return {"method": "flood_map", "out_raster": str(out_path)}


def _wet(depth: np.ndarray, nodata) -> np.ndarray:
    """Return where a flood depth raster holds a value (not nodata, not NaN)."""
    wet = np.isfinite(depth)
    return wet & (depth != nodata) if nodata is not None else wet


def _read_design_map(path: str, out_shape: tuple[int, int]) -> tuple[np.ndarray, float]:
    """Return the design scenario's flood depth (float32) and nodata; it must share the grid."""
    with rasterio.open(path) as src:
        design, nodata = src.read(1).astype("float32"), src.nodata
    if design.shape != tuple(out_shape):
        raise ValueError(
            f"design flood map {path} is {design.shape}, the evaluated map {tuple(out_shape)}: "
            "design and evaluated scenarios must share the basin grid"
        )
    return design, nodata


def _ring_interior_mask(locations, out_shape, transform, raster_crs):
    """Boolean array: True where a cell falls inside the dike ring `locations`."""
    gdf = (
        locations.copy()
        if isinstance(locations, gpd.GeoDataFrame)
        else gpd.read_file(locations)
    )
    if gdf.crs is None:
        raise ValueError(
            "dike ring `locations` has no CRS; cannot align to the flood raster"
        )
    gdf = gdf.to_crs(raster_crs)

    if set(gdf.geom_type) <= {"Polygon", "MultiPolygon"}:
        polys = list(gdf.geometry)
    else:  # LineString ring -> fill the enclosed area
        polys = list(polygonize(unary_union(gdf.geometry.values)))
        if not polys:
            raise ValueError(
                "dike ring lines don't form a closed loop; snap/close endpoints first"
            )

    return geometry_mask(polys, out_shape=out_shape, transform=transform, invert=True)


# # Accommodate
# def apply_dike_ring(
#     flood_map_path: str,
#     scenario_root: str,
#     output_dir: str,
#     elevation: float,
#     locations: Path,  # was: urban_mask
#     **kwargs,
# ) -> dict:
#     """
#     Post-processing dike ring rule.

#     - Max coastal water level is read from the forcing timeseries (bzs) and
#       compared against the dike crest `elevation` in a binary check.
#     - Cells that are BOTH inside the dike ring (`locations`) AND flooded form the
#       protected set. `locations` now plays the role `urban_mask` used to: the old
#       rule assumed a ring around every urban area; this uses the actual ring.
#     - WL < crest  -> flooding removed in the protected set.
#     - WL >= crest -> full flood risk (no change).
#     """
#     out_path = Path(output_dir) / "max_flood_depth.tif"
#     out_path.parent.mkdir(parents=True, exist_ok=True)

#     # Max coastal water level from the forcing timeseries
#     mod = SfincsModel(root=scenario_root, mode="r")
#     wl = mod.get_component("water_level")
#     wl.read()
#     max_wl = float(wl.data["bzs"].max())

#     with rasterio.open(flood_map_path) as src:
#         flood = src.read(1).astype("float32")
#         prof = src.profile
#         nodata = src.nodata
#         inside_ring = _ring_interior_mask(
#             locations, (src.height, src.width), src.transform, src.crs
#         )

#     # "at risk of flooding" = cells that actually hold a flood depth
#     if nodata is not None:
#         flooded = flood != nodata
#     else:
#         flooded = np.isfinite(flood) & (flood > 0)

#     protected = inside_ring & flooded
#     fill = nodata if nodata is not None else 0.0

#     if elevation > max_wl:
#         flood[protected] = fill
#         print(
#             f"  Dike sufficient (H={elevation}m > WL={max_wl:.2f}m) = flooding removed inside ring"
#         )
#     else:
#         print(
#             f"  Dike overtopped (H={elevation}m <= WL={max_wl:.2f}m) = full risk inside ring"
#         )

#     prof.update(dtype="float32")
#     with rasterio.open(out_path, "w", **prof) as dst:
#         dst.write(flood.astype("float32"), 1)

#     return {"method": "flood_map", "out_raster": str(out_path)}


# Accommodate
def _raise_urban_by_height(
    flood_map_path, output_dir, raise_height, hmin, landuse_path, urban_code, locations
) -> dict:
    """Lower the depth of every urban cell by raise_height; dry (nodata) at or below hmin."""
    out_path = Path(output_dir) / "max_flood_depth.tif"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with rasterio.open(flood_map_path) as src:
        flood, prof, nodata = src.read(1).astype("float32"), src.profile, src.nodata
        out_shape, transform, raster_crs = (
            (src.height, src.width),
            src.transform,
            src.crs,
        )

    da_lulc = rxr.open_rasterio(landuse_path).squeeze(drop=True)
    da_flood = rxr.open_rasterio(flood_map_path, masked=True).squeeze(drop=True)
    urban = (
        da_lulc.raster.reproject_like(da_flood, method="nearest").values == urban_code
    )
    if locations is not None:
        urban &= _ring_interior_mask(locations, out_shape, transform, raster_crs)

    wet_urban = urban & _wet(flood, nodata)
    lowered = flood - float(raise_height)
    dried = wet_urban & (lowered <= hmin)
    new_flood = flood.copy()
    new_flood[wet_urban] = lowered[wet_urban]
    new_flood[dried] = nodata if nodata is not None else np.nan
    print(
        f"  Urban raising (postprocessing): all {int(urban.sum())} urban cells raised by "
        f"{float(raise_height):g} m; {int(wet_urban.sum())} were flooded, "
        f"{int(dried.sum())} now dry (depth <= hmin {hmin:g} m)."
    )
    prof.update(dtype="float32")
    with rasterio.open(out_path, "w", **prof) as dst:
        dst.write(new_flood, 1)
    return {"method": "flood_map", "out_raster": str(out_path)}


def apply_urban_raising(
    flood_map_path: str,
    scenario_root: str,
    output_dir: str,
    raise_fraction: float = None,
    freeboard: float = 0.0,
    landuse_path: str = None,
    urban_code: int = 50,
    flood_threshold: float = 0.05,
    locations: Path = None,
    design_flood_map_path: str = None,
    raise_height: float = None,
    hmin: float = None,
    **kwargs,
) -> dict:
    """Lower flood depth at the urban cells adaptation_method_pre.apply_urban_raising raises.

    Give exactly one of raise_fraction and raise_height.

    raise_fraction: no-rerun approximation: eligible cells are urban AND flooded
    in the design scenario's map `design_flood_map_path` (default: flood_map_path;
    optionally inside `locations`); the deepest-flooded `raise_fraction` (as
    apply_retreat) are raised by their design depth + `freeboard`. On the evaluated
    map (flood_map_path) such a cell keeps only the depth above that, and is dry at
    or below `flood_threshold`; with the design map itself every raised cell is dry.

    raise_height [m]: every urban cell (optionally inside `locations`) is raised by
    this fixed height, whatever the design map: new depth = depth - raise_height,
    dry at or below hmin.

    Without a rerun there is no displaced-water effect. scenario_root is unused
    (uniform dispatch signature). Dry cells are set to nodata, not 0.0:
    compute_risk_metrics tells flooded from dry via da_hmax.notnull().
    urban_code: 50 by default.
    """
    if landuse_path is None:
        raise ValueError("apply_urban_raising needs landuse_path")
    if (raise_fraction is None) == (raise_height is None):
        raise ValueError(
            "urban_raising: give exactly one of raise_fraction and raise_height"
        )
    if raise_height is not None:
        if hmin is None:
            raise ValueError("urban_raising with raise_height needs hmin")
        return _raise_urban_by_height(
            flood_map_path,
            output_dir,
            raise_height,
            hmin,
            landuse_path,
            urban_code,
            locations,
        )
    if not 0.0 <= raise_fraction <= 1.0:
        raise ValueError(f"raise_fraction must be in [0, 1], got {raise_fraction}")

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "max_flood_depth.tif"

    with rasterio.open(flood_map_path) as src:
        flood = src.read(1).astype("float32")
        prof = src.profile
        nodata = src.nodata
        raster_crs = src.crs
        transform = src.transform
        out_shape = (src.height, src.width)
    design, design_nodata = _read_design_map(
        design_flood_map_path or flood_map_path, out_shape
    )

    da_lulc = rxr.open_rasterio(landuse_path).squeeze(drop=True)
    da_flood = rxr.open_rasterio(flood_map_path, masked=True).squeeze(drop=True)
    da_lulc = da_lulc.raster.reproject_like(da_flood, method="nearest")

    design_flooded = _wet(design, design_nodata) & (design > flood_threshold)
    eligible = (da_lulc.values == urban_code) & design_flooded
    if locations is not None:
        eligible &= _ring_interior_mask(locations, out_shape, transform, raster_crs)

    # deepest-flooded urban cells raised first (same selection as apply_retreat)
    if raise_fraction is not None and raise_fraction < 1.0 and eligible.any():
        threshold = np.nanquantile(design[eligible], 1.0 - raise_fraction)
        raise_mask = eligible & (design >= threshold)
    else:
        raise_mask = eligible

    fill = nodata if nodata is not None else 0.0
    new_flood = flood.copy()
    residual = flood - (design + float(freeboard))
    wet_raised = raise_mask & _wet(flood, nodata)
    new_flood[wet_raised] = residual[wet_raised]
    still_wet = wet_raised & (residual > flood_threshold)
    new_flood[raise_mask & ~still_wet] = fill

    print(
        f"  Urban raising (postprocessing): {int(raise_mask.sum())} of "
        f"{int(eligible.sum())} flooded urban cell(s) raised by their design depth"
        f" + {float(freeboard):g} m; {int(still_wet.sum())} still flooded."
    )

    prof.update(dtype="float32")
    with rasterio.open(out_path, "w", **prof) as dst:
        dst.write(new_flood.astype("float32"), 1)

    return {"method": "flood_map", "out_raster": str(out_path)}


# Retreat to a destination: where the moved urban area may go
RETREAT_DESTINATIONS = ("urban", "delta", "outside")
# WorldCover land use that takes no one in (permanent water, herbaceous wetland,
# mangroves) besides the sea code.
NO_DESTINATION_CODES = (80, 90, 95, 200)


def _land_mask(land_bed_level_nc: str, profile: dict) -> np.ndarray:
    """Return the model's land cells (land_bed_level.nc) on the flood-map grid.

    The land the flood metrics count. Rows are flipped only if its y order differs
    from the flood map's (stored south-up when transform.e > 0).
    """
    import xarray as xr

    with xr.open_dataarray(land_bed_level_nc) as da:
        land = da.notnull().values
        nc_south_up = da.y.values[0] < da.y.values[-1]
    if nc_south_up != (profile["transform"].e > 0):
        land = land[::-1]
    if land.shape != (profile["height"], profile["width"]):
        raise ValueError(f"land grid {land.shape} differs from the flood map")
    return land


def retreat_room(
    wet: np.ndarray,
    urban: np.ndarray,
    other: np.ndarray,
    destination: str,
    densification: float,
    cell_km2: float,
    outside_share: float = 0.0,
) -> dict:
    """Return the urban area flooded, the room for it on dry land and the area moved [km2].

    room = densification x dry urban area (destination urban), + dry other land 1:1
    (destination delta), unlimited (None) outside the delta. Flooded urban area that
    does not fit leaves the delta, up to outside_share x flooded (left_delta).
    moved = min(flooded, room) + left_delta.
    """
    if destination not in RETREAT_DESTINATIONS:
        raise ValueError(
            f"retreat destination must be one of {RETREAT_DESTINATIONS}, got {destination!r}"
        )
    if not 0.0 <= outside_share <= 1.0:
        raise ValueError(
            f"retreat outside_share must be in [0, 1], got {outside_share}"
        )
    flooded = float((urban & wet).sum() * cell_km2)
    if destination == "outside":
        return dict(
            urban_flooded_km2=flooded,
            room_km2=None,
            moved_km2=flooded,
            left_delta_km2=flooded,
        )
    room = densification * float((urban & ~wet).sum() * cell_km2)
    if destination == "delta":
        room += float((other & ~wet).sum() * cell_km2)
    inside = min(flooded, room)
    left = min(flooded - inside, outside_share * flooded)
    return dict(
        urban_flooded_km2=flooded,
        room_km2=room,
        moved_km2=inside + left,
        left_delta_km2=left,
    )


def _retreat_to_destination(
    flood_map_path: str,
    output_dir: str,
    landuse_path: str,
    destination: str,
    densification: float,
    land_bed_level: str,
    hmin: float,
    urban_code: int,
    target_code: int,
    outside_share: float = 0.0,
) -> dict:
    """Move the urban area flooded on this flood map to land that is dry on it.

    Each run is its own what-if: no other SLR level is read. The deepest flooded
    urban cells move, as many as fit plus those that may leave the delta
    (retreat_room), and become `target_code` in the returned landuse raster; the rest
    stay urban and exposed. The flood map is copied unchanged. Writes
    retreat_summary.json.
    """
    import json

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    out_flood_path = out_dir / "max_flood_depth.tif"
    shutil.copy2(flood_map_path, out_flood_path)

    with rasterio.open(flood_map_path) as src:
        depth, prof = src.read(1).astype("float32"), src.profile
    wet = _wet(depth, prof["nodata"]) & (depth > hmin)
    da_flood = rxr.open_rasterio(flood_map_path, masked=True).squeeze(drop=True)
    da_lulc = rxr.open_rasterio(landuse_path).squeeze(drop=True)
    da_lulc = da_lulc.raster.reproject_like(da_flood, method="nearest")
    lulc = da_lulc.values
    land = _land_mask(land_bed_level, prof)
    urban = land & (lulc == urban_code)
    other = land & ~np.isin(lulc, (urban_code, *NO_DESTINATION_CODES))
    cell_km2 = abs(prof["transform"].a * prof["transform"].e) / 1e6

    areas = retreat_room(
        wet, urban, other, destination, densification, cell_km2, outside_share
    )
    n_move = int(np.floor(areas["moved_km2"] / cell_km2 + 1e-9))
    idx = np.flatnonzero(urban & wet)
    movers = idx[np.argsort(-depth.ravel()[idx], kind="stable")[:n_move]]
    lulc_new = lulc.copy()
    lulc_new.flat[movers] = target_code
    areas["moved_km2"] = len(movers) * cell_km2

    out_landuse_path = out_dir / "retreat_landuse.tif"
    da_lulc.copy(data=lulc_new).rio.to_raster(str(out_landuse_path))
    summary = dict(
        destination=destination,
        densification=densification,
        outside_share=outside_share,
        **{k: None if v is None else round(v, 6) for k, v in areas.items()},
    )
    with open(out_dir / "retreat_summary.json", "w") as fh:
        json.dump(summary, fh, indent=2)
    room = "unlimited" if areas["room_km2"] is None else f"{areas['room_km2']:.1f} km2"
    print(
        f"  Retreat to {destination}: {areas['moved_km2']:.1f} of "
        f"{areas['urban_flooded_km2']:.1f} km2 flooded urban moved (room {room}), "
        f"of which {areas['left_delta_km2']:.1f} km2 left the delta."
    )
    return {
        "method": "flood_map",
        "out_raster": str(out_flood_path),
        "landuse_path": str(out_landuse_path),
    }


# Retreat
def apply_retreat(
    flood_map_path: str,
    output_dir: str,
    scenario_root: str,
    landuse_path: str,
    retreat_fraction: float = None,
    urban_code: int = 50,
    target_code: int = 60,
    flood_threshold: float = 0.05,
    design_flood_map_path: str = None,
    destination: str = None,
    densification: float = 0.0,
    outside_share: float = 0.0,
    land_bed_level: str = None,
    hmin: float = None,
    **kwargs,
) -> dict:
    """Reclassify flooded urban cells to `target_code` in a new landuse raster.

    Give exactly one of retreat_fraction and destination.

    retreat_fraction: the flood map is copied unchanged. The deepest-flooded
    `retreat_fraction` of urban cells flooded in the design scenario's map
    `design_flood_map_path` (default: flood_map_path) move from `urban_code` to
    `target_code` (landuse only, no subgrid rebuild), and the new raster is
    returned as `landuse_path`. Urban cells that only the evaluated map floods
    stay urban.

    destination (urban / delta / outside) with densification: the urban cells the
    evaluated map floods move to land dry on that same map, as many as fit (needs
    land_bed_level and hmin), see _retreat_to_destination. outside_share: those that
    do not fit leave the delta, up to this share of the flooded urban area.

    No risk_metrics.csv is written: 17c_adapt_post.py computes every metric once,
    at the end of the measure chain, from the final flood and landuse rasters.
    """
    if landuse_path is None:
        raise ValueError("apply_retreat needs landuse_path")
    if (retreat_fraction is None) == (destination is None):
        raise ValueError(
            "retreat: give exactly one of retreat_fraction and destination"
        )
    if destination is not None:
        if land_bed_level is None or hmin is None:
            raise ValueError("retreat with a destination needs land_bed_level and hmin")
        return _retreat_to_destination(
            flood_map_path,
            output_dir,
            landuse_path,
            destination,
            float(densification),
            land_bed_level,
            hmin,
            urban_code,
            target_code,
            float(outside_share),
        )

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    out_flood_path = out_dir / "max_flood_depth.tif"
    shutil.copy2(flood_map_path, out_flood_path)

    da_flood = rxr.open_rasterio(flood_map_path, masked=True).squeeze(drop=True)
    design, design_nodata = _read_design_map(
        design_flood_map_path or flood_map_path, da_flood.shape
    )
    design = np.where(_wet(design, design_nodata), design, np.nan)
    da_lulc = rxr.open_rasterio(landuse_path).squeeze(drop=True)
    # Landuse's native resolution may differ from the (subgrid-downscaled)
    # flood map's own grid -- align before any elementwise comparison.
    da_lulc = da_lulc.raster.reproject_like(da_flood, method="nearest")

    flooded = design > flood_threshold
    eligible = (da_lulc.values == urban_code) & flooded

    if 0.0 <= retreat_fraction < 1.0 and eligible.any():
        depth_vals = design[eligible]
        depth_cutoff = np.nanquantile(depth_vals, 1.0 - retreat_fraction)
        eligible &= design >= depth_cutoff

    lulc_new = da_lulc.values.copy()
    lulc_new[eligible] = target_code

    out_landuse_path = out_dir / "retreat_landuse.tif"
    da_lulc.copy(data=lulc_new).rio.to_raster(str(out_landuse_path))

    print(
        f"  Retreat: {int(eligible.sum())} urban cell(s) reclassified {urban_code} -> {target_code} "
        f"(retreat_fraction={retreat_fraction:.2f})"
    )

    return {
        "method": "flood_map",
        "out_raster": str(out_flood_path),
        "landuse_path": str(out_landuse_path),
    }


selected_measures = {
    "offshore_barrier": apply_offshore_barrier,
    "nbs_land_reclamation": apply_nbs_land_reclamation,
    "water_retention": apply_water_retention,
    "river_levee": apply_river_levee,
    "coastal_levee": apply_coastal_levee,
    "pumps": apply_pumps,
    "lagoon_storage": apply_lagoon_storage,
    "urban_raising": apply_urban_raising,
    # "dike_ring": apply_dike_ring,
    "retreat": apply_retreat,
}


def dispatch_rules(
    measure_type: str,
    flood_map_path: str,
    scenario_root: str,
    measure_def: dict,
    catalog_path: str,
    output_dir: str,
    hmin: float,
    landuse_path: str = None,
    method: str = "postprocessing",
    strategy_measures: dict = None,
    design_flood_map_path: str = None,
    **params,
) -> dict:
    """Validate params and call the post-processing function for `measure_type`.

    Entry point called by 17c_adapt_post.py for the post-processing method.
    hmin: config metrics.hmin [m]; measures that lower depths part-way count a
    cell left at or below it as dry, as the baseline flood map does.
    landuse_path: read only by apply_retreat.
    design_flood_map_path: the design scenario's baseline flood map, on which
    apply_retreat and apply_urban_raising pick their cells (None: flood_map_path).
    strategy_measures: the strategy's full measures dict
    (config/adaptation_strategies.yml), passed through unvalidated, so
    apply_coastal_levee/apply_river_levee can decide compound (class 3) flooding
    jointly.
    **params: the measure's parameters from the strategy entry in
    config/adaptation_strategies.yml (e.g. height=2.0)
    Returns {"method": ..., "out_raster": adapted flood map path}.
    """
    if measure_type not in selected_measures:
        raise ValueError(
            f"Unknown post-processing measure type '{measure_type}'. "
            f"Available: {list(selected_measures.keys())}"
        )

    validate_measure_params(measure_type, params, method, measure_def)
    return selected_measures[measure_type](
        flood_map_path=flood_map_path,
        scenario_root=scenario_root,
        output_dir=output_dir,
        hmin=hmin,
        landuse_path=landuse_path,
        strategy_measures=strategy_measures,
        design_flood_map_path=design_flood_map_path,
        **params,
    )
