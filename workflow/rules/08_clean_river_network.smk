rule clean_river_network:
    input:
        spec_basins_meta   = results_path("{basin_id}/preprocessing_inputs/domain/domain_bbox.json"),
        domain_gpkg        = results_path("{basin_id}/preprocessing_inputs/domain/{basin_id}_domain.gpkg"),
        spec_river_network = results_path("{basin_id}/preprocessing_inputs/domain/{basin_id}_river_network.gpkg"),
        delta_polygon      = results_path("{basin_id}/preprocessing_inputs/domain/{basin_id}_delta_polygon.gpkg"),
        river_forcing      = results_path("{basin_id}/preprocessing_inputs/forcing/river_forcing.nc"),
        landuse_source     = results_path("{basin_id}/preprocessing_inputs/domain/{basin_id}_landuse_source.tif"),
    output:
        clean_river_network = results_path("{basin_id}/preprocessing_inputs/domain/{basin_id}_river_network_clean.gpkg"),
        delta_outflow_points = results_path("{basin_id}/preprocessing_inputs/domain/{basin_id}_delta_outflow_points.gpkg"),
        network_edits      = diagnostics_path("river_network_edits.gpkg"),
    params:
        discharge_variable = config["river_processing"]["flow_accumulation"]["discharge_variable"],
        max_width_fill_m   = config["river_processing"]["width_qa"]["max_width_fill_m"],
        width_source       = config["river_processing"]["width_qa"]["width_source"],
        canal_routing      = config["river_processing"]["canal_routing"],
        minor_arm          = config["river_processing"]["minor_arm"],
        split_override     = config["river_processing"]["split_override"],
        split_width_exponent = config["river_processing"]["split_width_exponent"],
        narrow_stretch_width_m = config["river_processing"]["narrow_stretch_width_m"],
        min_channel_width_m  = config["river_processing"]["min_channel_width_m"],
        open_sea_stop        = config["river_processing"]["open_sea_stop"],
    threads: rule_threads("clean_river_network")
    log:
        results_path("{basin_id}/logs/08_clean_river_network.log")
    script:
        "../scripts/08_clean_river_network.py"
