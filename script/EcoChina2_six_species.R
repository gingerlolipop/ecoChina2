# EcoChina2 • six focal forest species
# In RStudio, open this file and click Source, or paste the whole file and run it.
# Start in your ecoChina2 project, or enter its folder in project_dir below.
# View the new PNGs together in figures/six_species. Each is also written at its
# original project path so manuscript references keep working.
# Per-species atlases, paired native-grid area tables and results are written in
# figures/six_species/population_dynamics/<species code>. After sourcing, use
# eco_population_at("robiPse", 107.4, 35.8, c("normal", "2071-2100SSP585")).

local({
  project_dir <- Sys.getenv("ECOCHINA2_DIR", unset = getwd())  # e.g. "D:/ecoChina2"
  base_dir <- normalizePath(project_dir, winslash = "/", mustWork = TRUE)
  while (!file.exists(file.path(base_dir, "color_palette_China.csv")) &&
         !file.exists(file.path(base_dir, "data", "zone_palette.csv"))) {
    parent <- dirname(base_dir)
    if (parent == base_dir) stop("Open the ecoChina2 project or set project_dir at the top of this file.", call. = FALSE)
    base_dir <- parent
  }
  packages <- c("data.table", "terra", "ggplot2", "patchwork", "scales")
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install the missing R packages: ", paste(missing, collapse = ", "), call. = FALSE)
  suppressPackageStartupMessages({
    library(data.table)
    library(terra)
    library(ggplot2)
    library(patchwork)
  })
  message("Project: ", base_dir)

  # Row-major order for the six manuscript panels. Names match the analysis tables
  # and raster filenames, including the original phylPub code for moso bamboo.
  focal_forest_species <- c(
    lariGme = "Larix gmelinii",
    robiPse = "Robinia pseudoacacia",
    querVar = "Quercus variabilis",
    pinuYun = "Pinus yunnanensis",
    phylPub = "Phyllostachys edulis",
    chamFor = "Chamaecyparis formosensis"
  )

  figure_dir <- file.path(base_dir, "figures")
  export_dir <- file.path(figure_dir, "six_species")
  dir.create(export_dir, recursive = TRUE, showWarnings = FALSE)
  export_dir <- normalizePath(export_dir, winslash = "/", mustWork = TRUE)
  message("[OUTPUT FOLDER] ", export_dir)
  written <- character()

  modeled_zones <- c(1:7, 9:50, 52:55)
  scenarios <- c(
    "normal",
    "2011-2040SSP245", "2041-2070SSP245", "2071-2100SSP245",
    "2011-2040SSP585", "2041-2070SSP585", "2071-2100SSP585"
  )

  brief_periods <- c("normal", "2071-2100SSP245", "2071-2100SSP585")
  k_values <- 1:5
  dual_threshold <- 0.4
  maximum_map_cells <- 250000L

  first_existing <- function(paths, label, required = TRUE) {
    hit <- paths[file.exists(paths)]
    if (length(hit)) return(hit[[1]])
    if (required) stop("Missing ", label, ":\n", paste(paths, collapse = "\n"))
    NA_character_
  }

  reference_file <- first_existing(
    c(
      file.path(base_dir, "raster", "ecosys_ori.tif"),
      file.path(base_dir, "data", "ecosys_ori.tif")
    ),
    "reference raster", required = FALSE
  )
  if (is.na(reference_file)) reference_file <- file.path(base_dir, "raster", "ecosys_ori.tif")
  palette_file <- first_existing(
    c(
      file.path(base_dir, "color_palette_China.csv"),
      file.path(base_dir, "data", "zone_palette.csv")
    ),
    "zone palette"
  )
  if (!file.exists(palette_file)) {
    stop("Missing zone palette. Run script/color_palette.R first.")
  }
  zone_palette <- fread(palette_file)
  required_palette <- c("zoneID", "zone", "category2", "COLOR")
  if (!all(required_palette %in% names(zone_palette))) {
    stop("zone_palette.csv needs: ", paste(required_palette, collapse = ", "))
  }
  zone_palette[, zoneID := as.integer(zoneID)]
  zone_colors <- setNames(zone_palette$COLOR, as.character(zone_palette$zoneID))

  # Set type at the intended two-column manuscript width (180 mm).
  chart_width <- 180 / 25.4
  theme_manuscript <- theme_bw(base_size = 10, base_family = "sans") +
    theme(
      text = element_text(colour = "#202020"),
      plot.title.position = "plot", plot.caption.position = "plot",
      plot.title = element_text(size = 13, face = "bold", hjust = 0,
                                margin = margin(b = 4)),
      plot.subtitle = element_text(size = 10, hjust = 0, margin = margin(b = 8)),
      plot.caption = element_text(size = 9, hjust = 0, lineheight = 1.12,
                                  margin = margin(t = 6)),
      plot.margin = margin(7, 8, 7, 8),
      axis.text = element_text(size = 8.5, colour = "#202020"),
      axis.title = element_text(size = 9.5),
      strip.text = element_text(size = 9, face = "bold", colour = "#202020"),
      strip.background = element_rect(fill = "grey95", colour = "grey75"),
      panel.grid.minor = element_blank(),
      panel.spacing = grid::unit(3, "mm"),
      legend.position = "bottom",
      legend.title = element_text(size = 9, face = "bold"),
      legend.text = element_text(size = 8.5),
      legend.key.height = grid::unit(4.2, "mm"),
      legend.key.width = grid::unit(5, "mm"),
      legend.box.spacing = grid::unit(1.5, "mm")
    )

  species_legend <- list(
    guides(colour = guide_legend(ncol = 2, byrow = TRUE)),
    theme(legend.text = element_text(face = "italic"))
  )
  source_scale <- function() {
    scale_colour_manual(
      name = "Source ecotype", values = zone_colors,
      labels = function(ids) paste0("Z", ids),
      guide = guide_legend(ncol = 7, byrow = TRUE)
    )
  }

  scenario_label <- function(x) {
    fifelse(
      x == "normal",
      "Reference (1961–1990)",
      paste0(sub("SSP.*$", "", x), " · ", sub("^.*(SSP[0-9]+)$", "\\1", x))
    )
  }

  safe_name <- function(x) {
    x <- gsub("[^A-Za-z0-9_-]+", "_", x)
    gsub("^_+|_+$", "", x)
  }

  script6_safe_name <- function(x) {
    x <- gsub("[^A-Za-z0-9_]", "_", x)
    gsub("^_+|_+$", "", x)
  }

  script6_legacy_safe_name <- function(x) {
    x <- gsub("[^A-Za-z0-9_]+", "_", x)
    x <- gsub("^_+|_+$", "", x)
    ifelse(nzchar(x), x, "unnamed")
  }

  required_file <- function(path, label = basename(path)) {
    if (!file.exists(path)) stop("Missing ", label, ": ", path)
    path
  }

  read_required <- function(path, label = basename(path)) {
    fread(required_file(path, label))
  }

  niche_table_file <- function(kind) {
    legacy_name <- c(
      ecosystem = "future_ecosystem_area_var.csv",
      transition = "future_ecosystem_transition_var.csv",
      population = "dual_population_niche_area_var.csv",
      species = "dual_species_niche_area_var.csv"
    )[[kind]]
    current_name <- c(
      ecosystem = "ecosystem_area.csv",
      transition = "assigned_transitions.csv",
      population = "population_area.csv",
      species = "species_area.csv"
    )[[kind]]
    legacy_root <- if (kind %in% c("ecosystem", "transition")) {
      file.path(base_dir, "future tree niche var", "tables")
    } else {
      file.path(base_dir, "future tree niche dual suitability var", "tables")
    }
    first_existing(
      c(
        file.path(legacy_root, legacy_name),
        file.path(base_dir, "population_species", "tables", current_name)
      ),
      paste(kind, "niche table")
    )
  }

  keep_multiforest <- function(x) {
    if ("method" %in% names(x)) x <- x[method == "mf_var"]
    x
  }

  read_png <- function(path) {
    size <- file.size(path)
    if (is.na(size) || size < 45 || dir.exists(path)) stop("Missing or empty PNG: ", path)
    bytes <- readBin(path, "raw", n = size)
    signature <- as.raw(c(137, 80, 78, 71, 13, 10, 26, 10))
    end_chunk <- as.raw(c(0, 0, 0, 0, 73, 69, 78, 68, 174, 66, 96, 130))
    if (length(bytes) != size || !identical(head(bytes, 8L), signature) ||
        !identical(tail(bytes, 12L), end_chunk)) stop("Incomplete PNG: ", path)
    bytes
  }

  publish_png <- function(bytes, path) {
    directory <- dirname(path)
    dir.create(directory, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(directory) || dir.exists(path)) stop("Invalid output path: ", path)
    staged <- tempfile(".six_species_", tmpdir = directory, fileext = ".png")
    on.exit(unlink(staged), add = TRUE)
    writeBin(bytes, staged)
    if (!identical(read_png(staged), bytes)) stop("Could not write a complete PNG for ", path)
    if (!suppressWarnings(file.rename(staged, path))) {
      # Some Windows shares require the existing file to be moved aside first.
      previous <- tempfile(".previous_", tmpdir = directory, fileext = ".png")
      if (!file.exists(path) || !file.rename(path, previous)) {
        stop("Could not save ", path, ". Check the folder permissions or close any viewer locking this file.")
      }
      if (!file.rename(staged, path)) {
        if (!file.rename(previous, path)) stop("Could not restore ", path, ". Previous PNG: ", previous)
        stop("Could not replace ", path)
      }
      unlink(previous)
    }
    if (!identical(read_png(path), bytes)) stop("PNG read-back failed: ", path)
  }

  save_figure <- function(original, draw) {
    names_out <- basename(original)
    topk <- basename(dirname(original)) == "topk"
    if (any(topk)) names_out[topk] <- paste0("topk_", names_out[topk])
    if (anyDuplicated(c(names(written), names_out))) stop("Duplicate output filename in this run.")
    rendered <- tempfile(fileext = ".png")
    on.exit(unlink(rendered), add = TRUE)
    draw(rendered)
    bytes <- read_png(rendered)
    visible <- file.path(export_dir, names_out)
    for (i in seq_along(original)) {
      publish_png(bytes, original[i])
      publish_png(bytes, visible[i])
      written[names_out[i]] <<- original[i]
      message("[SAVED] ", visible[i], " (", length(bytes), " bytes)")
    }
    invisible(visible)
  }

  save_gg <- function(plot, filename, width = 9, height = 6, dpi = 320) {
    save_figure(filename, function(path) {
      ggsave(path, plot = plot, width = width, height = height,
             units = "in", dpi = dpi, bg = "white")
    })
  }

  display_factor <- function(r, max_cells = maximum_map_cells) {
    if (ncell(r) <= max_cells) return(1L)
    max(1L, as.integer(ceiling(sqrt(ncell(r) / max_cells))))
  }

  raster_points <- function(r, max_cells = maximum_map_cells) {
    r <- r[[1]]
    factor <- display_factor(r, max_cells)
    if (factor > 1L) r <- aggregate(r, fact = factor, fun = "mean", na.rm = TRUE)
    values <- as.data.table(as.data.frame(r, xy = TRUE, na.rm = TRUE))
    if (ncol(values) != 3L) stop("Expected one raster layer.")
    setnames(values, names(values)[3], "value")
    values
  }

  # Layout at final manuscript width, with a separate strip, guide and note.
  diagnostic_map <- function(pixels, extent_raster, title, scenario, note) {
    ggplot(pixels, aes(x, y)) +
      facet_wrap(~ species_label, ncol = 3, drop = FALSE) +
      coord_equal(xlim = c(xmin(extent_raster), xmax(extent_raster)),
                  ylim = c(ymin(extent_raster), ymax(extent_raster)), expand = FALSE) +
      labs(title = title, subtitle = scenario_label(scenario), caption = note) +
      theme_void(base_size = 9) +
      theme(
        plot.title.position = "plot", plot.caption.position = "plot",
        plot.title = element_text(size = 12, face = "bold", hjust = 0,
                                  margin = margin(b = 2)),
        plot.subtitle = element_text(size = 10, hjust = 0, margin = margin(b = 6)),
        strip.text = element_text(size = 9.5, face = "italic",
                                  margin = margin(t = 2, b = 3)),
        panel.spacing.x = grid::unit(6, "pt"), panel.spacing.y = grid::unit(7, "pt"),
        legend.position = "bottom", legend.justification = "center",
        legend.title = element_text(size = 9, face = "bold"),
        legend.text = element_text(size = 9),
        legend.margin = margin(2, 0, 1, 0), legend.box.spacing = grid::unit(4, "pt"),
        plot.caption = element_text(size = 9, hjust = 0, lineheight = 1.08,
                                    margin = margin(t = 5)),
        plot.margin = margin(8, 10, 8, 10)
      )
  }


  # 5. Population and species niche figures ======================================

  # Keep original species keys for legacy raster filenames and joins.
  focal_plot_rows <- function(x) {
    keys <- as.character(x$Species)
    labels <- unname(focal_forest_species[keys])
    keys[keys == "Phyllostachys pubescens" & !is.na(keys)] <- "Phyllostachys edulis"
    use_name <- is.na(labels) & keys %in% unname(focal_forest_species)
    labels[use_name] <- keys[use_name]
    keep <- !is.na(labels)
    rows <- copy(x[keep])
    rows[, species_label := factor(labels[keep], levels = unname(focal_forest_species))]
    setorder(rows, species_label)
    rows
  }

  focal_map_rows <- function(x, selected_scenario) {
    rows <- x[scenario == selected_scenario]
    if (anyDuplicated(rows$species_label)) {
      stop("Duplicated focal species in the niche table for ", selected_scenario)
    }
    missing <- setdiff(unname(focal_forest_species), as.character(rows$species_label))
    if (length(missing)) {
      stop("Missing focal species for ", selected_scenario, ": ", paste(missing, collapse = ", "))
    }
    rows
  }

  # Earlier script 6 tables indexed only future scenarios, even when the normal
  # rasters existed in the corresponding normal directory. Retain only species
  # keys in these reference rows; never reuse a future path or metric.
  focal_species_map_index <- function() {
    x <- focal_plot_rows(keep_multiforest(read_required(niche_table_file("species"))))
    if (!"normal" %in% x$scenario) {
      reference <- unique(x[, .(Species, species_label)])
      reference[, scenario := "normal"]
      x <- rbindlist(list(reference, x), use.names = TRUE, fill = TRUE)
    }
    x
  }

  # Keep each SSP on its own time axis. The reference estimate is duplicated only
  # for plotting, so both SSP trajectories start from the same reference period.
  # These copies never change the input tables or any reported area totals.
  niche_trajectory_data <- function(kind) {
    x <- focal_plot_rows(keep_multiforest(read_required(niche_table_file(kind))))
    x <- x[scenario %in% scenarios]
    if (!"normal" %in% x$scenario) {
      # Older script 6 area tables omit the reference. The collaborator tables
      # contain the same full-resolution metrics; verify their overlapping
      # scenarios before using their reference rows solely for these plots.
      brief_file <- c(species = "brief_continuous_species_niche.csv",
                      population = "brief_population_niche.csv")[[kind]]
      brief <- focal_plot_rows(keep_multiforest(read_required(file.path(
        base_dir, "assessment", "collaborator_update_fast_v1", brief_file
      ))))
      if (any(x$dual_threshold != dual_threshold) ||
          any(brief$suitability_threshold != dual_threshold)) {
        stop("Conflicting suitability thresholds in ", kind, " trajectory inputs.")
      }
      keys <- c("species_label", if (kind == "population") "source_zone")
      metrics <- c("valid_area_km2", "suitable_area_km2", "suitability_weighted_area_km2",
                   "mean_dual_suitability")
      overlap <- intersect(x$scenario, brief$scenario)
      cols <- c("scenario", keys, metrics)
      a <- x[scenario %in% overlap, ..cols]
      b <- brief[scenario %in% overlap, ..cols]
      setorderv(a, c("scenario", keys))
      setorderv(b, c("scenario", keys))
      reference <- brief[scenario == "normal"]
      if (!nrow(a) || !isTRUE(all.equal(a, b, tolerance = 1e-9, check.attributes = FALSE)) ||
          anyDuplicated(reference, by = keys) ||
          !fsetequal(unique(a[, ..keys]), unique(reference[, ..keys]))) {
        stop("Cannot reconcile reference and future ", kind, " trajectory inputs.")
      }
      x <- rbindlist(list(x, reference), use.names = TRUE, fill = TRUE)
    }
    future <- copy(x[scenario != "normal"])
    future[, ssp := sub("^.*(SSP[0-9]+)$", "\\1", scenario)]
    reference <- x[scenario == "normal"]
    reference_245 <- copy(reference)
    reference_585 <- copy(reference)
    reference_245[, ssp := "SSP245"]
    reference_585[, ssp := "SSP585"]
    result <- rbindlist(
      list(reference_245, reference_585, future),
      use.names = TRUE, fill = TRUE
    )
    result[, time_period := factor(
      fifelse(scenario == "normal", "1961-1990", sub("SSP.*$", "", scenario)),
      levels = c("1961-1990", "2011-2040", "2041-2070", "2071-2100"),
      labels = c("1961\u20131990", "2011\u20132040", "2041\u20132070", "2071\u20132100")
    )]
    result[, ssp := factor(ssp, levels = c("SSP245", "SSP585"))]
    if (anyNA(result[, .(time_period, ssp)])) {
      stop("Niche trajectory table contains an unrecognized period or SSP.")
    }
    result
  }

  focal_reference_populations <- function() {
    populations <- read_required(first_existing(
      c(
        file.path(
          base_dir, "future tree niche var", "tables",
          "population_projection_lookup_var.csv"
        ),
        file.path(base_dir, "species_zone_population_long.csv"),
        file.path(base_dir, "data", "species_zone_population_long.csv"),
        file.path(base_dir, "data", "processed", "species_zone_population_long.csv"),
        file.path(base_dir, "assessment", "collaborator_update_fast_v1",
                  "completed_results", "population_projection_lookup_var.csv")
      ),
      "population lookup"
    ))
    if (!"zoneID" %in% names(populations)) {
      if ("source_zone" %in% names(populations)) {
        populations[, zoneID := as.integer(source_zone)]
      } else if ("Zone" %in% names(populations)) {
        populations[, zoneID := as.integer(gsub("[^0-9]", "", Zone))]
      } else {
        stop("Population lookup needs zoneID, source_zone or Zone.")
      }
    }
    if (!"reference_abundance" %in% names(populations) &&
        "Population" %in% names(populations)) {
      populations[, reference_abundance := as.numeric(Population)]
    }
    if (!"reference_abundance" %in% names(populations)) {
      stop("Population lookup needs Population or reference_abundance.")
    }
    focal_plot_rows(populations)
  }

  topk_table_file <- function(name, required = TRUE) {
    first_existing(
      c(
        file.path(base_dir, "assessment", "topk", "tables", name),
        file.path(base_dir, "assessment", "topk", name),
        file.path(base_dir, "topk", "tables", name)
      ),
      paste("Top-k table", name),
      required = required
    )
  }

  # Finish independent figures even if one set of inputs is missing, then report it.
  errors <- character()
  run_figure <- function(name, draw) {
    message("Drawing ", name)
    tryCatch(force(draw), error = function(e) {
      errors[name] <<- conditionMessage(e)
      message("Could not draw ", name, " — ", conditionMessage(e))
    })
    invisible(NULL)
  }

  run_figure("species_population_reference", {
    populations <- focal_reference_populations()
    excluded_ids <- sort(setdiff(unique(populations$zoneID), modeled_zones))
    note <- if (length(excluded_ids)) {
      omitted <- paste0("Z", excluded_ids, collapse = ", ")
      verb <- if (length(excluded_ids) == 1L) " was" else " were"
      paste0(omitted, verb, " observed in the reference map and excluded from projections.")
    }
    cell_breaks <- c(10, 100, 1000, 10000)
    p <- ggplot(populations, aes(factor(zoneID), species_label)) +
      geom_point(aes(fill = factor(zoneID), size = log10(reference_abundance + 1)),
                 shape = 21, colour = "grey25", stroke = 0.25) +
      scale_fill_manual(values = zone_colors, guide = "none") +
      scale_size_area(max_size = 4.2, name = "Reference-map cells",
                      breaks = log10(cell_breaks + 1),
                      labels = scales::label_comma()(cell_breaks)) +
      scale_x_discrete(labels = function(x) paste0("Z", x)) +
      scale_y_discrete(limits = rev(unname(focal_forest_species))) +
      labs(title = "Observed populations by source ecotype",
           subtitle = "Reference period (1961–1990)",
           x = "Source ecotype", y = NULL, caption = note) +
      theme_manuscript +
      theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
            axis.text.y = element_text(face = "italic"))
    save_gg(p, file.path(figure_dir, "niche", "reference_populations.png"), chart_width, 3.7)
  })

  # Script 6 saves the species maximum and ordered source IDs on the same grid.
  species_map_file <- function(row, scenario, ranked = FALSE) {
    key <- as.character(row$Species)
    stem <- unique(c(script6_safe_name(key), script6_legacy_safe_name(key)))
    root <- file.path(base_dir, "future tree niche dual suitability var", "mf_var", scenario)
    if (ranked) {
      canonical <- file.path(root, "population ranking", paste0(stem, "_ranked_population_zones.tif"))
      indexed <- row[["ranked_zone_raster"]]
      alternate <- paste0(safe_name(key), "_top_population.tif")
    } else {
      canonical <- file.path(root, "species niche", paste0(stem, "_species_dual_suitability.tif"))
      indexed <- row[["species_raster"]]
      alternate <- paste0(safe_name(key), "_species_suitability.tif")
    }
    first_existing(c(canonical, as.character(indexed),
                     file.path(base_dir, "population_species", "rasters", scenario, alternate)),
                   paste(if (ranked) "ranked source" else "species maximum", key, scenario))
  }

  run_figure("species_niche_maps", {
    species_area <- focal_species_map_index()
    available_scenarios <- intersect(scenarios, unique(species_area$scenario))
    for (scenario in available_scenarios) {
      scenario_value <- scenario
      rows <- focal_map_rows(species_area, scenario_value)
      rasters <- lapply(seq_len(nrow(rows)), function(i) {
        rast(species_map_file(rows[i], scenario))
      })
      panels <- lapply(seq_along(rasters), function(i) {
        pixels <- raster_points(rasters[[i]], max_cells = 55000L)
        pixels[, species_label := rows$species_label[i]]
        pixels
      })
      note <- "Climate suitability is retained where soil suitability exceeds 0.2. White indicates missing data."
      combined <- diagnostic_map(rbindlist(panels), rasters[[1]], "Species-level dual suitability",
                                 scenario, note) +
        geom_raster(aes(fill = value)) +
        scale_fill_viridis_c(
          name = "Dual suitability", option = "C", limits = c(0, 1),
          breaks = seq(0, 1, by = 0.2), oob = scales::squish, na.value = "transparent",
          guide = guide_colourbar(barwidth = grid::unit(50, "mm"),
                                  barheight = grid::unit(3, "mm"))
        ) +
        theme(legend.title = element_text(margin = margin(r = 8)))
      save_gg(
        combined,
        file.path(
          figure_dir, "niche",
          paste0("species_maps_", scenario, ".png")
        ),
        chart_width, 4.65
      )
    }
  })

  population_display_template <- function(ref) {
    plot_factor <- as.integer(Sys.getenv("ECOCHINA2_BRIEF_PLOT_FACTOR", "12"))
    if (is.na(plot_factor) || plot_factor < 1L) stop("Invalid ECOCHINA2_BRIEF_PLOT_FACTOR.")
    rows <- ceiling(nrow(ref) / plot_factor)
    cols <- ceiling(ncol(ref) / plot_factor)
    terra::rast(nrows = rows, ncols = cols,
      xmin = terra::xmin(ref), xmax = terra::xmin(ref) + cols * terra::res(ref)[1L] * plot_factor,
      ymin = terra::ymax(ref) - rows * terra::res(ref)[2L] * plot_factor, ymax = terra::ymax(ref),
      crs = terra::crs(ref))
  }

  run_figure("population_niches_and_figure_5", local({
    # Apply the manuscript rule to the centres of the same display cells for
    # every period. All comparisons are on the native grid before plotting.
    sample_figure5_period <- function(base_dir, scenario, reference, sampled_cells,
                                      species, population_sources) {
      zones <- sort(unique(population_sources$source_zone))
      best <- matrix(NA_real_, length(sampled_cells), length(species),
                     dimnames = list(NULL, species))
      winner <- matrix(NA_integer_, nrow(best), ncol(best), dimnames = dimnames(best))
      inside <- which(is.finite(sampled_cells))
      if (length(inside)) {
        reference_values <- terra::extract(reference, sampled_cells[inside])[[1L]]
        inside <- inside[is.finite(reference_values)]
      }
      sample_layer <- function(path, first_rank = FALSE) {
        r <- terra::rast(path)
        if ((!first_rank && terra::nlyr(r) != 1L) ||
            !terra::compareGeom(r[[1L]], reference, stopOnError = FALSE)) {
          stop("Raster does not match the reference grid or expected layer count: ", path)
        }
        if (!length(inside)) return(numeric())
        terra::extract(r[[1L]], sampled_cells[inside])[[1L]]
      }
      source_dir <- file.path(base_dir, "dual suit", "mf_var", scenario)
      files <- file.path(source_dir, paste0("dual_suitability_zone", zones, ".tif"))
      alternate <- file.path(source_dir, paste0("dual_zone", zones, ".tif"))
      missing <- !file.exists(files)
      files[missing] <- alternate[missing]
      if (all(file.exists(files))) {
        message("Population niches: source-ecotype surfaces for ", scenario)
        # Strict improvement in ascending ID order gives the lower ID on ties.
        for (i in seq_along(zones)) {
          zone <- zones[i]
          score <- sample_layer(files[i])
          for (sp in population_sources[source_zone == zone, unique(Species)]) {
            current <- best[inside, sp]
            replace <- which(is.finite(score) & (!is.finite(current) | score > current))
            best[inside[replace], sp] <- score[replace]
            winner[inside[replace], sp] <- zone
          }
        }
      } else {
        # Script 6 caches these same maxima and argmax IDs. Read paired cells
        # before thresholding. A rank ID by itself carries no suitability score.
        message("Population niches: paired species maxima and rank-1 sources for ", scenario)
        rows <- focal_map_rows(focal_species_map_index(), scenario)
        for (sp in species) {
          row <- rows[species_label == focal_forest_species[[sp]]]
          score <- sample_layer(species_map_file(row, scenario))
          zone <- sample_layer(species_map_file(row, scenario, ranked = TRUE), first_rank = TRUE)
          eligible <- population_sources[Species == sp, source_zone]
          suitable <- is.finite(score) & score >= dual_threshold
          if (any(!zone[suitable] %in% eligible)) {
            stop("Missing or ineligible rank-1 source in a suitable cell for ", sp, " in ", scenario)
          }
          best[inside, sp] <- score
          winner[inside, sp] <- as.integer(zone)
        }
      }
      winner[!is.finite(best) | best < dual_threshold] <- NA_integer_
      list(species_suitability = best, population_best = winner)
    }

    draw_figure5 <- function(base_dir, reference_file, palette, focal_species) {
      out <- file.path(base_dir, "assessment", "collaborator_update_fast_v1")
      lookup_paths <- c(file.path(base_dir, "future tree niche var", "tables", "population_projection_lookup_var.csv"),
                        file.path(out, "brief_population_sources.csv"),
                        file.path(base_dir, "species_zone_population_long.csv"))
      existing <- lookup_paths[file.exists(lookup_paths)]
      if (!length(existing)) stop("Missing source-ecotype lookup for Figure 5.")
      population_sources <- data.table::fread(existing[1L])
      if (!"source_zone" %in% names(population_sources)) {
        population_sources[, source_zone := as.integer(sub("^Zone", "", Zone))]
      }
      if ("projected" %in% names(population_sources)) {
        population_sources <- population_sources[projected %in% c(TRUE, "TRUE", "true", 1)]
      }
      species <- names(focal_species)
      population_sources <- unique(population_sources[
        Species %in% species & source_zone %in% modeled_zones,
        .(Species = as.character(Species), source_zone = as.integer(source_zone))
      ])
      if (!all(species %in% population_sources$Species)) stop("Incomplete Figure 5 source-ecotype lookup.")

      ref <- terra::rast(reference_file)
      plot_template <- population_display_template(ref)
      sampled_cells <- terra::cellFromXY(ref,
        terra::xyFromCell(plot_template, seq_len(terra::ncell(plot_template))))
      brief_dir <- file.path(out, "figures")
      saved <- character()
      write_png <- function(paths, width, height, draw) {
        path <- save_figure(paths, function(staged) {
          grDevices::png(staged, width = width, height = height, units = "in", res = 360,
                         pointsize = 10, bg = "white")
          tryCatch(draw(), finally = grDevices::dev.off())
        })
        saved <<- c(saved, path)
        invisible(path)
      }
      pal <- data.table::copy(data.table::as.data.table(palette))
      pal[, zoneID := as.integer(zoneID)]
      pal <- unique(pal[, .(zoneID, zone = as.character(zone), COLOR = as.character(COLOR))])
      if (anyDuplicated(pal$zoneID) || anyNA(pal$COLOR)) stop("Invalid ecotype plotting palette.")
      pal[zoneID == 99L, `:=`(zone = "Novel Ecosystem", COLOR = "#1A1A1A")]
      pal <- pal[order(zoneID)]
      zone_codes <- pal$zoneID
      zone_colors <- pal$COLOR
      no_data_color <- "#DDDDDD"
      scenario_title <- function(s) {
        if (identical(s, "normal")) return("1961\u20131990  |  Reference period")
        parts <- strsplit(s, "SSP", fixed = TRUE)[[1L]]
        paste0(sub("-", "\u2013", parts[1L], fixed = TRUE), "  |  SSP", parts[2L])
      }
      futures <- setdiff(brief_periods, "normal")
      sources <- sort(unique(population_sources$source_zone))
      if (!all(sources %in% pal$zoneID)) stop("Missing Figure 5 ecotype colours.")
      source_key <- pal[zoneID %in% sources]

      # Text panels use physical inches, including after layout() changes the
      # base expansion factor. Text sizes below are points on the printed page.
      panel <- function() {
        graphics::par(mar = rep(0, 4), cex = 1, xaxs = "i", yaxs = "i")
        graphics::plot.new()
        size <- graphics::par("pin")
        graphics::plot.window(xlim = c(0, size[1L]), ylim = c(0, size[2L]))
        size
      }
      label <- function(x, y, text, pt = 9, adj = c(0, 0.5), font = 1) {
        graphics::text(x, y, labels = text, adj = adj, cex = pt / 10, font = font)
      }
      header <- function(title, subtitle = NULL) {
        size <- panel()
        label(0.08, size[2L] - 0.15, title, 13, font = 2)
        if (!is.null(subtitle)) label(0.08, 0.13, subtitle, 10)
      }
      wrap_name <- function(text, available, pt, font = 1) {
        words <- strsplit(trimws(text), "[[:space:]]+")[[1L]]
        lines <- words[1L]
        for (word in words[-1L]) {
          i <- length(lines)
          longer <- paste(lines[i], word)
          if (graphics::strwidth(longer, units = "inches", cex = pt / 10, font = font) <= available) {
            lines[i] <- longer
          } else {
            lines <- c(lines, word)
          }
        }
        lines
      }
      panel_title <- function(sp) {
        size <- panel()
        title <- wrap_name(focal_species[[sp]], size[1L] - 0.08, 9.5, font = 3)
        label(size[1L] / 2, size[2L] / 2, paste(title, collapse = "\n"),
              9.5, adj = c(0.5, 0.5), font = 3)
      }
      map_plot <- function(values, colors, breaks) {
        if (length(values) != terra::ncell(plot_template)) stop("Plot vector does not match display geometry.")
        if (!any(is.finite(values))) {
          # A finite dummy under the grey colour keeps terra's usual map aspect.
          values[] <- 0L
          colors <- no_data_color
          breaks <- c(-0.5, 0.5)
        }
        r <- terra::rast(plot_template)
        terra::values(r) <- as.numeric(values)
        terra::plot(r, col = colors, breaks = breaks, colNA = no_data_color, mar = c(0, 0.18, 0, 0.18),
                    axes = FALSE, legend = FALSE, maxcell = terra::ncell(r))
      }
      source_indices <- function(z, suitable) {
        ans <- match(as.integer(z), zone_codes)
        ans[is.finite(suitable) & suitable < dual_threshold] <- 0L
        ans[!is.finite(suitable)] <- NA_integer_
        ans
      }
      color_key <- function(key) {
        height <- 1.10 + 0.27 * nrow(key)
        write_png(file.path(brief_dir, "09_population_source_colour_key.png"), chart_width, height, function() {
          size <- panel()
          label(0.10, height - 0.18, "Source ecotypes", 13, font = 2)
          label(0.10, height - 0.44, "Zone codes and colours used in the population maps", 9)
          x_name <- 0.84
          lines <- lapply(gsub("_", " ", key$zone, fixed = TRUE), wrap_name,
                          available = size[1L] - x_name - 0.10, pt = 9)
          line_h <- 0.155
          gap <- (height - 0.82 - line_h * sum(lengths(lines))) / nrow(key)
          if (gap < 0) stop("Source ecotype labels exceed the height of the key.")
          y <- height - 0.67
          for (i in seq_len(nrow(key))) {
            mid <- y - line_h / 2
            graphics::rect(0.11, mid - 0.056, 0.235, mid + 0.056, col = key$COLOR[i], border = "#666666")
            label(0.31, mid, paste0("Z", key$zoneID[i]), 9, font = 2)
            for (j in seq_along(lines[[i]])) {
              label(x_name, mid - (j - 1L) * line_h, lines[[i]][j], 9)
            }
            y <- y - length(lines[[i]]) * line_h - gap
          }
        })
      }

      # Titles, map rows, keys and notes each have their own layout cells.
      map_layout <- rbind(rep(1L, 3L), 2:4, 5:7, 8:10, 11:13, rep(14L, 3L), rep(15L, 3L))
      suit_colors <- rev(grDevices::hcl.colors(64, "YlGnBu"))
      source_cols <- 10L
      source_rows <- ceiling(nrow(source_key) / source_cols)
      draw_map_page <- function(s, display, population, paths) {
        zz <- display$species_suitability
        pp <- display$population_best
        key_height <- if (population) 0.26 + 0.19 * source_rows else 0.54
        heights <- c(0.55, 0.26, 1.68, 0.26, 1.68, key_height, 0.45)
        write_png(paths, chart_width, sum(heights), function() {
          graphics::layout(map_layout, heights = heights)
          header(if (population) "Most suitable source ecotype" else "Continuous species niche envelopes",
                 scenario_title(s))
          for (row in 1:2) {
            row_species <- species[(row - 1L) * 3L + 1:3]
            for (sp in row_species) panel_title(sp)
            for (sp in row_species) {
              value <- zz[, sp]
              if (population) {
                map_plot(source_indices(pp[, sp], value), c("white", zone_colors),
                         seq(-0.5, length(zone_codes) + 0.5, by = 1))
              } else {
                level <- rep(NA_integer_, length(value))
                level[is.finite(value) & value < dual_threshold] <- 0L
                good <- is.finite(value) & value >= dual_threshold
                level[good] <- 1L + pmin(63L, floor((pmin(1, value[good]) - dual_threshold) / (1 - dual_threshold) * 64))
                map_plot(level, c("white", suit_colors), seq(-0.5, 64.5, by = 1))
              }
            }
          }
          size <- panel()
          if (population) {
            label(0.08, size[2L] - 0.13, "Source ecotype", 9, font = 2)
            for (i in seq_len(nrow(source_key))) {
              x <- 0.09 + (i - 1L) %% source_cols * (size[1L] - 0.18) / source_cols
              y <- size[2L] - 0.32 - (i - 1L) %/% source_cols * 0.19
              graphics::rect(x, y - 0.050, x + 0.11, y + 0.050, col = source_key$COLOR[i], border = "#666666")
              label(x + 0.15, y, paste0("Z", source_key$zoneID[i]), 8.5)
            }
          } else {
            label(0.08, size[2L] * 0.60, "Dual suitability", 9, font = 2)
            at <- seq(1.20, 4.43, length.out = length(suit_colors) + 1L)
            graphics::rect(head(at, -1L), 0.28, tail(at, -1L), 0.40, col = suit_colors, border = NA)
            label(seq(min(at), max(at), length.out = 4L), 0.15,
                  c("0.4", "0.6", "0.8", "1.0"), 8.5, adj = c(0.5, 0.5))
          }
          panel()
          label(0.08, 0.33, if (population) "Colour identifies the highest-scoring eligible source ecotype."
                else "Suitability is the maximum score across each species' eligible source ecotypes.", 8.5)
          label(0.08, 0.13, "White indicates scores below 0.40. Grey indicates unavailable cells or areas outside the footprint.", 8.5)
        })
      }
      for (s in scenarios) {
        run_figure(paste("population niche", s), {
          display <- sample_figure5_period(base_dir, s, ref, sampled_cells, species, population_sources)
          paths <- file.path(figure_dir, "niche", paste0("population_overlay_", s, ".png"))
          if (s %in% brief_periods) {
            draw_map_page(s, display, FALSE, file.path(brief_dir, paste0("06_species_suitable_niches_", s, ".png")))
            # Both population filenames receive the very same rendered PNG.
            paths <- c(paths, file.path(brief_dir, paste0("07_most_suitable_source_population_", s, ".png")))
          }
          draw_map_page(s, display, TRUE, paths)
        })
      }
      color_key(source_key)

      area_file <- file.path(out, "brief_continuous_species_niche.csv")
      if (!file.exists(area_file)) {
        message("Figure 05 (area change) skipped: ", area_file, " is unavailable.")
        return(invisible(saved))
      }
      sn <- data.table::fread(area_file)
      sn <- sn[method == "mf_var" & suitability_threshold == 0.40 &
                 scenario %in% brief_periods & Species %in% species]
      if (anyDuplicated(sn, by = c("scenario", "Species")) ||
          nrow(sn) != length(brief_periods) * length(species) || any(!is.finite(sn$suitable_area_km2))) {
        message("Figure 05 skipped: incomplete or duplicated full-resolution area summaries.")
        return(invisible(saved))
      }
      baseline <- sn[scenario == "normal", .(Species, reference_area_km2 = suitable_area_km2)]
      projected <- merge(sn[scenario %in% futures], baseline, by = "Species", all.x = TRUE, sort = FALSE)
      projected[, change_percent := ifelse(is.finite(reference_area_km2) & reference_area_km2 > 0,
        100 * (suitable_area_km2 / reference_area_km2 - 1), NA_real_)]
      change_matrix <- matrix(NA_real_, length(futures), length(species), dimnames = list(futures, species))
      for (s in futures) for (sp in species) {
        a <- projected[scenario == s & Species == sp, change_percent]
        if (length(a)) change_matrix[s, sp] <- a[1]
      }
      if (length(futures) && any(is.finite(change_matrix))) {
        write_png(file.path(brief_dir, "05_species_suitable_niche_area_change.png"), chart_width, 4.65, function() {
          graphics::layout(matrix(1:4, ncol = 1), heights = c(0.54, 3.23, 0.42, 0.46))
          header("Change in suitable niche area", "2071\u20132100 relative to 1961\u20131990")
          keep <- colSums(is.finite(change_matrix)) > 0
          x <- change_matrix[, rev(which(keep)), drop = FALSE]
          scenario_colors <- c("#4575B4", "#D73027")
          xr <- range(c(0, x), na.rm = TRUE)
          span <- max(10, diff(xr))
          xr <- xr + c(-0.04, 0.08) * span
          graphics::par(mai = c(0.29, 1.83, 0.08, 0.17), cex = 1, xaxs = "i", yaxs = "i")
          bars <- graphics::barplot(x, horiz = TRUE, beside = TRUE, border = NA, col = scenario_colors,
                                    axisnames = FALSE, axes = FALSE, xlim = xr)
          graphics::axis(1, cex.axis = 0.90, tcl = -0.18, mgp = c(0, 0.32, 0))
          graphics::axis(2, at = colMeans(bars), labels = unname(focal_species[colnames(x)]),
                         tick = FALSE, las = 1, font.axis = 3, cex.axis = 0.90, mgp = c(0, 0.3, 0))
          graphics::abline(v = 0, col = "#555555")
          size <- panel()
          label(0.08, size[2L] / 2, "Change in area (%)", 9, font = 2)
          for (i in seq_along(futures)) {
            lx <- 3.95 + (i - 1L) * 1.36
            graphics::rect(lx, 0.15, lx + 0.16, 0.27, col = scenario_colors[i], border = NA)
            label(lx + 0.23, 0.21, sub("^.*SSP", "SSP", futures[i]), 9)
          }
          panel()
          label(0.08, 0.33, "Suitable area includes full-resolution cells with maximum dual suitability of at least 0.40.", 8.5)
          label(0.08, 0.13, "Percent change is relative to each species' area in the reference period.", 8.5)
        })
      }

      invisible(saved)
    }

    draw_figure5(base_dir, reference_file, zone_palette, focal_forest_species)
  }))

  run_figure("species_niche_area", {
    species <- niche_trajectory_data("species")
    if (!"n_populations" %in% names(species) && "populations_projected" %in% names(species)) {
      setnames(species, "populations_projected", "n_populations")
    }
    long <- melt(
      species,
      id.vars = c("species_label", "time_period", "ssp"),
      measure.vars = c("suitable_area_km2", "suitability_weighted_area_km2"),
      variable.name = "area_type", value.name = "area_km2"
    )
    long[, area_type := factor(
      area_type,
      levels = c("suitable_area_km2", "suitability_weighted_area_km2"),
      labels = c("Thresholded area", "Suitability-weighted area")
    )]
    p <- ggplot(long, aes(time_period, area_km2 / 1e6, group = species_label, colour = species_label)) +
      geom_line(linewidth = 0.55) + geom_point(size = 1) +
      facet_grid(area_type ~ ssp, scales = "free_y") +
      labs(title = "Species niche area through time",
           x = NULL, y = expression("Niche area (10"^6*" km"^2*")"), colour = "Species") +
      theme_manuscript + species_legend +
      theme(axis.text.x = element_text(angle = 35, hjust = 1))
    save_gg(p, file.path(figure_dir, "niche", "species_area.png"), chart_width, 5.9)
  })

  run_figure("population_niche_summary", {
    population <- niche_trajectory_data("population")
    summary <- population[, .(
      mean_area_km2 = mean(suitable_area_km2, na.rm = TRUE),
      se_area_km2 = sd(suitable_area_km2, na.rm = TRUE) / sqrt(.N),
      mean_suitability = mean(mean_dual_suitability, na.rm = TRUE),
      se_suitability = sd(mean_dual_suitability, na.rm = TRUE) / sqrt(.N)
    ), by = .(species_label, time_period, ssp)]
    p_area <- ggplot(
      summary,
      aes(time_period, mean_area_km2 / 1e6, group = species_label, colour = species_label)
    ) +
      geom_line() + geom_point(size = 1) +
      geom_errorbar(aes(
        ymin = pmax(0, mean_area_km2 - se_area_km2) / 1e6,
        ymax = (mean_area_km2 + se_area_km2) / 1e6
      ), width = 0.08, linewidth = 0.3) +
      facet_wrap(~ ssp, nrow = 1) +
      labs(x = NULL, y = expression("Mean population area (10"^6*" km"^2*")"), colour = "Species") +
      theme_manuscript + species_legend + theme(axis.text.x = element_text(angle = 35, hjust = 1))
    p_suit <- ggplot(
      summary,
      aes(time_period, mean_suitability, group = species_label, colour = species_label)
    ) +
      geom_line() + geom_point(size = 1) +
      geom_errorbar(aes(
        ymin = pmax(0, mean_suitability - se_suitability),
        ymax = pmin(1, mean_suitability + se_suitability)
      ), width = 0.08, linewidth = 0.3) +
      facet_wrap(~ ssp, nrow = 1) +
      labs(x = NULL, y = "Mean dual suitability", colour = "Species") +
      theme_manuscript + species_legend + theme(axis.text.x = element_text(angle = 35, hjust = 1))
    p_area <- p_area + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
    combined <- ((p_area / p_suit) + plot_layout(guides = "collect") +
      plot_annotation(
        title = "Population niche area and suitability through time",
        subtitle = "Species means across source ecotypes. Error bars show ±1 SE.",
        theme = theme_manuscript
      )) & theme(legend.position = "bottom")
    save_gg(combined, file.path(figure_dir, "niche", "population_summary.png"), chart_width, 6.15)
  
    for (species_name in sort(unique(population$Species))) {
      detail <- population[Species == species_name]
      p_detail <- ggplot(
        detail,
        aes(time_period, suitable_area_km2 / 1e6, group = factor(source_zone), colour = factor(source_zone))
      ) +
        geom_line() + geom_point(size = 1) +
        source_scale() +
        facet_wrap(~ ssp, nrow = 1) +
        labs(
          title = as.character(detail$species_label[[1L]]),
          subtitle = "Suitable area by source ecotype", x = NULL,
          y = expression("Population niche area (10"^6*" km"^2*")")
        ) + theme_manuscript +
        theme(plot.title = element_text(face = "bold.italic"),
              axis.text.x = element_text(angle = 35, hjust = 1))
      save_gg(
        p_detail,
        file.path(figure_dir, "niche", paste0("population_", safe_name(species_name), ".png")),
        chart_width, 4.7
      )
    }
  })

  run_figure("topk_species_population", {
    species <- focal_plot_rows(read_required(topk_table_file("species_area.csv")))
    # Give corresponding future periods the same column under both SSPs.
    facet_scenarios <- c(scenarios[scenarios != "normal"], "normal")
    topk_periods <- function(x) {
      labels <- scenario_label(x)
      labels <- sub(" · ", "\n", labels, fixed = TRUE)
      sub("Reference (", "Reference\n(", labels, fixed = TRUE)
    }
    species[, scenario_label := factor(topk_periods(scenario), levels = topk_periods(facet_scenarios))]
    p_species <- ggplot(
      species,
      aes(k, area_km2 / 1e6, colour = species_label, group = species_label)
    ) +
      geom_line() + geom_point(size = 0.8) +
      facet_wrap(~ scenario_label, ncol = 3, scales = "free_y") +
      scale_x_continuous(breaks = k_values) +
      labs(
        title = "Species area represented in the top k ecotypes",
        x = "Top-k", y = expression("Species represented area (10"^6*" km"^2*")"),
        colour = "Species"
      ) + theme_manuscript + species_legend
    save_gg(p_species, file.path(figure_dir, "topk", "species_area.png"), chart_width, 6.5)
  
    population_file <- topk_table_file("population_area.csv", required = FALSE)
    if (!is.na(population_file)) {
      population <- focal_plot_rows(fread(population_file))
      population[, scenario_label := factor(topk_periods(scenario), levels = topk_periods(facet_scenarios))]
      for (species_name in sort(unique(population$Species))) {
        detail <- population[Species == species_name]
        p <- ggplot(
          detail,
          aes(k, area_km2 / 1e6, colour = factor(source_zone), group = factor(source_zone))
        ) +
          geom_line() + geom_point(size = 0.9) +
          facet_wrap(~ scenario_label, ncol = 3, scales = "free_y") +
          scale_x_continuous(breaks = k_values) +
          source_scale() +
          labs(
            title = as.character(detail$species_label[[1L]]),
            subtitle = "Area represented in the top k ecotypes", x = "Top-k",
            y = expression("Population represented area (10"^6*" km"^2*")")
          ) + theme_manuscript + theme(plot.title = element_text(face = "bold.italic"))
        save_gg(
          p,
          file.path(figure_dir, "topk", paste0("population_", safe_name(species_name), ".png")),
          chart_width, 6.4
        )
      }
    }
  })

  # Keep the interactive coordinate query independent of plots and block arrays.
  population_inputs <- list2env(list(
    root = base_dir, ref_file = reference_file, species_names = focal_forest_species,
    periods = scenarios, modeled = modeled_zones, cutoff = dual_threshold,
    zone_names = stats::setNames(as.character(zone_palette$zone), zone_palette$zoneID)
  ), parent = baseenv())
  evalq({
    population_source_zones <- function(sp) {
      paths <- file.path(root, c(
        "future tree niche var/tables/population_projection_lookup_var.csv",
        "future tree niche dual suitability var/tables/dual_population_projection_lookup_var.csv",
        "assessment/collaborator_update_fast_v1/brief_population_sources.csv",
        "species_zone_population_long.csv", "data/species_zone_population_long.csv",
        "data/processed/species_zone_population_long.csv",
        "assessment/collaborator_update_fast_v1/completed_results/population_projection_lookup_var.csv"
      ))
      hit <- paths[file.exists(paths)]
      if (!length(hit)) stop("Missing the source-population lookup for ", sp, call. = FALSE)
      x <- data.table::fread(hit[1L], data.table = FALSE)
      spellings <- c(sp, species_names[[sp]], if (sp == "phylPub") "Phyllostachys pubescens")
      x <- x[x$Species %in% spellings, , drop = FALSE]
      if ("projected" %in% names(x)) {
        x <- x[tolower(as.character(x$projected)) %in% c("true", "1"), , drop = FALSE]
      }
      if ("source_zone" %in% names(x)) ids <- x$source_zone
      else if ("zoneID" %in% names(x)) ids <- x$zoneID
      else ids <- sub("^Zone", "", x$Zone)
      zones <- sort(unique(as.integer(ids[as.integer(ids) %in% modeled])))
      if (!length(zones)) stop("No eligible source ecotypes for ", sp, call. = FALSE)
      zones
    }

    existing_index_paths <- function(paths) {
      paths <- unique(chartr("\\", "/", as.character(paths)))
      paths <- paths[!is.na(paths) & nzchar(paths)]
      relative <- paths[!grepl("^([A-Za-z]:/|/)", paths)]
      # Indexes written on the original H: drive can refer to a moved checkout.
      moved <- grepl("/ecochina2/", paths, ignore.case = TRUE)
      rebased <- sub("^.*/ecochina2/", "", paths[moved], ignore.case = TRUE)
      rooted <- c(relative, rebased)
      paths <- unique(c(if (length(rooted)) file.path(root, rooted), paths[!paths %in% relative]))
      paths[file.exists(paths) & !dir.exists(paths)]
    }

    population_index <- function(sp, period) {
      tables <- file.path(root, "future tree niche dual suitability var", "tables",
                          c("dual_population_layer_index_var.csv", "dual_population_niche_area_var.csv"))
      tables <- c(tables, file.path(root, "population_species", "tables", "population_area.csv"))
      result <- list()
      for (file in tables[file.exists(tables)]) {
        x <- data.table::fread(file, data.table = FALSE)
        if (!all(c("method", "scenario", "Species", "source_zone") %in% names(x))) next
        spellings <- c(sp, species_names[[sp]], if (sp == "phylPub") "Phyllostachys pubescens")
        x <- x[x$method %in% "mf_var" & x$scenario %in% period & x$Species %in% spellings, , drop = FALSE]
        if (nrow(x)) result[[length(result) + 1L]] <- x
      }
      as.data.frame(data.table::rbindlist(result, use.names = TRUE, fill = TRUE))
    }

    population_score_stack <- function(sp, scenario, zones, reference) {
      if (!length(zones) || anyNA(zones) || is.unsorted(zones, strictly = TRUE)) {
        stop("Supply distinct source zone IDs in ascending order.", call. = FALSE)
      }
      directory <- file.path(root, "dual suit", "mf_var", scenario)
      direct <- file.path(directory, paste0("dual_suitability_zone", zones, ".tif"))
      alternate <- file.path(directory, paste0("dual_zone", zones, ".tif"))
      replace <- !file.exists(direct) & file.exists(alternate)
      direct[replace] <- alternate[replace]
      missing <- !file.exists(direct)
      index <- if (any(missing)) population_index(sp, scenario) else NULL

      layers <- vector("list", length(zones))
      for (i in seq_along(zones)) {
        layer <- NULL
        if (!missing[i]) {
          layer <- terra::rast(direct[i])
        } else {
          rows <- index[index$source_zone %in% zones[i], , drop = FALSE]
          paths <- existing_index_paths(c(rows$source_dual_raster, rows$dual_raster))
          if (length(paths)) {
            layer <- terra::rast(paths[1L])
          } else if (all(c("population_stack_file", "layer") %in% names(rows))) {
            # Script 6 can save an unranked stack indexed explicitly by source ID.
            for (j in seq_len(nrow(rows))) {
              paths <- existing_index_paths(rows$population_stack_file[j])
              if (!length(paths)) next
              input <- terra::rast(paths[1L])
              k <- rows$layer[j]
              if (!is.finite(k) || k < 1L || k != as.integer(k) || k > terra::nlyr(input)) {
                stop("Invalid population layer index for ", sp, " / ", scenario, " / Z", zones[i])
              }
              layer <- input[[as.integer(k)]]
              break
            }
          }
        }
        if (is.null(layer)) {
          stop("Missing source dual suitability for ", sp, " / ", scenario, " / Z", zones[i],
               ". Expected ", direct[i], " or the corresponding Script 6 source layer. ",
               "Ranked outputs alone cannot distinguish a zero score from missing data.", call. = FALSE)
        }
        if (terra::nlyr(layer) != 1L ||
            !terra::compareGeom(reference[[1L]], layer, stopOnError = FALSE)) {
          stop("Source dual raster must have one layer aligned to the reference grid: ",
               sp, " / ", scenario, " / Z", zones[i], call. = FALSE)
        }
        layers[[i]] <- layer
      }
      stack <- do.call(c, layers)
      names(stack) <- paste0("Z", zones)
      stack
    }

    # Query one WGS84 lon/lat at native resolution. Pass a vector of periods to
    # compare the same cell. Ranks are assigned only to suitable sources when
    # every eligible source has a finite score, as in the overlap analysis.
    eco_population_at <- function(species, lon, lat, scenario = "normal") {
      if (length(species) != 1L || is.na(species)) stop("Choose one focal species.")
      sp <- as.character(species)
      if (sp == "Phyllostachys pubescens") sp <- "Phyllostachys edulis"
      if (!(sp %in% names(species_names))) sp <- names(species_names)[match(sp, species_names)]
      if (is.na(sp)) stop("Focal species codes: ", paste(names(species_names), collapse = ", "))
      if (length(lon) != 1L || length(lat) != 1L || !is.numeric(lon) || !is.numeric(lat) ||
          !is.finite(lon) || !is.finite(lat) || abs(lon) > 180 || abs(lat) > 90) {
        stop("Supply one WGS84 longitude and latitude in decimal degrees.")
      }
      requested <- unique(as.character(scenario))
      if (!length(requested) || any(!requested %in% periods)) {
        stop("Choose from these periods: ", paste(periods, collapse = ", "))
      }
      reference <- terra::rast(ref_file)[[1L]]
      point <- terra::vect(matrix(c(lon, lat), nrow = 1L), type = "points", crs = "EPSG:4326")
      position <- terra::crds(terra::project(point, terra::crs(reference)))
      cell <- if (nrow(position) == 1L) terra::cellFromXY(reference, position)[1L] else NA_real_
      inside <- is.finite(cell) && is.finite(terra::extract(reference, cell)[[1L]][1L])
      zones <- population_source_zones(sp)
      answer <- lapply(requested, function(period) {
        score <- rep(NA_real_, length(zones))
        if (inside) {
          stack <- population_score_stack(sp, period, zones, reference)
          score <- as.numeric(unlist(terra::extract(stack, cell), use.names = FALSE))
          score[!is.finite(score)] <- NA_real_
        }
        suitable <- score >= cutoff
        status <- if (!inside) "outside_footprint" else if (all(is.na(score))) "no_scores" else
          if (anyNA(score)) "partial_scores" else "complete"
        ranked <- order(-score, zones, na.last = TRUE)
        ranks <- rep(NA_integer_, length(zones))
        if (status == "complete") {
          qualified <- ranked[suitable[ranked]]
          ranks[qualified] <- seq_along(qualified)
        }
        data.frame(Species = sp, scenario = period, lon = lon, lat = lat, cell = cell,
                   source_zone = zones, source_name = unname(zone_names[as.character(zones)]),
                   dual_suitability = score, suitable = suitable, rank = ranks, status = status)[ranked, ]
      })
      data.table::rbindlist(answer, use.names = TRUE)
    }
  }, envir = population_inputs)

  population_source_zones <- population_inputs$population_source_zones
  population_score_stack <- population_inputs$population_score_stack
  assign("eco_population_at", population_inputs$eco_population_at, envir = parent.env(environment()))

  # Compute areas on the native grid. The display sample affects maps and the
  # point-level ranking table only. Equal scores are ordered by source ID.
  compare_population_grids <- function(ref, normal, future, zones, sp, scenario, display_cells,
                                       ranked_sink = NULL, include_reference = FALSE) {
    k <- length(zones)
    if (!k || anyNA(zones) || any(zones <= 0 | zones != as.integer(zones)) ||
        is.unsorted(zones, strictly = TRUE) || terra::nlyr(ref) != 1L ||
        terra::nlyr(normal) != k || terra::nlyr(future) != k ||
        !terra::compareGeom(ref, normal[[1]], future[[1]], stopOnError = FALSE)) {
      stop("Expected aligned native grids with one score per source in increasing ID order: ", sp, " / ", scenario)
    }
    for (grid in list(normal, future)) {
      # terra's default geometric tolerance can accept shifts up to a fraction
      # of a cell. These native cell-by-cell comparisons require aligned centres.
      if (any(abs(as.vector(terra::ext(grid)) - as.vector(terra::ext(ref))) > min(terra::res(ref)) * 1e-6)) {
        stop("Shifted source raster grid: ", sp, " / ", scenario)
      }
    }
    zones <- as.integer(zones)
    codes <- c(0L, zones)  # zero is a complete cell with no suitable source
    ncols <- terra::ncol(ref)
    nrows <- terra::nrow(ref)
    if (!nzchar(terra::crs(ref))) stop("Missing raster CRS for area calculations.")
    input <- c(ref, normal, future)
    a_cols <- 1L + seq_len(k)
    b_cols <- 1L + k + seq_len(k)
    lonlat <- terra::is.lonlat(ref)
    if (lonlat) {
      # The original collaborator analysis measures one WGS84 cell at each latitude.
      one_col <- terra::rast(nrows = nrows, ncols = 1, xmin = terra::xmin(ref),
        xmax = terra::xmin(ref) + terra::res(ref)[1L], ymin = terra::ymin(ref),
        ymax = terra::ymax(ref), crs = terra::crs(ref))
      row_km2 <- as.numeric(terra::values(terra::cellSize(one_col, unit = "km")))
    } else {
      row_km2 <- NULL
      input <- c(input, terra::cellSize(ref, unit = "km", mask = FALSE, rcx = max(ncols, nrows)))
    }

    block_rows <- max(1L, min(64L, floor(2e6 / (ncols * terra::nlyr(input)))))
    display_cells <- sort(unique(display_cells[is.finite(display_cells)]))
    if (any(display_cells < 1 | display_cells > terra::ncell(ref) | display_cells != floor(display_cells))) {
      stop("Invalid native display-cell number.")
    }
    by_block <- split(display_cells, ceiling(terra::rowFromCell(ref, display_cells) / block_rows))
    rank_cols <- c("cell", "x", "y", "source_zone", "rank", "dual_suitability")
    empty_ranks <- data.table::data.table(cell = numeric(), x = numeric(), y = numeric(),
      source_zone = integer(), rank = integer(), dual_suitability = numeric())
    empty_display <- data.table::data.table(cell = numeric(), x = numeric(), y = numeric(),
      ref_complete = logical(), future_complete = logical(), from_zone = integer(), to_zone = integer(),
      n_suitable = integer(), top_score = numeric(), second_zone = integer(), second_score = numeric(),
      margin = numeric())
    tagged <- function(tab, period = scenario) {
      data.table::set(tab, j = "Species", value = rep(as.character(sp), nrow(tab)))
      data.table::set(tab, j = "scenario", value = rep(as.character(period), nrow(tab)))
      data.table::setcolorder(tab, c("Species", "scenario", setdiff(names(tab), c("Species", "scenario"))))
      tab
    }
    # Sum native pixel areas by compact integer group index. Keep empty groups zero.
    group_area <- function(id, area, n) {
      out <- numeric(n)
      if (length(id)) {
        sums <- rowsum(area, id, reorder = FALSE)
        out[as.integer(rownames(sums))] <- sums[, 1L]
      }
      out
    }
    # Retain complete-overlap area by observed landscape type. A separate
    # native-grid summary records the identities and actual scores of ranks 1/2.
    empty_regions <- data.table::data.table(reference_zone = integer(), n_suitable = integer(),
      area_km2 = numeric())
    empty_pairs <- data.table::data.table(reference_zone = integer(), top_zone = integer(),
      second_zone = integer(), area_km2 = numeric(), score1_sum = numeric(), score2_sum = numeric())
    region_block <- function(ref_zone, known, count, win, runner, best, second, area) {
      hit <- which(known & count >= 2L)
      if (!length(hit)) return(list(count = empty_regions, pairs = empty_pairs))
      ref_zone <- ref_zone[hit]
      if (any(ref_zone != floor(ref_zone))) stop("Reference map contains a noninteger ecotype ID.")
      km <- area[hit]
      width <- k + 1L
      sums <- rowsum(km, ref_zone * width + count[hit], reorder = FALSE)
      id <- as.numeric(rownames(sums))
      by_count <- data.table::data.table(reference_zone = as.integer(id %/% width),
        n_suitable = as.integer(id %% width), area_km2 = sums[, 1L])
      pair_id <- (ref_zone * width + win[hit]) * width + runner[hit]
      sums <- rowsum(cbind(km, km * best[hit], km * second[hit]), pair_id, reorder = FALSE)
      id <- as.numeric(rownames(sums))
      by_pair <- data.table::data.table(reference_zone = as.integer(id %/% (width * width)),
        top_zone = codes[1L + (id %/% width) %% width], second_zone = codes[1L + id %% width],
        area_km2 = sums[, 1L], score1_sum = sums[, 2L], score2_sum = sums[, 3L])
      list(count = by_count, pairs = by_pair)
    }
    collect_regions <- function(blocks, period) {
      counts <- data.table::rbindlist(lapply(blocks, `[[`, "count"))[
        , .(area_km2 = sum(area_km2)), by = .(reference_zone, n_suitable)]
      pairs <- data.table::rbindlist(lapply(blocks, `[[`, "pairs"))[
        , .(area_km2 = sum(area_km2), mean_top_score = sum(score1_sum) / sum(area_km2),
            mean_second_score = sum(score2_sum) / sum(area_km2)), by = .(reference_zone, top_zone, second_zone)]
      pairs[, mean_margin := mean_top_score - mean_second_score]
      data.table::setorderv(counts, c("reference_zone", "n_suitable"))
      data.table::setorderv(pairs, c("reference_zone", "area_km2", "top_zone", "second_zone"), c(1L,-1L,1L,1L))
      list(regions = tagged(counts, period), region_pairs = tagged(pairs, period))
    }
    # Extract all suitable alternatives at the sampled overlap cells. This list
    # preserves ties and scores for sources ranked below the runner-up.
    sample_view <- function(cells, local_rows, scores, score_cols, valid_before, valid_now,
                            win_before, win_now, count, best) {
      pair <- terra::xyFromCell(ref, cells)
      d <- data.table::data.table(cell = cells, x = pair[, 1L], y = pair[, 2L],
        ref_complete = valid_before[local_rows], future_complete = valid_now[local_rows],
        from_zone = codes[1L + win_before[local_rows]], to_zone = codes[1L + win_now[local_rows]],
        n_suitable = count[local_rows], top_score = best[local_rows],
        second_zone = NA_integer_, second_score = NA_real_, margin = NA_real_)
      d[ref_complete == FALSE, from_zone := NA_integer_]
      d[future_complete == FALSE, `:=`(to_zone = NA_integer_, n_suitable = NA_integer_)]
      d[is.na(to_zone) | to_zone == 0L, top_score := NA_real_]
      sel <- which(d$n_suitable >= 2L)
      r <- data.table::copy(empty_ranks)
      if (length(sel)) {
        m <- scores[local_rows[sel], score_cols, drop = FALSE]
        at <- which(m >= dual_threshold, arr.ind = TRUE)
        j <- sel[at[, 1L]]
        r <- data.table::data.table(cell = cells[j], x = d$x[j], y = d$y[j],
          source_zone = zones[at[, 2L]], dual_suitability = m[at])
        data.table::setorderv(r, c("cell", "dual_suitability", "source_zone"), c(1L, -1L, 1L))
        r[, rank := seq_len(.N), by = cell]
        data.table::setcolorder(r, rank_cols)
        second <- r[rank == 2L]
        d[second, on = "cell", `:=`(second_score = i.dual_suitability,
          second_zone = i.source_zone, margin = top_score - i.dual_suitability)]
      }
      list(display = d, ranks = r)
    }
    cols <- c("paired_area_km2", "gain_km2", "loss_km2", "retained_km2",
              "weighted_normal", "weighted_future")
    totals <- matrix(0, k, length(cols), dimnames = list(NULL, cols))
    cover <- c(footprint_km2 = 0, normal_complete_km2 = 0, future_complete_km2 = 0, paired_complete_km2 = 0)
    transition_area <- numeric((k + 1L)^2)
    switch_area <- numeric(4L * k^2)
    overlap_future <- overlap_normal <- numeric(k + 1L)
    samples <- samples_normal <- list(empty_display)
    details <- details_normal <- list(empty_ranks)
    reg_future <- reg_normal <- list(list(count = empty_regions, pairs = empty_pairs))

    terra::readStart(input)
    on.exit(terra::readStop(input), add = TRUE)
    starts <- seq.int(1L, nrows, by = block_rows)
    for (block in seq_along(starts)) {
      start <- starts[block]
      nr <- min(block_rows, nrows - start + 1L)
      values <- terra::readValues(input, row = start, nrows = nr, mat = TRUE)
      area <- if (is.null(row_km2)) values[, terra::nlyr(input)] else
        rep(row_km2[seq.int(start, length.out = nr)], each = ncols)
      inside <- is.finite(values[, 1L])
      display_ids <- by_block[[as.character(block)]]
      if (!any(inside) && !length(display_ids)) next
      if (any(inside & (!is.finite(area) | area <= 0))) stop("Undefined area within reference footprint.")
      n <- nrow(values)
      ok_a <- ok_b <- inside
      win_a <- win_b <- count_b <- runner_b <- integer(n)
      best_a <- best_b <- second_b <- rep(-Inf, n)
      if (include_reference) {
        count_a <- runner_a <- integer(n)
        second_a <- rep(-Inf, n)
      }
      for (j in seq_len(k)) {
        a <- values[, a_cols[j]]
        b <- values[, b_cols[j]]
        a_known <- inside & is.finite(a)
        b_known <- inside & is.finite(b)
        if (any(a_known & (a < 0 | a > 1)) || any(b_known & (b < 0 | b > 1))) {
          stop("Dual suitability outside [0, 1] for ", sp, " / Z", zones[j], " / ", scenario)
        }
        ok_a <- ok_a & a_known
        ok_b <- ok_b & b_known
        paired <- a_known & b_known
        a_suitable <- a_known & a >= dual_threshold
        b_suitable <- b_known & b >= dual_threshold
        aa <- area[paired]
        totals[j, ] <- totals[j, ] + c(sum(aa),
          sum(area[paired & !a_suitable & b_suitable]), sum(area[paired & a_suitable & !b_suitable]),
          sum(area[a_suitable & b_suitable]), sum(aa * a[paired]), sum(aa * b[paired]))
        better <- which(a_suitable & a > best_a)
        if (include_reference) {
          # Equality with the incumbent winner can still improve rank 2.
          next_best <- which(a_suitable & a <= best_a & a > second_a)
          runner_a[better] <- win_a[better]
          second_a[better] <- best_a[better]
          runner_a[next_best] <- j
          second_a[next_best] <- a[next_best]
        }
        win_a[better] <- j
        best_a[better] <- a[better]
        better <- which(b_suitable & b > best_b)
        next_best <- which(b_suitable & b <= best_b & b > second_b)
        runner_b[better] <- win_b[better]
        second_b[better] <- best_b[better]
        runner_b[next_best] <- j
        second_b[next_best] <- b[next_best]
        win_b[better] <- j
        best_b[better] <- b[better]
        count_b <- count_b + b_suitable
        if (include_reference) count_a <- count_a + a_suitable
      }
      common <- ok_a & ok_b
      cover <- cover + c(sum(area[inside]), sum(area[ok_a]), sum(area[ok_b]), sum(area[common]))
      pair_id <- 1L + win_a[common] * (k + 1L) + win_b[common]
      transition_area <- transition_area + group_area(pair_id, area[common], length(transition_area))
      # A change of leader can occur while both populations remain suitable.
      # Revisit the old winner in the future and the new winner in the reference.
      switched <- which(common & win_a > 0L & win_b > 0L & win_a != win_b)
      if (length(switched)) {
        before <- win_a[switched]
        after <- win_b[switched]
        former_still_suitable <- values[cbind(switched, b_cols[before])] >= dual_threshold
        new_previously_suitable <- values[cbind(switched, a_cols[after])] >= dual_threshold
        pair <- (before - 1L) * k + after - 1L
        status_id <- 1L + 4L * pair + 2L * former_still_suitable + new_previously_suitable
        switch_area <- switch_area + group_area(status_id, area[switched], length(switch_area))
      }
      overlap_future <- overlap_future + group_area(1L + count_b[ok_b], area[ok_b], k + 1L)
      reg_future[[length(reg_future) + 1L]] <- region_block(values[, 1L], ok_b, count_b,
        win_b, runner_b, best_b, second_b, area)
      if (include_reference) {
        overlap_normal <- overlap_normal + group_area(1L + count_a[ok_a], area[ok_a], k + 1L)
        reg_normal[[length(reg_normal) + 1L]] <- region_block(values[, 1L], ok_a, count_a,
          win_a, runner_a, best_a, second_a, area)
      }
      if (length(display_ids)) {
        local_rows <- as.integer(display_ids - as.double(start - 1L) * ncols)
        view <- sample_view(display_ids, local_rows, values, b_cols, ok_a, ok_b, win_a, win_b, count_b, best_b)
        samples[[length(samples) + 1L]] <- view$display
        if (nrow(view$ranks)) {
          if (is.null(ranked_sink)) details[[length(details) + 1L]] <- view$ranks else ranked_sink(tagged(view$ranks))
        }
        if (include_reference) {
          base_view <- sample_view(display_ids, local_rows, values, a_cols, ok_a, ok_a, win_a, win_a, count_a, best_a)
          samples_normal[[length(samples_normal) + 1L]] <- base_view$display
          details_normal[[length(details_normal) + 1L]] <- base_view$ranks
        }
      }
    }
    population <- data.table::as.data.table(totals)
    population[, `:=`(source_zone = zones, normal_suitable_km2 = retained_km2 + loss_km2,
      future_suitable_km2 = retained_km2 + gain_km2, net_km2 = gain_km2 - loss_km2,
      mean_normal = data.table::fifelse(paired_area_km2 > 0, weighted_normal / paired_area_km2, NA_real_),
      mean_future = data.table::fifelse(paired_area_km2 > 0, weighted_future / paired_area_km2, NA_real_))]
    population[, `:=`(mean_change = mean_future - mean_normal, weighted_normal = NULL, weighted_future = NULL)]
    data.table::setcolorder(population, c("source_zone", "paired_area_km2", "normal_suitable_km2",
      "future_suitable_km2", "gain_km2", "loss_km2", "retained_km2", "net_km2",
      "mean_normal", "mean_future", "mean_change"))
    indices <- which(transition_area > 0) - 1L
    transitions <- data.table::data.table(from_zone = codes[1L + indices %/% (k + 1L)],
      to_zone = codes[1L + indices %% (k + 1L)], area_km2 = transition_area[1L + indices])
    idx <- which(switch_area > 0) - 1L
    pair <- idx %/% 4L
    switch_status <- data.table::data.table(from_zone = zones[1L + pair %/% k],
      to_zone = zones[1L + pair %% k], former_still_suitable = (idx %% 4L) >= 2L,
      new_previously_suitable = (idx %% 2L) == 1L, area_km2 = switch_area[1L + idx])
    overlap_table <- function(a) data.table::data.table(n_suitable = 0:k, area_km2 = a)
    result <- list(lonlat = lonlat, population = tagged(population), transitions = tagged(transitions),
      switch_status = tagged(switch_status),
      overlap = tagged(overlap_table(overlap_future)), coverage = tagged(data.table::as.data.table(as.list(cover))),
      display = tagged(data.table::rbindlist(samples)), ranks = tagged(data.table::rbindlist(details)))
    result <- c(result, collect_regions(reg_future, scenario))
    if (include_reference) {
      result$reference <- c(list(lonlat = lonlat, overlap = tagged(overlap_table(overlap_normal), "normal"),
        display = tagged(data.table::rbindlist(samples_normal), "normal"),
        ranks = tagged(data.table::rbindlist(details_normal), "normal")), collect_regions(reg_normal, "normal"))
    }
    result
  }

  # Atlas pages use points and inches at the intended manuscript width.
  atlas_panel <- function() {
    par(mar = rep(0, 4), xaxs = "i", yaxs = "i", cex = 1, family = "sans")
    plot.new()
    pin <- par("pin")
    plot.window(c(0, pin[1L]), c(0, pin[2L]))
    pin
  }

  atlas_text <- function(x, y, label, pt = 9, font = 1, adj = c(0, 0.5), ...) {
    text(x, y, gsub("\u2013", "-", label, fixed = TRUE), adj = adj, font = font, cex = pt / par("ps"), ...)
  }

  atlas_header <- function(title, sp, scenario) {
    pin <- atlas_panel()
    latin <- unname(focal_forest_species[sp])
    atlas_text(0.12, pin[2L] - 0.19, title, 14, 2)
    atlas_text(0.12, pin[2L] - 0.46, latin, 10, 3)
    x <- 0.22 + strwidth(latin, units = "inches", cex = 10 / par("ps"), font = 3)
    atlas_text(x, pin[2L] - 0.46, paste("|", scenario_label(scenario)), 10)
  }

  atlas_notes <- function(lines) {
    pin <- atlas_panel()
    for (i in seq_along(lines)) atlas_text(0.12, pin[2L] - 0.13 - (i - 1L) * 0.19, lines[i], 8.5)
  }

  atlas_chips <- function(zones, y, width) {
    step <- (width - 0.24) / 10
    for (i in seq_along(zones)) {
      x <- 0.13 + ((i - 1L) %% 10L) * step
      row_y <- y - ((i - 1L) %/% 10L) * 0.21
      rect(x, row_y - 0.044, x + 0.10, row_y + 0.044,
           col = unname(zone_colors[as.character(zones[i])]), border = "#666666")
      atlas_text(x + 0.14, row_y, paste0("Z", zones[i]), 8)
    }
  }

  # Preserve the exact centre sample in the PDF; polygons for individual
  # pixels greatly inflate manuscript files. y runs north to south in the image.
  atlas_grid <- function(display, lonlat) {
    x <- sort(unique(display$x[is.finite(display$x)]))
    y <- sort(unique(display$y[is.finite(display$y)]), decreasing = TRUE)
    if (!length(x) || !length(y)) return(NULL)
    dx <- if (length(x) > 1L) median(diff(x)) else 1
    dy <- if (length(y) > 1L) -median(diff(y)) else dx
    list(x = range(x) + c(-0.5, 0.5) * dx, y = range(y) + c(-0.5, 0.5) * dy,
         nx = length(x), ny = length(y), lonlat = isTRUE(lonlat),
         index = cbind(match(display$y, y), match(display$x, x)))
  }

  atlas_map <- function(grid, fills, title, sites = NULL) {
    par(mai = c(0.24, 0.30, 0.29, 0.08), cex = 1, xaxs = "i", yaxs = "i",
        mgp = c(1.4, 0.22, 0), tcl = -0.18, family = "sans")
    plot.new()
    title(main = title, line = 0.42, cex.main = 10 / par("ps"))
    if (is.null(grid)) return(invisible(NULL))
    colours <- matrix("#DADADA", grid$ny, grid$nx)
    take <- complete.cases(grid$index) & !is.na(fills)
    colours[grid$index[take, , drop = FALSE]] <- fills[take]
    aspect <- if (grid$lonlat) 1 / max(0.1, cos(mean(grid$y) * pi / 180)) else 1
    plot.window(grid$x, grid$y, asp = aspect)
    rasterImage(as.raster(colours), grid$x[1L], grid$y[1L], grid$x[2L], grid$y[2L],
                interpolate = FALSE)
    for (side in 1:2) {
      bounds <- if (side == 1L) grid$x else grid$y
      ticks <- pretty(bounds, n = 3)
      ticks <- ticks[ticks >= bounds[1L] & ticks <= bounds[2L]]
      axis(side, at = ticks, las = 1, cex.axis = 7.5 / par("ps"), col = "grey65",
           col.axis = "grey25")
    }
    if (!is.null(sites) && nrow(sites)) {
      points(sites$x, sites$y, pch = 21, bg = "white", col = "#242424", cex = 1.58, lwd = 1)
      text(sites$x, sites$y, sites$marker, cex = 8 / par("ps"), font = 2)
    }
  }

  atlas_number <- function(x) {
    vapply(x, function(y) {
      if (!is.finite(y)) return("NA")
      formatC(y, format = "f", digits = if (abs(y) > 0 && abs(y) < 1) 2 else 0, big.mark = ",")
    }, character(1L))
  }

  draw_population_response <- function(sp, scenario, result) {
    pop <- data.table::copy(result$population)
    pop[, net := gain_km2 - loss_km2]
    data.table::setorder(pop, -net, source_zone)
    y <- rev(seq_len(nrow(pop)))
    col <- unname(zone_colors[as.character(pop$source_zone)])
    limits <- c(0.45, max(1L, nrow(pop)) + 0.55)
    layout(matrix(c(1, 1, 2, 3, 4, 4), 3, 2, byrow = TRUE),
           widths = c(1.16, 1), heights = c(0.67, 6.45, 0.86))
    atlas_header("Suitable area and mean dual suitability", sp, scenario)
    par(mai = c(0.62, 0.51, 0.43, 0.10), cex = 1, mgp = c(1.9, 0.43, 0), tcl = -0.24,
        xaxs = "i", yaxs = "i")
    km <- 1000
    extent <- max(c(1 / km, pop$gain_km2 / km, pop$loss_km2 / km), na.rm = TRUE)
    plot.new()
    plot.window(c(-extent, extent) * 1.08, limits)
    abline(v = 0, col = "grey50", lwd = 0.8)
    observed <- which(is.finite(pop$paired_area_km2) & pop$paired_area_km2 > 0)
    for (i in observed) {
      rect(-pop$loss_km2[i] / km, y[i] - 0.20, pop$gain_km2[i] / km, y[i] + 0.20,
           col = col[i], border = "#505050", lwd = 0.4)
      points(pop$net[i] / km, y[i], pch = 23, bg = "#161616", col = "white", cex = 0.82, lwd = 0.5)
    }
    axis(1, cex.axis = 8.5 / par("ps"), las = 1)
    axis(2, at = y, labels = paste0("Z", pop$source_zone), las = 1, tick = FALSE,
         cex.axis = 8.5 / par("ps"))
    title(main = "Area gained and lost", line = 1.0, cex.main = 11 / par("ps"))
    mtext("Area (thousand km²)", side = 1, line = 1.78, cex = 9 / par("ps"))
    par(mai = c(0.62, 0.36, 0.43, 0.16))
    plot.new()
    means <- c(pop$mean_normal, pop$mean_future)
    scored <- means[is.finite(means)]
    span <- if (length(scored)) range(scored) else c(0, 1)
    padding <- max(0.025, 0.08 * diff(span))
    span <- c(max(0, span[1L] - padding), min(1, span[2L] + padding))
    ticks <- pretty(span, n = 4)
    plot.window(span, limits)
    abline(v = ticks, col = "grey92")
    segments(pop$mean_normal, y, pop$mean_future, y, col = "#777777", lwd = 1.4)
    points(pop$mean_normal, y, pch = 21, cex = 1.15, bg = "white", col = "#333333")
    points(pop$mean_future, y, pch = 21, cex = 0.78, bg = col, col = "#333333")
    axis(1, at = ticks, cex.axis = 8.5 / par("ps"), las = 1)
    axis(2, at = y, labels = paste0("Z", pop$source_zone), las = 1,
         tick = FALSE, cex.axis = 8 / par("ps"))
    title(main = "Mean score", line = 1.0, cex.main = 11 / par("ps"))
    mtext("Dual suitability", side = 1, line = 1.78, cex = 9 / par("ps"))
    atlas_notes(c("Bars extend left for loss and right for gain across the 0.40 threshold. Diamonds show net change.",
                  "Open circles show 1961–1990. Filled circles show the projected period.",
                  "Areas and area-weighted means use cells scored in both periods for each source."))
  }

  draw_population_transitions <- function(sp, scenario, result) {
    d <- result$display
    grid <- atlas_grid(d, result$lonlat)
    zones <- sort(unique(result$population$source_zone))
    both <- is.finite(d$from_zone) & is.finite(d$to_zone)
    changed <- both & d$from_zone != d$to_zone
    map_fills <- function(z) {
      value <- rep("#DADADA", nrow(d))
      value[both] <- "white"
      value[changed & z == 0L] <- "#3D3D3D"
      ids <- changed & z > 0L
      value[ids] <- unname(zone_colors[as.character(z[ids])])
      value
    }
    layout(matrix(c(1, 1, 2, 3, 4, 4, 5, 5, 6, 6), ncol = 2, byrow = TRUE),
           heights = c(0.64, 2.69, 0.89, 3.25, 0.85))
    atlas_header("Changes in the highest-scoring suitable source", sp, scenario)
    atlas_map(grid, map_fills(d$from_zone), "Reference leader at changed cells")
    atlas_map(grid, map_fills(d$to_zone), "Projected leader at the same cells")
    pin <- atlas_panel()
    atlas_chips(zones, pin[2L] - 0.13, pin[1L])
    atlas_text(0.12, 0.12, "White = unchanged. Charcoal = no suitable source. Grey = incomplete scores or outside footprint.", 8.4)
    trans <- result$transitions
    changes <- trans[from_zone > 0L & to_zone > 0L & from_zone != to_zone & area_km2 > 0]
    data.table::setorder(changes, -area_km2, from_zone, to_zone)
    changes <- head(changes, 8L)
    par(mai = c(0.40, 0.98, 0.43, 0.57), cex = 1, mgp = c(1.55, 0.27, 0), tcl = -0.18)
    plot.new()
    if (nrow(changes)) {
      y <- rev(seq_len(nrow(changes)))
      top <- max(changes$area_km2)
      plot.window(c(0, top * 1.19), c(0.45, nrow(changes) + 0.55), xaxs = "i", yaxs = "i")
      rect(0, y - 0.23, changes$area_km2, y + 0.23,
           col = unname(zone_colors[as.character(changes$to_zone)]), border = "grey40", lwd = 0.45)
      axis(2, at = y, labels = paste0("Z", changes$from_zone, " to Z", changes$to_zone),
           las = 1, tick = FALSE, cex.axis = 8.5 / par("ps"))
      text(changes$area_km2 + top * 0.014, y, atlas_number(changes$area_km2),
           adj = c(0, 0.5), cex = 8.5 / par("ps"), xpd = NA)
      axis(1, cex.axis = 8 / par("ps"))
      mtext("Area (km²)", 1, line = 1.28, cex = 9 / par("ps"))
    } else {
      plot.window(0:1, 0:1)
      text(0.50, 0.50, "No switch between two suitable sources in the paired data.", cex = 9 / par("ps"))
    }
    title(main = "Largest switches between suitable sources", line = 1, cex.main = 11 / par("ps"))
    gained <- trans[from_zone == 0L & to_zone > 0L, sum(area_km2)]
    lost <- trans[from_zone > 0L & to_zone == 0L, sum(area_km2)]
    retained_note <- NULL
    if (!is.null(result$switch_status)) {
      switches <- result$switch_status[from_zone > 0L & to_zone > 0L & from_zone != to_zone]
      switch_area <- sum(switches$area_km2)
      if (switch_area > 0) {
        retained <- switches[former_still_suitable == TRUE, sum(area_km2)]
        retained_note <- paste0("The former leader remained suitable on ", atlas_number(retained),
          " km² (", formatC(100 * retained / switch_area, digits = 1, format = "f"), "% of source-switch area).")
      }
    }
    atlas_notes(c(paste0("Across all sources, ", atlas_number(gained), " km² became suitable and ",
                         atlas_number(lost), " km² became unsuitable."), retained_note,
                  "Maps compare the highest score at or above 0.40. Ties use the lower source ID.",
                  "Areas use full-resolution cells with every eligible source scored in both periods."))
  }

  draw_population_overlap <- function(sp, scenario, result) {
    d <- result$display
    grid <- atlas_grid(d, result$lonlat)
    zones <- if (is.null(result$population)) population_source_zones(sp) else result$population$source_zone
    zones <- sort(unique(zones))
    levels <- c("0", "1", "2", "3–4", "5–7", "8+")
    palette <- c("white", "#F7E7AC", "#A2D8D0", "#57A9AC", "#246883", "#233B65")
    band <- cut(d$n_suitable, c(-Inf, 0, 1, 2, 4, 7, Inf), labels = FALSE)
    second_fill <- rep("#DADADA", nrow(d))
    second_fill[is.finite(d$n_suitable)] <- "white"
    multiple <- is.finite(d$n_suitable) & d$n_suitable >= 2L
    second_fill[multiple] <- unname(zone_colors[as.character(d$second_zone[multiple])])

    # Choose distinct examples deterministically from the actual display grid.
    candidates <- data.table::copy(d[multiple])
    sites <- candidates[0L]
    if (nrow(candidates)) {
      first <- candidates[order(-n_suitable, cell)][1L]
      sites <- first
      remaining <- candidates[cell != first$cell]
      if (nrow(remaining)) {
        remaining[, distance := (x - first$x)^2 + (y - first$y)^2]
        far <- remaining[distance >= median(distance)]
        second <- far[order(margin, cell)][1L]
        sites <- data.table::rbindlist(list(first, second[, names(first), with = FALSE]))
      }
    }
    sites[, marker := head(c("A", "B"), .N)]
    overlap <- result$overlap
    valid_area <- sum(overlap$area_km2)
    shared <- overlap[n_suitable >= 2L, sum(area_km2)]
    layout(matrix(c(1, 1, 2, 3, 4, 4, 5, 6, 7, 7), ncol = 2, byrow = TRUE),
           heights = c(0.64, 2.64, 1.04, 3.50, 0.90))
    atlas_header("Shared suitable habitat and source rankings", sp, scenario)
    atlas_map(grid, palette[band], "Number of suitable sources", sites)
    atlas_map(grid, second_fill, "Second-ranked suitable source", sites)
    pin <- atlas_panel()
    atlas_text(0.12, pin[2L] - 0.11, "Count", 8.5, 2)
    for (i in seq_along(palette)) {
      x <- 0.70 + (i - 1L) * 0.58
      y <- pin[2L] - 0.11
      rect(x, y - 0.044, x + 0.10, y + 0.044, col = palette[i], border = "grey40")
      atlas_text(x + 0.14, y, levels[i], 8)
    }
    atlas_chips(zones, pin[2L] - 0.34, pin[1L])
    area_label <- if (valid_area > 0) {
      paste0("At least two sources were suitable across ", atlas_number(shared), " km² (",
             formatC(100 * shared / valid_area, digits = 1, format = "f"), "% of the complete area).")
    } else "No cells had complete scores for all eligible sources."
    atlas_text(0.12, 0.13, area_label, 9)

    for (j in 1:2) {
      par(mai = c(0.43, 0.70, 0.53, 0.15), cex = 1, mgp = c(1.5, 0.33, 0), tcl = -0.18)
      plot.new()
      if (nrow(sites) < j) {
        plot.window(0:1, 0:1)
        text(0.50, 0.55, if (j == 1L) "No displayed cell has two suitable sources."
             else "No second overlap location on the display grid.", cex = 8 / par("ps"))
        next
      }
      row <- sites[j]
      id <- row$cell[[1L]]
      ranks <- result$ranks[cell == id][order(rank)]
      y <- rev(seq_len(nrow(ranks)))
      plot.window(c(0.382, 1.16), c(0.45, nrow(ranks) + 0.55), xaxs = "i", yaxs = "i")
      abline(v = c(0.4, 0.6, 0.8, 1.0), col = "grey90")
      segments(0.4, y, ranks$dual_suitability, y, col = "grey70", lwd = 1.2)
      points(ranks$dual_suitability, y, pch = 21, bg = unname(zone_colors[as.character(ranks$source_zone)]),
             col = "grey30", cex = 0.85, lwd = 0.55)
      text(ranks$dual_suitability + 0.025, y, sprintf("%.3f", ranks$dual_suitability),
           adj = c(0, 0.5), cex = 8 / par("ps"))
      axis(1, at = seq(0.4, 1, 0.2), cex.axis = 8 / par("ps"))
      axis(2, at = y, labels = paste0(ranks$rank, ". Z", ranks$source_zone),
           las = 1, tick = FALSE, cex.axis = 8 / par("ps"))
      title(main = paste0(row$marker, "   ", if (j == 1L) "Highest source count" else "Closest leading scores"),
            line = 1.4, cex.main = 10 / par("ps"))
      coords <- if (isTRUE(result$lonlat)) {
        sprintf("%.2f°%s, %.2f°%s", abs(row$x), if (row$x >= 0) "E" else "W",
                abs(row$y), if (row$y >= 0) "N" else "S")
      } else sprintf("x %.2f, y %.2f", row$x, row$y)
      mtext(coords, side = 3, line = 0.25, cex = 8.4 / par("ps"))
      mtext("Dual suitability", 1, line = 1.42, cex = 9 / par("ps"))
    }
    atlas_notes(c("Ranks include all sources scoring at least 0.40. Equal scores are ordered by source ID.",
                  "White on the right means fewer than two suitable sources. Grey marks incomplete data or outside.",
                  "A has the most suitable sources. B has the smallest top-two gap in the farther half of sampled",
                  "overlap cells from A (grid coordinates). Tied example locations use the lowest cell ID."))
    invisible(NULL)
  }

  draw_population_comparison <- function(sp, scenario, result) {
    draw_population_response(sp, scenario, result)
    draw_population_transitions(sp, scenario, result)
    draw_population_overlap(sp, scenario, result)
    invisible(NULL)
  }

  # Publishable marginal summaries from the full-resolution collaborator tables.
  write_population_overview <- function() {
    brief <- file.path(base_dir, "assessment", "collaborator_update_fast_v1")
    periods <- c("normal", "2071-2100SSP585")
    focal <- names(focal_forest_species)
    read_area <- function(file) {
      x <- read_required(file.path(brief, file))
      x <- x[method == "mf_var" & suitability_threshold == dual_threshold &
               Species %in% focal & scenario %in% periods]
      if (!setequal(x$Species, focal) ||
          any(!is.finite(x$suitable_area_km2) | x$suitable_area_km2 < 0)) {
        stop("Missing or invalid focal-species areas in ", file)
      }
      x[, period := factor(scenario, levels = periods, labels = c("reference", "future"))]
      x
    }
    pops <- read_area("brief_population_niche.csv")
    union <- read_area("brief_continuous_species_niche.csv")
    if (anyDuplicated(pops, by = c("Species", "source_zone", "period")) ||
        anyDuplicated(union, by = c("Species", "period")) || nrow(union) != 2L * length(focal)) {
      stop("Expected one area per source or species and period in the collaborator tables.")
    }
    by_source <- dcast(pops, Species + source_zone ~ period, value.var = "suitable_area_km2")
    by_source[, change := (future - reference) / 1e6]
    totals <- pops[, .(sum_area = sum(suitable_area_km2), n_sources = .N), by = .(Species, period)]
    totals <- merge(union[, .(Species, period, suitable_area_km2, populations_projected)],
                    totals, by = c("Species", "period"), all.x = TRUE)
    if (anyNA(by_source$change) || anyNA(totals$n_sources) ||
        any(totals$n_sources != totals$populations_projected) ||
        any(totals$sum_area + 1e-6 < totals$suitable_area_km2) ||
        any(totals$sum_area > totals$n_sources * totals$suitable_area_km2 + 1e-6)) {
      stop("Source and species union areas do not reconcile for the population overview.")
    }
    # The sum counts a suitable cell once per suitable source. Dividing by the
    # area of the union gives the area-weighted mean count inside that union.
    totals[, multiplicity := fifelse(suitable_area_km2 > 0, sum_area / suitable_area_km2, NA_real_)]
    zone_levels <- sort(unique(by_source$source_zone))
    y_scale <- function() {
      scale_y_discrete(limits = rev(focal), labels = function(ids) unname(focal_forest_species[ids]),
                       drop = FALSE, expand = expansion(add = 0.5))
    }
    base <- theme_manuscript + theme(
      panel.border = element_blank(), panel.grid = element_blank(),
      axis.ticks = element_blank(), axis.text.y = element_text(face = "italic"),
      plot.title = element_text(size = 11, face = "bold", margin = margin(b = 5))
    )
    span <- max(abs(by_source$change))
    if (!span) span <- 0.1
    heat <- ggplot(by_source, aes(factor(source_zone, levels = zone_levels), Species)) +
      geom_tile(aes(fill = change), width = 0.94, height = 0.88, colour = "grey62", linewidth = 0.16) +
      scale_x_discrete(labels = function(ids) paste0("Z", ids), expand = expansion(add = 0.5)) + y_scale() +
      scale_fill_gradient2(low = "#A63D16", mid = "#FAF1D5", high = "#007A74",
        limits = c(-span, span), name = expression("Net change (million km"^2*")"),
        guide = guide_colourbar(barwidth = grid::unit(48, "mm"), barheight = grid::unit(2.8, "mm"))) +
      labs(title = "a   Net change in suitable area by source ecotype", x = NULL, y = NULL,
           caption = "Future area minus reference area at dual suitability ≥ 0.40. Blank cells indicate ineligible sources.") +
      base + theme(axis.text.x = element_text(size = 8.3, angle = 90, hjust = 1, vjust = 0.5),
                   plot.caption = element_text(margin = margin(t = 1)))
    ends <- dcast(totals, Species ~ period, value.var = "multiplicity")
    paired <- ends[is.finite(reference) & is.finite(future)]
    points <- totals[is.finite(multiplicity)]
    missing_note <- if (!nrow(points) || anyNA(totals$multiplicity)) {
      "\nA missing endpoint indicates zero species-suitable area in that period."
    } else ""
    counts <- ggplot() +
      geom_segment(data = paired, aes(x = reference, xend = future, y = Species, yend = Species),
                   colour = "#647380", linewidth = 0.7) +
      geom_point(data = points, aes(multiplicity, Species, fill = period), shape = 21,
                 size = 2.9, colour = "#173B4F", stroke = 0.75) +
      scale_fill_manual(name = NULL, limits = c("reference", "future"), drop = FALSE,
                        values = c(reference = "white", future = "#173B4F"),
                        labels = c("1961–1990", "2071–2100 SSP585")) +
      scale_x_continuous(breaks = scales::breaks_pretty(n = 6), expand = expansion(mult = 0.06)) +
      expand_limits(x = 1) + y_scale() +
      labs(title = "b   Simultaneously suitable sources within the species niche",
           x = "Mean number of suitable source populations", y = NULL,
           caption = paste0("Each location is weighted by its area. The mean includes locations with ≥ 1 suitable source.",
                            missing_note)) +
      base + theme(panel.grid.major.x = element_line(colour = "grey89", linewidth = 0.25),
                   legend.key.width = grid::unit(5, "mm"))
    overview <- (heat / counts) + plot_layout(heights = c(1, 1.05)) +
      plot_annotation(title = "Source-population niches under late-century SSP585",
                      theme = theme_manuscript + theme(plot.margin = margin(3, 3, 3, 3)))
    save_gg(overview, file.path(figure_dir, "niche", "population_dynamics_overview.png"),
            chart_width, 7.05)
  }

  run_figure("population_dynamics_overview", write_population_overview())

  # Results are published one species at a time. Unrelated files in the output
  # directory are preserved. On a locked destination, restore the prior files.
  publish_dynamics_files <- function(staged, destination) {
    files <- list.files(staged)
    if (!length(files) || any(file.size(file.path(staged, files)) <= 0)) {
      stop("A population analysis output is missing or empty: ", destination)
    }
    dir.create(destination, recursive = TRUE, showWarnings = FALSE)
    backup <- file.path(staged, ".previous")
    dir.create(backup)
    installed <- previous <- character()
    for (name in files) {
      target <- file.path(destination, name)
      if (dir.exists(target)) break
      if (file.exists(target)) {
        if (!file.rename(target, file.path(backup, name))) break
        previous <- c(previous, name)
      }
      if (!file.rename(file.path(staged, name), target)) break
      installed <- c(installed, name)
    }
    if (length(installed) != length(files)) {
      unlink(file.path(destination, installed))
      restored <- file.rename(file.path(backup, previous), file.path(destination, previous))
      if (!all(restored)) return(backup)
      stop("Could not replace ", file.path(destination, name), ". Close any open copies and rerun.")
    }
    NULL
  }

  # Report projected environmental suitability and winner identities on their
  # native grid. Only maps and coordinate examples use the regular display grid.
  summarize_population_comparison <- function(result, scenario_title, zone_names) {
    pop <- result$population[paired_area_km2 > 0]
    km <- function(x) format(round(x), big.mark = ",", scientific = FALSE, trim = TRUE)
    extreme <- function(rows, direction) {
      if (!nrow(rows)) return(NULL)
      order_at <- if (direction == "gain") max(rows$net_km2) else min(rows$net_km2)
      z <- paste0("Z", rows[net_km2 == order_at, source_zone], collapse = ", ")
      sprintf("The largest net %s was %s km² (%s).", direction, km(abs(order_at)), z)
    }
    changes <- result$transitions[from_zone > 0 & to_zone > 0 & from_zone != to_zone][order(-area_km2, from_zone, to_zone)]
    direction <- if (nrow(changes)) {
      sprintf("The largest switch in first rank was Z%d to Z%d (%s km²).",
              changes$from_zone[1], changes$to_zone[1], km(changes$area_km2[1]))
    } else if (result$coverage$paired_complete_km2 > 0) {
      "No cells switched between two suitable source populations on the paired complete domain."
    } else {
      "The two periods had no common cells with complete source scores."
    }
    overlap <- result$overlap
    suitable_area <- overlap[n_suitable >= 1, sum(area_km2)]
    shared <- overlap[n_suitable >= 2, sum(area_km2)]
    overlap_line <- if (suitable_area > 0) {
      sprintf("At least two populations were suitable over %s km² (%.1f%% of the suitable area with complete source scores).",
              km(shared), 100 * shared / suitable_area)
    } else if (result$coverage$future_complete_km2 > 0) {
      "No population reached 0.40 within the future complete-score domain."
    } else "No future cells had complete source scores."
    regions <- result$regions[, .(area_km2 = sum(area_km2)), by = reference_zone][order(-area_km2, reference_zone)]
    where <- if (nrow(regions) && regions$area_km2[1L] > 0) {
      id <- regions$reference_zone[1L]
      label <- unname(zone_names[as.character(id)])
      if (is.na(label)) label <- "unlabelled reference ecotype"
      sprintf("The largest area of overlap was in reference-map ecotype Z%d (%s, %s km²).",
              id, label, km(regions$area_km2[1L]))
    }
    pairs <- result$region_pairs[order(-area_km2, reference_zone, top_zone, second_zone)]
    scored <- if (nrow(pairs)) {
      pair <- pairs[1L]
      sprintf(paste("The most extensive ranked pair within a single reference ecotype occurred in Z%d.",
                    "On %s km², source Z%d ranked first (mean %.3f) and Z%d ranked second (mean %.3f)."),
              pair$reference_zone, km(pair$area_km2), pair$top_zone, pair$mean_top_score,
              pair$second_zone, pair$mean_second_score)
    }
    persistence <- if (nrow(changes)) {
      f <- changes$from_zone[1L]
      t <- changes$to_zone[1L]
      still <- result$switch_status[from_zone == f & to_zone == t & former_still_suitable == TRUE, sum(area_km2)]
      sprintf("Within this switch, Z%d remained suitable over %s km² and fell below 0.40 over %s km².",
              f, km(still), km(max(0, changes$area_km2[1L] - still)))
    }
    list_line <- function(ids) if (length(ids)) paste0("Z", ids, collapse = ", ") else "none"
    c(paste0("## ", scenario_title), "",
      paste0("Net suitable-area gains: ", list_line(pop[net_km2 > 0, source_zone]), "."),
      paste0("Net suitable-area losses: ", list_line(pop[net_km2 < 0, source_zone]), "."),
      if (any(pop$net_km2 == 0)) paste0("Unchanged net area: ", list_line(pop[net_km2 == 0, source_zone]), "."),
      if (any(result$population$paired_area_km2 == 0)) "Sources with no paired valid area are excluded from the gain/loss lists.",
      extreme(pop[net_km2 > 0], "gain"), extreme(pop[net_km2 < 0], "loss"),
      direction, persistence, overlap_line, where, scored, "")
  }

  write_species_dynamics <- function(sp, ref, display_cells, root) {
    zones <- population_source_zones(sp)
    baseline <- population_score_stack(sp, "normal", zones, ref)
    future_periods <- setdiff(scenarios, "normal")
    zone_names <- setNames(gsub("_", " ", zone_palette$zone, fixed = TRUE), zone_palette$zoneID)
    species_dir <- file.path(root, sp)
    staged <- tempfile(paste0(".", sp, "_"), tmpdir = root)
    if (!dir.create(staged)) stop("Cannot stage population analysis in ", root)
    keep_backup <- FALSE
    device <- NULL
    gz <- NULL
    on.exit({
      if (length(device) && device %in% grDevices::dev.list()) grDevices::dev.off(device)
      if (!is.null(gz)) close(gz)
      if (!keep_backup) unlink(staged, recursive = TRUE)
    }, add = TRUE)
    gz <- gzfile(file.path(staged, "overlap_ranks_display.csv.gz"), open = "wt", encoding = "UTF-8")
    rank_cols <- c("Species", "scenario", "cell", "x", "y", "source_zone", "rank", "dual_suitability")
    writeLines(paste(rank_cols, collapse = ","), gz)
    append_ranks <- function(ranks) {
      if (nrow(ranks)) utils::write.table(ranks[, ..rank_cols], file = gz, row.names = FALSE,
                                          col.names = FALSE, sep = ",", dec = ".", quote = FALSE)
    }
    atlas <- file.path(staged, "population_atlas.pdf")
    grDevices::pdf(atlas, width = 180 / 25.4, height = 225 / 25.4, useDingbats = FALSE,
                   title = paste(focal_forest_species[[sp]], "population niches"), paper = "special")
    device <- grDevices::dev.cur()
    totals <- list()
    overlap <- regions <- region_pairs <- list()
    narrative <- c(paste0("# ", focal_forest_species[[sp]]), "",
      "Each population is a species–source-ecotype combination. A score of 0.40 or greater is suitable.",
      "Gain and loss compare the same cells with finite scores for that source in both periods. Mean scores are area-weighted on that paired domain.",
      "Winner transitions compare complete sets of source scores in both periods. Code 0 means all sources are below 0.40. Exact score ties are ordered by ascending source ID.",
      "Overlap uses cells with complete scores in the indicated period. Reference-map ecotypes identify the landscapes where overlap occurs.",
      "A change in first rank identifies a projected change in relative suitability at the same location. The switch-status table reports whether the former leader remains suitable and whether its successor was already suitable at baseline.",
      "Areas are calculated on the native grid. The compressed ranks table lists every suitable source at the regular display cells with overlap. The coordinate query reads the native grid.", "")
    for (i in seq_along(future_periods)) {
      period <- future_periods[i]
      message("[POPULATION ANALYSIS] ", sp, " | 1961–1990 vs ", scenario_label(period))
      future <- population_score_stack(sp, period, zones, ref)
      z <- compare_population_grids(ref, baseline, future, zones, sp, period, display_cells,
                                    include_reference = i == 1L)
      if (i == 1L) {
        original <- z$reference
        draw_population_overlap(sp, "normal", original)
        overlap[["normal"]] <- original$overlap
        regions[["normal"]] <- original$regions
        region_pairs[["normal"]] <- original$region_pairs
        append_ranks(original$ranks)
      }
      draw_population_comparison(sp, period, z)
      append_ranks(z$ranks)
      totals[[period]] <- z[c("population", "transitions", "switch_status", "coverage")]
      overlap[[period]] <- z$overlap
      regions[[period]] <- z$regions
      region_pairs[[period]] <- z$region_pairs
      narrative <- c(narrative, summarize_population_comparison(z, scenario_label(period), zone_names))
    }
    grDevices::dev.off(device)
    device <- NULL
    close(gz)
    gz <- NULL
    all_rows <- function(key) rbindlist(lapply(totals, "[[", key), use.names = TRUE)
    put <- function(rows, name) data.table::fwrite(rows, file.path(staged, name))
    source_table <- all_rows("population")
    source_table[, source_name := unname(zone_names[as.character(source_zone)])]
    put(source_table, "population_change.csv")
    put(all_rows("transitions"), "winner_transitions.csv")
    put(all_rows("switch_status"), "winner_switch_status.csv")
    put(all_rows("coverage"), "comparison_coverage.csv")
    overlap_table <- rbindlist(overlap, use.names = TRUE)
    put(overlap_table, "suitability_overlap.csv")
    for (key in c("regions", "region_pairs")) {
      rows <- rbindlist(if (key == "regions") regions else region_pairs, use.names = TRUE)
      rows[, reference_name := unname(zone_names[as.character(reference_zone)])]
      put(rows, if (key == "regions") "overlap_by_reference_ecotype.csv" else "top_two_by_reference_ecotype.csv")
    }
    writeLines(enc2utf8(narrative), file.path(staged, "results.md"), useBytes = TRUE)
    backup <- publish_dynamics_files(staged, species_dir)
    if (!is.null(backup)) {
      keep_backup <- TRUE
      stop("Could not restore a previous output. The prior files are in ", backup)
    }
    message("[SAVED] ", file.path(species_dir, "population_atlas.pdf"))
    invisible(species_dir)
  }

  dynamics_root <- file.path(export_dir, "population_dynamics")
  dir.create(dynamics_root, recursive = TRUE, showWarnings = FALSE)
  run_figure("population_dynamics", {
    reference <- terra::rast(reference_file)[[1L]]
    template <- population_display_template(reference)
    all_xy <- terra::xyFromCell(template, seq_len(terra::ncell(template)))
    display_cells <- terra::cellFromXY(reference, all_xy)
    for (sp in names(focal_forest_species)) {
      run_figure(paste("population dynamics", sp), write_species_dynamics(sp, reference, display_cells, dynamics_root))
    }
  })

  # Count the current run only. The two manuscript endpoints and the reference
  # are distinct from the seven scenarios in the full diagnostic series.
  required_maps <- c(
    "reference_populations.png", paste0("species_maps_", scenarios, ".png"),
    paste0("population_overlay_", scenarios, ".png"),
    paste0("06_species_suitable_niches_", brief_periods, ".png"),
    paste0("07_most_suitable_source_population_", brief_periods, ".png"),
    "09_population_source_colour_key.png"
  )
  missing_maps <- setdiff(required_maps, names(written))
  missing_files <- setdiff(names(written), list.files(export_dir))
  if (length(missing_maps)) errors["required maps"] <- paste(missing_maps, collapse = ", ")
  if (length(missing_files)) errors["files not listed in the output folder"] <- paste(missing_files, collapse = ", ")
  for (name in intersect(names(written), list.files(export_dir))) {
    path <- file.path(export_dir, name)
    if (!identical(read_png(path), read_png(written[[name]]))) {
      stop("Final PNG differs from the project copy: ", path, call. = FALSE)
    }
  }
  if (length(errors)) {
    stop("Incomplete run. Output folder: ", export_dir, "\n",
         paste(names(errors), errors, sep = " — ", collapse = "\n"), call. = FALSE)
  }
  message("[COMPLETE] ", length(written), " verified PNG files from this run in ", export_dir)
  message("[POPULATION ATLASES AND TABLES] ", dynamics_root)
  if (interactive() && .Platform$OS.type == "windows") {
    tryCatch(shell.exec(normalizePath(export_dir, winslash = "\\", mustWork = TRUE)),
             error = function(e) message("Open this folder in Explorer: ", export_dir))
  }
})
