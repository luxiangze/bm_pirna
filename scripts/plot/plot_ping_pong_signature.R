#!/usr/bin/env Rscript

# Create publication-oriented TE-reference 5-prime overlap figures.
# Run from the repository root with:
# pixi run -e r Rscript scripts/plot/plot_ping_pong_signature.R \
#   --bm-results <Bombyx processed result directory> \
#   --dm-results <Drosophila processed result directory>

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(here)
  library(patchwork)
  library(ragg)
  library(readr)
  library(scales)
  library(tidyr)
})

TIME_ZONE <- "Asia/Shanghai"
FIGURE_WIDTH_MM <- 180
MAIN_HEIGHT_MM <- 145
SAMPLE_HEIGHT_MM <- 180
SENSITIVITY_HEIGHT_MM <- 150
TIFF_DPI <- 600
PREVIEW_DPI <- 300

GROUP_COLORS <- c(
  Control = "#0072B2",
  P200 = "#D55E00",
  SUGP1 = "#009E73",
  RNAi = "#CC79A7"
)
GROUP_LINETYPES <- c(
  Control = "solid",
  P200 = "longdash",
  SUGP1 = "dotdash",
  RNAi = "dotted"
)
SPECIES_LABELS <- c(
  Bombyx_mori = "Bombyx mori",
  Drosophila_melanogaster = "Drosophila melanogaster"
)
MODE_LABELS <- c(
  site_pairs_all_best = "All best hits\nsite pairs",
  weighted_pairs_all_best = "All best hits\nabundance-weighted",
  site_pairs_unique_best = "Unique best hits\nsite pairs",
  site_pairs_zero_mismatch = "Zero mismatch\nsite pairs",
  site_pairs_deduplicated_reference = "Exact-reference collapse\nsite pairs",
  weighted_pairs_deduplicated_reference = "Exact-reference collapse\nabundance-weighted"
)

stop_with <- function(...) {
  stop(..., call. = FALSE)
}

parse_args <- function(args) {
  if (length(args) %% 2L != 0L) {
    stop_with("Arguments must be supplied as option-value pairs.")
  }
  parsed <- list()
  for (index in seq(1L, length(args), by = 2L)) {
    option <- args[[index]]
    if (!startsWith(option, "--")) {
      stop_with("Unexpected positional argument: ", option)
    }
    parsed[[substring(option, 3L)]] <- args[[index + 1L]]
  }
  required <- c("bm-results", "dm-results")
  missing <- setdiff(required, names(parsed))
  if (length(missing) > 0L) {
    stop_with("Missing required arguments: --", paste(missing, collapse = ", --"))
  }
  parsed
}

resolve_project_path <- function(value) {
  root <- normalizePath(here::here(), winslash = "/", mustWork = TRUE)
  candidate <- if (grepl("^/", value)) value else file.path(root, value)
  normalized <- normalizePath(candidate, winslash = "/", mustWork = TRUE)
  if (!startsWith(paste0(normalized, "/"), paste0(root, "/"))) {
    stop_with("Input path must be inside the project: ", value)
  }
  normalized
}

read_complete_result <- function(result_path, expected_species) {
  required_files <- c(
    "manifest.json",
    "overlap_distribution.tsv",
    "ping_pong_summary.tsv",
    "alignment_qc.tsv",
    "reference_audit.tsv",
    "methods_and_limitations.md"
  )
  missing_files <- required_files[!file.exists(file.path(result_path, required_files))]
  if (length(missing_files) > 0L) {
    stop_with("Missing required result files in ", result_path, ": ",
              paste(missing_files, collapse = ", "))
  }
  manifest_text <- paste(readLines(file.path(result_path, "manifest.json"), warn = FALSE),
                         collapse = "\n")
  if (!grepl('"status"\\s*:\\s*"complete"', manifest_text)) {
    stop_with("Result manifest is not marked complete: ", result_path)
  }
  run_id_match <- regmatches(
    manifest_text,
    regexec('"run_id"\\s*:\\s*"([^"]+)"', manifest_text)
  )[[1L]]
  if (length(run_id_match) != 2L) {
    stop_with("Could not read run_id from manifest: ", result_path)
  }
  run_id <- run_id_match[[2L]]
  if (!grepl("^ping_pong_signature_[0-9]{8}_[0-9]{6}$", run_id)) {
    stop_with("Unexpected run_id format: ", run_id)
  }

  distribution <- read_tsv(
    file.path(result_path, "overlap_distribution.tsv"),
    show_col_types = FALSE,
    progress = FALSE
  )
  required_columns <- c(
    "species", "batch", "sample", "group", "replicate", "analysis_mode",
    "metric_type", "overlap_nt", "count", "percentage"
  )
  missing_columns <- setdiff(required_columns, names(distribution))
  if (length(missing_columns) > 0L) {
    stop_with("Overlap table is missing columns: ", paste(missing_columns, collapse = ", "))
  }
  if (nrow(problems(distribution)) > 0L) {
    stop_with("Overlap table has parsing problems: ", result_path)
  }
  if (!identical(unique(distribution$species), expected_species)) {
    stop_with("Unexpected species in result: ", result_path)
  }
  if (anyNA(distribution$count) || any(distribution$count < 0) ||
      any(!is.finite(distribution$count))) {
    stop_with("Overlap table contains invalid counts: ", result_path)
  }
  if (any(!distribution$overlap_nt %in% 1:20)) {
    stop_with("Overlap table contains values outside 1-20 nt: ", result_path)
  }
  key_counts <- distribution |>
    count(sample, analysis_mode, name = "n_bins")
  if (any(key_counts$n_bins != 20L)) {
    stop_with("Every sample and mode must contain exactly 20 bins: ", result_path)
  }
  percentage_check <- distribution |>
    group_by(sample, analysis_mode) |>
    summarise(
      total_count = sum(count),
      percentage_sum = if (all(is.na(percentage))) NA_real_ else sum(percentage),
      .groups = "drop"
    )
  if (any(
    percentage_check$total_count > 0 &
      abs(percentage_check$percentage_sum - 100) > 1e-7,
    na.rm = TRUE
  )) {
    stop_with("Non-empty distributions must sum to 100%: ", result_path)
  }

  list(
    path = result_path,
    run_id = run_id,
    batch = unique(distribution$batch),
    distribution = distribution
  )
}

group_levels_for <- function(species) {
  if (species == "Bombyx_mori") c("Control", "P200", "SUGP1") else c("Control", "RNAi")
}

prepare_plot_data <- function(data) {
  data |>
    mutate(
      group = factor(group, levels = unique(unlist(lapply(unique(species), group_levels_for)))),
      sample = factor(sample, levels = unique(sample)),
      analysis_mode = factor(analysis_mode, levels = names(MODE_LABELS))
    )
}

publication_theme <- function(base_size = 8) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      axis.text = element_text(color = "black"),
      axis.title = element_text(color = "black"),
      strip.background = element_rect(fill = "grey95", color = "black", linewidth = 0.35),
      strip.text = element_text(face = "bold", color = "black"),
      legend.position = "bottom",
      legend.title = element_blank(),
      panel.border = element_rect(fill = NA, color = "black", linewidth = 0.35),
      plot.title = element_text(face = "bold", hjust = 0),
      plot.subtitle = element_text(color = "grey30", hjust = 0),
      plot.margin = margin(4, 5, 4, 5)
    )
}

make_main_plot <- function(data) {
  primary <- data |>
    filter(analysis_mode == "site_pairs_all_best")
  if (anyNA(primary$percentage)) {
    stop_with("The primary distribution contains undefined percentages and cannot be plotted.")
  }
  group_summary <- primary |>
    group_by(species, group, overlap_nt) |>
    summarise(
      mean_percentage = mean(percentage),
      sd_percentage = if (n() >= 2L) sd(percentage) else NA_real_,
      n_replicates = n(),
      .groups = "drop"
    ) |>
    mutate(
      ribbon_min = pmax(0, mean_percentage - sd_percentage),
      ribbon_max = mean_percentage + sd_percentage
    )

  plot <- ggplot() +
    geom_ribbon(
      data = filter(group_summary, !is.na(sd_percentage)),
      aes(
        x = overlap_nt,
        ymin = ribbon_min,
        ymax = ribbon_max,
        fill = group,
        group = group
      ),
      alpha = 0.14,
      color = NA,
      show.legend = FALSE
    ) +
    geom_line(
      data = primary,
      aes(
        x = overlap_nt,
        y = percentage,
        color = group,
        linetype = group,
        group = interaction(group, sample)
      ),
      linewidth = 0.3,
      alpha = 0.45
    ) +
    geom_point(
      data = primary,
      aes(x = overlap_nt, y = percentage, color = group, group = sample),
      size = 0.45,
      alpha = 0.55,
      show.legend = FALSE
    ) +
    geom_line(
      data = group_summary,
      aes(
        x = overlap_nt,
        y = mean_percentage,
        color = group,
        linetype = group,
        group = group
      ),
      linewidth = 1.0
    ) +
    geom_point(
      data = group_summary,
      aes(x = overlap_nt, y = mean_percentage, color = group),
      size = 1.25,
      show.legend = FALSE
    ) +
    geom_vline(xintercept = 10, linewidth = 0.45, linetype = "dashed", color = "grey25") +
    facet_wrap(
      vars(species),
      ncol = 1,
      scales = "free_y",
      labeller = as_labeller(SPECIES_LABELS, default = label_value)
    ) +
    scale_x_continuous(breaks = 1:20, minor_breaks = NULL) +
    scale_y_continuous(labels = label_number(accuracy = 0.1), expand = expansion(mult = c(0.02, 0.08))) +
    scale_color_manual(values = GROUP_COLORS, drop = FALSE) +
    scale_fill_manual(values = GROUP_COLORS, drop = FALSE) +
    scale_linetype_manual(values = GROUP_LINETYPES, drop = FALSE) +
    labs(
      title = "Opposite-strand 5′ overlap profiles on TE references",
      subtitle = "Thin lines: biological replicates; thick lines: group means; ribbons: mean ± SD",
      x = "5′ overlap length (nt)",
      y = "Distinct site pairs among 1–20 nt overlaps (%)"
    ) +
    publication_theme() +
    theme(
      axis.text.x = element_text(size = 6.8),
      legend.key.width = grid::unit(9, "mm")
    )

  list(plot = plot, source = group_summary)
}

make_sample_plot <- function(data, species) {
  primary <- data |>
    filter(analysis_mode == "site_pairs_all_best", .data$species == .env$species)
  ggplot(
    primary,
    aes(x = overlap_nt, y = count, color = group, linetype = group, group = sample)
  ) +
    geom_vline(xintercept = 10, linewidth = 0.35, linetype = "dashed", color = "grey30") +
    geom_line(linewidth = 0.65) +
    geom_point(size = 0.9) +
    facet_wrap(vars(sample), ncol = 3L, scales = "free_y") +
    scale_x_continuous(breaks = c(1, 5, 10, 15, 20), minor_breaks = NULL) +
    scale_y_continuous(labels = label_number(big.mark = ","), expand = expansion(mult = c(0.02, 0.08))) +
    scale_color_manual(values = GROUP_COLORS) +
    scale_linetype_manual(values = GROUP_LINETYPES) +
    labs(
      title = paste0(gsub("_", " ", species), ": sample-level 5′ overlap counts"),
      subtitle = "Each panel is one biological replicate; dashed line marks 10 nt",
      x = "5′ overlap length (nt)",
      y = "Distinct opposite-strand 5′ site pairs"
    ) +
    publication_theme() +
    theme(legend.key.width = grid::unit(9, "mm"))
}

make_sensitivity_plot <- function(data, species) {
  selected <- data |>
    filter(.data$species == .env$species) |>
    group_by(group, analysis_mode, overlap_nt) |>
    summarise(
      mean_percentage = if (all(is.na(percentage))) NA_real_ else mean(percentage, na.rm = TRUE),
      sd_percentage = if (sum(!is.na(percentage)) >= 2L) sd(percentage, na.rm = TRUE) else NA_real_,
      n_replicates = sum(!is.na(percentage)),
      .groups = "drop"
    ) |>
    filter(!is.na(mean_percentage))
  ggplot(
    selected,
    aes(
      x = overlap_nt,
      y = mean_percentage,
      color = group,
      linetype = group,
      group = group
    )
  ) +
    geom_vline(xintercept = 10, linewidth = 0.3, linetype = "dashed", color = "grey30") +
    geom_line(linewidth = 0.7) +
    geom_point(size = 0.75) +
    facet_wrap(
      vars(analysis_mode),
      ncol = 3L,
      scales = "free_y",
      labeller = as_labeller(MODE_LABELS, default = label_value)
    ) +
    scale_x_continuous(breaks = c(1, 5, 10, 15, 20), minor_breaks = NULL) +
    scale_y_continuous(labels = label_number(accuracy = 0.1), expand = expansion(mult = c(0.02, 0.08))) +
    scale_color_manual(values = GROUP_COLORS) +
    scale_linetype_manual(values = GROUP_LINETYPES) +
    labs(
      title = paste0(gsub("_", " ", species), ": sensitivity analyses"),
      subtitle = "Group means of per-sample percentages; y-scales are free across analysis modes",
      x = "5′ overlap length (nt)",
      y = "Pairs among 1–20 nt overlaps (%)"
    ) +
    publication_theme() +
    theme(
      strip.text = element_text(size = 7),
      legend.key.width = grid::unit(9, "mm")
    )
}

export_plot <- function(plot, stem, width_mm, height_mm) {
  pdf_path <- paste0(stem, ".pdf")
  tiff_path <- paste0(stem, ".tiff")
  png_path <- paste0(stem, "_preview.png")

  ggsave(
    pdf_path,
    plot = plot,
    device = cairo_pdf,
    width = width_mm,
    height = height_mm,
    units = "mm",
    bg = "white"
  )
  agg_tiff(
    tiff_path,
    width = width_mm,
    height = height_mm,
    units = "mm",
    res = TIFF_DPI,
    compression = "lzw",
    background = "white"
  )
  print(plot)
  invisible(dev.off())
  agg_png(
    png_path,
    width = width_mm,
    height = height_mm,
    units = "mm",
    res = PREVIEW_DPI,
    background = "white"
  )
  print(plot)
  invisible(dev.off())
  c(pdf_path, tiff_path, png_path)
}

write_figure_manifest <- function(path, inputs, outputs, run_id) {
  packages <- c("dplyr", "ggplot2", "here", "patchwork", "ragg", "readr", "scales", "tidyr")
  package_versions <- paste(
    paste0(packages, "=", vapply(packages, function(x) as.character(packageVersion(x)), character(1))),
    collapse = ";"
  )
  entries <- tibble(
    key = c(
      "run_id", "created_at", "timezone", "figure_width_mm", "tiff_dpi",
      "primary_metric", "aggregation", "input_paths", "input_md5", "output_files",
      "r_version", "package_versions"
    ),
    value = c(
      run_id,
      format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z", tz = TIME_ZONE),
      TIME_ZONE,
      as.character(FIGURE_WIDTH_MM),
      as.character(TIFF_DPI),
      "Distinct opposite-strand 5-prime site-pair percentage over 1-20 nt",
      "Per-sample percentages, equal-weight group mean, replicate SD",
      paste(inputs, collapse = ";"),
      paste(unname(tools::md5sum(inputs)), collapse = ";"),
      paste(basename(outputs), collapse = ";"),
      R.version.string,
      package_versions
    )
  )
  write_tsv(entries, path)
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
bm_result <- read_complete_result(resolve_project_path(args[["bm-results"]]), "Bombyx_mori")
dm_result <- read_complete_result(resolve_project_path(args[["dm-results"]]), "Drosophila_melanogaster")

if (!identical(bm_result$run_id, dm_result$run_id)) {
  stop_with("Bombyx and Drosophila results must share the same run_id.")
}
if (length(bm_result$batch) != 1L || length(dm_result$batch) != 1L) {
  stop_with("Each species result must contain exactly one batch.")
}

run_id <- bm_result$run_id
timestamp <- sub("^ping_pong_signature_", "", run_id)
bm_figure_dir <- here("reports", "figures", bm_result$batch, run_id)
dm_figure_dir <- here("reports", "figures", dm_result$batch, run_id)
combined_dir <- here("reports", "figures", paste0("bm_dm_smrnaseq_ping_pong_", timestamp))
output_dirs <- c(bm_figure_dir, dm_figure_dir, combined_dir)
if (any(dir.exists(output_dirs))) {
  stop_with("At least one output directory already exists; refusing to overwrite: ",
            paste(output_dirs[dir.exists(output_dirs)], collapse = ", "))
}
for (directory in output_dirs) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}

plot_data <- bind_rows(bm_result$distribution, dm_result$distribution) |>
  prepare_plot_data()
main_result <- make_main_plot(plot_data)
bm_sample_plot <- make_sample_plot(plot_data, "Bombyx_mori")
dm_sample_plot <- make_sample_plot(plot_data, "Drosophila_melanogaster")
bm_sensitivity_plot <- make_sensitivity_plot(plot_data, "Bombyx_mori")
dm_sensitivity_plot <- make_sensitivity_plot(plot_data, "Drosophila_melanogaster")

combined_outputs <- export_plot(
  main_result$plot,
  file.path(combined_dir, "ping_pong_signature_combined"),
  FIGURE_WIDTH_MM,
  MAIN_HEIGHT_MM
)
bm_outputs <- c(
  export_plot(
    bm_sample_plot,
    file.path(bm_figure_dir, "ping_pong_signature_sample_facets"),
    FIGURE_WIDTH_MM,
    SAMPLE_HEIGHT_MM
  ),
  export_plot(
    bm_sensitivity_plot,
    file.path(bm_figure_dir, "ping_pong_signature_sensitivity"),
    FIGURE_WIDTH_MM,
    SENSITIVITY_HEIGHT_MM
  )
)
dm_outputs <- c(
  export_plot(
    dm_sample_plot,
    file.path(dm_figure_dir, "ping_pong_signature_sample_facets"),
    FIGURE_WIDTH_MM,
    SAMPLE_HEIGHT_MM
  ),
  export_plot(
    dm_sensitivity_plot,
    file.path(dm_figure_dir, "ping_pong_signature_sensitivity"),
    FIGURE_WIDTH_MM,
    SENSITIVITY_HEIGHT_MM
  )
)

write_tsv(plot_data, file.path(combined_dir, "plot_source_data.tsv"))
write_tsv(main_result$source, file.path(combined_dir, "group_summary_source_data.tsv"))
input_tables <- c(
  file.path(bm_result$path, "overlap_distribution.tsv"),
  file.path(dm_result$path, "overlap_distribution.tsv")
)
write_figure_manifest(
  file.path(combined_dir, "figure_manifest.tsv"),
  input_tables,
  c(combined_outputs, bm_outputs, dm_outputs),
  run_id
)
capture.output(sessionInfo(), file = file.path(combined_dir, "session_info.txt"))

message("Created figure directories:")
message("  ", bm_figure_dir)
message("  ", dm_figure_dir)
message("  ", combined_dir)
