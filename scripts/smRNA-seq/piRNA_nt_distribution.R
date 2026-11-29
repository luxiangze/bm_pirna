#' Plot Combined First and Tenth Nucleotide Distribution of piRNA - Paired Comparison
#'
#' This script generates elegant combined comparison plots for nucleotide distribution at 1st and 10th positions.
#' Each pair from sample_map.csv generates separate modern and aesthetically pleasing comparison plots.
#'
#' @author Yongkang Guo
#' @date 2025-01-23

# Load required packages
library(optparse)
library(tidyverse)
library(ggplot2)
library(scales)
library(patchwork)

DEFAULT_FIRST_NT_REL <- "data/processed/sugp1_smRNA-seq_20260822/transposon_dedrived_pirna_stats/first_nt_distribution.tsv"
DEFAULT_TENTH_NT_REL <- "data/processed/sugp1_smRNA-seq_20260822/transposon_dedrived_pirna_stats/tenth_nt_distribution.tsv"
DEFAULT_SAMPLE_MAP_REL <- "data/external/sample_map.csv"
DEFAULT_OUTPUT_DIR_REL <- "data/processed/sugp1_smRNA-seq_20260822/plots"

#' Parse comma-separated output formats
#'
#' @param format_str Comma-separated format string (e.g. "png,pdf")
#' @return Character vector of unique lowercase formats
parse_formats <- function(format_str) {
  formats <- str_split(format_str, fixed(","))[[1]] %>%
    str_trim() %>%
    str_to_lower()
  formats <- formats[formats != ""]
  allowed <- c("png", "pdf")
  if (length(formats) == 0L || any(!(formats %in% allowed))) {
    stop("Invalid --format '", format_str, "'. Expected comma-separated values from: png, pdf.")
  }
  unique(formats)
}

#' Parse CLI options with backward-compatible repo defaults
#'
#' @return Named list of resolved paths and plotting options
parse_cli_args <- function() {
  option_list <- list(
    make_option("--first-nt", type = "character", default = NULL, dest = "first_nt",
                help = "Path to first_nt_distribution.tsv"),
    make_option("--tenth-nt", type = "character", default = NULL, dest = "tenth_nt",
                help = "Path to tenth_nt_distribution.tsv"),
    make_option("--filter-summary", type = "character", default = NULL, dest = "filter_summary",
                help = "Optional filter summary path (accepted for CLI parity)"),
    make_option("--sample-map", type = "character", default = NULL, dest = "sample_map",
                help = "Path to sample_map.csv"),
    make_option("--output-dir", type = "character", default = NULL, dest = "output_dir",
                help = "Output directory for plots"),
    make_option("--format", type = "character", default = "png,pdf", dest = "format",
                help = "Comma-separated output formats: png, pdf [default: %default]")
  )

  opts <- parse_args(OptionParser(option_list = option_list))
  # Resolve here::here() lazily only when any default path is needed.
  need_repo_root <- is.null(opts$first_nt) || is.null(opts$tenth_nt) ||
    is.null(opts$sample_map) || is.null(opts$output_dir)
  repo_root <- if (need_repo_root) here::here() else NULL

  list(
    first_nt = opts$first_nt %||% file.path(repo_root, DEFAULT_FIRST_NT_REL),
    tenth_nt = opts$tenth_nt %||% file.path(repo_root, DEFAULT_TENTH_NT_REL),
    sample_map = opts$sample_map %||% file.path(repo_root, DEFAULT_SAMPLE_MAP_REL),
    output_dir = opts$output_dir %||% file.path(repo_root, DEFAULT_OUTPUT_DIR_REL),
    formats = parse_formats(opts$format)
  )
}

#' Load data files
#'
#' @param first_nt_file Path to first_nt_distribution.tsv
#' @param tenth_nt_file Path to tenth_nt_distribution.tsv
#' @param sample_map_file Path to sample_map.csv
#' @return List containing loaded data frames
load_data <- function(first_nt_file, tenth_nt_file, sample_map_file) {
  # Load first nucleotide distribution
  first_nt <- read_tsv(
    first_nt_file,
    col_types = cols(
      sample = col_character(),
      nucleotide = col_character(),
      count = col_integer(),
      percentage = col_double()
    )
  )

  # Load tenth nucleotide distribution
  tenth_nt <- read_tsv(
    tenth_nt_file,
    col_types = cols(
      sample = col_character(),
      nucleotide = col_character(),
      count = col_integer(),
      percentage = col_double()
    )
  )

  # Load sample map
  sample_map <- read_csv(sample_map_file, col_types = cols())
  required_map_columns <- c("Control_sample", "Treated_sample")
  missing_map_columns <- setdiff(required_map_columns, names(sample_map))
  if (length(missing_map_columns) > 0) {
    stop(
      "Missing required sample map column(s): ",
      paste(missing_map_columns, collapse = ", ")
    )
  }

  list(
    first_nt = first_nt,
    tenth_nt = tenth_nt,
    sample_map = sample_map
  )
}

#' Parse group names from a sample map cell
#'
#' Control_sample may contain multiple group names separated by semicolons
#' (e.g. "control;p200"). Treated_sample must contain exactly one group.
#'
#' @param value Scalar sample map value
#' @param column_name Column name used in validation messages
#' @param allow_multiple Whether semicolon-separated values are allowed
#' @return Character vector of validated group names
parse_group_names <- function(value, column_name, allow_multiple = TRUE) {
  if (length(value) != 1L || is.na(value)) {
    stop(column_name, " must contain a non-missing group name.")
  }

  groups <- str_split(as.character(value), fixed(";"))[[1]] %>%
    str_trim()

  if (length(groups) == 0L || any(groups == "")) {
    stop(column_name, " contains an empty group name.")
  }
  if (!allow_multiple && length(groups) != 1L) {
    stop(column_name, " must contain exactly one group name.")
  }

  duplicate_groups <- unique(groups[duplicated(groups)])
  if (length(duplicate_groups) > 0) {
    stop(
      column_name,
      " contains duplicate group name(s): ",
      paste(duplicate_groups, collapse = ", ")
    )
  }

  groups
}

#' Validate that comparison groups exist in the available data
#'
#' @param control_groups Character vector of control group names
#' @param treated_group Treated group name (scalar)
#' @param available_groups Character vector of groups present in the data
validate_comparison_groups <- function(
    control_groups,
    treated_group,
    available_groups
) {
  if (treated_group %in% control_groups) {
    stop("Treated group cannot also be listed as a control group: ", treated_group)
  }

  missing_groups <- setdiff(c(control_groups, treated_group), available_groups)
  if (length(missing_groups) > 0) {
    stop(
      "Sample map group(s) not found in nucleotide distribution data: ",
      paste(missing_groups, collapse = ", ")
    )
  }
}

#' Build a filesystem-safe slug from one or more group names
#'
#' Multiple group names are joined with "_and_" so that a combined control
#' such as "control;p200" produces "control_and_p200" rather than a filename
#' containing a semicolon.
#'
#' @param groups Character vector of group names
#' @return Lowercase slug string safe for use in filenames
make_group_slug <- function(groups) {
  slug_parts <- groups %>%
    str_to_lower() %>%
    str_replace_all("[^[:alnum:]_.-]+", "_") %>%
    str_replace_all("^_+|_+$", "")

  if (any(slug_parts == "")) {
    stop("Cannot create an output filename from an empty group name.")
  }

  paste(slug_parts, collapse = "_and_")
}

#' Process nucleotide distribution data for group comparison (calculate mean across replicates)
#'
#' @param nt_data Nucleotide distribution data frame
#' @param control_groups Control group name(s); may be a vector when the
#'   sample map lists multiple controls separated by semicolons
#' @param treated_group Treated group name (e.g., "SUGP1")
#' @return Processed data frame with mean values per group
process_nt_group_data <- function(nt_data, control_groups, treated_group) {
  group_names <- c(control_groups, treated_group)
  # Single control keeps the legacy "Control"/"Treated" axis labels; multiple
  # controls fall back to the real group names so each control gets its own bar.
  group_labels <- if (length(control_groups) == 1L) {
    c("Control", "Treated")
  } else {
    group_names
  }

  nt_data |>
    mutate(group_name = str_replace(sample, "_rep\\d+$", "")) |>
    filter(group_name %in% group_names) |>
    # Recode T -> U for display (piRNA are RNA molecules)
    mutate(nucleotide = recode(nucleotide, "T" = "U")) |>
    # Normalize percentages to sum to 100% within each sample
    group_by(sample) |>
    mutate(percentage = percentage / sum(percentage) * 100) |>
    ungroup() |>
    # Calculate mean across replicates per group and nucleotide
    group_by(nucleotide, group_name) |>
    summarise(mean_percentage = mean(percentage), .groups = "drop") |>
    mutate(
      group = factor(group_name, levels = group_names, labels = group_labels)
    )
}

#' Create modern combined nucleotide distribution plot using mean values
#'
#' @param first_data Processed first nucleotide data (mean per group)
#' @param tenth_data Processed tenth nucleotide data (mean per group)
#' @param treatment_name Treatment name
#' @return Patchwork plot object
create_modern_plot <- function(first_data, tenth_data, treatment_name) {
  color_palette <- c(
    "A" = "#D32F2F",   # Deep Red
    "U" = "#457B9D",   # Steel Blue
    "C" = "#2A9D8F",   # Persian Green
    "G" = "#F4A261"    # Sandy Orange
  )

  bar_theme <- theme_minimal() +
    theme(
      axis.text.x    = element_text(size = 22, color = "#1D3557"),
      axis.text.y    = element_text(size = 22, color = "#1D3557"),
      axis.title.y   = element_text(size = 24, color = "#1D3557", margin = margin(r = 5)),
      axis.title.x   = element_blank(),
      legend.position  = "right",
      legend.text      = element_text(size = 22, color = "#1D3557"),
      legend.title     = element_text(size = 24, face = "bold", color = "#1D3557"),
      legend.key.size  = unit(1.5, "lines"),
      panel.grid.major.y = element_line(color = "#E8E8E8", linewidth = 0.5),
      panel.grid.major.x = element_blank(),
      panel.background   = element_rect(fill = "#FFFFFF", color = "#1D3557", linewidth = 0.3),
      plot.margin        = margin(10, 10, 10, 10)
    )

  p_1st <- ggplot(first_data, aes(x = group, y = mean_percentage, fill = nucleotide)) +
    geom_bar(stat = "identity", position = "stack", width = 0.6) +
    scale_fill_manual(values = color_palette, name = "Nucleotide", drop = FALSE) +
    scale_y_continuous(labels = percent_format(scale = 1), breaks = seq(0, 100, 20)) +
    coord_cartesian(ylim = c(0, 100)) +
    labs(y = "Percentage (%)") +
    bar_theme +
    guides(fill = guide_legend(nrow = 4, byrow = FALSE))

  p_10th <- ggplot(tenth_data, aes(x = group, y = mean_percentage, fill = nucleotide)) +
    geom_bar(stat = "identity", position = "stack", width = 0.6) +
    scale_fill_manual(values = color_palette, name = "Nucleotide", drop = FALSE) +
    scale_y_continuous(labels = percent_format(scale = 1), breaks = seq(0, 100, 20)) +
    coord_cartesian(ylim = c(0, 100)) +
    labs(y = "Percentage (%)") +
    bar_theme +
    guides(fill = "none")

  (p_1st + labs(tag = "1st Position")) / (p_10th + labs(tag = "10th Position")) +
    plot_annotation(
      theme = theme(plot.tag = element_text(size = 28, face = "bold", color = "#1D3557"))
    )
}

#' Generate all group comparison plots for nucleotide distribution
#'
#' @param data Data list from load_data()
generate_all_plots <- function(data, output_dir, formats = c("png", "pdf")) {
  # Groups present in the nucleotide distribution data (replicate suffix stripped)
  available_groups <- unique(str_replace(
    c(data$first_nt$sample, data$tenth_nt$sample),
    "_rep\\d+$",
    ""
  ))

  # Generate plot for each group pair in sample_map
  for (i in seq_len(nrow(data$sample_map))) {
    control_groups <- parse_group_names(
      data$sample_map$Control_sample[i],
      sprintf("Control_sample in row %d", i)
    )
    treated_group <- parse_group_names(
      data$sample_map$Treated_sample[i],
      sprintf("Treated_sample in row %d", i),
      allow_multiple = FALSE
    )[[1]]

    validate_comparison_groups(control_groups, treated_group, available_groups)

    # Treatment name (capitalize first letter)
    treatment_name <- paste0(toupper(substr(treated_group, 1, 1)), substr(treated_group, 2, nchar(treated_group)))

    # Filesystem-safe slugs (multi-control joined with "_and_")
    treated_slug <- make_group_slug(treated_group)
    control_slug <- make_group_slug(control_groups)

    control_label <- paste(control_groups, collapse = ", ")
    message(sprintf("Generating plots for group: %s vs %s", control_label, treated_group))

    # Process 1st nucleotide data (mean across replicates)
    first_nt_group <- process_nt_group_data(data$first_nt, control_groups, treated_group)

    # Process 10th nucleotide data (mean across replicates)
    tenth_nt_group <- process_nt_group_data(data$tenth_nt, control_groups, treated_group)

    # Create combined modern plot using patchwork
    p_combined <- create_modern_plot(first_nt_group, tenth_nt_group, treatment_name)

    if ("png" %in% formats) {
      # Save as PNG (300ppi)
      png_file <- file.path(output_dir, sprintf("pirna_nt_distribution_%s_vs_%s_combined.png", treated_slug, control_slug))
      ggsave(
        filename = png_file,
        plot = p_combined,
        width = 10,
        height = 10,
        units = "in",
        dpi = 300
      )
      message(sprintf("  Saved PNG: %s", png_file))
    }

    if ("pdf" %in% formats) {
      # Save as PDF (vector format)
      pdf_file <- file.path(output_dir, sprintf("pirna_nt_distribution_%s_vs_%s_combined.pdf", treated_slug, control_slug))
      ggsave(
        filename = pdf_file,
        plot = p_combined,
        width = 10,
        height = 10,
        units = "in",
        device = pdf
      )
      message(sprintf("  Saved PDF: %s", pdf_file))
    }
  }

  message("All plots saved to ", output_dir)
}

# Main execution
main <- function() {
  args <- parse_cli_args()
  if (!dir.exists(args$output_dir)) {
    dir.create(args$output_dir, recursive = TRUE)
  }

  message("Loading data...")
  data <- load_data(args$first_nt, args$tenth_nt, args$sample_map)

  message("Generating nucleotide distribution paired comparison plots (mean of replicates)...")
  generate_all_plots(data, args$output_dir, args$formats)

  message("Done!")
}

# Run main function
main()
