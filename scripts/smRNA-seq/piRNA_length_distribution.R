#' Plot piRNA Length Distribution (RPM-normalized) - Group Comparison
#'
#' This script generates comparison plots for piRNA length distribution.
#' Control_sample may contain multiple group names separated by semicolons.
#' Each row from sample_map.csv generates a separate comparison plot.
#' Reads are normalized using RPM (Reads Per Million) based on filtered_reads from filtered_read_counts.tsv.
#' Per-sample and group-level length RPM tables are written as TSV files.
#'
#' @author Yongkang Guo
#' @date 2025-01-23

# Load required packages
library(optparse)
library(tidyverse)
library(ggplot2)
library(patchwork)

DEFAULT_LENGTH_DIST_REL <- "data/processed/sugp1_smRNA-seq_20260822/transposon_dedrived_pirna_stats/length_distribution.tsv"
DEFAULT_FILTER_SUMMARY_REL <- "data/interim/sugp1_smRNA-seq_20260822/structure_rna_filtered/filtered_read_counts.tsv"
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
    make_option("--length-dist", type = "character", default = NULL, dest = "length_dist",
                help = "Path to length_distribution.tsv"),
    make_option("--filter-summary", type = "character", default = NULL, dest = "filter_summary",
                help = "Path to structure_rna_filtered/filtered_read_counts.tsv"),
    make_option("--sample-map", type = "character", default = NULL, dest = "sample_map",
                help = "Path to sample_map.csv"),
    make_option("--output-dir", type = "character", default = NULL, dest = "output_dir",
                help = "Output directory for TSVs and plots"),
    make_option("--format", type = "character", default = "png,pdf", dest = "format",
                help = "Comma-separated output formats: png, pdf [default: %default]"),
    make_option("--length-min", type = "integer", default = 24L, dest = "length_min",
                help = "Minimum piRNA length to plot [default: %default]"),
    make_option("--length-max", type = "integer", default = 35L, dest = "length_max",
                help = "Maximum piRNA length to plot [default: %default]")
  )

  opts <- parse_args(OptionParser(option_list = option_list))
  # Resolve here::here() lazily only when any default path is needed.
  need_repo_root <- is.null(opts$length_dist) || is.null(opts$filter_summary) ||
    is.null(opts$sample_map) || is.null(opts$output_dir)
  repo_root <- if (need_repo_root) here::here() else NULL

  if (is.na(opts$length_min) || is.na(opts$length_max) ||
      opts$length_min < 1L || opts$length_min > opts$length_max) {
    stop("Invalid length range: --length-min must be >= 1 and <= --length-max.")
  }

  list(
    length_dist = opts$length_dist %||% file.path(repo_root, DEFAULT_LENGTH_DIST_REL),
    filter_summary = opts$filter_summary %||% file.path(repo_root, DEFAULT_FILTER_SUMMARY_REL),
    sample_map = opts$sample_map %||% file.path(repo_root, DEFAULT_SAMPLE_MAP_REL),
    output_dir = opts$output_dir %||% file.path(repo_root, DEFAULT_OUTPUT_DIR_REL),
    formats = parse_formats(opts$format),
    length_min = opts$length_min,
    length_max = opts$length_max
  )
}

#' Load data files
#'
#' @param length_dist_file Path to length_distribution.tsv
#' @param filter_summary_file Path to filtered_read_counts.tsv
#' @param sample_map_file Path to sample_map.csv
#' @return List containing loaded data frames
load_data <- function(length_dist_file, filter_summary_file, sample_map_file) {
  # Load length distribution
  length_dist <- read_tsv(
    length_dist_file,
    col_types = cols(
      sample = col_character(),
      length = col_integer(),
      count = col_integer()
    )
  )

  # Load filter summary for effective reads (filtered_reads)
  filter_summary <- read_tsv(
    filter_summary_file,
    col_types = cols(
      sample = col_character(),
      input_reads = col_integer(),
      filtered_reads = col_integer(),
      retained_pct = col_double()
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
    length_dist = length_dist,
    filter_summary = filter_summary,
    sample_map = sample_map
  )
}

#' Parse group names from a sample map cell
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

#' Validate groups for one sample map comparison
#'
#' @param control_groups Character vector of control group names
#' @param treated_group Treated group name
#' @param available_groups Group names available in the RPM summary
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
      "Sample map group(s) not found in length distribution data: ",
      paste(missing_groups, collapse = ", ")
    )
  }
}

#' Create a filesystem-safe group slug
#'
#' @param groups Character vector of group names
#' @return Lowercase slug joined with `_and_`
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

#' Calculate RPM (Reads Per Million) normalization
#'
#' @param count Raw count
#' @param total_reads Total effective reads for normalization
#' @return RPM value
calculate_rpm <- function(count, total_reads) {
  (count / total_reads) * 1e6
}

#' Compute per-sample length RPM
#'
#' RPM = count / filtered_reads * 1e6. Group names are derived by stripping
#' the `_repX` suffix from sample IDs. Lengths in 24-35 nt that are absent
#' from the input counts are filled with 0 so exported RPM tables are complete.
#'
#' @param data Data list from load_data()
#' @param length_min Minimum length (nt) to include
#' @param length_max Maximum length (nt) to include
#' @return Data frame with sample, length, count, filtered_reads, rpm, group_name
compute_sample_rpm <- function(data, length_min = 24L, length_max = 35L) {
  sample_rpm <- data$length_dist %>%
    complete(
      sample,
      length = length_min:length_max,
      fill = list(count = 0L)
    ) %>%
    filter(length >= length_min, length <= length_max) %>%
    left_join(
      data$filter_summary %>% select(sample, filtered_reads),
      by = "sample"
    ) %>%
    mutate(
      rpm = calculate_rpm(count, filtered_reads),
      group_name = str_replace(sample, "_rep\\d+$", "")
    )

  missing_lib <- sample_rpm %>%
    filter(is.na(filtered_reads)) %>%
    distinct(sample)
  if (nrow(missing_lib) > 0) {
    stop(
      "Missing filtered_reads for sample(s): ",
      paste(missing_lib$sample, collapse = ", ")
    )
  }

  sample_rpm
}

#' Process length distribution data with RPM normalization
#'
#' @param sample_rpm Per-sample RPM data frame from compute_sample_rpm()
#' @return Processed data frame with mean ± SD RPM per group
process_length_dist <- function(sample_rpm) {
  sample_rpm %>%
    group_by(group_name, length) %>%
    summarise(
      rpm_mean = mean(rpm, na.rm = TRUE),
      rpm_sd   = sd(rpm, na.rm = TRUE),
      n        = n(),
      .groups  = "drop"
    ) %>%
    mutate(rpm_sd = replace_na(rpm_sd, 0))
}

#' Export per-sample and group-level length RPM tables
#'
#' Writes three TSV files:
#' - pirna_length_rpm.tsv: per-sample RPM (long format)
#' - pirna_length_rpm_matrix.tsv: length x sample RPM matrix
#' - pirna_length_rpm_summary.tsv: group mean ± SD RPM used for plotting
#'
#' @param sample_rpm Per-sample RPM data frame from compute_sample_rpm()
#' @param length_dist_df Group summary from process_length_dist()
#' @param output_dir Output directory
export_length_rpm <- function(sample_rpm, length_dist_df, output_dir) {
  sample_tbl <- sample_rpm %>%
    select(sample, group_name, length, count, filtered_reads, rpm) %>%
    arrange(group_name, sample, length)
  sample_file <- file.path(output_dir, "pirna_length_rpm.tsv")
  write_tsv(sample_tbl, sample_file)
  message(sprintf("  Saved per-sample RPM: %s (%d rows)", sample_file, nrow(sample_tbl)))

  rpm_matrix <- sample_rpm %>%
    select(length, sample, rpm) %>%
    pivot_wider(names_from = sample, values_from = rpm, values_fill = 0) %>%
    arrange(length)
  matrix_file <- file.path(output_dir, "pirna_length_rpm_matrix.tsv")
  write_tsv(rpm_matrix, matrix_file)
  message(sprintf(
    "  Saved RPM matrix: %s (%d lengths x %d samples)",
    matrix_file, nrow(rpm_matrix), ncol(rpm_matrix) - 1
  ))

  summary_file <- file.path(output_dir, "pirna_length_rpm_summary.tsv")
  write_tsv(
    length_dist_df %>% arrange(group_name, length),
    summary_file
  )
  message(sprintf(
    "  Saved group RPM summary: %s (%d rows)",
    summary_file, nrow(length_dist_df)
  ))
}

#' Run a two-group Wilcoxon rank-sum / Mann-Whitney U test
#'
#' Uses non-missing replicate values only. Both groups require at least two
#' replicates before the Wilcoxon rank-sum / Mann-Whitney U test is run.
#'
#' @param x Numeric values for the first group
#' @param y Numeric values for the second group
#' @return A tibble containing the P value and test method or status
run_two_group_test <- function(x, y) {
  x <- x[!is.na(x)]
  y <- y[!is.na(y)]

  if (length(x) < 2 || length(y) < 2) {
    return(tibble(P_value = NA_real_, Method = "insufficient replicates"))
  }

  test_result <- tryCatch(
    wilcox.test(x, y),
    error = function(e) NULL
  )

  if (is.null(test_result)) {
    return(tibble(P_value = NA_real_, Method = "test failed"))
  }

  tibble(P_value = test_result$p.value, Method = "Wilcoxon rank-sum")
}

#' Print per-length significance results for a group comparison
#'
#' P values are annotated as significance levels in the terminal output.
#'
#' @param data Data list from load_data()
#' @param control_group Control group name
#' @param treated_group Treated group name
print_significance_per_length <- function(
    data,
    control_group,
    treated_group,
    length_min = 24L,
    length_max = 35L
) {
  significance_results <- compute_sample_rpm(
    data,
    length_min = length_min,
    length_max = length_max
  ) %>%
    filter(group_name %in% c(control_group, treated_group)) %>%
    group_by(length) %>%
    summarise(
      control_values = list(rpm[group_name == control_group]),
      treated_values = list(rpm[group_name == treated_group]),
      .groups = "drop"
    ) %>%
    rowwise() %>%
    mutate(test_result = list(run_two_group_test(control_values, treated_values))) %>%
    unnest_wider(test_result) %>%
    mutate(
      Significance = case_when(
        is.na(P_value) ~ "NA",
        P_value < 0.001 ~ "***",
        P_value < 0.01 ~ "**",
        P_value < 0.05 ~ "*",
        TRUE ~ "ns"
      )
    ) %>%
    select(length, P_value, Significance, Method)

  message(sprintf(
    "Significance per length: %s vs %s", control_group, treated_group
  ))
  print(significance_results)
  # Print legend for significance symbols used in the table above
  message("Significance levels: *** p < 0.001, ** p < 0.01, * p < 0.05, ns not significant, NA not testable.")
}

#' Create deterministic colors, line types, and shapes
#'
#' @param control_groups Character vector of control group names
#' @param treated_group Treated group name
#' @return Named style vectors for all plotted groups
create_group_styles <- function(control_groups, treated_group) {
  group_names <- c(control_groups, treated_group)
  base_control_colors <- c(
    "#457B9D", "#F4A261", "#2A9D8F", "#6A4C93", "#E9C46A"
  )

  if (length(control_groups) <= length(base_control_colors)) {
    control_colors <- base_control_colors[seq_along(control_groups)]
  } else {
    control_colors <- grDevices::hcl.colors(
      length(control_groups), palette = "Dark 3"
    )
  }

  control_linetypes <- rep(
    c("solid", "longdash", "dotdash", "twodash"),
    length.out = length(control_groups)
  )
  control_shapes <- rep(
    c(16, 17, 18, 7, 8),
    length.out = length(control_groups)
  )

  list(
    colors = setNames(c(control_colors, "#E63946"), group_names),
    linetypes = setNames(c(control_linetypes, "dashed"), group_names),
    shapes = setNames(c(control_shapes, 15), group_names)
  )
}

#' Plot piRNA length distribution for a group comparison with modern styling
#'
#' @param length_dist_df Full length distribution data (mean ± SD per group)
#' @param control_groups Character vector of control group names
#' @param treated_group Treated group name (e.g., "SUGP1")
#' @return ggplot object
plot_length_group <- function(
    length_dist_df,
    control_groups,
    treated_group,
    length_min = 24L,
    length_max = 35L
) {
  group_names <- c(control_groups, treated_group)
  group_labels <- if (length(control_groups) == 1L) {
    c("Control", "Treated")
  } else {
    group_names
  }
  group_styles <- create_group_styles(control_groups, treated_group)

  plot_data <- length_dist_df %>%
    filter(group_name %in% group_names) %>%
    mutate(
      group = factor(group_name, levels = group_names),
      ribbon_ymin = pmax(0, rpm_mean - rpm_sd)
    )

  ggplot(
    plot_data,
    aes(x = length, y = rpm_mean, color = group, fill = group, group = group)
  ) +
    geom_ribbon(
      aes(ymin = ribbon_ymin, ymax = rpm_mean + rpm_sd),
      alpha = 0.2, color = NA
    ) +
    geom_line(aes(linetype = group), linewidth = 1.2) +
    geom_point(aes(shape = group), size = 3.5) +
    scale_color_manual(
      values = group_styles$colors,
      breaks = group_names,
      labels = group_labels,
      name = NULL
    ) +
    scale_fill_manual(
      values = group_styles$colors,
      breaks = group_names,
      labels = group_labels,
      name = NULL
    ) +
    scale_linetype_manual(
      values = group_styles$linetypes,
      breaks = group_names,
      labels = group_labels,
      name = NULL
    ) +
    scale_shape_manual(
      values = group_styles$shapes,
      breaks = group_names,
      labels = group_labels,
      name = NULL
    ) +
    labs(
      x = "piRNA Length (nt)",
      y = "Normalized counts (RPM)"
    ) +
    theme_minimal() +
    theme(
      axis.text        = element_text(size = 20, color = "#1D3557"),
      axis.title       = element_text(size = 22, color = "#1D3557"),
      legend.position  = c(0.98, 0.98),
      legend.justification = c(1, 1),
      legend.text      = element_text(size = 20, color = "#1D3557"),
      legend.title     = element_text(size = 22, face = "bold", color = "#1D3557"),
      panel.grid.major.y = element_line(color = "#E8E8E8", linewidth = 0.5),
      panel.grid.major.x = element_line(color = "#E8E8E8", linewidth = 0.5),
      panel.background = element_rect(fill = "#FFFFFF", color = "#1D3557", linewidth = 0.3),
      plot.margin      = margin(10, 10, 10, 10)
    ) +
    scale_x_continuous(breaks = length_min:length_max, limits = c(length_min, length_max)) +
    guides(
      color = guide_legend(override.aes = list(linewidth = 1.2, size = 4)),
      fill  = "none"
    )
}

#' Generate all group comparison plots
#'
#' @param data Data list from load_data()
#' @param output_dir Output directory for TSVs and plots
#' @param formats Character vector of output formats (`png`, `pdf`)
#' @param length_min Minimum piRNA length (nt)
#' @param length_max Maximum piRNA length (nt)
generate_all_plots <- function(
    data,
    output_dir,
    formats = c("png", "pdf"),
    length_min = 24L,
    length_max = 35L
) {
  # Process data
  sample_rpm <- compute_sample_rpm(data, length_min = length_min, length_max = length_max)
  length_dist_df <- process_length_dist(sample_rpm)
  export_length_rpm(sample_rpm, length_dist_df, output_dir)

  available_groups <- unique(length_dist_df$group_name)

  # Generate one plot for each comparison in the sample map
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

    validate_comparison_groups(
      control_groups,
      treated_group,
      available_groups
    )

    control_label <- paste(control_groups, collapse = ", ")
    message(sprintf(
      "Generating plot for groups: %s vs %s",
      control_label,
      treated_group
    ))

    for (control_group in control_groups) {
      print_significance_per_length(
        data,
        control_group,
        treated_group,
        length_min = length_min,
        length_max = length_max
      )
    }

    # Create plot using all replicates in each group
    p <- plot_length_group(
      length_dist_df,
      control_groups,
      treated_group,
      length_min = length_min,
      length_max = length_max
    )
    treated_slug <- make_group_slug(treated_group)
    control_slug <- make_group_slug(control_groups)

    if ("png" %in% formats) {
      # Save as PNG (300ppi)
      png_file <- file.path(
        output_dir,
        sprintf(
          "pirna_length_distribution_%s_vs_%s.png",
          treated_slug,
          control_slug
        )
      )
      ggsave(
        filename = png_file,
        plot = p,
        width = 8,
        height = 5,
        units = "in",
        dpi = 300
      )
      message(sprintf("  Saved PNG: %s", png_file))
    }

    if ("pdf" %in% formats) {
      # Save as PDF (vector format)
      pdf_file <- file.path(
        output_dir,
        sprintf(
          "pirna_length_distribution_%s_vs_%s.pdf",
          treated_slug,
          control_slug
        )
      )
      ggsave(
        filename = pdf_file,
        plot = p,
        width = 8,
        height = 5,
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
  data <- load_data(args$length_dist, args$filter_summary, args$sample_map)

  message("Processing length distribution...")
  generate_all_plots(
    data,
    output_dir = args$output_dir,
    formats = args$formats,
    length_min = args$length_min,
    length_max = args$length_max
  )

  message("Done!")
}

# Run main function
main()
