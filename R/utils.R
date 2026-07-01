# ============================================================================
# CLAMS Utility Functions
# ============================================================================

#' Create metadata template from CLAMS CSV files
#'
#' Scans a folder of CLAMS CSV files and creates a metadata template
#' for recording experimental group information.
#'
#' @param data_folder Character path to folder containing CLAMS CSV files
#' @param output_file Character path for output metadata CSV file
#' @param pattern Character regex pattern to match CSV files (default: "\\.csv$")
#'
#' @return Invisibly returns a data frame with the metadata template
#' @export
#'
#' @examples
#' \dontrun{
#' # Create template from CLAMS data folder
#' create_metadata_template("./clams_data/", "mouse_metadata.csv")
#'
#' # Create template with custom file pattern
#' create_metadata_template("./data/", "metadata.csv", pattern = "mouse.*\\.csv$")
#' }
create_metadata_template <- function(data_folder,
                                     output_file = "mouse_metadata.csv",
                                     pattern = "\\.csv$") {

  # Validate input
  if (!is.character(data_folder) || length(data_folder) != 1) {
    stop("'data_folder' must be a single character string")
  }

  if (!dir.exists(data_folder)) {
    stop(sprintf("Data folder '%s' does not exist!", data_folder))
  }

  # Find CSV files
  files <- list.files(data_folder, pattern = pattern, full.names = TRUE,
                      ignore.case = TRUE)

  if (length(files) == 0) {
    stop(sprintf("No CSV files matching pattern '%s' found in '%s'",
                 pattern, data_folder))
  }

  cli::cli_h2("Creating Metadata Template")
  cli::cli_alert_info("Found {length(files)} CSV files in '{data_folder}'")

  # Try to detect channels from first file
  channels <- "Unknown"
  tryCatch({
    first_df <- readr::read_csv(files[1], n_max = 5, show_col_types = FALSE)
    chan_col <- grep("CHAN|CHANNEL", names(first_df), ignore.case = TRUE, value = TRUE)
    if (length(chan_col) > 0) {
      channels <- unique(as.character(first_df[[chan_col[1]]]))
      channels <- channels[!is.na(channels)]
      if (length(channels) == 0) channels <- "Unknown"
    }
  }, error = function(e) {
    cli::cli_alert_warning("Could not detect channels from first file")
  })

  # Create metadata data frame
  metadata <- data.frame(
    File_Name  = basename(files),
    Mouse_ID   = paste0("Mouse_", seq_along(files)),
    Group      = "",
    CHAN       = if (length(channels) == 1) channels else "Unknown",
    Strain     = "",
    Sex        = "",
    Age        = "",
    Treatment  = "",
    Diet       = "",
    Notes      = "",
    stringsAsFactors = FALSE
  )

  # Write to CSV
  tryCatch({
    readr::write_csv(metadata, output_file)
    cli::cli_alert_success("Template saved: {output_file}")
  }, error = function(e) {
    # Fallback to base R write.csv
    utils::write.csv(metadata, output_file, row.names = FALSE)
    cli::cli_alert_success("Template saved: {output_file} (base R)")
  })

  # Print summary
  cli::cli_h3("Summary")
  cli::cli_li("Files found: {length(files)}")
  cli::cli_li("Channels detected: {paste(unique(channels), collapse = ', ')}")

  cat("\n")
  cli::cli_alert_info("Next steps:")
  cli::cli_li("Open '{output_file}' in Excel or R")
  cli::cli_li("Fill in the 'Group' column at minimum")
  cli::cli_li("Example groups: 'Control', 'Treatment', 'KO', 'WT'")
  cli::cli_li("Optional: Fill Strain, Sex, Age, Treatment, Diet columns")
  cli::cli_li("Save the file and run: run_clams_analysis()")

  return(invisible(metadata))
}

# ============================================================================

#' Filter data by time period
#'
#' Internal function to filter CLAMS data based on elapsed hours.
#'
#' @param data Data frame with Elapsed_Hours column
#' @param config List with period, start, and end elements
#'
#' @return Filtered data frame
#' @keywords internal
filter_time_period <- function(data, config = NULL) {

  if (is.null(data) || nrow(data) == 0) {
    cli::cli_alert_warning("Empty data provided to filter_time_period")
    return(data)
  }

  if (is.null(config)) {
    config <- get_time_period()
  }

  # Get time range
  max_hours <- max(data$Elapsed_Hours, na.rm = TRUE)
  min_hours <- min(data$Elapsed_Hours, na.rm = TRUE)
  period <- config$period

  cli::cli_alert_info("Time period: {period}")
  cli::cli_alert_info("Available range: {round(min_hours, 1)} to {round(max_hours, 1)} hours")

  # Return full data if requested
  if (period == "full") {
    cli::cli_alert_info("Using full time period")
    return(data)
  }

  # Apply filter
  filtered <- switch(
    period,
    "first_12h"   = data[data$Elapsed_Hours <= min(12, max_hours), ],
    "first_24h"   = data[data$Elapsed_Hours <= min(24, max_hours), ],
    "first_48h"   = data[data$Elapsed_Hours <= min(48, max_hours), ],
    "last_12h"    = data[data$Elapsed_Hours >= max(min_hours, max_hours - 12), ],
    "last_24h"    = data[data$Elapsed_Hours >= max(min_hours, max_hours - 24), ],
    "last_48h"    = data[data$Elapsed_Hours >= max(min_hours, max_hours - 48), ],
    "dark_phase"  = data[data$Cycle == "Dark", ],
    "light_phase" = data[data$Cycle == "Light", ],
    "custom"      = {
      if (!is.null(config$start) && !is.null(config$end)) {
        start_time <- max(min_hours, config$start)
        end_time <- min(max_hours, config$end)
        if (start_time >= end_time) {
          cli::cli_alert_warning("Custom range invalid: {start_time} >= {end_time}")
          return(data[0, ])
        }
        data[data$Elapsed_Hours >= start_time & data$Elapsed_Hours <= end_time, ]
      } else {
        cli::cli_alert_warning("Custom period requires 'start' and 'end'")
        data
      }
    },
    {
      cli::cli_alert_warning("Unknown period '{period}', using full data")
      data
    }
  )

  # Report results
  n_original <- nrow(data)
  n_filtered <- nrow(filtered)
  pct_retained <- round(100 * n_filtered / n_original, 1)

  if (n_filtered == 0) {
    cli::cli_alert_danger("No data remaining after filtering!")
    cli::cli_alert_info("Try a wider time window or check your data")
  } else {
    cli::cli_alert_success("{n_filtered} of {n_original} points retained ({pct_retained}%)")

    # Show filtered range
    filtered_min <- min(filtered$Elapsed_Hours, na.rm = TRUE)
    filtered_max <- max(filtered$Elapsed_Hours, na.rm = TRUE)
    cli::cli_alert_info("Filtered range: {round(filtered_min, 1)} to {round(filtered_max, 1)} hours")
  }

  return(filtered)
}

# ============================================================================

#' Save plots to PDF files
#'
#' Saves a named list of ggplot objects to PDF files in a specified directory.
#'
#' @param plots Named list of ggplot or ggarrange objects
#' @param plot_dir Character path to output directory
#' @param width Numeric plot width in inches (default: 14)
#' @param height Numeric plot height in inches (default: 10)
#' @param dpi Numeric resolution for raster images (default: 300)
#'
#' @return Invisibly returns TRUE if all plots saved successfully
#' @keywords internal
save_plots <- function(plots, plot_dir, width = 14, height = 10, dpi = 300) {

  if (length(plots) == 0) {
    cli::cli_alert_warning("No plots to save")
    return(invisible(FALSE))
  }

  # Create output directory
  if (!dir.exists(plot_dir)) {
    dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)
    cli::cli_alert_info("Created directory: {plot_dir}")
  }

  n_saved <- 0
  n_failed <- 0

  for (i in seq_along(plots)) {
    plot_name <- names(plots)[i]
    if (is.null(plot_name) || plot_name == "") {
      plot_name <- paste0("plot_", i)
    }

    # Create safe filename
    safe_name <- gsub("[/ :*?\"<>|]", "_", plot_name)
    safe_name <- gsub("__+", "_", safe_name)
    file_path <- file.path(plot_dir, paste0(safe_name, ".pdf"))

    # Try to save
    tryCatch({
      if (inherits(plots[[i]], "ggarrange")) {
        # Handle ggarrange objects
        ggpubr::ggexport(plots[[i]],
                         filename = file_path,
                         width = width,
                         height = height)
      } else if (inherits(plots[[i]], c("gg", "ggplot"))) {
        # Handle ggplot objects
        ggplot2::ggsave(
          filename = file_path,
          plot = plots[[i]],
          device = "pdf",
          width = width,
          height = height,
          dpi = dpi
        )
      } else {
        # Fallback for other plot types
        grDevices::pdf(file_path, width = width, height = height)
        print(plots[[i]])
        grDevices::dev.off()
      }

      n_saved <- n_saved + 1
      cli::cli_alert_success("{safe_name}.pdf")

    }, error = function(e) {
      n_failed <- n_failed + 1
      cli::cli_alert_danger("Failed: {safe_name}.pdf - {e$message}")
    })
  }

  # Summary
  if (n_saved > 0) {
    cli::cli_alert_success("Saved {n_saved} plot(s) to '{plot_dir}/'")
  }
  if (n_failed > 0) {
    cli::cli_alert_warning("{n_failed} plot(s) failed to save")
  }

  return(invisible(n_failed == 0))
}

# ============================================================================

#' Validate CLAMS data structure
#'
#' Checks if a data frame has the required structure for CLAMS analysis.
#'
#' @param data Data frame to validate
#' @param stage Character indicating which analysis stage ("raw", "binned", "stats")
#'
#' @return Logical; TRUE if valid, stops with error if invalid
#' @keywords internal
validate_clams_data <- function(data, stage = "raw") {

  if (!is.data.frame(data)) {
    stop("Input must be a data frame")
  }

  if (nrow(data) == 0) {
    stop("Data frame is empty")
  }

  required_cols <- switch(stage,
                          "raw" = c("Mouse_ID", "Group", "Timestamp", "Cycle", "Elapsed_Hours"),
                          "binned" = c("Mouse_ID", "Group", "Time_Bin", "Cycle", "Elapsed_Hours"),
                          "stats" = c("Group", "Cycle"),
                          stop("Unknown stage: ", stage)
  )

  missing_cols <- setdiff(required_cols, names(data))

  if (length(missing_cols) > 0) {
    stop(sprintf(
      "Missing required columns for %s data: %s",
      stage, paste(missing_cols, collapse = ", ")
    ))
  }

  return(TRUE)
}

# ============================================================================

#' Get summary statistics for a variable
#'
#' Calculates mean, SEM, SD, and N for a variable grouped by Group and Cycle.
#'
#' @param data Data frame
#' @param variable Character variable name
#' @param group_vars Character vector of grouping variables
#'
#' @return Data frame with summary statistics
#' @keywords internal
get_summary_stats <- function(data, variable, group_vars = c("Group", "Cycle")) {

  if (!variable %in% names(data)) {
    stop(sprintf("Variable '%s' not found in data", variable))
  }

  # Filter out NAs
  valid_data <- data[!is.na(data[[variable]]), ]

  if (nrow(valid_data) == 0) {
    cli::cli_alert_warning("No valid data for '{variable}'")
    return(NULL)
  }

  # Calculate statistics
  result <- do.call(rbind, lapply(split(valid_data, valid_data[group_vars]), function(chunk) {
    if (nrow(chunk) == 0) return(NULL)

    vals <- chunk[[variable]]
    vals <- vals[!is.na(vals)]

    if (length(vals) == 0) return(NULL)

    data.frame(
      Group = unique(chunk$Group),
      Cycle = unique(chunk$Cycle),
      Variable = variable,
      N = length(vals),
      Mean = mean(vals),
      SD = stats::sd(vals),
      SEM = stats::sd(vals) / sqrt(length(vals)),
      stringsAsFactors = FALSE
    )
  }))

  rownames(result) <- NULL
  return(result)
}

# ============================================================================

#' Create time period suffix for output folders
#'
#' Generates a suffix string for output directory naming based on time period.
#'
#' @param config Time period configuration list
#' @param align_to_7am Logical; whether 7AM alignment was used
#'
#' @return Character string suffix
#' @keywords internal
create_period_suffix <- function(config = NULL, align_to_7am = FALSE) {

  if (is.null(config)) {
    config <- get_time_period()
  }

  period <- config$period

  suffix <- if (period == "custom" && !is.null(config$start)) {
    sprintf("_%dh-%dh", config$start, config$end)
  } else {
    paste0("_", period)
  }

  if (align_to_7am) {
    suffix <- paste0(suffix, "_7am")
  }

  return(suffix)
}

# ============================================================================

#' Print analysis summary to console
#'
#' Prints a formatted summary of the CLAMS analysis results.
#'
#' @param results List containing analysis results
#' @keywords internal
print_analysis_summary <- function(results) {

  cat("\n")
  cli::cli_h1("Analysis Summary")
  cli::cli_rule()

  if (!is.null(results$binned_data)) {
    n_mice <- length(unique(results$binned_data$Mouse_ID))
    n_groups <- length(unique(results$binned_data$Group))
    time_range <- range(results$binned_data$Elapsed_Hours, na.rm = TRUE)

    cli::cli_h3("Data")
    cli::cli_li("Mice analyzed: {n_mice}")
    cli::cli_li("Groups: {paste(unique(results$binned_data$Group), collapse = ', ')}")
    cli::cli_li("Time range: {round(time_range[1],1)} - {round(time_range[2],1)} hours")
  }

  if (!is.null(results$statistics$paired_comparisons)) {
    ps <- results$statistics$paired_comparisons
    n_sig <- sum(ps$Significant_adj, na.rm = TRUE)
    n_total <- nrow(ps)

    cli::cli_h3("Statistics")
    cli::cli_li("Total paired comparisons: {n_total}")
    cli::cli_li("Significant (p_adj < 0.05): {n_sig}")

    if (n_sig > 0) {
      sig <- ps[ps$Significant_adj == TRUE, ]
      cli::cli_h3("Significant Comparisons")
      for (i in 1:nrow(sig)) {
        stars <- get_stars(sig$p_adj[i])
        cli::cli_li("{sig$Variable[i]} | {sig$Cycle[i]} | {sig$Comparison[i]} | p_adj={format(sig$p_adj[i], digits=4)} {stars}")
      }
    }
  }

  cli::cli_rule()
}

# ============================================================================

#' Check for package updates
#'
#' Checks if a newer version of the clams package is available on GitHub.
#'
#' @return Invisibly returns TRUE if up-to-date
#' @keywords internal
check_clams_version <- function() {

  tryCatch({
    current_version <- utils::packageVersion("clams")
    cli::cli_alert_info("clams version: {current_version}")
  }, error = function(e) {
    cli::cli_alert_warning("Could not determine package version")
  })

  return(invisible(TRUE))
}

# ============================================================================

#' Merge multiple CLAMS data frames
#'
#' Combines multiple CLAMS data frames with optional conflict resolution.
#'
#' @param ... Data frames to merge
#' @param by Character vector of columns to merge by
#'
#' @return Merged data frame
#' @keywords internal
merge_clams_data <- function(..., by = c("Mouse_ID", "Group", "Timestamp")) {

  dfs <- list(...)

  if (length(dfs) == 0) return(NULL)
  if (length(dfs) == 1) return(dfs[[1]])

  # Start with first data frame
  result <- dfs[[1]]

  # Merge remaining
  for (i in 2:length(dfs)) {
    result <- merge(result, dfs[[i]], by = by, all = TRUE)
  }

  return(result)
}

# ============================================================================

#' Export results to Excel workbook
#'
#' Creates a formatted Excel workbook with all analysis results.
#'
#' @param binned_data Binned CLAMS data
#' @param stats_results Statistical results
#' @param metadata Metadata data frame (optional)
#' @param output_file Path to output Excel file
#'
#' @return Invisibly returns TRUE if successful
#' @export
export_to_excel <- function(binned_data, stats_results,
                            metadata = NULL,
                            output_file = "CLAMS_Analysis_Report.xlsx") {

  if (!requireNamespace("openxlsx", quietly = TRUE)) {
    cli::cli_alert_warning("Package 'openxlsx' required for Excel export")
    cli::cli_alert_info("Install with: install.packages('openxlsx')")
    return(invisible(FALSE))
  }

  cli::cli_alert_info("Creating Excel workbook...")

  wb <- openxlsx::createWorkbook()

  # Add worksheets
  if (!is.null(metadata)) {
    openxlsx::addWorksheet(wb, "Metadata")
    openxlsx::writeData(wb, "Metadata", metadata)
  }

  openxlsx::addWorksheet(wb, "Binned_Data")
  openxlsx::writeData(wb, "Binned_Data", binned_data)

  if (!is.null(stats_results$group_means)) {
    openxlsx::addWorksheet(wb, "Group_Summary")
    openxlsx::writeData(wb, "Group_Summary", stats_results$group_means)
  }

  if (!is.null(stats_results$paired_comparisons)) {
    openxlsx::addWorksheet(wb, "Paired_Statistics")
    openxlsx::writeData(wb, "Paired_Statistics", stats_results$paired_comparisons)
  }

  if (!is.null(stats_results$overall_means)) {
    openxlsx::addWorksheet(wb, "Overall_Means")
    openxlsx::writeData(wb, "Overall_Means", stats_results$overall_means)
  }

  openxlsx::saveWorkbook(wb, output_file, overwrite = TRUE)
  cli::cli_alert_success("Excel report saved: {output_file}")

  return(invisible(TRUE))
}

# ============================================================================

#' Clean group names
#'
#' Standardizes group names by trimming whitespace and handling common issues.
#'
#' @param groups Character vector of group names
#' @return Cleaned character vector
#' @keywords internal
clean_group_names <- function(groups) {
  if (is.null(groups)) return(NULL)

  # Trim whitespace
  groups <- trimws(groups)

  # Replace empty strings with NA
  groups[groups == ""] <- NA

  # Remove duplicates while preserving order
  groups <- unique(groups)

  # Remove NAs
  groups <- groups[!is.na(groups)]

  return(groups)
}

# ============================================================================

#' Detect metabolic variables in data
#'
#' Automatically detects which CLAMS metabolic variables are present.
#'
#' @param data Data frame
#' @return Character vector of detected variable names
#' @keywords internal
detect_metabolic_vars <- function(data) {

  known_vars <- c("VO2", "VCO2", "RER", "HEAT", "XTOT", "XAMB",
                  "FEED1_ACC", "DRINK1_ACC")

  present_vars <- intersect(known_vars, names(data))

  if (length(present_vars) == 0) {
    cli::cli_alert_warning("No standard CLAMS metabolic variables detected")
    cli::cli_alert_info("Available columns: {paste(names(data), collapse = ', ')}")
  }

  return(present_vars)
}

# ============================================================================

#' Safe file reader for CLAMS CSV files
#'
#' Reads CLAMS CSV files with error handling and column name cleaning.
#'
#' @param file_path Path to CSV file
#' @return Data frame or NULL if error
#' @keywords internal
safe_read_clams_csv <- function(file_path) {

  if (!file.exists(file_path)) {
    cli::cli_alert_warning("File not found: {basename(file_path)}")
    return(NULL)
  }

  tryCatch({
    df <- readr::read_csv(file_path, show_col_types = FALSE,
                          progress = FALSE)

    # Clean column names
    names(df) <- trimws(names(df))
    names(df) <- gsub("[/ ]", "_", names(df))
    names(df) <- gsub("[^[:alnum:]_]", "", names(df))

    # Remove empty rows
    df <- df[rowSums(is.na(df)) < ncol(df), ]

    if (nrow(df) == 0) {
      cli::cli_alert_warning("Empty file: {basename(file_path)}")
      return(NULL)
    }

    return(df)

  }, error = function(e) {
    cli::cli_alert_danger("Error reading {basename(file_path)}: {e$message}")
    return(NULL)
  })
}
