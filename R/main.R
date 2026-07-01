# ============================================================================
# CLAMS Main Analysis Pipeline
# ============================================================================

#' Run complete CLAMS metabolic data analysis
#'
#' Main pipeline function that orchestrates the entire CLAMS data analysis
#' workflow including data loading, time alignment, statistical analysis,
#' and publication-ready visualization.
#'
#' @param data_folder Character path to folder containing CLAMS CSV files
#' @param metadata_file Character path to metadata CSV file
#' @param time_period Character time period selection (see Details)
#' @param time_start Numeric start time in hours for "custom" period
#' @param time_end Numeric end time in hours for "custom" period
#' @param align_to_7am Logical; align all groups to 7:00 AM light cycle start
#' @param output_dir Character path to base output directory
#' @param paired_only Logical; if TRUE, only show significant paired comparisons
#' @param show_pvalues Logical; if TRUE, display p_adj values on plot brackets
#' @param save_plots Logical; if TRUE, save plots to PDF files
#' @param save_data Logical; if TRUE, save processed data to CSV files
#' @param verbose Logical; if TRUE, print detailed progress messages
#'
#' @details
#' ## Time Period Options:
#' * `"first_48h"` - First 48 hours (default, recommended)
#' * `"first_24h"` - First 24 hours
#' * `"first_12h"` - First 12 hours
#' * `"last_48h"` - Last 48 hours
#' * `"last_24h"` - Last 24 hours
#' * `"last_12h"` - Last 12 hours
#' * `"full"` - Entire recording period
#' * `"dark_phase"` - Dark phases only (7PM-7AM)
#' * `"light_phase"` - Light phases only (7AM-7PM)
#' * `"custom"` - Custom range (requires time_start and time_end)
#'
#' @return Invisibly returns a list containing:
#'   * `raw_data` - Original loaded data
#'   * `binned_data` - Binned and filtered data
#'   * `statistics` - Statistical test results
#'   * `plots` - All generated plots
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # Basic analysis with defaults
#' results <- run_clams_analysis("./clams_data/")
#'
#' # Custom time window
#' results <- run_clams_analysis(
#'   data_folder = "./clams_data/",
#'   time_period = "custom",
#'   time_start = 12,
#'   time_end = 60
#' )
#'
#' # Show p-values on plots
#' results <- run_clams_analysis(
#'   data_folder = "./clams_data/",
#'   show_pvalues = TRUE
#' )
#'
#' # Access results
#' results$plots$Combined_Summary
#' head(results$statistics$paired_comparisons)
#' }
run_clams_analysis <- function(data_folder = "./clams_data/",
                               metadata_file = "mouse_metadata.csv",
                               time_period = "first_48h",
                               time_start = NULL,
                               time_end = NULL,
                               align_to_7am = TRUE,
                               output_dir = "output",
                               paired_only = TRUE,
                               show_pvalues = FALSE,
                               save_plots = TRUE,
                               save_data = TRUE,
                               verbose = TRUE) {

  # =========================================================================
  # Setup and Configuration
  # =========================================================================

  # Store start time for performance tracking
  start_time <- Sys.time()

  # Set time period configuration
  set_time_period(time_period, time_start, time_end)

  # Print header
  if (verbose) {
    cat("\n")
    cli::cli_h1("CLAMS Metabolic Data Analysis Pipeline")
    cli::cli_rule()
    cli::cli_h2("Configuration")
    cli::cli_li("Data folder: {data_folder}")
    cli::cli_li("Time period: {time_period}")
    cli::cli_li("Alignment: {if(align_to_7am) '7:00 AM (light cycle)' else 'Group start (t=0)'}")
    cli::cli_li("Paired only: {paired_only}")
    cli::cli_li("Show p-values: {show_pvalues}")
    cli::cli_rule()
  }

  # Validate data folder
  if (!dir.exists(data_folder)) {
    cli::cli_alert_danger("Data folder '{data_folder}' does not exist!")
    cli::cli_alert_info("Please check the path or create the folder.")
    return(invisible(NULL))
  }

  # =========================================================================
  # Step 1: Check Metadata / Create Template
  # =========================================================================

  if (!file.exists(metadata_file)) {
    cli::cli_h2("Step 1: Creating Metadata Template")
    cli::cli_alert_warning("Metadata file '{metadata_file}' not found!")
    cli::cli_alert_info("Creating template for first-time setup...")

    create_metadata_template(data_folder, metadata_file)

    cat("\n")
    cli::cli_alert_success("Template created successfully!")
    cli::cli_rule()
    cli::cli_text("Next steps:")
    cli::cli_li("1. Open '{metadata_file}' in Excel or R")
    cli::cli_li("2. Fill in the 'Group' column for each mouse")
    cli::cli_li("3. Save the file")
    cli::cli_li("4. Run this function again: run_clams_analysis()")
    cli::cli_rule()

    return(invisible(NULL))
  }

  # =========================================================================
  # Step 2: Load Data
  # =========================================================================

  cli::cli_h2("Step 1/5: Loading CLAMS Data")
  cli::cli_rule()

  clams_data <- tryCatch({
    load_clams_data(
      data_folder = data_folder,
      metadata_file = metadata_file,
      align_to_7am = align_to_7am
    )
  }, error = function(e) {
    cli::cli_alert_danger("Data loading failed: {e$message}")
    return(NULL)
  })

  if (is.null(clams_data) || nrow(clams_data) == 0) {
    cli::cli_alert_danger("No data loaded. Check your data folder and metadata file.")
    return(invisible(NULL))
  }

  # Store group info for later
  groups <- unique(clams_data$Group)
  n_mice <- length(unique(clams_data$Mouse_ID))

  # =========================================================================
  # Step 3: Bin and Filter Data
  # =========================================================================

  cli::cli_h2("Step 2/5: Binning and Filtering Data")
  cli::cli_rule()

  binned_data <- tryCatch({
    bin_clams_data(
      data = clams_data,
      time_bin = "1 hour"
    )
  }, error = function(e) {
    cli::cli_alert_danger("Binning failed: {e$message}")
    return(NULL)
  })

  if (is.null(binned_data) || nrow(binned_data) == 0) {
    cli::cli_alert_danger("No data after binning. Try a wider time window.")
    return(invisible(NULL))
  }

  # =========================================================================
  # Step 4: Statistical Analysis
  # =========================================================================

  cli::cli_h2("Step 3/5: Statistical Analysis")
  cli::cli_rule()

  stats_results <- tryCatch({
    analyze_statistics(binned_data)
  }, error = function(e) {
    cli::cli_alert_danger("Statistical analysis failed: {e$message}")
    return(NULL)
  })

  if (is.null(stats_results)) {
    cli::cli_alert_warning("Statistics could not be computed. Check your data.")
  }

  # =========================================================================
  # Step 5: Generate Plots
  # =========================================================================

  cli::cli_h2("Step 4/5: Generating Plots")
  cli::cli_rule()

  all_plots <- list()

  # Generate profile plots
  cli::cli_alert_info("Generating time course profiles...")
  tryCatch({
    profile_plots <- generate_profiles(binned_data)
    all_plots <- c(all_plots, profile_plots)
  }, error = function(e) {
    cli::cli_alert_warning("Profile plots failed: {e$message}")
  })

  # Generate comparison plots
  if (!is.null(stats_results)) {
    cli::cli_alert_info("Generating group comparisons...")
    tryCatch({
      comparison_plots <- generate_comparisons(
        binned_data, stats_results,
        paired_only = paired_only,
        show_pvalues = show_pvalues
      )
      all_plots <- c(all_plots, comparison_plots)
    }, error = function(e) {
      cli::cli_alert_warning("Comparison plots failed: {e$message}")
    })

    # Generate summary plots
    cli::cli_alert_info("Generating summary plots...")
    tryCatch({
      summary_plots <- generate_summaries(
        binned_data, stats_results,
        paired_only = paired_only,
        show_pvalues = show_pvalues
      )
      all_plots <- c(all_plots, summary_plots)
    }, error = function(e) {
      cli::cli_alert_warning("Summary plots failed: {e$message}")
    })
  }

  # =========================================================================
  # Step 6: Save Outputs
  # =========================================================================

  cli::cli_h2("Step 5/5: Saving Outputs")
  cli::cli_rule()

  # Create output directory suffix
  period_suffix <- create_period_suffix(
    config = get_time_period(),
    align_to_7am = align_to_7am
  )

  # Define output paths
  plot_dir <- file.path(output_dir, paste0("plots", period_suffix))
  result_dir <- file.path(output_dir, paste0("results", period_suffix))

  # Save plots
  if (save_plots && length(all_plots) > 0) {
    cli::cli_alert_info("Saving plots to: {plot_dir}/")
    save_plots(all_plots, plot_dir)
  }

  # Save data
  if (save_data) {
    cli::cli_alert_info("Exporting data to: {result_dir}/")
    tryCatch({
      export_results(
        binned_data = binned_data,
        stats_results = stats_results,
        output_folder = result_dir
      )
    }, error = function(e) {
      cli::cli_alert_warning("Data export failed: {e$message}")
    })
  }

  # =========================================================================
  # Final Summary
  # =========================================================================

  end_time <- Sys.time()
  elapsed <- round(difftime(end_time, start_time, units = "secs"), 1)

  cat("\n")
  cli::cli_h1("Analysis Complete!")
  cli::cli_rule()

  # Data summary
  cli::cli_h2("Results Summary")
  cli::cli_li("Mice analyzed: {n_mice}")
  cli::cli_li("Groups: {paste(groups, collapse = ', ')}")
  cli::cli_li("Binned points: {nrow(binned_data)}")

  time_range <- range(binned_data$Elapsed_Hours, na.rm = TRUE)
  cli::cli_li("Time range: {round(time_range[1],1)} - {round(time_range[2],1)} hours ({round((time_range[2]-time_range[1])/24,2)} days)")

  # Statistics summary
  if (!is.null(stats_results$paired_comparisons)) {
    n_comparisons <- nrow(stats_results$paired_comparisons)
    n_sig <- sum(stats_results$paired_comparisons$Significant_adj, na.rm = TRUE)
    cli::cli_li("Paired comparisons: {n_comparisons} total, {n_sig} significant")

    if (n_sig > 0) {
      cli::cli_h3("Significant Comparisons (p_adj < 0.05):")
      sig_res <- stats_results$paired_comparisons[
        stats_results$paired_comparisons$Significant_adj == TRUE,
      ]
      for (i in 1:nrow(sig_res)) {
        stars <- get_stars(sig_res$p_adj[i])
        cli::cli_li("{sig_res$Variable[i]} | {sig_res$Cycle[i]} | {sig_res$Comparison[i]} | p_adj={format(sig_res$p_adj[i], digits=4)} {stars}")
      }
    }
  }

  # Output locations
  cli::cli_h2("Output Files")
  if (save_plots) cli::cli_li("Plots: {plot_dir}/")
  if (save_data) cli::cli_li("Data: {result_dir}/")

  # Performance
  cli::cli_li("Analysis time: {elapsed} seconds")

  cli::cli_rule()

  # =========================================================================
  # Return Results
  # =========================================================================

  return(invisible(list(
    raw_data = clams_data,
    binned_data = binned_data,
    statistics = stats_results,
    plots = all_plots,
    config = list(
      time_period = time_period,
      align_to_7am = align_to_7am,
      paired_only = paired_only,
      show_pvalues = show_pvalues
    ),
    output_paths = list(
      plots = if(save_plots) plot_dir else NULL,
      data = if(save_data) result_dir else NULL
    ),
    elapsed_time = elapsed
  )))
}

# ============================================================================
# Quick Analysis Functions
# ============================================================================

#' Run quick CLAMS analysis with sensible defaults
#'
#' Simplified wrapper for run_clams_analysis with preset configurations
#' for common analysis scenarios.
#'
#' @param data_folder Path to CLAMS data
#' @param scenario Analysis scenario: "acute", "chronic", "full", "dark", "light"
#'
#' @return Invisibly returns analysis results
#' @export
quick_clams <- function(data_folder = "./clams_data/",
                        scenario = c("acute", "chronic", "full", "dark", "light")) {

  scenario <- match.arg(scenario)

  configs <- list(
    acute = list(
      time_period = "first_48h",
      align_to_7am = TRUE,
      paired_only = TRUE,
      show_pvalues = FALSE
    ),
    chronic = list(
      time_period = "last_48h",
      align_to_7am = TRUE,
      paired_only = TRUE,
      show_pvalues = FALSE
    ),
    full = list(
      time_period = "full",
      align_to_7am = TRUE,
      paired_only = FALSE,
      show_pvalues = TRUE
    ),
    dark = list(
      time_period = "dark_phase",
      align_to_7am = TRUE,
      paired_only = TRUE,
      show_pvalues = FALSE
    ),
    light = list(
      time_period = "light_phase",
      align_to_7am = TRUE,
      paired_only = TRUE,
      show_pvalues = FALSE
    )
  )

  cfg <- configs[[scenario]]

  cli::cli_alert_info("Running '{scenario}' analysis...")

  run_clams_analysis(
    data_folder = data_folder,
    time_period = cfg$time_period,
    align_to_7am = cfg$align_to_7am,
    paired_only = cfg$paired_only,
    show_pvalues = cfg$show_pvalues
  )
}

# ============================================================================
# Batch Analysis Function
# ============================================================================

#' Run multiple CLAMS analyses with different time periods
#'
#' Runs the analysis pipeline for multiple time windows and combines results.
#'
#' @param data_folder Path to CLAMS data
#' @param time_periods Character vector of time periods to analyze
#' @param ... Additional arguments passed to run_clams_analysis
#'
#' @return Named list of results for each time period
#' @export
batch_clams <- function(data_folder = "./clams_data/",
                        time_periods = c("first_24h", "first_48h", "last_24h", "last_48h"),
                        ...) {

  cli::cli_h1("Batch CLAMS Analysis")
  cli::cli_alert_info("Running {length(time_periods)} analyses...")

  results <- list()

  for (i in seq_along(time_periods)) {
    period <- time_periods[i]
    cli::cli_h2("[{i}/{length(time_periods)}] Period: {period}")

    results[[period]] <- run_clams_analysis(
      data_folder = data_folder,
      time_period = period,
      ...
    )
  }

  cli::cli_h1("Batch Analysis Complete")
  cli::cli_alert_success("Analyzed {length(time_periods)} time periods")

  return(invisible(results))
}

# ============================================================================
# Comparison Analysis Function
# ============================================================================

#' Compare two specific groups
#'
#' Performs focused analysis comparing two specific groups.
#'
#' @param data_folder Path to CLAMS data
#' @param group1 First group name
#' @param group2 Second group name
#' @param time_period Time period for analysis
#' @param ... Additional arguments passed to run_clams_analysis
#'
#' @return Analysis results for the two groups
#' @export
compare_groups <- function(data_folder = "./clams_data/",
                           group1, group2,
                           time_period = "first_48h",
                           ...) {

  cli::cli_h1("Group Comparison: {group1} vs {group2}")

  # Read and filter metadata
  metadata_file <- "mouse_metadata.csv"
  metadata <- readr::read_csv(file.path(data_folder, metadata_file), show_col_types = FALSE)

  # Check groups exist
  all_groups <- unique(metadata$Group)
  if (!group1 %in% all_groups) stop(sprintf("Group '%s' not found in metadata", group1))
  if (!group2 %in% all_groups) stop(sprintf("Group '%s' not found in metadata", group2))

  # Create temporary metadata with only these two groups
  temp_metadata <- metadata[metadata$Group %in% c(group1, group2), ]
  temp_file <- file.path(data_folder, "temp_metadata.csv")
  readr::write_csv(temp_metadata, temp_file)

  # Run analysis
  results <- run_clams_analysis(
    data_folder = data_folder,
    metadata_file = temp_file,
    time_period = time_period,
    ...
  )

  # Clean up
  unlink(temp_file)

  return(invisible(results))
}

# ============================================================================
# Export Results Function
# ============================================================================

#' Export analysis results to CSV files
#'
#' Saves binned data and statistical results to CSV files.
#'
#' @param binned_data Binned CLAMS data frame
#' @param stats_results Statistical results list
#' @param output_folder Path to output directory
#'
#' @return Invisibly returns TRUE if successful
#' @export
export_results <- function(binned_data, stats_results, output_folder = "results") {

  # Create output directory
  if (!dir.exists(output_folder)) {
    dir.create(output_folder, showWarnings = FALSE, recursive = TRUE)
  }

  cli::cli_alert_info("Exporting results to: {output_folder}/")

  files_saved <- 0

  # Save binned data
  tryCatch({
    readr::write_csv(binned_data, file.path(output_folder, "binned_data.csv"))
    cli::cli_alert_success("binned_data.csv")
    files_saved <- files_saved + 1
  }, error = function(e) {
    cli::cli_alert_warning("Failed to save binned_data.csv: {e$message}")
  })

  # Save statistics
  if (!is.null(stats_results$paired_comparisons) && nrow(stats_results$paired_comparisons) > 0) {
    tryCatch({
      readr::write_csv(stats_results$paired_comparisons,
                       file.path(output_folder, "paired_statistics.csv"))
      cli::cli_alert_success("paired_statistics.csv")
      files_saved <- files_saved + 1
    }, error = function(e) {
      cli::cli_alert_warning("Failed to save paired_statistics.csv: {e$message}")
    })
  }

  # Save group means
  if (!is.null(stats_results$group_means) && nrow(stats_results$group_means) > 0) {
    tryCatch({
      readr::write_csv(stats_results$group_means,
                       file.path(output_folder, "group_means.csv"))
      cli::cli_alert_success("group_means.csv")
      files_saved <- files_saved + 1
    }, error = function(e) {
      cli::cli_alert_warning("Failed to save group_means.csv: {e$message}")
    })
  }

  # Save overall means
  if (!is.null(stats_results$overall_means) && nrow(stats_results$overall_means) > 0) {
    tryCatch({
      readr::write_csv(stats_results$overall_means,
                       file.path(output_folder, "overall_means.csv"))
      cli::cli_alert_success("overall_means.csv")
      files_saved <- files_saved + 1
    }, error = function(e) {
      cli::cli_alert_warning("Failed to save overall_means.csv: {e$message}")
    })
  }

  # Also export to Excel if openxlsx is available
  if (requireNamespace("openxlsx", quietly = TRUE)) {
    tryCatch({
      export_to_excel(
        binned_data = binned_data,
        stats_results = stats_results,
        output_file = file.path(output_folder, "CLAMS_Analysis_Report.xlsx")
      )
      files_saved <- files_saved + 1
    }, error = function(e) {
      # Excel export is optional
    })
  }

  cli::cli_alert_success("{files_saved} file(s) saved to '{output_folder}/'")

  return(invisible(TRUE))
}

# ============================================================================
# Configuration Functions
# ============================================================================

#' Display current CLAMS configuration
#'
#' Prints the current package configuration settings.
#'
#' @return Invisibly returns configuration list
#' @export
show_config <- function() {

  cfg <- list(
    time_period = clams_env$time_period,
    time_start = clams_env$time_start,
    time_end = clams_env$time_end,
    align_to_7am = clams_env$align_to_7am,
    paired_only = clams_env$paired_only,
    show_pvalues = clams_env$show_pvalues,
    verbose = clams_env$verbose
  )

  cli::cli_h2("CLAMS Configuration")
  cli::cli_rule()

  for (name in names(cfg)) {
    value <- cfg[[name]]
    if (is.null(value)) value <- "NULL"
    cli::cli_li("{name}: {value}")
  }

  cli::cli_rule()

  return(invisible(cfg))
}

#' Reset CLAMS configuration to defaults
#'
#' @return Invisibly returns default configuration
#' @export
reset_config <- function() {

  clams_env$time_period <- "first_48h"
  clams_env$time_start <- NULL
  clams_env$time_end <- NULL
  clams_env$align_to_7am <- TRUE
  clams_env$paired_only <- TRUE
  clams_env$show_pvalues <- FALSE
  clams_env$verbose <- TRUE

  cli::cli_alert_success("Configuration reset to defaults")
  show_config()
}

# ============================================================================
# Version and Info
# ============================================================================

#' Print CLAMS package information
#'
#' @export
clams_info <- function() {

  cat("\n")
  cli::cli_h1("CLAMS Package Information")
  cli::cli_rule()

  cli::cli_h2("Version")
  cli::cli_li("Package: {utils::packageVersion('clams')}")
  cli::cli_li("R: {R.version.string}")

  cli::cli_h2("Authors")
  cli::cli_li("Your Name <your.email@example.com>")

  cli::cli_h2("Dependencies")
  deps <- c("tidyverse", "ggplot2", "ggpubr", "ggsci", "lubridate",
            "rstatix", "viridis", "cli", "openxlsx")
  for (dep in deps) {
    if (requireNamespace(dep, quietly = TRUE)) {
      ver <- utils::packageVersion(dep)
      cli::cli_li("{dep}: {ver}")
    } else {
      cli::cli_li("{dep}: NOT INSTALLED")
    }
  }

  cli::cli_h2("Quick Start")
  cli::cli_text("library(clams)")
  cli::cli_text("run_clams_analysis('./clams_data/')")
  cli::cli_text("?clams")
  cli::cli_text("vignette('clams-analysis')")

  cli::cli_rule()
}
