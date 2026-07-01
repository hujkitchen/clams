# ============================================================================
# CLAMS Package Configuration
# ============================================================================

# Global configuration environment
clams_config_env <- new.env(parent = emptyenv())

# ============================================================================
# Default Configuration Values
# ============================================================================

#' Initialize default configuration
#'
#' @keywords internal
init_config <- function() {
  clams_config_env$time_period <- "first_48h"
  clams_config_env$time_start <- NULL
  clams_config_env$time_end <- NULL
  clams_config_env$align_to_7am <- TRUE
  clams_config_env$normalize_groups <- TRUE
  clams_config_env$paired_only <- TRUE
  clams_config_env$show_pvalues <- FALSE
  clams_config_env$verbose <- TRUE
  clams_config_env$output_dir <- "output"
  clams_config_env$plot_width <- 14
  clams_config_env$plot_height <- 10
  clams_config_env$plot_dpi <- 300
  clams_config_env$significance_level <- 0.05
  clams_config_env$color_palette <- "aaas"
  clams_config_env$light_color <- "#FFD700"
  clams_config_env$dark_color <- "#2C3E50"
}

# Initialize on package load
init_config()

# ============================================================================
# Time Period Configuration
# ============================================================================

#' Valid time period options
#'
#' @format A character vector of valid time period identifiers
#' @export
VALID_TIME_PERIODS <- c(
  "first_12h",
  "first_24h",
  "first_48h",
  "last_12h",
  "last_24h",
  "last_48h",
  "dark_phase",
  "light_phase",
  "full",
  "custom"
)

#' Set analysis time period
#'
#' Configure the time period for CLAMS data analysis. The time period
#' determines which portion of the recording is analyzed.
#'
#' @param period Character string specifying time period type.
#'   Options include:
#'   \itemize{
#'     \item \code{"first_12h"}, \code{"first_24h"}, \code{"first_48h"} -
#'           First N hours of recording
#'     \item \code{"last_12h"}, \code{"last_24h"}, \code{"last_48h"} -
#'           Last N hours of recording
#'     \item \code{"dark_phase"} - Dark phases only (7PM-7AM)
#'     \item \code{"light_phase"} - Light phases only (7AM-7PM)
#'     \item \code{"full"} - Entire recording period
#'     \item \code{"custom"} - Custom range (requires start and end)
#'   }
#' @param start Numeric start time in hours (required for "custom" period)
#' @param end Numeric end time in hours (required for "custom" period)
#'
#' @return Invisibly returns the updated configuration list
#' @export
#'
#' @examples
#' # Set to first 48 hours (default)
#' set_time_period("first_48h")
#'
#' # Set custom 12-60 hour window
#' set_time_period("custom", start = 12, end = 60)
#'
#' # Analyze dark phases only
#' set_time_period("dark_phase")
set_time_period <- function(period = "first_48h", start = NULL, end = NULL) {

  # Validate period
  if (!period %in% VALID_TIME_PERIODS) {
    stop(sprintf(
      "Invalid period '%s'.\nValid options: %s",
      period,
      paste(VALID_TIME_PERIODS, collapse = ", ")
    ))
  }

  # Validate custom period parameters
  if (period == "custom") {
    if (is.null(start) || is.null(end)) {
      stop("'start' and 'end' are required for 'custom' time period")
    }
    if (!is.numeric(start) || !is.numeric(end)) {
      stop("'start' and 'end' must be numeric values (hours)")
    }
    if (start >= end) {
      stop(sprintf("'start' (%.1f) must be less than 'end' (%.1f)", start, end))
    }
    if (start < 0) {
      warning("'start' is negative. Did you mean to use a positive value?")
    }
  }

  # Set configuration
  clams_config_env$time_period <- period
  clams_config_env$time_start <- start
  clams_config_env$time_end <- end

  # Report
  if (period == "custom") {
    cli::cli_alert_success("Time period set: {period} ({start}h to {end}h)")
  } else {
    cli::cli_alert_success("Time period set: {period}")
  }

  return(invisible(get_time_period()))
}

#' Get current time period configuration
#'
#' Returns the current time period settings as a list.
#'
#' @return A list with elements: period, start, end
#' @export
#'
#' @examples
#' config <- get_time_period()
#' print(config$period)
get_time_period <- function() {
  list(
    period = clams_config_env$time_period,
    start = clams_config_env$time_start,
    end = clams_config_env$time_end
  )
}

# ============================================================================
# Analysis Configuration
# ============================================================================

#' Set analysis options
#'
#' Configure global analysis options including alignment method,
#' display preferences, and output settings.
#'
#' @param align_to_7am Logical; align groups to 7:00 AM light cycle start
#' @param normalize_groups Logical; normalize each group to start at t=0
#' @param paired_only Logical; only show significant paired comparisons on plots
#' @param show_pvalues Logical; display p_adj values on plot brackets
#' @param verbose Logical; print detailed progress messages
#' @param output_dir Character; base directory for output files
#' @param significance_level Numeric; significance threshold (default: 0.05)
#'
#' @return Invisibly returns the updated configuration
#' @export
#'
#' @examples
#' # Set analysis to show all comparisons with p-values
#' set_analysis_options(paired_only = FALSE, show_pvalues = TRUE)
#'
#' # Set custom output directory
#' set_analysis_options(output_dir = "my_results")
set_analysis_options <- function(align_to_7am = NULL,
                                 normalize_groups = NULL,
                                 paired_only = NULL,
                                 show_pvalues = NULL,
                                 verbose = NULL,
                                 output_dir = NULL,
                                 significance_level = NULL) {

  changes <- list()

  if (!is.null(align_to_7am)) {
    if (!is.logical(align_to_7am)) stop("'align_to_7am' must be TRUE or FALSE")
    clams_config_env$align_to_7am <- align_to_7am
    changes$align_to_7am <- align_to_7am
  }

  if (!is.null(normalize_groups)) {
    if (!is.logical(normalize_groups)) stop("'normalize_groups' must be TRUE or FALSE")
    clams_config_env$normalize_groups <- normalize_groups
    changes$normalize_groups <- normalize_groups
  }

  if (!is.null(paired_only)) {
    if (!is.logical(paired_only)) stop("'paired_only' must be TRUE or FALSE")
    clams_config_env$paired_only <- paired_only
    changes$paired_only <- paired_only
  }

  if (!is.null(show_pvalues)) {
    if (!is.logical(show_pvalues)) stop("'show_pvalues' must be TRUE or FALSE")
    clams_config_env$show_pvalues <- show_pvalues
    changes$show_pvalues <- show_pvalues
  }

  if (!is.null(verbose)) {
    if (!is.logical(verbose)) stop("'verbose' must be TRUE or FALSE")
    clams_config_env$verbose <- verbose
    changes$verbose <- verbose
  }

  if (!is.null(output_dir)) {
    if (!is.character(output_dir)) stop("'output_dir' must be a character string")
    clams_config_env$output_dir <- output_dir
    changes$output_dir <- output_dir
  }

  if (!is.null(significance_level)) {
    if (!is.numeric(significance_level) || significance_level <= 0 || significance_level >= 1) {
      stop("'significance_level' must be between 0 and 1")
    }
    clams_config_env$significance_level <- significance_level
    changes$significance_level <- significance_level
  }

  if (length(changes) > 0) {
    cli::cli_alert_success("Updated {length(changes)} option(s): {paste(names(changes), collapse = ', ')}")
  }

  return(invisible(get_analysis_options()))
}

#' Get current analysis options
#'
#' Returns all current analysis configuration settings.
#'
#' @return A list of analysis options
#' @export
get_analysis_options <- function() {
  list(
    align_to_7am = clams_config_env$align_to_7am,
    normalize_groups = clams_config_env$normalize_groups,
    paired_only = clams_config_env$paired_only,
    show_pvalues = clams_config_env$show_pvalues,
    verbose = clams_config_env$verbose,
    output_dir = clams_config_env$output_dir,
    significance_level = clams_config_env$significance_level
  )
}

# ============================================================================
# Plot Configuration
# ============================================================================

#' Set plot options
#'
#' Configure plot dimensions, resolution, and color settings.
#'
#' @param width Numeric; plot width in inches (default: 14)
#' @param height Numeric; plot height in inches (default: 10)
#' @param dpi Numeric; plot resolution (default: 300)
#' @param color_palette Character; color palette name ("aaas", "nejm", "jco", "lancet")
#' @param light_color Character; hex color for light phase (default: "#FFD700")
#' @param dark_color Character; hex color for dark phase (default: "#2C3E50")
#'
#' @return Invisibly returns plot configuration
#' @export
set_plot_options <- function(width = NULL,
                             height = NULL,
                             dpi = NULL,
                             color_palette = NULL,
                             light_color = NULL,
                             dark_color = NULL) {

  changes <- list()

  if (!is.null(width)) {
    if (!is.numeric(width) || width <= 0) stop("'width' must be a positive number")
    clams_config_env$plot_width <- width
    changes$width <- width
  }

  if (!is.null(height)) {
    if (!is.numeric(height) || height <= 0) stop("'height' must be a positive number")
    clams_config_env$plot_height <- height
    changes$height <- height
  }

  if (!is.null(dpi)) {
    if (!is.numeric(dpi) || dpi <= 0) stop("'dpi' must be a positive number")
    clams_config_env$plot_dpi <- dpi
    changes$dpi <- dpi
  }

  if (!is.null(color_palette)) {
    valid_palettes <- c("aaas", "nejm", "jco", "lancet", "jama", "ucscgb")
    if (!color_palette %in% valid_palettes) {
      stop(sprintf("Invalid palette. Valid options: %s", paste(valid_palettes, collapse = ", ")))
    }
    clams_config_env$color_palette <- color_palette
    changes$color_palette <- color_palette
  }

  if (!is.null(light_color)) {
    if (!grepl("^#[0-9A-Fa-f]{6}$", light_color)) {
      stop("'light_color' must be a valid hex color (e.g., '#FFD700')")
    }
    clams_config_env$light_color <- light_color
    changes$light_color <- light_color
  }

  if (!is.null(dark_color)) {
    if (!grepl("^#[0-9A-Fa-f]{6}$", dark_color)) {
      stop("'dark_color' must be a valid hex color (e.g., '#2C3E50')")
    }
    clams_config_env$dark_color <- dark_color
    changes$dark_color <- dark_color
  }

  if (length(changes) > 0) {
    cli::cli_alert_success("Updated {length(changes)} plot option(s)")
  }

  return(invisible(get_plot_options()))
}

#' Get current plot options
#'
#' @return A list of plot configuration settings
#' @export
get_plot_options <- function() {
  list(
    width = clams_config_env$plot_width,
    height = clams_config_env$plot_height,
    dpi = clams_config_env$plot_dpi,
    color_palette = clams_config_env$color_palette,
    light_color = clams_config_env$light_color,
    dark_color = clams_config_env$dark_color
  )
}

# ============================================================================
# Configuration Display and Management
# ============================================================================

#' Display current CLAMS configuration
#'
#' Prints all current configuration settings in a formatted display.
#'
#' @return Invisibly returns the full configuration list
#' @export
show_config <- function() {

  cat("\n")
  cli::cli_h1("CLAMS Package Configuration")
  cli::cli_rule()

  # Time period
  cli::cli_h2("Time Period")
  tp <- get_time_period()
  cli::cli_li("Period: {tp$period}")
  if (tp$period == "custom") {
    cli::cli_li("Range: {tp$start}h to {tp$end}h")
  }

  # Analysis options
  cli::cli_h2("Analysis Options")
  ao <- get_analysis_options()
  cli::cli_li("Align to 7AM: {ao$align_to_7am}")
  cli::cli_li("Normalize groups: {ao$normalize_groups}")
  cli::cli_li("Paired only: {ao$paired_only}")
  cli::cli_li("Show p-values: {ao$show_pvalues}")
  cli::cli_li("Verbose: {ao$verbose}")
  cli::cli_li("Output directory: {ao$output_dir}")
  cli::cli_li("Significance level: {ao$significance_level}")

  # Plot options
  cli::cli_h2("Plot Options")
  po <- get_plot_options()
  cli::cli_li("Dimensions: {po$width}\" x {po$height}\"")
  cli::cli_li("Resolution: {po$dpi} DPI")
  cli::cli_li("Color palette: {po$color_palette}")
  cli::cli_li("Light color: {po$light_color}")
  cli::cli_li("Dark color: {po$dark_color}")

  cli::cli_rule()

  full_config <- c(tp, ao, po)
  return(invisible(full_config))
}

#' Reset configuration to defaults
#'
#' Restores all configuration settings to their default values.
#'
#' @return Invisibly returns the default configuration
#' @export
reset_config <- function() {
  init_config()
  cli::cli_alert_success("Configuration reset to defaults")
  return(invisible(show_config()))
}

# ============================================================================
# Configuration File Support
# ============================================================================

#' Save configuration to YAML file
#'
#' Saves the current configuration to a YAML file for reuse.
#'
#' @param file Character path to output YAML file
#' @return Invisibly returns TRUE if successful
#' @export
save_config <- function(file = "clams_config.yml") {

  if (!requireNamespace("yaml", quietly = TRUE)) {
    cli::cli_alert_warning("Package 'yaml' required to save config")
    cli::cli_alert_info("Install with: install.packages('yaml')")
    return(invisible(FALSE))
  }

  config <- list(
    time_period = get_time_period(),
    analysis_options = get_analysis_options(),
    plot_options = get_plot_options()
  )

  tryCatch({
    yaml::write_yaml(config, file)
    cli::cli_alert_success("Configuration saved to: {file}")
    return(invisible(TRUE))
  }, error = function(e) {
    cli::cli_alert_danger("Failed to save config: {e$message}")
    return(invisible(FALSE))
  })
}

#' Load configuration from YAML file
#'
#' Loads configuration settings from a previously saved YAML file.
#'
#' @param file Character path to YAML configuration file
#' @return Invisibly returns TRUE if successful
#' @export
load_config <- function(file = "clams_config.yml") {

  if (!file.exists(file)) {
    cli::cli_alert_warning("Config file not found: {file}")
    return(invisible(FALSE))
  }

  if (!requireNamespace("yaml", quietly = TRUE)) {
    cli::cli_alert_warning("Package 'yaml' required to load config")
    cli::cli_alert_info("Install with: install.packages('yaml')")
    return(invisible(FALSE))
  }

  tryCatch({
    config <- yaml::read_yaml(file)

    # Apply time period
    if (!is.null(config$time_period)) {
      set_time_period(
        period = config$time_period$period %||% "first_48h",
        start = config$time_period$start,
        end = config$time_period$end
      )
    }

    # Apply analysis options
    if (!is.null(config$analysis_options)) {
      do.call(set_analysis_options, config$analysis_options)
    }

    # Apply plot options
    if (!is.null(config$plot_options)) {
      do.call(set_plot_options, config$plot_options)
    }

    cli::cli_alert_success("Configuration loaded from: {file}")
    return(invisible(TRUE))

  }, error = function(e) {
    cli::cli_alert_danger("Failed to load config: {e$message}")
    return(invisible(FALSE))
  })
}

# ============================================================================
# Preset Configurations
# ============================================================================

#' Apply preset configuration
#'
#' Applies a predefined configuration preset for common analysis scenarios.
#'
#' @param preset Character; preset name:
#'   \itemize{
#'     \item \code{"acute"} - First 48h, paired only, no p-values on plots
#'     \item \code{"chronic"} - Last 48h, paired only, no p-values
#'     \item \code{"exploratory"} - Full period, all comparisons, show p-values
#'     \item \code{"publication"} - First 48h, paired only, clean plots
#'     \item \code{"dark_only"} - Dark phases only
#'     \item \code{"light_only"} - Light phases only
#'   }
#'
#' @return Invisibly returns the applied configuration
#' @export
apply_preset <- function(preset = c("acute", "chronic", "exploratory",
                                    "publication", "dark_only", "light_only")) {

  preset <- match.arg(preset)

  presets <- list(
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
    exploratory = list(
      time_period = "full",
      align_to_7am = TRUE,
      paired_only = FALSE,
      show_pvalues = TRUE
    ),
    publication = list(
      time_period = "first_48h",
      align_to_7am = TRUE,
      paired_only = TRUE,
      show_pvalues = FALSE
    ),
    dark_only = list(
      time_period = "dark_phase",
      align_to_7am = TRUE,
      paired_only = TRUE,
      show_pvalues = FALSE
    ),
    light_only = list(
      time_period = "light_phase",
      align_to_7am = TRUE,
      paired_only = TRUE,
      show_pvalues = FALSE
    )
  )

  cfg <- presets[[preset]]

  set_time_period(cfg$time_period)
  set_analysis_options(
    align_to_7am = cfg$align_to_7am,
    paired_only = cfg$paired_only,
    show_pvalues = cfg$show_pvalues
  )

  cli::cli_alert_success("Applied '{preset}' preset configuration")

  return(invisible(get_analysis_options()))
}

# ============================================================================
# Configuration Validation
# ============================================================================

#' Validate current configuration
#'
#' Checks if the current configuration is valid and consistent.
#'
#' @return Logical; TRUE if configuration is valid
#' @export
validate_config <- function() {

  errors <- character()
  warnings <- character()

  # Check time period
  tp <- get_time_period()
  if (!tp$period %in% VALID_TIME_PERIODS) {
    errors <- c(errors, sprintf("Invalid time period: %s", tp$period))
  }
  if (tp$period == "custom") {
    if (is.null(tp$start) || is.null(tp$end)) {
      errors <- c(errors, "Custom period requires start and end times")
    } else if (tp$start >= tp$end) {
      errors <- c(errors, "Start time must be less than end time")
    }
  }

  # Check analysis options
  ao <- get_analysis_options()
  if (ao$align_to_7am && ao$normalize_groups) {
    warnings <- c(warnings, "Both align_to_7am and normalize_groups are TRUE. Only align_to_7am will be used.")
  }

  # Report results
  if (length(errors) > 0) {
    cli::cli_alert_danger("Configuration errors found:")
    for (e in errors) cli::cli_li(e)
    return(invisible(FALSE))
  }

  if (length(warnings) > 0) {
    cli::cli_alert_warning("Configuration warnings:")
    for (w in warnings) cli::cli_li(w)
  }

  cli::cli_alert_success("Configuration is valid")
  return(invisible(TRUE))
}

# ============================================================================
# Helper: Null coalescing operator
# ============================================================================

`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}
