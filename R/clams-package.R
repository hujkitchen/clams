#' @keywords internal
"_PACKAGE"

# ============================================================================
# CLAMS: Comprehensive Lab Animal Monitoring System Analysis
# ============================================================================

## usethis namespace: start
#' @importFrom broom tidy
#' @importFrom cli cli_alert_info cli_alert_success cli_alert_warning
#'   cli_alert_danger cli_h1 cli_h2 cli_h3 cli_li cli_text
#' @importFrom cowplot plot_grid
#' @importFrom ggplot2 ggplot aes geom_line geom_ribbon geom_bar geom_boxplot
#'   geom_jitter geom_rect geom_vline geom_errorbar geom_text geom_segment
#'   geom_tile annotate facet_wrap labs scale_color_manual scale_fill_manual
#'   scale_fill_gradient scale_x_continuous theme theme_minimal theme_bw
#'   element_text element_blank element_rect element_line unit margin
#'   position_dodge position_jitter guide_legend guides
#' @importFrom ggpubr ggarrange annotate_figure ggexport text_grob
#' @importFrom ggsci pal_aaas
#' @importFrom grDevices pdf dev.off
#' @importFrom gridExtra grid.arrange
#' @importFrom lubridate parse_date_time hour minute floor_date hours days
#' @importFrom openxlsx createWorkbook addWorksheet writeData saveWorkbook
#' @importFrom rstatix t_test
#' @importFrom scales viridis_pal
#' @importFrom stats sd aov summary.aov TukeyHSD t.test complete.cases
#'   reorder na.omit
#' @importFrom utils combn head tail read.csv write.csv
#' @importFrom viridis viridis
#' @importFrom zoo na.locf
## usethis namespace: end

# ============================================================================
# Package Documentation
# ============================================================================

#' clams: Comprehensive Analysis of CLAMS Metabolic Data
#'
#' @description
#' A complete pipeline for analyzing Comprehensive Lab Animal Monitoring
#' System (CLAMS) metabolic data with circadian alignment, paired statistics,
#' and publication-ready visualizations.
#'
#' @section Key Features:
#' \itemize{
#'   \item \strong{7:00 AM circadian alignment} - Synchronize all groups to light cycle start
#'   \item \strong{Time period selection} - first_48h, custom windows, dark/light phases
#'   \item \strong{Group normalization} - Compare same experimental phases across groups
#'   \item \strong{Paired statistical tests} - Bonferroni-adjusted p-values for group comparisons
#'   \item \strong{Publication-ready plots} - Time course profiles with cycle shading
#'   \item \strong{Significance annotations} - Stars and brackets for significant comparisons
#'   \item \strong{Light/Dark cycle analysis} - Separate statistics for each circadian phase
#' }
#'
#' @section Main Functions:
#' \describe{
#'   \item{\code{\link{run_clams_analysis}}}{Main analysis pipeline}
#'   \item{\code{\link{create_metadata_template}}}{Create metadata template from CSV files}
#'   \item{\code{\link{load_clams_data}}}{Load and align CLAMS data}
#'   \item{\code{\link{bin_clams_data}}}{Bin time series data}
#'   \item{\code{\link{analyze_statistics}}}{Statistical analysis with paired tests}
#'   \item{\code{\link{generate_profiles}}}{Time course profile plots}
#'   \item{\code{\link{generate_comparisons}}}{Group comparison boxplots}
#'   \item{\code{\link{generate_summaries}}}{Summary bar charts with significance}
#'   \item{\code{\link{export_results}}}{Export results to CSV files}
#' }
#'
#' @section Time Period Options:
#' \describe{
#'   \item{\code{"first_48h"}}{First 48 hours (default, recommended)}
#'   \item{\code{"first_24h"}}{First 24 hours}
#'   \item{\code{"first_12h"}}{First 12 hours}
#'   \item{\code{"last_48h"}}{Last 48 hours}
#'   \item{\code{"last_24h"}}{Last 24 hours}
#'   \item{\code{"last_12h"}}{Last 12 hours}
#'   \item{\code{"full"}}{Entire recording period}
#'   \item{\code{"dark_phase"}}{Dark phases only (7PM-7AM)}
#'   \item{\code{"light_phase"}}{Light phases only (7AM-7PM)}
#'   \item{\code{"custom"}}{Custom range (requires start and end)}
#' }
#'
#' @section Output Structure:
#' \preformatted{
#' output/
#' ├── plots_first_48h_7am/
#' │   ├── Profile_VO2.pdf
#' │   ├── Profile_VCO2.pdf
#' │   ├── Profile_RER.pdf
#' │   ├── Profile_HEAT.pdf
#' │   ├── Profile_XTOT.pdf
#' │   ├── Combined_Profiles.pdf
#' │   ├── Comparison_VO2.pdf
#' │   ├── Comparison_VCO2.pdf
#' │   ├── Comparison_RER.pdf
#' │   ├── Comparison_HEAT.pdf
#' │   ├── Comparison_XTOT.pdf
#' │   ├── Summary_VO2.pdf
#' │   ├── Summary_VCO2.pdf
#' │   ├── Summary_RER.pdf
#' │   ├── Summary_HEAT.pdf
#' │   ├── Summary_XTOT.pdf
#' │   ├── Combined_Summary.pdf
#' │   ├── Intake_FEED1_ACC.pdf
#' │   └── Intake_DRINK1_ACC.pdf
#' └── results_first_48h_7am/
#'     ├── binned_data.csv
#'     ├── statistics.csv
#'     ├── paired_statistics.csv
#'     ├── group_means.csv
#'     └── overall_means.csv
#' }
#'
#' @section Typical Workflow:
#' \preformatted{
#' # Step 1: Create metadata template (first time only)
#' library(clams)
#' run_clams_analysis(data_folder = "./clams_data/")
#'
#' # Step 2: Fill in mouse_metadata.csv with group information
#'
#' # Step 3: Run full analysis
#' results <- run_clams_analysis(
#'   data_folder = "./clams_data/",
#'   time_period = "first_48h",
#'   align_to_7am = TRUE,
#'   paired_only = TRUE,
#'   show_pvalues = FALSE
#' )
#'
#' # Step 4: View results
#' results$plots$Combined_Summary
#' head(results$statistics$paired_comparisons)
#' }
#'
#' @docType package
#' @name clams-package
#' @aliases clams
NULL

# ============================================================================
# Global Variables
# ============================================================================

# Prevent R CMD check notes about undefined global variables
utils::globalVariables(c(
  ".data", "!!", ":=",
  "Cycle", "Elapsed_Hours", "Group", "Hour", "Mouse_ID", "Time_Bin",
  "Timestamp", "Date", "Minute",
  "Mean", "SEM", "SD", "N", "Value", "Pair_ID",
  "Variable", "Comparison", "Test", "Time_Period",
  "Statistic", "DF", "p_value", "p_adj", "F_statistic",
  "Significant", "Significant_adj",
  "xmin", "xmax", "ymin", "ymax", "fill", "mid", "width",
  "log_p", "is_significant", "Significance", "Variable_Comparison",
  "first_7am", "exp_start", "hours_to_7am",
  "Start", "End", "Dur", "Mice", "Points", "Pts",
  "FEED1_ACC", "DRINK1_ACC",
  "VO2", "VCO2", "RER", "HEAT", "XTOT", "XAMB",
  "VO2_Mean", "VO2_SEM", "VCO2_Mean", "VCO2_SEM",
  "RER_Mean", "RER_SEM", "HEAT_Mean", "HEAT_SEM",
  "XTOT_Mean", "XTOT_SEM", "XAMB_Mean", "XAMB_SEM",
  "FEED1_ACC_Mean", "FEED1_ACC_SEM",
  "DRINK1_ACC_Mean", "DRINK1_ACC_SEM"
))

# ============================================================================
# Configuration Environment
# ============================================================================

#' CLAMS package configuration environment
#'
#' Internal environment storing global configuration settings.
#'
#' @keywords internal
clams_env <- new.env(parent = emptyenv())

# Initialize default configuration
clams_env$time_period <- "first_48h"
clams_env$time_start <- NULL
clams_env$time_end <- NULL
clams_env$align_to_7am <- TRUE
clams_env$paired_only <- TRUE
clams_env$show_pvalues <- FALSE
clams_env$verbose <- TRUE

#' Set CLAMS analysis time period
#'
#' Configure the time period for CLAMS data analysis.
#'
#' @param period Character string specifying time period type
#' @param start Numeric start time in hours (for "custom" period)
#' @param end Numeric end time in hours (for "custom" period)
#'
#' @return Invisibly returns the updated configuration list
#' @export
#'
#' @examples
#' set_time_period("first_48h")
#' set_time_period("custom", start = 12, end = 60)
set_time_period <- function(period = "first_48h", start = NULL, end = NULL) {

  valid_periods <- c(
    "first_12h", "first_24h", "first_48h",
    "last_12h", "last_24h", "last_48h",
    "dark_phase", "light_phase", "full", "custom"
  )

  if (!period %in% valid_periods) {
    stop(sprintf(
      "Invalid period '%s'. Valid options: %s",
      period, paste(valid_periods, collapse = ", ")
    ))
  }

  if (period == "custom" && (is.null(start) || is.null(end))) {
    stop("'start' and 'end' are required for custom period")
  }

  clams_env$time_period <- period
  clams_env$time_start <- start
  clams_env$time_end <- end

  cli::cli_alert_info("Time period set to: {period}")

  return(invisible(as.list(clams_env)))
}

#' Get current time period configuration
#'
#' @return List with current time period settings
#' @export
get_time_period <- function() {
  list(
    period = clams_env$time_period,
    start = clams_env$time_start,
    end = clams_env$time_end
  )
}

# ============================================================================
# Internal Helper Functions
# ============================================================================

#' Get significance stars
#'
#' Convert p-value to significance stars notation.
#'
#' @param p_value Numeric p-value
#' @return Character string of stars or empty string
#' @keywords internal
get_stars <- function(p_value) {
  if (length(p_value) == 0 || is.na(p_value)) return("")
  if (p_value < 0.001) return("***")
  if (p_value < 0.01)  return("**")
  if (p_value < 0.05)  return("*")
  return("")
}

#' Create light/dark cycle shading rectangles
#'
#' Generates rectangles for shading light and dark phases in time course plots.
#'
#' @param t_min Minimum time value
#' @param t_max Maximum time value
#' @return Data frame with xmin, xmax, and fill columns
#' @keywords internal
create_cycle_rects <- function(t_min, t_max) {
  rects <- data.frame()
  day_start <- floor(t_min / 24) * 24

  for (d in seq(day_start, t_max, by = 24)) {
    # Light period: 7AM-7PM (hours 0-12 of each 24h block)
    light_start <- max(d, t_min)
    light_end <- min(d + 12, t_max)
    if (light_start < light_end) {
      rects <- rbind(rects, data.frame(
        xmin = light_start,
        xmax = light_end,
        fill = "Light",
        stringsAsFactors = FALSE
      ))
    }

    # Dark period: 7PM-7AM (hours 12-24 of each 24h block)
    dark_start <- max(d + 12, t_min)
    dark_end <- min(d + 24, t_max)
    if (dark_start < dark_end) {
      rects <- rbind(rects, data.frame(
        xmin = dark_start,
        xmax = dark_end,
        fill = "Dark",
        stringsAsFactors = FALSE
      ))
    }
  }

  return(rects)
}

#' Get group color palette
#'
#' Returns a color palette appropriate for the number of groups.
#'
#' @param n_groups Number of groups
#' @return Vector of color hex codes
#' @keywords internal
get_group_colors <- function(n_groups) {
  if (n_groups <= 4) {
    return(ggsci::pal_aaas()(n_groups))
  } else if (n_groups <= 8) {
    return(ggsci::pal_aaas()(n_groups))
  } else {
    return(viridis::viridis(n_groups))
  }
}

#' Get variable display label
#'
#' Returns formatted expression or string for plot axis labels.
#'
#' @param var_name Variable name (e.g., "VO2", "RER")
#' @return Expression or character string
#' @keywords internal
get_var_label <- function(var_name) {
  labels <- list(
    "VO2"  = expression(VO[2] ~ "(ml/kg/hr)"),
    "VCO2" = expression(VCO[2] ~ "(ml/kg/hr)"),
    "RER"  = "Respiratory Exchange Ratio",
    "HEAT" = "Heat Production (kcal/hr)",
    "XTOT" = "Total Activity (counts)",
    "XAMB" = "Ambulatory Activity (counts)",
    "FEED1_ACC"  = "Cumulative Food Intake (g)",
    "DRINK1_ACC" = "Cumulative Water Intake (g)"
  )

  if (var_name %in% names(labels)) {
    return(labels[[var_name]])
  } else {
    return(var_name)
  }
}

#' Format time range for display
#'
#' @param hours Numeric vector of elapsed hours
#' @return Character string describing time range
#' @keywords internal
format_time_range <- function(hours) {
  min_h <- min(hours, na.rm = TRUE)
  max_h <- max(hours, na.rm = TRUE)
  dur_h <- max_h - min_h

  sprintf("%.1f-%.1f h (%.1f days)", min_h, max_h, dur_h / 24)
}

#' Check if CLAMS data has required columns
#'
#' @param data Data frame to check
#' @return Logical; TRUE if data has required structure
#' @keywords internal
is_valid_clams_data <- function(data) {
  required_cols <- c("Mouse_ID", "Group", "Timestamp", "Cycle", "Elapsed_Hours")
  all(required_cols %in% names(data))
}

#' Detect diet groups from group names
#'
#' Attempts to identify ND and HFD diet groups based on naming patterns.
#'
#' @param groups Character vector of group names
#' @return List with nd_groups and hfd_groups
#' @keywords internal
detect_diet_groups <- function(groups) {
  nd_patterns <- c("^ND", "^N[oO]rmal", "^C[oO]ntrol")
  hfd_patterns <- c("^HFD", "^H[Ii]gh.*[Ff]at", "^W[Ee]stern")

  nd_groups <- groups[grepl(paste(nd_patterns, collapse = "|"), groups)]
  hfd_groups <- groups[grepl(paste(hfd_patterns, collapse = "|"), groups)]

  return(list(nd = nd_groups, hfd = hfd_groups))
}

# ============================================================================
# Package Load Hook
# ============================================================================

#' Package attachment message
#'
#' @param libname Library name
#' @param pkgname Package name
#' @keywords internal
.onAttach <- function(libname, pkgname) {
  packageStartupMessage(
    "\n",
    "═══════════════════════════════════════════════════════════\n",
    "  CLAMS: Comprehensive Lab Animal Monitoring System Analysis\n",
    "  Version ", utils::packageVersion("clams"), "\n",
    "═══════════════════════════════════════════════════════════\n",
    "  Quick start:\n",
    "    run_clams_analysis('./clams_data/')\n",
    "  Help:\n",
    "    ?clams\n",
    "    vignette('clams-analysis')\n",
    "═══════════════════════════════════════════════════════════\n"
  )
}

# ============================================================================
# Deprecated Functions
# ============================================================================

#' @rdname clams-deprecated
#' @name clams-deprecated
#' @title Deprecated functions in clams
#' @description These functions are deprecated and will be removed in future versions.
NULL
