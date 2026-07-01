# ============================================================================
# CLAMS Data Processing Functions
# ============================================================================

#' Bin CLAMS time series data into regular intervals
#'
#' Aggregates CLAMS data into regular time bins and optionally filters
#' by a specified time period. Preserves elapsed hours for downstream analysis.
#'
#' @param data CLAMS data frame from \code{\link{load_clams_data}}
#' @param time_bin Character time bin interval (e.g., "1 hour", "30 min", "15 min")
#' @param time_config List with time period configuration (period, start, end)
#'
#' @return Binned and filtered data frame with Elapsed_Hours reset to start at 0
#' @export
#'
#' @examples
#' \dontrun{
#' data <- load_clams_data("./clams_data/", "metadata.csv")
#' binned <- bin_clams_data(data)
#' binned <- bin_clams_data(data, time_bin = "30 min")
#' }
bin_clams_data <- function(data,
                           time_bin = "1 hour",
                           time_config = NULL) {

  # =========================================================================
  # Input validation
  # =========================================================================

  if (is.null(data) || nrow(data) == 0) {
    stop("No data provided for binning")
  }

  # Validate required columns
  required_cols <- c("Mouse_ID", "Group", "Timestamp", "Cycle", "Elapsed_Hours")
  missing_cols <- setdiff(required_cols, names(data))
  if (length(missing_cols) > 0) {
    stop(sprintf("Missing required columns: %s",
                 paste(missing_cols, collapse = ", ")))
  }

  if (is.null(time_config)) {
    time_config <- get_time_period()
  }

  # =========================================================================
  # Clean and prepare data
  # =========================================================================

  cli::cli_h2("Processing CLAMS Data")
  cli::cli_alert_info("Time bin: {time_bin}")

  # Filter valid data
  data <- data[
    !is.na(data$Group) & data$Group != "" &
      !is.na(data$Cycle) & data$Cycle %in% c("Light", "Dark") &
      !is.na(data$Timestamp),
  ]

  if (nrow(data) == 0) {
    stop("No valid data after cleaning")
  }

  # Detect metabolic variables
  metabolic_vars <- detect_metabolic_vars(data)

  if (length(metabolic_vars) == 0) {
    cli::cli_alert_warning("No standard CLAMS metabolic variables detected")
    cli::cli_alert_info("Available columns: {paste(names(data), collapse = ', ')}")
    # Use all numeric columns as fallback
    metabolic_vars <- names(data)[sapply(data, is.numeric)]
    metabolic_vars <- setdiff(metabolic_vars,
                              c("Hour", "Minute", "Elapsed_Hours"))
  }

  cli::cli_alert_info("Variables to bin: {paste(metabolic_vars, collapse = ', ')}")

  # =========================================================================
  # Create time bins
  # =========================================================================

  # Round timestamps down to nearest bin
  data$Time_Bin <- lubridate::floor_date(data$Timestamp, unit = time_bin)

  # Count unique bins
  n_bins <- length(unique(data$Time_Bin))
  cli::cli_alert_info("Created {n_bins} unique time bins")

  # =========================================================================
  # Aggregate data by bins
  # =========================================================================

  cli::cli_alert_info("Aggregating data within bins...")

  # Method 1: Using aggregate (base R - most compatible)
  binned_list <- list()

  # Split by grouping variables
  data$group_key <- paste(data$Mouse_ID, data$Group, data$Time_Bin, sep = "|||")
  unique_keys <- unique(data$group_key)

  # Progress bar for large datasets
  n_keys <- length(unique_keys)
  if (n_keys > 100) {
    cli::cli_alert_info("Processing {n_keys} bins...")
  }

  for (i in seq_along(unique_keys)) {
    key <- unique_keys[i]
    chunk <- data[data$group_key == key, ]

    if (nrow(chunk) == 0) next

    # Create row with grouping info
    bin_row <- data.frame(
      Mouse_ID = unique(chunk$Mouse_ID),
      Group = unique(chunk$Group),
      Time_Bin = unique(chunk$Time_Bin),
      Elapsed_Hours = mean(chunk$Elapsed_Hours, na.rm = TRUE),
      stringsAsFactors = FALSE
    )

    # Add mean for each metabolic variable
    for (var in metabolic_vars) {
      if (var %in% names(chunk)) {
        vals <- as.numeric(chunk[[var]])
        vals <- vals[!is.na(vals)]
        if (length(vals) > 0) {
          bin_row[[var]] <- mean(vals, na.rm = TRUE)
        } else {
          bin_row[[var]] <- NA_real_
        }
      }
    }

    binned_list[[length(binned_list) + 1]] <- bin_row
  }

  # Combine all bins
  binned_all <- do.call(rbind, binned_list)
  rownames(binned_all) <- NULL

  # Remove rows where all metabolic variables are NA
  if (length(metabolic_vars) > 0) {
    na_counts <- rowSums(is.na(binned_all[, metabolic_vars, drop = FALSE]))
    binned_all <- binned_all[na_counts < length(metabolic_vars), ]
  }

  # =========================================================================
  # Add derived columns
  # =========================================================================

  # Extract hour from time bin
  binned_all$Hour <- lubridate::hour(binned_all$Time_Bin)

  # Recalculate cycle based on hour
  binned_all$Cycle <- ifelse(
    !is.na(binned_all$Hour) & binned_all$Hour >= 7 & binned_all$Hour < 19,
    "Light",
    "Dark"
  )

  # Filter valid cycles
  binned_all <- binned_all[
    !is.na(binned_all$Cycle) & binned_all$Cycle %in% c("Light", "Dark"),
  ]

  cli::cli_alert_success("Binned: {nrow(binned_all)} time points")

  # =========================================================================
  # Print distribution summary
  # =========================================================================

  cli::cli_h3("Binned Data Distribution")

  for (grp in sort(unique(binned_all$Group))) {
    grp_data <- binned_all[binned_all$Group == grp, ]
    n_mice <- length(unique(grp_data$Mouse_ID))
    n_pts <- nrow(grp_data)
    time_range <- range(grp_data$Elapsed_Hours, na.rm = TRUE)

    cli::cli_li("{grp}: {n_mice} mice, {n_pts} points, {round(time_range[1],1)}-{round(time_range[2],1)}h")
  }

  # Cycle distribution
  cycle_counts <- table(binned_all$Cycle)
  cli::cli_li("Cycles: Light={cycle_counts['Light']}, Dark={cycle_counts['Dark']}")

  # =========================================================================
  # Apply time period filter
  # =========================================================================

  cli::cli_h3("Filtering by Time Period")

  binned_filtered <- filter_time_period(binned_all, time_config)

  if (is.null(binned_filtered) || nrow(binned_filtered) == 0) {
    stop("No data remaining after time period filtering!")
  }

  # Check group retention
  groups_before <- sort(unique(binned_all$Group))
  groups_after <- sort(unique(binned_filtered$Group))
  groups_lost <- setdiff(groups_before, groups_after)

  if (length(groups_lost) > 0) {
    cli::cli_alert_warning("Groups lost: {paste(groups_lost, collapse = ', ')}")

    # Show why groups were lost
    for (grp in groups_lost) {
      grp_data <- binned_all[binned_all$Group == grp, ]
      grp_range <- range(grp_data$Elapsed_Hours, na.rm = TRUE)
      cli::cli_li("{grp} data range: {round(grp_range[1],1)}-{round(grp_range[2],1)}h")
    }

    cli::cli_alert_info("Consider a wider time window or check group alignment")
  } else {
    cli::cli_alert_success("All {length(groups_after)} groups retained")
  }

  # =========================================================================
  # Reset elapsed hours
  # =========================================================================

  # Reset so filtered data starts at t=0
  min_elapsed <- min(binned_filtered$Elapsed_Hours, na.rm = TRUE)
  binned_filtered$Elapsed_Hours <- binned_filtered$Elapsed_Hours - min_elapsed

  # =========================================================================
  # Final validation
  # =========================================================================

  # Remove any remaining invalid rows
  binned_final <- binned_filtered[
    !is.na(binned_filtered$Group) & binned_filtered$Group != "" &
      !is.na(binned_filtered$Cycle) & binned_filtered$Cycle %in% c("Light", "Dark"),
  ]

  # Remove helper column
  binned_final$group_key <- NULL

  # =========================================================================
  # Final summary
  # =========================================================================

  actual_min <- min(binned_final$Elapsed_Hours, na.rm = TRUE)
  actual_max <- max(binned_final$Elapsed_Hours, na.rm = TRUE)
  actual_dur <- actual_max - actual_min

  cli::cli_h3("Final Binned Data Summary")
  cli::cli_rule()
  cli::cli_li("Total points: {nrow(binned_final)}")
  cli::cli_li("Mice: {length(unique(binned_final$Mouse_ID))}")
  cli::cli_li("Groups: {paste(sort(unique(binned_final$Group)), collapse = ', ')}")
  cli::cli_li("Time range: {round(actual_min,1)} to {round(actual_max,1)} hours")
  cli::cli_li("Duration: {round(actual_dur,1)} hours ({round(actual_dur/24,2)} days)")
  cli::cli_rule()

  return(binned_final)
}

# ============================================================================
# Data Cleaning Functions
# ============================================================================

#' Clean and validate CLAMS data
#'
#' Removes invalid rows, handles missing values, and ensures data integrity.
#'
#' @param data CLAMS data frame
#' @param remove_na Logical; remove rows with NA in metabolic variables
#' @param remove_outliers Logical; remove statistical outliers
#' @param outlier_sd Numeric; SD threshold for outlier detection
#'
#' @return Cleaned data frame
#' @export
clean_clams_data <- function(data,
                             remove_na = TRUE,
                             remove_outliers = FALSE,
                             outlier_sd = 3) {

  cli::cli_h2("Cleaning CLAMS Data")

  n_original <- nrow(data)

  # Remove rows with NA Group or Cycle
  data <- data[!is.na(data$Group) & data$Group != "" &
                 !is.na(data$Cycle) & data$Cycle %in% c("Light", "Dark"), ]

  n_after_filter <- nrow(data)
  cli::cli_li("Removed {n_original - n_after_filter} invalid rows")

  # Remove rows with NA in metabolic variables
  if (remove_na) {
    metabolic_vars <- detect_metabolic_vars(data)
    if (length(metabolic_vars) > 0) {
      complete_rows <- complete.cases(data[, metabolic_vars, drop = FALSE])
      data <- data[complete_rows, ]
      n_after_na <- nrow(data)
      cli::cli_li("Removed {n_after_filter - n_after_na} rows with NA values")
    }
  }

  # Remove outliers
  if (remove_outliers) {
    metabolic_vars <- detect_metabolic_vars(data)
    for (var in metabolic_vars) {
      if (var %in% names(data)) {
        vals <- data[[var]]
        mu <- mean(vals, na.rm = TRUE)
        sigma <- stats::sd(vals, na.rm = TRUE)

        if (!is.na(sigma) && sigma > 0) {
          outliers <- abs(vals - mu) > outlier_sd * sigma
          outliers[is.na(outliers)] <- FALSE
          n_outliers <- sum(outliers)

          if (n_outliers > 0) {
            data[[var]][outliers] <- NA
            cli::cli_li("Flagged {n_outliers} outliers in {var} (> {outlier_sd} SD)")
          }
        }
      }
    }
  }

  n_final <- nrow(data)
  cli::cli_alert_success("Cleaned: {n_original} -> {n_final} rows ({round(100*n_final/n_original,1)}%)")

  return(data)
}

# ============================================================================
# Data Transformation Functions
# ============================================================================

#' Calculate derived metabolic parameters
#'
#' Computes additional metabolic parameters from existing CLAMS data.
#'
#' @param data CLAMS data frame
#' @param calculate_ee Logical; calculate energy expenditure
#' @param calculate_cho Logical; calculate carbohydrate oxidation
#' @param calculate_fat Logical; calculate fat oxidation
#'
#' @return Data frame with additional calculated columns
#' @export
calculate_derived_params <- function(data,
                                     calculate_ee = TRUE,
                                     calculate_cho = TRUE,
                                     calculate_fat = TRUE) {

  cli::cli_h2("Calculating Derived Parameters")

  # Energy Expenditure (Weir equation)
  if (calculate_ee && all(c("VO2", "VCO2") %in% names(data))) {
    # EE (kcal/hr) = 3.941 * VO2 + 1.106 * VCO2
    data$EE_Weir <- 3.941 * data$VO2 + 1.106 * data$VCO2
    cli::cli_alert_success("Energy Expenditure (Weir): EE_Weir column added")
  }

  # Carbohydrate oxidation
  if (calculate_cho && all(c("VO2", "VCO2") %in% names(data))) {
    # CHO (g/min) = 4.585 * VCO2 - 3.226 * VO2
    data$CHO_Oxidation <- 4.585 * data$VCO2 - 3.226 * data$VO2
    # Set negative values to 0
    data$CHO_Oxidation[data$CHO_Oxidation < 0] <- 0
    cli::cli_alert_success("CHO Oxidation: CHO_Oxidation column added")
  }

  # Fat oxidation
  if (calculate_fat && all(c("VO2", "VCO2") %in% names(data))) {
    # Fat (g/min) = 1.695 * VO2 - 1.701 * VCO2
    data$Fat_Oxidation <- 1.695 * data$VO2 - 1.701 * data$VCO2
    # Set negative values to 0
    data$Fat_Oxidation[data$Fat_Oxidation < 0] <- 0
    cli::cli_alert_success("Fat Oxidation: Fat_Oxidation column added")
  }

  # Total Activity
  if ("XTOT" %in% names(data) && "XAMB" %in% names(data)) {
    data$XFINE <- data$XTOT - data$XAMB
    cli::cli_alert_success("Fine Activity: XFINE column added (XTOT - XAMB)")
  }

  # Oxygen consumption per activity
  if (all(c("VO2", "XTOT") %in% names(data))) {
    data$VO2_per_Activity <- data$VO2 / pmax(data$XTOT, 1)
    cli::cli_alert_success("VO2/Activity ratio: VO2_per_Activity column added")
  }

  return(data)
}

# ============================================================================
# Data Subsetting Functions
# ============================================================================

#' Subset CLAMS data by groups
#'
#' Extracts data for specified experimental groups.
#'
#' @param data CLAMS data frame
#' @param groups Character vector of group names to keep
#' @param invert Logical; if TRUE, exclude specified groups instead
#'
#' @return Subsetted data frame
#' @export
subset_by_group <- function(data, groups, invert = FALSE) {

  if (!"Group" %in% names(data)) {
    stop("Data does not contain 'Group' column")
  }

  available_groups <- unique(data$Group)

  # Check if specified groups exist
  missing_groups <- setdiff(groups, available_groups)
  if (length(missing_groups) > 0) {
    cli::cli_alert_warning("Groups not found: {paste(missing_groups, collapse = ', ')}")
    cli::cli_alert_info("Available groups: {paste(available_groups, collapse = ', ')}")
  }

  valid_groups <- intersect(groups, available_groups)

  if (length(valid_groups) == 0) {
    stop("None of the specified groups found in data")
  }

  if (invert) {
    result <- data[!data$Group %in% valid_groups, ]
    cli::cli_alert_info("Excluded groups: {paste(valid_groups, collapse = ', ')}")
  } else {
    result <- data[data$Group %in% valid_groups, ]
    cli::cli_alert_info("Kept groups: {paste(valid_groups, collapse = ', ')}")
  }

  cli::cli_alert_success("Subset: {nrow(data)} -> {nrow(result)} rows")

  return(result)
}

#' Subset CLAMS data by cycle phase
#'
#' Extracts data for specific light/dark cycle phases.
#'
#' @param data CLAMS data frame
#' @param cycle Character; "Light", "Dark", or "Both"
#'
#' @return Subsetted data frame
#' @export
subset_by_cycle <- function(data, cycle = c("Light", "Dark", "Both")) {

  cycle <- match.arg(cycle)

  if (!"Cycle" %in% names(data)) {
    stop("Data does not contain 'Cycle' column")
  }

  if (cycle == "Both") {
    cli::cli_alert_info("Keeping both Light and Dark phases")
    return(data)
  }

  result <- data[data$Cycle == cycle, ]
  cli::cli_alert_success("Subset to {cycle} phase: {nrow(data)} -> {nrow(result)} rows")

  return(result)
}

#' Subset CLAMS data by time range
#'
#' Extracts data within a specific elapsed hours range.
#'
#' @param data CLAMS data frame
#' @param start_hours Numeric; start time in hours
#' @param end_hours Numeric; end time in hours
#'
#' @return Subsetted data frame
#' @export
subset_by_time <- function(data, start_hours, end_hours) {

  if (!"Elapsed_Hours" %in% names(data)) {
    stop("Data does not contain 'Elapsed_Hours' column")
  }

  if (start_hours >= end_hours) {
    stop("start_hours must be less than end_hours")
  }

  result <- data[
    data$Elapsed_Hours >= start_hours &
      data$Elapsed_Hours <= end_hours,
  ]

  cli::cli_alert_success("Time subset ({start_hours}-{end_hours}h): {nrow(data)} -> {nrow(result)} rows")

  return(result)
}

# ============================================================================
# Data Aggregation Functions
# ============================================================================

#' Aggregate CLAMS data by time of day
#'
#' Calculates average values for each hour of the day across all days.
#'
#' @param data CLAMS data frame
#' @param group_vars Additional grouping variables
#'
#' @return Aggregated data frame with hourly averages
#' @export
aggregate_by_hour <- function(data, group_vars = c("Group", "Cycle")) {

  if (!"Hour" %in% names(data)) {
    stop("Data does not contain 'Hour' column")
  }

  metabolic_vars <- detect_metabolic_vars(data)

  if (length(metabolic_vars) == 0) {
    stop("No metabolic variables found")
  }

  cli::cli_alert_info("Aggregating by hour of day...")

  # Create grouping formula
  all_groups <- c(group_vars, "Hour")

  # Aggregate
  result <- do.call(rbind, lapply(split(data, data[all_groups]), function(chunk) {
    if (nrow(chunk) == 0) return(NULL)

    row <- data.frame(
      Hour = unique(chunk$Hour),
      stringsAsFactors = FALSE
    )

    for (gv in group_vars) {
      if (gv %in% names(chunk)) {
        row[[gv]] <- unique(chunk[[gv]])
      }
    }

    for (var in metabolic_vars) {
      if (var %in% names(chunk)) {
        vals <- chunk[[var]]
        vals <- vals[!is.na(vals)]
        if (length(vals) > 0) {
          row[[paste0(var, "_Mean")]] <- mean(vals)
          row[[paste0(var, "_SEM")]] <- stats::sd(vals) / sqrt(length(vals))
          row[[paste0(var, "_N")]] <- length(vals)
        }
      }
    }

    return(row)
  }))

  rownames(result) <- NULL
  cli::cli_alert_success("Hourly aggregation: {nrow(result)} rows")

  return(result)
}

#' Aggregate CLAMS data by light/dark cycle
#'
#' Calculates average values separately for light and dark phases.
#'
#' @param data CLAMS data frame
#' @param group_vars Additional grouping variables
#'
#' @return Aggregated data frame with cycle averages
#' @export
aggregate_by_cycle <- function(data, group_vars = "Group") {

  if (!"Cycle" %in% names(data)) {
    stop("Data does not contain 'Cycle' column")
  }

  metabolic_vars <- detect_metabolic_vars(data)

  if (length(metabolic_vars) == 0) {
    stop("No metabolic variables found")
  }

  cli::cli_alert_info("Aggregating by Light/Dark cycle...")

  all_groups <- c(group_vars, "Cycle")

  result <- do.call(rbind, lapply(split(data, data[all_groups]), function(chunk) {
    if (nrow(chunk) == 0) return(NULL)

    row <- data.frame(
      Cycle = unique(chunk$Cycle),
      stringsAsFactors = FALSE
    )

    for (gv in group_vars) {
      if (gv %in% names(chunk)) {
        row[[gv]] <- unique(chunk[[gv]])
      }
    }

    for (var in metabolic_vars) {
      if (var %in% names(chunk)) {
        vals <- chunk[[var]]
        vals <- vals[!is.na(vals)]
        if (length(vals) > 0) {
          row[[paste0(var, "_Mean")]] <- mean(vals)
          row[[paste0(var, "_SEM")]] <- stats::sd(vals) / sqrt(length(vals))
          row[[paste0(var, "_SD")]] <- stats::sd(vals)
          row[[paste0(var, "_N")]] <- length(vals)
        }
      }
    }

    return(row)
  }))

  rownames(result) <- NULL
  cli::cli_alert_success("Cycle aggregation: {nrow(result)} rows")

  return(result)
}

# ============================================================================
# Data Summary Functions
# ============================================================================

#' Get comprehensive data summary
#'
#' Creates a detailed summary of CLAMS data including group counts,
#' time ranges, and variable statistics.
#'
#' @param data CLAMS data frame
#'
#' @return List containing summary statistics
#' @export
summarize_clams_data <- function(data) {

  cli::cli_h2("CLAMS Data Summary")
  cli::cli_rule()

  summary <- list()

  # Basic info
  summary$n_rows <- nrow(data)
  summary$n_mice <- length(unique(data$Mouse_ID))
  summary$n_groups <- length(unique(data$Group))
  summary$groups <- sort(unique(data$Group))

  cli::cli_h3("Overview")
  cli::cli_li("Rows: {summary$n_rows}")
  cli::cli_li("Mice: {summary$n_mice}")
  cli::cli_li("Groups: {summary$n_groups} ({paste(summary$groups, collapse = ', ')})")

  # Time range
  if ("Timestamp" %in% names(data)) {
    time_range <- range(data$Timestamp, na.rm = TRUE)
    summary$time_start <- time_range[1]
    summary$time_end <- time_range[2]
    summary$duration_hours <- as.numeric(difftime(time_range[2], time_range[1], units = "hours"))
    cli::cli_li("Time: {format(time_range[1], '%Y-%m-%d %H:%M')} to {format(time_range[2], '%Y-%m-%d %H:%M')}")
    cli::cli_li("Duration: {round(summary$duration_hours,1)} hours ({round(summary$duration_hours/24,1)} days)")
  }

  # Group details
  cli::cli_h3("Group Details")
  summary$group_details <- list()

  for (grp in summary$groups) {
    grp_data <- data[data$Group == grp, ]
    details <- list(
      n_mice = length(unique(grp_data$Mouse_ID)),
      n_rows = nrow(grp_data),
      mouse_ids = unique(grp_data$Mouse_ID)
    )
    summary$group_details[[grp]] <- details
    cli::cli_li("{grp}: {details$n_mice} mice, {details$n_rows} rows")
  }

  # Cycle distribution
  if ("Cycle" %in% names(data)) {
    cycle_tab <- table(data$Cycle)
    summary$cycle_counts <- as.list(cycle_tab)
    cli::cli_h3("Cycle Distribution")
    for (cyc in names(cycle_tab)) {
      cli::cli_li("{cyc}: {cycle_tab[cyc]} rows ({round(100*cycle_tab[cyc]/nrow(data),1)}%)")
    }
  }

  # Variable statistics
  metabolic_vars <- detect_metabolic_vars(data)
  if (length(metabolic_vars) > 0) {
    cli::cli_h3("Variable Statistics")
    summary$variable_stats <- list()

    for (var in metabolic_vars) {
      if (var %in% names(data)) {
        vals <- data[[var]]
        vals <- vals[!is.na(vals)]

        if (length(vals) > 0) {
          stats <- list(
            n = length(vals),
            mean = mean(vals),
            sd = stats::sd(vals),
            min = min(vals),
            max = max(vals),
            median = stats::median(vals)
          )
          summary$variable_stats[[var]] <- stats
          cli::cli_li("{var}: mean={round(stats$mean,2)}, SD={round(stats$sd,2)}, range=[{round(stats$min,2)}, {round(stats$max,2)}]")
        }
      }
    }
  }

  cli::cli_rule()

  return(invisible(summary))
}
