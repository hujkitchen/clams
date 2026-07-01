# ============================================================================
# CLAMS Data Loading and Processing Functions
# ============================================================================

#' Load and process CLAMS metabolic data
#'
#' Reads CLAMS CSV files, parses timestamps, assigns light/dark cycles,
#' and optionally aligns all groups to 7:00 AM for circadian synchronization.
#'
#' @param data_folder Character path to folder containing CLAMS CSV files
#' @param metadata_file Character path to metadata CSV file with group assignments
#' @param align_to_7am Logical; if TRUE, align all groups to start at 7:00 AM
#' @param normalize_groups Logical; if TRUE, normalize each group to start at t=0
#'   (only used when align_to_7am = FALSE)
#'
#' @return A data frame with processed CLAMS data including Elapsed_Hours column
#' @export
#'
#' @examples
#' \dontrun{
#' # Load with 7AM alignment (recommended)
#' data <- load_clams_data("./clams_data/", "mouse_metadata.csv")
#'
#' # Load with group normalization
#' data <- load_clams_data("./clams_data/", "mouse_metadata.csv",
#'                         align_to_7am = FALSE)
#' }
load_clams_data <- function(data_folder,
                            metadata_file,
                            align_to_7am = TRUE,
                            normalize_groups = TRUE) {

  # =========================================================================
  # Input validation
  # =========================================================================

  if (!dir.exists(data_folder)) {
    stop(sprintf("Data folder '%s' does not exist!", data_folder))
  }

  if (!file.exists(metadata_file)) {
    stop(sprintf(
      "Metadata file '%s' not found!\n",
      "Run create_metadata_template() first to create the template.",
      metadata_file
    ))
  }

  # =========================================================================
  # Read metadata
  # =========================================================================

  cli::cli_h2("Loading CLAMS Data")
  cli::cli_alert_info("Reading metadata from: {metadata_file}")

  metadata <- safe_read_clams_csv(metadata_file)

  if (is.null(metadata) || nrow(metadata) == 0) {
    stop("Metadata file is empty or could not be read")
  }

  # Validate metadata columns
  required_meta_cols <- c("File_Name", "Mouse_ID", "Group")
  missing_meta <- setdiff(required_meta_cols, names(metadata))
  if (length(missing_meta) > 0) {
    stop(sprintf("Metadata missing columns: %s",
                 paste(missing_meta, collapse = ", ")))
  }

  # Filter valid entries
  metadata <- metadata[
    !is.na(metadata$Mouse_ID) & metadata$Mouse_ID != "" &
      !is.na(metadata$Group) & metadata$Group != "" &
      !is.na(metadata$File_Name) & metadata$File_Name != "",
  ]

  if (nrow(metadata) == 0) {
    stop("No valid entries in metadata (all rows have empty Group or Mouse_ID)")
  }

  n_mice <- nrow(metadata)
  cli::cli_alert_info("Metadata loaded: {n_mice} mice across {length(unique(metadata$Group))} groups")

  # Print group summary
  group_counts <- table(metadata$Group)
  cli::cli_h3("Group Summary")
  for (grp in names(group_counts)) {
    cli::cli_li("{grp}: {group_counts[grp]} mice")
  }

  # =========================================================================
  # Load individual CSV files
  # =========================================================================

  cli::cli_h3("Reading CLAMS CSV files")

  all_data_list <- list()
  files_loaded <- 0
  files_failed <- 0

  for (i in 1:nrow(metadata)) {
    row <- metadata[i, ]
    file_path <- file.path(data_folder, row$File_Name)

    if (!file.exists(file_path)) {
      cli::cli_alert_warning("File not found: {row$File_Name}")
      files_failed <- files_failed + 1
      next
    }

    # Read CSV file
    df <- safe_read_clams_csv(file_path)

    if (is.null(df) || nrow(df) == 0) {
      cli::cli_alert_warning("Empty or unreadable: {row$File_Name}")
      files_failed <- files_failed + 1
      next
    }

    # =======================================================================
    # Process timestamps
    # =======================================================================

    # Rename timestamp column
    timestamp_cols <- grep("DATE.*TIME|TIMESTAMP|DATETIME", names(df),
                           ignore.case = TRUE, value = TRUE)

    if (length(timestamp_cols) > 0) {
      names(df)[names(df) == timestamp_cols[1]] <- "Timestamp"
    } else if ("Timestamp" %in% names(df)) {
      # Already named correctly
    } else {
      cli::cli_alert_warning("No timestamp column found in {row$File_Name}")
      df$Timestamp <- NA
    }

    # Parse timestamp
    if ("Timestamp" %in% names(df) && !all(is.na(df$Timestamp))) {
      # Try multiple datetime formats
      df$Timestamp <- tryCatch({
        lubridate::parse_date_time(
          df$Timestamp,
          orders = c("ymd HM", "ymd HMS", "mdy HM", "mdy HMS",
                     "dmy HM", "dmy HMS", "ymd")
        )
      }, error = function(e) {
        cli::cli_alert_warning("Could not parse timestamps in {row$File_Name}")
        return(rep(NA, nrow(df)))
      })

      # Extract time components
      df$Hour <- lubridate::hour(df$Timestamp)
      df$Minute <- lubridate::minute(df$Timestamp)
      df$Date <- as.Date(df$Timestamp)

      # Assign light/dark cycle
      df$Cycle <- ifelse(
        !is.na(df$Hour) & df$Hour >= 7 & df$Hour < 19,
        "Light",
        "Dark"
      )

    } else {
      df$Hour <- NA
      df$Minute <- NA
      df$Date <- NA
      df$Cycle <- NA
    }

    # =======================================================================
    # Add metadata
    # =======================================================================

    df$Mouse_ID <- row$Mouse_ID
    df$Group <- row$Group

    # Add optional metadata columns if present
    optional_cols <- c("Strain", "Sex", "Age", "Treatment", "Diet", "CHAN")
    for (col in optional_cols) {
      if (col %in% names(row) && !is.na(row[[col]]) && row[[col]] != "") {
        df[[col]] <- row[[col]]
      }
    }

    # =======================================================================
    # Clean and validate
    # =======================================================================

    # Rename standard CLAMS columns
    col_renames <- c(
      "FEED1_ACC" = "FEED1 ACC",
      "FEED1 ACC" = "FEED1_ACC",
      "DRINK1_ACC" = "DRINK1 ACC",
      "DRINK1 ACC" = "DRINK1_ACC"
    )

    for (old_name in names(col_renames)) {
      if (old_name %in% names(df)) {
        names(df)[names(df) == old_name] <- col_renames[old_name]
      }
    }

    # Ensure numeric columns are numeric
    numeric_cols <- intersect(
      c("VO2", "VCO2", "RER", "HEAT", "XTOT", "XAMB",
        "FEED1_ACC", "DRINK1_ACC"),
      names(df)
    )

    for (col in numeric_cols) {
      df[[col]] <- suppressWarnings(as.numeric(df[[col]]))
    }

    # Filter out invalid cycles
    df <- df[!is.na(df$Cycle) & df$Cycle %in% c("Light", "Dark"), ]

    if (nrow(df) == 0) {
      cli::cli_alert_warning("No valid data after filtering: {row$File_Name}")
      files_failed <- files_failed + 1
      next
    }

    # Count cycles
    n_light <- sum(df$Cycle == "Light", na.rm = TRUE)
    n_dark <- sum(df$Cycle == "Dark", na.rm = TRUE)

    cli::cli_alert_success("{row$Mouse_ID} ({row$Group}): {nrow(df)} intervals [Light: {n_light}, Dark: {n_dark}]")

    all_data_list[[length(all_data_list) + 1]] <- df
    files_loaded <- files_loaded + 1
  }

  # =========================================================================
  # Combine all data
  # =========================================================================

  if (length(all_data_list) == 0) {
    stop("No data files were successfully loaded!")
  }

  all_data <- do.call(rbind, all_data_list)
  rownames(all_data) <- NULL

  cli::cli_alert_success("Combined: {nrow(all_data)} total intervals from {files_loaded} files")
  if (files_failed > 0) {
    cli::cli_alert_warning("{files_failed} file(s) failed to load")
  }

  # =========================================================================
  # Time alignment
  # =========================================================================

  if (align_to_7am) {
    cli::cli_h2("Aligning to 7:00 AM (Light Cycle Start)")

    # Find first 7:00 AM for each group
    seven_am_info <- do.call(rbind, lapply(
      split(all_data, all_data$Group),
      function(g_data) {
        seven_am_rows <- g_data[!is.na(g_data$Hour) & g_data$Hour == 7, ]
        if (nrow(seven_am_rows) > 0) {
          first_7am <- min(seven_am_rows$Timestamp, na.rm = TRUE)
          exp_start <- min(g_data$Timestamp, na.rm = TRUE)
          hours_to_7am <- as.numeric(difftime(first_7am, exp_start, units = "hours"))

          data.frame(
            Group = unique(g_data$Group),
            first_7am = first_7am,
            hours_to_7am = hours_to_7am,
            stringsAsFactors = FALSE
          )
        } else {
          cli::cli_alert_warning("No 7:00 AM found for group {unique(g_data$Group)}")
          data.frame(
            Group = unique(g_data$Group),
            first_7am = min(g_data$Timestamp, na.rm = TRUE),
            hours_to_7am = 0,
            stringsAsFactors = FALSE
          )
        }
      }
    ))

    # Print alignment info
    cli::cli_h3("Alignment Summary")
    for (i in 1:nrow(seven_am_info)) {
      cli::cli_li("{seven_am_info$Group[i]}: first 7AM at {format(seven_am_info$first_7am[i], '%m/%d %H:%M')} (+{round(seven_am_info$hours_to_7am[i], 1)}h from start)")
    }

    # Apply alignment
    all_data <- merge(all_data, seven_am_info[, c("Group", "first_7am")], by = "Group")
    all_data$Elapsed_Hours <- as.numeric(
      difftime(all_data$Timestamp, all_data$first_7am, units = "hours")
    )
    all_data$first_7am <- NULL

  } else if (normalize_groups) {
    cli::cli_h2("Normalizing: Each group starts at t=0")

    # Each group starts at its own t=0
    for (grp in unique(all_data$Group)) {
      idx <- all_data$Group == grp
      min_time <- min(all_data$Timestamp[idx], na.rm = TRUE)
      all_data$Elapsed_Hours[idx] <- as.numeric(
        difftime(all_data$Timestamp[idx], min_time, units = "hours")
      )
    }

  } else {
    cli::cli_h2("Global alignment to earliest timestamp")

    # All groups aligned to global start
    global_start <- min(all_data$Timestamp, na.rm = TRUE)
    all_data$Elapsed_Hours <- as.numeric(
      difftime(all_data$Timestamp, global_start, units = "hours")
    )
  }

  # =========================================================================
  # Print time ranges
  # =========================================================================

  cli::cli_h3("Normalized Time Ranges")

  time_ranges <- do.call(rbind, lapply(
    split(all_data, all_data$Group),
    function(g_data) {
      data.frame(
        Group = unique(g_data$Group),
        Start = min(g_data$Elapsed_Hours, na.rm = TRUE),
        End = max(g_data$Elapsed_Hours, na.rm = TRUE),
        Duration = max(g_data$Elapsed_Hours, na.rm = TRUE) -
          min(g_data$Elapsed_Hours, na.rm = TRUE),
        stringsAsFactors = FALSE
      )
    }
  ))

  for (i in 1:nrow(time_ranges)) {
    cli::cli_li("{time_ranges$Group[i]}: {round(time_ranges$Start[i],1)} to {round(time_ranges$End[i],1)}h ({round(time_ranges$Duration[i]/24,1)} days)")
  }

  # Common window
  max_start <- max(time_ranges$Start, na.rm = TRUE)
  min_end <- min(time_ranges$End, na.rm = TRUE)

  if (max_start < min_end) {
    common_dur <- min_end - max_start
    cli::cli_alert_info("Common window: {round(max_start,1)} to {round(min_end,1)}h ({round(common_dur,1)}h)")
    cli::cli_alert_info("Recommended: time_period = 'first_48h'")
  } else {
    cli::cli_alert_warning("No overlapping time window between groups!")
    cli::cli_alert_info("Use align_to_7am=TRUE or normalize_groups=TRUE")
  }

  # =========================================================================
  # Return
  # =========================================================================

  cli::cli_alert_success("Data loading complete: {nrow(all_data)} rows")

  return(all_data)
}

# ============================================================================
# Data Binning Function
# ============================================================================

#' Bin CLAMS time series data into regular intervals
#'
#' Aggregates CLAMS data into regular time bins (e.g., hourly) and optionally
#' filters by a specified time period.
#'
#' @param data CLAMS data frame from load_clams_data()
#' @param time_bin Character time bin interval (e.g., "1 hour", "30 min")
#' @param time_config List with time period configuration (period, start, end)
#'
#' @return Binned and filtered data frame
#' @export
#'
#' @examples
#' \dontrun{
#' data <- load_clams_data("./clams_data/", "metadata.csv")
#' binned <- bin_clams_data(data, time_bin = "1 hour")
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

  validate_clams_data(data, stage = "raw")

  if (is.null(time_config)) {
    time_config <- get_time_period()
  }

  # =========================================================================
  # Clean data
  # =========================================================================

  cli::cli_h2("Binning CLAMS Data")
  cli::cli_alert_info("Bin size: {time_bin}")

  # Filter valid data
  data <- data[
    !is.na(data$Group) & data$Group != "" &
      !is.na(data$Cycle) & data$Cycle %in% c("Light", "Dark") &
      !is.na(data$Timestamp),
  ]

  if (nrow(data) == 0) {
    stop("No valid data after filtering")
  }

  # Detect metabolic variables
  metabolic_vars <- detect_metabolic_vars(data)
  cli::cli_alert_info("Metabolic variables detected: {paste(metabolic_vars, collapse = ', ')}")

  # =========================================================================
  # Create time bins
  # =========================================================================

  data$Time_Bin <- lubridate::floor_date(data$Timestamp, unit = time_bin)

  # =========================================================================
  # Aggregate by bins
  # =========================================================================

  # Split by Mouse_ID, Group, and Time_Bin
  split_vars <- list(data$Mouse_ID, data$Group, data$Time_Bin)
  chunks <- split(data, split_vars, drop = TRUE)

  cli::cli_alert_info("Aggregating {length(chunks)} bins...")

  binned_list <- list()

  for (chunk_name in names(chunks)) {
    chunk <- chunks[[chunk_name]]

    if (nrow(chunk) == 0) next

    # Calculate means for metabolic variables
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
        vals <- chunk[[var]]
        vals <- vals[!is.na(vals)]
        if (length(vals) > 0) {
          bin_row[[var]] <- mean(vals)
        } else {
          bin_row[[var]] <- NA
        }
      }
    }

    binned_list[[length(binned_list) + 1]] <- bin_row
  }

  # Combine
  binned_all <- do.call(rbind, binned_list)
  rownames(binned_all) <- NULL

  # Add Hour and Cycle
  binned_all$Hour <- lubridate::hour(binned_all$Time_Bin)
  binned_all$Cycle <- ifelse(
    binned_all$Hour >= 7 & binned_all$Hour < 19,
    "Light", "Dark"
  )

  # Filter valid cycles
  binned_all <- binned_all[
    !is.na(binned_all$Cycle) & binned_all$Cycle %in% c("Light", "Dark"),
  ]

  cli::cli_alert_success("Total binned: {nrow(binned_all)} time points")

  # Print group distribution
  cli::cli_h3("Group Distribution in Binned Data")
  for (grp in unique(binned_all$Group)) {
    grp_data <- binned_all[binned_all$Group == grp, ]
    n_mice <- length(unique(grp_data$Mouse_ID))
    n_pts <- nrow(grp_data)
    time_range <- range(grp_data$Elapsed_Hours, na.rm = TRUE)
    cli::cli_li("{grp}: {n_mice} mice, {n_pts} points, {round(time_range[1],1)}-{round(time_range[2],1)}h")
  }

  # =========================================================================
  # Apply time period filter
  # =========================================================================

  cli::cli_h3("Applying Time Period Filter")

  binned_filtered <- filter_time_period(binned_all, time_config)

  if (nrow(binned_filtered) == 0) {
    stop("No data remaining after time period filtering. Try a wider time window.")
  }

  # Check if any groups were lost
  groups_before <- unique(binned_all$Group)
  groups_after <- unique(binned_filtered$Group)
  groups_lost <- setdiff(groups_before, groups_after)

  if (length(groups_lost) > 0) {
    cli::cli_alert_warning("Groups lost during filtering: {paste(groups_lost, collapse = ', ')}")
    cli::cli_alert_info("These groups may not have data in the selected time window.")
  } else {
    cli::cli_alert_success("All groups retained: {paste(groups_after, collapse = ', ')}")
  }

  # =========================================================================
  # Reset elapsed hours to start at 0
  # =========================================================================

  min_elapsed <- min(binned_filtered$Elapsed_Hours, na.rm = TRUE)
  binned_filtered$Elapsed_Hours <- binned_filtered$Elapsed_Hours - min_elapsed

  # Final validation
  binned_filtered <- binned_filtered[
    !is.na(binned_filtered$Group) & binned_filtered$Group != "" &
      !is.na(binned_filtered$Cycle) & binned_filtered$Cycle %in% c("Light", "Dark"),
  ]

  # =========================================================================
  # Final summary
  # =========================================================================

  actual_min <- min(binned_filtered$Elapsed_Hours, na.rm = TRUE)
  actual_max <- max(binned_filtered$Elapsed_Hours, na.rm = TRUE)
  actual_dur <- actual_max - actual_min

  cli::cli_h3("Final Binned Data Summary")
  cli::cli_li("Points: {nrow(binned_filtered)}")
  cli::cli_li("Mice: {length(unique(binned_filtered$Mouse_ID))}")
  cli::cli_li("Groups: {paste(unique(binned_filtered$Group), collapse = ', ')}")
  cli::cli_li("Time range: {round(actual_min,1)}-{round(actual_max,1)}h ({round(actual_dur/24,2)} days)")

  # Cycle distribution
  cycle_counts <- table(binned_filtered$Cycle)
  cli::cli_li("Cycles: Light={cycle_counts['Light']}, Dark={cycle_counts['Dark']}")

  return(binned_filtered)
}

# ============================================================================
# Helper: Print data summary
# ============================================================================

#' Print summary of loaded CLAMS data
#'
#' @param data CLAMS data frame
#' @return Invisibly returns the data frame
#' @export
print_clams_summary <- function(data) {

  if (is.null(data) || nrow(data) == 0) {
    cli::cli_alert_warning("Empty data")
    return(invisible(data))
  }

  cli::cli_h2("CLAMS Data Summary")
  cli::cli_rule()

  # Basic info
  n_mice <- length(unique(data$Mouse_ID))
  n_groups <- length(unique(data$Group))
  n_rows <- nrow(data)

  cli::cli_h3("Overview")
  cli::cli_li("Total rows: {n_rows}")
  cli::cli_li("Mice: {n_mice}")
  cli::cli_li("Groups: {n_groups}")

  # Time range
  if ("Timestamp" %in% names(data)) {
    time_range <- range(data$Timestamp, na.rm = TRUE)
    cli::cli_li("Time range: {format(time_range[1], '%Y-%m-%d %H:%M')} to {format(time_range[2], '%Y-%m-%d %H:%M')}")
  }

  if ("Elapsed_Hours" %in% names(data)) {
    hrs <- range(data$Elapsed_Hours, na.rm = TRUE)
    cli::cli_li("Elapsed hours: {round(hrs[1],1)} to {round(hrs[2],1)}")
  }

  # Group breakdown
  cli::cli_h3("Groups")
  for (grp in sort(unique(data$Group))) {
    grp_data <- data[data$Group == grp, ]
    n_m <- length(unique(grp_data$Mouse_ID))
    n_r <- nrow(grp_data)
    cli::cli_li("{grp}: {n_m} mice, {n_r} rows")
  }

  # Cycle breakdown
  if ("Cycle" %in% names(data)) {
    cli::cli_h3("Cycles")
    cycle_tab <- table(data$Cycle)
    for (cyc in names(cycle_tab)) {
      cli::cli_li("{cyc}: {cycle_tab[cyc]} rows")
    }
  }

  # Variables present
  metabolic_vars <- detect_metabolic_vars(data)
  if (length(metabolic_vars) > 0) {
    cli::cli_h3("Metabolic Variables")
    cli::cli_li(paste(metabolic_vars, collapse = ", "))
  }

  cli::cli_rule()

  return(invisible(data))
}
