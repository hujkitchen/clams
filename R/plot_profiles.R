# ============================================================================
# CLAMS Profile Plot Functions
# ============================================================================

#' Generate time course profile plots
#'
#' Creates publication-ready time course profiles for metabolic variables
#' with light/dark cycle shading, day separators, and SEM ribbons.
#'
#' @param binned_data Binned CLAMS data from \code{\link{bin_clams_data}}
#' @param time_config Time period configuration (default: global config)
#'
#' @return Named list of ggplot objects including individual and combined plots
#' @export
#'
#' @examples
#' \dontrun{
#' data <- load_clams_data("./clams_data/", "metadata.csv")
#' binned <- bin_clams_data(data)
#' profiles <- generate_profiles(binned)
#' profiles$Combined_Profiles
#' }
generate_profiles <- function(binned_data, time_config = NULL) {

  plots <- list()

  # =========================================================================
  # Setup and validation
  # =========================================================================

  if (is.null(time_config)) {
    time_config <- get_time_period()
  }

  if (is.null(binned_data) || nrow(binned_data) == 0) {
    cli::cli_alert_warning("No data provided for profile plots")
    return(plots)
  }

  # Clean data
  binned_data <- binned_data[
    !is.na(binned_data$Group) & binned_data$Group != "" &
      !is.na(binned_data$Cycle) & binned_data$Cycle %in% c("Light", "Dark"),
  ]

  if (nrow(binned_data) == 0) {
    cli::cli_alert_warning("No valid data after filtering")
    return(plots)
  }

  # =========================================================================
  # Configuration
  # =========================================================================

  # Variable labels
  var_labels <- list(
    "VO2"  = expression(VO[2] ~ "(ml/kg/hr)"),
    "VCO2" = expression(VCO[2] ~ "(ml/kg/hr)"),
    "RER"  = "Respiratory Exchange Ratio",
    "HEAT" = "Heat Production (kcal/hr)",
    "XTOT" = "Total Activity (counts)",
    "XAMB" = "Ambulatory Activity (counts)",
    "EE_Weir" = "Energy Expenditure (kcal/hr)",
    "CHO_Oxidation" = "CHO Oxidation (g/min)",
    "Fat_Oxidation" = "Fat Oxidation (g/min)"
  )

  # Color palette
  groups <- sort(unique(binned_data$Group))
  n_groups <- length(groups)

  group_colors <- if (n_groups <= 4) {
    ggsci::pal_aaas()(n_groups)
  } else if (n_groups <= 8) {
    ggsci::pal_aaas()(n_groups)
  } else {
    viridis::viridis(n_groups)
  }
  names(group_colors) <- groups

  # Time range info
  time_min <- floor(min(binned_data$Elapsed_Hours, na.rm = TRUE))
  time_max <- ceiling(max(binned_data$Elapsed_Hours, na.rm = TRUE))
  dur_h <- time_max - time_min

  time_title <- sprintf("%s (%.1f-%.1f h, %.1f d)",
                        time_config$period,
                        min(binned_data$Elapsed_Hours, na.rm = TRUE),
                        max(binned_data$Elapsed_Hours, na.rm = TRUE),
                        dur_h / 24)

  # Variables to plot
  profile_vars <- intersect(
    c("VO2", "VCO2", "RER", "HEAT", "XTOT", "XAMB",
      "EE_Weir", "CHO_Oxidation", "Fat_Oxidation"),
    names(binned_data)
  )

  if (length(profile_vars) == 0) {
    cli::cli_alert_warning("No metabolic variables found for profiling")
    return(plots)
  }

  cli::cli_alert_info("Generating profiles for {length(profile_vars)} variables...")

  # =========================================================================
  # Create light/dark cycle shading rectangles
  # =========================================================================

  cycle_rects <- create_cycle_rects(time_min, time_max)

  # =========================================================================
  # Prepare time course data
  # =========================================================================

  time_data <- do.call(rbind, lapply(
    split(binned_data, list(binned_data$Group, binned_data$Elapsed_Hours)),
    function(chunk) {
      if (nrow(chunk) == 0) return(NULL)

      row <- data.frame(
        Group = unique(chunk$Group),
        Elapsed_Hours = unique(chunk$Elapsed_Hours),
        Cycle = unique(chunk$Cycle),
        stringsAsFactors = FALSE
      )

      for (var in profile_vars) {
        if (var %in% names(chunk)) {
          vals <- chunk[[var]]
          vals <- vals[!is.na(vals)]
          if (length(vals) > 0) {
            row[[paste0(var, "_mean")]] <- mean(vals)
            row[[paste0(var, "_sem")]] <- stats::sd(vals) / sqrt(length(vals))
          }
        }
      }

      return(row)
    }
  ))

  # =========================================================================
  # Generate individual profile plots
  # =========================================================================

  for (var in profile_vars) {

    mean_col <- paste0(var, "_mean")
    sem_col <- paste0(var, "_sem")

    if (!mean_col %in% names(time_data)) next

    tryCatch({

      # Build plot
      p <- ggplot2::ggplot()

      # ---- Dark phase shading ----
      dark_rects <- cycle_rects[cycle_rects$fill == "Dark", ]
      if (nrow(dark_rects) > 0) {
        p <- p + ggplot2::geom_rect(
          data = dark_rects,
          ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                       ymin = -Inf, ymax = Inf),
          fill = "navy", alpha = 0.06, inherit.aes = FALSE
        )
      }

      # ---- Light phase shading ----
      light_rects <- cycle_rects[cycle_rects$fill == "Light", ]
      if (nrow(light_rects) > 0) {
        p <- p + ggplot2::geom_rect(
          data = light_rects,
          ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                       ymin = -Inf, ymax = Inf),
          fill = "gold", alpha = 0.04, inherit.aes = FALSE
        )
      }

      # ---- Day separators ----
      day_markers <- seq(24, time_max, by = 24)
      day_markers <- day_markers[day_markers > time_min & day_markers < time_max]

      for (dm in day_markers) {
        p <- p + ggplot2::geom_vline(
          xintercept = dm, linetype = "dashed",
          color = "grey60", alpha = 0.4, linewidth = 0.3
        )
      }

      # ---- Data ribbons (SEM) ----
      p <- p + ggplot2::geom_ribbon(
        data = time_data,
        ggplot2::aes(
          x = .data$Elapsed_Hours,
          ymin = !!rlang::sym(mean_col) - !!rlang::sym(sem_col),
          ymax = !!rlang::sym(mean_col) + !!rlang::sym(sem_col),
          fill = .data$Group
        ),
        alpha = 0.2
      )

      # ---- Data lines (Mean) ----
      p <- p + ggplot2::geom_line(
        data = time_data,
        ggplot2::aes(
          x = .data$Elapsed_Hours,
          y = !!rlang::sym(mean_col),
          color = .data$Group
        ),
        linewidth = 1.1
      )

      # ---- Styling ----
      y_label <- if (var %in% names(var_labels)) var_labels[[var]] else var

      p <- p +
        ggplot2::scale_color_manual(values = group_colors) +
        ggplot2::scale_fill_manual(values = group_colors) +
        ggplot2::labs(
          x = "Time (hours over 48h)",
          y = y_label,
          title = var
        ) +
        ggplot2::theme_minimal(base_size = 13) +
        ggplot2::theme(
          legend.position = "bottom",
          legend.title = ggplot2::element_blank(),
          legend.text = ggplot2::element_text(size = 10),
          plot.title = ggplot2::element_text(face = "bold", size = 15, hjust = 0.5),
          axis.title.x = ggplot2::element_text(size = 11),
          axis.title.y = ggplot2::element_text(size = 11),
          panel.grid.minor = ggplot2::element_blank(),
          panel.grid.major = ggplot2::element_line(linewidth = 0.3, color = "grey90"),
          plot.margin = ggplot2::margin(10, 10, 10, 10)
        )

      # ---- Cycle labels ----
      label_data <- cycle_rects
      label_data$mid <- (label_data$xmin + label_data$xmax) / 2
      label_data$width <- label_data$xmax - label_data$xmin
      label_data <- label_data[label_data$width > 3, ]

      if (nrow(label_data) > 0 && nrow(label_data) <= 8) {
        for (i in 1:nrow(label_data)) {
          p <- p + ggplot2::annotate(
            "text",
            x = label_data$mid[i],
            y = Inf,
            label = ifelse(label_data$fill[i] == "Light", "LIGHT", "DARK"),
            vjust = 2,
            color = ifelse(label_data$fill[i] == "Light", "#B8860B", "grey50"),
            size = 3,
            fontface = "italic"
          )
        }
      }

      plots[[paste0("Profile_", var)]] <- p

    }, error = function(e) {
      cli::cli_alert_warning("Could not create profile for {var}: {e$message}")
    })
  }

  # =========================================================================
  # Generate intake plots (cumulative food/water)
  # =========================================================================

  intake_vars <- intersect(c("FEED1_ACC", "DRINK1_ACC"), names(binned_data))

  if (length(intake_vars) > 0) {
    cli::cli_alert_info("Generating intake plots...")

    intake_labels <- list(
      "FEED1_ACC"  = "Cumulative Food Intake (g)",
      "DRINK1_ACC" = "Cumulative Water Intake (g)"
    )

    for (var in intake_vars) {

      # Skip if all zeros
      if (all(binned_data[[var]] == 0, na.rm = TRUE)) {
        cli::cli_alert_info("Skipping {var} (all values are 0)")
        next
      }

      tryCatch({

        # Calculate cumulative means
        intake_data <- do.call(rbind, lapply(
          split(binned_data, list(binned_data$Group, binned_data$Elapsed_Hours)),
          function(chunk) {
            if (nrow(chunk) == 0) return(NULL)

            vals <- chunk[[var]]
            vals <- vals[!is.na(vals)]

            if (length(vals) == 0) return(NULL)

            data.frame(
              Group = unique(chunk$Group),
              Elapsed_Hours = unique(chunk$Elapsed_Hours),
              Mean = mean(vals),
              SEM = stats::sd(vals) / sqrt(length(vals)),
              stringsAsFactors = FALSE
            )
          }
        ))

        y_label <- if (var %in% names(intake_labels)) intake_labels[[var]] else var

        p <- ggplot2::ggplot(
          intake_data,
          ggplot2::aes(x = .data$Elapsed_Hours, y = .data$Mean,
                       color = .data$Group, fill = .data$Group)
        ) +
          ggplot2::geom_ribbon(
            ggplot2::aes(ymin = .data$Mean - .data$SEM,
                         ymax = .data$Mean + .data$SEM),
            alpha = 0.15
          ) +
          ggplot2::geom_line(linewidth = 1.2) +
          ggplot2::scale_color_manual(values = group_colors) +
          ggplot2::scale_fill_manual(values = group_colors) +
          ggplot2::labs(
            x = "Time (hours over 48h)",
            y = y_label,
            title = y_label
          ) +
          ggplot2::theme_minimal(base_size = 13) +
          ggplot2::theme(
            legend.position = "bottom",
            legend.title = ggplot2::element_blank(),
            plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
            panel.grid.minor = ggplot2::element_blank()
          )

        plots[[paste0("Intake_", var)]] <- p

      }, error = function(e) {
        cli::cli_alert_warning("Could not create intake plot for {var}")
      })
    }
  }

  # =========================================================================
  # Create combined profile plot
  # =========================================================================

  prof_names <- names(plots)[grep("^Profile_", names(plots))]

  if (length(prof_names) > 0) {
    cli::cli_alert_info("Creating combined profile plot...")

    plot_list <- lapply(prof_names, function(nm) plots[[nm]])

    n_plots <- length(plot_list)
    ncol <- if (n_plots <= 3) 1 else 2
    nrow <- ceiling(n_plots / ncol)

    tryCatch({
      combined <- ggpubr::ggarrange(
        plotlist = plot_list,
        ncol = ncol,
        nrow = nrow,
        common.legend = TRUE,
        legend = "bottom"
      )

      combined <- ggpubr::annotate_figure(
        combined,
        top = ggpubr::text_grob(
          paste("Metabolic Profiles -", time_title),
          face = "bold",
          size = 18
        )
      )

      plots[["Combined_Profiles"]] <- combined

    }, error = function(e) {
      cli::cli_alert_warning("Could not create combined profile: {e$message}")
    })
  }

  cli::cli_alert_success("Generated {length(plots)} profile plots")

  return(plots)
}

# ============================================================================
# Faceted Profile Functions
# ============================================================================

#' Generate faceted profile plot
#'
#' Creates a faceted time course plot with one panel per group,
#' useful for comparing individual group patterns.
#'
#' @param binned_data Binned CLAMS data
#' @param variable Metabolic variable to plot (e.g., "VO2", "RER")
#' @param time_config Time period configuration
#'
#' @return A ggplot object
#' @export
generate_faceted_profile <- function(binned_data,
                                     variable = "VO2",
                                     time_config = NULL) {

  if (!variable %in% names(binned_data)) {
    stop(sprintf("Variable '%s' not found in data", variable))
  }

  groups <- sort(unique(binned_data$Group))
  n_groups <- length(groups)

  group_colors <- if (n_groups <= 4) ggsci::pal_aaas()(n_groups) else viridis::viridis(n_groups)
  names(group_colors) <- groups

  var_labels <- list(
    "VO2"  = expression(VO[2] ~ "(ml/kg/hr)"),
    "VCO2" = expression(VCO[2] ~ "(ml/kg/hr)"),
    "RER"  = "Respiratory Exchange Ratio",
    "HEAT" = "Heat Production (kcal/hr)",
    "XTOT" = "Total Activity (counts)"
  )

  # Prepare data
  time_data <- do.call(rbind, lapply(
    split(binned_data, list(binned_data$Group, binned_data$Elapsed_Hours)),
    function(chunk) {
      if (nrow(chunk) == 0) return(NULL)

      vals <- chunk[[variable]]
      vals <- vals[!is.na(vals)]
      if (length(vals) == 0) return(NULL)

      data.frame(
        Group = unique(chunk$Group),
        Elapsed_Hours = unique(chunk$Elapsed_Hours),
        Mean = mean(vals),
        SEM = stats::sd(vals) / sqrt(length(vals)),
        stringsAsFactors = FALSE
      )
    }
  ))

  y_label <- if (variable %in% names(var_labels)) var_labels[[variable]] else variable

  p <- ggplot2::ggplot(time_data,
                       ggplot2::aes(x = .data$Elapsed_Hours, y = .data$Mean,
                                    color = .data$Group, fill = .data$Group)) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = .data$Mean - .data$SEM, ymax = .data$Mean + .data$SEM),
      alpha = 0.2
    ) +
    ggplot2::geom_line(linewidth = 1) +
    ggplot2::facet_wrap(~ .data$Group, ncol = 2, scales = "free_y") +
    ggplot2::scale_color_manual(values = group_colors, guide = "none") +
    ggplot2::scale_fill_manual(values = group_colors, guide = "none") +
    ggplot2::labs(
      x = "Time (hours)",
      y = y_label,
      title = paste(variable, "- Individual Group Profiles")
    ) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(
      legend.position = "none",
      plot.title = ggplot2::element_text(face = "bold", size = 15, hjust = 0.5),
      strip.text = ggplot2::element_text(face = "bold", size = 11),
      strip.background = ggplot2::element_rect(fill = "grey95", color = NA),
      panel.grid.minor = ggplot2::element_blank()
    )

  return(p)
}

# ============================================================================
# Diet-Split Profile Functions
# ============================================================================

#' Generate diet-split comparison profiles
#'
#' Creates separate profile plots comparing treatment groups within each diet.
#' Useful for ND vs ND_Ps and HFD vs HFD_Ps comparisons.
#'
#' @param binned_data Binned CLAMS data
#' @param time_config Time period configuration
#'
#' @return Named list of ggplot objects
#' @export
generate_diet_split_profiles <- function(binned_data, time_config = NULL) {

  plots <- list()

  # Detect diet groups
  groups <- sort(unique(binned_data$Group))
  diet_info <- detect_diet_groups(groups)

  var_labels <- list(
    "VO2"  = expression(VO[2] ~ "(ml/kg/hr)"),
    "VCO2" = expression(VCO[2] ~ "(ml/kg/hr)"),
    "RER"  = "Respiratory Exchange Ratio",
    "HEAT" = "Heat Production (kcal/hr)",
    "XTOT" = "Total Activity (counts)"
  )

  profile_vars <- intersect(c("VO2", "VCO2", "RER", "HEAT", "XTOT"),
                            names(binned_data))

  # ---- ND Diet Comparison ----
  if (length(diet_info$nd) >= 2) {
    cli::cli_alert_info("Generating ND diet comparison profiles...")

    nd_colors <- ggsci::pal_aaas()(length(diet_info$nd))
    names(nd_colors) <- diet_info$nd

    nd_data <- binned_data[binned_data$Group %in% diet_info$nd, ]

    for (var in profile_vars) {
      tryCatch({
        time_data <- do.call(rbind, lapply(
          split(nd_data, list(nd_data$Group, nd_data$Elapsed_Hours)),
          function(chunk) {
            if (nrow(chunk) == 0) return(NULL)
            vals <- chunk[[var]]
            vals <- vals[!is.na(vals)]
            if (length(vals) == 0) return(NULL)

            data.frame(
              Group = unique(chunk$Group),
              Elapsed_Hours = unique(chunk$Elapsed_Hours),
              Mean = mean(vals),
              SEM = stats::sd(vals) / sqrt(length(vals)),
              stringsAsFactors = FALSE
            )
          }
        ))

        y_label <- if (var %in% names(var_labels)) var_labels[[var]] else var

        p <- ggplot2::ggplot(time_data,
                             ggplot2::aes(x = .data$Elapsed_Hours, y = .data$Mean,
                                          color = .data$Group, fill = .data$Group)) +
          ggplot2::geom_ribbon(
            ggplot2::aes(ymin = .data$Mean - .data$SEM, ymax = .data$Mean + .data$SEM),
            alpha = 0.25
          ) +
          ggplot2::geom_line(linewidth = 1.2) +
          ggplot2::scale_color_manual(values = nd_colors) +
          ggplot2::scale_fill_manual(values = nd_colors) +
          ggplot2::labs(x = "Time (hours)", y = y_label,
                        title = paste("ND Diet:", var)) +
          ggplot2::theme_minimal(base_size = 13) +
          ggplot2::theme(
            legend.position = "bottom",
            legend.title = ggplot2::element_blank(),
            plot.title = ggplot2::element_text(face = "bold", hjust = 0.5)
          )

        plots[[paste0("ND_", var)]] <- p
      }, error = function(e) NULL)
    }
  }

  # ---- HFD Diet Comparison ----
  if (length(diet_info$hfd) >= 2) {
    cli::cli_alert_info("Generating HFD diet comparison profiles...")

    hfd_colors <- ggsci::pal_aaas()(length(diet_info$hfd))
    names(hfd_colors) <- diet_info$hfd

    hfd_data <- binned_data[binned_data$Group %in% diet_info$hfd, ]

    for (var in profile_vars) {
      tryCatch({
        time_data <- do.call(rbind, lapply(
          split(hfd_data, list(hfd_data$Group, hfd_data$Elapsed_Hours)),
          function(chunk) {
            if (nrow(chunk) == 0) return(NULL)
            vals <- chunk[[var]]
            vals <- vals[!is.na(vals)]
            if (length(vals) == 0) return(NULL)

            data.frame(
              Group = unique(chunk$Group),
              Elapsed_Hours = unique(chunk$Elapsed_Hours),
              Mean = mean(vals),
              SEM = stats::sd(vals) / sqrt(length(vals)),
              stringsAsFactors = FALSE
            )
          }
        ))

        y_label <- if (var %in% names(var_labels)) var_labels[[var]] else var

        p <- ggplot2::ggplot(time_data,
                             ggplot2::aes(x = .data$Elapsed_Hours, y = .data$Mean,
                                          color = .data$Group, fill = .data$Group)) +
          ggplot2::geom_ribbon(
            ggplot2::aes(ymin = .data$Mean - .data$SEM, ymax = .data$Mean + .data$SEM),
            alpha = 0.25
          ) +
          ggplot2::geom_line(linewidth = 1.2) +
          ggplot2::scale_color_manual(values = hfd_colors) +
          ggplot2::scale_fill_manual(values = hfd_colors) +
          ggplot2::labs(x = "Time (hours)", y = y_label,
                        title = paste("HFD Diet:", var)) +
          ggplot2::theme_minimal(base_size = 13) +
          ggplot2::theme(
            legend.position = "bottom",
            legend.title = ggplot2::element_blank(),
            plot.title = ggplot2::element_text(face = "bold", hjust = 0.5)
          )

        plots[[paste0("HFD_", var)]] <- p
      }, error = function(e) NULL)
    }
  }

  return(plots)
}

# ============================================================================
# Hourly Average Profile
# ============================================================================

#' Generate hourly average profile
#'
#' Creates a profile plot showing the average 24-hour pattern
#' across all days in the selected period.
#'
#' @param binned_data Binned CLAMS data
#' @param variable Metabolic variable to plot
#'
#' @return A ggplot object
#' @export
generate_hourly_profile <- function(binned_data, variable = "VO2") {

  if (!variable %in% names(binned_data)) {
    stop(sprintf("Variable '%s' not found", variable))
  }

  # Aggregate by hour of day
  hourly_data <- do.call(rbind, lapply(
    split(binned_data, list(binned_data$Group, binned_data$Hour)),
    function(chunk) {
      if (nrow(chunk) == 0) return(NULL)
      vals <- chunk[[variable]]
      vals <- vals[!is.na(vals)]
      if (length(vals) == 0) return(NULL)

      data.frame(
        Group = unique(chunk$Group),
        Hour = unique(chunk$Hour),
        Mean = mean(vals),
        SEM = stats::sd(vals) / sqrt(length(vals)),
        stringsAsFactors = FALSE
      )
    }
  ))

  groups <- sort(unique(binned_data$Group))
  n_groups <- length(groups)
  group_colors <- if (n_groups <= 4) ggsci::pal_aaas()(n_groups) else viridis::viridis(n_groups)
  names(group_colors) <- groups

  var_labels <- list(
    "VO2"  = expression(VO[2] ~ "(ml/kg/hr)"),
    "VCO2" = expression(VCO[2] ~ "(ml/kg/hr)"),
    "RER"  = "Respiratory Exchange Ratio",
    "HEAT" = "Heat Production (kcal/hr)",
    "XTOT" = "Total Activity (counts)"
  )

  y_label <- if (variable %in% names(var_labels)) var_labels[[variable]] else variable

  p <- ggplot2::ggplot(hourly_data,
                       ggplot2::aes(x = .data$Hour, y = .data$Mean,
                                    color = .data$Group, fill = .data$Group)) +
    # Dark phase shading (19-24 and 0-7)
    ggplot2::annotate("rect", xmin = 19, xmax = 24, ymin = -Inf, ymax = Inf,
                      fill = "navy", alpha = 0.06) +
    ggplot2::annotate("rect", xmin = 0, xmax = 7, ymin = -Inf, ymax = Inf,
                      fill = "navy", alpha = 0.06) +
    # Light phase shading (7-19)
    ggplot2::annotate("rect", xmin = 7, xmax = 19, ymin = -Inf, ymax = Inf,
                      fill = "gold", alpha = 0.06) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = .data$Mean - .data$SEM, ymax = .data$Mean + .data$SEM),
      alpha = 0.2
    ) +
    ggplot2::geom_line(linewidth = 1.2) +
    ggplot2::geom_point(size = 2) +
    ggplot2::scale_color_manual(values = group_colors) +
    ggplot2::scale_fill_manual(values = group_colors) +
    ggplot2::scale_x_continuous(breaks = seq(0, 24, 3)) +
    ggplot2::labs(
      x = "Time of Day (hours)",
      y = y_label,
      title = paste("24-Hour Average Profile:", variable)
    ) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(
      legend.position = "bottom",
      legend.title = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold", size = 15, hjust = 0.5)
    )

  return(p)
}
