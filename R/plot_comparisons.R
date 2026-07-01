# ============================================================================
# CLAMS Comparison Plot Functions
# ============================================================================

#' Generate group comparison boxplots
#'
#' Creates boxplot comparisons between groups for each metabolic variable,
#' separately for Light and Dark cycles. Includes paired statistical annotations
#' with significance brackets and stars.
#'
#' @param binned_data Binned CLAMS data from \code{\link{bin_clams_data}}
#' @param stats_results Statistical results from \code{\link{analyze_statistics}}
#' @param paired_only Logical; if TRUE, only show significant paired comparisons
#' @param show_pvalues Logical; if TRUE, display p_adj values alongside stars
#'
#' @return Named list of ggplot/ggarrange objects
#' @export
#'
#' @examples
#' \dontrun{
#' stats <- analyze_statistics(binned_data)
#' comparisons <- generate_comparisons(binned_data, stats)
#' comparisons$Comparison_VO2
#' }
generate_comparisons <- function(binned_data,
                                 stats_results,
                                 paired_only = TRUE,
                                 show_pvalues = FALSE) {

  plots <- list()

  # =========================================================================
  # Setup and validation
  # =========================================================================

  if (is.null(binned_data) || nrow(binned_data) == 0) {
    cli::cli_alert_warning("No data provided for comparison plots")
    return(plots)
  }

  if (is.null(stats_results) || is.null(stats_results$paired_comparisons)) {
    cli::cli_alert_warning("No statistics available for annotations")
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
    "XAMB" = "Ambulatory Activity (counts)"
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

  # Variables to compare
  comparison_vars <- intersect(
    c("VO2", "VCO2", "RER", "HEAT", "XTOT", "XAMB"),
    names(binned_data)
  )

  if (length(comparison_vars) == 0) {
    cli::cli_alert_warning("No variables found for comparison")
    return(plots)
  }

  cli::cli_alert_info("Generating comparison plots for {length(comparison_vars)} variables...")

  # =========================================================================
  # Generate individual comparison plots
  # =========================================================================

  for (var in comparison_vars) {

    tryCatch({

      # Create Light and Dark plots
      cycle_plots <- lapply(c("Light", "Dark"), function(cp) {

        # Filter data for this cycle
        cp_data <- binned_data[
          binned_data$Cycle == cp &
            !is.na(binned_data[[var]]) &
            !is.na(binned_data$Group) &
            binned_data$Group != "",
        ]

        # Check for sufficient data
        if (nrow(cp_data) < 4 || length(unique(cp_data$Group)) < 2) {
          return(
            ggplot2::ggplot() +
              ggplot2::annotate("text", x = 1, y = 1,
                                label = "Insufficient data for\nstatistical comparison",
                                size = 4, color = "grey50") +
              ggplot2::theme_void()
          )
        }

        groups_list <- sort(unique(cp_data$Group))
        n_grps <- length(groups_list)
        max_y <- max(cp_data[[var]], na.rm = TRUE)

        # ---- Base boxplot ----
        p <- ggplot2::ggplot(
          cp_data,
          ggplot2::aes(x = .data$Group, y = !!rlang::sym(var), fill = .data$Group)
        ) +
          ggplot2::geom_boxplot(
            alpha = 0.85,
            outlier.shape = NA,
            width = 0.6,
            color = "black",
            linewidth = 0.4
          ) +
          ggplot2::geom_jitter(
            width = 0.08,
            alpha = 0.35,
            size = 1.5,
            color = "grey30"
          ) +
          ggplot2::scale_fill_manual(values = group_colors) +
          ggplot2::labs(
            x = "",
            y = if (var %in% names(var_labels)) var_labels[[var]] else var,
            title = paste(cp, "Phase")
          ) +
          ggplot2::theme_minimal(base_size = 13) +
          ggplot2::theme(
            legend.position = "none",
            plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = 14),
            axis.text.x = ggplot2::element_text(angle = 30, hjust = 1, size = 10, face = "bold"),
            axis.title.y = ggplot2::element_text(size = 11),
            panel.grid.major.x = ggplot2::element_blank(),
            panel.grid.minor = ggplot2::element_blank(),
            plot.margin = ggplot2::margin(10, 10, 20, 10)
          )

        # ---- Add paired comparison annotations ----
        if (!is.null(stats_results$paired_comparisons)) {

          # Get paired stats for this variable and cycle
          ps <- stats_results$paired_comparisons[
            stats_results$paired_comparisons$Variable == var &
              stats_results$paired_comparisons$Cycle == cp,
          ]

          # Filter to significant only if requested
          if (paired_only) {
            ps <- ps[ps$Significant_adj == TRUE, ]
          }

          if (nrow(ps) > 0) {

            # Limit to top 3 comparisons
            n_show <- min(nrow(ps), 3)

            for (k in 1:n_show) {
              comp <- strsplit(ps$Comparison[k], " vs ")[[1]]

              if (length(comp) == 2 && all(comp %in% groups_list)) {
                x1 <- which(groups_list == comp[1])
                x2 <- which(groups_list == comp[2])

                # Determine appearance based on significance
                is_sig <- ps$Significant_adj[k]
                line_color <- if (is_sig) "darkred" else "grey60"
                text_color <- if (is_sig) "darkred" else "grey50"
                line_type <- if (is_sig) "solid" else "dashed"

                # Bracket position
                bracket_y <- max_y * (1.10 + k * 0.08)

                # Draw bracket line
                p <- p + ggplot2::annotate(
                  "segment",
                  x = x1, xend = x2,
                  y = bracket_y, yend = bracket_y,
                  color = line_color,
                  linewidth = 0.6,
                  linetype = line_type
                )

                # Create annotation label
                if (show_pvalues) {
                  stars <- get_stars(ps$p_adj[k])
                  label <- sprintf("%s\np_adj=%.4f", stars, ps$p_adj[k])
                  label_size <- 2.8
                } else {
                  label <- get_stars(ps$p_adj[k])
                  label_size <- 5
                }

                if (label != "" && is_sig) {
                  p <- p + ggplot2::annotate(
                    "text",
                    x = (x1 + x2) / 2,
                    y = bracket_y + max_y * 0.02,
                    label = label,
                    size = label_size,
                    color = text_color,
                    fontface = "bold"
                  )
                }
              }
            }
          }
        }

        return(p)
      })

      # ---- Combine Light and Dark plots ----
      combined <- ggpubr::ggarrange(
        plotlist = cycle_plots,
        nrow = 1,
        ncol = 2
      )

      combined <- ggpubr::annotate_figure(
        combined,
        top = ggpubr::text_grob(
          paste("Group Comparison:", var),
          face = "bold",
          size = 16
        )
      )

      plots[[paste0("Comparison_", var)]] <- combined

    }, error = function(e) {
      cli::cli_alert_warning("Could not create comparison for {var}: {e$message}")
    })
  }

  # =========================================================================
  # Create combined comparison grid
  # =========================================================================

  comp_names <- names(plots)[grep("^Comparison_", names(plots))]

  if (length(comp_names) > 0) {
    cli::cli_alert_info("Creating combined comparison plot...")

    plot_list <- lapply(comp_names, function(nm) plots[[nm]])
    n_plots <- length(plot_list)
    ncol <- if (n_plots <= 3) 1 else 2
    nrow <- ceiling(n_plots / ncol)

    tryCatch({
      combined <- ggpubr::ggarrange(
        plotlist = plot_list,
        ncol = ncol,
        nrow = nrow
      )

      legend_text <- if (paired_only) {
        "* p<0.05  ** p<0.01  *** p<0.001 (Bonferroni-adjusted)"
      } else {
        ""
      }

      combined <- ggpubr::annotate_figure(
        combined,
        top = ggpubr::text_grob(
          "Group Comparisons: Light vs Dark Phases",
          face = "bold",
          size = 18
        ),
        bottom = ggpubr::text_grob(
          legend_text,
          size = 9,
          color = "grey50"
        )
      )

      plots[["Combined_Comparisons"]] <- combined

    }, error = function(e) {
      cli::cli_alert_warning("Could not create combined comparisons")
    })
  }

  cli::cli_alert_success("Generated {length(plots)} comparison plots")

  return(plots)
}

# ============================================================================
# Pairwise Dot Plot
# ============================================================================

#' Generate pairwise comparison dot plot
#'
#' Creates a Cleveland dot plot showing group means with error bars
#' for a specific variable and cycle phase.
#'
#' @param binned_data Binned CLAMS data
#' @param stats_results Statistical results
#' @param variable Metabolic variable to plot
#' @param cycle_phase "Light", "Dark", or "Overall"
#'
#' @return A ggplot object
#' @export
generate_pairwise_dotplot <- function(binned_data,
                                      stats_results,
                                      variable = "VO2",
                                      cycle_phase = "Overall") {

  if (!variable %in% names(binned_data)) {
    stop(sprintf("Variable '%s' not found", variable))
  }

  # Filter data by cycle
  if (cycle_phase != "Overall") {
    plot_data <- binned_data[binned_data$Cycle == cycle_phase, ]
  } else {
    plot_data <- binned_data
  }

  plot_data <- plot_data[!is.na(plot_data[[variable]]), ]

  # Calculate group means
  group_means <- do.call(rbind, lapply(
    split(plot_data, plot_data$Group),
    function(chunk) {
      vals <- chunk[[variable]]
      vals <- vals[!is.na(vals)]
      if (length(vals) == 0) return(NULL)

      data.frame(
        Group = unique(chunk$Group),
        Mean = mean(vals),
        SD = stats::sd(vals),
        N = length(vals),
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

  p <- ggplot2::ggplot(
    group_means,
    ggplot2::aes(x = .data$Mean, y = stats::reorder(.data$Group, .data$Mean),
                 color = .data$Group)
  ) +
    ggplot2::geom_point(size = 5) +
    ggplot2::geom_errorbarh(
      ggplot2::aes(xmin = .data$Mean - .data$SEM, xmax = .data$Mean + .data$SEM),
      height = 0.2, linewidth = 1.2
    ) +
    ggplot2::scale_color_manual(values = group_colors, guide = "none") +
    ggplot2::labs(
      x = y_label,
      y = "",
      title = paste(variable, "-", cycle_phase, "Phase")
    ) +
    ggplot2::theme_minimal(base_size = 14) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = 15),
      axis.text.y = ggplot2::element_text(size = 12, face = "bold"),
      panel.grid.minor = ggplot2::element_blank()
    )

  return(p)
}

# ============================================================================
# Significance Heatmap
# ============================================================================

#' Generate significance matrix heatmap
#'
#' Creates a heatmap showing all pairwise comparisons with
#' color-coded significance levels.
#'
#' @param stats_results Statistical results from \code{\link{analyze_statistics}}
#'
#' @return A ggplot object
#' @export
generate_significance_matrix <- function(stats_results) {

  if (is.null(stats_results$paired_comparisons) ||
      nrow(stats_results$paired_comparisons) == 0) {
    cli::cli_alert_warning("No paired comparisons available for heatmap")
    return(
      ggplot2::ggplot() +
        ggplot2::annotate("text", x = 1, y = 1,
                          label = "No paired comparisons available",
                          size = 5, color = "grey50") +
        ggplot2::theme_void()
    )
  }

  # Prepare data
  matrix_data <- stats_results$paired_comparisons

  matrix_data$Significance <- sapply(matrix_data$p_adj, get_stars)

  matrix_data$Variable_Comparison <- paste(
    matrix_data$Variable,
    matrix_data$Comparison,
    sep = ": "
  )

  matrix_data$log_p <- -log10(pmax(matrix_data$p_adj, 1e-10))
  matrix_data$is_sig <- matrix_data$Significant_adj

  # Create heatmap
  p <- ggplot2::ggplot(
    matrix_data,
    ggplot2::aes(x = .data$Cycle, y = .data$Variable_Comparison,
                 fill = .data$log_p)
  ) +
    ggplot2::geom_tile(color = "white", linewidth = 1.5) +
    ggplot2::geom_text(
      ggplot2::aes(label = .data$Significance, color = .data$is_sig),
      size = 7, fontface = "bold", show.legend = FALSE
    ) +
    ggplot2::scale_fill_gradient(
      low = "grey95",
      high = "darkred",
      name = expression(-log[10](p[adj]))
    ) +
    ggplot2::scale_color_manual(
      values = c("TRUE" = "white", "FALSE" = "grey60")
    ) +
    ggplot2::labs(
      x = "Cycle Phase",
      y = "",
      title = "Pairwise Comparison Significance Matrix"
    ) +
    ggplot2::theme_minimal(base_size = 14) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = 16, hjust = 0.5),
      axis.text.y = ggplot2::element_text(size = 10, face = "bold"),
      axis.text.x = ggplot2::element_text(size = 13, face = "bold"),
      axis.title.x = ggplot2::element_text(size = 13, face = "bold"),
      legend.position = "right",
      legend.title = ggplot2::element_text(size = 10),
      panel.grid = ggplot2::element_blank()
    )

  return(p)
}

# ============================================================================
# ANOVA Results Summary Plot
# ============================================================================

#' Generate ANOVA results summary bar plot
#'
#' Creates a bar plot showing F-statistics from ANOVA tests
#' for each variable and cycle phase.
#'
#' @param stats_results Statistical results from \code{\link{analyze_statistics}}
#'
#' @return A ggplot object
#' @export
generate_anova_summary <- function(stats_results) {

  # Extract ANOVA results
  if (is.null(stats_results$detailed) || nrow(stats_results$detailed) == 0) {
    return(
      ggplot2::ggplot() +
        ggplot2::annotate("text", x = 1, y = 1,
                          label = "No ANOVA results available",
                          size = 5, color = "grey50") +
        ggplot2::theme_void()
    )
  }

  anova_data <- stats_results$detailed[
    stats_results$detailed$Test == "ANOVA",
  ]

  if (nrow(anova_data) == 0) {
    return(
      ggplot2::ggplot() +
        ggplot2::annotate("text", x = 1, y = 1,
                          label = "No ANOVA results available",
                          size = 5, color = "grey50") +
        ggplot2::theme_void()
    )
  }

  # Add significance stars
  anova_data$Stars <- sapply(anova_data$p_value, get_stars)

  p <- ggplot2::ggplot(
    anova_data,
    ggplot2::aes(
      x = stats::reorder(.data$Variable, .data$Statistic),
      y = .data$Statistic,
      fill = .data$Cycle
    )
  ) +
    ggplot2::geom_bar(
      stat = "identity",
      position = ggplot2::position_dodge(0.8),
      width = 0.7,
      alpha = 0.9,
      color = "black",
      linewidth = 0.3
    ) +
    ggplot2::geom_text(
      ggplot2::aes(label = .data$Stars),
      position = ggplot2::position_dodge(0.8),
      vjust = -0.5,
      size = 6,
      fontface = "bold"
    ) +
    ggplot2::scale_fill_manual(
      values = c("Light" = "#FFD700", "Dark" = "#2C3E50", "Overall" = "grey60")
    ) +
    ggplot2::labs(
      x = "",
      y = "F-statistic",
      title = "ANOVA Results by Variable and Cycle",
      fill = "Cycle Phase"
    ) +
    ggplot2::theme_minimal(base_size = 14) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = 16, hjust = 0.5),
      axis.text.x = ggplot2::element_text(angle = 30, hjust = 1, size = 11, face = "bold"),
      axis.title.y = ggplot2::element_text(size = 12),
      legend.position = "bottom",
      legend.title = ggplot2::element_text(face = "bold", size = 11)
    )

  return(p)
}

# ============================================================================
# Paired Difference Plot
# ============================================================================

#' Generate paired difference plot
#'
#' Creates a plot showing individual paired differences between two groups
#' with connecting lines for each mouse pair.
#'
#' @param binned_data Binned CLAMS data
#' @param group1 First group name
#' @param group2 Second group name
#' @param variable Metabolic variable to plot
#' @param cycle_phase "Light", "Dark", or "Overall"
#'
#' @return A ggplot object
#' @export
generate_paired_difference <- function(binned_data,
                                       group1, group2,
                                       variable = "VO2",
                                       cycle_phase = "Overall") {

  # Filter data
  if (cycle_phase != "Overall") {
    plot_data <- binned_data[binned_data$Cycle == cycle_phase, ]
  } else {
    plot_data <- binned_data
  }

  plot_data <- plot_data[
    plot_data$Group %in% c(group1, group2) &
      !is.na(plot_data[[variable]]),
  ]

  if (nrow(plot_data) == 0) {
    stop("No data for the specified groups and variable")
  }

  # Aggregate to mouse level
  mouse_data <- do.call(rbind, lapply(
    split(plot_data, plot_data$Mouse_ID),
    function(chunk) {
      vals <- chunk[[variable]]
      vals <- vals[!is.na(vals)]
      if (length(vals) == 0) return(NULL)

      data.frame(
        Mouse_ID = unique(chunk$Mouse_ID),
        Group = unique(chunk$Group),
        Value = mean(vals),
        stringsAsFactors = FALSE
      )
    }
  ))

  # Sort and pair mice
  mice_g1 <- sort(mouse_data$Mouse_ID[mouse_data$Group == group1])
  mice_g2 <- sort(mouse_data$Mouse_ID[mouse_data$Group == group2])

  if (length(mice_g1) != length(mice_g2)) {
    stop("Groups have different numbers of mice - cannot create paired plot")
  }

  # Create pair IDs
  mouse_data$Pair <- NA
  for (i in seq_along(mice_g1)) {
    mouse_data$Pair[mouse_data$Mouse_ID == mice_g1[i]] <- i
    mouse_data$Pair[mouse_data$Mouse_ID == mice_g2[i]] <- i
  }

  # Reshape to wide format for connecting lines
  wide_data <- reshape(
    mouse_data[, c("Pair", "Group", "Value")],
    idvar = "Pair",
    timevar = "Group",
    direction = "wide"
  )
  colnames(wide_data) <- gsub("Value\\.", "", colnames(wide_data))

  var_labels <- list(
    "VO2"  = expression(VO[2] ~ "(ml/kg/hr)"),
    "VCO2" = expression(VCO[2] ~ "(ml/kg/hr)"),
    "RER"  = "Respiratory Exchange Ratio",
    "HEAT" = "Heat Production (kcal/hr)",
    "XTOT" = "Total Activity (counts)"
  )

  y_label <- if (variable %in% names(var_labels)) var_labels[[variable]] else variable

  group_colors <- ggsci::pal_aaas()(2)
  names(group_colors) <- c(group1, group2)

  p <- ggplot2::ggplot() +
    # Connecting lines
    ggplot2::geom_segment(
      data = wide_data,
      ggplot2::aes(x = 1, xend = 2,
                   y = !!rlang::sym(group1),
                   yend = !!rlang::sym(group2)),
      color = "grey50", alpha = 0.5, linewidth = 0.8
    ) +
    # Points for group 1
    ggplot2::geom_point(
      data = mouse_data[mouse_data$Group == group1, ],
      ggplot2::aes(x = 1, y = .data$Value, color = .data$Group),
      size = 3, alpha = 0.8
    ) +
    # Points for group 2
    ggplot2::geom_point(
      data = mouse_data[mouse_data$Group == group2, ],
      ggplot2::aes(x = 2, y = .data$Value, color = .data$Group),
      size = 3, alpha = 0.8
    ) +
    ggplot2::scale_color_manual(values = group_colors) +
    ggplot2::scale_x_continuous(breaks = c(1, 2), labels = c(group1, group2)) +
    ggplot2::labs(
      x = "",
      y = y_label,
      title = paste("Paired Comparison:", variable, "-", cycle_phase)
    ) +
    ggplot2::theme_minimal(base_size = 14) +
    ggplot2::theme(
      legend.position = "none",
      plot.title = ggplot2::element_text(face = "bold", size = 15, hjust = 0.5),
      axis.text.x = ggplot2::element_text(size = 13, face = "bold"),
      panel.grid.major.x = ggplot2::element_blank()
    )

  return(p)
}
