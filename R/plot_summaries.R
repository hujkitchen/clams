# ============================================================================
# CLAMS Summary Plot Functions
# ============================================================================

#' Generate summary bar charts with significance annotations
#'
#' Creates publication-ready summary bar charts showing group comparisons
#' within Light and Dark cycles. Only significant paired comparisons are
#' annotated with brackets and stars by default.
#'
#' @param binned_data Binned CLAMS data from \code{\link{bin_clams_data}}
#' @param stats_results Statistical results from \code{\link{analyze_statistics}}
#' @param paired_only Logical; if TRUE, only show significant paired comparisons
#' @param show_pvalues Logical; if TRUE, display p_adj values alongside stars
#'
#' @return Named list of ggplot objects including individual and combined plots
#' @export
#'
#' @examples
#' \dontrun{
#' stats <- analyze_statistics(binned_data)
#' summaries <- generate_summaries(binned_data, stats)
#' summaries$Combined_Summary
#' }
generate_summaries <- function(binned_data,
                               stats_results,
                               paired_only = TRUE,
                               show_pvalues = FALSE) {

  plots <- list()

  # =========================================================================
  # Setup and validation
  # =========================================================================

  if (is.null(binned_data) || nrow(binned_data) == 0) {
    cli::cli_alert_warning("No data provided for summary plots")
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
    "XAMB" = "Ambulatory Activity (counts)",
    "EE_Weir" = "Energy Expenditure (kcal/hr)"
  )

  # Color palette for groups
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
  dur_h <- max(binned_data$Elapsed_Hours, na.rm = TRUE) -
    min(binned_data$Elapsed_Hours, na.rm = TRUE)

  time_title <- sprintf("Period: %s (%.1f-%.1f h, %.1f d)",
                        ifelse(is.null(stats_results$time_period),
                               "selected", stats_results$time_period),
                        min(binned_data$Elapsed_Hours, na.rm = TRUE),
                        max(binned_data$Elapsed_Hours, na.rm = TRUE),
                        dur_h / 24)

  # Variables to summarize
  summary_vars <- intersect(
    c("VO2", "VCO2", "RER", "HEAT", "XTOT", "XAMB", "EE_Weir"),
    names(binned_data)
  )

  if (length(summary_vars) == 0) {
    cli::cli_alert_warning("No variables found for summary")
    return(plots)
  }

  cli::cli_alert_info("Generating summary plots for {length(summary_vars)} variables...")

  # =========================================================================
  # Calculate summary data
  # =========================================================================

  summary_data <- do.call(rbind, lapply(
    split(binned_data, list(binned_data$Group, binned_data$Cycle)),
    function(chunk) {
      if (nrow(chunk) == 0) return(NULL)

      row <- data.frame(
        Group = unique(chunk$Group),
        Cycle = unique(chunk$Cycle),
        N = nrow(chunk),
        stringsAsFactors = FALSE
      )

      for (var in summary_vars) {
        if (var %in% names(chunk)) {
          vals <- chunk[[var]]
          vals <- vals[!is.na(vals)]
          if (length(vals) > 0) {
            row[[paste0(var, "_Mean")]] <- mean(vals)
            row[[paste0(var, "_SEM")]] <- stats::sd(vals) / sqrt(length(vals))
          }
        }
      }

      return(row)
    }
  ))

  # =========================================================================
  # Generate individual summary plots
  # =========================================================================

  for (var in summary_vars) {

    mean_col <- paste0(var, "_Mean")
    sem_col <- paste0(var, "_SEM")

    if (!mean_col %in% names(summary_data)) next

    tryCatch({

      # ---- Base bar plot ----
      p <- ggplot2::ggplot(
        summary_data,
        ggplot2::aes(x = .data$Group, y = !!rlang::sym(mean_col), fill = .data$Group)
      ) +
        ggplot2::geom_bar(
          stat = "identity",
          width = 0.65,
          alpha = 0.9,
          color = "black",
          linewidth = 0.4
        ) +
        ggplot2::geom_errorbar(
          ggplot2::aes(
            ymin = !!rlang::sym(mean_col) - !!rlang::sym(sem_col),
            ymax = !!rlang::sym(mean_col) + !!rlang::sym(sem_col)
          ),
          width = 0.25,
          linewidth = 0.6
        ) +
        ggplot2::facet_wrap(~ .data$Cycle, nrow = 1, scales = "free_y") +
        ggplot2::scale_fill_manual(values = group_colors) +
        ggplot2::labs(
          x = "",
          y = if (var %in% names(var_labels)) var_labels[[var]] else var,
          title = var
        ) +
        ggplot2::theme_minimal(base_size = 14) +
        ggplot2::theme(
          legend.position = "none",
          plot.title = ggplot2::element_text(face = "bold", size = 16, hjust = 0.5),
          axis.text.x = ggplot2::element_text(
            angle = 30, hjust = 1, size = 11, face = "bold"
          ),
          axis.title.y = ggplot2::element_text(size = 12),
          strip.text = ggplot2::element_text(face = "bold", size = 14),
          strip.background = ggplot2::element_rect(fill = "grey92", color = NA),
          panel.grid.major.x = ggplot2::element_blank(),
          panel.grid.minor = ggplot2::element_blank(),
          panel.spacing = ggplot2::unit(2, "lines"),
          plot.margin = ggplot2::margin(15, 20, 15, 15)
        )

      # ---- Add significance annotations ----
      total_significant <- 0

      for (cp in c("Light", "Dark")) {

        cp_data <- summary_data[summary_data$Cycle == cp, ]
        max_y <- max(cp_data[[mean_col]] + cp_data[[sem_col]], na.rm = TRUE)
        groups_in_cp <- sort(unique(cp_data$Group))

        # Get significant paired comparisons for this cycle
        if (!is.null(stats_results$paired_comparisons)) {

          sig_ps <- stats_results$paired_comparisons[
            stats_results$paired_comparisons$Variable == var &
              stats_results$paired_comparisons$Cycle == cp,
          ]

          # Filter to significant only if requested
          if (paired_only) {
            sig_ps <- sig_ps[sig_ps$Significant_adj == TRUE, ]
          }

          if (nrow(sig_ps) > 0) {

            for (k in 1:nrow(sig_ps)) {
              comp <- strsplit(sig_ps$Comparison[k], " vs ")[[1]]

              if (length(comp) == 2 && all(comp %in% groups_in_cp)) {

                total_significant <- total_significant + 1

                x1 <- which(groups_in_cp == comp[1])
                x2 <- which(groups_in_cp == comp[2])

                # Calculate bracket position
                bracket_y <- max_y * (1.08 + (k - 1) * 0.14)

                # Determine if significant
                is_sig <- sig_ps$Significant_adj[k]
                bracket_color <- if (is_sig) "darkred" else "grey60"

                # Draw bracket
                p <- p +
                  ggplot2::annotate(
                    "segment",
                    x = x1, xend = x2,
                    y = bracket_y, yend = bracket_y,
                    color = bracket_color,
                    linewidth = 0.8
                  ) +
                  ggplot2::annotate(
                    "segment",
                    x = x1, xend = x1,
                    y = bracket_y - max_y * 0.02, yend = bracket_y,
                    color = bracket_color,
                    linewidth = 0.8
                  ) +
                  ggplot2::annotate(
                    "segment",
                    x = x2, xend = x2,
                    y = bracket_y - max_y * 0.02, yend = bracket_y,
                    color = bracket_color,
                    linewidth = 0.8
                  )

                # Create label
                stars <- get_stars(sig_ps$p_adj[k])

                if (show_pvalues && stars != "") {
                  label <- sprintf("%s\np_adj=%.4f", stars, sig_ps$p_adj[k])
                  label_size <- 3
                } else {
                  label <- stars
                  label_size <- 6
                }

                if (label != "") {
                  p <- p + ggplot2::annotate(
                    "text",
                    x = (x1 + x2) / 2,
                    y = bracket_y + max_y * 0.03,
                    label = label,
                    size = label_size,
                    color = if (is_sig) "darkred" else "grey50",
                    fontface = "bold",
                    lineheight = 0.9
                  )
                }
              }
            }
          }
        }
      }

      # ---- Add note if no significant comparisons ----
      if (total_significant == 0 && paired_only) {
        # Find the minimum y position across both facets
        min_y <- min(summary_data[[mean_col]], na.rm = TRUE)

        p <- p + ggplot2::annotate(
          "text",
          x = (n_groups + 1) / 2,
          y = min_y * 0.5,
          label = "No significant\npairwise differences",
          size = 4,
          color = "grey50",
          fontface = "italic",
          lineheight = 0.9
        )
      }

      plots[[paste0("Summary_", var)]] <- p

    }, error = function(e) {
      cli::cli_alert_warning("Could not create summary for {var}: {e$message}")
    })
  }

  # =========================================================================
  # Create combined summary plot
  # =========================================================================

  sum_names <- names(plots)[grep("^Summary_", names(plots))]

  if (length(sum_names) > 0) {
    cli::cli_alert_info("Creating combined summary plot...")

    plot_list <- lapply(sum_names, function(nm) plots[[nm]])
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
        "* p<0.05  ** p<0.01  *** p<0.001  (Bonferroni-adjusted p-values)"
      } else {
        "Brackets show paired comparisons with Bonferroni-adjusted p-values"
      }

      combined <- ggpubr::annotate_figure(
        combined,
        top = ggpubr::text_grob(
          paste("Light/Dark Cycle Group Comparison\n", time_title),
          face = "bold",
          size = 18,
          lineheight = 1.3
        ),
        bottom = ggpubr::text_grob(
          legend_text,
          size = 10,
          color = "grey50"
        )
      )

      plots[["Combined_Summary"]] <- combined

    }, error = function(e) {
      cli::cli_alert_warning("Could not create combined summary: {e$message}")
    })
  }

  # =========================================================================
  # Create alternative summary (Light/Dark side-by-side per group)
  # =========================================================================

  cli::cli_alert_info("Generating alternative summary view...")

  for (var in summary_vars) {

    mean_col <- paste0(var, "_Mean")
    sem_col <- paste0(var, "_SEM")

    if (!mean_col %in% names(summary_data)) next

    tryCatch({

      y_label <- if (var %in% names(var_labels)) var_labels[[var]] else var

      p <- ggplot2::ggplot(
        summary_data,
        ggplot2::aes(x = .data$Group, y = !!rlang::sym(mean_col), fill = .data$Cycle)
      ) +
        ggplot2::geom_bar(
          stat = "identity",
          position = ggplot2::position_dodge(0.8),
          width = 0.7,
          alpha = 0.9,
          color = "black",
          linewidth = 0.4
        ) +
        ggplot2::geom_errorbar(
          ggplot2::aes(
            ymin = !!rlang::sym(mean_col) - !!rlang::sym(sem_col),
            ymax = !!rlang::sym(mean_col) + !!rlang::sym(sem_col)
          ),
          position = ggplot2::position_dodge(0.8),
          width = 0.25,
          linewidth = 0.6
        ) +
        ggplot2::scale_fill_manual(
          values = c("Light" = "#FFD700", "Dark" = "#2C3E50"),
          labels = c("Light (7AM-7PM)", "Dark (7PM-7AM)")
        ) +
        ggplot2::labs(
          x = "",
          y = y_label,
          title = var,
          fill = "Cycle Phase"
        ) +
        ggplot2::theme_minimal(base_size = 14) +
        ggplot2::theme(
          legend.position = "bottom",
          legend.title = ggplot2::element_text(face = "bold", size = 11),
          legend.text = ggplot2::element_text(size = 10),
          plot.title = ggplot2::element_text(face = "bold", size = 16, hjust = 0.5),
          axis.text.x = ggplot2::element_text(
            angle = 30, hjust = 1, size = 11, face = "bold"
          ),
          axis.title.y = ggplot2::element_text(size = 12),
          panel.grid.major.x = ggplot2::element_blank(),
          panel.grid.minor = ggplot2::element_blank(),
          plot.margin = ggplot2::margin(10, 10, 10, 10)
        )

      # Add significance stars for Light vs Dark within each group
      max_y <- max(summary_data[[mean_col]] + summary_data[[sem_col]], na.rm = TRUE)

      # Add paired comparison annotations between groups for each cycle
      if (!is.null(stats_results$paired_comparisons)) {

        for (cp in c("Light", "Dark")) {
          sig_ps <- stats_results$paired_comparisons[
            stats_results$paired_comparisons$Variable == var &
              stats_results$paired_comparisons$Cycle == cp &
              stats_results$paired_comparisons$Significant_adj == TRUE,
          ]

          if (nrow(sig_ps) > 0) {
            groups_list <- sort(unique(summary_data$Group))

            for (k in 1:nrow(sig_ps)) {
              comp <- strsplit(sig_ps$Comparison[k], " vs ")[[1]]
              if (length(comp) == 2 && all(comp %in% groups_list)) {
                x_pos <- which(groups_list == comp[1])
                stars <- get_stars(sig_ps$p_adj[k])

                p <- p + ggplot2::annotate(
                  "text",
                  x = x_pos + if (cp == "Dark") 0.25 else -0.25,
                  y = max_y * 1.08,
                  label = stars,
                  size = 7,
                  fontface = "bold",
                  color = if (cp == "Light") "#B8860B" else "#1a252f"
                )
              }
            }
          }
        }
      }

      plots[[paste0("Alt_Summary_", var)]] <- p

    }, error = function(e) NULL)
  }

  # =========================================================================
  # Create combined alternative summary
  # =========================================================================

  alt_names <- names(plots)[grep("^Alt_Summary_", names(plots))]

  if (length(alt_names) > 0) {
    plot_list <- lapply(alt_names, function(nm) plots[[nm]])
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
          paste("Light vs Dark per Group\n", time_title),
          face = "bold",
          size = 18,
          lineheight = 1.3
        )
      )

      plots[["Combined_Alt_Summary"]] <- combined

    }, error = function(e) NULL)
  }

  # =========================================================================
  # Create significance heatmap (compact overview)
  # =========================================================================

  if (!is.null(stats_results$paired_comparisons) &&
      nrow(stats_results$paired_comparisons) > 0) {

    cli::cli_alert_info("Generating significance heatmap...")

    heatmap_data <- stats_results$paired_comparisons

    heatmap_data$Significance <- sapply(heatmap_data$p_adj, get_stars)

    heatmap_data$Variable_Comparison <- paste(
      heatmap_data$Variable,
      heatmap_data$Comparison,
      sep = ": "
    )

    heatmap_data$log_p <- -log10(pmax(heatmap_data$p_adj, 1e-10))
    heatmap_data$is_sig <- heatmap_data$Significant_adj

    tryCatch({
      p <- ggplot2::ggplot(
        heatmap_data,
        ggplot2::aes(
          x = .data$Cycle,
          y = .data$Variable_Comparison,
          fill = .data$log_p
        )
      ) +
        ggplot2::geom_tile(color = "white", linewidth = 1.5) +
        ggplot2::geom_text(
          ggplot2::aes(label = .data$Significance, color = .data$is_sig),
          size = 7,
          fontface = "bold",
          show.legend = FALSE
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
          title = paste("Significance Overview -", time_title)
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

      plots[["Significance_Heatmap"]] <- p

    }, error = function(e) NULL)
  }

  cli::cli_alert_success("Generated {length(plots)} summary plots")

  return(plots)
}

# ============================================================================
# Group Mean Table Plot
# ============================================================================

#' Generate group means table plot
#'
#' Creates a formatted table plot showing group means ± SEM for all variables.
#'
#' @param stats_results Statistical results from \code{\link{analyze_statistics}}
#' @param cycle_phase "Light", "Dark", or "Overall"
#'
#' @return A ggplot object
#' @export
generate_means_table <- function(stats_results, cycle_phase = "Overall") {

  if (cycle_phase == "Overall") {
    means_data <- stats_results$overall_means
  } else {
    means_data <- stats_results$group_means[
      stats_results$group_means$Cycle == cycle_phase,
    ]
  }

  if (is.null(means_data) || nrow(means_data) == 0) {
    return(
      ggplot2::ggplot() +
        ggplot2::annotate("text", x = 1, y = 1,
                          label = "No means data available",
                          size = 5, color = "grey50") +
        ggplot2::theme_void()
    )
  }

  # Identify mean and SEM columns
  mean_cols <- grep("_Mean$", names(means_data), value = TRUE)

  if (length(mean_cols) == 0) {
    return(
      ggplot2::ggplot() +
        ggplot2::annotate("text", x = 1, y = 1,
                          label = "No mean columns found",
                          size = 5, color = "grey50") +
        ggplot2::theme_void()
    )
  }

  # Reshape data for table
  table_data <- data.frame(
    Group = character(),
    Variable = character(),
    Value = character(),
    stringsAsFactors = FALSE
  )

  for (i in 1:nrow(means_data)) {
    for (col in mean_cols) {
      var_name <- gsub("_Mean$", "", col)
      sem_col <- gsub("_Mean$", "_SEM", col)

      mean_val <- means_data[[col]][i]
      sem_val <- if (sem_col %in% names(means_data)) means_data[[sem_col]][i] else NA

      if (!is.na(mean_val)) {
        value_str <- if (!is.na(sem_val)) {
          sprintf("%.3f ± %.3f", mean_val, sem_val)
        } else {
          sprintf("%.3f", mean_val)
        }

        table_data <- rbind(table_data, data.frame(
          Group = means_data$Group[i],
          Variable = var_name,
          Value = value_str,
          stringsAsFactors = FALSE
        ))
      }
    }
  }

  # Create table plot
  p <- ggplot2::ggplot(
    table_data,
    ggplot2::aes(x = .data$Group, y = .data$Variable, label = .data$Value)
  ) +
    ggplot2::geom_tile(fill = "white", color = "grey80", linewidth = 0.5) +
    ggplot2::geom_text(size = 3.5, fontface = "bold") +
    ggplot2::labs(
      x = "",
      y = "",
      title = paste("Group Means ± SEM -", cycle_phase, "Phase")
    ) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = 15, hjust = 0.5),
      axis.text = ggplot2::element_text(size = 10, face = "bold"),
      panel.grid = ggplot2::element_blank()
    )

  return(p)
}
