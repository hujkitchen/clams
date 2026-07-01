# ============================================================================
# CLAMS Statistical Analysis Functions
# ============================================================================

#' Perform statistical analysis on CLAMS data
#'
#' Conducts comprehensive statistical analysis including paired and unpaired
#' tests for each metabolic variable, separately for Dark and Light cycles.
#' Calculates Bonferroni-adjusted p-values for multiple comparisons.
#'
#' @param binned_data Binned CLAMS data from \code{\link{bin_clams_data}}
#' @param time_config Time period configuration (default: global config)
#'
#' @return A list containing:
#'   \item{detailed}{Data frame of all statistical test results}
#'   \item{paired_comparisons}{Data frame of paired comparison results with p_adj}
#'   \item{group_means}{Data frame of group means by cycle}
#'   \item{overall_means}{Data frame of overall group means}
#'
#' @export
#'
#' @examples
#' \dontrun{
#' data <- load_clams_data("./clams_data/", "metadata.csv")
#' binned <- bin_clams_data(data)
#' stats <- analyze_statistics(binned)
#' head(stats$paired_comparisons)
#' }
analyze_statistics <- function(binned_data, time_config = NULL) {

  # =========================================================================
  # Setup and validation
  # =========================================================================

  if (is.null(time_config)) {
    time_config <- get_time_period()
  }

  cli::cli_h1("Statistical Analysis")
  cli::cli_rule()
  cli::cli_alert_info("Period: {time_config$period}")
  cli::cli_alert_info("Time range: {round(min(binned_data$Elapsed_Hours, na.rm=TRUE),1)}-{round(max(binned_data$Elapsed_Hours, na.rm=TRUE),1)} hours")
  cli::cli_rule()

  # Validate input
  if (is.null(binned_data) || nrow(binned_data) == 0) {
    stop("No data provided for statistical analysis")
  }

  # Clean data
  binned_data <- binned_data[
    !is.na(binned_data$Group) & binned_data$Group != "" &
      !is.na(binned_data$Cycle) & binned_data$Cycle %in% c("Light", "Dark"),
  ]

  if (nrow(binned_data) == 0) {
    stop("No valid data after cleaning")
  }

  # =========================================================================
  # Detect variables and groups
  # =========================================================================

  metabolic_vars <- detect_metabolic_vars(binned_data)

  if (length(metabolic_vars) == 0) {
    stop("No metabolic variables found for analysis")
  }

  groups <- sort(unique(binned_data$Group))
  groups <- groups[!is.na(groups) & groups != ""]

  cli::cli_h2("Analysis Setup")
  cli::cli_li("Variables: {paste(metabolic_vars, collapse = ', ')}")
  cli::cli_li("Groups: {paste(groups, collapse = ', ')}")
  cli::cli_li("Cycles: Dark, Light")

  # =========================================================================
  # Find equal-sized group pairs for paired tests
  # =========================================================================

  group_sizes <- table(binned_data$Group[binned_data$Group %in% groups])

  cli::cli_h3("Group Sizes")
  for (g in names(group_sizes)) {
    n_mice <- length(unique(binned_data$Mouse_ID[binned_data$Group == g]))
    cli::cli_li("{g}: {n_mice} mice, {group_sizes[g]} data points")
  }

  # Find pairs with equal sample sizes
  paired_groups <- list()

  if (length(groups) >= 2) {
    group_pairs <- utils::combn(groups, 2, simplify = FALSE)

    for (pair in group_pairs) {
      n1 <- length(unique(binned_data$Mouse_ID[binned_data$Group == pair[1]]))
      n2 <- length(unique(binned_data$Mouse_ID[binned_data$Group == pair[2]]))

      if (n1 == n2 && n1 > 1) {
        paired_groups[[length(paired_groups) + 1]] <- pair
        cli::cli_li("Paired: {pair[1]} vs {pair[2]} ({n1} mice each)")
      }
    }
  }

  if (length(paired_groups) == 0) {
    cli::cli_alert_warning("No equal-sized groups for paired comparisons")
  } else {
    cli::cli_alert_success("{length(paired_groups)} paired group(s) identified")
  }

  # =========================================================================
  # Initialize results containers
  # =========================================================================

  all_results <- list()
  paired_results <- list()

  # =========================================================================
  # Perform analysis for each variable
  # =========================================================================

  for (var in metabolic_vars) {

    cli::cli_h2("Variable: {var}")
    cli::cli_rule()

    # Check if variable has valid data
    valid_data <- binned_data[!is.na(binned_data[[var]]), ]

    if (nrow(valid_data) < 6) {
      cli::cli_alert_warning("Insufficient data for {var} (n={nrow(valid_data)})")
      next
    }

    # =======================================================================
    # Analyze each cycle phase separately
    # =======================================================================

    for (cycle_phase in c("Dark", "Light")) {

      emoji <- if (cycle_phase == "Dark") "\U1F319" else "\U2600\UFE0F"
      cli::cli_h3("{emoji} {toupper(cycle_phase)} PHASE")

      # Filter data for this cycle
      cycle_data <- valid_data[valid_data$Cycle == cycle_phase, ]

      if (nrow(cycle_data) < 6) {
        cli::cli_alert_warning("Insufficient data for {cycle_phase} phase")
        next
      }

      cycle_groups <- sort(unique(cycle_data$Group))
      n_groups <- length(cycle_groups)

      if (n_groups < 2) {
        cli::cli_alert_warning("Only {n_groups} group(s) in {cycle_phase} phase")
        next
      }

      # =====================================================================
      # Descriptive statistics
      # =====================================================================

      cli::cli_text("Descriptive Statistics:")

      desc_stats <- data.frame(
        Group = character(),
        N = integer(),
        Mean = numeric(),
        SD = numeric(),
        SEM = numeric(),
        stringsAsFactors = FALSE
      )

      for (g in cycle_groups) {
        g_data <- cycle_data[cycle_data$Group == g, ]
        vals <- g_data[[var]]
        vals <- vals[!is.na(vals)]

        if (length(vals) > 0) {
          desc_stats <- rbind(desc_stats, data.frame(
            Group = g,
            N = length(vals),
            Mean = mean(vals),
            SD = stats::sd(vals),
            SEM = stats::sd(vals) / sqrt(length(vals)),
            stringsAsFactors = FALSE
          ))

          cli::cli_li("{g}: {round(mean(vals),3)} \U00B1 {round(stats::sd(vals)/sqrt(length(vals)),3)} (n={length(vals)})")
        }
      }

      # =====================================================================
      # Statistical tests
      # =====================================================================

      cli::cli_text("Statistical Tests:")

      tryCatch({

        if (n_groups == 2) {
          # =================================================================
          # Two groups: t-tests
          # =================================================================

          # ---- Unpaired t-test ----
          tt_unpaired <- tryCatch({
            stats::t.test(
              cycle_data[[var]][cycle_data$Group == cycle_groups[1]],
              cycle_data[[var]][cycle_data$Group == cycle_groups[2]],
              paired = FALSE,
              var.equal = FALSE
            )
          }, error = function(e) NULL)

          if (!is.null(tt_unpaired)) {
            sig_str <- if (tt_unpaired$p.value < 0.05) " *" else ""
            cli::cli_li("Unpaired t-test: t={round(tt_unpaired$statistic,3)}, df={round(tt_unpaired$parameter,1)}, p={format(tt_unpaired$p.value, digits=4)}{sig_str}")

            all_results[[paste(var, cycle_phase, "unpaired")]] <- data.frame(
              Variable = var,
              Cycle = cycle_phase,
              Test = "Unpaired t-test",
              Comparison = paste(cycle_groups[1], "vs", cycle_groups[2]),
              Statistic = tt_unpaired$statistic,
              DF = tt_unpaired$parameter,
              p_value = tt_unpaired$p.value,
              p_adj = NA_real_,
              Significant = tt_unpaired$p.value < 0.05,
              Significant_adj = NA,
              stringsAsFactors = FALSE
            )
          }

          # ---- Paired t-test ----
          # Check if groups have equal sample sizes
          n1 <- length(unique(cycle_data$Mouse_ID[cycle_data$Group == cycle_groups[1]]))
          n2 <- length(unique(cycle_data$Mouse_ID[cycle_data$Group == cycle_groups[2]]))

          if (n1 == n2 && n1 > 1) {

            # Aggregate to mouse level
            mouse_data <- do.call(rbind, lapply(
              split(cycle_data, cycle_data$Mouse_ID),
              function(md) {
                data.frame(
                  Mouse_ID = unique(md$Mouse_ID),
                  Group = unique(md$Group),
                  Value = mean(md[[var]], na.rm = TRUE),
                  stringsAsFactors = FALSE
                )
              }
            ))

            # Sort mice within each group
            mice_g1 <- sort(mouse_data$Mouse_ID[mouse_data$Group == cycle_groups[1]])
            mice_g2 <- sort(mouse_data$Mouse_ID[mouse_data$Group == cycle_groups[2]])

            # Align pairs
            mouse_data$Pair_ID <- NA
            for (j in seq_along(mice_g1)) {
              mouse_data$Pair_ID[mouse_data$Mouse_ID == mice_g1[j]] <- j
              mouse_data$Pair_ID[mouse_data$Mouse_ID == mice_g2[j]] <- j
            }

            # Create wide format
            wide_data <- reshape(
              mouse_data[, c("Pair_ID", "Group", "Value")],
              idvar = "Pair_ID",
              timevar = "Group",
              direction = "wide"
            )

            colnames(wide_data) <- gsub("Value\\.", "", colnames(wide_data))

            if (nrow(wide_data) > 1) {
              tt_paired <- tryCatch({
                stats::t.test(
                  wide_data[[cycle_groups[1]]],
                  wide_data[[cycle_groups[2]]],
                  paired = TRUE
                )
              }, error = function(e) NULL)

              if (!is.null(tt_paired)) {
                p_adj <- min(tt_paired$p.value * 2, 1)  # Bonferroni correction
                stars <- get_stars(p_adj)
                cli::cli_li("Paired t-test: t={round(tt_paired$statistic,3)}, df={tt_paired$parameter}, p={format(tt_paired$p.value, digits=4)}, p_adj={format(p_adj, digits=4)}{stars}")

                paired_results[[paste(var, cycle_phase, cycle_groups[1], cycle_groups[2])]] <- data.frame(
                  Variable = var,
                  Cycle = cycle_phase,
                  Test = "Paired t-test",
                  Comparison = paste(cycle_groups[1], "vs", cycle_groups[2]),
                  Statistic = tt_paired$statistic,
                  DF = tt_paired$parameter,
                  p_value = tt_paired$p.value,
                  p_adj = p_adj,
                  Significant = tt_paired$p.value < 0.05,
                  Significant_adj = p_adj < 0.05,
                  stringsAsFactors = FALSE
                )
              }
            }
          }

        } else if (n_groups > 2) {
          # =================================================================
          # Multiple groups: ANOVA
          # =================================================================

          # ---- One-way ANOVA ----
          aov_result <- tryCatch({
            stats::aov(stats::as.formula(paste(var, "~ Group")), data = cycle_data)
          }, error = function(e) NULL)

          if (!is.null(aov_result)) {
            aov_summary <- summary(aov_result)
            f_stat <- aov_summary[[1]]$`F value`[1]
            p_val <- aov_summary[[1]]$`Pr(>F)`[1]

            if (!is.na(p_val) && !is.nan(p_val)) {
              sig_str <- if (p_val < 0.05) " *" else ""
              cli::cli_li("ANOVA: F({aov_summary[[1]]$Df[1]},{aov_summary[[1]]$Df[2]})={round(f_stat,3)}, p={format(p_val, digits=4)}{sig_str}")

              all_results[[paste(var, cycle_phase, "anova")]] <- data.frame(
                Variable = var,
                Cycle = cycle_phase,
                Test = "ANOVA",
                Comparison = paste(cycle_groups, collapse = " vs "),
                Statistic = f_stat,
                DF = paste(aov_summary[[1]]$Df[1], aov_summary[[1]]$Df[2]),
                p_value = p_val,
                p_adj = NA_real_,
                Significant = p_val < 0.05,
                Significant_adj = NA,
                stringsAsFactors = FALSE
              )

              # ---- Tukey HSD post-hoc ----
              if (p_val < 0.05) {
                tukey_result <- tryCatch({
                  stats::TukeyHSD(aov_result)
                }, error = function(e) NULL)

                if (!is.null(tukey_result)) {
                  tukey_df <- as.data.frame(tukey_result[[1]])
                  tukey_df$Comparison <- rownames(tukey_df)
                  rownames(tukey_df) <- NULL
                  names(tukey_df)[names(tukey_df) == "p adj"] <- "p_adj"

                  cli::cli_text("Tukey HSD Post-hoc:")

                  for (j in 1:nrow(tukey_df)) {
                    stars <- get_stars(tukey_df$p_adj[j])
                    sig_str <- if (tukey_df$p_adj[j] < 0.05) paste("", stars) else ""
                    cli::cli_li("{tukey_df$Comparison[j]}: diff={round(tukey_df$diff[j],3)}, p_adj={format(tukey_df$p_adj[j], digits=4)}{sig_str}")

                    all_results[[paste(var, cycle_phase, "tukey", j)]] <- data.frame(
                      Variable = var,
                      Cycle = cycle_phase,
                      Test = "Tukey HSD",
                      Comparison = tukey_df$Comparison[j],
                      Statistic = tukey_df$diff[j],
                      DF = NA_real_,
                      p_value = NA_real_,
                      p_adj = tukey_df$p_adj[j],
                      Significant = NA,
                      Significant_adj = tukey_df$p_adj[j] < 0.05,
                      stringsAsFactors = FALSE
                    )
                  }
                }
              }
            }
          }

          # ---- Paired tests for equal-sized group pairs ----
          for (pair in paired_groups) {
            if (all(pair %in% cycle_groups)) {

              pair_data <- cycle_data[cycle_data$Group %in% pair, ]

              # Aggregate to mouse level
              mouse_data <- do.call(rbind, lapply(
                split(pair_data, pair_data$Mouse_ID),
                function(md) {
                  data.frame(
                    Mouse_ID = unique(md$Mouse_ID),
                    Group = unique(md$Group),
                    Value = mean(md[[var]], na.rm = TRUE),
                    stringsAsFactors = FALSE
                  )
                }
              ))

              mice_g1 <- sort(mouse_data$Mouse_ID[mouse_data$Group == pair[1]])
              mice_g2 <- sort(mouse_data$Mouse_ID[mouse_data$Group == pair[2]])

              if (length(mice_g1) == length(mice_g2) && length(mice_g1) > 1) {
                mouse_data$Pair_ID <- NA
                for (j in seq_along(mice_g1)) {
                  mouse_data$Pair_ID[mouse_data$Mouse_ID == mice_g1[j]] <- j
                  mouse_data$Pair_ID[mouse_data$Mouse_ID == mice_g2[j]] <- j
                }

                wide_data <- reshape(
                  mouse_data[, c("Pair_ID", "Group", "Value")],
                  idvar = "Pair_ID",
                  timevar = "Group",
                  direction = "wide"
                )

                colnames(wide_data) <- gsub("Value\\.", "", colnames(wide_data))

                pt <- tryCatch({
                  stats::t.test(wide_data[[pair[1]]], wide_data[[pair[2]]], paired = TRUE)
                }, error = function(e) NULL)

                if (!is.null(pt)) {
                  n_comparisons <- choose(n_groups, 2)
                  p_adj <- min(pt$p.value * n_comparisons, 1)
                  stars <- get_stars(p_adj)

                  cli::cli_li("Paired {pair[1]}-{pair[2]}: t={round(pt$statistic,3)}, p={format(pt$p.value, digits=4)}, p_adj={format(p_adj, digits=4)}{stars}")

                  paired_results[[paste(var, cycle_phase, pair[1], pair[2])]] <- data.frame(
                    Variable = var,
                    Cycle = cycle_phase,
                    Test = "Paired t-test",
                    Comparison = paste(pair[1], "vs", pair[2]),
                    Statistic = pt$statistic,
                    DF = pt$parameter,
                    p_value = pt$p.value,
                    p_adj = p_adj,
                    Significant = pt$p.value < 0.05,
                    Significant_adj = p_adj < 0.05,
                    stringsAsFactors = FALSE
                  )
                }
              }
            }
          }
        }

      }, error = function(e) {
        cli::cli_alert_danger("Test error in {var} {cycle_phase}: {e$message}")
      })
    }

    # =======================================================================
    # Overall summary (combined Light + Dark)
    # =======================================================================

    cli::cli_h3("\U0001F4CA OVERALL (Light + Dark Combined)")

    overall_stats <- do.call(rbind, lapply(groups, function(g) {
      g_data <- valid_data[valid_data$Group == g, ]
      vals <- g_data[[var]]
      vals <- vals[!is.na(vals)]

      if (length(vals) > 0) {
        data.frame(
          Group = g,
          N = length(vals),
          Mean = mean(vals),
          SD = stats::sd(vals),
          SEM = stats::sd(vals) / sqrt(length(vals)),
          stringsAsFactors = FALSE
        )
      }
    }))

    for (j in 1:nrow(overall_stats)) {
      cli::cli_li("{overall_stats$Group[j]}: {round(overall_stats$Mean[j],3)} \U00B1 {round(overall_stats$SEM[j],3)} (n={overall_stats$N[j]})")
    }
  }

  # =========================================================================
  # Combine results
  # =========================================================================

  # Detailed results
  if (length(all_results) > 0) {
    detailed_df <- do.call(rbind, all_results)
    rownames(detailed_df) <- NULL
  } else {
    detailed_df <- data.frame()
  }

  # Paired comparisons
  if (length(paired_results) > 0) {
    paired_df <- do.call(rbind, paired_results)
    rownames(paired_df) <- NULL
  } else {
    paired_df <- data.frame()
  }

  # =========================================================================
  # Calculate group means
  # =========================================================================

  cli::cli_h2("Calculating Group Means")

  # Cycle-specific means
  group_means <- do.call(rbind, lapply(
    split(binned_data, list(binned_data$Group, binned_data$Cycle)),
    function(chunk) {
      if (nrow(chunk) == 0) return(NULL)

      row <- data.frame(
        Group = unique(chunk$Group),
        Cycle = unique(chunk$Cycle),
        N = nrow(chunk),
        stringsAsFactors = FALSE
      )

      for (var in metabolic_vars) {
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
  rownames(group_means) <- NULL

  # Overall means
  overall_means <- do.call(rbind, lapply(
    split(binned_data, binned_data$Group),
    function(chunk) {
      if (nrow(chunk) == 0) return(NULL)

      row <- data.frame(
        Group = unique(chunk$Group),
        Cycle = "Overall",
        N = nrow(chunk),
        stringsAsFactors = FALSE
      )

      for (var in metabolic_vars) {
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
  rownames(overall_means) <- NULL

  # =========================================================================
  # Print significant results summary
  # =========================================================================

  if (nrow(paired_df) > 0) {
    sig_results <- paired_df[paired_df$Significant_adj == TRUE, ]

    cli::cli_h1("Significant Results Summary")
    cli::cli_rule()

    if (nrow(sig_results) > 0) {
      cli::cli_alert_success("{nrow(sig_results)} significant paired comparison(s) found (p_adj < 0.05):")

      for (i in 1:nrow(sig_results)) {
        stars <- get_stars(sig_results$p_adj[i])
        cli::cli_li("{sig_results$Variable[i]} | {sig_results$Cycle[i]} | {sig_results$Comparison[i]} | p_adj={format(sig_results$p_adj[i], digits=4)} {stars}")
      }
    } else {
      cli::cli_alert_info("No significant paired comparisons found (all p_adj >= 0.05)")
    }

    cli::cli_rule()
  }

  cli::cli_alert_success("Statistical analysis complete")

  # =========================================================================
  # Return results
  # =========================================================================

  return(list(
    detailed = detailed_df,
    paired_comparisons = paired_df,
    group_means = group_means,
    overall_means = overall_means
  ))
}

# ============================================================================
# Effect Size Calculations
# ============================================================================

#' Calculate Cohen's d effect size
#'
#' Computes Cohen's d effect size for paired or unpaired comparisons.
#'
#' @param x Numeric vector (group 1)
#' @param y Numeric vector (group 2)
#' @param paired Logical; if TRUE, calculate paired Cohen's d
#'
#' @return Numeric Cohen's d value
#' @export
cohens_d <- function(x, y, paired = FALSE) {

  x <- x[!is.na(x)]
  y <- y[!is.na(y)]

  if (length(x) < 2 || length(y) < 2) {
    return(NA_real_)
  }

  if (paired) {
    if (length(x) != length(y)) {
      warning("Paired Cohen's d requires equal length vectors")
      return(NA_real_)
    }
    diff <- x - y
    d <- mean(diff) / stats::sd(diff)
  } else {
    n1 <- length(x)
    n2 <- length(y)
    s1 <- stats::sd(x)
    s2 <- stats::sd(y)

    # Pooled standard deviation
    s_pooled <- sqrt(((n1 - 1) * s1^2 + (n2 - 1) * s2^2) / (n1 + n2 - 2))
    d <- (mean(x) - mean(y)) / s_pooled
  }

  return(d)
}

#' Calculate all pairwise effect sizes
#'
#' Computes Cohen's d for all group pairs in the data.
#'
#' @param binned_data Binned CLAMS data
#' @param variable Metabolic variable name
#'
#' @return Data frame of effect sizes
#' @export
calculate_effect_sizes <- function(binned_data, variable) {

  if (!variable %in% names(binned_data)) {
    stop(sprintf("Variable '%s' not found", variable))
  }

  groups <- sort(unique(binned_data$Group))

  if (length(groups) < 2) {
    stop("Need at least 2 groups")
  }

  results <- data.frame(
    Variable = character(),
    Group1 = character(),
    Group2 = character(),
    Cycle = character(),
    Cohens_d = numeric(),
    stringsAsFactors = FALSE
  )

  for (cycle_phase in c("Light", "Dark", "Overall")) {

    if (cycle_phase == "Overall") {
      cycle_data <- binned_data
    } else {
      cycle_data <- binned_data[binned_data$Cycle == cycle_phase, ]
    }

    for (i in 1:(length(groups) - 1)) {
      for (j in (i + 1):length(groups)) {
        g1 <- groups[i]
        g2 <- groups[j]

        x <- cycle_data[[variable]][cycle_data$Group == g1]
        y <- cycle_data[[variable]][cycle_data$Group == g2]

        d <- cohens_d(x, y, paired = FALSE)

        results <- rbind(results, data.frame(
          Variable = variable,
          Group1 = g1,
          Group2 = g2,
          Cycle = cycle_phase,
          Cohens_d = d,
          stringsAsFactors = FALSE
        ))
      }
    }
  }

  return(results)
}

# ============================================================================
# Summary Statistics Functions
# ============================================================================

#' Get descriptive statistics table
#'
#' Creates a formatted table of descriptive statistics.
#'
#' @param binned_data Binned CLAMS data
#' @param variables Character vector of variable names
#' @param group_vars Character vector of grouping variables
#'
#' @return Data frame of descriptive statistics
#' @export
get_descriptive_stats <- function(binned_data,
                                  variables = NULL,
                                  group_vars = c("Group", "Cycle")) {

  if (is.null(variables)) {
    variables <- detect_metabolic_vars(binned_data)
  }

  if (length(variables) == 0) {
    stop("No variables specified or detected")
  }

  # Ensure grouping variables exist
  for (gv in group_vars) {
    if (!gv %in% names(binned_data)) {
      stop(sprintf("Grouping variable '%s' not found", gv))
    }
  }

  results <- data.frame()

  for (var in variables) {
    if (!var %in% names(binned_data)) next

    stats <- do.call(rbind, lapply(
      split(binned_data, binned_data[group_vars]),
      function(chunk) {
        if (nrow(chunk) == 0) return(NULL)

        vals <- chunk[[var]]
        vals <- vals[!is.na(vals)]

        if (length(vals) == 0) return(NULL)

        row <- data.frame(
          Variable = var,
          stringsAsFactors = FALSE
        )

        for (gv in group_vars) {
          row[[gv]] <- unique(chunk[[gv]])
        }

        row$N <- length(vals)
        row$Mean <- mean(vals)
        row$SD <- stats::sd(vals)
        row$SEM <- stats::sd(vals) / sqrt(length(vals))
        row$Median <- stats::median(vals)
        row$Min <- min(vals)
        row$Max <- max(vals)
        row$IQR <- stats::IQR(vals)

        return(row)
      }
    ))

    results <- rbind(results, stats)
  }

  rownames(results) <- NULL
  return(results)
}
