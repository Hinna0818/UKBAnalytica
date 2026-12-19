#' Plot Forest Plot for Subgroup Analysis
#'
#' @description
#' Create a forest plot to visualize subgroup analysis results with effect estimates
#' and confidence intervals.
#'
#' @param results A data.frame from \code{run_subgroup_analysis()} or \code{run_multi_subgroup()}.
#' @param estimate_col Character string specifying the column name for effect estimates.
#'   Default "estimate".
#' @param lower_col Character string specifying the column for lower CI. Default "lower95".
#' @param upper_col Character string specifying the column for upper CI. Default "upper95".
#' @param label_col Character string specifying the column for subgroup labels. Default "subgroup".
#' @param pvalue_col Character string specifying the column for p-values. Default "pvalue".
#' @param p_interaction_col Character string for interaction p-value column. Default "p_interaction".
#' @param null_value Numeric value for the null effect line. Default 1 (for HR/OR).
#' @param log_scale Logical; whether to use log scale for x-axis. Default TRUE.
#' @param colors Character vector of colors. Default NULL uses ggplot2 defaults.
#' @param title Character string for plot title. Default "Subgroup Analysis".
#' @param xlab Character string for x-axis label. Default "Hazard Ratio (95\\% CI)".
#' @param show_n Logical; whether to show sample size. Default TRUE.
#' @param show_events Logical; whether to show event count. Default TRUE.
#'
#' @return A ggplot2 object.
#'
#' @export
plot_forest <- function(results,
                         estimate_col = "estimate",
                         lower_col = "lower95",
                         upper_col = "upper95",
                         label_col = "subgroup",
                         pvalue_col = "pvalue",
                         p_interaction_col = "p_interaction",
                         null_value = 1,
                         log_scale = TRUE,
                         colors = NULL,
                         title = "Subgroup Analysis",
                         xlab = "Hazard Ratio (95% CI)",
                         show_n = TRUE,
                         show_events = TRUE) {

  # Validate inputs
  if (!is.data.frame(results)) {
    stop("'results' must be a data.frame.")
  }

  required_cols <- c(estimate_col, lower_col, upper_col, label_col)
  missing_cols <- setdiff(required_cols, names(results))
  if (length(missing_cols) > 0) {
    stop(sprintf("Required columns not found: %s", paste(missing_cols, collapse = ", ")))
  }

  # Prepare data for plotting
  plot_data <- data.frame(
    subgroup = results[[label_col]],
    estimate = results[[estimate_col]],
    lower95 = results[[lower_col]],
    upper95 = results[[upper_col]],
    stringsAsFactors = FALSE
  )

  # Add optional columns
  if ("n" %in% names(results)) {
    plot_data$n_total <- results$n
  } else {
    plot_data$n_total <- NA
  }

  if ("n_event" %in% names(results)) {
    plot_data$n_event <- results$n_event
  } else {
    plot_data$n_event <- NA
  }

  if (pvalue_col %in% names(results)) {
    plot_data$pvalue <- results[[pvalue_col]]
  }

  if (p_interaction_col %in% names(results)) {
    plot_data$p_interaction <- results[[p_interaction_col]]
  }

  # Create CI label
  plot_data$ci_label <- sprintf("%.2f (%.2f-%.2f)",
                                 plot_data$estimate,
                                 plot_data$lower95,
                                 plot_data$upper95)

  # Reverse order for plotting (top to bottom)
  plot_data$subgroup <- factor(plot_data$subgroup,
                                levels = rev(unique(plot_data$subgroup)))

  # Remove rows with NA estimates
  plot_data <- plot_data[!is.na(plot_data$estimate), ]

  # Create forest plot using optimized theme
  p <- ggplot(plot_data, aes(x = .data$estimate, y = .data$subgroup)) +
    geom_point(size = 3, shape = 18) +
    geom_errorbarh(aes(xmin = .data$lower95, xmax = .data$upper95),
                   height = 0.2, linewidth = 0.5) +
    geom_vline(xintercept = null_value, linetype = "dashed", color = "gray50") +
    labs(title = title, x = xlab, y = NULL) +
    .ukb_base_theme(base_size = 12) +
    theme(axis.text.y = element_text(hjust = 0))

  # Log scale with optimized breaks
  if (log_scale && null_value > 0) {
    x_range <- range(c(plot_data$lower95, plot_data$upper95), na.rm = TRUE)
    breaks <- .ukb_log_breaks(x_range, null_value)
    p <- p + scale_x_log10(breaks = breaks)
  }

  # Add custom colors if provided
  if (!is.null(colors)) {
    p <- p + scale_color_manual(values = colors)
  }

  return(p)
}


#' Plot Kaplan-Meier Survival Curve
#'
#' @description
#' Create a Kaplan-Meier survival curve with optional risk table and log-rank p-value.
#'
#' @param data A data.frame or data.table containing survival data.
#' @param time_col Character string specifying the time column name.
#' @param status_col Character string specifying the event status column name.
#' @param group_col Character string specifying the grouping variable. Default NULL for overall curve.
#' @param conf_int Logical; whether to show confidence intervals. Default TRUE.
#' @param risk_table Logical; whether to show number at risk table. Default TRUE.
#' @param censor_marks Logical; whether to show censoring marks. Default TRUE.
#' @param palette Character string specifying color palette. Default "jco".
#'   Options: "jco", "nejm", "lancet", "npg", or custom color vector.
#' @param title Character string for plot title. Default NULL.
#' @param xlab Character string for x-axis label. Default "Time (years)".
#' @param ylab Character string for y-axis label. Default "Survival Probability".
#' @param legend_title Character string for legend title. Default "Group".
#' @param median_line Logical; whether to show median survival line. Default TRUE.
#' @param pvalue Logical; whether to show log-rank p-value. Default TRUE.
#' @param xlim Numeric vector of length 2 for x-axis limits. Default NULL.
#' @param break_time Numeric value for x-axis tick interval. Default NULL.
#'
#' @return A ggplot2 object (or a list with plot and risk table if risk_table = TRUE).
#'
#' @export
plot_km_curve <- function(data,
                           time_col,
                           status_col,
                           group_col = NULL,
                           conf_int = TRUE,
                           risk_table = TRUE,
                           censor_marks = TRUE,
                           palette = "jco",
                           title = NULL,
                           xlab = "Time (years)",
                           ylab = "Survival Probability",
                           legend_title = "Group",
                           median_line = TRUE,
                           pvalue = TRUE,
                           xlim = NULL,
                           break_time = NULL) {
  # Validate inputs
  if (!is.data.frame(data)) {
    stop("'data' must be a data.frame or data.table.")
  }

  if (!time_col %in% names(data) || !status_col %in% names(data)) {
    stop("time_col and status_col must exist in data.")
  }

  if (!is.null(group_col) && !group_col %in% names(data)) {
    stop(sprintf("group_col '%s' not found in data.", group_col))
  }

  # Build survival formula
  if (is.null(group_col)) {
    formula_obj <- as.formula(paste0("Surv(", time_col, ", ", status_col, ") ~ 1"))
  } else {
    formula_obj <- as.formula(paste0("Surv(", time_col, ", ", status_col, ") ~ ", group_col))
  }

  # Fit survival model
  fit <- survfit(formula_obj, data = data)

  # Extract survival data
  surv_data <- .extract_surv_data(fit, group_col)

  # Get colors using optimized palette function
  n_groups <- length(unique(surv_data$strata))
  colors <- if (is.character(palette) && length(palette) == 1) {
    .ukb_color_palette(palette, n_groups)
  } else {
    palette[1:n_groups]
  }

  # Calculate log-rank p-value
  p_val <- NA
  if (pvalue && !is.null(group_col)) {
    logrank <- survdiff(formula_obj, data = data)
    p_val <- 1 - pchisq(logrank$chisq, df = length(logrank$n) - 1)
  }

  # Create main plot using optimized theme
  p <- ggplot(surv_data, aes(x = .data$time, y = .data$surv, color = .data$strata)) +
    geom_step(linewidth = 1) +
    scale_color_manual(values = colors, name = legend_title) +
    labs(title = title, x = xlab, y = ylab) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
    .ukb_base_theme(base_size = 12)

  # Add confidence interval
  if (conf_int) {
    p <- p + geom_ribbon(aes(ymin = .data$lower, ymax = .data$upper, fill = .data$strata),
                         alpha = 0.2, color = NA) +
      scale_fill_manual(values = colors, guide = "none")
  }

  # Add censoring marks
  if (censor_marks) {
    censor_data <- surv_data[surv_data$n.event == 0, ]
    if (nrow(censor_data) > 0) {
      p <- p + geom_point(data = censor_data, aes(x = .data$time, y = .data$surv),
                          shape = 3, size = 2)
    }
  }

  # Add median survival line
  if (median_line) {
    p <- p + geom_hline(yintercept = 0.5, linetype = "dashed", color = "gray50")
  }

  # Set x-axis limits and breaks
  if (!is.null(xlim)) {
    p <- p + coord_cartesian(xlim = xlim)
  }
  if (!is.null(break_time)) {
    max_time <- max(surv_data$time, na.rm = TRUE)
    p <- p + scale_x_continuous(breaks = seq(0, max_time, by = break_time))
  }

  # Add p-value annotation
  if (pvalue && !is.na(p_val)) {
    p_label <- .ukb_format_pvalue(p_val)
    p <- p + annotate("text", x = max(surv_data$time) * 0.8, y = 0.9,
                      label = paste("Log-rank", p_label),
                      hjust = 1, size = 4)
  }

  # Create risk table if requested
  if (risk_table) {
    max_time <- max(surv_data$time, na.rm = TRUE)
    time_points <- if (!is.null(break_time)) {
      seq(0, max_time, by = break_time)
    } else {
      seq(0, max_time, length.out = 6)
    }

    risk_data <- .create_risk_table_data(surv_data, time_points)

    risk_table_plot <- ggplot(risk_data, aes(x = .data$time, y = .data$strata, label = .data$n.risk)) +
      geom_text(size = 3) +
      scale_x_continuous(limits = c(0, max_time)) +
      labs(x = NULL, y = "Number at Risk") +
      theme_minimal(base_size = 10) +
      theme(
        panel.grid = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks = element_blank()
      )

    return(list(km_plot = p, risk_table = risk_table_plot))
  }

  return(p)
}

# Helper function to extract survival data
.extract_surv_data <- function(fit, group_col) {
  if (is.null(group_col) || length(fit$strata) == 0) {
    return(data.frame(
      time = fit$time,
      surv = fit$surv,
      upper = fit$upper,
      lower = fit$lower,
      n.risk = fit$n.risk,
      n.event = fit$n.event,
      strata = "Overall"
    ))
  }

  # Multiple strata
  strata_names <- names(fit$strata)
  surv_list <- lapply(seq_along(fit$strata), function(i) {
    idx_start <- if (i == 1) 1 else sum(fit$strata[1:(i-1)]) + 1
    idx_end <- sum(fit$strata[1:i])
    data.frame(
      time = fit$time[idx_start:idx_end],
      surv = fit$surv[idx_start:idx_end],
      upper = fit$upper[idx_start:idx_end],
      lower = fit$lower[idx_start:idx_end],
      n.risk = fit$n.risk[idx_start:idx_end],
      n.event = fit$n.event[idx_start:idx_end],
      strata = strata_names[i]
    )
  })
  surv_data <- do.call(rbind, surv_list)
  surv_data$strata <- gsub("^[^=]+=", "", surv_data$strata)
  surv_data
}

# Helper function to create risk table data
.create_risk_table_data <- function(surv_data, time_points) {
  risk_data <- expand.grid(
    time = time_points,
    strata = unique(surv_data$strata),
    stringsAsFactors = FALSE
  )

  risk_data$n.risk <- sapply(1:nrow(risk_data), function(i) {
    t <- risk_data$time[i]
    s <- risk_data$strata[i]
    subset_data <- surv_data[surv_data$strata == s & surv_data$time >= t, ]
    if (nrow(subset_data) > 0) {
      max(subset_data$n.risk)
    } else {
      0
    }
  })

  risk_data
}
