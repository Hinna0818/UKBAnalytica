#' Internal Plot Theme Utilities
#'
#' @description
#' Common theme and color palette functions for UKBAnalytica visualizations.
#'
#' @name plot_themes
#' @keywords internal
NULL

#' Base UKB theme for ggplot2
#'
#' @param base_size Base font size
#' @param base_family Font family
#' @param legend_position Legend position
#'
#' @return A ggplot2 theme object
#' @keywords internal
#' @noRd
.ukb_base_theme <- function(base_size = 12,
                             base_family = "sans",
                             legend_position = "bottom") {
  theme_minimal(base_size = base_size, base_family = base_family) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5),
      legend.position = legend_position,
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_blank()
    )
}

#' Classic theme for UKB plots
#'
#' @param base_size Base font size
#' @param base_family Font family
#'
#' @return A ggplot2 theme object
#' @keywords internal
#' @noRd
.ukb_classic_theme <- function(base_size = 7,
                                base_family = "sans") {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = "black"),
      axis.ticks = element_line(linewidth = 0.35, colour = "black"),
      legend.title = element_text(size = base_size * 0.95),
      legend.text = element_text(size = base_size * 0.85),
      panel.grid = element_blank()
    )
}

#' Get UKB color palette
#'
#' @param palette Palette name: "jco", "nejm", "lancet", "npg", "default"
#' @param n_groups Number of groups
#'
#' @return A character vector of colors
#' @keywords internal
#' @noRd
.ukb_color_palette <- function(palette = "jco", n_groups = NULL) {
  palettes <- list(
    jco = c("#0073C2", "#EFC000", "#868686", "#CD534C", "#7AA6DC",
            "#003C67", "#8F7700", "#3B3B3B"),
    nejm = c("#BC3C29", "#0072B5", "#E18727", "#20854E", "#7876B1",
             "#6F99AD", "#FFDC91", "#EE4C97"),
    lancet = c("#00468B", "#ED0000", "#42B540", "#0099B4", "#925E9F",
               "#FDAF91", "#AD002A", "#ADB6B6"),
    npg = c("#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F",
            "#8491B4", "#91D1C2", "#DC0000"),
    default = c("#2F6FA3", "#C74732", "#33B5A5", "#7B3294", "#E69F00", "#4D4D4D")
  )

  colors <- if (palette %in% names(palettes)) {
    palettes[[palette]]
  } else {
    palettes$default
  }

  if (!is.null(n_groups)) {
    colors <- rep(colors, length.out = n_groups)[1:n_groups]
  }

  colors
}

#' Standard gradient colors for UKB plots
#'
#' @param type Gradient type: "diverging", "sequential_blue", "sequential_red"
#'
#' @return A character vector of colors
#' @keywords internal
#' @noRd
.ukb_gradient_colors <- function(type = "diverging") {
  gradients <- list(
    diverging = c("#2F6FA3", "#F7F7F7", "#C74732"),
    sequential_blue = c("#DEEBF7", "#9ECAE1", "#4292C6", "#2171B5", "#084594"),
    sequential_red = c("#FEE5D9", "#FCAE91", "#FB6A4A", "#DE2D26", "#A50F15"),
    viridis = c("#440154", "#31688E", "#35B779", "#FDE724")
  )

  gradients[[type]] %||% gradients$diverging
}

#' Format p-values for display
#'
#' @param p P-value
#' @param digits Number of digits
#'
#' @return Formatted string
#' @keywords internal
#' @noRd
.ukb_format_pvalue <- function(p, digits = 3) {
  ifelse(p < 0.001, "p < 0.001",
         ifelse(p < 0.01, sprintf("p = %.3f", p),
                sprintf(paste0("p = %.", digits, "f"), p)))
}

#' Calculate reasonable axis breaks for log scale
#'
#' @param x_range Range of x values
#' @param null_value Null hypothesis value (usually 1 for HR/OR)
#'
#' @return Vector of breaks
#' @keywords internal
#' @noRd
.ukb_log_breaks <- function(x_range, null_value = 1) {
  all_breaks <- c(0.125, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, 8, 16)
  breaks <- all_breaks[all_breaks >= x_range[1] * 0.8 &
                       all_breaks <= x_range[2] * 1.2]

  if (length(breaks) < 3) {
    breaks <- c(0.5, 1, 2)
  }

  if (!(null_value %in% breaks)) {
    breaks <- sort(c(breaks, null_value))
  }

  breaks
}

#' Null coalescing operator
#'
#' @param x First value
#' @param y Default value
#'
#' @return x if not NULL, else y
#' @keywords internal
#' @noRd
`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}
