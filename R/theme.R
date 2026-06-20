#' A clean ggplot2 theme for tseqviz plots
#'
#' @param base_size Base font size.
#' @param base_family Base font family.
#' @param grid Whether to keep light major grid lines (`TRUE`) or drop them.
#' @return A ggplot2 theme object.
#' @export
#' @examples
#' library(ggplot2)
#' ggplot(mtcars, aes(wt, mpg)) + geom_point() + theme_ts()
theme_ts <- function(base_size = 12, base_family = "", grid = TRUE) {
  th <- ggplot2::theme_bw(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      panel.border     = ggplot2::element_rect(colour = "grey30", fill = NA, linewidth = 0.4),
      panel.grid.minor = ggplot2::element_blank(),
      strip.background = ggplot2::element_rect(fill = "grey92", colour = NA),
      strip.text       = ggplot2::element_text(face = "bold", size = ggplot2::rel(0.9)),
      plot.title       = ggplot2::element_text(face = "bold"),
      plot.subtitle    = ggplot2::element_text(colour = "grey30"),
      legend.key       = ggplot2::element_blank(),
      axis.ticks       = ggplot2::element_line(colour = "grey50", linewidth = 0.3)
    )
  if (!grid) th <- th + ggplot2::theme(panel.grid.major = ggplot2::element_blank())
  th
}

#' Default discrete colour palette used by tseqviz
#'
#' A colour-blind-friendly palette (Okabe-Ito) recycled as needed.
#'
#' @param n Number of colours required.
#' @return A character vector of hex colours of length `n`.
#' @export
ts_palette <- function(n = 8) {
  pal <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7",
           "#E69F00", "#56B4E9", "#F0E442", "#999999")
  if (n <= length(pal)) return(pal[seq_len(n)])
  grDevices::colorRampPalette(pal)(n)
}

ts_scale_colour <- function(n) ggplot2::scale_colour_manual(values = ts_palette(n))
ts_scale_fill   <- function(n) ggplot2::scale_fill_manual(values = ts_palette(n))
