#' Plot expression trajectories of selected genes over time
#'
#' Draws the time-course of one or more genes, with replicates summarised to a
#' mean and an error band per condition. Genes are faceted; conditions are
#' coloured.
#'
#' @param obj A [ts_data] object.
#' @param genes Character vector of gene ids or symbols to plot.
#' @param summary How to summarise replicates: `"mean_se"` (mean +/- standard
#'   error, the default), `"mean_ci"` (95% confidence interval) or `"none"`
#'   (draw a line through every replicate).
#' @param show_points Overlay the individual replicate points.
#' @param band How to draw the error band: `"ribbon"` or `"errorbar"`.
#' @param facet_scales Passed to [ggplot2::facet_wrap()] (`"free_y"` by default
#'   so genes with different ranges are each readable).
#' @param ncol Number of facet columns.
#' @param highlight Optional character vector of gene ids/symbols to draw in
#'   colour while every other requested gene is greyed (useful for emphasis).
#' @return A ggplot object.
#' @export
#' @examples
#' \donttest{
#' data(example_ts)
#' plot_gene_trajectory(example_ts, head(example_ts$annotation$symbol, 3))
#' }
plot_gene_trajectory <- function(obj, genes,
                                summary = c("mean_se", "mean_ci", "none"),
                                show_points = TRUE,
                                band = c("ribbon", "errorbar"),
                                facet_scales = "free_y",
                                ncol = NULL,
                                highlight = NULL) {
  stopifnot(is_ts_data(obj))
  summary <- match.arg(summary)
  band    <- match.arg(band)

  ids  <- resolve_genes(obj, genes)
  stop_if(length(ids) == 0, "None of the requested genes were found.")
  long <- .long_expr(obj, unname(ids))
  long$gene <- factor(long$gene, levels = unique(names(ids)))

  ng  <- nlevels(long$group)
  ylab <- obj$expr_unit

  p <- ggplot2::ggplot()

  if (summary == "none") {
    long$grp_rep <- interaction(long$group, long$replicate, drop = TRUE)
    p <- p + ggplot2::geom_line(
      data = long,
      ggplot2::aes(.data$time_num, .data$value,
                   colour = .data$group, group = .data$grp_rep),
      alpha = 0.8)
  } else {
    s <- .summarise_traj(long, summary)
    s$gene <- factor(s$gene, levels = levels(long$gene))
    if (band == "ribbon") {
      p <- p + ggplot2::geom_ribbon(
        data = s,
        ggplot2::aes(.data$time_num, ymin = .data$lo, ymax = .data$hi,
                     fill = .data$group, group = .data$group),
        alpha = 0.18, colour = NA)
    } else {
      p <- p + ggplot2::geom_errorbar(
        data = s,
        ggplot2::aes(.data$time_num, ymin = .data$lo, ymax = .data$hi,
                     colour = .data$group),
        width = 0, linewidth = 0.4)
    }
    p <- p + ggplot2::geom_line(
      data = s,
      ggplot2::aes(.data$time_num, .data$mean_val, colour = .data$group),
      linewidth = 0.8)
    if (show_points)
      p <- p + ggplot2::geom_point(
        data = long,
        ggplot2::aes(.data$time_num, .data$value, colour = .data$group),
        size = 1.2, alpha = 0.5)
  }

  p <- p +
    ggplot2::facet_wrap(~ gene, scales = facet_scales, ncol = ncol) +
    ggplot2::scale_x_continuous(breaks = sort(unique(long$time_num)),
                                labels = levels(long$time_label)) +
    ts_scale_colour(ng) + ts_scale_fill(ng) +
    ggplot2::labs(x = "Time", y = ylab, colour = "Group", fill = "Group") +
    theme_ts()

  ## optional emphasis: grey everything, recolour highlighted genes
  if (!is.null(highlight)) {
    hl <- names(resolve_genes(obj, highlight, warn = FALSE))
    p <- p + ggplot2::theme(strip.text = ggplot2::element_text(
      colour = ifelse(levels(long$gene) %in% hl, "#D55E00", "grey40")))
  }
  p
}
