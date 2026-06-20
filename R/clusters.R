#' Plot standardized expression trends per gene cluster
#'
#' For each cluster, expression is z-scored per gene (across all samples) and
#' averaged within each condition x time point, giving the characteristic
#' temporal "shape" of the cluster. This mirrors the cluster trend panels
#' produced by maSigPro's `see.genes()` but as a tidy ggplot.
#'
#' @param obj A [ts_data] object that carries cluster assignments (see
#'   [ts_data()]).
#' @param clusters Optional subset of clusters to show (defaults to all).
#' @param scale Whether to z-score each gene before averaging (`TRUE`,
#'   recommended) or use raw expression units.
#' @param summary Error band: `"mean_ci"` (default) or `"mean_se"`.
#' @param show_genes Draw a faint line per individual gene behind the cluster
#'   mean.
#' @param ncol Number of facet columns.
#' @return A ggplot object.
#' @export
#' @examples
#' \donttest{
#' data(example_ts)
#' plot_cluster_trends(example_ts)
#' }
plot_cluster_trends <- function(obj, clusters = NULL, scale = TRUE,
                               summary = c("mean_ci", "mean_se"),
                               show_genes = FALSE, ncol = NULL) {
  stopifnot(is_ts_data(obj))
  stop_if(is.null(obj$clusters),
          "This ts_data object has no cluster assignments; supply `clusters=` to ts_data().")
  summary <- match.arg(summary)

  cl <- obj$clusters
  if (!is.null(clusters)) cl <- cl[cl %in% clusters]
  stop_if(length(cl) == 0, "No genes in the requested cluster(s).")

  ids <- names(cl)
  m   <- obj$expr[ids, , drop = FALSE]
  if (scale) m <- row_zscore(m)

  ## long format with cluster + sample metadata
  long <- data.frame(
    gene_id = rep(ids, times = ncol(m)),
    cluster = rep(unname(cl), times = ncol(m)),
    sample  = rep(colnames(m), each = nrow(m)),
    value   = as.vector(m),
    stringsAsFactors = FALSE
  )
  long <- merge(long, obj$meta, by = "sample", sort = FALSE)

  csize <- table(cl)
  long$cluster_lab <- factor(
    sprintf("cluster %s (n=%d)", long$cluster, csize[as.character(long$cluster)]),
    levels = sprintf("cluster %s (n=%d)", names(csize), as.integer(csize)))

  ## per gene x group x time means (for faint individual lines)
  gene_mean <- dplyr::summarise(
    dplyr::group_by(long, .data$cluster_lab, .data$gene_id, .data$group,
                    .data$time_num),
    value = mean(.data$value, na.rm = TRUE), .groups = "drop")
  gene_mean$grp_gene <- interaction(gene_mean$group, gene_mean$gene_id, drop = TRUE)

  ## cluster-level mean +/- band
  s <- dplyr::summarise(
    dplyr::group_by(long, .data$cluster_lab, .data$group, .data$time_num,
                    .data$time_label),
    mean_val = mean(.data$value, na.rm = TRUE),
    sd_val   = stats::sd(.data$value, na.rm = TRUE),
    n        = sum(!is.na(.data$value)), .groups = "drop")
  s$se <- s$sd_val / sqrt(s$n)
  mult <- if (summary == "mean_ci") stats::qt(0.975, pmax(s$n - 1, 1)) else 1
  s$lo <- s$mean_val - mult * s$se
  s$hi <- s$mean_val + mult * s$se

  ng <- nlevels(obj$meta$group)
  ylab <- if (scale) "Standardized expression (z-score)" else obj$expr_unit

  p <- ggplot2::ggplot()
  if (show_genes)
    p <- p + ggplot2::geom_line(
      data = gene_mean,
      ggplot2::aes(.data$time_num, .data$value,
                   group = .data$grp_gene, colour = .data$group),
      alpha = 0.06, linewidth = 0.3)

  p <- p +
    ggplot2::geom_ribbon(
      data = s,
      ggplot2::aes(.data$time_num, ymin = .data$lo, ymax = .data$hi,
                   fill = .data$group, group = .data$group),
      alpha = 0.2, colour = NA) +
    ggplot2::geom_line(
      data = s,
      ggplot2::aes(.data$time_num, .data$mean_val, colour = .data$group),
      linewidth = 0.9) +
    ggplot2::geom_point(
      data = s,
      ggplot2::aes(.data$time_num, .data$mean_val, colour = .data$group),
      size = 1.4) +
    ggplot2::facet_wrap(~ cluster_lab, ncol = ncol) +
    ggplot2::scale_x_continuous(breaks = sort(unique(s$time_num)),
                                labels = levels(obj$meta$time_label)) +
    ts_scale_colour(ng) + ts_scale_fill(ng) +
    ggplot2::labs(x = "Time", y = ylab, colour = "Group", fill = "Group") +
    theme_ts()
  p
}
