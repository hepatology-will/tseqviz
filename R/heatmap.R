#' Expression heatmap ordered by the time course
#'
#' A pure-ggplot2 heatmap of genes x samples. Columns are ordered by
#' group then time by default (so the time course reads left to right within
#' each condition); rows can be hierarchically clustered. An optional colour
#' strip on the left annotates each gene's cluster.
#'
#' @param obj A [ts_data] object.
#' @param genes Genes to display (ids or symbols). Defaults to the object's
#'   significant genes, or to all clustered genes, or to the 50 most variable.
#' @param scale Row scaling: `"row"` (z-score per gene, the default) or
#'   `"none"`.
#' @param cluster_rows Order rows by hierarchical clustering of the (scaled)
#'   expression.
#' @param order_cols Column ordering: `"group_time"` (default), `"time_group"`
#'   or `"none"` (keep matrix order).
#' @param show_gene_names Show gene labels on the y axis (auto-hidden above
#'   `max_gene_labels`).
#' @param max_gene_labels Hide gene labels when there are more rows than this.
#' @param annotate_cluster Draw a left-hand strip coloured by gene cluster
#'   (requires cluster assignments).
#' @param limits Optional symmetric colour limits, e.g. `c(-2, 2)`.
#' @return A ggplot (or patchwork) object.
#' @export
#' @examples
#' \donttest{
#' data(example_ts)
#' plot_expr_heatmap(example_ts, annotate_cluster = TRUE)
#' }
plot_expr_heatmap <- function(obj, genes = NULL,
                             scale = c("row", "none"),
                             cluster_rows = TRUE,
                             order_cols = c("group_time", "time_group", "none"),
                             show_gene_names = NULL,
                             max_gene_labels = 60,
                             annotate_cluster = FALSE,
                             limits = NULL) {
  stopifnot(is_ts_data(obj))
  scale      <- match.arg(scale)
  order_cols <- match.arg(order_cols)

  ## choose genes
  if (is.null(genes)) {
    ids <- obj$sig_genes %||% names(obj$clusters)
    if (is.null(ids)) {
      v   <- apply(obj$expr, 1L, stats::var)
      ids <- names(sort(v, decreasing = TRUE))[seq_len(min(50, nrow(obj$expr)))]
    }
  } else {
    ids <- unname(resolve_genes(obj, genes))
  }
  ids <- intersect(ids, rownames(obj$expr))
  stop_if(length(ids) == 0, "No genes to plot.")

  m <- obj$expr[ids, , drop = FALSE]
  if (scale == "row") m <- row_zscore(m)

  ## row order
  if (cluster_rows && nrow(m) > 2) {
    hc  <- stats::hclust(stats::dist(m))
    ids <- ids[hc$order]; m <- m[hc$order, , drop = FALSE]
  }

  ## column order from metadata
  meta <- obj$meta[match(colnames(m), obj$meta$sample), ]
  col_order <- switch(order_cols,
    group_time = order(meta$group, meta$time_num),
    time_group = order(meta$time_num, meta$group),
    none       = seq_len(ncol(m)))
  m    <- m[, col_order, drop = FALSE]
  meta <- meta[col_order, ]

  ## long format
  labs <- gene_labels(obj, ids)
  long <- data.frame(
    gene   = factor(rep(labs, times = ncol(m)), levels = rev(labs)),
    sample = factor(rep(colnames(m), each = nrow(m)), levels = colnames(m)),
    value  = as.vector(m), stringsAsFactors = FALSE)

  fill_lab <- if (scale == "row") "z-score" else obj$expr_unit
  rng <- limits %||% c(-1, 1) * max(abs(long$value), na.rm = TRUE)

  show_names <- show_gene_names %||% (length(ids) <= max_gene_labels)

  hm <- ggplot2::ggplot(long, ggplot2::aes(.data$sample, .data$gene, fill = .data$value)) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                                  midpoint = 0, limits = rng, oob = scales::squish,
                                  name = fill_lab) +
    ggplot2::scale_x_discrete(labels = as.character(meta$time_label)) +
    ggplot2::labs(x = NULL, y = NULL) +
    theme_ts(grid = FALSE) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1, size = 7),
      panel.border = ggplot2::element_blank(),
      axis.ticks   = ggplot2::element_blank())
  if (!show_names) hm <- hm + ggplot2::theme(axis.text.y = ggplot2::element_blank())

  ## top strip annotating group via facet-free coloured bar
  grp_strip <- ggplot2::ggplot(
      data.frame(sample = factor(colnames(m), levels = colnames(m)),
                 group = meta$group, y = 1),
      ggplot2::aes(.data$sample, y, fill = .data$group)) +
    ggplot2::geom_tile() +
    ts_scale_fill(nlevels(meta$group)) +
    ggplot2::labs(x = NULL, y = NULL, fill = "Group") +
    ggplot2::theme_void() +
    ggplot2::theme(legend.position = "top")

  ## optional left cluster strip
  if (annotate_cluster && !is.null(obj$clusters)) {
    cvec <- obj$clusters[ids]
    cl_strip <- ggplot2::ggplot(
        data.frame(gene = factor(labs, levels = rev(labs)),
                   x = 1, cluster = factor(unname(cvec))),
        ggplot2::aes(x, .data$gene, fill = .data$cluster)) +
      ggplot2::geom_tile() +
      ts_scale_fill(length(unique(stats::na.omit(cvec)))) +
      ggplot2::labs(x = NULL, y = NULL, fill = "Cluster") +
      ggplot2::theme_void() + ggplot2::theme(legend.position = "left")
    body <- patchwork::wrap_plots(cl_strip, hm, nrow = 1, widths = c(1, 24),
                                  guides = "collect")
    out  <- patchwork::wrap_plots(grp_strip, body, ncol = 1, heights = c(1, 24))
  } else {
    out <- patchwork::wrap_plots(grp_strip, hm, ncol = 1, heights = c(1, 24))
  }
  out
}
