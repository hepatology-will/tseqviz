#' Sample PCA of a time-series experiment
#'
#' Principal component analysis on samples (optionally restricted to the most
#' variable genes), coloured by condition and shaped by time point.
#'
#' @param obj A [ts_data] object.
#' @param pcs Length-2 integer vector: which principal components to plot.
#' @param color_by,shape_by Metadata columns mapped to colour / shape. Defaults
#'   to group and time.
#' @param top_var Use only the `top_var` most variable genes (NULL = all).
#' @param label Label points with sample ids.
#' @return A ggplot object (carrying the `prcomp` result as
#'   `attr(p, "prcomp")`).
#' @export
#' @examples
#' \donttest{
#' data(example_ts)
#' plot_pca(example_ts)
#' }
plot_pca <- function(obj, pcs = c(1, 2), color_by = "group", shape_by = "time_label",
                    top_var = 2000, label = FALSE) {
  stopifnot(is_ts_data(obj))
  m <- obj$expr
  if (!is.null(top_var) && top_var < nrow(m)) {
    v <- apply(m, 1L, stats::var)
    m <- m[order(v, decreasing = TRUE)[seq_len(top_var)], , drop = FALSE]
  }
  pca <- stats::prcomp(t(m), scale. = FALSE)
  ve  <- (pca$sdev^2) / sum(pca$sdev^2) * 100

  df <- data.frame(sample = rownames(pca$x),
                   PCx = pca$x[, pcs[1]], PCy = pca$x[, pcs[2]],
                   stringsAsFactors = FALSE)
  df <- merge(df, obj$meta, by = "sample", sort = FALSE)

  p <- ggplot2::ggplot(df, ggplot2::aes(.data$PCx, .data$PCy)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey85") +
    ggplot2::geom_vline(xintercept = 0, colour = "grey85") +
    ggplot2::geom_point(ggplot2::aes(colour = .data[[color_by]],
                                     shape = .data[[shape_by]]), size = 3) +
    ts_scale_colour(length(unique(df[[color_by]]))) +
    ggplot2::labs(
      x = sprintf("PC%d (%.1f%%)", pcs[1], ve[pcs[1]]),
      y = sprintf("PC%d (%.1f%%)", pcs[2], ve[pcs[2]]),
      colour = color_by, shape = shape_by) +
    theme_ts()
  if (label)
    p <- p + ggplot2::geom_text(ggplot2::aes(label = .data$sample),
                                size = 2.6, vjust = -0.8, colour = "grey30")
  attr(p, "prcomp") <- pca
  p
}

#' Volcano plot from a differential-expression table
#'
#' Generic volcano plot that works with any DE result data frame (e.g. an edgeR
#' or DESeq2 table). Genes passing both thresholds are coloured up/down and the
#' strongest hits are labelled.
#'
#' @param deg A data frame of DE results.
#' @param logfc_col,p_col,label_col Column names for log fold-change, the
#'   p-value used on the y axis (FDR/adjusted recommended) and the gene label.
#' @param lfc_thresh,p_thresh Significance thresholds.
#' @param label_top Number of top genes (by combined rank) to label.
#' @param title Plot title.
#' @return A ggplot object.
#' @export
#' @examples
#' deg <- data.frame(symbol = paste0("G", 1:100),
#'                   logFC = rnorm(100, 0, 2), FDR = runif(100)^3)
#' plot_volcano(deg, p_col = "FDR")
plot_volcano <- function(deg, logfc_col = "logFC", p_col = "FDR",
                        label_col = "symbol", lfc_thresh = 1, p_thresh = 0.05,
                        label_top = 12, title = NULL) {
  stopifnot(is.data.frame(deg))
  for (cc in c(logfc_col, p_col))
    stop_if(!cc %in% names(deg), sprintf("Column '%s' not found in `deg`.", cc))

  d <- data.frame(
    logFC = deg[[logfc_col]],
    pval  = deg[[p_col]],
    label = if (label_col %in% names(deg)) as.character(deg[[label_col]]) else rownames(deg),
    stringsAsFactors = FALSE)
  d <- d[is.finite(d$logFC) & is.finite(d$pval), ]
  d$neglog10p <- -log10(pmax(d$pval, .Machine$double.xmin))
  d$status <- "ns"
  d$status[d$pval < p_thresh & d$logFC >=  lfc_thresh] <- "up"
  d$status[d$pval < p_thresh & d$logFC <= -lfc_thresh] <- "down"
  d$status <- factor(d$status, levels = c("down", "ns", "up"))

  sig <- d[d$status != "ns", ]
  top <- utils::head(sig[order(-sig$neglog10p * abs(sig$logFC)), ], label_top)

  cols <- c(down = "#2166AC", ns = "grey75", up = "#B2182B")
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$logFC, .data$neglog10p)) +
    ggplot2::geom_point(ggplot2::aes(colour = .data$status), size = 1.1, alpha = 0.7) +
    ggplot2::geom_vline(xintercept = c(-lfc_thresh, lfc_thresh),
                        linetype = 2, colour = "grey50") +
    ggplot2::geom_hline(yintercept = -log10(p_thresh),
                        linetype = 2, colour = "grey50") +
    ggplot2::scale_colour_manual(values = cols, name = NULL,
      labels = c(down = "down", ns = "n.s.", up = "up")) +
    ggplot2::labs(x = expression(log[2]~fold-change),
                  y = expression(-log[10]~italic(P)), title = title) +
    theme_ts()
  if (nrow(top) > 0 && requireNamespace("ggplot2", quietly = TRUE))
    p <- p + ggplot2::geom_text(data = top,
      ggplot2::aes(label = .data$label), size = 2.6, vjust = -0.6,
      check_overlap = TRUE, colour = "grey20")
  p
}

#' Overlap diagram for a list of gene sets
#'
#' Draws a 2- or 3-set proportional-ish Venn diagram, or an UpSet-style
#' intersection bar chart for more sets. Pure ggplot2, no extra dependencies.
#'
#' @param sets A named list of character vectors (e.g. significant genes per
#'   condition or time point).
#' @param type `"auto"` (Venn for <= 3 sets, UpSet otherwise), `"venn"` or
#'   `"upset"`.
#' @param min_size For UpSet, drop intersections smaller than this.
#' @return A ggplot object.
#' @export
#' @examples
#' sets <- list(A = letters[1:10], B = letters[5:15], C = letters[8:20])
#' plot_set_overlap(sets)
plot_set_overlap <- function(sets, type = c("auto", "venn", "upset"),
                            min_size = 1) {
  stopifnot(is.list(sets), !is.null(names(sets)))
  sets <- lapply(sets, function(x) unique(as.character(x)))
  type <- match.arg(type)
  if (type == "auto") type <- if (length(sets) <= 3) "venn" else "upset"
  if (type == "venn") .venn_plot(sets) else .upset_plot(sets, min_size)
}

.venn_plot <- function(sets) {
  k <- length(sets)
  stop_if(k < 2 || k > 3, "Venn supports 2 or 3 sets; use type='upset' for more.")
  nm <- names(sets)
  ## circle centres
  if (k == 2) {
    cx <- c(-0.5, 0.5); cy <- c(0, 0)
  } else {
    cx <- c(-0.5, 0.5, 0); cy <- c(0.35, 0.35, -0.5)
  }
  r <- 1
  circ <- do.call(rbind, lapply(seq_len(k), function(i) {
    t <- seq(0, 2 * pi, length.out = 100)
    data.frame(set = nm[i], x = cx[i] + r * cos(t), y = cy[i] + r * sin(t))
  }))
  circ$set <- factor(circ$set, levels = nm)

  ## region counts via membership table
  univ <- unique(unlist(sets))
  memb <- sapply(sets, function(s) univ %in% s)
  key  <- apply(memb, 1L, function(z) paste(as.integer(z), collapse = ""))
  cnt  <- table(key)

  ## label positions for each region
  lab_pos <- if (k == 2) {
    data.frame(
      key = c("10", "01", "11"),
      x = c(cx[1] - 0.45, cx[2] + 0.45, 0),
      y = c(0, 0, 0))
  } else {
    data.frame(
      key = c("100", "010", "001", "110", "101", "011", "111"),
      x = c(cx[1] - 0.4, cx[2] + 0.4, 0,    0,    -0.5,  0.5,  0),
      y = c(0.55,        0.55,        -0.75, 0.65, -0.15, -0.15, 0.05))
  }
  lab_pos$n <- as.integer(cnt[lab_pos$key]); lab_pos$n[is.na(lab_pos$n)] <- 0

  ## set-name positions
  name_pos <- data.frame(set = nm, x = cx + ifelse(cx >= 0, 0.6, -0.6),
                         y = cy + ifelse(cy >= 0, 0.9, -0.9))

  ggplot2::ggplot() +
    ggplot2::geom_polygon(data = circ,
      ggplot2::aes(.data$x, .data$y, fill = .data$set, group = .data$set),
      alpha = 0.3, colour = "grey30") +
    ggplot2::geom_text(data = lab_pos,
      ggplot2::aes(.data$x, .data$y, label = .data$n), size = 4.5, fontface = "bold") +
    ggplot2::geom_text(data = name_pos,
      ggplot2::aes(.data$x, .data$y, label = .data$set), size = 4, fontface = "bold") +
    ts_scale_fill(k) +
    ggplot2::coord_equal() +
    ggplot2::guides(fill = "none") +
    ggplot2::theme_void()
}

.upset_plot <- function(sets, min_size = 1) {
  univ <- unique(unlist(sets))
  memb <- sapply(sets, function(s) univ %in% s)
  key  <- apply(memb, 1L, function(z) paste(as.integer(z), collapse = ""))
  tab  <- sort(table(key[key != paste(rep(0, length(sets)), collapse = "")]),
               decreasing = TRUE)
  tab  <- tab[tab >= min_size]
  combos <- names(tab)

  bar <- data.frame(combo = factor(combos, levels = combos),
                    size = as.integer(tab))
  dot <- do.call(rbind, lapply(seq_along(combos), function(i) {
    bits <- as.integer(strsplit(combos[i], "")[[1]])
    data.frame(combo = factor(combos[i], levels = combos),
               set = factor(names(sets), levels = rev(names(sets))),
               on = bits == 1)
  }))

  p_bar <- ggplot2::ggplot(bar, ggplot2::aes(.data$combo, .data$size)) +
    ggplot2::geom_col(fill = "#0072B2") +
    ggplot2::geom_text(ggplot2::aes(label = .data$size), vjust = -0.4, size = 3) +
    ggplot2::labs(x = NULL, y = "Intersection size") +
    theme_ts(grid = FALSE) +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                   axis.ticks.x = ggplot2::element_blank())

  p_dot <- ggplot2::ggplot(dot, ggplot2::aes(.data$combo, .data$set)) +
    ggplot2::geom_point(ggplot2::aes(colour = .data$on), size = 3.2) +
    ggplot2::scale_colour_manual(values = c(`TRUE` = "grey15", `FALSE` = "grey85")) +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::guides(colour = "none") +
    theme_ts(grid = FALSE) +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                   axis.ticks.x = ggplot2::element_blank())

  patchwork::wrap_plots(p_bar, p_dot, ncol = 1, heights = c(2.4, 1))
}
