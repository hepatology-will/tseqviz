#' Simulate a bulk RNA-seq time-series dataset
#'
#' Generates a fully synthetic [ts_data] object with a realistic structure for
#' **any** experimental design: an arbitrary number of conditions, an arbitrary
#' set of time points, and an arbitrary number of replicates. Genes are assigned
#' to temporal clusters, each cluster following a distinct smooth profile over
#' time and condition, so that every plotting function in the package has
#' meaningful structure to show. Useful for trying the package, writing
#' examples/tests, and as a template for your own data.
#'
#' @param n_genes Number of genes to simulate.
#' @param groups Character vector of condition / group names (any length >= 1).
#' @param times Numeric (or coercible) vector of time points (any length >= 2).
#' @param n_rep Number of replicates. A single number (same for every
#'   group x time cell) or a vector recycled across cells for unbalanced designs.
#' @param n_clusters Number of temporal gene clusters.
#' @param time_unit Optional unit appended to the time labels (e.g. `"d"`, `"h"`);
#'   use `""` for plain numbers.
#' @param noise Standard deviation of the per-sample Gaussian noise.
#' @param effect Scale of the condition/time effects relative to baseline.
#' @param symbol_pool Optional character vector of gene symbols to draw from
#'   (e.g. real symbols so GWAS-overlay demos have overlap). Remaining genes get
#'   synthetic `SIM...` symbols. `NULL` uses synthetic symbols only.
#' @param symbol_clusters Which clusters to preferentially seed from
#'   `symbol_pool` (makes overlap enrichment non-uniform). `NULL` spreads evenly.
#' @param expr_unit Label for the expression unit shown on axes.
#' @param seed Optional integer seed for reproducibility.
#' @return A [ts_data] object with simulated expression, clusters and annotation.
#' @export
#' @examples
#' ## default 3 x 3 x 3 design
#' sim <- simulate_ts(seed = 1)
#' sim
#'
#' ## a completely different design: 4 conditions, 5 times, 2 replicates
#' sim2 <- simulate_ts(groups = c("WT", "KO", "A", "B"),
#'                     times = c(0, 6, 12, 24, 48), time_unit = "h",
#'                     n_rep = 2, n_clusters = 6, seed = 2)
#' plot_cluster_trends(sim2)
simulate_ts <- function(n_genes = 600,
                       groups = c("ctrl", "drugA", "drugB"),
                       times = c(1, 3, 5),
                       n_rep = 3,
                       n_clusters = 9,
                       time_unit = "d",
                       noise = 0.3,
                       effect = 1.2,
                       symbol_pool = NULL,
                       symbol_clusters = NULL,
                       expr_unit = "log2(TPM+1) [simulated]",
                       seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  groups <- as.character(groups)
  times  <- as.numeric(times)
  stop_if(length(groups) < 1, "Need at least one group.")
  stop_if(length(times) < 2, "Need at least two time points for a time series.")
  stop_if(n_clusters < 1, "Need at least one cluster.")

  # ---- design (one row per group x time x replicate) -------------------------
  cells <- expand.grid(time = times, group = groups,
                       KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  reps_per_cell <- rep_len(n_rep, nrow(cells))
  meta <- do.call(rbind, Map(function(g, t, r) {
    data.frame(group = g, time = t, replicate = seq_len(r),
               stringsAsFactors = FALSE)
  }, cells$group, cells$time, reps_per_cell))
  meta <- meta[order(match(meta$group, groups), meta$time, meta$replicate), ]
  meta$sample <- sprintf("S%03d", seq_len(nrow(meta)))
  meta$time   <- paste0(meta$time, time_unit)
  meta <- meta[, c("sample", "group", "time", "replicate")]
  ns <- nrow(meta)

  # ---- genes & clusters ------------------------------------------------------
  gene_id <- sprintf("SIMG%05d", seq_len(n_genes))
  cluster <- sort(rep_len(seq_len(n_clusters), n_genes))

  symbol <- rep(NA_character_, n_genes)
  if (!is.null(symbol_pool)) {
    pool <- unique(as.character(symbol_pool))
    pool <- pool[nchar(pool) > 1]
    seed_idx <- if (is.null(symbol_clusters)) seq_len(n_genes)
                else which(cluster %in% symbol_clusters)
    take <- min(length(seed_idx), length(pool))
    if (take > 0) symbol[sample(seed_idx, take)] <- sample(pool, take)
  }
  miss <- which(is.na(symbol))
  symbol[miss] <- sprintf("SIM%s%04d", LETTERS[(miss %% 26) + 1], miss)

  # ---- smooth profile per cluster over (group x time) ------------------------
  ng_ <- length(groups); nt_ <- length(times)
  profiles <- lapply(seq_len(n_clusters), function(k) {
    m <- matrix(stats::rnorm(ng_ * nt_, 0, effect), ng_, nt_)
    ## cumulative sum across time gives smooth monotone-ish trajectories
    t(apply(m, 1L, function(r) cumsum(r) / sqrt(seq_along(r))))
  })

  g_idx <- match(meta$group, groups)
  t_idx <- match(meta$time, paste0(times, time_unit))
  expr  <- matrix(0, n_genes, ns, dimnames = list(gene_id, meta$sample))
  base  <- stats::runif(n_genes, 3, 9)
  for (i in seq_len(n_genes)) {
    p <- profiles[[cluster[i]]]
    expr[i, ] <- base[i] + p[cbind(g_idx, t_idx)] + stats::rnorm(ns, 0, noise)
  }
  expr[expr < 0] <- 0

  annotation <- data.frame(geneid = gene_id, SYMBOL = symbol,
                           ENTREZID = NA_character_, cluster = cluster,
                           stringsAsFactors = FALSE)

  ts_data(expr = expr, meta = meta,
          sample_col = "sample", time_col = "time",
          group_col = "group", replicate_col = "replicate",
          clusters = data.frame(geneid = gene_id, cluster = cluster),
          annotation = annotation, id_col = "geneid", symbol_col = "SYMBOL",
          sig_genes = gene_id, expr_unit = expr_unit)
}
