#' Create a bulk RNA-seq time-series data object
#'
#' Bundles an expression matrix together with sample metadata and (optionally)
#' gene-cluster assignments, gene annotation and a set of significant genes into
#' a single `ts_data` object that every plotting function in the package
#' understands. The object is deliberately format-agnostic: bring your own
#' normalized matrix (log2-TPM, logCPM, VST, ...), any number of conditions and
#' any time encoding.
#'
#' @param expr A genes-by-samples numeric matrix or data frame of normalized
#'   expression. Row names must be gene identifiers; column names must be sample
#'   identifiers matching `meta[[sample_col]]`.
#' @param meta A data frame of sample metadata, one row per sample.
#' @param sample_col Name of the column in `meta` holding sample identifiers.
#' @param time_col Name of the column in `meta` holding the time point. May be
#'   numeric (`1, 3, 5`) or character with a unit (`"1d", "3d", "5d"`); the unit
#'   is parsed off for ordering and kept for labels.
#' @param group_col Optional name of the column in `meta` describing the
#'   condition / treatment group. If `NULL`, all samples are treated as one
#'   group.
#' @param replicate_col Optional name of the replicate column.
#' @param clusters Optional gene-cluster assignment. Either a named vector
#'   (names = gene ids) or a two-column data frame (gene id, cluster).
#' @param annotation Optional gene annotation data frame. Must contain a gene-id
#'   column (`id_col`) and a symbol column (`symbol_col`); extra columns are
#'   kept.
#' @param sig_genes Optional character vector of "significant" gene ids (e.g.
#'   from maSigPro / a DE test) used as a default gene universe by some plots.
#' @param id_col,symbol_col Column names in `annotation` for gene id and symbol.
#' @param expr_unit Free-text label describing the expression unit, shown on
#'   axis titles (default `"log2(TPM+1)"`).
#' @param x An R object to test with `is_ts_data()`.
#'
#' @return An object of class `ts_data`: a list with elements `expr`, `meta`,
#'   `clusters`, `annotation`, `sig_genes` and `expr_unit`.
#' @export
#' @examples
#' set.seed(1)
#' expr <- matrix(rnorm(20 * 6), nrow = 20,
#'                dimnames = list(paste0("g", 1:20), paste0("s", 1:6)))
#' meta <- data.frame(sample = paste0("s", 1:6),
#'                    time   = rep(c("1d", "3d", "5d"), each = 2),
#'                    group  = rep(c("A", "B"), 3))
#' obj <- ts_data(expr, meta, sample_col = "sample",
#'                time_col = "time", group_col = "group")
#' obj
ts_data <- function(expr, meta,
                    sample_col = "sample",
                    time_col   = "time",
                    group_col  = NULL,
                    replicate_col = NULL,
                    clusters   = NULL,
                    annotation = NULL,
                    sig_genes  = NULL,
                    id_col     = "geneid",
                    symbol_col = "SYMBOL",
                    expr_unit  = "log2(TPM+1)") {

  expr <- as.matrix(expr)
  stop_if(is.null(rownames(expr)), "`expr` must have gene ids as row names.")
  stop_if(is.null(colnames(expr)), "`expr` must have sample ids as column names.")
  stop_if(!is.data.frame(meta), "`meta` must be a data frame.")
  stop_if(!sample_col %in% names(meta), sprintf("`meta` has no column '%s'.", sample_col))
  stop_if(!time_col   %in% names(meta), sprintf("`meta` has no column '%s'.", time_col))

  meta <- as.data.frame(meta, stringsAsFactors = FALSE)
  meta[[sample_col]] <- as.character(meta[[sample_col]])

  ## align expr columns to meta (intersection, in meta order)
  common <- intersect(meta[[sample_col]], colnames(expr))
  stop_if(length(common) == 0,
          "No overlap between `meta` sample ids and `expr` column names.")
  if (length(common) < ncol(expr) || length(common) < nrow(meta)) {
    warning(sprintf("Using %d samples present in both `expr` and `meta`.", length(common)),
            call. = FALSE)
  }
  meta <- meta[match(common, meta[[sample_col]]), , drop = FALSE]
  expr <- expr[, common, drop = FALSE]
  rownames(meta) <- NULL

  ## standardize metadata into canonical columns
  tt <- parse_time(meta[[time_col]])
  std <- data.frame(
    sample     = meta[[sample_col]],
    time_num   = tt$num,
    time_label = tt$label,
    stringsAsFactors = FALSE
  )
  std$group <- if (is.null(group_col)) "all" else as.character(meta[[group_col]])
  std$replicate <- if (is.null(replicate_col)) NA_character_ else as.character(meta[[replicate_col]])
  ## order time labels by their numeric value
  ord <- order(std$time_num)
  std$time_label <- factor(std$time_label,
                           levels = unique(std$time_label[ord]))
  std$group <- factor(std$group, levels = unique(std$group))
  ## keep any extra user columns alongside the canonical ones
  extra <- setdiff(names(meta), c(sample_col, time_col, group_col, replicate_col))
  meta_full <- cbind(std, meta[, extra, drop = FALSE])

  ## clusters -> named integer/character vector keyed by gene id
  cl <- NULL
  if (!is.null(clusters)) {
    if (is.data.frame(clusters)) {
      stop_if(ncol(clusters) < 2, "`clusters` data frame needs >= 2 columns (gene, cluster).")
      cl <- stats::setNames(clusters[[2]], as.character(clusters[[1]]))
    } else {
      stop_if(is.null(names(clusters)), "`clusters` vector must be named by gene id.")
      cl <- clusters
    }
    cl <- cl[names(cl) %in% rownames(expr)]
  }

  ## annotation -> data frame with canonical 'geneid' and 'symbol' columns
  ann <- NULL
  if (!is.null(annotation)) {
    annotation <- as.data.frame(annotation, stringsAsFactors = FALSE)
    if (!id_col %in% names(annotation) && "ensembl_id" %in% names(annotation)) id_col <- "ensembl_id"
    stop_if(!id_col %in% names(annotation),
            sprintf("`annotation` has no id column '%s'.", id_col))
    ann <- annotation
    ann$geneid <- as.character(ann[[id_col]])
    ann$symbol <- if (symbol_col %in% names(ann)) as.character(ann[[symbol_col]]) else ann$geneid
  }

  if (!is.null(sig_genes)) sig_genes <- intersect(as.character(sig_genes), rownames(expr))

  structure(
    list(expr = expr, meta = meta_full, clusters = cl,
         annotation = ann, sig_genes = sig_genes, expr_unit = expr_unit),
    class = "ts_data"
  )
}

#' @export
#' @rdname ts_data
is_ts_data <- function(x) inherits(x, "ts_data")

#' @export
print.ts_data <- function(x, ...) {
  cat("<ts_data> bulk RNA-seq time-series object\n")
  cat(sprintf("  genes      : %d\n", nrow(x$expr)))
  cat(sprintf("  samples    : %d\n", ncol(x$expr)))
  cat(sprintf("  groups     : %s\n", paste(levels(x$meta$group), collapse = ", ")))
  cat(sprintf("  time points: %s\n", paste(levels(x$meta$time_label), collapse = ", ")))
  cat(sprintf("  expr unit  : %s\n", x$expr_unit))
  if (!is.null(x$clusters))
    cat(sprintf("  clusters   : %d genes in %d clusters\n",
                length(x$clusters), length(unique(x$clusters))))
  if (!is.null(x$annotation)) cat("  annotation : yes (symbol lookup available)\n")
  if (!is.null(x$sig_genes))  cat(sprintf("  sig genes  : %d\n", length(x$sig_genes)))
  invisible(x)
}

# ---- accessors ---------------------------------------------------------------

#' Accessors for a ts_data object
#'
#' @param obj A [ts_data] object.
#' @return `ts_expr()` the expression matrix; `ts_meta()` the sample metadata
#'   data frame; `ts_genes()` / `ts_samples()` the gene / sample identifiers.
#' @name ts_accessors
#' @export
ts_expr <- function(obj) { stopifnot(is_ts_data(obj)); obj$expr }
#' @rdname ts_accessors
#' @export
ts_meta <- function(obj) { stopifnot(is_ts_data(obj)); obj$meta }
#' @rdname ts_accessors
#' @export
ts_genes <- function(obj) { stopifnot(is_ts_data(obj)); rownames(obj$expr) }
#' @rdname ts_accessors
#' @export
ts_samples <- function(obj) { stopifnot(is_ts_data(obj)); colnames(obj$expr) }

# ---- gene resolution ---------------------------------------------------------

#' Resolve user-supplied gene names to matrix row ids
#'
#' Accepts gene ids that are already row names of the matrix, or gene symbols
#' that are translated via the object's annotation table.
#'
#' @param obj A [ts_data] object.
#' @param genes Character vector of gene ids or symbols.
#' @param warn Whether to warn about unmatched genes.
#' @return A named character vector: values are matrix row ids, names are the
#'   display labels (symbol when available, otherwise the id).
#' @export
resolve_genes <- function(obj, genes, warn = TRUE) {
  stopifnot(is_ts_data(obj))
  genes <- as.character(genes)
  ids   <- rownames(obj$expr)
  out   <- rep(NA_character_, length(genes)); names(out) <- genes

  ## direct id hits
  hit <- genes %in% ids
  out[hit] <- genes[hit]

  ## symbol -> id via annotation
  if (any(!hit) && !is.null(obj$annotation)) {
    a <- obj$annotation
    map <- stats::setNames(a$geneid, a$symbol)
    sym_hit <- !hit & genes %in% names(map)
    out[sym_hit] <- map[genes[sym_hit]]
  }
  ok <- !is.na(out) & out %in% ids
  if (warn && any(!ok))
    warning("Not found in data: ", paste(genes[!ok], collapse = ", "), call. = FALSE)
  out <- out[ok]
  ## display labels: prefer symbol
  labs <- gene_labels(obj, out)
  stats::setNames(out, labs)
}

#' Map gene ids to display labels (symbol if available)
#' @param obj A [ts_data] object.
#' @param ids Character vector of gene ids.
#' @return Character vector of labels, same length as `ids`.
#' @keywords internal
gene_labels <- function(obj, ids) {
  if (is.null(obj$annotation)) return(ids)
  map <- stats::setNames(obj$annotation$symbol, obj$annotation$geneid)
  lab <- unname(map[ids])
  lab[is.na(lab) | lab == ""] <- ids[is.na(lab) | lab == ""]
  lab
}

# ---- internal: long-format expression ---------------------------------------

## Build a tidy long data frame for a set of gene ids.
.long_expr <- function(obj, ids) {
  m <- obj$expr[ids, , drop = FALSE]
  labs <- gene_labels(obj, ids)
  df <- data.frame(
    gene_id = rep(ids, times = ncol(m)),
    gene    = rep(labs, times = ncol(m)),
    sample  = rep(colnames(m), each = nrow(m)),
    value   = as.vector(m),
    stringsAsFactors = FALSE
  )
  merge(df, obj$meta, by = "sample", sort = FALSE)
}

## Summarise long expression by gene x group x time.
.summarise_traj <- function(long, summary = c("mean_se", "mean_ci", "none")) {
  summary <- match.arg(summary)
  g <- dplyr::group_by(long, .data$gene, .data$gene_id, .data$group,
                       .data$time_num, .data$time_label)
  s <- dplyr::summarise(
    g,
    mean_val = mean(.data$value, na.rm = TRUE),
    sd_val   = stats::sd(.data$value, na.rm = TRUE),
    n        = sum(!is.na(.data$value)),
    .groups  = "drop"
  )
  s$se <- s$sd_val / sqrt(s$n)
  mult <- if (summary == "mean_ci") stats::qt(0.975, pmax(s$n - 1, 1)) else 1
  s$lo <- s$mean_val - mult * s$se
  s$hi <- s$mean_val + mult * s$se
  s
}
