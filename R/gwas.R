# GWAS Catalog integration ----------------------------------------------------

GWAS_DOWNLOAD_URL <- "https://www.ebi.ac.uk/gwas/api/search/downloads"

#' Download association data from the NHGRI-EBI GWAS Catalog
#'
#' Pulls associations for a trait from the public GWAS Catalog and returns a
#' tidy data frame with one row per SNP-gene association, including chromosome,
#' position, mapped gene, rsID and p-value -- everything the GWAS plotting
#' functions need. Results are cached on disk so repeated calls are fast.
#'
#' @param trait Free-text trait to search for, e.g. `"bone mineral density"`.
#'   Matched (case-insensitive, substring) against the catalog's reported and
#'   mapped trait fields.
#' @param pvalue_max Keep only associations with `P <= pvalue_max`
#'   (default `5e-8`, the genome-wide significance threshold; set `NULL` to keep
#'   all).
#' @param exact Require an exact (case-insensitive) trait match rather than a
#'   substring match.
#' @param cache_dir Directory for the cached download. Defaults to a per-session
#'   temp dir; set to a persistent path to keep it between sessions.
#' @param refresh Force a fresh download even if a cache file exists.
#' @return A data frame with columns `snp`, `chr`, `pos`, `gene`, `pvalue`,
#'   `mlog10p`, `trait`, `mapped_trait`, `study`. One requested trait can map to
#'   many genes/SNPs.
#' @details Requires the suggested packages \pkg{httr} and \pkg{data.table}.
#'   Data are obtained live from <https://www.ebi.ac.uk/gwas/> and are subject to
#'   the GWAS Catalog terms of use.
#' @export
#' @examples
#' \donttest{
#' bmd <- fetch_gwas_catalog("bone mineral density")
#' head(bmd)
#' }
fetch_gwas_catalog <- function(trait, pvalue_max = 5e-8, exact = FALSE,
                              cache_dir = tempdir(), refresh = FALSE) {
  stop_if(!requireNamespace("httr", quietly = TRUE),
          "fetch_gwas_catalog() needs the 'httr' package.")
  stop_if(!requireNamespace("data.table", quietly = TRUE),
          "fetch_gwas_catalog() needs the 'data.table' package.")
  stopifnot(is.character(trait), length(trait) == 1L)

  if (!dir.exists(cache_dir)) dir.create(cache_dir, recursive = TRUE)
  cache_file <- file.path(
    cache_dir,
    paste0("gwas_", gsub("[^A-Za-z0-9]+", "_", tolower(trait)), ".tsv"))

  if (refresh || !file.exists(cache_file)) {
    message("Downloading GWAS Catalog associations for: ", trait)
    ## the download endpoint requires the full (mostly empty) filter param set;
    ## a minimal query returns HTTP 500.
    resp <- httr::GET(
      GWAS_DOWNLOAD_URL,
      query = list(q = trait, pvalfilter = "", orfilter = "", betafilter = "",
                   datefilter = "", genomicfilter = "", genotypingfilter = "",
                   `traitfilter[]` = "", dateaddedfilter = "",
                   facet = "association", efo = "true"),
      httr::write_disk(cache_file, overwrite = TRUE),
      httr::timeout(300))
    stop_if(httr::http_error(resp),
            paste("GWAS Catalog request failed:", httr::status_code(resp)))
  }

  raw <- data.table::fread(cache_file, sep = "\t", quote = "",
                           showProgress = FALSE, data.table = FALSE)
  stop_if(nrow(raw) == 0, "GWAS Catalog returned no rows for this trait.")

  pick <- function(df, nm) if (nm %in% names(df)) df[[nm]] else NA
  trait_field <- pick(raw, "DISEASE/TRAIT")
  mapped_trait <- pick(raw, "MAPPED_TRAIT")

  ## restrict to rows actually matching the requested trait
  hay <- tolower(paste(trait_field, mapped_trait))
  keep <- if (exact)
    tolower(trait_field) == tolower(trait) | tolower(mapped_trait) == tolower(trait)
  else grepl(tolower(trait), hay, fixed = TRUE)
  if (any(keep)) raw <- raw[keep, , drop = FALSE]

  ## parse p-value from the "P-VALUE" text column (e.g. "4E-20")
  pval <- suppressWarnings(as.numeric(pick(raw, "P-VALUE")))
  out <- data.frame(
    snp          = pick(raw, "SNPS"),
    chr          = pick(raw, "CHR_ID"),
    pos          = suppressWarnings(as.numeric(pick(raw, "CHR_POS"))),
    gene_raw     = pick(raw, "MAPPED_GENE"),
    pvalue       = pval,
    trait        = pick(raw, "DISEASE/TRAIT"),
    mapped_trait = pick(raw, "MAPPED_TRAIT"),
    study        = pick(raw, "STUDY ACCESSION"),
    stringsAsFactors = FALSE)

  ## one row per mapped gene (a SNP may map to "GENEA - GENEB" or "GENEA, GENEB")
  out <- .explode_genes(out)
  out$mlog10p <- -log10(pmax(out$pvalue, .Machine$double.xmin))

  if (!is.null(pvalue_max)) out <- out[!is.na(out$pvalue) & out$pvalue <= pvalue_max, ]
  out <- out[!is.na(out$gene) & out$gene != "", ]
  out <- out[order(out$pvalue), ]
  rownames(out) <- NULL
  structure(out, class = c("gwas_tbl", "data.frame"), trait = trait)
}

## split MAPPED_GENE strings into one gene per row
.explode_genes <- function(df) {
  genes <- strsplit(as.character(df$gene_raw), "\\s*[-,;/]\\s*")
  reps  <- lengths(genes); reps[reps == 0] <- 1
  out <- df[rep(seq_len(nrow(df)), reps), , drop = FALSE]
  out$gene <- toupper(trimws(unlist(ifelse(lengths(genes) == 0, list(NA), genes))))
  out$gene_raw <- NULL
  out
}

#' Coerce a user-supplied GWAS table into the tseqviz GWAS format
#'
#' Use this when you already have GWAS results (a gene list with p-values, or
#' summary statistics) instead of downloading from the catalog. Column names are
#' guessed but can be given explicitly.
#'
#' @param x A data frame or path to a CSV/TSV file.
#' @param gene_col,p_col,chr_col,pos_col,snp_col Column names (auto-detected
#'   when `NULL`).
#' @return A `gwas_tbl` data frame with the standard columns.
#' @export
read_gwas <- function(x, gene_col = NULL, p_col = NULL, chr_col = NULL,
                     pos_col = NULL, snp_col = NULL) {
  if (is.character(x) && length(x) == 1L && file.exists(x)) {
    sep <- if (grepl("\\.tsv$|\\.txt$", x)) "\t" else ","
    x <- utils::read.delim(x, sep = sep, stringsAsFactors = FALSE,
                           check.names = FALSE)
  }
  stopifnot(is.data.frame(x))
  guess <- function(cands, given) {
    if (!is.null(given)) return(given)
    hit <- names(x)[tolower(names(x)) %in% cands]
    if (length(hit)) hit[1] else NA
  }
  gc <- guess(c("gene", "symbol", "mapped_gene", "gene_name"), gene_col)
  pc <- guess(c("p", "pval", "pvalue", "p-value", "p.value"), p_col)
  cc <- guess(c("chr", "chrom", "chr_id", "chromosome"), chr_col)
  xc <- guess(c("pos", "bp", "position", "chr_pos"), pos_col)
  sc <- guess(c("snp", "snps", "rsid", "variant"), snp_col)
  stop_if(is.na(gc), "Could not find a gene column; pass gene_col=.")

  out <- data.frame(
    snp    = if (!is.na(sc)) as.character(x[[sc]]) else NA_character_,
    chr    = if (!is.na(cc)) as.character(x[[cc]]) else NA_character_,
    pos    = if (!is.na(xc)) suppressWarnings(as.numeric(x[[xc]])) else NA_real_,
    gene   = toupper(trimws(as.character(x[[gc]]))),
    pvalue = if (!is.na(pc)) suppressWarnings(as.numeric(x[[pc]])) else NA_real_,
    stringsAsFactors = FALSE)
  out$mlog10p <- -log10(pmax(out$pvalue, .Machine$double.xmin))
  out <- out[!is.na(out$gene) & out$gene != "", ]
  structure(out, class = c("gwas_tbl", "data.frame"))
}

#' Genes shared between a GWAS table and a ts_data object
#'
#' Matches GWAS genes (symbols) against the object's annotation, returning the
#' matrix gene ids that are GWAS hits and present in the expression data.
#'
#' @param obj A [ts_data] object.
#' @param gwas A `gwas_tbl` (from [fetch_gwas_catalog()] / [read_gwas()]) or a
#'   character vector of gene symbols.
#' @return A named character vector (names = symbols) of matching gene ids.
#' @export
gwas_hit_genes <- function(obj, gwas) {
  stopifnot(is_ts_data(obj))
  syms <- if (is.data.frame(gwas)) unique(gwas$gene) else toupper(as.character(gwas))
  ids  <- suppressWarnings(resolve_genes(obj, syms, warn = FALSE))
  ids[!duplicated(ids)]
}

#' Highlight expression trajectories of GWAS-hit genes
#'
#' Selects the genes that are both GWAS associations for the trait and measured
#' in the experiment, then draws their time-courses (the strongest hits by
#' p-value), emphasising them against the experiment background.
#'
#' @param obj A [ts_data] object.
#' @param gwas A `gwas_tbl` or gene-symbol vector.
#' @param top_n Plot at most this many hit genes (ranked by GWAS p-value when
#'   available).
#' @param genes Optional explicit set of hit genes to show (overrides `top_n`).
#' @param ... Passed to [plot_gene_trajectory()].
#' @return A ggplot object.
#' @export
#' @examples
#' \donttest{
#' data(example_ts); data(gwas_bmd)
#' plot_gwas_trajectory(example_ts, gwas_bmd, top_n = 6)
#' }
plot_gwas_trajectory <- function(obj, gwas, top_n = 9, genes = NULL, ...) {
  stopifnot(is_ts_data(obj))
  hits <- gwas_hit_genes(obj, gwas)
  stop_if(length(hits) == 0,
          "No GWAS hit genes are present in this experiment's annotation.")

  if (!is.null(genes)) {
    sel_ids <- unname(resolve_genes(obj, genes))
    sel_ids <- intersect(sel_ids, hits)
  } else if (is.data.frame(gwas)) {
    ## order hit symbols by best GWAS p-value
    best <- stats::aggregate(pvalue ~ gene, data = gwas, FUN = min, na.rm = TRUE)
    ord  <- best$gene[order(best$pvalue)]
    sym_by_id <- stats::setNames(names(hits), unname(hits))
    ordered_ids <- unname(hits)[order(match(toupper(names(hits)), ord))]
    sel_ids <- utils::head(ordered_ids, top_n)
  } else {
    sel_ids <- utils::head(unname(hits), top_n)
  }
  stop_if(length(sel_ids) == 0, "No GWAS hit genes left to plot after filtering.")

  ttl <- attr(gwas, "trait")
  p <- plot_gene_trajectory(obj, sel_ids, ...)
  p + ggplot2::labs(
    subtitle = sprintf("GWAS-hit genes%s (%d of %d hits shown)",
                       if (!is.null(ttl)) paste0(": ", ttl) else "",
                       length(sel_ids), length(hits)))
}

#' Manhattan plot linked to an expression trajectory
#'
#' A two-panel figure: a Manhattan plot of the GWAS associations on top, with
#' the time-course of a chosen gene (by default the experiment's strongest GWAS
#' hit) beneath it. Genes that are present in the experiment are highlighted on
#' the Manhattan panel.
#'
#' @param gwas A `gwas_tbl` with `chr`, `pos`, `pvalue`.
#' @param obj Optional [ts_data] object; enables the lower expression panel and
#'   highlighting of measured genes.
#' @param gene Gene to show in the lower panel (symbol or id). Defaults to the
#'   most significant GWAS hit that is also in `obj`.
#' @param annotate_top Label the top N peaks on the Manhattan panel.
#' @param sig_line Draw the genome-wide significance line at this p-value.
#' @return A patchwork of two ggplots (or a single Manhattan ggplot if `obj` is
#'   `NULL`).
#' @export
#' @examples
#' \donttest{
#' data(example_ts); data(gwas_bmd)
#' plot_manhattan_expr(gwas_bmd, example_ts)
#' }
plot_manhattan_expr <- function(gwas, obj = NULL, gene = NULL,
                               annotate_top = 8, sig_line = 5e-8) {
  stopifnot(is.data.frame(gwas))
  g <- gwas[!is.na(gwas$chr) & !is.na(gwas$pos) & !is.na(gwas$pvalue), ]
  stop_if(nrow(g) == 0, "GWAS table lacks chr/pos/pvalue needed for a Manhattan plot.")

  ## order chromosomes 1..22, X, Y and compute cumulative x positions
  chr_levels <- c(as.character(1:22), "X", "Y")
  g$chr <- factor(as.character(g$chr), levels = chr_levels[chr_levels %in% g$chr])
  g <- g[!is.na(g$chr), ]
  chr_max <- tapply(g$pos, g$chr, max, na.rm = TRUE)
  offset  <- c(0, cumsum(as.numeric(chr_max))[-length(chr_max)])
  names(offset) <- names(chr_max)
  g$cum_pos <- g$pos + offset[as.character(g$chr)]
  axis_df <- data.frame(
    chr = names(chr_max),
    center = offset[names(chr_max)] + as.numeric(chr_max) / 2)

  g$is_hit <- FALSE
  if (!is.null(obj)) {
    hit_syms <- names(gwas_hit_genes(obj, gwas))
    g$is_hit <- toupper(g$gene) %in% toupper(hit_syms)
  }

  ## alternate chromosome shading
  g$shade <- as.integer(g$chr) %% 2 == 0
  top <- utils::head(g[order(g$pvalue), ], annotate_top)

  man <- ggplot2::ggplot(g, ggplot2::aes(.data$cum_pos, .data$mlog10p)) +
    ggplot2::geom_point(ggplot2::aes(colour = .data$shade), size = 1, alpha = 0.7) +
    ggplot2::scale_colour_manual(values = c(`TRUE` = "#9ecae1", `FALSE` = "#3182bd"),
                                 guide = "none") +
    { if (any(g$is_hit)) ggplot2::geom_point(
        data = g[g$is_hit, ],
        ggplot2::aes(.data$cum_pos, .data$mlog10p),
        colour = "#D55E00", size = 1.8) else NULL } +
    ggplot2::geom_hline(yintercept = -log10(sig_line),
                        linetype = 2, colour = "grey40") +
    ggplot2::geom_text(data = top, ggplot2::aes(label = .data$gene),
                       size = 2.6, vjust = -0.6, check_overlap = TRUE) +
    ggplot2::scale_x_continuous(breaks = axis_df$center, labels = axis_df$chr) +
    ggplot2::labs(x = "Chromosome", y = expression(-log[10]~italic(P)),
                  title = attr(gwas, "trait") %||% "GWAS associations",
                  subtitle = if (!is.null(obj)) "orange = gene measured in experiment" else NULL) +
    theme_ts(grid = FALSE)

  if (is.null(obj)) return(man)

  ## choose gene for the lower panel
  if (is.null(gene)) {
    hits <- g[g$is_hit, ]
    gene <- if (nrow(hits)) hits$gene[which.min(hits$pvalue)] else NULL
  }
  stop_if(is.null(gene), "No measured GWAS hit gene to show; pass `gene=` explicitly.")

  traj <- plot_gene_trajectory(obj, gene) +
    ggplot2::labs(title = sprintf("Expression trajectory: %s", gene))
  patchwork::wrap_plots(man, traj, ncol = 1, heights = c(1.1, 1))
}

#' Overlap-enrichment of gene clusters with a GWAS gene set
#'
#' Tests, per cluster, whether GWAS-hit genes are over-represented among the
#' cluster's genes using a one-sided Fisher exact test against the experiment's
#' gene universe.
#'
#' @param obj A [ts_data] object with cluster assignments.
#' @param gwas A `gwas_tbl` or gene-symbol vector.
#' @param universe Optional character vector of background gene ids
#'   (defaults to all genes in `obj`).
#' @return A data frame, one row per cluster: `cluster`, `cluster_size`,
#'   `overlap`, `expected`, `fold`, `pvalue`, `padj`, and the overlapping gene
#'   symbols (`genes`).
#' @export
#' @examples
#' \donttest{
#' data(example_ts); data(gwas_bmd)
#' gwas_cluster_enrichment(example_ts, gwas_bmd)
#' }
gwas_cluster_enrichment <- function(obj, gwas, universe = NULL) {
  stopifnot(is_ts_data(obj))
  stop_if(is.null(obj$clusters), "This ts_data object has no cluster assignments.")

  universe <- universe %||% rownames(obj$expr)
  hit_ids  <- intersect(unname(gwas_hit_genes(obj, gwas)), universe)
  stop_if(length(hit_ids) == 0, "No GWAS hits overlap the gene universe.")

  N <- length(universe); K <- length(hit_ids)
  cl <- obj$clusters[names(obj$clusters) %in% universe]
  clusters <- sort(unique(cl))

  rows <- lapply(clusters, function(cc) {
    ids <- names(cl)[cl == cc]
    n   <- length(ids)
    ov  <- intersect(ids, hit_ids)
    x   <- length(ov)
    mat <- matrix(c(x, K - x, n - x, N - K - (n - x)), nrow = 2)
    ft  <- stats::fisher.test(mat, alternative = "greater")
    data.frame(
      cluster = cc, cluster_size = n, overlap = x,
      expected = n * K / N,
      fold = (x / n) / (K / N),
      pvalue = ft$p.value,
      genes = paste(sort(names(gwas_hit_genes(obj, gwas))[
        unname(gwas_hit_genes(obj, gwas)) %in% ov]), collapse = ", "),
      stringsAsFactors = FALSE)
  })
  res <- do.call(rbind, rows)
  res$padj <- stats::p.adjust(res$pvalue, "BH")
  res <- res[order(res$pvalue), ]
  rownames(res) <- NULL
  res
}

#' Dot plot of GWAS overlap-enrichment across clusters
#'
#' @param enr Output of [gwas_cluster_enrichment()].
#' @param top Show at most this many clusters (by significance).
#' @return A ggplot object.
#' @export
#' @examples
#' \donttest{
#' data(example_ts); data(gwas_bmd)
#' enr <- gwas_cluster_enrichment(example_ts, gwas_bmd)
#' plot_gwas_enrichment(enr)
#' }
plot_gwas_enrichment <- function(enr, top = 20) {
  stopifnot(is.data.frame(enr))
  enr <- utils::head(enr[order(enr$pvalue), ], top)
  enr <- enr[enr$overlap > 0, ]
  stop_if(nrow(enr) == 0, "No clusters with any GWAS overlap to plot.")
  enr$cluster <- factor(enr$cluster, levels = enr$cluster[order(enr$fold)])

  ggplot2::ggplot(enr, ggplot2::aes(.data$fold, .data$cluster)) +
    ggplot2::geom_segment(ggplot2::aes(x = 1, xend = .data$fold,
                                       y = .data$cluster, yend = .data$cluster),
                          colour = "grey75") +
    ggplot2::geom_point(ggplot2::aes(size = .data$overlap,
                                     colour = -log10(.data$padj))) +
    ggplot2::geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
    ggplot2::scale_colour_gradient(low = "#fdae61", high = "#d7191c",
                                   name = expression(-log[10]~FDR)) +
    ggplot2::scale_size_continuous(name = "Overlap", range = c(2, 7)) +
    ggplot2::labs(x = "Fold enrichment", y = "Cluster",
                  title = "GWAS overlap enrichment by cluster") +
    theme_ts()
}
