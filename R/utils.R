#' @keywords internal
#' @importFrom rlang .data
"_PACKAGE"

## quiet R CMD check about unquoted variable names used in dplyr/ggplot
utils::globalVariables(c(
  ".data", "gene", "sample", "value", "time_num", "time_label", "group",
  "mean_val", "se", "lo", "hi", "n", "sd_val", "cluster", "x", "y", "label",
  "chr", "pos", "pvalue", "mlog10p", "logFC", "neglog10p", "status",
  "set", "size", "degree", "is_hit", "fold", "expected", "overlap", "padj",
  "cum_pos", "chr_center"
))

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

stop_if <- function(cond, msg) {
  if (isTRUE(cond)) stop(msg, call. = FALSE)
}

#' Coerce a time vector to numeric
#'
#' Strips a trailing unit (e.g. "1d", "24h", "t3") and returns the numeric part,
#' preserving the original strings as labels. Already-numeric input is returned
#' unchanged.
#'
#' @param x A vector of time points (numeric, character or factor).
#' @return A list with `num` (numeric) and `label` (character, ordered by `num`).
#' @keywords internal
parse_time <- function(x) {
  lab <- as.character(x)
  if (is.numeric(x)) {
    num <- as.numeric(x)
  } else {
    num <- suppressWarnings(as.numeric(gsub("[^0-9eE.+-]", "", lab)))
    if (any(is.na(num))) {
      ## fall back to factor order when no number can be extracted
      f <- factor(lab, levels = unique(lab))
      num <- as.numeric(f)
    }
  }
  list(num = num, label = lab)
}

## row-wise z-score (scale across samples for each gene); rows with zero
## variance are returned as all-zero instead of NaN.
row_zscore <- function(m) {
  mu <- rowMeans(m, na.rm = TRUE)
  sdv <- apply(m, 1L, stats::sd, na.rm = TRUE)
  sdv[sdv == 0 | is.na(sdv)] <- 1
  (m - mu) / sdv
}

## standard error of the mean
se_mean <- function(x) stats::sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))
