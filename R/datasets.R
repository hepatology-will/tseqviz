#' Simulated bulk RNA-seq time-course (example ts_data object)
#'
#' A fully **simulated** [ts_data] object generated with [simulate_ts()], used
#' throughout the examples and vignette. It has a 3 conditions
#' (`ctrl`, `drugA`, `drugB`) x 3 time points (1, 3, 5 days) x 3 replicates
#' design (27 samples), with 630 genes assigned to 9 temporal clusters and gene
#' annotation. Expression values are synthetic. Some gene symbols are borrowed
#' from the public GWAS Catalog so the GWAS-overlay functions have real overlap
#' to demonstrate.
#'
#' To create example data of any other design (more conditions, different time
#' points, unbalanced replicates, ...), call [simulate_ts()] directly.
#'
#' @format A [ts_data] object.
#' @seealso [simulate_ts()]
"example_ts"

#' Bone mineral density GWAS associations (example gwas_tbl)
#'
#' Genome-wide significant associations for *bone mineral density* downloaded
#' from the NHGRI-EBI GWAS Catalog with [fetch_gwas_catalog()], provided as an
#' example for the GWAS-overlay functions. These are public association records,
#' not anyone's individual-level data.
#'
#' @format A `gwas_tbl` data frame with columns `snp`, `chr`, `pos`, `gene`,
#'   `pvalue`, `mlog10p`, `trait`, `mapped_trait`, `study`.
#' @source NHGRI-EBI GWAS Catalog, <https://www.ebi.ac.uk/gwas/>.
"gwas_bmd"
