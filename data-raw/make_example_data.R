## Build the bundled example datasets for tseqviz.
##
## `example_ts` is FULLY SIMULATED (no real experimental data) via simulate_ts(),
## with a 3 conditions x 3 time points x 3 replicates design and genes in 9
## temporal clusters. Some gene symbols are borrowed from the public GWAS
## Catalog so the GWAS-overlay demos show real overlap.
##
## `gwas_bmd` is public bone-mineral-density association data from the
## NHGRI-EBI GWAS Catalog (downloaded with fetch_gwas_catalog(); not private).
##
## Run from the package root:  Rscript data-raw/make_example_data.R

suppressMessages({
  library(ggplot2); library(dplyr); library(scales); library(patchwork); library(rlang)
})
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)

## refresh the public GWAS example (or reuse the existing one if offline)
if (file.exists("data/gwas_bmd.rda")) {
  gwas_bmd <- get(load("data/gwas_bmd.rda"))
} else {
  gwas_bmd <- fetch_gwas_catalog("bone mineral density", pvalue_max = 5e-8)
  if (nrow(gwas_bmd) > 4000) gwas_bmd <- gwas_bmd[order(gwas_bmd$pvalue), ][1:4000, ]
}

## simulated example object; seed clusters 1-3 with real GWAS symbols so that
## gwas_cluster_enrichment() shows a non-uniform, interpretable result.
example_ts <- simulate_ts(
  n_genes = 630, n_clusters = 9, n_rep = 3,
  groups = c("ctrl", "drugA", "drugB"), times = c(1, 3, 5), time_unit = "d",
  symbol_pool = unique(gwas_bmd$gene), symbol_clusters = 1:3, seed = 42)

dir.create("data", showWarnings = FALSE)
save(example_ts, file = "data/example_ts.rda", compress = "xz")
save(gwas_bmd,   file = "data/gwas_bmd.rda",   compress = "xz")
print(example_ts)
cat("hits overlapping GWAS:", length(gwas_hit_genes(example_ts, gwas_bmd)), "\n")
