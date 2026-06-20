# tseqviz

> Publication-ready **ggplot2** visualizations for **bulk RNA-seq time-series**
> experiments, with built-in **GWAS Catalog** integration.

`tseqviz` wraps your normalized expression matrix, sample metadata and
(optionally) gene-cluster assignments and annotation into a single `ts_data`
object, then gives you a consistent set of plotting functions for exploring and
presenting a time course. It is **data-agnostic**: any number of conditions,
any time encoding, any normalization (log2-TPM, logCPM, VST, …).

## Install

```r
# from the package source directory
install.packages("tseqviz", repos = NULL, type = "source")
# or, during development:
# devtools::install("path/to/tseqviz")
```

Dependencies: ggplot2, dplyr, tidyr, rlang, scales, patchwork.
GWAS download additionally needs `httr` and `data.table`.

## Quick start

```r
library(tseqviz)
data(example_ts)          # bundled SIMULATED time course (3 conditions x 3 times x 3 reps)

example_ts                # a <ts_data> object

# 1. Gene trajectories (mean ± SE per condition, faceted by gene)
plot_gene_trajectory(example_ts, head(example_ts$annotation$symbol, 3))

# 2. Standardized cluster trend panels (maSigPro see.genes style)
plot_cluster_trends(example_ts)

# 3. Expression heatmap, samples ordered by condition then time
plot_expr_heatmap(example_ts, annotate_cluster = TRUE)

# 4. Sample PCA / volcano / set overlap
plot_pca(example_ts)
plot_volcano(read.csv("my_edgeR_results.csv"), p_col = "FDR")
plot_set_overlap(list(A = genesA, B = genesB, C = genesC))
```

The bundled `example_ts` is fully simulated. Generate your own example data of
**any** design (conditions, time points, replicates) with `simulate_ts()`:

```r
sim <- simulate_ts(groups = c("WT", "KO", "A", "B"),
                   times = c(0, 6, 12, 24, 48), time_unit = "h",
                   n_rep = 2, n_clusters = 6, seed = 1)
plot_cluster_trends(sim)
```

## Building a ts_data object from your own data

```r
obj <- ts_data(
  expr        = my_log2tpm_matrix,   # genes x samples
  meta        = my_sample_table,     # one row per sample
  sample_col  = "sample",
  time_col    = "time",              # "1d","3d",... or numeric
  group_col   = "treatment",
  clusters    = my_cluster_df,       # optional: gene, cluster
  annotation  = my_annotation_df,    # optional: gene id + SYMBOL
  expr_unit   = "log2(TPM+1)")
```

`time_col` accepts numeric times or strings with a unit (`"1d"`, `"24h"`, …);
`group_col` and the replicate column are optional. Bring any normalization
(log2-TPM, logCPM, VST, …).

## GWAS integration

Pull public associations and overlay them on the time course:

```r
library(tseqviz)
data(example_ts)

# Download genome-wide-significant hits for a trait (cached on disk)
gwas <- fetch_gwas_catalog("bone mineral density")
# ...or bring your own:  read_gwas("my_gwas.csv")
data(gwas_bmd)         # a bundled copy for offline use

# a) Highlight trajectories of GWAS-hit genes measured in the experiment
plot_gwas_trajectory(example_ts, gwas_bmd, top_n = 6)

# b) Manhattan plot linked to a hit gene's expression trajectory
plot_manhattan_expr(gwas_bmd, example_ts)

# c) Which temporal clusters are enriched for GWAS genes?
enr <- gwas_cluster_enrichment(example_ts, gwas_bmd)
plot_gwas_enrichment(enr)
```

## Function reference

| Function | Purpose |
|---|---|
| `ts_data()` | Construct the core time-series object |
| `simulate_ts()` | Simulate a time course of any design (testing / examples) |
| `plot_gene_trajectory()` | Per-gene expression over time, by condition |
| `plot_cluster_trends()` | Standardized cluster trend panels |
| `plot_expr_heatmap()` | Gene × sample heatmap with cluster/group strips |
| `plot_pca()` | Sample PCA |
| `plot_volcano()` | Volcano plot from any DE table |
| `plot_set_overlap()` | Venn (≤3 sets) / UpSet diagram |
| `fetch_gwas_catalog()` / `read_gwas()` | Get GWAS associations |
| `plot_gwas_trajectory()` | Trajectories of GWAS-hit genes |
| `plot_manhattan_expr()` | Manhattan + linked expression |
| `gwas_cluster_enrichment()` / `plot_gwas_enrichment()` | Cluster × GWAS overlap enrichment |

All `plot_*` functions return ggplot objects, so you can post-process them with
`+ theme(...)`, `ggsave()`, etc. Use `theme_ts()` and `ts_palette()` for a
consistent look.

GWAS data are obtained from the [NHGRI-EBI GWAS Catalog](https://www.ebi.ac.uk/gwas/).
