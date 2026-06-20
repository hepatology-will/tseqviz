test_that("ts_data constructs and validates", {
  set.seed(1)
  expr <- matrix(rnorm(20 * 6), 20,
                 dimnames = list(paste0("g", 1:20), paste0("s", 1:6)))
  meta <- data.frame(sample = paste0("s", 1:6),
                     time = rep(c("1d", "3d", "5d"), each = 2),
                     group = rep(c("A", "B"), 3))
  obj <- ts_data(expr, meta, sample_col = "sample", time_col = "time",
                 group_col = "group")
  expect_s3_class(obj, "ts_data")
  expect_true(is_ts_data(obj))
  expect_equal(ncol(ts_expr(obj)), 6)
  expect_equal(levels(ts_meta(obj)$time_label), c("1d", "3d", "5d"))
  expect_error(ts_data(expr, meta, sample_col = "nope", time_col = "time"))
})

test_that("time parsing strips units and orders correctly", {
  p <- tseqviz:::parse_time(c("5d", "1d", "3d"))
  expect_equal(p$num, c(5, 1, 3))
})

test_that("plot functions return ggplot objects", {
  data(example_ts)
  g <- head(example_ts$annotation$symbol[nzchar(example_ts$annotation$symbol)], 3)
  expect_s3_class(plot_gene_trajectory(example_ts, g), "ggplot")
  expect_s3_class(plot_cluster_trends(example_ts), "ggplot")
  expect_s3_class(plot_pca(example_ts), "ggplot")
  expect_s3_class(plot_set_overlap(split(names(example_ts$clusters),
                                         example_ts$clusters)[1:3]), "ggplot")
})

test_that("volcano works on a generic DE table", {
  deg <- data.frame(symbol = paste0("G", 1:50),
                    logFC = rnorm(50, 0, 2), FDR = runif(50)^3)
  expect_s3_class(plot_volcano(deg, p_col = "FDR"), "ggplot")
})

test_that("GWAS overlap + enrichment run offline on bundled data", {
  data(example_ts); data(gwas_bmd)
  hits <- gwas_hit_genes(example_ts, gwas_bmd)
  expect_gt(length(hits), 0)
  enr <- gwas_cluster_enrichment(example_ts, gwas_bmd)
  expect_true(all(c("cluster", "overlap", "fold", "pvalue", "padj") %in% names(enr)))
  expect_equal(nrow(enr), length(unique(example_ts$clusters)))
})
