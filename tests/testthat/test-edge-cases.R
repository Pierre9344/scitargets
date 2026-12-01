# Branches the per-function test files do not otherwise reach.

test_that("the line builders fall back to their default figure sizes", {
  skip_if_not_installed("ggupset")
  cmps <- example_comparisons()
  expect_true("#| fig-width: 8" %in% dea_upset_lines(cmps))
  expect_true("#| fig-width: 8" %in% dea_gsea_yield_lines(cmps, level = "single_cell"))
  with_out <- dea_testability_lines(list(example_dea_two_levels()))
  expect_true("### Outliers removed" %in% with_out)
  expect_true(any(grepl("interactive = FALSE", composition_lines(state_col = "cluster"))))
})

test_that("the summaries cope with missing levels, collections and groups", {
  cmps <- example_comparisons()
  expect_identical(.dea_upset_data(list(cmps[[3]])), data.frame())
  cells <- .dea_testability_data(cmps[1:2], level = "single_cell", metric = "cells")
  expect_identical(cells$value, c(150, 150))
  dea <- example_dea()
  no_gsea <- set_props(dea, gsea = list())
  expect_identical(.dea_gsea_collections(no_gsea), character())
  expect_identical(.dea_default_collection(no_gsea), NA_character_)
  expect_s3_class(gsea_barplot(dea, top_n = 1), "ggplot")

  # a level computed but without any GO container still writes its summary
  two <- example_dea_two_levels()
  go_sc_only <- set_props(two, go = list(single_cell = two@go$single_cell))
  expect_true(file.exists(dea_write_xlsx(go_sc_only, out_dir = withr::local_tempdir())))
})

test_that(".compute_topgo_result() can keep the topGOdata object", {
  attach_topgo()
  genes <- rownames(SeuratObject::pbmc_small)
  res <- suppressMessages(.compute_topgo_result(genes[1:20], genes, "up",
    go_params = list(keep_topgo_data = TRUE, node_size = 5L)))
  expect_identical(res$status, "computed")
  expect_s4_class(res$GOdata, "topGOdata")
})

test_that("run_dea() handles a comparison across all cells at the pseudobulk level", {
  obj <- make_dea_seurat()
  res <- suppressMessages(run_dea(obj,
    group_by = "clinical_group", cluster_by = NA, cluster = "all",
    group1 = "CR", group2 = "NR", level = "pseudobulk",
    min_cells_per_group = 10000L, min_cells_per_sample = 5L, pca_n_top_genes = 50L
  ))
  expect_identical(res@status, "not_computed")
  expect_identical(res@cluster_by, character())
  expect_identical(res@pca$pseudobulk$status, "computed")
})

test_that(".de_pseudobulk() compares one group with the rest", {
  obj <- make_dea_seurat()
  obj$.dea_group <- ifelse(obj$clinical_group == "CR", "CR", "rest")
  failed <- .de_pseudobulk(obj, "CR", "rest", min_replicates = 5L, min_cells_per_sample = 5L)
  expect_match(attr(failed, "reason"), "fewer than 5 biological replicates")
})
