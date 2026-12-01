# run_dea() end to end on the synthetic six-patient object (helper-fixtures.R):
# genes 1-20 up in CR, 21-40 up in NR, three patients per group.

test_that("run_dea() computes both levels with GO and GSEA", {
  attach_topgo()
  obj <- make_dea_seurat()
  res <- suppressMessages(suppressWarnings(run_dea(obj,
    group_by = "clinical_group", cluster_by = "cluster", cluster = "1",
    group1 = "CR", group2 = "NR", assay_sc = "RNA",
    sc_logfc_threshold = 0, sc_min_pct = 0,
    min_cells_per_sample = 5L, pb_low_count_filter = c(5L, 2L),
    pca_n_top_genes = 100L, pb_remove_outliers = TRUE,
    go_params = list(ontology = "BP", node_size = 5L),
    gsea_params = list(pathways = test_pathways(), minSize = 5L, eps = 1e-10)
  )))
  expect_true(is_scitargets_dea(res))
  expect_identical(res@status, "computed")
  expect_identical(res@levels, c("single_cell", "pseudobulk"))
  expect_identical(res@pseudobulk_unit, "patient_id")
  expect_identical(res@pca$pseudobulk$status, "computed")
  expect_identical(res@go$single_cell$up$BP$status, "computed")
  expect_true(nrow(go_table(res, direction = "up")) > 0L)
  expect_identical(names(res@gsea$pseudobulk), "Hallmark")
  pb <- markers_table(res, level = "pseudobulk")
  expect_true(all(c("stat", "avg_log2FC_shrink", "mean_norm_count_CR") %in% names(pb)))
  expect_false(is.null(res@de_params$pb_lfc_shrink_method))
  expect_true(all(rownames(obj)[1:5] %in% pb$Gene[pb$avg_log2FC > 0]))

  # the report and the workbook run on the real object
  expect_gt(length(dea_report_lines(res, fig_id = "real")), 50L)
  expect_true(file.exists(dea_write_xlsx(res, out_dir = withr::local_tempdir())))
})

test_that("run_dea() runs one-vs-rest, across all cells, and from a file", {
  obj <- make_dea_seurat()
  path <- save_seurat(obj, withr::local_tempfile(fileext = ".rds"))
  res <- suppressMessages(run_dea(path,
    group_by = "clinical_group", cluster_by = NA, cluster = "all",
    group1 = "CR", group2 = "rest", level = "single_cell", assay_sc = "RNA",
    run_go = FALSE, run_gsea = FALSE
  ))
  expect_identical(res@cluster_by, character())
  expect_identical(res@group2, "rest")
  expect_identical(res@go$single_cell$up$BP$reason, "GO not requested (run_go = FALSE).")
})

test_that("run_dea() warns when GSEA cannot be ranked, and runs the LRT", {
  obj <- make_dea_seurat()
  expect_warning(
    expect_warning(
      res <- suppressMessages(run_dea(obj,
        group_by = "clinical_group", cluster_by = "cluster", cluster = "1",
        group1 = "CR", group2 = "NR", assay_sc = "RNA", run_go = FALSE,
        min_cells_per_sample = 5L, pb_low_count_filter = c(5L, 2L),
        pb_test = "LRT", pb_design = "~ batch + group", pb_reduced = "~ batch",
        pb_pca = FALSE, pb_lfc_shrink = FALSE,
        gsea_params = list(pathways = test_pathways())
      )),
      "Skipping single-cell GSEA"
    ),
    "Skipping pseudobulk GSEA"
  )
  expect_identical(res@levels, c("single_cell", "pseudobulk"))
  expect_identical(res@de_params$pb_test, "LRT")
  expect_length(res@gsea, 0L)
})

test_that("run_dea() fetches the GSEA pathways once when none are given", {
  obj <- make_dea_seurat()
  local_mocked_bindings(get_msigdbr_pathways = function(collections, species) test_pathways())
  res <- suppressMessages(run_dea(obj,
    group_by = "clinical_group", cluster_by = "cluster", cluster = "1",
    group1 = "CR", group2 = "NR", level = "single_cell", assay_sc = "RNA",
    sc_logfc_threshold = 0, sc_min_pct = 0, run_go = FALSE,
    gsea_params = list(minSize = 5L, eps = 1e-10, top_nodes = 5L)
  ))
  expect_identical(names(res@gsea$single_cell), "Hallmark")
  expect_identical(res@gsea_params$top_nodes, 5L)
})

test_that("run_dea() records why a comparison or a level was not computed", {
  obj <- make_dea_seurat()
  few <- suppressMessages(run_dea(obj,
    group_by = "clinical_group", cluster_by = "cluster", cluster = "1",
    group1 = "CR", group2 = "NR", min_cells_per_group = 1000L, pb_pca = FALSE
  ))
  expect_identical(few@status, "not_computed")
  expect_match(few@reason, "fewer than 1000 cells")
  expect_named(few@go, c("single_cell", "pseudobulk"))

  pb_only <- suppressMessages(run_dea(obj,
    group_by = "clinical_group", cluster_by = "cluster", cluster = "1",
    group1 = "CR", group2 = "NR", level = "pseudobulk", min_replicates = 5L,
    run_go = FALSE, run_gsea = FALSE, pb_pca = FALSE
  ))
  expect_identical(pb_only@status, "not_computed")
  expect_match(pb_only@reason, "^pseudobulk: Pseudobulk not computed: fewer than 5")

  sct_missing <- suppressMessages(run_dea(obj,
    group_by = "clinical_group", cluster_by = "cluster", cluster = "1",
    group1 = "CR", group2 = "NR", level = "single_cell", run_go = FALSE, run_gsea = FALSE
  ))
  expect_identical(sct_missing@status, "not_computed")

  local_mocked_bindings(.de_single_cell = function(...) data.frame())
  empty <- suppressMessages(run_dea(obj,
    group_by = "clinical_group", cluster_by = "cluster", cluster = "1",
    group1 = "CR", group2 = "NR", level = "single_cell", run_go = FALSE, run_gsea = FALSE
  ))
  expect_identical(empty@reason, "single_cell: single_cell level produced no result.")
})

test_that("run_dea() keeps a failed pseudobulk PCA as a reason", {
  obj <- make_dea_seurat()
  local_mocked_bindings(.de_pseudobulk_pca = function(...) stop("vst exploded"))
  res <- suppressMessages(run_dea(obj,
    group_by = "clinical_group", cluster_by = "cluster", cluster = "1",
    group1 = "CR", group2 = "NR", level = "pseudobulk",
    min_replicates = 5L, run_go = FALSE, run_gsea = FALSE
  ))
  expect_identical(res@pca$pseudobulk$reason, "PCA error: vst exploded")
})

test_that("run_dea() validates its columns", {
  obj <- make_dea_seurat()
  expect_error(run_dea(obj, "nope", "cluster", "1", "CR", "NR"), "Column 'nope' was not found")
  expect_error(run_dea(obj, "cluster", "cluster", "1", "CR", "NR"), "must be different columns")
  expect_error(run_dea(obj, "clinical_group", "nope", "1", "CR", "NR"), "Column 'nope' was not found")
})

test_that(".de_pseudobulk() rejects units shared between groups and a missing unit column", {
  obj <- make_dea_seurat()
  obj$.dea_group <- obj$clinical_group
  expect_error(.de_pseudobulk(obj, "CR", "NR", pseudobulk_unit = "nope"), "not found in metadata")
  expect_error(.de_pseudobulk(obj, "CR", "NR", pseudobulk_unit = "cluster"),
               "occur in more than one comparison group")
  dropped <- .de_pseudobulk(obj, "CR", "NR", min_replicates = 3L, min_cells_per_sample = 5L,
                            drop_units = "P01")
  expect_match(attr(dropped, "reason"), "after removing 1 outlier sample")
})

test_that(".de_pseudobulk() copes with Seurat metadata it cannot map back", {
  obj <- make_dea_seurat()
  obj$.dea_group <- obj$clinical_group
  real_pb <- Seurat::PseudobulkExpression
  local_mocked_bindings(PseudobulkExpression = function(...) {
    pb <- real_pb(...)
    # Seurat re-enters the generic per assay; only alter the final object
    if (!inherits(pb, "Seurat")) return(pb)
    pb@meta.data[[".dea_group"]] <- NULL
    pb
  }, .package = "Seurat")
  expect_error(.de_pseudobulk(obj, "CR", "NR"), "Could not recover pseudobulk sample metadata")
})

test_that(".de_pseudobulk() keeps every sample when the cell counts cannot be matched", {
  obj <- make_dea_seurat()
  obj$.dea_group <- obj$clinical_group
  real_pb <- Seurat::PseudobulkExpression
  local_mocked_bindings(PseudobulkExpression = function(...) {
    pb <- real_pb(...)
    # Seurat re-enters the generic per assay; only alter the final object
    if (!inherits(pb, "Seurat")) return(pb)
    pb@meta.data$patient_id <- paste0("renamed_", pb@meta.data$patient_id)
    pb
  }, .package = "Seurat")
  out <- suppressMessages(.de_pseudobulk(obj, "CR", "NR", low_count_filter = c(5L, 2L), shrinkage = FALSE))
  expect_identical(attr(out, "n_pb_samples"), 6L)
})

test_that(".de_pseudobulk_pca() reports each reason it cannot run", {
  obj <- make_dea_seurat()
  expect_match(.de_pseudobulk_pca(obj, "clinical_group", "cluster", "1", "CR", "NR",
                                  pseudobulk_unit = "nope")$reason, "not in metadata")
  expect_match(.de_pseudobulk_pca(obj, "clinical_group", "cluster", "1", "CR", "NR",
                                  min_cells_per_sample = 1000L)$reason, "needs >= 3 pseudobulk samples")
  one_pc <- .de_pseudobulk_pca(obj, "clinical_group", character(), "all", "CR", "rest",
                               min_cells_per_sample = 5L, n_top_genes = 1L)
  expect_identical(one_pc$status, "computed")
  expect_true(all(one_pc$coords$PC2 == 0))
  expect_true(is.na(one_pc$var_explained[["PC2"]]))
  expect_true(all(one_pc$coords$comparison_role %in% c("CR", "other")))

  local_mocked_bindings(pca.outlier = function(...) stop("no"), .package = "mt")
  expect_length(.de_pseudobulk_pca(obj, "clinical_group", "cluster", "1", "CR", "NR",
                                   min_cells_per_sample = 5L)$outlier_samples, 0L)
})

test_that(".de_pseudobulk_pca() handles a failed VST and unmapped metadata", {
  obj <- make_dea_seurat()
  local_mocked_bindings(estimateSizeFactors = function(...) stop("vst"), .package = "DESeq2")
  expect_match(.de_pseudobulk_pca(obj, "clinical_group", "cluster", "1", "CR", "NR",
                                  min_cells_per_sample = 5L)$reason, "VST failed")
})

test_that(".de_pseudobulk_pca() handles pseudobulk metadata it cannot read", {
  obj <- make_dea_seurat()
  real_pb <- Seurat::PseudobulkExpression
  local_mocked_bindings(PseudobulkExpression = function(...) {
    pb <- real_pb(...)
    # Seurat re-enters the generic per assay; only alter the final object
    if (!inherits(pb, "Seurat")) return(pb)
    pb@meta.data$patient_id <- paste0("renamed_", pb@meta.data$patient_id)
    pb
  }, .package = "Seurat")
  expect_identical(.de_pseudobulk_pca(obj, "clinical_group", "cluster", "1", "CR", "NR",
                                      min_cells_per_sample = 5L)$status, "computed")
  local_mocked_bindings(PseudobulkExpression = function(...) {
    pb <- real_pb(...)
    # Seurat re-enters the generic per assay; only alter the final object
    if (!inherits(pb, "Seurat")) return(pb)
    pb@meta.data[[".pca_group"]] <- NULL
    pb
  }, .package = "Seurat")
  expect_match(.de_pseudobulk_pca(obj, "clinical_group", "cluster", "1", "CR", "NR")$reason,
               "Could not recover")
})
