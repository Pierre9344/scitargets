power_table <- function() {
  data.frame(
    Power = 1:6,
    SFT.R.sq = c(0.1, 0.4, 0.7, 0.82, 0.85, 0.86),
    mean.k. = 600 / (1:6), median.k. = 500 / (1:6), max.k. = 900 / (1:6)
  )
}

score_table <- function() {
  withr::local_seed(1)
  data.frame(
    cell = paste0("c", 1:120),
    cell_type = rep(c("CD4", "MAIT", "NK"), times = 40),
    condition = rep(c("CR", "NR"), each = 60),
    M1 = c(stats::rnorm(60, 1), stats::rnorm(60)),
    M2 = stats::rnorm(120)
  )
}

test_that(".p_stars() grades adjusted p-values", {
  expect_identical(.p_stars(c(NA, 0.0005, 0.005, 0.03, 0.2)), c("", "***", "**", "*", ""))
  expect_identical(.p_stars(0.08, one_star = 0.1), "*")
})

test_that("the helpers explain a missing hdWGCNA or ggpubr", {
  local_mocked_bindings(.has_pkg = function(pkg) FALSE)
  expect_error(.hdwgcna_require(), "Package 'hdWGCNA' is required")
  expect_error(hdwgcna_module_score_violin(score_table(), "M1"), "Package 'ggpubr' is required")
})

test_that("hdwgcna_plot_soft_powers() draws the four panels from a list or an object", {
  pt <- power_table()
  p <- hdwgcna_plot_soft_powers(list(power_table = pt, soft_power = 5, sft_rsquared = 0.8))
  expect_length(p, 4L)
  expect_true(all(vapply(p, ggplot2::is_ggplot, logical(1))))
  # no stored power: the lowest power reaching the threshold, else the highest
  expect_s3_class(hdwgcna_plot_soft_powers(list(power_table = pt))[[1]], "ggplot")
  low <- hdwgcna_plot_soft_powers(list(power_table = pt), sft_rsquared = 0.99)
  expect_identical(low[[1]]$layers[[3]]$xintercept %||% 6L, 6L)
  expect_error(hdwgcna_plot_soft_powers(data.frame()), "must be a wgcna_<group>_powertest value")

  obj <- example_hdwgcna_obj()
  obj <- hdWGCNA::SetPowerTable(obj, pt)
  expect_length(hdwgcna_plot_soft_powers(obj), 4L)
})

test_that("module tables and gene lists come from the hdWGCNA object", {
  obj <- example_hdwgcna_obj()
  # FDR: M1 0.001, M2 0.4, grey 0.9 (grey is never reported)
  expect_identical(hdwgcna_associated_modules(obj), "M1")
  expect_identical(hdwgcna_associated_modules(obj, p_cutoff = 1), c("M1", "M2"))
  expect_identical(hdwgcna_associated_modules(obj, p_cutoff = 1e-6), character())

  comp <- hdwgcna_module_composition(obj)
  expect_identical(nrow(comp), 30L)
  expect_false("grey" %in% hdwgcna_module_composition(obj, include_grey = FALSE)$module)
  mods <- hdWGCNA::GetModules(obj)
  mods$kME_M2 <- NULL
  no_kme <- hdWGCNA::SetModules(obj, mods)
  expect_true(all(is.na(hdwgcna_module_composition(no_kme)$kME[hdwgcna_module_composition(no_kme)$module == "M2"])))

  genes <- hdwgcna_module_gene_list(obj)
  expect_named(genes, c("M1", "M2"))
  expect_named(hdwgcna_module_gene_list(obj, include_grey = TRUE), c("M1", "M2", "grey"))
})

test_that("module-trait heatmap and table use the all-cells correlation", {
  obj <- example_hdwgcna_obj()
  expect_s3_class(hdwgcna_module_trait_heatmap(obj), "ggplot")
  labs <- c(is_CR = "CR", is_NR = "NR")
  expect_s3_class(hdwgcna_module_trait_heatmap(obj, trait_labels = labs, p_cutoff = 0.5), "ggplot")
  tab <- hdwgcna_module_trait_table(obj, trait_labels = labs)
  expect_identical(sort(unique(tab$clinical_group)), c("CR", "NR"))
  expect_false("grey" %in% tab$module)
  expect_identical(tab$fdr, sort(tab$fdr))
})

test_that("hdwgcna_enrichr_barplot() draws per-module terms or a placeholder", {
  enr <- data.frame(
    db = "GO_BP", module = rep(c("M1", "M2", "grey"), each = 2),
    Term = c("a very long term name that has to be wrapped onto two lines", "b", "c", "d", "e", "f"),
    Overlap = "1/2", P.value = 1e-3, Adjusted.P.value = c(1e-4, 0.01, 1e-3, 0.2, 0.01, 0.01),
    Combined.Score = 10, Genes = "A;B"
  )
  expect_s3_class(hdwgcna_enrichr_barplot(enr, "GO_BP"), "girafe")
  p <- hdwgcna_enrichr_barplot(enr, "GO_BP", modules = "M1", n_terms = 1, interactive = FALSE)
  expect_s3_class(p, "ggplot")
  expect_identical(nrow(p$data), 1L)
  expect_s3_class(hdwgcna_enrichr_barplot(enr, "other_db"), "girafe")
  expect_s3_class(hdwgcna_enrichr_barplot(enr, "other_db", interactive = FALSE), "ggplot")
  expect_identical(.hdwgcna_scale_y_reordered()$labels("x___M1"), "x")
})

test_that("hdwgcna_me_dotplot() and hdwgcna_dme_heatmap() plot the eigengenes", {
  obj <- example_hdwgcna_obj()
  # Seurat warns about scaling across pbmc_small's three clusters only
  expect_s3_class(suppressWarnings(hdwgcna_me_dotplot(obj, group_by = "RNA_snn_res.1")), "ggplot")
  dmes <- data.frame(module = c("M1", "M2"), comparison = "CR vs NR",
                     avg_log2FC = c(0.9, -0.1), p_val_adj = c(0.001, 0.3))
  p <- hdwgcna_dme_heatmap(obj, dmes)
  expect_s3_class(p, "ggplot")
  expect_identical(max(p$data$avg_log2FC), 0.5)
})

test_that("hdwgcna_module_scores() scores every cell, or explains why not", {
  obj <- example_hdwgcna_obj()
  sc <- hdwgcna_module_scores(obj, trait_col = "condition", clustering_col = "RNA_snn_res.1",
                              nbin = 5, ctrl = 10)
  expect_identical(nrow(sc), ncol(obj))
  expect_named(sc, c("cell", "cell_type", "condition", "M1", "M2"))
  plain <- hdwgcna_module_scores(obj, nbin = 5, ctrl = 10)
  expect_true(all(is.na(plain$condition)) && all(is.na(plain$cell_type)))

  expect_warning(failed <- hdwgcna_module_scores(obj, nbin = 5, ctrl = 1e6), "AddModuleScore failed")
  expect_identical(failed, data.frame())

  mods <- hdWGCNA::GetModules(obj)
  mods$module <- factor("grey")
  grey_only <- hdWGCNA::SetModules(obj, mods)
  expect_warning(none <- hdwgcna_module_scores(grey_only), "No module to score")
  expect_identical(none, data.frame())
})

test_that("hdwgcna_module_score_heatmap() covers its layouts and empty inputs", {
  sc <- score_table()
  expect_s3_class(hdwgcna_module_score_heatmap(sc), "patchwork")
  expect_s3_class(hdwgcna_module_score_heatmap(sc, annotate_celltype = FALSE, scale_rows = FALSE,
                                               max_cells_per_group = NULL), "ggplot")
  expect_s3_class(hdwgcna_module_score_heatmap(sc, max_cells_per_group = 10), "patchwork")
  flat <- sc
  flat$M2 <- 1
  expect_s3_class(hdwgcna_module_score_heatmap(flat), "patchwork")
  expect_s3_class(hdwgcna_module_score_heatmap(NULL), "ggplot")
  expect_s3_class(hdwgcna_module_score_heatmap(sc[, c("cell", "cell_type", "condition")]), "ggplot")
  no_cond <- sc
  no_cond$condition <- NA
  expect_s3_class(hdwgcna_module_score_heatmap(no_cond), "ggplot")
})

test_that("hdwgcna_module_score_violin() keeps the testable cell types only", {
  sc <- score_table()
  expect_s3_class(hdwgcna_module_score_violin(sc, "M1"), "ggplot")
  expect_s3_class(hdwgcna_module_score_violin(sc, "M1", trait_groups = c("NR", "CR"), test = "t.test"), "ggplot")
  no_ct <- sc[, c("cell", "condition", "M1")]
  p <- hdwgcna_module_score_violin(no_ct, "M1")
  expect_identical(levels(p$data$cell_type), "all cells")

  placeholder <- function(p) length(p$layers) == 1L && is.null(p$data$score)
  expect_true(placeholder(hdwgcna_module_score_violin(NULL, "M1")))
  expect_true(placeholder(hdwgcna_module_score_violin(sc, "M9")))
  no_group <- sc
  no_group$condition <- NA
  expect_true(placeholder(hdwgcna_module_score_violin(no_group, "M1")))
  expect_true(placeholder(hdwgcna_module_score_violin(sc, "M1", trait_groups = c("CR", "IR"))))
  expect_true(placeholder(hdwgcna_module_score_violin(sc, "M1", min_cells = 1000)))
})

test_that("hdwgcna_report_lines() builds the section, with and without traits", {
  lines <- hdwgcna_report_lines("CD4 TCM", enrichr_dbs = c("GO_Biological_Process_2023", "My_DB"),
                                interactive_enrichr = FALSE, name_suffix = "_0.6")
  expect_identical(lines[[1]], "## CD4 TCM cells")
  expect_true(any(grepl('tar_read\\("wgcna_cd4_tcm_0.6"\\)', lines)))
  expect_true(any(grepl("fig-enrichr-mydb-cd4_tcm", lines, fixed = TRUE)))
  expect_true(any(grepl("interactive = FALSE", lines, fixed = TRUE)))
  expect_false(any(grepl("dmes", lines)))
  expect_false(any(grepl("Enrichr", hdwgcna_report_lines("MAIT", enrichr_dbs = character()))))

  local_mocked_bindings(tar_read_raw = function(name, ...) score_table(), .package = "targets")
  with_trait <- hdwgcna_report_lines("MAIT", trait_col = "condition", trait_groups = c("CR", "NR"))
  expect_true(any(grepl("trait_labels <- c\\(is_CR = \"CR\", is_NR = \"NR\"\\)", with_trait)))
  expect_true(any(grepl('module = "M1"', with_trait, fixed = TRUE)))
  expect_true(any(grepl("PlotDMEsVolcano", with_trait, fixed = TRUE)))

  local_mocked_bindings(tar_read_raw = function(name, ...) stop("no store"), .package = "targets")
  no_store <- hdwgcna_report_lines("MAIT", trait_col = "condition", trait_groups = c("CR", "NR"))
  expect_false(any(grepl("fig-msviol", no_store, fixed = TRUE)))

  expect_error(hdwgcna_report_lines(c("a", "b")))
  expect_error(hdwgcna_report_lines("a", name_suffix = NA_character_))
})
