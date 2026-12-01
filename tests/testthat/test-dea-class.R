test_that("the example object is a valid scitargets_dea", {
  dea <- example_dea()
  expect_true(is_scitargets_dea(dea))
  expect_false(is_scitargets_dea(list(dea)))
  expect_false(is_scitargets_dea(NULL))
  expect_identical(dea@levels, "single_cell")
})

test_that("the validator reports every malformed property", {
  dea <- example_dea()
  expect_error(set_props(dea, comparison_name = c("a", "b")), "@comparison_name must be length 1")
  expect_error(set_props(dea, groups = "CR"), "@groups must contain exactly two")
  expect_error(set_props(dea, group1 = character()), "@group1 must be length 1")
  expect_error(set_props(dea, group2 = character()), "@group2 must be length 1")
  expect_error(set_props(dea, cluster = character()), "@cluster must be length 1")
  expect_error(set_props(dea, group_by = character()), "@group_by must be length 1")
  expect_error(set_props(dea, cluster_by = c("a", "b")), "@cluster_by must be length 0 or 1")
  expect_error(set_props(dea, levels = "bulk"), "@levels must only contain")
  expect_error(set_props(dea, status = "done"), "@status must be either")
  expect_error(set_props(dea, reason = character()), "@reason must be length 1")
  expect_error(set_props(dea, species = "rat"), "@species must be 'human' or 'mouse'")
  expect_error(set_props(dea, padj_cutoffs = list(single_cell = 2)), "@padj_cutoffs must be a list")
})

test_that("S7 rejects a pca that is not a list", {
  dea <- example_dea()
  attr(dea, "pca") <- "x"
  expect_error(S7::validate(dea), "@pca must be <list>")
})

test_that("normalize_dea_list() flattens nested lists and names by comparison", {
  dea <- example_dea()
  dea2 <- set_props(dea, comparison_name = "CR::NR::2", cluster = "2")
  out <- normalize_dea_list(list(list(dea), list(b = dea2), "ignored", NULL))
  expect_named(out, c("CR::NR::1", "b"))
  expect_true(all(vapply(out, is_scitargets_dea, logical(1))))
  expect_named(normalize_dea_list(dea), "CR::NR::1")
  expect_named(normalize_dea_list(list(x = NULL, y = dea)), "y")
  expect_length(normalize_dea_list(list()), 0L)
  expect_named(normalize_dea_list(list(dea)), "CR::NR::1")
  named_na <- list(dea)
  names(named_na) <- NA_character_
  expect_named(normalize_dea_list(named_na), "CR::NR::1")
})

test_that("markers_table() returns the level's table or an empty data.frame", {
  dea <- example_dea()
  expect_equal(nrow(markers_table(dea)), 200L)
  expect_error(markers_table(dea, level = "pseudobulk"), "Level 'pseudobulk' is not available")
  empty <- set_props(dea, levels = character(), de = list())
  expect_identical(markers_table(empty), data.frame())
})

test_that("go_table() caps rows by top_nodes and n_terms", {
  dea <- example_dea()
  expect_equal(nrow(go_table(dea, direction = "up", ontology = "BP")), 4L)
  expect_equal(nrow(go_table(dea, direction = "up", n_terms = 2)), 2L)
  expect_equal(nrow(go_table(dea, direction = "up", n_terms = Inf)), 4L)
  expect_identical(go_table(dea, direction = "down"), data.frame())
  expect_error(go_table(dea, ontology = "CC"), "Ontology 'CC' was not computed")
  capped <- set_props(dea, go_params = list(top_nodes = 1L))
  expect_equal(nrow(go_table(capped, direction = "up")), 1L)
})

test_that("go_plot_data() and go_genes_html() return the stored pieces or fallbacks", {
  dea <- example_dea()
  expect_equal(nrow(go_plot_data(dea, direction = "up")), 4L)
  expect_identical(go_plot_data(dea, direction = "down"), data.frame())
  expect_match(go_genes_html(dea, direction = "down"), "No significant GO terms")
  go <- dea@go
  go$single_cell$up$BP$GenesAssociatedToGO <- list(HTML = "<b>x</b>")
  expect_identical(go_genes_html(set_props(dea, go = go), direction = "up"), "<b>x</b>")
  go$single_cell$up$BP$GenesAssociatedToGO <- list(HTML = "")
  expect_match(go_genes_html(set_props(dea, go = go), direction = "up"), "No significant")
  go$single_cell$up$BP$GenesAssociatedToGO <- list(HTML = NA_character_)
  expect_match(go_genes_html(set_props(dea, go = go), direction = "up"), "No significant")
  no_level <- set_props(dea, go = list())
  expect_identical(go_plot_data(no_level, direction = "up"), data.frame())
})

test_that("volcano_plot() draws static and interactive plots, or a placeholder", {
  dea <- example_dea()
  p <- volcano_plot(dea)
  expect_s3_class(p, "ggplot")
  expect_match(p$labels$subtitle, "Group 1: CR vs Group 2: NR")
  expect_s3_class(volcano_plot(dea, alpha = 0.5), "ggplot")
  expect_s3_class(volcano_plot(dea, interactive = TRUE), "girafe")
  not_computed <- set_props(dea, status = "not_computed", reason = "too few cells")
  expect_s3_class(volcano_plot(not_computed), "ggplot")
  no_cutoff <- set_props(dea, padj_cutoffs = list(pseudobulk = 0.05))
  expect_s3_class(volcano_plot(no_cutoff), "ggplot")
  logfc <- dea@de
  names(logfc$single_cell)[names(logfc$single_cell) == "avg_log2FC"] <- "avg_logFC"
  expect_s3_class(volcano_plot(set_props(dea, de = logfc)), "ggplot")
})

test_that("pca_plot() draws the pseudobulk PCA or a placeholder", {
  dea <- example_dea_two_levels()
  expect_s3_class(pca_plot(dea), "ggplot")
  expect_s3_class(pca_plot(dea, interactive = TRUE), "girafe")
  pca <- dea@pca
  pca$pseudobulk$var_explained <- c(PC1 = 0.9, PC2 = NA_real_)
  expect_identical(pca_plot(set_props(dea, pca = pca))$labels$y, "PC2")
  expect_s3_class(pca_plot(example_dea()), "ggplot")
  failed <- set_props(dea, pca = list(pseudobulk = list(status = "not_computed", reason = "too few")))
  expect_s3_class(pca_plot(failed), "ggplot")
})

test_that("go_barplot() draws the computed terms, with the cutoff subtitle", {
  dea <- example_dea_two_levels()
  p <- go_barplot(dea, direction = "up", ontology = "BP")
  expect_s3_class(p, "ggplot")
  expect_s3_class(go_barplot(dea, direction = "up", interactive = TRUE), "girafe")
  expect_s3_class(go_barplot(dea, direction = "all", ontology = "BP"), "ggplot")
  # every term at an adjusted p of 1: nothing to draw
  expect_s3_class(go_barplot(dea, direction = "down", ontology = "MF"), "ggplot")
  # not computed at all
  expect_s3_class(go_barplot(dea, direction = "down", ontology = "BP"), "ggplot")

  go <- dea@go
  go$single_cell$up$BP$reason <- "No GO terms passed the adjusted p-value threshold."
  go$single_cell$up$BP$plot_data$pval <- NULL
  expect_s3_class(go_barplot(set_props(dea, go = go), direction = "up", ontology = "BP"), "ggplot")
  expect_s3_class(
    go_barplot(set_props(dea, go = go), direction = "up", ontology = "BP", interactive = TRUE),
    "girafe"
  )
})

test_that("go_cnetplot() draws the gene-concept network or a placeholder", {
  dea <- example_dea()
  expect_s3_class(go_cnetplot(dea, direction = "up"), "ggplot")
  go <- dea@go
  go$single_cell$up$BP$cnetplot.data <- .build_cnet_data(
    go$single_cell$up$BP$res.table, min_signif_genes = 1, top_nodes = 20
  )
  with_cnet <- set_props(dea, go = go)
  expect_s3_class(go_cnetplot(with_cnet, direction = "up"), "girafe")
  expect_s3_class(go_cnetplot(with_cnet, direction = "up", interactive = FALSE), "ggplot")
  expect_s3_class(go_cnetplot(dea, direction = "down"), "ggplot")
})

test_that("gsea_table() and gsea_barplot() read the stored collection", {
  dea <- example_dea()
  expect_equal(nrow(gsea_table(dea)), 3L)
  expect_equal(nrow(gsea_table(dea, collection = "Hallmark", n_terms = 1)), 1L)
  expect_error(gsea_table(dea, collection = "GO:BP"), "GSEA collection 'GO:BP' was not computed")
  expect_s3_class(gsea_barplot(dea), "ggplot")
  for (m in c("signed_nlog10_pval", "signed_pval")) {
    expect_s3_class(gsea_barplot(dea, metric = m, top_n = 2), "ggplot")
  }
  expect_s3_class(gsea_barplot(dea, interactive = TRUE), "girafe")
  # no set below the cutoff: fall back to the raw p-values
  p <- gsea_barplot(dea, padj_cutoff = 1e-6)
  expect_match(p$labels$subtitle, "no gene set passed")
})

test_that("gsea accessors handle missing and empty results", {
  dea <- example_dea()
  none <- set_props(dea, gsea = list())
  expect_identical(gsea_table(none), data.frame())
  expect_s3_class(gsea_barplot(none), "ggplot")
  empty_level <- set_props(dea, gsea = list(single_cell = list()))
  expect_identical(gsea_table(empty_level), data.frame())

  gsea <- dea@gsea
  gsea$single_cell$Hallmark$res.table$padj <- 1
  expect_s3_class(gsea_barplot(set_props(dea, gsea = gsea)), "ggplot")
  gsea$single_cell$Hallmark$res.table$pval <- NA_real_
  gsea$single_cell$Hallmark$res.table$padj <- NA_real_
  expect_s3_class(gsea_barplot(set_props(dea, gsea = gsea)), "ggplot")
  gsea$single_cell$Hallmark$res.table <- data.frame()
  expect_s3_class(gsea_barplot(set_props(dea, gsea = gsea)), "ggplot")

  rest <- set_props(dea, group2 = "", groups = c("CR", ""))
  expect_s3_class(gsea_barplot(rest), "ggplot")
  no_le <- dea@gsea
  no_le$single_cell$Hallmark$res.table$leadingEdge <- NULL
  no_le$single_cell$Hallmark$params <- list()
  expect_s3_class(gsea_barplot(set_props(dea, gsea = no_le)), "ggplot")
})

test_that("dea_write_xlsx() writes one workbook, prefixing sheets for several levels", {
  dir <- withr::local_tempdir()
  dea <- example_dea_two_levels()
  path <- dea_write_xlsx(dea, out_dir = dir)
  expect_true(file.exists(path))
  sheets <- openxlsx2::wb_get_sheet_names(openxlsx2::wb_load(path))
  expect_true(all(c("summary", "sc_markers", "pb_markers", "sc_GSEA_Hallmark") %in% sheets))
  one <- dea_write_xlsx(dea, out_dir = dir, levels = "pseudobulk")
  expect_true("markers" %in% openxlsx2::wb_get_sheet_names(openxlsx2::wb_load(one)))
  # a level with no GSEA result writes a message sheet
  gsea <- dea@gsea
  gsea$single_cell$Hallmark <- NULL
  gsea$single_cell$Other <- list(reason = "fgsea returned nothing")
  gsea$single_cell$Empty <- list(reason = NA_character_)
  expect_true(file.exists(dea_write_xlsx(set_props(dea, gsea = gsea), out_dir = dir)))
})

test_that("write_dea_xlsx() writes one file per level from a mapped branch", {
  dir <- withr::local_tempdir()
  paths <- write_dea_xlsx(list(example_dea_two_levels()), out_dir = dir)
  expect_named(paths, c("single_cell", "pseudobulk"))
  expect_true(all(file.exists(paths)))
  expect_error(write_dea_xlsx(list(), out_dir = dir), "Expected exactly one")
})

test_that("not-computed comparisons still write a summary", {
  dir <- withr::local_tempdir()
  untested <- example_comparisons()[["CR::NR::3"]]
  path <- dea_write_xlsx(untested, out_dir = dir)
  expect_identical(openxlsx2::wb_get_sheet_names(openxlsx2::wb_load(path)), c(summary = "summary"))
})
