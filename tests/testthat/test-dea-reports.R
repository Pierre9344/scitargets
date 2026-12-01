# Every generated R chunk must at least parse.
expect_chunks_parse <- function(lines) {
  starts <- which(lines == "```{r}")
  ends <- which(lines == "```")
  for (s in starts) {
    e <- min(ends[ends > s])
    code <- lines[seq(s + 1L, e - 1L)]
    code <- code[!startsWith(code, "#|")]
    expect_no_error(parse(text = code))
  }
}

test_that("dea_report_lines() renders a computed single-level comparison", {
  dea <- example_dea()
  lines <- dea_report_lines(dea, fig_id = "cmp-1", obj_name = "dea")
  expect_identical(lines[[1]], "## CR versus NR in cluster 1")
  # shQuote() quotes with ' on Unix and " on Windows
  expect_true(any(grepl("volcano_plot\\(dea, level = .single_cell.", lines)))
  expect_true("### Gene Ontology" %in% lines)
  expect_true("### GSEA" %in% lines)
  expect_false(any(grepl("^## Single-cell", lines)))
  expect_chunks_parse(lines)

  span <- dea_report_lines(dea, fig_id = "cmp-1", tab_class = "dea-tab-de")
  expect_identical(span[[1]], "## [CR versus NR in cluster 1]{.dea-tab-de}")
})

test_that("dea_report_lines() renders two levels with PCA, outliers and composition", {
  dea <- example_dea_two_levels()
  meta <- example_meta()
  lines <- dea_report_lines(dea,
    fig_id = "two", meta = meta, composition_state_col = "cluster",
    composition_group_col = "clinical_group",
    interactive_plots = c("composition", "pca", "volcano", "go", "gsea"),
    gsea_metric = "signed_pval"
  )
  expect_true("### Single-cell analysis (FindMarkers)" %in% lines)
  expect_true("### Pseudobulk analysis (DESeq2)" %in% lines)
  expect_true(any(grepl("identified as outliers:\\*\\* P06", lines)))
  expect_true(any(grepl("composition_plot\\(meta, .*interactive = TRUE", lines)))
  expect_true(any(grepl("pca_plot\\(comparison, level = .pseudobulk., interactive = TRUE", lines)))
  expect_true(any(grepl("metric = .signed_pval.", lines)))
  expect_true(any(grepl("Shrinkage:\\*\\* Yes \\(apeglm\\)", lines)))
  expect_true(any(grepl("Outliers:\\*\\* removed", lines)))
  # MF down is drawn as nothing (adjusted p of 1), BP down was not computed
  expect_false(any(grepl("MF DOWN", lines)))
  expect_chunks_parse(lines)
})

test_that("dea_report_lines() notes a PCA without outliers", {
  dea <- example_dea_two_levels()
  pca <- dea@pca
  pca$pseudobulk$coords$outlier <- FALSE
  lines <- dea_report_lines(set_props(dea, pca = pca), fig_id = "x", levels = "pseudobulk")
  expect_true("*No samples were identified as outliers.*" %in% lines)
})

test_that("dea_report_lines() leaves the GO tab out when nothing can be drawn", {
  dea <- example_dea()
  go <- dea@go
  go$single_cell$up$BP$plot_data$adjpval <- 1
  lines <- dea_report_lines(set_props(dea, go = go), fig_id = "x")
  expect_false("### Gene Ontology" %in% lines)
  # a GO table with no rows shows its reason in the Table tab
  go$single_cell$up$BP$plot_data <- data.frame(GO.ID = "GO:1", adjpval = 0.01, Term_wrapped = "a",
                                               neg_log10_adjpval = 2, Enrichment = 2)
  go$single_cell$up$BP$res.table <- data.frame()
  go$single_cell$up$BP$reason <- "nothing in the table"
  lines <- dea_report_lines(set_props(dea, go = go), fig_id = "x")
  expect_true("*nothing in the table*" %in% lines)
  go$single_cell$up$BP$reason <- NULL
  lines <- dea_report_lines(set_props(dea, go = go), fig_id = "x")
  expect_true("*GO was not computed for this direction.*" %in% lines)
})

test_that("dea_report_lines() applies its display filters", {
  dea <- example_dea()
  expect_identical(dea_report_lines(dea, fig_id = "x", clusters_to_show = "2"), character())
  expect_length(dea_report_lines(dea, fig_id = "x", clusters_to_show = "1"),
                length(dea_report_lines(dea, fig_id = "x")))
  expect_identical(dea_report_lines(dea, fig_id = "x", groups_to_show = "IR"), character())
  expect_gt(length(dea_report_lines(dea, fig_id = "x", groups_to_show = "CR")), 0L)
  expect_gt(length(dea_report_lines(dea, fig_id = "x", groups_to_show = c("NR", "CR"))), 0L)
  expect_identical(dea_report_lines(dea, fig_id = "x", groups_to_show = c("CR", "IR")), character())
  expect_gt(length(dea_report_lines(dea, fig_id = "x", groups_to_show = c("CR", "NR", "IR"))), 0L)
  expect_identical(dea_report_lines(dea, fig_id = "x", groups_to_show = c("CR", "IR", "PR")), character())

  bad <- dea_report_lines(dea,
    fig_id = "x", clusters_to_show = "9", groups_to_show = "ZZ",
    available_clusters = c("1", "2"), available_groups = c("CR", "NR")
  )
  expect_true("::: {.callout-warning}" %in% bad)
  expect_true(any(grepl("Unknown cluster\\(s\\)", bad)))
  expect_true(any(grepl("Unknown group\\(s\\)", bad)))
  ok <- dea_report_lines(dea,
    fig_id = "x", clusters_to_show = "1", groups_to_show = "CR",
    available_clusters = c("1", "2"), available_groups = c("CR", "NR")
  )
  expect_false("::: {.callout-warning}" %in% ok)
  expect_error(dea_report_lines(dea, fig_id = "x", interactive_plots = "heatmap"),
               "interactive_plots must be NA or a subset")
  expect_error(dea_report_lines(list(), fig_id = "x"))
})

test_that("dea_report_lines() summarises comparisons that were not computed", {
  untested <- example_comparisons()[["CR::NR::3"]]
  lines <- dea_report_lines(untested, fig_id = "x", composition_state_col = "cluster")
  expect_true("#### Comparison not computed" %in% lines)
  expect_true(any(grepl("composition_boxplot", lines)))
  expect_true("**Cells per group**" %in% lines)

  no_reason <- set_props(untested, cluster_by = character(), n_cells = data.frame())
  lines <- dea_report_lines(no_reason, fig_id = "x")
  expect_true(any(grepl("Cluster:\\*\\* `3`$", lines)))
  expect_false("**Cells per group**" %in% lines)

  dea <- example_dea()
  missing_level <- dea_report_lines(dea, fig_id = "x", levels = "pseudobulk")
  expect_true("#### Pseudobulk analysis (DESeq2) not available" %in% missing_level)
})

test_that("the comparison summary counts cells per group and patient from meta", {
  dea <- example_dea()
  meta <- data.frame(
    clinical_group = c("CR", "CR", "NR", "NR", "IR", NA),
    cluster = c("1", "1", "1", "2", "1", "1"),
    patient_id = c("P1", "P2", "P3", "P4", "P5", "P6")
  )
  lines <- dea_report_lines(dea, fig_id = "x", meta = meta)
  expect_true("**Cells per patient_id and group**" %in% lines)

  rest <- set_props(dea, group2 = "rest", groups = c("CR", "rest"))
  cc <- .dea_compare_counts(rest, meta)
  expect_identical(cc$per_group$n_cells, c(2L, 2L))
  expect_null(.dea_compare_counts(dea, NULL))
  expect_null(.dea_compare_counts(dea, data.frame(x = 1)))
  no_unit <- .dea_compare_counts(dea, meta[, c("clinical_group", "cluster")])
  expect_null(no_unit$per_unit)
  no_cluster <- set_props(dea, cluster_by = character())
  expect_identical(sum(.dea_compare_counts(no_cluster, meta)$per_group$n_cells), 4L)
  empty_g2 <- set_props(dea, group2 = "", groups = c("CR", ""))
  expect_identical(.dea_compare_counts(empty_g2, meta)$per_group$group, c("CR", "rest"))
})

test_that("the summary reports shrinkage that was disabled or failed", {
  dea <- example_dea_two_levels()
  dp <- dea@de_params
  dp$pb_lfc_shrink_method <- "none"
  expect_true("- **Shrinkage:** Yes" %in% .dea_summary_level_lines(set_props(dea, de_params = dp), "pseudobulk"))
  dp$pb_lfc_shrink <- FALSE
  dp$pb_remove_outliers <- FALSE
  out <- .dea_summary_level_lines(set_props(dea, de_params = dp), "pseudobulk")
  expect_true("- **Shrinkage:** No" %in% out)
  expect_true("- **Outliers:** kept for the DESeq2 comparison." %in% out)
  expect_identical(.dea_summary_level_lines(dea, NULL), character())
  no_de <- set_props(dea, de = list(single_cell = data.frame()))
  expect_length(.dea_summary_level_lines(no_de, "single_cell"), 2L)
})

test_that("dea_comparisons_lines() colours, hides and counts comparisons", {
  cmps <- example_comparisons()
  lines <- dea_comparisons_lines(cmps, obj_name = "cmps")
  tabs <- grep("^### ", lines, value = TRUE)
  expect_identical(tabs, c(
    "### [CR versus NR in cluster 1]{.dea-tab-de}",
    "### [CR versus NR in cluster 2]{.dea-tab-none}"
  ))
  expect_true("<style>" %in% lines)
  expect_match(lines[length(lines) - 1L], "1 comparison could not be tested .* is not")
  expect_true(any(grepl('cmps\\[\\["CR::NR::1"\\]\\]|cmps\\[\\[.CR::NR::1.\\]\\]', lines)))

  shown <- dea_comparisons_lines(cmps, hide_untested = FALSE)
  expect_length(grep("^### ", shown), 3L)
  expect_false(any(grepl("could not be tested", shown)))

  # filters: the untested comparison is not counted when filtered out anyway
  only1 <- dea_comparisons_lines(cmps, clusters_to_show = "1")
  expect_false(any(grepl("could not be tested", only1)))
  expect_identical(dea_comparisons_lines(cmps, clusters_to_show = "9"), character())

  all_hidden <- dea_comparisons_lines(list(cmps[[3]], set_props(cmps[[3]], comparison_name = "x", cluster = "4")))
  expect_identical(all_hidden[[1]], "## DEA Comparisons")
  expect_match(all_hidden[[3]], "2 comparisons could not be tested .* are not")

  expect_length(grep("^### ", dea_comparisons_lines(cmps, levels = "pseudobulk")), 0L)
  expect_error(dea_comparisons_lines(list()), "must be a named list")
})

test_that(".dea_tab_status() classifies comparisons", {
  cmps <- example_comparisons()
  expect_identical(.dea_tab_status(cmps[[1]]), "de")
  expect_identical(.dea_tab_status(cmps[[2]]), "none")
  expect_identical(.dea_tab_status(cmps[[3]]), "untested")
  expect_identical(.dea_tab_status(cmps[[1]], levels = "pseudobulk"), "untested")
  empty <- set_props(cmps[[1]], de = list(single_cell = data.frame()))
  expect_identical(.dea_tab_status(empty), "none")
  no_cutoff <- set_props(cmps[[1]], padj_cutoffs = list(pseudobulk = 0.05))
  expect_identical(.dea_tab_status(no_cutoff), "de")
})

test_that("UpSet plot and lines follow the DE genes per direction", {
  skip_if_not_installed("ggupset")
  cmps <- example_comparisons()
  cmp2 <- set_props(cmps[[1]], comparison_name = "CR::NR::4", cluster = "4")
  both <- list(cmps[[1]], cmp2, cmps[[2]])
  for (d in c("both", "up", "down")) {
    expect_s3_class(dea_upset_plot(both, direction = d), "ggplot")
  }
  expect_s3_class(dea_upset_plot(both, comparisons = "CR::NR::4", padj_cutoff = 0.01), "ggplot")
  expect_s3_class(dea_upset_plot(list(cmps[[2]])), "ggplot")

  lines <- dea_upset_lines(both, fig_dims = list(both = c(width = 10), up = list(height = NA)))
  expect_true("#| fig-width: 10" %in% lines)
  expect_chunks_parse(lines)
  none <- dea_upset_lines(list(cmps[[2]]), directions = "up")
  expect_true("No DE genes were found in the comparisons to plot." %in% none)
  expect_true("#| fig-height: 6" %in% dea_upset_lines(both, directions = "up", fig_dims = list(up = "oops")))

  local_mocked_bindings(.has_pkg = function(pkg) FALSE)
  expect_error(dea_upset_plot(both), "Package 'ggupset' is required")
})

test_that("testability heatmaps and lines cover each metric", {
  cmps <- example_comparisons()
  two <- example_dea_two_levels()
  x <- list(two, cmps[[3]])
  for (m in c("testable", "patients", "cells", "outliers")) {
    expect_s3_class(dea_testability_heatmap(x, metric = m), "ggplot")
    expect_s3_class(dea_testability_heatmap(x, metric = m, after_removal = FALSE), "ggplot")
  }
  expect_s3_class(dea_testability_heatmap(x, interactive = TRUE), "girafe")
  expect_s3_class(dea_testability_heatmap(list()), "ggplot")
  d <- .dea_testability_data(x, metric = "cells")
  # NR after removing the outlier (P06): 35 + 20 cells
  expect_identical(d$value, c(55, NA))
  rest <- set_props(cmps[[1]], group2 = "rest", groups = c("CR", "rest"))
  expect_identical(.dea_testability_data(list(rest), level = "single_cell", metric = "testable")$value, 1)

  with_out <- dea_testability_lines(x, fig_dims = list(testable = c(width = 9), cells = list(height = NA)))
  expect_true("::: {.panel-tabset}" %in% with_out)
  expect_true("### Outliers removed" %in% with_out)
  expect_true("#| fig-width: 9" %in% with_out)
  expect_chunks_parse(with_out)
  without <- dea_testability_lines(cmps, level = "single_cell", interactive = TRUE)
  expect_false("::: {.panel-tabset}" %in% without)
  expect_true(any(grepl("interactive = TRUE", without)))
  expect_true("#| fig-width: 8" %in% dea_testability_lines(cmps, fig_dims = list(testable = "oops")))
})

test_that("GSEA-yield heatmaps and lines count enriched gene sets", {
  cmps <- example_comparisons()
  expect_s3_class(dea_gsea_yield_heatmap(cmps, "Hallmark", level = "single_cell"), "ggplot")
  expect_s3_class(dea_gsea_yield_heatmap(cmps, "Hallmark", level = "single_cell", padj_cutoff = 0.01), "ggplot")
  expect_s3_class(dea_gsea_yield_heatmap(cmps, "Hallmark", level = "single_cell", interactive = TRUE), "girafe")
  expect_s3_class(dea_gsea_yield_heatmap(cmps, "Hallmark"), "ggplot")
  expect_s3_class(dea_gsea_yield_heatmap(list(), "Hallmark"), "ggplot")
  d <- .dea_gsea_yield_data(cmps, "Hallmark", level = "single_cell")
  # padj 5e-4, 0.006 and 0.05: two below the 0.05 cutoff
  expect_identical(d$value, c(2, 2, NA))
  gsea <- cmps[[1]]@gsea
  gsea$single_cell$Hallmark$res.table <- data.frame()
  gsea$single_cell$Hallmark$params <- list()
  expect_identical(.dea_gsea_yield_data(list(set_props(cmps[[1]], gsea = gsea)), "Hallmark", "single_cell")$value, 0)

  lines <- dea_gsea_yield_lines(cmps, level = "single_cell", interactive = TRUE,
                                fig_dims = list(Hallmark = c(height = 4), Other = list(width = NA)))
  expect_true("#| fig-height: 4" %in% lines)
  expect_chunks_parse(lines)
  expect_true("No GSEA results were found in the comparisons to plot." %in% dea_gsea_yield_lines(cmps))
  odd <- dea_gsea_yield_lines(cmps, level = "single_cell", collections = c("Hallmark", "Other"),
                              fig_dims = list(Hallmark = "oops"))
  expect_true("### Other" %in% odd)
  expect_true("#| fig-width: 8" %in% odd)
})

test_that("composition plots, boxplots and lines", {
  meta <- example_meta()
  meta$cluster[1:5] <- NA
  expect_s3_class(composition_plot(meta, "cluster", group_col = "clinical_group"), "ggplot")
  expect_s3_class(composition_plot(meta, "cluster", group_col = "clinical_group", interactive = TRUE), "girafe")
  expect_s3_class(composition_boxplot(meta, "cluster", group_col = "clinical_group"), "ggplot")
  expect_s3_class(composition_boxplot(meta, "cluster", group_col = "clinical_group", interactive = TRUE), "girafe")
  empty <- meta
  empty$cluster <- NA
  expect_s3_class(composition_plot(empty, "cluster", group_col = "clinical_group"), "ggplot")
  expect_s3_class(composition_boxplot(empty, "cluster", group_col = "clinical_group"), "ggplot")
  expect_error(composition_plot(meta, "nope", group_col = "clinical_group"), "Column 'nope' was not found")

  lines <- composition_lines("meta", state_col = "cluster", interactive = TRUE, heading_level = 3L)
  expect_identical(lines[[1]], "### Cell-state composition")
  expect_true(any(grepl("interactive = TRUE", lines)))
  expect_chunks_parse(lines)
})

test_that("top_de_heatmap() and dea_top_de_lines() pick the shown DE genes", {
  pbmc <- SeuratObject::pbmc_small
  feats <- c("CD3E", "MS4A1", "GNLY", "NOT_A_GENE")
  expect_s3_class(top_de_heatmap(pbmc, feats), "ggplot")
  with_na <- pbmc
  with_na$grp <- c(NA, rep(c("a", "b"), length.out = ncol(pbmc) - 1L))
  expect_s3_class(top_de_heatmap(with_na, feats, group_by = "grp"), "ggplot")
  expect_s3_class(top_de_heatmap(pbmc, feats, group_by = "groups"), "ggplot")
  all_na <- pbmc
  all_na$grp <- NA
  expect_s3_class(top_de_heatmap(all_na, feats, group_by = "grp"), "ggplot")
  expect_s3_class(top_de_heatmap(pbmc, "NOT_A_GENE"), "ggplot")
  expect_s3_class(top_de_heatmap(NULL, feats), "ggplot")

  cmps <- example_comparisons()
  lines <- dea_top_de_lines(cmps, seurat_obj = pbmc, chunk_opts = list(n_top = 3, fig_width = 7, fig_height = 5))
  expect_true("#| fig-width: 7" %in% lines)
  expect_true("#| fig-height: 5" %in% lines)
  expect_chunks_parse(lines)
  expect_identical(dea_top_de_lines(cmps, seurat_obj = NULL), character())
  expect_identical(dea_top_de_lines(list(cmps[[2]]), seurat_obj = pbmc), character())
  expect_true(any(grepl("level", dea_top_de_lines(cmps, seurat_obj = pbmc, level = "single_cell", chunk_opts = NULL))))

  two <- example_dea_two_levels()
  genes_pb <- .dea_top_de_genes(list(two), level = "pseudobulk", n_top = 5)
  expect_length(genes_pb, 5L)
  expect_length(.dea_top_de_genes(list(two), clusters_to_show = "9"), 0L)
  no_padj <- set_props(two, de = list(single_cell = data.frame(Gene = "a")))
  expect_length(.dea_top_de_genes(list(no_padj), level = "single_cell"), 0L)
  no_cut <- set_props(cmps[[1]], padj_cutoffs = list(pseudobulk = 0.05))
  expect_gt(length(.dea_top_de_genes(list(no_cut))), 0L)
})

test_that(".dea_top_de_fc_col() uses the shrunken fold change only when it was applied", {
  two <- example_dea_two_levels()
  de <- two@de$pseudobulk
  expect_identical(.dea_top_de_fc_col(two, "pseudobulk", de), "avg_log2FC_shrink")
  expect_identical(.dea_top_de_fc_col(two, "single_cell", de), "avg_log2FC")
  dp <- two@de_params
  dp$pb_lfc_shrink_method <- "disabled"
  expect_identical(.dea_top_de_fc_col(set_props(two, de_params = dp), "pseudobulk", de), "avg_log2FC")
})

test_that("small report helpers", {
  expect_identical(.dea_sanitize_id("a b", "c/d", "--e"), "a-b-c-d-e")
  expect_identical(.dea_fig_height(NA), 2.5)
  expect_identical(.dea_fig_height(numeric()), 2.5)
  expect_identical(.dea_fig_height(100), 16)
  expect_identical(.dea_fig_height(10), 4.9)
  expect_identical(.dea_level_label("other"), "other")
  expect_identical(.dea_interactive_set(NULL), character())
  expect_identical(.dea_interactive_set(c("go", "go")), "go")
  opts <- .dea_chunk_opts(NULL, "lab", "cap")
  expect_true("#| label: lab" %in% opts)
  expect_identical(.dea_gsea_n_terms(example_dea(), "single_cell", "Hallmark"), 2L)
  dea <- example_dea()
  gsea <- dea@gsea
  gsea$single_cell$Hallmark$res.table$padj <- 1
  gsea$single_cell$Hallmark$params <- list()
  expect_identical(.dea_gsea_n_terms(set_props(dea, gsea = gsea), "single_cell", "Hallmark"), 3L)
  expect_identical(.dea_gsea_n_terms(set_props(dea, gsea = list()), "single_cell", "Hallmark"), 0L)
  go <- dea@go
  go$single_cell$up$BP$plot_data$adjpval <- NULL
  expect_identical(.dea_go_n_plotted(set_props(dea, go = go), "single_cell", "up", "BP"), 4L)
  expect_identical(.dea_go_table_n_terms(dea, "single_cell", "down", "BP"), 0L)
})
