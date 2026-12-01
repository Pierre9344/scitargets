test_that("resolve_group_comparisons() expands the group selection", {
  expect_identical(resolve_group_comparisons(c("a", "b", NA, "c")), list(c("a", "b"), c("a", "c"), c("b", "c")))
  expect_identical(resolve_group_comparisons("a"), list())
  expect_identical(resolve_group_comparisons(c("a", "b"), c("b", "a")), list(c("b", "a")))
  expect_identical(resolve_group_comparisons(c("a", "b"), "a"), list(c("a", "rest")))
  expect_error(resolve_group_comparisons(c("a", "b"), "z"), "Invalid group name\\(s\\): z")
  expect_error(resolve_group_comparisons(c("a", "b", "c"), c("a", "b", "c")), "exactly two groups")
})

test_that("dea_comparisons() lists the testable cluster x pair comparisons", {
  meta <- example_meta()
  all <- dea_comparisons(meta, "clinical_group", "cluster")
  expect_identical(sort(all$cluster), c("1", "2", "3"))
  expect_identical(unique(all$comparison_name[all$cluster == "1"]), "CR::NR::1")
  one <- dea_comparisons(meta, "clinical_group", "cluster", groups = "CR", clusters = "2")
  expect_identical(one$comparison_name, "CR::rest::2")
  none <- dea_comparisons(meta, "clinical_group", "cluster", min_cells_per_group = 1000)
  expect_identical(nrow(none), 0L)
  expect_named(none, c("comparison_name", "group1", "group2", "cluster", "group_by", "cluster_by"))
  expect_error(dea_comparisons(meta, "clinical_group", "nope"), "cluster_by column 'nope' not found")
  expect_error(dea_comparisons(meta, "cluster", "cluster"), "must be different columns")
  expect_error(dea_comparisons(meta, "nope", "cluster"))
  expect_error(dea_comparisons(meta, "clinical_group", "cluster", clusters = "9"), "Invalid cluster name")
})

test_that("internal parameter defaults validate their inputs", {
  expect_identical(.default_go_params(list(ontology = c("MF", "MF")))$ontology, "MF")
  expect_identical(.default_go_params(list(ontology = character()))$ontology, "BP")
  expect_error(.default_go_params(list(ontology = "XX")), "Invalid: XX")
  expect_error(.default_gsea_params(list(collections = "C2")), "Unknown GSEA collection")
  expect_identical(.species_db("mouse")$org_db, "org.Mm.eg.db")
})

test_that("marker tables are standardised and their fold-change column found", {
  m <- data.frame(p_val_adj = c(0.01, 0.5), avg_log2FC = c(1, -1), row.names = c("A", "B"))
  expect_identical(.standardize_markers(m)$Gene, c("A", "B"))
  expect_error(.standardize_markers(data.frame(Gene = "A")), "missing required column")
  expect_error(.logfc_column(data.frame(x = 1)), "must contain either")
  expect_identical(.logfc_column(data.frame(avg_logFC = 1)), "avg_logFC")
})

test_that("small helpers behave at their edges", {
  expect_identical(.html_escape("<a href=\"x\">&</a>"), "&lt;a href=&quot;x&quot;&gt;&amp;&lt;/a&gt;")
  expect_identical(.safe_divide(c(1, 1, 1), c(0, NA, 2)), c(NA, NA, 0.5))
  expect_identical(.dea_top_n_rows(NULL, 2), NULL)
  expect_identical(nrow(.dea_top_n_rows(data.frame(a = 1:5), NULL, NULL)), 5L)
  expect_identical(nrow(.dea_top_n_rows(data.frame(a = 1:5), NA)), 5L)
  expect_identical(nrow(.dea_top_n_rows(data.frame(a = 1:5), 0)), 0L)
  expect_identical(.safe_filename_component("CR1M/6M <x>"), "CR1M-6M_x")
  expect_identical(.safe_filename_component("///"), "unknown")
  expect_identical(nchar(.sheet_name(strrep("a", 40))), 31L)
  expect_identical(.sheet_name("GO", "BP", "up"), "GO_BP_up")
  expect_identical(.params_to_df(NULL), data.frame(parameter = character(), value = character()))
  expect_identical(.params_to_df(list(a = 1:2))$value, "1, 2")
  expect_match(.go_empty_message(NA, "all", "BP")$message, "for all DE genes")
  expect_match(.go_empty_message(NULL, "up", "MF")$message, "for up-regulated genes")
  expect_identical(.go_empty_message("why", "up", "MF")$message, "why")
  expect_identical(.dea_safe_level(c("CR1M/6M", "__a b__")), c("CR1M_6M", "a_b"))
  expect_identical(.resolve_clusters(c("1", "2", NA)), c("1", "2"))
  expect_error(.extract_single_dea(list(a = example_dea(), b = example_dea())), "got 2")
})

test_that(".dea_group_labels() labels the comparison cells only", {
  meta <- data.frame(
    g = c("CR", "NR", "IR", NA, "CR"),
    cl = c("1", "1", "1", "1", "2"),
    row.names = paste0("c", 1:5)
  )
  expect_identical(unname(.dea_group_labels(meta, "g", "cl", "1", "CR", "NR")), c("CR", "NR", NA, NA, NA))
  expect_identical(unname(.dea_group_labels(meta, "g", "cl", "1", "CR", "rest")), c("CR", "rest", "rest", NA, NA))
  expect_identical(unname(.dea_group_labels(meta, "g", character(), "1", "CR", "NR")), c("CR", "NR", NA, NA, "CR"))
})

test_that(".dea_message_shrink() and .pb_stats_df() describe the shrinkage", {
  expect_message(.dea_message_shrink("x", NULL, FALSE), "shrinkage disabled")
  for (m in c("apeglm", "ashr", "normal", "none", "custom")) {
    expect_message(.dea_message_shrink("x", m, TRUE), "pseudobulk LFC shrinkage")
  }
  expect_message(.dea_message_shrink("x", NULL, TRUE), "FAILED")

  dea <- example_dea_two_levels()
  df <- .pb_stats_df(dea)
  expect_identical(df$value[df$field == "log2FC shrinkage"], "yes (apeglm)")
  lrt <- set_props(dea, de_params = list(pb_test = "LRT", pb_lfc_shrink = TRUE, pb_lfc_shrink_method = "none"))
  df <- .pb_stats_df(lrt)
  expect_true("reduced formula" %in% df$field)
  expect_identical(df$value[df$field == "log2FC shrinkage"], "yes")
  off <- set_props(dea, de_params = list(pb_lfc_shrink = FALSE))
  expect_identical(.pb_stats_df(off)$value[.pb_stats_df(off)$field == "log2FC shrinkage"], "no")
})

test_that("GO plot data, gene lists and the gene-concept network", {
  tab <- example_dea()@go$single_cell$up$BP$res.table
  pd <- .prepare_go_plot_data(tab, min_signif_genes = 7, top_nodes = 2)
  expect_identical(nrow(pd), 2L)
  expect_identical(nrow(.prepare_go_plot_data(tab, min_signif_genes = 100, top_nodes = 20)), 4L)
  expect_identical(.prepare_go_plot_data(NULL, 1, 1), data.frame())
  expect_identical(.prepare_go_plot_data(tab[0, ], 1, 1), data.frame())

  expect_match(.build_go_genes_html(tab, pd), "<strong>Term GO:0000001")
  expect_match(.build_go_genes_html(tab, NULL), "<br/>")
  expect_match(.build_go_genes_html(NULL, NULL), "No significant GO terms were detected")
  expect_match(.build_go_genes_html(tab, data.frame(GO.ID = "none")), "were retained for plotting")

  cn <- .build_cnet_data(tab, min_signif_genes = 7, top_nodes = 2, layout_seed = 1)
  expect_named(cn, c("edges", "nodes", "graph"))
  expect_true(all(c("GO term", "Gene") %in% cn$nodes$node_type))
  expect_null(.build_cnet_data(tab[, c("GO.ID", "Term")], 1, 1))
  no_genes <- tab
  no_genes$Genes <- ""
  expect_null(.build_cnet_data(no_genes, 1, 20))
  blank_genes <- tab
  blank_genes$Genes <- " , "
  expect_null(.build_cnet_data(blank_genes, 1, 20))
  expect_null(.build_cnet_data(tab, 1, 0))
})

test_that(".compute_topgo_result() validates its setup", {
  expect_error(.compute_topgo_result("A", "A", go_params = list(org_db = "org.Rn.eg.db")), "Only human")
  local_mocked_bindings(.has_pkg = function(pkg) pkg != "topGO")
  expect_error(.compute_topgo_result("A", "A"), "Package 'topGO' is required")
  local_mocked_bindings(.has_pkg = function(pkg) pkg == "topGO")
  expect_error(.compute_topgo_result("A", "A"), "is required for GO enrichment")
})

test_that(".compute_topgo_result() returns empty results without usable genes", {
  skip_if_not_installed("topGO")
  skip_if_not_installed("org.Hs.eg.db")
  expect_identical(.compute_topgo_result("A", character())$reason, "No background genes were supplied.")
  res <- .compute_topgo_result(character(), c("A", "B"), direction = "up")
  expect_identical(res$status, "not_computed")
  expect_match(res$GenesAssociatedToGO$HTML, "No foreground genes")
  expect_identical(.empty_go_result(NULL)$GenesAssociatedToGO$HTML, "<p>No GO enrichment result.</p>")
})

test_that(".compute_topgo_result() handles topGO returning no scored term", {
  attach_topgo()
  genes <- rownames(SeuratObject::pbmc_small)
  local_mocked_bindings(score = function(object, ...) numeric(), .package = "topGO")
  res <- suppressMessages(.compute_topgo_result(genes[1:20], genes, "up",
    go_params = list(keep_topgo_data = TRUE, node_size = 5L)))
  expect_identical(res$reason, "topGO returned no GO terms.")
  expect_false(is.null(res$GOdata))
})

test_that(".compute_topgo_result() handles GenTable returning no row", {
  attach_topgo()
  genes <- rownames(SeuratObject::pbmc_small)
  local_mocked_bindings(GenTable = function(object, ...) data.frame(), .package = "topGO")
  res <- suppressMessages(.compute_topgo_result(genes[1:20], genes, "up",
    go_params = list(keep_topgo_data = TRUE, node_size = 5L)))
  expect_identical(res$reason, "topGO returned no GO terms.")
})

test_that("run_deseq2() validates the design, filter and cutoff", {
  set.seed(1)
  counts <- matrix(stats::rnbinom(600, mu = 50, size = 5), nrow = 100,
                   dimnames = list(paste0("g", 1:100), paste0("s", 1:6)))
  cd <- data.frame(sample = colnames(counts), group = rep(c("A", "B"), each = 3),
                   batch = factor(rep(c("x", "y"), 3)))
  expect_error(run_deseq2(counts, cd, "A", "B", design = "~ batch"), "must reference the `group` term")
  expect_error(run_deseq2(counts, cd, "A", "B", low_count_filter = 1), "two non-negative integers")
  expect_error(run_deseq2(counts, cd, "A", "B", alpha = 2), "single number in \\(0, 1\\]")
  expect_error(run_deseq2(counts, cd[, "group", drop = FALSE], "A", "B"), "must contain a 'sample' column")
  expect_error(run_deseq2(counts, cd[6:1, ], "A", "B"), "same order")
  expect_error(run_deseq2(counts, cd, "A", "B", test = "LRT", design = "~ batch"),
               "full design must contain `group`")
  expect_error(run_deseq2(counts, cd, "A", "B", test = "LRT", reduced = "~ group"),
               "must not contain `group`")
  expect_error(run_deseq2(counts, cd, "A", "B", test = "LRT", design = "~ batch + group"),
               "Missing from reduced formula: batch")
  expect_error(run_deseq2(counts, cd, "A", "B", test = "LRT", design = "~ batch + group + batch:group",
                          reduced = "~ batch + batch:group"), "group interactions is not supported")

  out <- suppressMessages(run_deseq2(counts, cd, "A", "B", shrinkage = FALSE))
  expect_true(all(c("Gene", "avg_log2FC", "stat", "mean_norm_count_A", "avg_log2FC_shrink") %in% names(out)))
  expect_identical(attr(out, "lfcShrink_method"), "disabled")
  expect_identical(attr(out, "n_pb_samples"), 6L)
  expect_message(
    lrt <- run_deseq2(counts, cd, "A", "B", test = "LRT", design = "~ batch + group", reduced = "~ batch"),
    "LRT test was set"
  )
  expect_identical(attr(lrt, "deseq2_test"), "LRT")
})

test_that(".dea_lfc_shrink() falls back from apeglm to ashr to normal to none", {
  set.seed(1)
  counts <- matrix(stats::rnbinom(600, mu = 50, size = 5), nrow = 100,
                   dimnames = list(paste0("g", 1:100), paste0("s", 1:6)))
  cd <- data.frame(group = factor(rep(c("B", "A"), each = 3), levels = c("B", "A")),
                   row.names = colnames(counts))
  dds <- suppressMessages(DESeq2::DESeq(
    DESeq2::DESeqDataSetFromMatrix(counts, cd, ~group), quiet = TRUE
  ))
  if (.has_pkg("apeglm")) {
    expect_identical(.dea_lfc_shrink(dds, "A", "B")$method, "apeglm")
  }
  local_mocked_bindings(.has_pkg = function(pkg) pkg == "ashr")
  if (requireNamespace("ashr", quietly = TRUE)) {
    expect_identical(suppressMessages(.dea_lfc_shrink(dds, "A", "B"))$method, "ashr")
  }
  local_mocked_bindings(.has_pkg = function(pkg) FALSE)
  expect_identical(.dea_lfc_shrink(dds, "A", "B")$method, "normal")
  # not a model coefficient: the normal prior goes through a contrast
  expect_identical(.dea_lfc_shrink(dds, "B", "A")$method, "normal")

  local_mocked_bindings(.has_pkg = function(pkg) TRUE)
  local_mocked_bindings(lfcShrink = function(...) stop("no shrinkage"), .package = "DESeq2")
  none <- .dea_lfc_shrink(dds, "A", "B")
  expect_identical(none$method, "none")
  expect_true(all(is.na(none$lfc)))
})

test_that(".dea_add_covariates() adds one value per replicate", {
  cd <- data.frame(sample = c("s1", "s2"), unit = c("g01", "P2"), group = c("A", "B"))
  md <- data.frame(patient_id = c("01", "01", "P2"), batch = c("x", "x", "y"),
                   age = c(30, 30, 40), flag = c(TRUE, TRUE, FALSE))
  expect_identical(.dea_add_covariates(cd, md, "~ group", "patient_id"), cd)
  out <- .dea_add_covariates(cd, md, "~ batch + age + flag + group", "patient_id")
  expect_s3_class(out$batch, "factor")
  expect_identical(out$age, c(30, 40))
  expect_s3_class(out$flag, "factor")
  expect_error(.dea_add_covariates(cd[, -2], md, "~ batch + group", "patient_id"), "must contain a 'unit' column")
  expect_error(.dea_add_covariates(cd, md, "~ batch + group", "nope"), "not found in metadata")
  expect_error(.dea_add_covariates(cd, md, "~ sex + group", "patient_id"), "not found in metadata: sex")
  bad <- md
  bad$batch[2] <- "z"
  expect_error(.dea_add_covariates(cd, bad, "~ batch + group", "patient_id"), "is not constant")
  expect_error(.dea_add_covariates(transform(cd, unit = c("g01", "P9")), md, "~ batch + group", "patient_id"),
               "Could not match pseudobulk unit\\(s\\).*P9")
  na_cov <- md
  na_cov$batch[3] <- NA
  expect_error(.dea_add_covariates(cd, na_cov, "~ batch + group", "patient_id"), "contains missing values")
})

test_that("GSEA ranks use the Wald statistic, else signed p-values", {
  m <- data.frame(Gene = c("A", "B", "A", "C", NA), avg_log2FC = c(1, -1, 2, NA, 1),
                  p_val = c(0.01, 0.02, 0.001, 0.5, 0.1))
  r <- .gsea_ranks(m)
  expect_identical(names(r), c("A", "B"))
  expect_equal(r[["A"]], 3)
  r2 <- .gsea_ranks(transform(m, stat = c(5, -2, 1, 0, 0)))
  expect_identical(r2[["A"]], 5)
  expect_identical(.gsea_ranks(m[0, ]), numeric())
  expect_error(.gsea_ranks(m[, c("Gene", "avg_log2FC")]), "raw p-value column")
})

test_that("compute_gsea() runs fgsea per collection, or records why not", {
  markers <- data.frame(
    Gene = rownames(SeuratObject::pbmc_small),
    avg_log2FC = c(rep(2, 20), rep(-2, 20), rep(0.1, 190)),
    p_val = c(rep(1e-6, 40), rep(0.5, 190))
  )
  res <- compute_gsea(markers, test_pathways(), list(minSize = 5L, eps = 1e-10))
  expect_identical(res$Hallmark$status, "computed")
  expect_true(is.character(res$Hallmark$res.table$leadingEdge))

  expect_identical(compute_gsea_collection(c(a = 1), list(p = "a"), list(), "X")$status, "not_computed")
  local_mocked_bindings(fgsea = function(...) stop("boom"), .package = "fgsea")
  expect_match(compute_gsea(markers, test_pathways())$Hallmark$reason, "returned no enriched gene sets")
})

test_that("compute_gsea() fetches the pathways when none are given", {
  local_mocked_bindings(get_msigdbr_pathways = function(collections, species) test_pathways())
  markers <- data.frame(Gene = c("A", "B"), avg_log2FC = c(1, -1), p_val = c(0.01, 0.02))
  expect_named(compute_gsea(markers, NULL), "Hallmark")
})

test_that("get_msigdbr_pathways() maps the collection labels onto msigdbr", {
  calls <- list()
  local_mocked_bindings(msigdbr = function(species, collection, subcollection = NULL) {
    calls[[length(calls) + 1L]] <<- c(collection, subcollection %||% "")
    data.frame(gene_symbol = c("A", "B", "C"), gs_name = c("S1", "S1", "S2"))
  }, .package = "msigdbr")
  out <- get_msigdbr_pathways(c("Hallmark", "GO:BP"))
  expect_named(out, c("Hallmark", "GO:BP"))
  expect_identical(out$Hallmark$S1, c("A", "B"))
  expect_identical(calls, list(c("H", ""), c("C5", "GO:BP")))
  expect_error(get_msigdbr_pathways("KEGG"), "Unknown GSEA collection label: KEGG")
})
