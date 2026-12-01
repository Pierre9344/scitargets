# Shared fixtures. The small objects come from the files under inst/examples/
# that the help pages use, so the examples and the tests exercise the same data.

# GO needs topGO attached, not just loaded: it builds GOBPTerm & co. in its
# .onAttach (see .compute_topgo_result()). A pipeline attaches it through
# tar_option_set(packages = ); the tests that run GO call this instead.
attach_topgo <- function() {
  skip_if_not_installed("topGO")
  skip_if_not_installed("org.Hs.eg.db")
  # suppressWarnings(): "package ... was built under R version ..." notices
  suppressWarnings(suppressPackageStartupMessages(
    require("topGO", character.only = TRUE, quietly = TRUE)
  ))
}

example_env <- function(...) {
  env <- new.env(parent = asNamespace("scitargets"))
  for (f in c(...)) {
    sys.source(system.file("examples", f, package = "scitargets"), envir = env)
  }
  env
}

example_dea <- function() {
  example_env("scitargets_dea_object.R")$dea
}

example_comparisons <- function() {
  example_env("scitargets_dea_object.R", "scitargets_dea_list.R")$comparisons
}

example_meta <- function() {
  example_env("clinical_meta.R")$meta
}

# hdWGCNA warns about its own clashing imports when its namespace loads; those
# warnings are not ours, so load it quietly (or skip when it is missing).
load_hdwgcna <- function() {
  if (!suppressWarnings(requireNamespace("hdWGCNA", quietly = TRUE))) {
    testthat::skip("hdWGCNA is not installed")
  }
}

example_hdwgcna_obj <- function() {
  load_hdwgcna()
  suppressWarnings(example_env("hdwgcna_object.R")$obj)
}

# Modify an S7 object's properties in one call (validated once at the end).
set_props <- function(x, ...) {
  S7::set_props(x, ...)
}

# A scitargets_dea with both levels, a pseudobulk PCA (one outlier) and GO
# results for two ontologies, built from the example object.
example_dea_two_levels <- function() {
  dea <- example_dea()
  pb <- dea@de$single_cell
  pb$stat <- pb$avg_log2FC * 3
  pb$avg_log2FC_shrink <- pb$avg_log2FC / 2
  attr(pb, "lfcShrink_method") <- "apeglm"
  coords <- data.frame(
    sample = paste0("s", 1:7),
    unit = c("g01", "P02", "P03", "P04", "P05", "P06", "P07"),
    group = c("CR", "CR", "CR", "NR", "NR", "NR", "IR"),
    comparison_role = c("CR", "CR", "CR", "NR", "NR", "NR", "other"),
    n_cells = c(30L, 25L, 40L, 35L, 20L, 15L, 50L),
    PC1 = c(-2, -1.5, -1, 1, 1.5, 6, 0),
    PC2 = c(0.5, -0.5, 0, 0.2, -0.2, 3, 1),
    outlier = c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, FALSE)
  )
  go_bp_up <- dea@go$single_cell$up$BP
  go_mf_down <- go_bp_up
  go_mf_down$reason <- "No GO terms passed the adjusted p-value threshold."
  go_mf_down$res.table$adjpval <- 1
  go_mf_down$plot_data$adjpval <- 1
  go <- list(
    up = list(BP = go_bp_up, MF = go_bp_up),
    down = list(BP = NULL, MF = go_mf_down),
    all = list(BP = go_bp_up)
  )
  set_props(dea,
    levels = c("single_cell", "pseudobulk"),
    de = list(single_cell = dea@de$single_cell, pseudobulk = pb),
    go = list(single_cell = go, pseudobulk = go),
    gsea = list(single_cell = dea@gsea$single_cell, pseudobulk = dea@gsea$single_cell),
    pca = list(pseudobulk = list(
      status = "computed", coords = coords,
      var_explained = c(PC1 = 0.6, PC2 = 0.2)
    )),
    go_params = list(ontology = c("BP", "MF"), top_nodes = 20L),
    de_params = list(
      pb_lfc_shrink = TRUE, pb_lfc_shrink_method = "apeglm",
      pb_remove_outliers = TRUE, min_replicates = 3L,
      pseudobulk_unit = "patient_id", pb_test = "Wald"
    )
  )
}

# Synthetic counts on 230 real gene symbols (those of pbmc_small, so GO can
# annotate them): six patients, three per clinical group, two clusters, with
# genes 1-20 up in CR and genes 21-40 up in NR. Built once per test session.
.fixture_cache <- new.env()
make_dea_seurat <- function() {
  if (!is.null(.fixture_cache$dea_seurat)) {
    return(.fixture_cache$dea_seurat)
  }
  withr::local_seed(42)
  genes <- rownames(SeuratObject::pbmc_small)
  n_per_patient <- 40L
  patients <- sprintf("P%02d", 1:6)
  patient <- rep(patients, each = n_per_patient)
  group <- ifelse(patient %in% patients[1:3], "CR", "NR")
  n_cells <- length(patient)
  base_mu <- stats::rgamma(length(genes), shape = 2, rate = 0.4)
  mu <- matrix(base_mu, nrow = length(genes), ncol = n_cells)
  mu[1:20, group == "CR"] <- mu[1:20, group == "CR"] * 4
  mu[21:40, group == "NR"] <- mu[21:40, group == "NR"] * 4
  counts <- matrix(
    stats::rnbinom(length(mu), mu = mu, size = 5),
    nrow = length(genes),
    dimnames = list(genes, paste0("cell", seq_len(n_cells)))
  )
  obj <- SeuratObject::CreateSeuratObject(counts = SeuratObject::as.sparse(counts))
  obj$patient_id <- patient
  obj$clinical_group <- group
  obj$cluster <- rep(c("1", "2"), length.out = n_cells)
  obj$batch <- ifelse(patient %in% c("P01", "P04"), "b1", "b2")
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  .fixture_cache$dea_seurat <- obj
  obj
}

# Small named gene sets over the fixture genes, in place of an msigdbr query.
test_pathways <- function() {
  genes <- rownames(SeuratObject::pbmc_small)
  list(
    Hallmark = list(
      UP_IN_CR = genes[1:20],
      UP_IN_NR = genes[21:40],
      BACKGROUND = genes[100:140]
    )
  )
}
