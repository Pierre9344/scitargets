# The demultiplexing chain on the synthetic 10X run (helper-10x.R), then the
# fallback branches of demultiplex_cell() with HTODemux / MULTIseqDemux mocked.

quiet <- function(expr) suppressWarnings(suppressMessages(expr))

# Each step of the chain, computed once per test session.
pp_step <- function(step) {
  key <- paste0("pp_", step)
  if (!is.null(.fixture_cache[[key]])) {
    return(.fixture_cache[[key]])
  }
  out <- switch(step,
    raw = load_seurat_data_10X(path = make_10x_dir(), id = "TEST"),
    filtered = quiet(filter_cell_and_run_reduction(pp_step("raw"),
      min_nFeature_RNA = 10, cutoff_percent_mt = 50)),
    demux = quiet(demultiplex_cell(pp_step("filtered"))),
    non_neg = quiet(extract_non_negative_cells(pp_step("demux")))
  )
  .fixture_cache[[key]] <- out
  out
}

hto_object <- function() {
  truth <- hto_truth(60L)
  counts <- matrix(stats::rpois(4 * 60, 50), nrow = 4,
                   dimnames = list(paste0("HTO-", LETTERS[1:4]), names(truth)))
  counts[, 1:3] <- 0L
  counts[1, 1:3] <- 1L
  counts <- SeuratObject::as.sparse(counts)
  obj <- SeuratObject::CreateSeuratObject(counts = counts, assay = "RNA")
  obj[["HTO"]] <- SeuratObject::CreateAssayObject(counts = counts)
  obj
}

test_that("the argument checks fail early", {
  expect_error(load_seurat_data_10X(path = file.path(tempdir(), "nope")), "`path` argument is not valid")
  expect_error(filter_cell_and_run_reduction(NULL), "obj must be a Seurat object")
  expect_error(demultiplex_cell(NULL), "obj must be a Seurat object")
  expect_error(demultiplex_cell(SeuratObject::pbmc_small), "assay named 'HTO'")
  expect_error(demultiplex_cell(hto_object(), default_seed = "a"), "default_seed must be numeric")
  expect_error(extract_non_negative_cells(NULL), "obj must be a Seurat object")
  expect_error(extract_non_negative_cells(SeuratObject::pbmc_small), "hto_ident must be part")
  expect_error(extract_singlets(NULL), "obj must be a Seurat object")
  expect_error(extract_singlets(SeuratObject::pbmc_small, clusters_resolutions = NULL), "clusters_resolutions must be")
  expect_error(extract_singlets(SeuratObject::pbmc_small, clusters_resolutions = -1), "clusters_resolutions must be")
})

test_that("load, filter, demultiplex and extract run end to end", {
  skip_on_cran()
  raw <- pp_step("raw")
  expect_identical(sort(SeuratObject::Assays(raw)), c("HTO", "RNA"))
  expect_true("percent.mt" %in% colnames(raw[[]]))

  filtered <- pp_step("filtered")
  expect_true(all(c("pca", "umap", "tsne") %in% SeuratObject::Reductions(filtered)))
  expect_false("seurat_clusters" %in% colnames(filtered[[]]))

  demux <- pp_step("demux")
  expect_true(all(c("HTO_classification.global", "HTO_classification") %in% colnames(demux[[]])))

  non_neg <- pp_step("non_neg")
  expect_false("Negative" %in% non_neg$HTO_classification.global)
  expect_true("tsne" %in% SeuratObject::Reductions(non_neg))

  singlets <- quiet(extract_singlets(non_neg, dims_to_use = 1:5, clusters_resolutions = c(0.3, 0.6)))
  expect_true(all(singlets$HTO_classification.global == "Singlet"))
  expect_true(all(c("clusters_0.3", "clusters_0.6") %in% colnames(singlets[[]])))

  expect_message(
    trimmed <- suppressWarnings(extract_singlets(non_neg, dims_to_use = NULL,
      feat_to_remove = c("MT-CO1", "MT-ND1"), clusters_resolutions = 0.5)),
    "dims_to_use is not set"
  )
  expect_false("MT-CO1" %in% rownames(trimmed[["RNA"]]))
})

test_that("the PC selection stops without a PCA and falls back to every PC when all are equal", {
  skip_on_cran()
  local_mocked_bindings(Stdev = function(...) numeric(), .package = "SeuratObject")
  expect_error(quiet(filter_cell_and_run_reduction(pp_step("raw"), min_nFeature_RNA = 10,
                                                   cutoff_percent_mt = 50)),
               "No PCA standard deviations found")
  expect_error(quiet(extract_non_negative_cells(pp_step("demux"))), "No PCA standard deviations found")

  local_mocked_bindings(Stdev = function(...) rep(1, 5), .package = "SeuratObject")
  expect_message(
    suppressWarnings(extract_non_negative_cells(pp_step("demux"))),
    "PC to use \\(1:5\\)"
  )
  expect_message(
    suppressWarnings(filter_cell_and_run_reduction(pp_step("raw"), min_nFeature_RNA = 10,
                                                   cutoff_percent_mt = 50)),
    "PC to use \\(1:5\\)"
  )
})

# --- demultiplex_cell() fallbacks with mocked demultiplexers ------------------

# Classify a (sub)set of cells as the truth says, except that a re-run on a
# subset turns half of it into singlets.
mock_classify <- function(object, prefix) {
  truth <- hto_truth(60L)[colnames(object)]
  if (ncol(object) < 40L) truth[seq(1, length(truth), by = 2)] <- "Singlet"
  object[[paste0(prefix, "_classification.global")]] <- factor(truth)
  object[[paste0(prefix, "_classification")]] <- ifelse(truth == "Singlet", "HTO-A", truth)
  object
}

test_that("demultiplex_cell() re-demultiplexes the negatives and the doublets", {
  local_mocked_bindings(HTODemux = function(object, ...) {
    object <- mock_classify(object, "HTO")
    SeuratObject::Idents(object) <- "HTO_classification.global"
    object
  }, .package = "Seurat")
  expect_message(out <- demultiplex_cell(hto_object()), "Negatives represent more than 5%")
  expect_true(sum(out$HTO_classification.global == "Singlet") > sum(hto_truth(60L) == "Singlet"))
})

test_that("demultiplex_cell() retries without low-count cells, then falls back to MULTIseqDemux", {
  n_calls <- 0L
  local_mocked_bindings(
    HTODemux = function(object, ...) {
      n_calls <<- n_calls + 1L
      # 1: first try fails; 2: the retry on the full object works;
      # 3+: the second pass on the negatives fails -> MULTIseqDemux
      if (n_calls != 2L) stop("HTODemux mock failure")
      object <- mock_classify(object, "HTO")
      SeuratObject::Idents(object) <- "HTO_classification.global"
      object
    },
    MULTIseqDemux = function(object, ...) {
      object <- mock_classify(object, "MULTI")
      ids <- as.character(object$MULTI_classification.global)
      ids[ids == "Singlet"] <- "HTO-A"
      object$MULTI_ID <- factor(ids)
      object$MULTI_classification <- ids
      SeuratObject::Idents(object) <- "MULTI_ID"
      object
    },
    .package = "Seurat"
  )
  expect_message(
    expect_output(out <- demultiplex_cell(hto_object()), "Double Demux Negative"),
    "Second demultiplexing try failed"
  )
  expect_true("hash.ID" %in% colnames(out[[]]))
  expect_false("MULTI_ID" %in% colnames(out[[]]))
  expect_true(all(c("Singlet", "Negative", "Doublet") %in% out$HTO_classification.global))
})

test_that("demultiplex_cell() runs the retry's own second pass when it works", {
  n_calls <- 0L
  local_mocked_bindings(HTODemux = function(object, ...) {
    n_calls <<- n_calls + 1L
    if (n_calls == 1L) stop("HTODemux mock failure")
    object <- mock_classify(object, "HTO")
    SeuratObject::Idents(object) <- "HTO_classification.global"
    object
  }, .package = "Seurat")
  expect_message(out <- demultiplex_cell(hto_object()), "Number of cells excluded: 3")
  expect_equal(ncol(out), 57)
  expect_true("HTO_classification.global" %in% colnames(out[[]]))
  expect_gt(n_calls, 2L)
})
