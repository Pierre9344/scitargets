local_cellranger_project <- function(env = parent.frame()) {
  dir <- withr::local_tempdir(.local_envir = env)
  dir.create(file.path(dir, "data", "cellranger_output", "run_1"), recursive = TRUE)
  withr::local_dir(dir, .local_envir = env)
  dir
}

test_that("tar_demultiplex_hto() validates the run and the filters", {
  local_cellranger_project()
  expect_error(tar_demultiplex_hto(), "valid path .* 1")
  expect_error(tar_demultiplex_hto(run_path = file.path(tempdir(), "elsewhere")), "valid path .* 2")
  expect_error(tar_demultiplex_hto(run_path = "run_9"), "valid path .* 3")
  ok <- list(run_path = "run_1")
  expect_error(do.call(tar_demultiplex_hto, c(ok, run_id = 1)), "run_id must be a character")
  expect_error(do.call(tar_demultiplex_hto, c(ok, project_id = 1)), "project_id must be a character")
  expect_error(do.call(tar_demultiplex_hto, c(ok, min_genes_detected = 0)), "min_genes_detected must be")
  expect_error(do.call(tar_demultiplex_hto, c(ok, max_genes_detected = "a")), "max_genes_detected must be")
  expect_error(do.call(tar_demultiplex_hto, c(ok, mt_percent_cutoff = -1)), "mt_percent_cutoff")
  expect_error(do.call(tar_demultiplex_hto, c(ok, singlets_feat_to_remove = 1)), "singlets_feat_to_remove must be")
  expect_error(do.call(tar_demultiplex_hto, c(ok, singlets_clusters_to_use = 1)), "singlets_clusters_to_use must be")
  expect_error(do.call(tar_demultiplex_hto, c(ok, deployment = "cloud")))
})

test_that("tar_demultiplex_hto() defines the demultiplexing steps", {
  local_cellranger_project()
  steps <- tar_demultiplex_hto(run_id = "run_1", project_id = "P", run_path = "run_1")
  expect_identical(target_names(steps), c(
    "parameters_run_1", "cellranger_output_run_1", "seurat_obj_run_1_raw",
    "seurat_obj_run_1_filter", "seurat_obj_run_1_hto_demux",
    "seurat_obj_run_1_non_neg", "seurat_obj_run_1_singlets"
  ))
  expect_identical(get_target(steps, "seurat_obj_run_1_raw")$settings$deployment, "main")
  params <- run_command(get_target(steps, "parameters_run_1"))
  expect_identical(params$run, "run_1")
  expect_identical(run_command(get_target(steps, "cellranger_output_run_1")),
                   "./data/cellranger_output/run_1/")
})

test_that("tar_demultiplex_hto() adds the feature removal and the marker steps", {
  local_cellranger_project()
  with_markers <- tar_demultiplex_hto(run_id = "run_1", run_path = "run_1",
                                      singlets_clusters_to_use = "clusters_0.6")
  expect_true("markers_run_1" %in% target_names(with_markers))
  removed <- tar_demultiplex_hto(run_id = "run_1", run_path = "run_1",
                                 singlets_feat_to_remove = "chrY_genes",
                                 singlets_clusters_to_use = "clusters_0.6",
                                 deployment = "worker", controller = "big")
  nm <- target_names(removed)
  expect_true(all(c("seurat_obj_run_1_feat_removed_singlets", "markers_run_1") %in% nm))
  filt <- get_target(removed, "seurat_obj_run_1_filter")
  expect_identical(filt$settings$deployment, "worker")
  expect_identical(filt$settings$resources$crew$controller, "big")
})

test_that("the generated commands call the package functions in order", {
  local_cellranger_project()
  calls <- character()
  local_mocked_bindings(
    load_seurat_data_10X = function(path, id) { calls <<- c(calls, "load"); "raw" },
    filter_cell_and_run_reduction = function(obj, ...) { calls <<- c(calls, "filter"); obj },
    demultiplex_cell = function(obj) { calls <<- c(calls, "demux"); obj },
    extract_non_negative_cells = function(obj) { calls <<- c(calls, "non_neg"); obj },
    extract_singlets = function(obj, ...) { calls <<- c(calls, "singlets"); obj },
    azimuth_annot_pbmc = function(obj) { calls <<- c(calls, "azimuth"); obj }
  )
  steps <- tar_demultiplex_hto(run_id = "run_1", run_path = "run_1", run_azimuth = TRUE,
                               singlets_feat_to_remove = "feats")
  expect_identical(run_command(get_target(steps, "seurat_obj_run_1_raw"), cellranger_output_run_1 = "p"), "raw")
  run_command(get_target(steps, "seurat_obj_run_1_filter"), seurat_obj_run_1_raw = "raw")
  run_command(get_target(steps, "seurat_obj_run_1_hto_demux"), seurat_obj_run_1_filter = "raw")
  run_command(get_target(steps, "seurat_obj_run_1_non_neg"), seurat_obj_run_1_hto_demux = "raw")
  # azimuth runs on the feature-removed singlets only
  run_command(get_target(steps, "seurat_obj_run_1_singlets"), seurat_obj_run_1_non_neg = "raw")
  run_command(get_target(steps, "seurat_obj_run_1_feat_removed_singlets"),
              seurat_obj_run_1_singlets = "raw", feats = "SRY")
  expect_identical(calls, c("load", "filter", "demux", "non_neg", "singlets", "singlets", "azimuth"))

  plain <- tar_demultiplex_hto(run_id = "run_1", run_path = "run_1", run_azimuth = TRUE)
  calls <- character()
  run_command(get_target(plain, "seurat_obj_run_1_singlets"), seurat_obj_run_1_non_neg = "raw")
  expect_identical(calls, c("singlets", "azimuth"))
})
