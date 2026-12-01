# A fixed network in place of targets::tar_network(), which needs a project.
fake_network <- function() {
  list(
    vertices = data.frame(
      name = c("cellranger_output_run1", "seurat_obj_run1_raw", "seurat_obj_run2_raw",
               "markers_run1", "load_fun", "branches", "report", "an_object"),
      type = c("stem", "stem", "stem", "stem", "function", "pattern", "stem", "object"),
      description = c(NA, "raw object", NA, NA, NA, NA, NA, NA)
    ),
    edges = data.frame(
      from = c("cellranger_output_run1", "load_fun", "seurat_obj_run1_raw", "seurat_obj_run1_raw", "branches"),
      to = c("seurat_obj_run1_raw", "seurat_obj_run1_raw", "markers_run1", "report", "report")
    )
  )
}

test_that("tar_visnetwork_enhanced() styles and filters the pipeline graph", {
  local_mocked_bindings(tar_network = function(...) fake_network(), .package = "targets")
  w <- tar_visnetwork_enhanced()
  expect_s3_class(w, "visNetwork")
  nodes <- w$x$nodes
  expect_false("an_object" %in% nodes$id)
  expect_identical(nodes$shape[nodes$id == "load_fun"], "box")
  expect_identical(nodes$shape[nodes$id == "branches"], "hexagon")
  expect_identical(nodes$color[nodes$id == "cellranger_output_run1"], "#F4A261")
  expect_identical(nodes$title[nodes$id == "seurat_obj_run1_raw"], "stem: raw object")
  # the stem depending on both a stem and a function is redirected to the function
  expect_true(any(w$x$edges$from == "cellranger_output_run1" & w$x$edges$to == "load_fun"))

  no_report <- tar_visnetwork_enhanced(keep_report = FALSE, redirect_stem_to_function = FALSE)
  expect_false("report" %in% no_report$x$nodes$id)

  run1 <- tar_visnetwork_enhanced(dataset = "run1")
  expect_false("seurat_obj_run2_raw" %in% run1$x$nodes$id)
  expect_true("seurat_obj_run1_raw" %in% run1$x$nodes$id)
  expect_error(tar_visnetwork_enhanced(dataset = 1), "dataset must be a character variable")
})
