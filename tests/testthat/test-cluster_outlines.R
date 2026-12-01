test_that("cluster_dimplot() outlines the clusters of a DimPlot", {
  skip_if_not_installed("ggclusteroutline")
  obj <- SeuratObject::pbmc_small
  p <- cluster_dimplot(obj, "RNA_snn_res.1", reduction = "tsne")
  expect_s3_class(p, "ggplot")
  layers <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
  expect_true(any(grepl("Outline|Cluster", layers, ignore.case = TRUE)) || length(p$layers) > 1L)
  expect_error(cluster_dimplot(obj, "RNA_snn_res.1", reduction = "tsne", label.size = 3),
               "Seurat's label arguments are not used")
})

test_that("add_cluster_outlines() adds the layer to a feature plot", {
  skip_if_not_installed("ggclusteroutline")
  p <- Seurat::FeaturePlot(SeuratObject::pbmc_small, "CD3E", reduction = "tsne")
  out <- add_cluster_outlines(p, "ident", label = FALSE)
  expect_gt(length(out$layers), length(p$layers))
  expect_error(add_cluster_outlines(p, c("a", "b")))
})

test_that("the outline helpers explain a missing ggclusteroutline", {
  local_mocked_bindings(.has_pkg = function(pkg) FALSE)
  expect_error(add_cluster_outlines(ggplot2::ggplot(), "x"), "Package 'ggclusteroutline' is required")
})
