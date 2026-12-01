tree_meta <- function() {
  data.frame(
    clusters_0.2 = c("0", "0", "1", "1", "2", "2"),
    clusters_0.4 = c("0", "1", "1", "2", "3", "3"),
    clusters_0.6 = c("0", "1", "2", "2", "3", "4"),
    other = c("a", "a", "b", "b", "c", NA)
  )
}

test_that("plot_resolution_tree() builds a tree from a data.frame or a Seurat object", {
  p <- plot_resolution_tree(tree_meta())
  expect_s3_class(p, "ggraph")
  obj <- SeuratObject::pbmc_small
  expect_s3_class(plot_resolution_tree(obj, prefix = "RNA_snn_res."), "ggraph")
  for (nl in c("n", "cluster")) {
    expect_s3_class(plot_resolution_tree(tree_meta(), node_label = nl, proportion = "parent"), "ggraph")
  }
})

test_that("plot_resolution_tree() matches the requested resolutions several ways", {
  meta <- tree_meta()
  expect_s3_class(plot_resolution_tree(meta, resolutions = c("0.6", "clusters_0.2")), "ggraph")
  expect_s3_class(plot_resolution_tree(meta, resolutions = c(0.20, 0.40)), "ggraph")
  meta$clusters_x <- meta$clusters_0.2
  expect_s3_class(plot_resolution_tree(meta, resolutions = c("x", "0.4")), "ggraph")
  expect_error(plot_resolution_tree(meta, resolutions = c("0.2", "9")), "Could not match resolution '9'")
  # "0.20" is no column name, but numerically the one resolution 0.2
  expect_s3_class(plot_resolution_tree(tree_meta(), resolutions = c("0.20", "0.4")), "ggraph")
  meta2 <- tree_meta()
  meta2$clusters_.2 <- meta2$clusters_0.2
  # "0.20" matches no name, and as a number both clusters_.2 and clusters_0.2
  expect_error(plot_resolution_tree(meta2, resolutions = c("0.4", "0.20")), "Could not match resolution")
})

test_that("plot_resolution_tree() accepts explicit columns", {
  meta <- tree_meta()
  expect_s3_class(plot_resolution_tree(meta, clusters_name = c("clusters_0.2", "other")), "ggraph")
  expect_error(plot_resolution_tree(meta, clusters_name = c("clusters_0.2", "nope")), "not found in meta.data: nope")
})

test_that("plot_resolution_tree() interpolates the palette past eight resolutions", {
  set.seed(1)
  meta <- as.data.frame(stats::setNames(
    lapply(1:9, function(i) as.character(sample(0:i, 30, replace = TRUE))),
    paste0("clusters_", 1:9)
  ))
  expect_s3_class(plot_resolution_tree(meta), "ggraph")
})

test_that("plot_resolution_tree() rejects inputs it cannot build a tree from", {
  expect_error(plot_resolution_tree(list()), "must be a Seurat object or a dataframe")
  expect_error(plot_resolution_tree(tree_meta(), prefix = "res_"), "No columns found")
  expect_error(plot_resolution_tree(tree_meta()[, 1, drop = FALSE]), "at least two clustering columns")
  empty <- data.frame(clusters_1 = NA_character_, clusters_2 = NA_character_)
  expect_error(plot_resolution_tree(empty), "No valid nodes")
  disjoint <- data.frame(clusters_1 = c("a", NA), clusters_2 = c(NA, "b"))
  expect_error(plot_resolution_tree(disjoint), "No edges could be constructed")
})
