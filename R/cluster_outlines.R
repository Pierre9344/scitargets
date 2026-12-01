# Cluster outlines on 2-D embeddings ------------------------------------------
#
# Every UMAP coloured by clusters in the report templates gets the same
# treatment: the cluster territories outlined in black by
# ggclusteroutline::geom_cluster_outline(), with the cluster IDs placed inside
# those territories rather than at each cluster's median. These two helpers
# keep that in one place so a report does not repeat the layer settings.
#
# ggclusteroutline is only on GitHub, so it is a Suggests (with a Remotes
# entry) and checked at call time.

.require_ggclusteroutline <- function() {
  if (!.has_pkg("ggclusteroutline")) {
    stop(
      "Package 'ggclusteroutline' is required for the cluster outlines. Install it with ",
      "remotes::install_github(\"nbatada/ggclusteroutline\", upgrade = \"never\").",
      call. = FALSE
    )
  }
}

#' Outline the clusters of a 2-D embedding plot
#'
#' Adds [ggclusteroutline::geom_cluster_outline()] to an existing ggplot of a
#' 2-D embedding (a Seurat `DimPlot()` or `FeaturePlot()`, or any scatterplot):
#' each cluster's territory, the region where its cells are locally most
#' abundant, is outlined and, by default, labelled with the cluster ID. The
#' point colours are left alone, so the plot can still show gene expression.
#'
#' The x and y scales are replaced by plain continuous scales so an outline can
#' extend past the outermost cells (Seurat's feature plots otherwise clip it).
#' A dispersed cluster can legitimately have no territory: it then gets neither
#' an outline nor a label, although its cells stay visible.
#'
#' @param p A ggplot, or a single-plot patchwork as returned by
#'   `Seurat::DimPlot()` / `Seurat::FeaturePlot()`.
#' @param cluster_col Name of the column of the plot's data holding the
#'   cluster of each point (for a `DimPlot()` grouped by a metadata column, that
#'   column's name; for a `FeaturePlot()`, `"ident"` or a column added to
#'   `p$data`).
#' @param label `TRUE` (default) to label each territory with its cluster ID,
#'   `FALSE` for outlines alone, `"only"` for labels without outlines.
#' @param colour,linewidth Outline colour and width.
#' @param ... Passed to [ggclusteroutline::geom_cluster_outline()], e.g.
#'   `clusters` to outline only some clusters, or `method`.
#' @returns The plot with the outline layer added.
#' @examplesIf requireNamespace("ggclusteroutline", quietly = TRUE)
#' obj <- SeuratObject::pbmc_small
#' # A feature plot keeps its expression colours; its `ident` column holds the
#' # active identities, here the clusters.
#' p <- Seurat::FeaturePlot(obj, "CD3E", reduction = "tsne")
#' add_cluster_outlines(p, "ident")
#' @export
add_cluster_outlines <- function(p, cluster_col, label = TRUE,
                                 colour = "black", linewidth = 0.6, ...) {
  .require_ggclusteroutline()
  stopifnot(is.character(cluster_col), length(cluster_col) == 1L, nzchar(cluster_col))
  # Replacing Seurat's scales prints "Scale for x is already present" into the
  # report; the replacement is intended, so the message is silenced.
  suppressMessages(
    p +
      ggplot2::scale_x_continuous() +
      ggplot2::scale_y_continuous() +
      ggclusteroutline::geom_cluster_outline(
        ggplot2::aes(group = .data[[cluster_col]]),
        colour = colour, linewidth = linewidth, label = label, ...
      )
  )
}

#' UMAP coloured by cluster, with outlined and labelled cluster territories
#'
#' A `Seurat::DimPlot()` grouped by a cluster column, drawn without Seurat's own
#' labels, with [add_cluster_outlines()] outlining each cluster's territory and
#' placing its ID inside it. Use it for every embedding whose colours are
#' clusters; plots coloured by other variables (sample, HTO classification)
#' should stay plain `DimPlot()`s, since intermixed groups have no territory.
#'
#' @param object A Seurat object.
#' @param cluster_col Metadata column holding the clusters (e.g. `"clusters_0.6"`).
#' @param reduction Embedding to draw (default `"umap"`).
#' @param label,colour,linewidth Passed to [add_cluster_outlines()].
#' @param ... Passed to `Seurat::DimPlot()` (e.g. `split.by`, `ncol`,
#'   `pt.size`). Do not pass `label`: Seurat's labels would duplicate the
#'   territory labels.
#' @returns A ggplot.
#' @examplesIf requireNamespace("ggclusteroutline", quietly = TRUE)
#' cluster_dimplot(SeuratObject::pbmc_small, "RNA_snn_res.1", reduction = "tsne")
#' @export
cluster_dimplot <- function(object, cluster_col, reduction = "umap",
                            label = TRUE, colour = "black", linewidth = 0.6, ...) {
  dots <- list(...)
  if (any(c("label", "label.box", "label.size", "repel") %in% names(dots))) {
    stop("cluster_dimplot(): Seurat's label arguments are not used; the cluster IDs are ",
         "placed by the outline layer (see `label`).", call. = FALSE)
  }
  p <- Seurat::DimPlot(
    object, group.by = cluster_col, reduction = reduction,
    label = FALSE, combine = FALSE, ...
  )[[1]]
  add_cluster_outlines(p, cluster_col, label = label, colour = colour, linewidth = linewidth)
}
