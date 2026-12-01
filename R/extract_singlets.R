#' Extract the singlets
#'
#' Filter the Seurat object to keep only the singlets identified using the HTO and removes features (genes) if necessary before recomputing the UMAP and t-SNE and identify cluster for different resolution (0.2 to 1).
#'
#' @inheritParams filter_cell_and_run_reduction
#' @param dims_to_use Principal components used for the UMAP and the neighbour graph. Default to `1:15`. `NULL` (or any non-numeric value) picks them from the PCA instead: the components whose standard deviation is above the median of all components' standard deviations.
#' @param feat_to_remove Names of features (genes) to remove. Can be used to remove genes located on gonosomes.
#' @param clusters_resolutions Numeric vectors of values superior to 0. Represent the resolutions to try for computing cells clusters.
#'
#' @returns A Seurat object
#' @export
#'
#' @examples
#' \dontrun{
#' # `non_negative` is the output of extract_non_negative_cells()
#' singlets <- extract_singlets(non_negative, clusters_resolutions = c(0.3, 0.6))
#' # Drop the Y-chromosome genes, and pick the PCs from the PCA:
#' singlets <- extract_singlets(non_negative, dims_to_use = NULL,
#'                              feat_to_remove = c("SRY", "UTY", "ZFY"))
#' }
extract_singlets <- function(obj = NULL,
                             dims_to_use = 1:15,
                             feat_to_remove = NULL,
                             clusters_resolutions = base::seq(from = 0.2, to = 1.5, by = 0.1),
                             default_seed = 1234) {
  if (is.null(obj)) {
    stop("obj must be a Seurat object")
  }
  if (is.null(clusters_resolutions) || !is.numeric(clusters_resolutions) || !all(clusters_resolutions > 0)) {
    stop("clusters_resolutions must be a numeric factor with values superior to 0.")
  }
  local_seed <- base::ifelse(targets::tar_active(), targets::tar_seed_get(), default_seed)
  # Subset singlet, set default assay and idents
  obj <- obj %>% base::subset(
    .$HTO_classification.global == "Singlet"
  )
  # Remove chr Y genes if feat_to_remove is valid.
  # UMAP were they are not removed show a difference between man and woman (see the report)
  if (!is.null(feat_to_remove) && is.character(feat_to_remove)) {
    to_keep <- dplyr::setdiff(unique(rownames(obj)), feat_to_remove)
    SeuratObject::DefaultAssay(obj) <- "HTO"
    obj[["RNA"]] <- base::subset(obj[["RNA"]], features = to_keep)
  }
  SeuratObject::DefaultAssay(obj) <- "RNA"
  SeuratObject::Idents(obj) <- "HTO_classification"
  # Remove metadata that are no longer needed
  obj@meta.data <- obj@meta.data %>%
    dplyr::select(-tidyselect::any_of(c(
      "RNA_snn_res.0.5",
      "SCT_snn_res.0.5",
      "seurat_clusters"
    )))
  # Recompute dimensions reductions and clusters
  obj <- obj %>%
    Seurat::SCTransform(
      vars.to.regress = "percent.mt",
      verbose = FALSE,
      vst.flavor = "v2",
      seed.use = local_seed
    ) %>%
    Seurat::RunPCA(
      seed.use = local_seed
    )
  if (is.null(dims_to_use) || !is.numeric(dims_to_use)) {
    pca_stdev <- SeuratObject::Stdev(obj, reduction = "pca")
    dims_to_use <- seq_len(max(which(pca_stdev > stats::median(pca_stdev))))
    message("dims_to_use is not set: using the PCs 1:", max(dims_to_use), ", whose standard deviation is above the median.")
  }
  obj <- obj %>%
    Seurat::RunUMAP(
      dims = dims_to_use,
      seed.use = local_seed
    ) %>%
    Seurat::FindNeighbors(
      reduction = "pca",
      dims = dims_to_use
    )
  # identify clusters with different resolutions
  for (k in clusters_resolutions) {
    obj <- obj %>%
      Seurat::FindClusters(
        resolution = k,
        algorithm = 4,
        cluster.name = paste0("clusters_", k),
        random.seed = abs(local_seed)
      )
  }
  return(obj)
}
