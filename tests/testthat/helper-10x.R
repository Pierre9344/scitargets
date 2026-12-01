# A synthetic Cell Ranger output (RNA + 4 hashtags) for the preprocessing tests:
# 450 cells in two expression populations; 80% singlets, 10% doublets and 10%
# negatives by hashtag. Written as a 10X directory so load_seurat_data_10X()
# reads it like the real thing.

write_mtx_gz <- function(m, path) {
  nz <- which(m != 0, arr.ind = TRUE)
  con <- gzfile(path, "w")
  on.exit(close(con))
  writeLines(c(
    "%%MatrixMarket matrix coordinate integer general", "%",
    paste(nrow(m), ncol(m), nrow(nz))
  ), con)
  writeLines(paste(nz[, 1], nz[, 2], m[nz]), con)
}

hto_truth <- function(n_cells = 450L) {
  withr::local_seed(7)
  cls <- rep("Singlet", n_cells)
  cls[seq(1, n_cells, by = 10)] <- "Doublet"
  cls[seq(5, n_cells, by = 10)] <- "Negative"
  names(cls) <- sprintf("CELL%03d-1", seq_len(n_cells))
  cls
}

make_10x_dir <- function(n_cells = 450L) {
  if (!is.null(.fixture_cache$tenx_dir) && dir.exists(.fixture_cache$tenx_dir)) {
    return(.fixture_cache$tenx_dir)
  }
  withr::local_seed(11)
  genes <- c(rownames(SeuratObject::pbmc_small), "MT-CO1", "MT-ND1")
  pop <- rep(c("A", "B"), length.out = n_cells)
  mu <- matrix(stats::rgamma(length(genes), 2, 0.5), length(genes), n_cells)
  mu[1:30, pop == "A"] <- mu[1:30, pop == "A"] * 6
  mu[31:60, pop == "B"] <- mu[31:60, pop == "B"] * 6
  mu[length(genes) - 0:1, ] <- 0.3
  rna <- matrix(stats::rpois(length(mu), mu), nrow = length(genes))

  truth <- hto_truth(n_cells)
  tags <- sample(1:4, n_cells, replace = TRUE)
  hto <- matrix(stats::rpois(4 * n_cells, 10), nrow = 4)
  for (j in seq_len(n_cells)) {
    if (truth[j] == "Singlet") hto[tags[j], j] <- stats::rpois(1, 400)
    if (truth[j] == "Doublet") hto[c(tags[j], tags[j] %% 4 + 1), j] <- stats::rpois(2, 400)
  }

  dir <- file.path(tempdir(), "scitargets_10x")
  dir.create(dir, showWarnings = FALSE)
  write_mtx_gz(rbind(rna, hto), file.path(dir, "matrix.mtx.gz"))
  feats <- data.frame(
    id = c(paste0("ENSG", seq_along(genes)), paste0("HTO", 1:4)),
    name = c(genes, paste0("HTO-", LETTERS[1:4])),
    type = c(rep("Gene Expression", length(genes)), rep("Antibody Capture", 4))
  )
  con <- gzfile(file.path(dir, "features.tsv.gz"), "w")
  utils::write.table(feats, con, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  close(con)
  con <- gzfile(file.path(dir, "barcodes.tsv.gz"), "w")
  writeLines(names(truth), con)
  close(con)
  .fixture_cache$tenx_dir <- dir
  dir
}
