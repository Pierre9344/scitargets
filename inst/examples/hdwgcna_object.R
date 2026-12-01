# A small object carrying a hand-made hdWGCNA experiment, standing in for a
# wgcna_<group> target: SeuratObject's pbmc_small with two modules (plus the
# unassigned grey genes), harmonised module eigengenes and a module-trait
# correlation, all set with hdWGCNA's own setters rather than computed.
set.seed(1)
obj <- SeuratObject::pbmc_small
obj$condition <- rep(c("CR", "NR"), length.out = ncol(obj))
obj <- hdWGCNA::SetActiveWGCNA(obj, "hdwgcna")
mod_genes <- rownames(obj)[1:30]
modules <- data.frame(
  gene_name = mod_genes,
  module = factor(
    rep(c("M1", "M2", "grey"), each = 10),
    levels = c("M1", "M2", "grey")
  ),
  color = rep(c("turquoise", "blue", "grey"), each = 10),
  kME_M1 = stats::runif(30),
  kME_M2 = stats::runif(30),
  kME_grey = stats::runif(30),
  row.names = mod_genes
)
obj <- hdWGCNA::SetModules(obj, modules)
mes <- as.data.frame(matrix(
  stats::rnorm(ncol(obj) * 3), ncol = 3,
  dimnames = list(colnames(obj), c("M1", "M2", "grey"))
))
obj <- hdWGCNA::SetMEs(obj, mes, harmonized = TRUE)
cor_m <- matrix(
  c(0.6, -0.6, -0.1, 0.1, 0.05, -0.05), nrow = 2,
  dimnames = list(c("is_CR", "is_NR"), c("M1", "M2", "grey"))
)
fdr_m <- matrix(c(0.001, 0.001, 0.4, 0.4, 0.9, 0.9), nrow = 2,
  dimnames = dimnames(cor_m))
obj <- hdWGCNA::SetModuleTraitCorrelation(obj, list(
  cor = list(all_cells = cor_m),
  pval = list(all_cells = fdr_m),
  fdr = list(all_cells = fdr_m)
))
