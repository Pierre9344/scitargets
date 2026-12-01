# A small scitargets_dea object built by hand, standing in for the output of
# run_dea(): synthetic single-cell results for 200 genes, one GO table (BP,
# up-regulated genes) and one GSEA collection.
set.seed(1)
genes <- paste0("GENE", seq_len(200))
p <- stats::runif(200)^4
de <- data.frame(
  Gene = genes,
  avg_log2FC = stats::rnorm(200),
  p_val = p,
  p_val_adj = stats::p.adjust(p, method = "BH"),
  pct.1 = stats::runif(200),
  pct.2 = stats::runif(200)
)
go_terms <- data.frame(
  GO.ID = sprintf("GO:%07d", 1:4),
  Term = c(
    "T cell activation", "cytokine production",
    "cell migration", "apoptotic process"
  ),
  Annotated = c(120L, 90L, 150L, 200L),
  Significant = c(12L, 8L, 7L, 6L),
  Expected = c(4.1, 3.2, 5.0, 6.8),
  pval = c(1e-5, 4e-4, 0.01, 0.2),
  adjpval = c(4e-5, 8e-4, 0.013, 0.2),
  Enrichment = c(2.9, 2.5, 1.4, 0.9),
  Genes = c("GENE1, GENE2", "GENE3", "GENE4, GENE5", "GENE6")
)
go_bp_up <- list(
  status = "computed",
  reason = NULL,
  res.table = go_terms,
  plot_data = transform(
    go_terms,
    Term_wrapped = Term, neg_log10_adjpval = -log10(adjpval)
  ),
  params = list(p_adj_cutoff = 0.05),
  foreground_genes = genes[1:20],
  background_genes = genes
)
gsea_hallmark <- list(
  collection = "Hallmark",
  res.table = data.frame(
    pathway = c(
      "HALLMARK_INTERFERON_GAMMA_RESPONSE",
      "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
      "HALLMARK_E2F_TARGETS"
    ),
    pval = c(1e-4, 0.002, 0.03),
    padj = c(5e-4, 0.006, 0.05),
    NES = c(2.1, 1.7, -1.5),
    size = c(150L, 180L, 190L),
    leadingEdge = c("GENE1, GENE7", "GENE2, GENE9", "GENE11")
  ),
  params = list(padj_cutoff = 0.05, top_nodes = 20L)
)
dea <- scitargets_dea(
  comparison_name = "CR::NR::1",
  group_by = "clinical_group", cluster_by = "cluster", cluster = "1",
  groups = c("CR", "NR"), group1 = "CR", group2 = "NR",
  levels = "single_cell", pseudobulk_unit = "patient_id",
  n_cells = data.frame(comparison_group = c("CR", "NR"), N = c(150L, 170L)),
  de = list(single_cell = de),
  go = list(single_cell = list(up = list(BP = go_bp_up))),
  gsea = list(single_cell = list(Hallmark = gsea_hallmark)),
  de_params = list(), go_params = list(top_nodes = 20L),
  gsea_params = list(top_nodes = 20L),
  status = "computed", reason = NA_character_
)
