# A list of three comparisons, standing in for tar_read() of the run_dea()
# branches: `dea` (cluster 1, with DE genes), the same comparison in cluster 2
# with no gene passing the cutoff, and one that could not be tested.
dea_none <- dea
dea_none@comparison_name <- "CR::NR::2"
dea_none@cluster <- "2"
dea_none@de$single_cell$p_val_adj <- 1
dea_untested <- scitargets_dea(
  comparison_name = "CR::NR::3",
  group_by = "clinical_group", cluster_by = "cluster", cluster = "3",
  groups = c("CR", "NR"), group1 = "CR", group2 = "NR",
  levels = character(), pseudobulk_unit = character(),
  n_cells = data.frame(comparison_group = "CR", N = 2L),
  de = list(), go = list(), gsea = list(),
  de_params = list(), go_params = list(), gsea_params = list(),
  status = "not_computed",
  reason = "Not computed: at least one group has fewer than 3 cells."
)
comparisons <- list(dea, dea_none, dea_untested)
names(comparisons) <- vapply(comparisons, function(d) d@comparison_name, "")
