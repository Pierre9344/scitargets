# Cell metadata for six patients in two clinical groups, standing in for
# seurat_obj@meta.data: one row per cell, with the patient, its clinical group
# and the cluster the cell was assigned to.
set.seed(1)
meta <- data.frame(
  patient_id = rep(sprintf("P%02d", 1:6), each = 50),
  clinical_group = rep(c("CR", "NR"), each = 150),
  cluster = sample(c("1", "2", "3"), 300, replace = TRUE, prob = c(5, 3, 2))
)
