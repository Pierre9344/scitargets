create_quarto_yaml <- function(path) {
  template_path <- system.file("rstudio/templates/project/files", package = "scitargets")
  file.copy(
    from = file.path(template_path, c("_quarto.yml", "_targets.R", "style.css", "QMD")),
    to = path,
    recursive = TRUE,
    overwrite = TRUE
  )
  file.copy(
    from = file.path(template_path, "rprofile.txt"),
    to = file.path(path, ".Rprofile"),
    overwrite = TRUE
  )
}


create_scitargets_project <- function(path, overwrite = FALSE, ...) {
  if (!overwrite && dir.exists(path)) {
    stop("Directory already exists.")
  }
  dir.create(file.path(path, "data", "cellranger_output"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(path, "R"), recursive = TRUE, showWarnings = FALSE)
  create_quarto_yaml(path = path)
}
