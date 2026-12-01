test_that("target-name helpers build the names the factories use", {
  expect_identical(seurat_obj_target_name("run1", "raw"), "seurat_obj_run1_raw")
  expect_identical(markers_target_name("run1"), "markers_run1")
})

test_that("%||% falls back only on NULL", {
  expect_identical(NULL %||% 2, 2)
  expect_identical(1 %||% 2, 1)
  expect_identical(NA %||% 2, NA)
})

test_that(".has_pkg() reports installed and missing packages", {
  expect_true(.has_pkg("stats"))
  expect_false(.has_pkg("a.package.that.does.not.exist"))
})

test_that(".scitargets_dt2_tbl() builds a DT2 widget and can drop columns", {
  w <- .scitargets_dt2_tbl(data.frame(a = 1:3, b = letters[1:3]), drop_cols = "b")
  expect_s3_class(w, "htmlwidget")
  w2 <- .scitargets_dt2_tbl(data.frame(a = 1:3))
  expect_s3_class(w2, "htmlwidget")
})

test_that("create_scitargets_project() lays out a project from the template", {
  dir <- file.path(withr::local_tempdir(), "proj")
  create_scitargets_project(dir)
  expect_true(dir.exists(file.path(dir, "data", "cellranger_output")))
  expect_true(dir.exists(file.path(dir, "R")))
  expect_true(file.exists(file.path(dir, "_targets.R")))
  expect_true(file.exists(file.path(dir, ".Rprofile")))
  expect_error(create_scitargets_project(dir), "Directory already exists")
  expect_no_error(create_scitargets_project(dir, overwrite = TRUE))
})
