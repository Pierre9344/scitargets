test_that("seurat_file_formats() lists the extensions both readers agree on", {
  expect_identical(seurat_file_formats(), c("qs2", "qs", "rds", "rdata", "rda"))
})

test_that("as_seurat() returns a Seurat object unchanged", {
  obj <- SeuratObject::pbmc_small
  expect_identical(as_seurat(obj), obj)
})

test_that("save_seurat() and as_seurat() round-trip every format", {
  obj <- SeuratObject::pbmc_small
  dir <- withr::local_tempdir()
  for (ext in c("rds", "RData", "rda", "qs2", "qs")) {
    if (ext %in% c("qs2", "qs")) skip_if_not_installed("qs2")
    path <- file.path(dir, "sub", paste0("obj.", ext))
    expect_invisible(out <- save_seurat(obj, path))
    expect_identical(out, path)
    back <- as_seurat(path)
    expect_s4_class(back, "Seurat")
    expect_identical(dim(back), dim(obj))
  }
})

test_that("as_seurat() rejects inputs that are not a single usable path", {
  expect_error(as_seurat(1), "got numeric")
  expect_error(as_seurat(c("a", "b")), "of length 2")
  expect_error(as_seurat(NA_character_), "the file path is NA")
  expect_error(as_seurat(""), "an empty string")
  expect_error(as_seurat(file.path(tempdir(), "nope.rds")), "no file at")
})

test_that("as_seurat() rejects unknown extensions, several objects and non-Seurat content", {
  dir <- withr::local_tempdir()
  txt <- file.path(dir, "obj.txt")
  writeLines("x", txt)
  expect_error(as_seurat(txt), "do not know how to read 'obj.txt'")

  two <- file.path(dir, "two.RData")
  a <- 1
  b <- 2
  save(a, b, file = two)
  expect_error(as_seurat(two), "holds 2 objects \\(a, b\\)")

  df <- file.path(dir, "df.rds")
  saveRDS(data.frame(x = 1), df)
  expect_error(as_seurat(df), "holds an object of class data.frame")
})

test_that("as_seurat() and save_seurat() explain a missing qs2", {
  local_mocked_bindings(.has_pkg = function(pkg) FALSE)
  dir <- withr::local_tempdir()
  path <- file.path(dir, "obj.qs2")
  file.create(path)
  expect_error(as_seurat(path), "needs the qs2 package")
  expect_error(save_seurat(SeuratObject::pbmc_small, path), "needs the qs2 package")
})

test_that("save_seurat() validates its inputs", {
  obj <- SeuratObject::pbmc_small
  expect_error(save_seurat(data.frame(), "x.rds"), "must be a Seurat object")
  expect_error(save_seurat(obj, c("a.rds", "b.rds")), "single non-empty file path")
  expect_error(save_seurat(obj, NA_character_), "single non-empty file path")
  expect_error(save_seurat(obj, ""), "single non-empty file path")
  expect_error(save_seurat(obj, file.path(tempdir(), "x.txt")), "do not know how to write")
})
