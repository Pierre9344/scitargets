test_that("local_homolog_table() reads the option, then the environment variable", {
  homologs <- withr::local_tempfile(fileext = ".rds")
  saveRDS(data.frame(), homologs)

  withr::local_options(scitargets.azimuth_homologs = NULL)
  withr::local_envvar(AZIMUTH_HOMOLOGS = "")
  expect_null(local_homolog_table())

  withr::with_envvar(c(AZIMUTH_HOMOLOGS = homologs), {
    expect_identical(local_homolog_table(), homologs)
  })
  withr::with_options(list(scitargets.azimuth_homologs = homologs), {
    expect_identical(local_homolog_table(), homologs)
  })
  withr::with_options(list(scitargets.azimuth_homologs = ""), {
    expect_null(local_homolog_table())
  })
  withr::with_options(list(scitargets.azimuth_homologs = file.path(tempdir(), "missing.rds")), {
    expect_null(local_homolog_table())
  })
})

test_that("local_pbmcref() needs the package and both reference files", {
  local_mocked_bindings(.has_pkg = function(pkg) FALSE)
  expect_null(local_pbmcref())
})

test_that("local_pbmcref() rejects a partial install and accepts a complete one", {
  dir <- withr::local_tempdir()
  local_mocked_bindings(.has_pkg = function(pkg) TRUE, .pbmcref_dir = function() dir)
  expect_null(local_pbmcref())
  file.create(file.path(dir, "ref.Rds"))
  expect_null(local_pbmcref())
  file.create(file.path(dir, "idx.annoy"))
  expect_identical(local_pbmcref(), dir)

  local_mocked_bindings(.pbmcref_dir = function() "")
  expect_null(local_pbmcref())
})

test_that(".pbmcref_dir() looks inside pbmcref.SeuratData", {
  expect_type(.pbmcref_dir(), "character")
})

test_that("with_local_homologs() runs the expression unchanged without a table", {
  expect_identical(with_local_homologs(NULL, 1 + 1), 2)
})

test_that("with_local_homologs() swaps ConvertGeneNames for the call and restores it", {
  skip_if_not_installed("Azimuth")
  local_mocked_bindings(
    ConvertGeneNames = function(object, reference.names, homolog.table) homolog.table,
    .package = "Azimuth"
  )
  before <- get("ConvertGeneNames", envir = asNamespace("Azimuth"))
  seen <- with_local_homologs("local.rds", {
    get("ConvertGeneNames", envir = asNamespace("Azimuth"))(
      object = NULL, reference.names = NULL, homolog.table = "https://url"
    )
  })
  expect_identical(seen, "local.rds")
  expect_identical(get("ConvertGeneNames", envir = asNamespace("Azimuth")), before)

  expect_error(with_local_homologs("local.rds", stop("boom")), "boom")
  expect_identical(get("ConvertGeneNames", envir = asNamespace("Azimuth")), before)
})

test_that("azimuth_annot_pbmc() passes the resolved reference to RunAzimuth", {
  skip_if_not_installed("Azimuth")
  local_mocked_bindings(
    RunAzimuth = function(query, reference, assay, ...) {
      query$used_reference <- reference
      query
    },
    .package = "Azimuth"
  )
  local_mocked_bindings(local_pbmcref = function() NULL, local_homolog_table = function() NULL)
  obj <- SeuratObject::pbmc_small
  out <- azimuth_annot_pbmc(obj)
  expect_identical(unique(out$used_reference), "pbmcref")
  out <- azimuth_annot_pbmc(obj, reference = "my/ref")
  expect_identical(unique(out$used_reference), "my/ref")
  expect_error(azimuth_annot_pbmc(NULL), "obj must be a Seurat object")
})
