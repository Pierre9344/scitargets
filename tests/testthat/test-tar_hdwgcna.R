hd_args <- function(...) {
  utils::modifyList(list(
    group = c("MAIT", "CD8 TEM"), input_obj = "seurat_obj",
    clustering_col = "celltype", patient_col = "patient_id", prep_path = NULL
  ), list(...))
}
hd <- function(...) do.call(tar_hdwgcna, hd_args(...))

test_that("tar_hdwgcna() validates its arguments", {
  expect_error(hd(name_suffix = 1), "`name_suffix` must be a single string")
  expect_error(hd(delete_tom = NA), "`delete_tom` must be a single TRUE/FALSE")
  expect_error(hd(group = character()), "`group` must be a non-empty character")
  expect_error(hd(create_prep = "yes"), "`create_prep` must be a single TRUE/FALSE")
  expect_error(hd(run_enrichr = NA), "`run_enrichr` must be a single TRUE/FALSE")
  expect_error(hd(module_gene_list = 1), "`module_gene_list` must be a single TRUE/FALSE")
  expect_error(hd(enrichr_dbs = character()), "`enrichr_dbs` must be a non-empty")
  expect_error(hd(enrichr_modules = "dmes"), "`trait_col` \\(and `trait_groups`\\) must be set")
  expect_error(hd(enrichr_corr_cutoff = 0), "`enrichr_corr_cutoff` must be a single number")
  expect_error(hd(enrichr_dme_cutoff = 2), "`enrichr_dme_cutoff` must be a single number")
  expect_error(hd(module_table_file = c("a.xlsx", "b.xlsx")), "a single non-empty string")
  expect_error(hd(module_table_file = "out.csv"), "does not end in '.xlsx'")
  expect_error(hd(input_obj = NULL), "`input_obj` must be set")
  expect_error(hd(prep_path = c("a.qs2", "b.qs2")), "`prep_path` must be NULL or a single")
  expect_error(hd(prep_path = "out/prep.txt"), "must end in one of .qs2")
  expect_error(hd(clustering_col = ""), "`clustering_col` must be set")
  expect_error(hd(patient_col = NULL), "`patient_col` must be set")
  expect_error(hd(trait_col = c("a", "b")), "`trait_col` must be NULL or a single")
  expect_error(hd(trait_col = "cond", trait_groups = "CR"), "at least two levels")
})

test_that("tar_hdwgcna() defines one prep plus the per-group steps", {
  steps <- hd()
  expect_identical(target_names(steps), c(
    "wgcna_prep",
    "wgcna_mait_powertest", "wgcna_mait_soft_power", "wgcna_mait", "wgcna_mait_enrichr",
    "wgcna_mait_modgenes", "wgcna_mait_modscore",
    "wgcna_cd8_tem_powertest", "wgcna_cd8_tem_soft_power", "wgcna_cd8_tem",
    "wgcna_cd8_tem_enrichr", "wgcna_cd8_tem_modgenes", "wgcna_cd8_tem_modscore",
    "wgcna_module_gene_list"
  ))
  prep <- get_target(steps, "wgcna_prep")
  expect_true(all(c("WGCNA", "hdWGCNA") %in% prep$command$packages))
  expect_false(any(grepl("library(", deparse(prep$command$expr), fixed = TRUE)))

  full <- hd(trait_col = "cond", trait_groups = c("CR", "NR"), enrichr_modules = "both",
             module_table_file = "out/modules.xlsx", deployment = "worker", controller = "small",
             prep_path = "out/prep.qs2")
  nm <- target_names(full)
  expect_true(all(c("wgcna_mait_dmes", "wgcna_mait_modcomp", "wgcna_module_composition") %in% nm))
  expect_identical(get_target(full, "wgcna_prep")$settings$format, "file")
  dmes <- get_target(full, "wgcna_mait_dmes")
  expect_identical(dmes$settings$deployment, "worker")
  expect_identical(dmes$settings$resources$crew$controller, "small")

  lean <- hd(create_prep = FALSE, input_obj = NULL, run_enrichr = FALSE, module_gene_list = FALSE)
  expect_false(any(c("wgcna_prep", "wgcna_module_gene_list", "wgcna_mait_enrichr") %in% target_names(lean)))
})

test_that("tar_hdwgcna() suffixes every name when given several clustering columns", {
  steps <- hd(
    group = list("1", c("1", "2")),
    clustering_col = c(`0.3` = "clusters_0.3", `0.6` = "clusters_0.6"),
    prep_path = "out/prep.qs2", module_table_file = "out/mods.xlsx",
    tom_outdir = "./out/tom/"
  )
  nm <- target_names(steps)
  expect_true(all(c("wgcna_prep_0.3", "wgcna_1_0.3", "wgcna_prep_0.6", "wgcna_2_0.6",
                    "wgcna_module_composition_0.6") %in% nm))
  prep <- get_target(steps, "wgcna_prep_0.6")
  expect_true(any(grepl("out/prep_0.6.qs2", deparse(prep$command$expr), fixed = TRUE)))
  net <- get_target(steps, "wgcna_1_0.3")
  expect_true(any(grepl("./out/tom/0.3", deparse(net$command$expr), fixed = TRUE)))

  unnamed <- hd(group = "1", clustering_col = c("clusters_0.3", "Azimuth L2"))
  expect_true(all(c("wgcna_prep_clusters_0.3", "wgcna_prep_azimuth_l2") %in% target_names(unnamed)))
  one_named <- hd(group = "1", clustering_col = c(`0.6` = "clusters_0.6"))
  expect_true("wgcna_prep_0.6" %in% target_names(one_named))

  expect_error(hd(clustering_col = c("a", "b"), name_suffix = "_x"), "cannot be combined")
  expect_error(hd(clustering_col = c(A = "x1", a = "x2")), "distinct target-name suffixes")
  expect_error(hd(group = list("1", "2", "3"), clustering_col = c("a", "b")), "one element per `clustering_col`")
})

test_that(".hdwgcna_suffix() and .hdwgcna_suffix_path() build names and paths", {
  expect_identical(.hdwgcna_suffix("CD8 TEM"), "cd8_tem")
  expect_identical(.hdwgcna_suffix("_MAIT_"), "mait")
  expect_identical(.hdwgcna_suffix_path("out/prep.qs2", "_0.3"), "out/prep_0.3.qs2")
  expect_null(.hdwgcna_suffix_path(NULL, "_0.3"))
  expect_identical(.hdwgcna_suffix_path("out/prep.qs2", ""), "out/prep.qs2")
})

test_that("hdwgcna_prep_is_valid() checks the file step by step", {
  load_hdwgcna()
  expect_false(hdwgcna_prep_is_valid(NA_character_))
  expect_false(hdwgcna_prep_is_valid(c("a", "b")))
  expect_message(expect_false(hdwgcna_prep_is_valid(file.path(tempdir(), "none.rds"))), "no file at")
  empty <- withr::local_tempfile(fileext = ".rds")
  file.create(empty)
  expect_message(expect_false(hdwgcna_prep_is_valid(empty)), "is empty")
  junk <- withr::local_tempfile(fileext = ".txt")
  writeLines("x", junk)
  expect_message(expect_false(hdwgcna_prep_is_valid(junk)), "could not read")
  plain <- save_seurat(SeuratObject::pbmc_small, withr::local_tempfile(fileext = ".rds"))
  expect_message(expect_false(hdwgcna_prep_is_valid(plain)), "no 'hdwgcna' hdWGCNA experiment")

  obj <- example_hdwgcna_obj()
  no_meta <- save_seurat(obj, withr::local_tempfile(fileext = ".rds"))
  expect_message(expect_false(hdwgcna_prep_is_valid(no_meta)), "has no metacell object")
  with_meta <- hdWGCNA::SetMetacellObject(obj, SeuratObject::pbmc_small)
  ok <- save_seurat(with_meta, withr::local_tempfile(fileext = ".rds"))
  expect_true(hdwgcna_prep_is_valid(ok))
})

test_that("the prep command builds, caches and reuses the prepared object", {
  load_hdwgcna()
  local_mocked_bindings(enableWGCNAThreads = function(...) invisible(NULL), .package = "WGCNA")
  local_mocked_bindings(JoinLayers = identity_mock, .package = "SeuratObject")
  local_mocked_bindings(
    SetupForWGCNA = identity_mock, MetacellsByGroups = identity_mock,
    NormalizeMetacells = identity_mock, ScaleMetacells = identity_mock,
    RunPCAMetacells = identity_mock, RunHarmonyMetacells = identity_mock,
    RunUMAPMetacells = identity_mock, .package = "hdWGCNA"
  )
  pbmc <- SeuratObject::pbmc_small
  in_store <- get_target(hd(), "wgcna_prep")
  expect_s4_class(run_command(in_store, seurat_obj = pbmc), "Seurat")

  path <- file.path(withr::local_tempdir(), "prep.rds")
  on_disk <- get_target(hd(prep_path = path), "wgcna_prep")
  local_mocked_bindings(hdwgcna_prep_is_valid = function(path, wgcna_name) FALSE)
  expect_message(out <- run_command(on_disk, seurat_obj = pbmc), "building the prepared object")
  expect_identical(out, path)
  expect_true(file.exists(path))
  local_mocked_bindings(hdwgcna_prep_is_valid = function(path, wgcna_name) TRUE)
  expect_message(run_command(on_disk, seurat_obj = pbmc), "reusing the prepared object")
})

test_that("the power test picks the lowest power over the threshold, else the highest", {
  load_hdwgcna()
  table_pass <- data.frame(Power = 1:4, SFT.R.sq = c(0.2, 0.85, 0.9, 0.9))
  table_fail <- data.frame(Power = 1:4, SFT.R.sq = c(0.2, 0.3, 0.4, 0.5))
  current <- table_pass
  local_mocked_bindings(SetDatExpr = identity_mock, TestSoftPowers = identity_mock,
                        GetPowerTable = function(...) current, .package = "hdWGCNA")
  steps <- hd()
  pt <- run_command(get_target(steps, "wgcna_mait_powertest"), wgcna_prep = SeuratObject::pbmc_small)
  expect_identical(pt$soft_power, 2L)
  expect_true(pt$reached_threshold)
  expect_identical(run_command(get_target(steps, "wgcna_mait_soft_power"), wgcna_mait_powertest = pt), 2L)
  current <- table_fail
  pt <- run_command(get_target(steps, "wgcna_mait_powertest"), wgcna_prep = SeuratObject::pbmc_small)
  expect_identical(pt$soft_power, 4L)
  expect_false(pt$reached_threshold)
})

test_that("the network command builds modules, deletes the TOM and adds trait indicators", {
  obj <- example_hdwgcna_obj()
  tom_dir <- withr::local_tempdir()
  local_mocked_bindings(enableWGCNAThreads = function(...) invisible(NULL), .package = "WGCNA")
  local_mocked_bindings(
    SetDatExpr = identity_mock,
    ConstructNetwork = function(obj, soft_power, tom_name, tom_outdir, overwrite_tom) {
      writeLines("tom", file.path(tom_outdir, paste0(tom_name, "_TOM.rda")))
      writeLines("blk", file.path(tom_outdir, paste0(tom_name, "_block.1.rda")))
      obj
    },
    ModuleEigengenes = identity_mock, ModuleConnectivity = identity_mock,
    ResetModuleNames = identity_mock,
    ModuleTraitCorrelation = function(obj, traits, ...) { obj$traits_used <- toString(traits); obj },
    .package = "hdWGCNA"
  )
  steps <- hd(trait_col = "condition", trait_groups = c("CR", "NR"), tom_outdir = tom_dir)
  net <- get_target(steps, "wgcna_mait")
  expect_message(out <- run_command(net, wgcna_prep = obj, wgcna_mait_soft_power = 6),
                 "removed 2 TOM file")
  expect_length(list.files(tom_dir), 0L)
  expect_identical(unique(out$traits_used), "is_CR, is_NR")
  expect_equal(sum(out$is_CR), sum(obj$condition == "CR"))

  kept <- get_target(hd(tom_outdir = tom_dir, delete_tom = FALSE), "wgcna_mait")
  run_command(kept, wgcna_prep = obj, wgcna_mait_soft_power = 6)
  expect_length(list.files(tom_dir), 2L)
  unlink(list.files(tom_dir, full.names = TRUE))
  no_files <- get_target(hd(tom_outdir = tom_dir), "wgcna_mait")
  local_mocked_bindings(ConstructNetwork = function(obj, ...) obj, .package = "hdWGCNA")
  expect_no_message(run_command(no_files, wgcna_prep = obj, wgcna_mait_soft_power = 6))
})

test_that("the DME command stacks every pairwise comparison and skips failures", {
  obj <- example_hdwgcna_obj()
  obj$celltype <- "MAIT"
  # 20 CR, 40 NR, 20 IR cells, so the mock can tell the comparisons apart
  obj$condition <- rep(c("CR", "NR", "NR", "IR"), length.out = ncol(obj))
  local_mocked_bindings(FindDMEs = function(obj, barcodes1, barcodes2, ...) {
    if (length(barcodes1) == sum(obj$condition == "NR")) stop("too few")
    if (length(barcodes2) == sum(obj$condition == "IR") && length(barcodes1) == sum(obj$condition == "CR")) {
      return(data.frame())
    }
    data.frame(avg_log2FC = c(0.5, -0.2), p_val_adj = c(0.01, 0.5), row.names = c("M1", "M2"))
  }, .package = "hdWGCNA")
  steps <- hd(trait_col = "condition", trait_groups = c("CR", "NR", "IR"))
  expect_warning(
    dmes <- run_command(get_target(steps, "wgcna_mait_dmes"), wgcna_mait = obj),
    "FindDMEs failed for NR vs IR"
  )
  expect_identical(unique(dmes$comparison), "CR vs NR")
  expect_identical(dmes$module, c("M1", "M2"))
})

test_that("the Enrichr command restricts the modules and stacks the databases", {
  obj <- example_hdwgcna_obj()
  seen_levels <- NULL
  local_mocked_bindings(
    RunEnrichr = function(obj, dbs, max_genes) {
      if (dbs == "BAD_DB") stop("unreachable")
      seen_levels <<- levels(hdWGCNA::GetModules(obj)$module)
      obj
    },
    GetEnrichrTable = function(obj) data.frame(db = "GO", module = "M1", Term = "t"),
    .package = "hdWGCNA"
  )
  dmes <- data.frame(module = c("M2", "M1"), p_val_adj = c(0.01, NA))

  both <- hd(trait_col = "condition", trait_groups = c("CR", "NR"), enrichr_modules = "both",
             enrichr_dbs = c("GO", "BAD_DB"))
  expect_warning(
    tab <- run_command(get_target(both, "wgcna_mait_enrichr"), wgcna_mait = obj, wgcna_mait_dmes = dmes),
    "RunEnrichr failed for BAD_DB"
  )
  expect_identical(nrow(tab), 1L)
  expect_identical(seen_levels, c("M1", "M2", "grey"))

  dme_only <- hd(trait_col = "condition", trait_groups = c("CR", "NR"), enrichr_modules = "dmes",
                 enrichr_dbs = "GO")
  run_command(get_target(dme_only, "wgcna_mait_enrichr"), wgcna_mait = obj, wgcna_mait_dmes = dmes)
  expect_identical(seen_levels, c("M2", "grey"))

  corr <- hd(trait_col = "condition", trait_groups = c("CR", "NR"), enrichr_modules = "correlated",
             enrichr_corr_cutoff = 1e-6, enrichr_dbs = "GO")
  expect_warning(
    empty <- run_command(get_target(corr, "wgcna_mait_enrichr"), wgcna_mait = obj),
    "No modules selected"
  )
  expect_identical(empty, data.frame())

  all_mods <- hd(enrichr_dbs = "GO")
  run_command(get_target(all_mods, "wgcna_mait_enrichr"), wgcna_mait = obj)
  expect_identical(seen_levels, c("M1", "M2", "grey"))
})

test_that("the module tables, gene lists and scores are assembled from the network", {
  obj <- example_hdwgcna_obj()
  out_file <- file.path(withr::local_tempdir(), "sub", "modules.xlsx")
  steps <- hd(trait_col = "condition", trait_groups = c("CR", "NR"), module_table_file = out_file)
  comp <- run_command(get_target(steps, "wgcna_mait_modcomp"), wgcna_mait = obj)
  expect_named(comp, c("module", "color", "gene", "kME"))
  genes <- run_command(get_target(steps, "wgcna_mait_modgenes"), wgcna_mait = obj)
  expect_named(genes, c("M1", "M2"))
  path <- run_command(get_target(steps, "wgcna_module_composition"),
                      wgcna_mait_modcomp = comp, wgcna_cd8_tem_modcomp = comp)
  expect_identical(path, out_file)
  expect_identical(unname(openxlsx2::wb_get_sheet_names(openxlsx2::wb_load(path))), c("MAIT", "CD8 TEM"))
  nested <- run_command(get_target(steps, "wgcna_module_gene_list"),
                        wgcna_mait_modgenes = genes, wgcna_cd8_tem_modgenes = genes)
  expect_named(nested, c("MAIT", "CD8 TEM"))

  local_mocked_bindings(hdwgcna_module_scores = function(obj, ...) list(...))
  sc <- run_command(get_target(steps, "wgcna_mait_modscore"), wgcna_mait = obj)
  expect_identical(sc$trait_col, "condition")
  expect_identical(sc$clustering_col, "celltype")
})
