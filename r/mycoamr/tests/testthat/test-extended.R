test_that("panel_species exposes one species per registered Python panel", {
  skip_if_not(reticulate::py_available(initialize = TRUE))
  species <- panel_species()
  expect_true(is.character(species))
  expect_true("Candida albicans" %in% species)
  # The count comes from the Python registry rather than a literal. This
  # test previously hardcoded 4 and broke the moment a fifth panel was
  # added on the Python side, which is a failure of the test and not of
  # the package. Asking Python for the registry size keeps the parity
  # claim without duplicating the key-to-species mapping here, so the
  # check still fails if R drops or doubles a panel.
  panels <- reticulate::import("mycoamr.panels", delay_load = TRUE)
  expect_length(species, length(reticulate::py_to_r(panels$PANELS)))
  expect_identical(anyDuplicated(species), 0L)
  expect_true(all(nzchar(species)))
})

test_that("panel_genes returns the species panel and errors when absent", {
  skip_if_not(reticulate::py_available(initialize = TRUE))
  genes <- panel_genes("Candida albicans")
  expect_true(is.character(genes))
  expect_true("ERG11" %in% genes)
  expect_true("ERG251" %in% genes)
  expect_error(panel_genes("Nopeus absentus"), "no panel")
  expect_error(panel_genes(""), "non-empty")
})

test_that("zygosity_presets exposes the Python preset fields", {
  skip_if_not(reticulate::py_available(initialize = TRUE))
  presets <- zygosity_presets()
  expect_true(is.list(presets))
  expect_true("scott2025-calling" %in% names(presets))
  expect_true("scott2025-counting" %in% names(presets))
  calling <- presets[["scott2025-calling"]]
  expect_equal(calling$het_min, 0.15)
  expect_equal(calling$het_max, 0.85)
})

test_that("annotate_calls_df binds calls into a data frame", {
  vcf <- system.file("extdata", "parity", "parity.vcf", package = "mycoamr")
  database <- system.file("extdata", "parity", "parity.tsv", package = "mycoamr")
  calls <- annotate_calls_df(
    vcf, species = "Candida albicans",
    database_path = database, sample = "PARITY"
  )
  expect_true(is.data.frame(calls))
  expect_true(nrow(calls) >= 1L)
  expect_true("gene" %in% names(calls))
  expect_true("zygosity" %in% names(calls))
  expect_true("ERG11" %in% calls$gene)
})
