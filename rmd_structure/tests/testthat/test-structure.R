testthat::test_that("every step has editable parameters and syntactically valid chunks", {
  for (step in seq_len(13)) {
    definition <- step_definitions()[step, ]
    path <- file.path(architecture_root, paste0(definition$name, ".Rmd"))
    testthat::expect_true(file.exists(path))
    parameters <- test_parameters(step)
    testthat::expect_equal(parameters$seed, 1234L)
    testthat::expect_false(parameters$rebuild_data)
    testthat::expect_true(parameters$redraw_figures)
    testthat::expect_true(is.character(parameters$required_inputs))
    code <- knitr::purl(path, output = tempfile(fileext = ".R"), quiet = TRUE)
    testthat::expect_silent(parse(code))
  }
})

testthat::test_that("sourcing function libraries does not execute analysis", {
  directory <- tempfile("rmd-source-")
  dir.create(directory)
  before <- search()
  cwd <- getwd()
  paths <- c(file.path(architecture_root, "lib", "bootstrap.R"),
    list.files(file.path(architecture_root, "lib", "utils"), "\\.R$", full.names = TRUE),
    list.files(file.path(architecture_root, "lib", "steps"), "\\.R$", full.names = TRUE, recursive = TRUE))
  for (path in paths) {
    testthat::expect_silent(sys.source(path, new.env(parent = baseenv())))
  }
  testthat::expect_equal(search(), before)
  testthat::expect_equal(getwd(), cwd)
  testthat::expect_length(list.files(directory), 0L)
})

testthat::test_that("missing prerequisites fail clearly before creating outputs", {
  parameters <- test_parameters(2)
  context <- make_context(architecture_root, 2, parameters)
  testthat::expect_error(validate_step_inputs(context, parameters), "Missing inputs")
  testthat::expect_false(dir.exists(context$run_dir))
})

testthat::test_that("existing checkpoints support report-only and no-redraw execution", {
  parameters <- test_parameters(2)
  parameters$required_inputs <- "/missing/upstream"
  parameters$checkpoint_outputs <- tempfile(fileext = ".rds")
  saveRDS(1, parameters$checkpoint_outputs)
  parameters$redraw_figures <- FALSE
  context <- make_context(architecture_root, 2, parameters)
  result <- execute_step(context, parameters, quote(stop("not called")), "missing_package", quote(stop("not called")))
  testthat::expect_true(result$reused)
  testthat::expect_false(dir.exists(context$run_dir))
  parameters$execute_analysis <- FALSE
  parameters$redraw_figures <- TRUE
  testthat::expect_true(execute_step(context, parameters, quote(NULL), "missing_package", quote(NULL))$reused)
})
