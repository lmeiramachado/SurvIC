test_that("the synthetic cohort and its assessment data retain valid aligned intervals", {
  datasets <- new.env(parent = emptyenv())
  utils::data("bcSynthetic", "bcSyntheticTruth", package = "SurvIC", envir = datasets)
  observed <- datasets$bcSynthetic
  truth <- datasets$bcSyntheticTruth

  expect_identical(dim(observed), c(1000L, 12L))
  expect_identical(dim(truth), c(1000L, 3L))
  expect_identical(names(truth), c("id", "time", "hazard_ratio"))
  expect_identical(observed$id, sprintf("S%04d", seq_len(1000L)))
  expect_identical(truth$id, observed$id)
  expect_false(any(names(truth)[-1L] %in% names(observed)))
  expect_false(anyNA(observed))
  expect_true(all(is.finite(truth$time) & truth$time > 0))
  expect_true(all(is.finite(truth$hazard_ratio) & truth$hazard_ratio > 0))

  expect_identical(levels(observed$type), c("left", "interval", "right"))
  expect_identical(as.integer(table(observed$type)), c(11L, 356L, 633L))
  expect_identical(observed$left == -Inf, observed$type == "left")
  expect_identical(observed$right == Inf, observed$type == "right")
  expect_true(all(observed$left >= 0 | observed$left == -Inf))
  expect_true(all(observed$left < truth$time & truth$time <= observed$right))
  expect_true(all(observed$left[is.finite(observed$left)] %% 150 == 0))
  expect_true(all(observed$right[is.finite(observed$right)] %% 150 == 0))
})
