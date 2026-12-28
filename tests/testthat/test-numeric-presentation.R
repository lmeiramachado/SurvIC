test_that("decimal labels retain nonzero values and distinguish near endpoints", {
  x <- c(0, .12500, .12345678, 4e-18, NA, Inf, -Inf)
  before <- serialize(x, NULL)
  expect_identical(.survic_number(x, 5), c("0", "0.125", "0.12346", "4e-18", NA, "Inf", "-Inf"))
  expect_identical(serialize(x, NULL), before)
  ends <- .survic_bound_display(.5, .5 + .Machine$double.eps, 5)
  expect_true(ends$lower != ends$upper)
  expect_match(ends$upper, "e-01$")
  expect_identical(.survic_distinct(c(1,1,1.3), 5), c("1","1","1.3"))
  expect_identical(.survic_lr_p_display(c(0, NA, 0, 3e-80), c(2100, NA, Inf, 10), 5),
                   c(paste0("exp(", .survic_number(pchisq(2100, 1, lower.tail = FALSE, log.p = TRUE), 5), ")"),
                     NA, "0", "3e-80"))
})

test_that("printing regression predictions preserves exact stored results", {
  tab <- .survic_prediction(data.frame(profile_index = 1L, time = 2, survival = pi / 10))
  before <- serialize(tab, NULL)
  expect_output(print(tab), "0[.]31416")
  expect_output(print(tab, digits = 2), "0[.]31")
  expect_identical(serialize(tab, NULL), before)
  expect_identical(tab$survival, pi / 10)
})
