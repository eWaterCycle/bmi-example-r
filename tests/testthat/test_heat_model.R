test_that("solve_2d matches expected stencil", {
  temp <- matrix(0, nrow = 3, ncol = 3)
  temp[2, 2] <- 1
  result <- solve_2d(temp, spacing = c(1, 1), alpha = 0.25, time_step = 1.0)
  expected <- matrix(
    c(0, 0, 0,
      0, 0.5, 0,
      0, 0, 0),
    nrow = 3, byrow = TRUE
  )
  expect_equal(result, expected)
})

test_that("HeatModel advance updates time and temperature", {
  model <- HeatModel$new(shape = c(4, 4), spacing = c(1, 1), alpha = 1)
  start_temp <- model$temperature
  start_time <- model$time
  model$advance_in_time()
  expect_false(isTRUE(all.equal(model$temperature, start_temp)))
  expect_gt(model$time, start_time)
})

test_that("HeatModel can be built from YAML", {
  cfg <- system.file("extdata", "heat.yaml", package = "bmi.example.heat")
  model <- heat_model_from_yaml(cfg)
  expect_equal(model$shape, c(6L, 8L))
  expect_equal(model$spacing, c(1, 1))
  expect_equal(model$origin, c(0, 0))
  expect_equal(model$alpha, 1.0)
})
