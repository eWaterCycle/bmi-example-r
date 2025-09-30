test_that("BMI initializes default model", {
  bmi <- BmiHeat$new()
  bmi$bmi_initialize()
  on.exit(bmi$bmi_finalize(), add = TRUE)

  temps <- bmi$get_value_ptr("plate_surface__temperature")
  expect_equal(dim(temps), c(10, 20))
  expect_true(all(temps >= 0))
  expect_true(all(temps <= 1))
  expect_equal(bmi$get_component_name(), "The 2D Heat Equation")
})

test_that("BMI get_value returns copy", {
  bmi <- BmiHeat$new()
  bmi$bmi_initialize()
  on.exit(bmi$bmi_finalize(), add = TRUE)

  first <- bmi$get_value("plate_surface__temperature")
  second <- bmi$get_value("plate_surface__temperature")
  expect_equal(first, second)
  expect_false(identical(first, second))
})

test_that("BMI pointer reflects updates", {
  bmi <- BmiHeat$new()
  bmi$bmi_initialize()
  on.exit(bmi$bmi_finalize(), add = TRUE)

  ptr <- bmi$get_value_ptr("plate_surface__temperature")
  before <- as.vector(ptr)
  bmi$update()
  after <- as.vector(ptr)
  expect_true(identical(ptr, bmi$get_value_ptr("plate_surface__temperature")))
  expect_false(isTRUE(all.equal(before, after)))
})

test_that("BMI metadata is consistent", {
  bmi <- BmiHeat$new()
  bmi$bmi_initialize(system.file("extdata", "heat.yaml", package = "bmi.example.heat"))
  on.exit(bmi$bmi_finalize(), add = TRUE)

  expect_equal(bmi$get_input_item_count(), 1)
  expect_equal(bmi$get_output_item_count(), 1)
  expect_equal(bmi$get_input_var_names(), "plate_surface__temperature")
  expect_equal(bmi$get_output_var_names(), "plate_surface__temperature")
  expect_equal(bmi$get_var_units("plate_surface__temperature"), "K")

  grid_id <- bmi$get_var_grid("plate_surface__temperature")
  expect_equal(grid_id, 0)
  expect_equal(bmi$get_grid_rank(grid_id), 2)
  expect_equal(bmi$get_grid_size(grid_id), 48)
  expect_equal(bmi$get_grid_shape(grid_id), c(6, 8))
  expect_equal(bmi$get_grid_spacing(grid_id), c(1, 1))
  expect_equal(bmi$get_grid_origin(grid_id), c(0, 0))
  expect_equal(bmi$get_grid_type(grid_id), "uniform_rectilinear")
})

test_that("BMI value setters work", {
  bmi <- BmiHeat$new()
  bmi$bmi_initialize()
  on.exit(bmi$bmi_finalize(), add = TRUE)

  grid_id <- bmi$get_var_grid("plate_surface__temperature")
  n <- bmi$get_grid_size(grid_id)
  new_values <- rep(5, n)
  bmi$set_value("plate_surface__temperature", new_values)
  expect_equal(bmi$get_value("plate_surface__temperature"), new_values)

  indices <- c(1, 5, 10)
  bmi$set_value_at_indices("plate_surface__temperature", indices, c(3, 4, 5))
  ptr <- bmi$get_value_ptr("plate_surface__temperature")
  flat <- as.vector(ptr)
  expect_equal(flat[indices], c(3, 4, 5))
})

test_that("BMI update_until advances to requested time", {
  bmi <- BmiHeat$new()
  bmi$bmi_initialize()
  on.exit(bmi$bmi_finalize(), add = TRUE)

  dt <- bmi$get_time_step()
  bmi$update_until(4 * dt)
  expect_equal(bmi$get_current_time(), 4 * dt)
})
