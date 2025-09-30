#' Solve the 2D heat equation for a single time step.
#'
#' @param temp A numeric matrix with current temperatures.
#' @param spacing A numeric vector of length two giving the grid spacing in
#'   the row (y) and column (x) directions.
#' @param alpha Thermal diffusivity coefficient.
#' @param time_step The size of the time step.
#' @param out Optional matrix to store the result; if provided it must have the
#'   same dimensions as `temp`.
#'
#' @return A numeric matrix with the updated temperatures (same object as
#'   `out`, when that argument is supplied).
#' @export
solve_2d <- function(temp,
                     spacing = c(1, 1),
                     alpha = 1.0,
                     time_step = 1.0,
                     out = NULL) {
  stopifnot(is.matrix(temp))

  shape <- dim(temp)
  if (length(shape) != 2) {
    stop("temp must be a 2D matrix")
  }

  if (is.null(out)) {
    out <- matrix(0.0, nrow = shape[1], ncol = shape[2])
  } else {
    stopifnot(is.matrix(out))
    if (!all(dim(out) == shape)) {
      stop("out must have the same dimensions as temp")
    }
  }

  n_rows <- shape[1]
  n_cols <- shape[2]

  dy2 <- spacing[1]^2
  dx2 <- spacing[2]^2
  coeff <- alpha * time_step

  # Copy current values so boundary nodes remain consistent.
  out[,] <- temp

  if (n_rows >= 3 && n_cols >= 3) {
    for (i in 2:(n_rows - 1)) {
      for (j in 2:(n_cols - 1)) {
        laplacian <- (temp[i + 1, j] - 2 * temp[i, j] + temp[i - 1, j]) / dy2 +
          (temp[i, j + 1] - 2 * temp[i, j] + temp[i, j - 1]) / dx2
        out[i, j] <- temp[i, j] + coeff * laplacian
      }
    }
  }

  # Fixed boundary conditions (Dirichlet) remain zero.
  out[1, ] <- 0.0
  out[n_rows, ] <- 0.0
  out[, 1] <- 0.0
  out[, n_cols] <- 0.0
  out
}

HeatModel <- R6::R6Class(
  "HeatModel",
  public = list(
    shape = NULL,
    spacing = NULL,
    origin = NULL,
    alpha = NULL,
    time = NULL,
    time_step = NULL,
    temperature = NULL,
    next_temperature = NULL,

    initialize = function(shape = c(10L, 20L),
                          spacing = c(1.0, 1.0),
                          origin = c(0.0, 0.0),
                          alpha = 1.0,
                          temperature = NULL,
                          seed = NULL) {
      shape <- as.integer(shape)
      if (length(shape) != 2) {
        stop("shape must be a vector of length 2")
      }
      spacing <- as.numeric(spacing)
      if (length(spacing) != 2) {
        stop("spacing must be a vector of length 2")
      }
      origin <- as.numeric(origin)
      if (length(origin) != 2) {
        stop("origin must be a vector of length 2")
      }

      self$shape <- shape
      self$spacing <- spacing
      self$origin <- origin
      self$alpha <- alpha
      self$time <- 0.0
      self$time_step <- min(spacing)^2 / (4.0 * self$alpha)

      if (!is.null(seed)) {
        had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
        old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
        on.exit({
          if (had_seed) {
            assign(".Random.seed", old_seed, envir = .GlobalEnv)
          } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
            rm(list = ".Random.seed", envir = .GlobalEnv)
          }
        }, add = TRUE)
        set.seed(seed)
      }

      if (is.null(temperature)) {
        temp_values <- runif(prod(shape))
        self$temperature <- matrix(temp_values, nrow = shape[1], ncol = shape[2])
      } else {
        stopifnot(is.matrix(temperature))
        if (!all(dim(temperature) == shape)) {
          stop("temperature must have the same dimensions as shape")
        }
        self$temperature <- temperature
      }
      self$next_temperature <- matrix(0.0, nrow = shape[1], ncol = shape[2])
    },

    set_temperature = function(values) {
      stopifnot(is.matrix(values))
      if (!all(dim(values) == self$shape)) {
        stop("values must have the same dimensions as the model grid")
      }
      self$temperature[,] <- values
    },

    set_time_step = function(time_step) {
      self$time_step <- as.numeric(time_step)
    },

    advance_in_time = function() {
      solve_2d(
        temp = self$temperature,
        spacing = self$spacing,
        alpha = self$alpha,
        time_step = self$time_step,
        out = self$next_temperature
      )
      self$temperature[,] <- self$next_temperature
      self$time <- self$time + self$time_step
    }
  ),
  active = list(
    dims = function() {
      self$shape
    }
  )
)

#' Build a HeatModel from a YAML configuration file.
#'
#' @param path Path to a YAML file with keys `shape`, `spacing`, `origin`,
#'   `alpha`, and (optionally) `seed`.
#'
#' @return A new `HeatModel` instance.
#' @keywords internal
heat_model_from_yaml <- function(path) {
  config <- yaml::read_yaml(path)
  if (!is.list(config)) {
    stop("Configuration file must define a mapping")
  }
  config$shape <- as.integer(`%||%`(config$shape, c(10L, 20L)))
  config$spacing <- as.numeric(`%||%`(config$spacing, c(1, 1)))
  config$origin <- as.numeric(`%||%`(config$origin, c(0, 0)))
  config$alpha <- as.numeric(`%||%`(config$alpha, 1.0))

  args <- config[c("shape", "spacing", "origin", "alpha", "seed")]
  args <- args[!vapply(args, is.null, logical(1))]
  do.call(HeatModel$new, args)
}

`%||%` <- function(lhs, rhs) {
  if (is.null(lhs)) rhs else lhs
}
