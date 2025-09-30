#' BMI wrapper for the Heat model.
#'
#' @export
BmiHeat <- R6::R6Class(
  "BmiHeat",
  inherit = bmi::AbstractBmi,
  private = list(
    model = NULL,
    values = list(),
    var_units = list(),
    var_loc = list(),
    grids = list(),
    grid_type = list(),
    input_var_names = c("plate_surface__temperature"),
    output_var_names = c("plate_surface__temperature"),
    component_name = "The 2D Heat Equation",
    start_time = 0.0,
    end_time = Inf,
    time_units = "s",

    ensure_initialized = function() {
      if (is.null(private$model)) {
        stop("Model has not been initialized", call. = FALSE)
      }
    },

    as_grid_id = function(grid_id) {
      as.character(grid_id)
    },

    load_model = function(config_file) {
      if (is.null(config_file)) {
        HeatModel$new()
      } else if (is.character(config_file) && length(config_file) == 1) {
        heat_model_from_yaml(config_file)
      } else if (is.list(config_file)) {
        do.call(HeatModel$new, config_file)
      } else {
        stop("Unsupported configuration object", call. = FALSE)
      }
    }
  ),
  public = list(
    initialize = function() {
      private$model <- NULL
      private$values <- list()
      private$var_units <- list()
      private$var_loc <- list()
      private$grids <- list()
      private$grid_type <- list()
    },

    bmi_initialize = function(config_file = NULL) {
      private$model <- private$load_model(config_file)
      private$values <- list(plate_surface__temperature = private$model$temperature)
      private$var_units <- list(plate_surface__temperature = "K")
      private$var_loc <- list(plate_surface__temperature = "node")
      private$grids <- list(`0` = c("plate_surface__temperature"))
      private$grid_type <- list(`0` = "uniform_rectilinear")
      invisible(NULL)
    },

    update = function() {
      private$ensure_initialized()
      private$model$advance_in_time()
      invisible(NULL)
    },

    update_frac = function(time_frac) {
      private$ensure_initialized()
      stopifnot(length(time_frac) == 1, is.finite(time_frac))
      if (time_frac < 0) {
        stop("time_frac must be non-negative", call. = FALSE)
      }
      original <- private$model$time_step
      on.exit(private$model$set_time_step(original), add = TRUE)
      private$model$set_time_step(original * time_frac)
      self$update()
      invisible(NULL)
    },

    update_until = function(time) {
      private$ensure_initialized()
      stopifnot(length(time) == 1, is.finite(time))
      current <- self$get_current_time()
      if (time < current) {
        stop("Target time must be >= current time", call. = FALSE)
      }
      dt <- self$get_time_step()
      n_steps <- (time - current) / dt
      full_steps <- floor(n_steps)
      for (i in seq_len(full_steps)) {
        self$update()
      }
      fractional <- n_steps - full_steps
      if (fractional > 0) {
        self$update_frac(fractional)
      }
      invisible(NULL)
    },

    bmi_finalize = function() {
      private$model <- NULL
      private$values <- list()
      invisible(NULL)
    },

    get_component_name = function() {
      private$component_name
    },

    get_input_item_count = function() {
      length(private$input_var_names)
    },

    get_output_item_count = function() {
      length(private$output_var_names)
    },

    get_input_var_names = function() {
      private$input_var_names
    },

    get_output_var_names = function() {
      private$output_var_names
    },

    get_var_grid = function(name) {
      private$ensure_initialized()
      for (grid_id in names(private$grids)) {
        if (name %in% private$grids[[grid_id]]) {
          return(as.integer(grid_id))
        }
      }
      stop(sprintf("Unknown variable '%s'", name), call. = FALSE)
    },

    get_var_type = function(name) {
      private$ensure_initialized()
      value <- self$get_value_ptr(name)
      typeof(value)
    },

    get_var_units = function(name) {
      private$ensure_initialized()
      private$var_units[[name]]
    },

    get_var_itemsize = function(name) {
      private$ensure_initialized()
      value <- self$get_value_ptr(name)
      switch(typeof(value),
        "double" = .Machine$sizeof.double,
        "integer" = .Machine$sizeof.integer,
        stop("Unsupported storage mode", call. = FALSE)
      )
    },

    get_var_nbytes = function(name) {
      private$ensure_initialized()
      value <- self$get_value_ptr(name)
      length(value) * self$get_var_itemsize(name)
    },

    get_var_location = function(name) {
      private$ensure_initialized()
      private$var_loc[[name]]
    },

    get_current_time = function() {
      private$ensure_initialized()
      private$model$time
    },

    get_start_time = function() {
      private$start_time
    },

    get_end_time = function() {
      private$end_time
    },

    get_time_units = function() {
      private$time_units
    },

    get_time_step = function() {
      private$ensure_initialized()
      private$model$time_step
    },

    get_value_ptr = function(name) {
      private$ensure_initialized()
      private$values[[name]]
    },

    get_value = function(name) {
      private$ensure_initialized()
      as.vector(self$get_value_ptr(name))
    },

    get_value_at_indices = function(name, indices) {
      private$ensure_initialized()
      idx <- as.integer(indices)
      value <- as.vector(self$get_value_ptr(name))
      if (any(idx < 1 | idx > length(value))) {
        stop("indices out of bounds", call. = FALSE)
      }
      value[idx]
    },

    set_value = function(name, values) {
      private$ensure_initialized()
      grid_value <- self$get_value_ptr(name)
      if (is.matrix(values)) {
        if (!all(dim(values) == dim(grid_value))) {
          stop("Matrix has incompatible dimensions", call. = FALSE)
        }
        grid_value[,] <- values
      } else {
        values <- as.numeric(values)
        if (length(values) != length(grid_value)) {
          stop("Vector has incorrect length", call. = FALSE)
        }
        grid_value[] <- values
      }
      invisible(NULL)
    },

    set_value_at_indices = function(name, indices, values) {
      private$ensure_initialized()
      grid_value <- self$get_value_ptr(name)
      flat <- as.vector(grid_value)
      idx <- as.integer(indices)
      if (any(idx < 1 | idx > length(flat))) {
        stop("indices out of bounds", call. = FALSE)
      }
      flat[idx] <- values
      grid_value[] <- flat
      invisible(NULL)
    },

    get_grid_rank = function(grid_id) {
      private$ensure_initialized()
      length(dim(private$model$temperature))
    },

    get_grid_size = function(grid_id) {
      private$ensure_initialized()
      prod(dim(private$model$temperature))
    },

    get_grid_type = function(grid_id) {
      private$ensure_initialized()
      grid_id_chr <- private$as_grid_id(grid_id)
      private$grid_type[[grid_id_chr]]
    },

    get_grid_shape = function(grid_id) {
      private$ensure_initialized()
      dim(private$model$temperature)
    },

    get_grid_spacing = function(grid_id) {
      private$ensure_initialized()
      private$model$spacing
    },

    get_grid_origin = function(grid_id) {
      private$ensure_initialized()
      private$model$origin
    },

    get_grid_node_count = function(grid_id) {
      self$get_grid_size(grid_id)
    }
  )
)
