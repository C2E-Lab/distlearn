#' Joint models of a response and its drivers
#'
#' A joint model describes `(Y, X)`, a response `Y` (e.g. runoff at peaks) and
#' its drivers `X` (e.g. rainfall and snowmelt), through the factorisation
#' `f(x, y) = f(x) f(y | x)`. Different approaches build the pieces
#' differently, but every joint model answers the same questions through the
#' same generics, so queries and evaluation never need to know which approach
#' produced a model:
#'
#' * [joint_cond_survival()]: `P(Y > y | X = x)`, the building block for every
#'   query;
#' * [joint_return_level()]: return levels of the marginal of `Y`;
#' * [joint_drivers_density()]: the density of the drivers, `f(x)`.
#'
#' Approaches are registered in [joint_model_registry()]:
#'
#' * `"dl"`: `f(y | x)` from a distributional learning model (see
#'   [dl_model_registry()]), and the marginal of `Y` derived from it as a
#'   mixture over the observed drivers ([fit_joint_dl()]).
#' * `"vine"`: the marginal of `Y` fitted directly, and `f(y | x)` derived
#'   from it through a vine copula with `Y` at a leaf ([fit_joint_vine()]).
#'
#' In every approach `f(x)` is a [fit_drivers()] model, so approaches fitted to
#' the same data share it exactly and differ only in `f(y | x)` and the
#' marginal of `Y`.
#'
#' @param data Data frame with the response and predictor columns.
#' @param spec Model specification: a list with `type` (a name in
#'   [joint_model_registry()]) and the fields that approach needs.
#' @param yname Response column name.
#' @param xnames Predictor column names.
#' @param drivers List of arguments for [fit_drivers()] other than `data` and
#'   `predictors` (e.g. `marginal_family`, `family_set`).
#' @returns An object inheriting from class `"joint"`, with at least `yname`,
#'   `xnames` and `drivers`.
#' @examples
#' set.seed(1)
#' df <- data.frame(rain = stats::rgamma(200, 2))
#' df$runoff <- df$rain + stats::rexp(200)
#' spec <- list(type = "dl", conditional = list(type = "llqr"))
#' jm <- fit_joint(df, spec, yname = "runoff", xnames = "rain")
#' joint_cond_survival(jm, at = c(2, 5), newdata = data.frame(rain = c(1, 4)))
#' @export
fit_joint <- function(data, spec, yname, xnames, drivers = list()) {
  checkmate::assert_data_frame(data)
  checkmate::assert_list(spec)
  checkmate::assert_string(yname)
  checkmate::assert_character(xnames, min.len = 1, any.missing = FALSE)
  checkmate::assert_list(drivers)
  type <- spec$type %||% "dl"
  checkmate::assert_choice(type, names(joint_model_registry()))
  data <- tidyr::drop_na(data[c(xnames, yname)])
  drv <- do.call(fit_drivers, c(list(data = data, predictors = xnames), drivers))
  joint_model_registry()[[type]](
    data = data, spec = spec, yname = yname, xnames = xnames, drivers = drv
  )
}

#' Joint model registry
#'
#' Maps the `type` of a model specification to a constructor with signature
#' `function(data, spec, yname, xnames, drivers)`, where `drivers` is an
#' already-fitted [fit_drivers()] object. A constructor returns an object
#' inheriting from `"joint"` with methods for [joint_cond_survival()] and
#' [joint_return_level()].
#'
#' @returns A named list of constructors.
#' @export
joint_model_registry <- function() {
  list(dl = fit_joint_dl, vine = fit_joint_vine)
}

#' Build a joint-model object
#'
#' @param yname,xnames Response and predictor names.
#' @param drivers A `"drivers"` object from [fit_drivers()].
#' @param ... Approach-specific fields.
#' @param subclass Approach class, e.g. `"joint_dl"`.
#' @returns An object of class `c(subclass, "joint")`.
#' @noRd
new_joint <- function(yname, xnames, drivers, ..., subclass) {
  checkmate::assert_class(drivers, "drivers")
  structure(
    list(yname = yname, xnames = xnames, drivers = drivers, ...),
    class = c(subclass, "joint")
  )
}

#' Conditional survival of the response given the drivers
#'
#' @param object A `"joint"` model.
#' @param at Response values `y`.
#' @param newdata Data frame of driver values, one row per `x`.
#' @param ... Passed to methods.
#' @returns A matrix with one row per row of `newdata` and one column per
#'   element of `at`, holding `P(Y > y | X = x)`. Rows are `NA` where the model
#'   has no usable distribution at `x`.
#' @export
joint_cond_survival <- function(object, at, newdata, ...) {
  UseMethod("joint_cond_survival")
}

#' Return levels of the response's marginal distribution
#'
#' The `T`-year level `z_T` solves `rate * P(Y > z_T) = 1 / T`, where `rate`
#' is the number of observations of `Y` per year (e.g. POT peaks per year).
#'
#' @param object A `"joint"` model.
#' @param return_periods Return periods in years.
#' @param rate Observations per year.
#' @param ... Passed to methods.
#' @returns Numeric vector of return levels, `NA` where `rate * T <= 1`.
#' @export
joint_return_level <- function(object, return_periods, rate, ...) {
  UseMethod("joint_return_level")
}

#' Density of the drivers under a joint model
#'
#' @param object A `"joint"` model.
#' @param newdata Data frame with the predictor columns.
#' @param given Optionally, the name of one predictor to condition on (two
#'   predictors only); see [eval_drivers_density()].
#' @returns Numeric vector of density values.
#' @export
joint_drivers_density <- function(object, newdata, given = NULL) {
  UseMethod("joint_drivers_density")
}

#' @export
joint_drivers_density.joint <- function(object, newdata, given = NULL) {
  eval_drivers_density(object$drivers, newdata, given = given)
}

#' Probability integral transform of observed responses
#'
#' `F(y_i | x_i)` for each row of `newdata`, pairing each response with its
#' own drivers. If the model is calibrated these are a sample from the
#' uniform distribution on (0, 1).
#'
#' @param object A `"joint"` model.
#' @param newdata Data frame with the response and predictor columns.
#' @param ... Passed to methods.
#' @returns Numeric vector, one value per row of `newdata` (`NA` where the
#'   model has no usable distribution).
#' @export
joint_pit <- function(object, newdata, ...) {
  UseMethod("joint_pit")
}

#' Conditional quantiles of the response given the drivers
#'
#' @param object A `"joint"` model.
#' @param p Probabilities.
#' @param newdata Data frame of driver values.
#' @param ... Passed to methods.
#' @returns A matrix with one row per row of `newdata` and one column per
#'   element of `p`.
#' @export
joint_cond_quantile <- function(object, p, newdata, ...) {
  UseMethod("joint_cond_quantile")
}

#' @export
print.joint <- function(x, ...) {
  cat(sprintf(
    "Joint model (%s) of %s given %s\n",
    class(x)[1], x$yname, paste(x$xnames, collapse = " + ")
  ))
  invisible(x)
}
