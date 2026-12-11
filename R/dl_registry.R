#' Distributional learning model registry
#'
#' Maps the `conditional: type:` field of a `"dl"` joint-model specification
#' (see [fit_joint_dl()]) to a fitting function with signature
#' `function(data, yname, xnames, ...)` that returns a `"dstlrn"` object with a
#' `predict()` method. To add a model, write the constructor and `predict()`
#' method, then register it here.
#'
#' Each entry also records the number of predictors the model supports, and
#' how a GP tail should be fitted to its predictions by default (see
#' [fit_and_graft_gp()]): `"quantiles"` when a prediction's outcomes are
#' quantiles at fixed levels (llqr), `"ml"` when they are a weighted sample of
#' observations (rqforest).
#'
#' @returns A named list; each element has `fit` (function), `max_p`
#'   (integer) and `tail_method` (string).
#' @export
dl_model_registry <- function() {
  list(
    llqr = list(fit = dl_llqr, max_p = 1L, tail_method = "quantiles"),
    rqforest = list(fit = dl_rqforest, max_p = Inf, tail_method = "ml")
  )
}
