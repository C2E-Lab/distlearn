#' @keywords internal
#' @importFrom rlang .data
# Imported, not only called with `::`, so that their namespaces load with
# distlearn. A fitted model read back from disk needs predict() for a
# quantregForest, and a grafted distribution needs distplyr's methods, before
# any function of theirs has been called in the session.
#' @importFrom quantregForest quantregForest
#' @importFrom distplyr graft_right
"_PACKAGE"
