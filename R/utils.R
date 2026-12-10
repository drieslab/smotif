#' @importFrom data.table := .N data.table
#' @keywords internal
"_PACKAGE"

# Declare names referenced by data.table NSE so that `R CMD check` does
# not flag them as undefined globals.
utils::globalVariables(c(
  "cell_id", "cell_type", "region_id", "sample_id",
  "source", "target", "distance", "z", "N"
))

#' Null-coalescing operator
#'
#' Returns `b` when `a` is `NULL` or zero-length, else `a`.
#' @param a,b values
#' @return `a` if non-null and non-empty, otherwise `b`
#' @keywords internal
#' @noRd
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L) b else a

#' Stable md5 hash of an arbitrary R object
#'
#' Used for cache keys (e.g., LLM marker-input fingerprinting). Computes
#' md5 over `serialize()` so we don't pull in another dependency.
#' @param x any R object
#' @return character scalar, hex md5 digest
#' @keywords internal
#' @noRd
.smotif_hash <- function(x) {
  tf <- tempfile()
  on.exit(unlink(tf), add = TRUE)
  con <- file(tf, open = "wb")
  serialize(x, con)
  close(con)
  unname(tools::md5sum(tf))
}

#' Tiny timestamped console logger
#'
#' Used by `inst/scripts/prepare_workshop_xenium.R` and by long-running
#' internal routines to make progress visible without pulling in a
#' logging dependency.
#' @param msg character scalar
#' @keywords internal
#' @noRd
.step_log <- function(msg) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), msg))
  invisible(NULL)
}

# Evaluate `expr` with R's random number generator seeded at `seed`, then put
# the generator back exactly as it was, so a seeded computation inside the
# package never changes the random numbers its caller draws afterwards.
.with_seed <- function(seed, expr) {
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old <- if (had_seed) get(".Random.seed", envir = globalenv())
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old, envir = globalenv())
    } else {
      rm(".Random.seed", envir = globalenv())
    }
  })
  set.seed(seed)
  expr
}
