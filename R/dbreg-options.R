#' Global options
#'
#' @description
#' **dbreg** reads a few global options, which can be set with [options()],
#' e.g. `options(dbreg.verbose = TRUE)`.
#'
#' @section General:
#' - `dbreg.verbose`: Default for the `verbose` argument of [dbreg()],
#'   [dbglm()], [dbivreg()] and [dbbinsreg()]. Default `FALSE`.
#'
#' @section Local C++ HDFE solver:
#' Used by [dbreg()] (on DuckDB when `strategy = "demean"`) and [dbglm()].
#'
#' - `dbreg.demean_solver`: Solver routing for `strategy = "demean"`. Default
#'   `"auto"` enables 1-FE SQL moments, cell-moments, and the local C++ HDFE
#'   solver; set `"sql_ap"` to force pure-SQL alternating projections.
#' - `dbreg.local_solver`: Logical; enable local C++17 / OpenMP HDFE solver on
#'   DuckDB connections. Default `TRUE`.
#' - `dbreg.local_solver_max_bytes`: Maximum estimated scan bytes for the local
#'   C++ HDFE solver before falling back to SQL AP (or erroring in `dbglm()`).
#'   Default `2.5e9`.
#' - `dbreg.threads`: Number of OpenMP threads for the local C++ solver. Default `2L`.
#' - `dbreg.fe_max_iter`: Maximum PCG / MAP iterations for the local C++ HDFE
#'   solver. Default `10000L`.
#'
#' @section Alternating projections:
#' Alternating projections (AP) recover exact fixed effects in SQL when
#' `"demean"` cannot demean analytically (e.g., unbalanced or weighted two-way
#' FE, or three or more FE on remote backends). Used by [dbreg()] and [dbivreg()].
#'
#' - `dbreg.ap_max_iter`: Maximum number of AP cycles. Default `10000`.
#' - `dbreg.ap_tol`: Convergence tolerance, i.e. the largest absolute
#'   (weighted) group mean left in any demeaned variable. Default `1e-10`. On
#'   large datasets, AP can stall around `1e-8` because of floating-point
#'   noise, so a looser tolerance (e.g. `1e-7`) or `strategy = "mundlak"` may
#'   be needed.
#' - `dbreg.ap_method`: How each AP cycle is computed in SQL. `"join"` writes
#'   group means to a table and joins them back, once per fixed effect.
#'   `"window"` uses window functions instead, chaining several cycles into a
#'   single table write. Default `"window"` on Spark/Databricks, where each
#'   table write is costly, and `"join"` elsewhere.
#' - `dbreg.ap_batch_size`: Number of cycles per table write for
#'   `"window"`. Convergence is checked after each batch, so up to
#'   `dbreg.ap_batch_size - 1` extra cycles may run. Default `3`.
#'
#' @examples
#' # Set an option for a block of code, then restore the previous value
#' op = options(dbreg.ap_tol = 1e-8)
#' options(op)
#' @name dbreg-options
#' @md
NULL
