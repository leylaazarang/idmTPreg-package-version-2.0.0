#' Colon cancer survival dataset for TPreg examples
#'
#' A dataset containing colon cancer patient information used to illustrate
#' time-dependent predictive regression methods implemented in the package.
#'
#
#'
#' @format A data frame with 929 rows and 8 variables:
#' \describe{
#'   \item{id}{Patient identifier}
#'   \item{\code{Zt}}{recurrence free survival time, that is the minimum of recurrence, death, and censoring time.}
#'   \item{\code{Tt}}{total survival time, time to death or censoring}
#'  \item{\code{delta1}}{recurrence free survival indicator,  0=alive and recurrence free, 1=dead or relapsed.}
#'  \item{\code{delta}}{status indicator,  0=alive, 1=dead.}
#'  \item{\code{Nodes}}{ number of lymph nodes with detectable cancer.}
#'  \item{\code{Age}}{ age in years.}
#'  \item{\code{treatment}}{a factor with levels \code{Obs}, \code{Lev} and \code{Lev+5FU}}
#' }
#'
#' @source Derived from the colon cancer study data. The original data is a part of \code{survival} Package.
#'
#' @examples
#' data(colonTPreg)
#' head(colonTPreg)
#'
#' @docType data
#' @keywords datasets
#' @name colonTPreg
NULL
