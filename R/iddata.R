#' Transform a simple illness-death dataset
#'
#' Converts a simple illness-death dataset into a properly formatted
#' data frame suitable for use with the package's main function.
#'
#' @param Stime Numeric vector of possibly censored total survival times.
#' @param Sind Indicator of whether the total survival time is uncensored
#' (0 = censored, 1 = uncensored).
#' @param Iltime Numeric vector of times to entry into the intermediate
#' state (e.g., disease onset, recurrence, or relapse).
#' @param Ilind Indicator of whether the intermediate state was visited
#' (0 = no, 1 = yes).
#' @param covar Vector, matrix, or data frame of covariates.
#' @param ... Additional variables to be included in the returned data frame.
#'
#' @return An object of class \code{"iddata"} inheriting from
#' \code{"data.frame"}, containing at least the following variables:
#' \describe{
#' \item{id}{Identification variable.}
#' \item{Zt}{Possibly censored sojourn time in the initial state.}
#' \item{delta1}{Indicator that the sojourn time in the initial state is uncensored.}
#' \item{Tt}{Possibly censored total survival time.}
#' \item{delta}{Indicator that the total survival time is uncensored.}
#' \item{covar}{Covariate(s).}
#' }
#'
#' @examples
#' Stime <- c(10, 20, 34, 12, 30)
#' Sind <- c(1, 0, 0, 1, 1)
#' Iltime <- c(7, 20, 28, 12, 30)
#' Ilind <- c(1, 0, 1, 0, 0)
#' covar <- c(20, 25, 57, 36, 46)
#'
#' mydata <- iddata(Stime, Sind, Iltime, Ilind, covar)
#' mydata

#' @export

iddata <-
function(Stime, Sind , Iltime, Ilind, covar,...){

  if (missing(Stime))
    stop("Must have a Stime argument")
  if (!is.numeric(Stime))
    stop("Survival time variable is not numeric")
  if (missing(Sind))
    stop("Must have an Sind argument")


  if(sum(!Sind %in% c(0,1))==0){
    delta=Sind
  }
  else if  (is.logical(Sind)) {
    delta <- as.numeric(Sind)
  }
  else  stop("Invalid Sind value")

  if(sum(Iltime > Stime)!=0)
    stop("Illness time can not be larger than Survival time")

  if (missing(Iltime))
    stop("Must have a Iltime argument")
  if (!is.numeric(Iltime))
    stop("Illness  time variable is not numeric")

  if (missing(Ilind))
    stop("Must have an Ilind argument")

  Zt <- pmin(Iltime, Stime)
  Tt <- Stime
  id <- 1:length(Zt)
  delta1 <- ifelse(delta==0 & Ilind==0,0,1)

  iddata <- data.frame(id, Zt, delta1, Tt, delta, covar, ...)
  class(iddata) <- c("iddata","data.frame")
  return(iddata)
}
