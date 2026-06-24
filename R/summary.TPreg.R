##' Summarize Estimated Effects on Transition Probabilities
#'
#' Provides a summary of the estimated effects of covariates on
#' pre-specified transition probabilities in a progressive illness-death
#' model. The summary includes estimates, standard errors, confidence
#' intervals, and significance measures for a sequence of prediction
#' times from a given landmark time \eqn{s} to a given horizon time
#' \eqn{t}.
#'
#' @param object An object of class `"TPreg"`.
#' @param ... Additional arguments passed to or from other methods.
#'
#'#' @details
#' The summary method formats the estimated coefficients, standard
#' errors, and related statistics for each possible transition.
#' Results are reported at the jump times determined by the
#' \code{s}, \code{t}, and \code{by} arguments used to fit the
#' \code{"TPreg"} object. The first column of each summary table
#' contains the corresponding jump times.
#'
#'#' @return
#' An object of class \code{"summary.TPreg"}, which is a list containing
#' at least the following components:
#'  \describe{
#'   \item{Call}{The matched function call.}
#'   \item{Transitions}{The selected transition(s).}
#'   \item{(s,t)}{A vector containing the current time \eqn{s} and future
#'   time \eqn{t} used to estimate the transition probabilities.}
#'   \item{Coefficients}{A matrix containing the selected jump times and
#'   the corresponding coefficients.}
#'   \item{Standard.errors}{A matrix containing the selected jump times
#'   and the corresponding standard errors.}
#'   \item{Lower limits}{A matrix containing the selected jump times and
#'   the corresponding lower confidence limits.}
#'   \item{Upper limits}{A matrix containing the selected jump times and
#'   the corresponding upper confidence limits.}
#'   \item{p.values}{A matrix containing the selected jump times and the
#'   corresponding p-values.}
#' }
#'
#' for \code{Transitions = "11", "12", "13", "23"},  the summary contains \code{Coefficients},
#' \code{Standard Errors}, \code{Lower limits}, \code{Upper limits}, and \code{p-values} for each of
#'  \code{Transition 11}, \code{Transition 12}, \code{Transition 13} and \code{Transition 23}.
#'
#'
#' @seealso
#' \code{\link{TPreg}} for fitting the model,
#' \code{\link{print.TPreg}} for printing \code{"TPreg"} objects, and
#' \code{\link{plot.TPreg}} for graphical displays of the estimated
#' effects.
#'
#' @examples
#' ## See the examples for TPreg().
#' ## After fitting a TPreg model:
#' ## summary(fit)
#'
#' @method summary TPreg
#'
#' @export
summary.TPreg <-
function(object,...){
  cat("Call:\n")
  print(object$call)
  if (object$transition == "all") {
    nlist <- 4
    nam <- c("11", "12", "13", "23")
    cat("Transitions:\n")
    print(nam)
  }
  else {
    nam <- object$transition
    nlist <- 1
  }
  cat("(s,t):\n")
  print(c(object$s, object$t))
  for (i in 1:nlist){
    ilist <- object[[i]]
    cat("\n",paste("Transition ", nam[i], sep=""), " :\n")
    cat("\n     Coefficients:\n")
    print(cbind(time = ilist$time, ilist$coefficients))
    cat("\n     Standard Errors:\n")
    print(cbind(time = ilist$time, ilist$SD))
    cat("\n     Lower limit:\n")
    print(cbind(time = ilist$time, ilist$LWL))
    cat("\n     Upper limit:\n")
    print(cbind(time = ilist$time, ilist$UPL))
    cat("\n     p.value:\n")
    print(data.frame(cbind(time = ilist$time, ilist$p.value)))
    cat("\n\n")
  }
  W.n.misobs <- paste( object$n.misobs, "observation(s) deleted due to missingness from 'data'")
  print(W.n.misobs)
}
