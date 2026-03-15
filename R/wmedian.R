#' @title{Weighted Median}
#' @description{Calculated the weighted median for a variable}
#' @param x A numeric variable.
#' @param weights A set of numeric weights.  The weights are normalized to sum to 1.
#' @details After normalizing the weights to sum to 1, the data are sorted by \emph{x} and \emph{weights}.  
#' The weighted median is the value of \emph{x} for which cumsum(weights) is closest to 0.5 in the sorted data set.
#' 
#' @examples
#' avdata$wgt <- ipweights(avdata$ctract,avfull$ctract,type="discrete")
#' wmedian(avdata$ratio,avdata$wgt)
#' 
#' @export
wmedian <- function(x,weights){
  n = length(x)
  weights <- weights/(n*mean(weights))
  data <- data.frame(x,weights)
  o <- order(x,weights)
  data <- data[o,]
  cumwgt <- cumsum(data$weights)
  i = which.min(abs(cumwgt-.5))
  out = data$x[i]
  return(out)
}
