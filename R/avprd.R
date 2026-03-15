#' @title Price-Related Differential
#' @description The PRD is a measure of assessment regressivity.  Assessments are considered regressive if PRD > 1, which implies
#' that assessment ratios (av/price) tend to be higher for lower-priced properties.  A PRD > 1.03 is generally considered to indicate 
#' an excessive degree of regressivity.  A weighted version of the PRD is also available.  The PRD is also calculated as part of the
#' \emph{avstats} function.  The documentation for \emph{avstats} provides more detail about the weighted version of the PRD.
#' 
#' @param av The assessed value.
#' @param price The sale price.
#' @param weights  An optional vector of weights.  The weights are re-scaled to sum to 1.
#' @param nboot Number of bootstrap iterations for constructing standard error estimates.
#' 
#' @return  The PRD value.
#' 
#' @examples
#' avprd(avdata$av,avdata$rprice)
#'
#' @export
avprd <- function(av,price,weights,nboot=0){
  if (missing(weights)){weights <- array(1,dim=length(av))}
  data <- data.frame(av,price,weights)
  data <- data[stats::complete.cases(data),]
  n = nrow(data)
  data$weights <- data$weights/(n*mean(data$weights))

  data$ratio <- data$av/data$price
  data$pweights <- data$price*data$weights
  data$pweights <- data$pweights/(n*mean(data$pweights))
  rmean = stats::weighted.mean(data$ratio,data$weights)
  wmean = stats::weighted.mean(data$ratio,data$pweights)
  wmedian = wmedian(data$ratio,data$pweights)
  prd = rmean/wmean
  out <- prd
  
  if (nboot>0){
    fit <- bootav(av,price,"avprd",weights,nboot=nboot)
    out <- list(prd=prd,bootsd=fit$bootsd,cinorm=fit$cinorm,ciperc=fit$ciperc)
  }
  return(out)
}


