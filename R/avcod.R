#' @title Coefficient of Dispersion
#' @description The COD is a measure of assessment variability.  A weighted version of the COD is also available.  The COD is also calculated as part of the
#' \emph{avstats} function.  The documentation for \emph{avstats} provides more detail about the weighted version of the COD.
#' 
#' @param av The assessed value.
#' @param price The sale price.
#' @param weights  An optional vector of weights.  The weights are re-scaled to sum to 1.
#' @param nboot Number of bootstrap iterations for constructing standard error estimates.
#' 
#' @return  The COD value.
#' 
#' @examples
#' avcod(avdata$av,avdata$rprice)
#'
#' @export
avcod <- function(av,price,weights,nboot=0){
  if (missing(weights)){weights <- array(1,dim=length(av))}
  data <- data.frame(av,price,weights)
  data <- data[stats::complete.cases(data),]
  n = nrow(data)
  data$weights <- data$weights/(n*mean(data$weights))
  data$ratio <- data$av/data$price
  rmedian = wmedian(data$ratio,data$weights)
  cod = 100*stats::weighted.mean(abs(data$ratio-rmedian)/rmedian,weights=data$weights)
  out <-  cod

  if (nboot>0){
    fit <- bootav(av,price,"avcod",weights,nboot=nboot)
    out <- list(cod=cod,bootsd=fit$bootsd,cinorm=fit$cinorm,ciperc=fit$ciperc)
  }
  return(out)
}


