#' @title{Assessment Ratio Statistics}
#' @description{Weighted and traditional assessment ratio statistics, including the mean, median, value-weighted mean, value-weighted median,
#' coefficient of dispersion (COD), value-weighted COD, and price-related differential (PRD).}
#' @param av The assessed value.
#' @param price The sale price.
#' @param weights  An optional vector of weights.  The weights are re-scaled to sum to 1.
#' @param nboot Number of bootstrap iterations for constructing standard error estimates.
#' @return 
#' If \emph{weights} is missing, the formulae below apply with \emph{w} defined as \eqn{w_i = 1/n}, where \emph{n} is the number of observations.
#' If \emph{weights} is specified, \eqn{w_i = weights_i/sum(weights)}. The variable \emph{ratio} = av/price.
#' The variable \emph{pweights} is defined as \emph{price * weights/sum(price * weights)}, where \emph{weights} has first been normalized to sum to 1.
#' 
#' \item{mean}{Mean = \eqn{\sum_i w_ix_i}.}
#' \item{median}{Median = wmedian(ratio,weights).}
#' \item{wmean}{Value-Weighted Mean = \eqn{\sum_i pweights_i x_i}.}
#' \item{wmedian}{Value-Weighted Median = wmedian(ratio,pweights)}
#' \item{cod}{Coefficient of Dispersion (COD) = 100\eqn{\sum_i w_iabs(ratio_i-median)/median}.}
#' \item{wcod}{Value-Weighted COD = 100\eqn{\sum_i pweights_iabs(ratio_i-median)/median}.}
#' \item{prd}{Price-Related Differential = mean divided by the value-weighted mean.}
#' \item{n}{The total number of assessments.}
#' \item{nmiss}{The number of observations with missing assessed values, missing prices, or non-positive prices.}
#' 
#' @examples
#' round(avstats(sales$av,sales$price),4)
#' 
#' @export
avstats <- function(av,price,weights,nboot=0){
  if (missing(weights)){weights <- array(1,dim=length(av))}
  data <- data.frame(av,price,weights)
  data <- data[stats::complete.cases(data),]
  n = nrow(data)
  data$weights <- data$weights/(n*mean(data$weights))
  out <- array(0,dim=8)

  data$ratio <- data$av/data$price
  data$pweights <- data$price*data$weights
  data$pweights <- data$pweights/(n*mean(data$pweights))
  rmean = stats::weighted.mean(data$ratio,data$weights)
  rmedian = wmedian(data$ratio,data$weights)
  wmean = stats::weighted.mean(data$ratio,data$pweights)
  wmedian = wmedian(data$ratio,data$pweights)
  cod = 100*stats::weighted.mean(abs(data$ratio-rmedian)/rmedian,weights=data$weights)
  wcod = 100*stats::weighted.mean(abs(data$ratio-rmedian)/rmedian,weights=data$pweights)
  prd = rmean/wmean

  out <- c(rmean,rmedian,wmean,wmedian,cod,wcod,prd)
  names(out) <- c("mean","median","wmean","wmedian","cod","wcod","prd")
  
  if (nboot>0){
    fit <- bootav(av,price,"avstats",weights,nboot=nboot)
    out <- append(out,list(bootsd=fit$bootsd,cinorm=fit$cinorm,ciperc=fit$ciperc))
  }
  return(out)
}
