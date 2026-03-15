#' @title Suits Index
#' @description Calcualtes the Suits index for assessed values and sales prices.
#' 
#' @param av The assessed value.
#' @param price The sale price.
#' @param weights A vector of weights.
#' @param cumdata If TRUE, returns a data frame with the variables needed for plotting the Lorenz curves.
#' @param nboot Number of bootstrap iterations for constructing standard error estimates.
#' 
#' @return The value of the index.
#' @details
#' The Suits Index was designed as a measure of tax progressivity.  McMillen and Singh (2023) modified the index to measure the progressivity of
#' assessments.  The index is based on a plot with the accumulated percentage of assessed values on the vertical axis and accumulated percentage of sale price
#' on the horizontal axis. The plot is a 45-degree line if assessed values are strictly proportional to sales prices.
#' If assessments are regressive, the plotted curve lies above the 45-degree line because properties whose whose sales prices account for x% of total sale price 
#' account for more than x% of total assessed value.  The curve lies below the 45-degree line if assessments are progressive.
#'
#' The modified Suits index is defined as the percentage difference between the area (K) of the triangle below the 45-degree line and the
#' area (L) of the triangle below the plotted curve:  S = (K - L)/K = 1 - L/K.  Assessments are proportional if S = 0, regressive if S < 0, and progressive if S > 0.
#' The first step in calculating the index is to sort both av and price by price, and then to normalize price so that the accumulated values 
#' range from 0 to 1. The area under the plotted curve is \eqn{\int_0^1 av(p)dp}, where \emph{p} = price.  
#' The area under the 45-degree line (K) equals .5 because both axes range from 0 to 1.  The area under the plotted curve is approximated as 
#' \eqn{L = \int_0^1 av(p)dp \approx 0.5 \sum_{i=1}^n (av(p_i) - av(p_{i-1}))(p_i - p_{i-1}) }.  
#' 
#' @examples
#' avsuits(avdata$av,avdata$rprice)
#' fit <- avsuits(avdata$av,avdata$rprice,cumdata=TRUE)
#' fit$S
#' sdata <- fit$cumdata
#' plot(sdata$cumprice,sdata$cumprice,type="l",lwd=3,xlab="Cumulative Share of Sale Price",
#'   ylab="Cumulative Share of Assessed Value")
#' lines(sdata$cumprice,sdata$cumav,lwd=3,col="red")
#' legend("topleft",c("45-Degree Line","Assessed Value"),col=c("black","red"),lwd=2)
#' 
#' @references
#' McMillen, Daniel and Ruchi Singh, "Measures of Vertical Inequality in Assessments," \emph{Journal of Housing Economics} 61 (2023).
#' 
#' Suits, Daniel B., "Measurement of Tax Progressivity,"  \emph{American Economic Review} 67 (4), 747–752.
#' 
#' @export
avsuits <- function(av,price,weights,cumdata=FALSE,nboot=0){
  if (missing(weights)){weights <- array(1,dim=length(av))}
  data <- data.frame(av,price,weights)
  data <- data[stats::complete.cases(data),]
  n = nrow(data)
  data$weights <- data$weights/(n*mean(data$weights))
  fit <- avgini(data$av,data$price,data$weights,cumdata=TRUE)
  newdata <- fit$cumdata
  newdata$dav <- c(newdata$cumav[1],newdata$cumav[2:n] + newdata$cumav[seq(1,n-1)])
  newdata$dprice <- c(newdata$cumprice[1],newdata$cumprice[2:n] - newdata$cumprice[seq(1,n-1)])
  L = sum(.5*newdata$dav*newdata$dprice)
  S = 1 - 2*L
  if (cumdata==FALSE){out <- S} else {out <- list(S=S,cumdata=newdata)}
  
  if (nboot>0){
    fit <- bootav(av,price,"avsuits",weights,nboot=nboot)
    if (cumdata==FALSE){
      out <- list(S=S,bootsd=fit$bootsd,cinorm=fit$cinorm,ciperc=fit$ciperc)
    } else {
      out <- append(out,list(bootsd=fit$bootsd,cinorm=fit$cinorm,ciperc=fit$ciperc))
    }
  }
  return(out)
}
