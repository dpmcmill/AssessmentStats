#' @title Gini Coefficients for Assessed Values and Sales Prices
#' @description Gini coefficients and weighted Gini coefficients for assessed values and sales prices.  
#' The Gini coefficients for assessments can be calculated with the assessments sorted by price or another variable.
#' 
#' @param av The assessed value.
#' @param price The sale price.
#' @param weights A vector of weights.
#' @param avsort A variable used to sort the \emph{av} variable.  If missing, sorts by the variable \emph{price}.
#' @param cumdata If TRUE, returns a data frame with the variables needed for plotting the Lorenz curves.
#' @param nboot Number of bootstrap iterations for constructing standard error estimates.
#' 
#' @return
#' \item{g}{A vector with 3 terms:  ga is the Gini coefficient for av, gp is the Gini coefficient for price,
#' and gdif = ga - gp.}
#' \item{cumdata}{The variables needed for graphs of the Lorenz curves.  The variable \emph{cumw} is the
#' x-axis, which shows the cumulative share of weights.  The variables \emph{cumav} and \emph{cumprice}
#' are the cumulative shares of assessments and sale price.}
#' 
#' @examples
#' avgini(avdata$av,avdata$rprice,cumdata=FALSE)
#' fit <- avgini(avdata$av,avdata$rprice,cumdata=TRUE)
#' cumdata <- fit$cumdata
#' plot(cumdata$cumw,cumdata$cumprice,type="l",lwd=3,xlab="Cumulative Share of Properties",
#'   ylab="Cumulative Share")
#' lines(cumdata$cumw,cumdata$cumav,lwd=3,col="red",lty="dashed")
#' lines(cumdata$cumw,cumdata$cumw,lwd=3,col="blue")
#' legend("topleft",c("Price","AV","45-Degree Line"),col=c("black","red","blue"),lwd=1)
#' 
#' @references
#' McMillen, Daniel and Ruchi Singh,"Measures of Vertical Inequality in Assessments," \emph{Journal of Housing Economics} 61 (2023).
#' 
#' Quintos, Carmela, "A Gini Measure for Vertical Equity in Property Sssessments," \emph{Journal of Property Tax Assessment & Administration} 18 (2021).
#' 
#' @export
avgini <- function(av,price,weights,avsort,cumdata=FALSE,nboot=0){
  if (missing(weights)){weights <- array(1,dim=length(av))}
  if (missing(avsort)){avsort <- price}
  data <- data.frame(av,price,weights,avsort)
  data <- data[stats::complete.cases(data),]
  n = nrow(data)
  data$weights <- data$weights/(n*mean(data$weights))
  
  fita <- wgini(data$av,data$weights,data$avsort,cumdata)
  fitb <- wgini(data$price,data$weights,cumdata=cumdata)
  if (cumdata==TRUE){
    ga = fita$g
    gb = fitb$g
  } else {
    ga = fita
    gb = fitb
  }
  gdif <- ga-gb
  g <- c(ga,gb,gdif)
  names(g) <- c("ga","gp","gdif")
  out <- g
  if (cumdata==TRUE){
    newdata <- fita$cumdata
    names(newdata)[2] <- "cumav"
    newdata$cumprice <- fitb$cumdata[,"cumx"]
    out <- append(out,list(cumdata=newdata))
  }
  if (nboot>0){
    fit <- bootav(data$av,data$price,"avgini",data$weights,nboot=nboot)
    if (cumdata==FALSE){
      out <- list(g=g,bootsd=fit$bootsd,cinorm=fit$cinorm,ciperc=fit$ciperc)
    } else {
      out <- append(out,list(bootsd=fit$bootsd,cinorm=fit$cinorm,ciperc=fit$ciperc))
    }
  }
  return(out)
}

