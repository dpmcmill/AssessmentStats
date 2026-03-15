#' @title Assessment Regressivity Offset
#' @description Calculates the exemption needed to produce proportional assessments or taxes.
#' 
#' @param av The assessed value.
#' @param price The sale price.
#' @param weights A vector of weights.
#' @param efn The function for evaluating the degree of regressivity. Option are "avsuits", "avgini", and "prd".
#' Other functions that have \emph{av} and \emph{price} can also work; see the examples below.
#' @param taxrate The tax rate.  Can be a constant or a variable.
#' @param optval The value of the function that implies an absence of regressivity or progressivity for assessments.
#' @param erange  The range of values to consider for the exemption.  If \emph{erange} is not specified, \emph{erange} is set to c(0,quantile(price,.75)).
#' @param m An adjustment factor used to match the level of assessments with the level of prices. 
#' The av variable is transformed to av = av/m.
#' @param nboot Number of bootstrap iterations for constructing standard error estimates.
#' @param ... Other arguments for \emph{efn}.
#' 
#' @return The value of E that leads to a value of \emph{optval} for the function.
#' @examples
#' aro(avdata$av,avdata$rprice,efn="avsuits")
#' aro(avdata$av,avdata$rprice,efn="avgini")
#' aro(avdata$av,avdata$rprice,efn="avprd",optval=1.0)
#' 
#' avreg <- function(av,price){
#'   fit <- lm(av~price)
#'   out <- coef(fit)[1]
#'   return(out)
#' }
#' aro(avdata$av,avdata$price,efn="avreg")
#' 
#' ratioreg <- function(av,price){
#'   ratio <- av/price
#'   fit <- lm(ratio~price)
#'   out <- coef(fit)[2]
#'   return(out)
#' }
#' aro(avdata$av,avdata$price,efn="ratioreg")
#' 
#' @details Finds the value of E that produces a value of \emph{optval} for the \emph{avsuits}, \emph{avgini}, or \emph{avprd} function
#' when the av term is set to \eqn{pmax(0, taxrate \times av/m - taxrate \times E)}.  
#'
#' @export
aro <- function(av,price,weights,efn="avsuits",taxrate=1,optval=0,erange,m=stats::median(av/price),nboot=0,...){
  if (missing(weights)){weights <- array(1,dim=length(av))}
  data <- data.frame(av,price,weights)
  data <- data[stats::complete.cases(data),]
  n = nrow(data)
  data$weights <- data$weights/(n*mean(data$weights))

  args <- args.boot <- list(...)
  args$price <- data$price
  if ("weights"%in%methods::formalArgs(efn)){args$weights <- data$weights}
  optefn <- efn
  if (efn=="avprd"&optval==0){
    optval = 1
    warning("optval changed to 1")
  }
  if (efn=="avgini"){
    optefn <- function(av,price,weights){avgini(av,price,weights)["gdif"]}
  }
  if (missing(erange)){erange <- c(0,stats::quantile(data$price,.75))}
  aroefn <- function(E){
    args$av <- pmax(0,taxrate*av/m - taxrate*E)
    out <- abs(do.call(optefn,args)-optval)
    return(out)
  }
  E <- stats::optimize(aroefn,erange)$minimum
  if (E%in%erange){warning("The estimated E is at the limits of the search interval.")}
  out <- E

  if (nboot>0){
     args.boot$av <- data$av
     args.boot$price <- data$price
     args.boot$weights <- data$weights
     args.boot$fn = "aro"
     args.boot$efn = efn
     args.boot$nboot = nboot
     args.boot$taxrate = taxrate
     args.boot$optval = optval
     args.boot$erange <- erange
     args.boot$m = m
     fit <- do.call(bootav,args.boot)
     out <- list(E=E,bootsd=fit$bootsd,cinorm=fit$cinorm,ciperc=fit$ciperc)
  }
  return(out)
}
