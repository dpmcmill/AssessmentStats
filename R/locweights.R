#' @title Local Weights
#' @description Constructs weights for the \emph{lwstat} function.
#'
#' @param z The location variable or variables, typically longitude and latitude.  Can be a single variable or two variables stored as a data frame or matrix.
#'
#' @param target A single target location.
#'
#' @param window Window size.   Default:  0.25.  Can also be a vector with the same dimension as \emph{target}, thereby allowing for different window
#' sizes in different regions.
#'
#' @param bandw  A fixed bandwidth rather than a window size.  Overrides the \emph{window} option.  The bandwidth is expressed in miles if 
#' \emph{distance} = "latlong".  
#'
#' @param kern Kernel weighting functions.  Default is the tri-cube. 
#' Options include  "rect", "tria", "epan", "bisq", "tcub", "trwt", and "gauss".
#'

#' @param distance Options:  "euclid", "mahal", or "latlong" for Euclidean, Mahalanobis, or "great-circle" geographic distance.   
#' If \emph{distance} = "latlong", longitude is assumed to be the first variable in \emph{z}, and the variables are assumed to be expressed in degrees.
#'
#' @return
#' \item{weights}{The vector of weights.}
#'  
#' \item{dmax}{The maximum distance for which \emph{weights}>0.}  
#'
#' @details
#' The weights are expected to be based on geographic distance, with observations closer to the target points getting more weight.
#' The variables in \emph{z} are used to form a set of kernel weights.  Target values can be provided directly 
#' using the results of the \emph{geotarget} command.  If the \emph{target} option is omitted, \emph{lwstat} calls 
#' the \emph{geotarget} command to form the targets using the values specified for \emph{window} and \emph{kern}. 
#' The \emph{geotarget} command must be called directly prior to \emph{lwstat} to vary the other options in \emph{geotarget}.
#' 
#' The window size is set using the \emph{window} option.  The weighted statistics are calculated for each target point using the 
#' nearest 100*\emph{window} percent of the observations in the data set, rounded upward.  
#' 
#' Available kernel weighting functions include the following: 
#' 
#' \tabular{lll}{
#' Kernel \tab Call abbreviation \tab Kernel function K(z) \cr
#' Rectangular \tab "rect" \tab \eqn{\frac{1}{2} I(|z| <1)}{1/2 * I(|z|<1)} \cr
#' Triangular \tab "tria" \tab \eqn{(1-|z|)I(|z|<1)}{(1-|z|) * I(|z|<1)}\cr
#' Epanechnikov \tab "epan" \tab \eqn{\frac{3}{4} (1-z^2) * I(|z| <1)}{3/4 * (1-z^2)*I(|z| < 1)} \cr
#' Bi-Square \tab "bisq" \tab \eqn{\frac{15}{16} (1-z^2)^2 * I(|z| <1)}{15/16 * (1-z^2)^2 * I(|z| < 1)} \cr
#' Tri-Cube \tab "tcub" \tab \eqn{\frac{70}{81} (1-|z|^3)^3 * I(|z| <1)}{70/81 * (1-|z|^3)^3 * I(|z| < 1)} \cr
#' Tri-Weight \tab "trwt" \tab \eqn{\frac{35}{32} (1-z^2)^3 * I(|z| <1)}{35/32 * (1-z^2)^3 * I(|z| < 1)} \cr
#' Gaussian \tab "gauss" \tab \eqn{(2\pi)^{-.5} e^{-z^2/2}}{2pi^{-.5} exp(-z^2/2)} \cr 
#' }
#' 
#' 
#' @examples
#' z <- avdata[,c("longitude","latitude")]
#' wgts <- locweights(z,z[1,])$weights
#' 
#' @export
locweights <- function(z,target,window=.25,kern="tcub",distance="latlong",bandw){
   z <- as.matrix(z)
   n = nrow(z)
   nz = ncol(z)

  if (kern=="rect"){wgt <- function(psi){ifelse(abs(psi)>=0,1,0)}}
  if (kern=="tria"){wgt <- function(psi){abs(1 - abs(psi))}}
  if (kern=="epan"){wgt <- function(psi){abs(1-psi^2)}}
  if (kern=="bisq"){wgt <- function(psi){(1-psi^2)^2}}
  if (kern=="tcub"){wgt <- function(psi){abs((1 - abs(psi)^3)^3)}}
  if (kern=="trwt"){wgt <- function(psi){abs((1 - psi^2)^3)}}
  if (kern=="gauss"){wgt <- function(psi){exp(-((2.5*psi)^2)/2)}}

  mbar <- ifelse(nz==1,mean(z),apply(z,2,mean))
  svect <- ifelse(nz==1,stats::sd(z),apply(z,2,stats::sd))
  if (nz==1){vz <- stats::var(z)}
  if (nz>1){vz <- stats::cov(z)}
  if (distance=="euclid"&nz>1){vz <- diag(nz)}
  
  wdistance <- function(lo,la,lotarget,latarget){
    la <- 2*pi*la/360
    lo <- 2*pi*lo/360
    lotarget <- 2*pi*lotarget/360
    latarget <- 2*pi*latarget/360
    dist <- pmin(sin(la)*sin(latarget) + cos(la)*cos(latarget)*cos(lotarget-lo),  1)
    dist <- acos(dist)*3958
    return(dist)
  }
  b = !missing(bandw)
  
  wgtfn <- function(tvect){
    if (nz>1){tvect <- matrix(tvect,ncol=nz)}
    if (nz==1){d <- abs(z-tvect)}
    if (nz==2&tolower(distance)%in%c("gc","latlong")){d <- wdistance(z[,1],z[,2],tvect[1],tvect[2])}
    if (nz>=2&tolower(distance)%in%c("euclid","mahal","mahalanobis")){d <- sqrt(stats::mahalanobis(z,tvect,vz))}
    if (b==TRUE){dmax = bandw} else {dmax = stats::quantile(d,window)}
    w <- ifelse(d<=dmax,wgt(d/dmax),0)
    if (sum(w>0)<=1){
      cat("sum(w>0) <=1 for target:","\n")
      print(target)
    }
    out <- list(weights=w,dmax=dmax)
    return(out)
  }
  
  fit <- wgtfn(as.numeric(target))
  return(fit)
}

  