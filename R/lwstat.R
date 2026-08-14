#' @title{Locally Weighted Assessment Statistics}
#'
#' @description{Estimates locally weighted versions of statistics estimated using the \emph{avstats}, \emph{avprd}, \emph{aro}, or \emph{aro} command.}
#'  
#' @param av The assessed value.
#' @param price The sale price.
#' @param z The location variable or variables, typically longitude and latitude.  Can be a single variable or two variables stored as a data frame or matrix.
#' @param fn The function used to calculate the statistic.  The arguments for the function must include "av" and "price".
#' 
#' @param window Window size.   Default:  0.25.  Can also be a vector with the same dimension as \emph{target}, thereby allowing for different window
#' sizes in different regions.  If \emph{window} has more than one value and \emph{target} is not specified direclty, the window size is set 
#' to min(\emph{window}) when finding the set of target points.
#' 
#' @param kern Kernel weighting functions.  Default is the tri-cube. 
#' Options include  "rect", "tria", "epan", "bisq", "tcub", "trwt", and "gauss".
#' 
#' @param target If \emph{target} is missing, the \emph{geotarget} command is called to form the target points. 
#' All observations are used as the target if \emph{target} = "all". The \emph{bandw} option is ignored when finding target points.
#' 
#' @param interpolate The statistics are interpolated from the target points to all values of \emph{z} unless \emph{interpolate} = FALSE or \emph{target} = "all".
#' The akima package is used for interpolation.  The interpolation command is \emph{aspline} when \emph{z} is a single variable 
#' and \emph{interpp} when \emph{z} has two variables.
#' 
#' @param interpolate.sd If TRUE, standard errors and confidence intervals are interpolated to all values of \emph{z}.
#' Applies if \emph{nboot} > 0, \emph{interpolate} = TRUE, and and \emph{target} is not equal to "all".
#'
#' @param distance Options:  "euclid", "mahal", or "latlong" for Euclidean, Mahalanobis, or "great-circle" geographic distance.   
#' If \emph{distance} = "latlong", longitude is assumed to be the first variable in \emph{z}, and the variables are assumed to be expressed in degrees.
#'
#' @param bandw  A fixed bandwidth rather than a window size.  Overrides the \emph{window} option.  The bandwidth is expressed in miles if 
#' \emph{distance} = "latlong". 
#'
#' @param args.interpol A list with arguments for the function used for interpolation.  The function is \emph{aspline} when \emph{z} is a single variable 
#' and \emph{interpp} when \emph{z} has two variables.  If \emph{z} is a single variable, the base is changed to \emph{args.interpol} = list().
#' 
#' @param weights A additional set of weights.  The \emph{weights} option changes \eqn{w_{ij}(z)} -- the vector of local weights for observation i 
#' at target location j -- to \eqn{w_{ij}(z) \times weights_i}. The weights are then normalized to sum to 1.  This specification is equivalent to
#' a product kernel where the second part, \emph{weights}, does not vary with \emph{z}.  It is intended for the case where \emph{weights} is constructed
#' using the \link{ipweights} function.
#'
#' @param args.ipweights A list of arguments for the \emph{ipweights} function.  The list must include \emph{var1}, \emph{var0}, and \emph{type}.  
#' In addition, the list must include the set of locations for the \emph{var0} sample, \emph{z}. For each target point,  
#' the sample for \emph{var1} is limited to the set of observations receiving positive weights, while the sample for \emph{var0} is limited
#' to the set of observations that are within the area defined by the window size or bandwidth.
#' The examples section shows how the list is specified.  
#'
#' @param nboot Number of bootstrap iterations for standard errors.
#' @param p The p-value for confidence intervals.  Applicable if \emph{nboot} >0.
#' 
#' @param ... Other arguments for the statistic command.
#'  
#' @return
#' \item{stats.all}{The array or matrix of values of the statistic at each location in \emph{z}.}
#'  
#' \item{stats.target}{The array or matrix of values of the statistic at each target location.}
#' 
#' \item{target}{The target points.}
#'
#' @details
#' The \emph{lwstat} command estimates a locally weighted version of the \emph{avstats}, \emph{avprd}, \emph{aro}, or \emph{aro} command..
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
#' After calculating the weighted statistics at each target point, the results are interpolated to each observation in the
#' data set using the akima package's \emph{interpp} command.
#'
#' @examples
#' fit1 <- lwstat(sales$av,sales$price,sales[,c("longitude","latitude")],window=.25,fn="avprd")
#' # Inverse probability weights using all of nonsales to define weights
#' sales$lnav <- log(sales$av)
#' nonsales$lnav <- log(nonsales$av)
#' ipvar <- ipweights(sales$lnav,nonsales$lnav,type="density",trim=0.01)
#' fit2 <- lwstat(sales$av,sales$price,sales[,c("longitude","latitude")],window=.50,
#'  fn="avprd",weights=ipvar)
#' # Inverse probability weights with weights based on nonsales in the windows around target points.
#' iplist <- list(var1=sales$lnav,var0=nonsales$lnav,type="density",trim=0.01,
#'   z=nonsales[,c("longitude","latitude")])
#' fit3 <- lwstat(sales$av,sales$price,sales[,c("longitude","latitude")],window=.50,
#'  fn="avprd",args.ipweights=iplist)
#' summary(fit1$stats.all)
#' summary(fit2$stats.all)
#' summary(fit3$stats.all)
#' @export
lwstat <- function(av,price,z,fn="avstats",window=.25,target,kern="tcub",interpolate=TRUE,interpolate.sd=TRUE,
  distance="latlong",bandw,args.interpol=list(duplicate="mean"),weights,args.ipweights,nboot=0,p=.05,...){
  call <- match.call()
  args <- list(...)

  n = length(av)
  nz = ncol(as.matrix(z))
  if (missing(target)){target <- geotarget(z,window=min(window),kern=kern,graph=FALSE)}
  targetall <- identical(target,"all")
  if (targetall==TRUE){
    target <- z
    interpolate = FALSE
  }
  nt = nrow(target)
  if (nz==1){
    if (identical(names(args),"duplicate")){args.interpol <- list()}
    args.interpol$duplicate = NULL
  }  
  if (length(window)==1){window <- array(window,dim=nt)}
  if (length(window)!=nt){
    window = array(window[1],dim=nt)
    warning("window set to window[1] because it does not match the number of target points")
  }
 
  args$av <- av
  args$price <- price
  fitbase <- do.call(fn,args)
  if (fn=="avstats"){nstat = 7} else {nstat = 1}
  
######
######

  out.target <- array(NA,dim=c(nt,nstat))
  for (i in 1:nt){
    if (nz==1){target_i = target[i]} else {target_i <- target[i,]}
    if (missing(bandw)){
      fit <- locweights(z,target_i,window[i],kern,distance)
    } else {
      fit <- locweights(z,target_i,window[i],kern,distance,bandw)
    }
    wvar <- fit$weights
    dmax <- fit$dmax
    sampvar <- wvar>0
    if (!missing(weights)){
      wvar[sampvar] <- wvar[sampvar]*weights[sampvar]
      wvar[sampvar] <- wvar[sampvar]/sum(wvar[sampvar])
    }
    if (!missing(args.ipweights)){
      argsnew <- args.ipweights
      argsnew$var1 <- args.ipweights$var1[sampvar]
      samp0 <- locweights(argsnew$z,target_i,window[i],kern,distance,bandw=dmax)$weights > 0
      argsnew$var0 <- args.ipweights$var0[samp0]
      argsnew$z <- NULL
      ipwgts <- do.call(ipweights,argsnew)
      wvar[sampvar] <- wvar[sampvar]*ipwgts
      wvar[sampvar] <- wvar[sampvar]/sum(wvar[sampvar])
    }
    args$av <- av[sampvar]
    args$price <- price[sampvar]
    args$weights <- wvar[sampvar]
    fit <- do.call(fn,args)
    out.target[i,] = fit[1:nstat]
  }



  interpolfn <- function(outz){
    if (nz==1){
      args.interpol$y <- outz
      out <- do.call(akima::aspline,args.interpol)$y
    } else {
      args.interpol$z <- outz
      out <- do.call(akima::interpp,args.interpol)$z
      sampvar <- is.na(out)
      if (any(is.na(out))){
        fit <- stats::lm(out~z[,1]+z[,2])
        out[sampvar] <- fit$coef[1] + fit$coef[2]*z[sampvar,1] + fit$coef[3]*z[sampvar,2]
      }
    }
    return(out)
  }

  if (targetall==TRUE){out <- out.target}
  if (interpolate==TRUE){
    out.all <- array(NA,dim=c(n,nstat))
    if (nz==1){
      args.interpol$x <- target
      args.interpol$xout <- z
    } else {
      args.interpol$x <- target[,1]
      args.interpol$y <- target[,2]
      args.interpol$xo <- z[,1]
      args.interpol$yo <- z[,2]
    }
    for (j in 1:nstat){
      out.all[,j] <- interpolfn(out.target[,j])
    }
  } 

  if (fn=="avstats"){
    colnames(out.target) <- c("mean","median","wmean","wmedian","cod","wcod","prd")
    rownames(out.target) <- 1:nrow(out.target)
    if (interpolate==TRUE){
      colnames(out.all) <- colnames(out.target)
      rownames(out.all) <- 1:nrow(out.all)
    }
  } else {
    out.target <- as.numeric(out.target)
    if (interpolate==TRUE){out.all <- as.numeric(out.all)}
  }
  if (interpolate==TRUE){
    out <- list(stats.all=out.all,stats.target=out.target,target=target,call=call)
  } else {
    out <- list(stats.target=out.target,target=target,call=call)
  }

  if (nboot>0&nstat==1){
    abase <- av
    pbase <- price
    zbase <- z
    call[["nboot"]] <- NULL
    call[["interpolate"]] <- FALSE
    call[["target"]] <- target
    out$call <- call
    outboot <- array(0,dim=c(abs(nboot),nt))
    for (i in 1:abs(nboot)){
      obs <- sample(1:n,n,replace=TRUE)
      av <- abase[obs]
      price <- pbase[obs]
      if (nz==1){z <- zbase[obs]} else {z <- zbase[obs,]}
      outboot[i,] <- eval(call)$stats.target
    }
    bootsd.target <- apply(outboot,2,stats::sd)
    lonorm.target <- out.target + stats::qnorm(p/2)*bootsd.target
    hinorm.target <- out.target + stats::qnorm(1-p/2)*bootsd.target
    loperc.target <- apply(outboot,2,function(x){stats::quantile(x,p/2)})
    hiperc.target <- apply(outboot,2,function(x){stats::quantile(x,1-p/2)})
    outnew <- list(bootsd.target,lonorm.target,hinorm.target,loperc.target,hiperc.target)
    names(outnew) <- c("bootsd.target","lonorm.target","hinorm.target","loperc.target","hiperc.target")
    out <- append(out,outnew)
    if (interpolate.sd==TRUE&targetall==FALSE){
      bootsd <- interpolfn(bootsd.target)
      lonorm <- interpolfn(lonorm.target)
      hinorm <- interpolfn(hinorm.target)
      loperc <- interpolfn(loperc.target)
      hiperc <- interpolfn(hiperc.target)
      outnew <- list(bootsd,lonorm,hinorm,loperc,hiperc)
      names(outnew) <- c("bootsd","lonorm","hinorm","loperc","hiperc")
      out <- append(out,outnew)
    }
  }
  if (nboot>0&nstat>1){
    abase <- av
    pbase <- price
    zbase <- z
    call[["nboot"]] <- NULL
    call[["interpolate"]] <- FALSE
    call[["target"]] <- target
    out$call <- call
    outboot <- vector("list",nstat)
    for (i in 1:nstat){
      outboot[[i]] <- array(0,dim=c(nboot,nt))
    }
    for (i in 1:nboot){
      obs <- sample(1:n,n,replace=TRUE)
      av <- abase[obs]
      price <- pbase[obs]
      if (nz==1){z <- zbase[obs]} else {z <- zbase[obs,]}
      fit <- eval(call)$stats.target
      for (j in 1:nstat){
        outboot[[j]][i,] <- eval(call)$stats.target
      }
    }
    bootsd.target <- lonorm.target <- hinorm.target <- loperc.target <- hiperc.target <- array(0,dim=c(nt,nstat))
    colnames(bootsd.target) <- colnames(lonorm.target) <- colnames(hinorm.target) <- 
      colnames(loperc.target) <- colnames(hiperc.target) <- colnames(out.target)
    for (j in 1:nstat){
      bootsd.target[,j] <- apply(outboot[[j]],2,stats::sd)
      if (nstat==1){
        lonorm.target[,j] <- out.target + stats::qnorm(p/2)*bootsd.target
        hinorm.target[,j] <- out.target + stats::qnorm(1-p/2)*bootsd.target
      } else {
        lonorm.target[,j] <- out.target[,j] + stats::qnorm(p/2)*bootsd.target[,j]
        hinorm.target[,j] <- out.target[,j] + stats::qnorm(1-p/2)*bootsd.target[,j]
      }
      loperc.target[,j] <- apply(outboot[[j]],2,function(x){stats::quantile(x,p/2)})
      hiperc.target[,j] <- apply(outboot[[j]],2,function(x){stats::quantile(x,1-p/2)})
    }
    outnew <- list(bootsd.target,lonorm.target,hinorm.target,loperc.target,hiperc.target)
    names(outnew) <- c("bootsd.target","lonorm.target","hinorm.target","loperc.target","hiperc.target")
    out <- append(out,outnew)
    if (interpolate.sd==TRUE&targetall==FALSE){
      bootsd <- lonorm <- hinorm <- loperc <- hiperc <- array(0,dim=c(n,nstat))
      colnames(bootsd) <- colnames(lonorm) <- colnames(hinorm) <- colnames(loperc) <- colnames(hiperc) <- colnames(out.target)
      for (j in 1:nstat){
        bootsd[,j] <- interpolfn(bootsd.target[,j])
        lonorm[,j] <- interpolfn(lonorm.target[,j])
        hinorm[,j] <- interpolfn(hinorm.target[,j])
        loperc[,j] <- interpolfn(loperc.target[,j])
        hiperc[,j] <- interpolfn(hiperc.target[,j])
      }
      outnew <- list(bootsd,lonorm,hinorm,loperc,hiperc)
      names(outnew) <- c("bootsd","lonorm","hinorm","loperc","hiperc")
      out <- append(out,outnew)
    }
  }

  return(out)
}