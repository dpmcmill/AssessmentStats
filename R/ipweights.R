#' @title Inverse Probability Weights
#' @description Inverse probability weights for discrete and continuous variables or for propensity scores.
#'
#' @param var1 Values of a variable in the subsample of "treated" observations.
#' 
#' @param var0 Values of the variable for the full sample, including the "treated" obserations.
#' 
#' @param type The type of variable.  One of "discrete", "continuous", "density", or "propensity". See \emph{details} for more information.
#' 
#' @param brks The boundaries between break points for the counts. Applies when \emph{type} = "continous".
#' If \emph{brks} is not specified and \emph{type} = "continuous", \emph{brks} is set to quantile(var0, seq(0,1,.025)).
#' 
#' @param args1 A list of arguments for the \emph{density} function for \emph{var1} when \emph{type} = "density", e.g., args1 = list(adjust = 1.5).
#'
#' @param args0 A list of arguments for the \emph{density} function for \emph{var0} when \emph{type} = "density".
#'
#' @param trim The proportion of weights to trim, e.g., \emph{trim} = 0.025.  The upper and lower 100\emph{trim} percent of the weights are either set 
#' to zero or are replaced with constant values, depending on \emph{trimzero}.
#'
#' @param trimzero  If \emph{trimzero} = TRUE, the upper and lower 100\emph{trim} percent of the weights are replaced by zeros, after which the weights
#' are transformed to sum to 1.  If \emph{trimzero} = FALSE, the weights in the tails are replaced by constant values that reflect their sample proportions.
#'
#' @return The vector of weights.  
#' 
#' @details
#' Inverse probability weights are defined as p0/p1, where p0 is the probability that an observation occurs in the population and p1 is
#' the probability that it occurs in the subset of "treated" observations.  In the assessment ratio context, the "treated" are those observations for which 
#' assessment ratios are observed, while the population is the full assessment roll of comparable properties.
#'
#' The \emph{type} option determines which of the following methods are used to calculate the weights:
#' 
#' 1. \emph{type} = "discrete".  Applies to discrete variables, such as census tracts or neighborhoods.
#' The tables nvect0 = table(var0) and nvect1 = table(var1) are the basis for the probability weights.
#' Defining n0 = length(var0) and n1 = length(var1), the probabilities are p0 = nvect/n0 and p1 = nvect1/n1, and the inverse probability weights
#' for these groups are p0/p1.  These weights are then matched with \emph{var1}, and the values are normalized to sum to 1.  
#' 
#' 2. \emph{type} = "continuous".  Applies to continuous variables, such as a measure of market values.
#' The \emph{var0} and \emph{var1} variables are divided into categories based on \emph{findInterval(var0)}, after which 
#' weights are determined as in the case of discrete variables.  If \emph{brks} is not provided and \emph{discrete} = FALSE, \emph{brks} is
#' set to seq(0,1,0.10).  min(var0) is added to \emph{brks} if min(var0) < min(brks) and the max(var0) is added to \emph{brks} if max(var0) > max(brks).  
#' 
#' 3. \emph{type} = "density". The \emph{density} function is used to calculate kernel density estimates for \emph{var1} and \emph{var0}.
#' If \emph{args1} and \emph{args0} are not specified, all default values are used for the \emph{density} functions.
#' The akima package's \emph{aspline} function is used to interpolate the estimated densities to each value of \emph{var1}.
#' Denoting the estimated densities by \eqn{f_{1i}} and \eqn{f_{0i}}, the weights are defined as \eqn{f_{0i}/f_{1i}}, transformed to sum to 1.
#' Trimming is highly recommended for this option because the weights may be unreliable at the tails of the distribution.
#' 
#' 4. \emph{type} = "propensity".  In this case, \emph{var1} is interpreted as the probability that the observation is "treated", 
#' and \emph{var0} is ignored.  The weights are defined as (1-\emph{var1})/\emph{var1}, transformed to sum to 1.
#' 
#' @examples
#' sales$sale <- TRUE
#' nonsales$sale <- FALSE
#' # ipweights option var1 has "treated" -- sales.
#' # ipweights option var0 has both "treated" and "non-"treated" -- sales AND non-sales
#' table(sales$taxkey%in%nonsales$taxkey)
#' avfull <- rbind(nonsales,sales[,names(nonsales)])
#' sales$lnav <- log(sales$av)
#' avfull$lnav <- log(avfull$av)
#' sales$wgt1 <- ipweights(sales$geoid20,avfull$geoid20,type="discrete")
#' sales$wgt2 <- ipweights(sales$lnav,avfull$lnav,type="continuous",trim=0.01,trimzero=TRUE)
#' sales$wgt3 <- ipweights(sales$lnav,avfull$lnav,type="density",trim=0.01,trimzero=TRUE)
#' avfull$sale <- avfull$taxkey%in%sales$taxkey
#' avfull$lnav2 <- (avfull$lnav^2)/10
#' avfull$lnav3 <- (avfull$lnav^3)/100
#' fit1 <- glm(sale~lnav+lnav2+lnav3,family=binomial(link="probit"),data=avfull)
#' summary(fit1)
#' avfull$p1 <- fitted(fit1)
#' fit2 <- glm(sale~lnav+lnav2+lnav3+factor(neigh),family=binomial(link="probit"),data=avfull)
#' summary(fit2)
#' avfull$p2 <- fitted(fit2)
#' sales <- merge(sales,avfull[,c("taxkey","p1","p2")],by="taxkey")
#' sales$wgt4 <- ipweights(sales$p1,avfull$p1,type="propensity",trim=0.01,trimzero=TRUE)
#' sales$wgt5 <- ipweights(sales$p2,avfull$p2,type="propensity",trim=0.01,trimzero=TRUE)
#' o <- order(sales$lnav)
#' sales <- sales[o,]
#' plot(sales$lnav,1000*sales$wgt2,xlab="Log AV",ylab="1000 x Weight",
#'   ylim=1000*range(sales[,c("wgt2","wgt3","wgt4")]))
#' lines(sales$lnav,1000*sales$wgt3,type="l",lwd=3,col="red")
#' lines(sales$lnav,1000*sales$wgt4,type="l",lwd=3,col="blue")
#' legend("topright",c("Continuous","Density","Propensity"),lwd=2,
#'   col=c("black","red","blue"))
#' summary(sales[,c("wgt1","wgt2","wgt3","wgt4","wgt5")])
#' round(avstats(sales$av,sales$price),5)
#' round(avstats(sales$av,sales$price,weights=sales$wgt1),5)
#' round(avstats(sales$av,sales$price,weights=sales$wgt2),5)
#' round(avstats(sales$av,sales$price,weights=sales$wgt3),5)
#' round(avstats(sales$av,sales$price,weights=sales$wgt4),5)
#' round(avstats(sales$av,sales$price,weights=sales$wgt5),5)
#' 
#' @export
ipweights <- function(var1,var0,type,brks,args1,args0,trim=0,trimzero=TRUE){

  var1 <- var1[!is.na(var1)]
  n1 = length(var1)
  if (missing(var0)&type=="propensity"){var0 <- var1}
  var0 <- var0[!is.na(var0)]
  n0 = length(var0)
  if (trim>0 & type!="discrete"){
    q <- stats::quantile(var0,c(trim,1-trim))
    samplo <- !is.na(var1) & var1<q[1]
    samphi <- !is.na(var1) & var1>q[2]
  }

  if (type=="continuous"){
    if (missing(brks)){brks <- stats::quantile(var0,seq(0,1,.025))}
    if (min(var0) < min(brks)){brks[1] <- min(var0)}
    if (max(var0) > max(brks)){brks[length(brks)] <- max(var0)}
    var0 <- findInterval(var0,brks,rightmost.closed=TRUE)
    var1 <- findInterval(var1,brks,rightmost.closed=TRUE)
  }

  if (type%in%c("continuous","discrete")){
    nvect1 <- table(var1)
    nvect0 <- table(var0)
    if (length(nvect1)<length(nvect0)){
      nvect2 <- nvect0
      i = rownames(nvect0)[which(!rownames(nvect0)%in%rownames(nvect1))]
      nvect2[!rownames(nvect2)%in%i] <- nvect1
      nvect2[rownames(nvect2)%in%i] <- 0
      nvect1 <- nvect2
      rm(nvect2)
    }
    vnames <- rownames(nvect1)
    nvect0 <- as.numeric(nvect0)
    nvect1 <- as.numeric(nvect1)
    p1 <- nvect1/n1
    p0 <- nvect0/n0
    wgt1 <- p0/p1
    wgt <- array(NA,dim=length(var1))
    for (i in 1:length(wgt1)){
      sampvar <- var1==vnames[i]
      wgt[sampvar] <- wgt1[i]
    }
  }

  if (type=="density"){
    if (missing(args1)){args1 <- list()}
    if (missing(args0)){args0 <- list()}
    args1$x <- var1
    args0$x <- var0
    fit1 <- do.call(stats::density,args1)
    fit0 <- do.call(stats::density,args0)
    dens1 <- akima::aspline(fit1$x,fit1$y,var1)$y
    dens0 <- akima::aspline(fit0$x,fit0$y,var1)$y
    wgt <- dens0/dens1
  }

  if (type=="propensity"){
    wgt <- (1-var1)/var1
    wgt[is.infinite(wgt)] <- 0
  }

  if (trim>0&type!="discrete"){
    if (trimzero==TRUE){
      wgt[samplo==TRUE|samphi==TRUE] <- NA
    } else {
      wsumlo = sum(wgt[samplo])
      wsumhi = sum(wgt[samphi])
      wgt[samplo] <- wsumlo/sum(samplo)
      wgt[samphi] <- wsumhi/sum(samphi)
    }
  }

  wsum <- sum(wgt,na.rm=TRUE)
  wgt <- wgt/wsum
  wgt[is.na(wgt)] <- 0
  return(wgt)
}