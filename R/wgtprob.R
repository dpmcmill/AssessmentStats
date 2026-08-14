#' @title Inverse Probability Weights Based on Kernel Densities or Propensity Scores
#' @description Inverse probability weights for continuous variables.
#' 
#' @param vnames The name of the variable or variables used to define the categories.
#' @param treatvarname The name of the variable indicating whether an observation belongs in the "treatment" group.
#'  The values of the variable must equal TRUE for the treatment observations (group 1) and FALSE for the
#'  untreated observations (group 0).
#' @param data The data frame.
#' @param type Choice of "density", "propensity", or "user".  See \emph{details}. 
#' @param trim The proportion of weights to trim, e.g., \emph{trim} = 0.025.  
#' The upper and lower 100\emph{trim} percent of the weights are set to zero.
#' @param ... Options to be passed to the \emph{density} or \emph{kde} command when \emph{type} = "density". 
#'
#' @return The vector of weights. The weights are adjusted to sum to 1. 
#' 
#' @details
#' Inverse probability weights are defined as p0/p1, where p0 is the probability that an observation occurs in the population and p1 is
#' the probability that it occurs in the subset of "treated" observations.  In the assessment ratio context, the "treated" are those observations for which 
#' assessment ratios are observed, while the population is the full assessment roll of comparable properties.
#'
#' The \emph{wgtprob} command constructs inverse probability weights for continuous variables. There are two primary alternatives:
#'
#'
#' (1) Kernel density functions.  Let \eqn{x_i} represent the value of \emph{vnames} for the \emph{i}th observation in the
#' set of treated observations (or the set of values if \emph{vnames}includes more than one variable).  The kernel density value
#' for \eqn{x_i} using the treated observations is \eqn{f_{1i}}, and the density for \eqn{x_i} using all the observations in
#' \emph{data} (including the treated observations) is \eqn{f_{0i}}. The inverse probability weight for \eqn{x_i} is 
#' \eqn{w_i = f_{0i}/f_{1i}}.
#'
#' By default, the kernel density functions are calculated using the \emph{density} command from the base R package
#' when \emph{vnames} includes a single variable.  The \emph{kde} command from the \emph{ks} package is used to calculate 
#' the kernel densities when more than one variable is listed in \emph{vnames}.  By default, the base set of options 
#' for \emph{density} and \emph{kde} are used by the \emph{wgtprob} command.  
#' The options for either the \emph{density} or \emph{kde} command can be varied by listing them in the call to \emph{wgtprob}.
#' Trimming is highly recommended for weights based on kernel densities because the weights may be unreliable 
#' at the tails of the distribution.
#'
#' The \emph{type} = "user" option also makes it possible to provide kernel density estimates directly to \emph{wgtprob} rather than
#' calculating them within the function. The \emph{vnames} option has a special structure in this case:  it must have a length of 2, 
#' with the first entry providing the name of the variable with the density estimates calculated with the treatment observations only, 
#' while the second entry provides the name of the variable with the density estimates calculated with at the values of the treatment observations
#' but with the full data set.  See the examples section for an illustration.
#' 
#' (2) Propensity scores.  Only one variable is allowed for \emph{vnames} in this case, and the variable is interpreted as 
#' the probability that an observation is "treated".  
#'
#' As only the treated observations are needed for \emph{type} = "user" and \emph{type} = "propensity, the \emph{wgtprob}
#' command works if \emph{data} is restricted to the treated observations (in which case \emph{treatvarname} is unnecessary)
#' Alternatively, the full data set can be provided, in which case the \emph{treatvarname} option is needed to indicate
#' which observations are part of the treatment group.  The approaches to specifying \emph{data} differ in that the output 
#' variable is the same length as the number of treatment observations if \emph{data} is restricted to those observations, 
#' while it has the same number of observations as the full data set in the second case.
#'
#' @examples
#' \dontrun{
#' sales$sale = TRUE
#' nonsales$sale = FALSE
#' nonsales$price <- NA
#' datafull <- rbind(sales[,names(nonsales)],nonsales)
#' datafull$lnav <- log(datafull$av)
#' datafull$wgt1 <- wgtprob("lnav","sale",datafull,type="density",trim=0.01)
#' datafull$wgt2 <- wgtprob(c("longitude","latitude"),"sale",datafull,type="density",trim=0.01)
#' datafull$lnav2 <- (datafull$lnav^2)/10
#' datafull$lnav3 <- (datafull$lnav^3)/100
#' fit <- glm(sale~lnav+lnav2+lnav3+factor(neigh),family=binomial(link="probit"),data=datafull)
#' datafull$p1 <- fitted(fit)
#' datafull$wgt3 <- wgtprob("p1","sale",datafull,type="propensity")
#' summary(datafull[,c("wgt1","wgt2","wgt3")])
#' 
#' avdata <- datafull[datafull$sale,]
#' avstats(avdata$av,avdata$price)
#' avstats(avdata$av,avdata$price,weights=avdata$wgt1)
#' avstats(avdata$av,avdata$price,weights=avdata$wgt2)
#' avstats(avdata$av,avdata$price,weights=avdata$wgt3)
#'
#' # Example with type="user":
#' fit1 <- density(datafull$lnav[datafull$sale])
#' fit0 <- density(datafull$lnav)
#' # Interpolate to other sale data points:
#' f1 <- stats::splinefun(fit1$x,fit1$y,method="natural")
#' f0 <- stats::splinefun(fit0$x,fit0$y,method="natural")
#' datafull$p1 <- datafull$p0 <- NA
#' datafull$p1[datafull$sale] <- f1(datafull$lnav[datafull$sale])
#' datafull$p0[datafull$sale] <- f0(datafull$lnav[datafull$sale])
#' datafull$wgt4 <- wgtprob(c("p1","p0"),"sale",datafull,type="user",trim=0.01)
#' cor(datafull$wgt1[datafull$sale],datafull$wgt4[datafull$sale])
#' }
#' @export
wgtprob <- function(vnames,treatvarname,data,type=c("density","propensity","user"),trim=.01,...){
  if (missing(treatvarname)){
    if (type%in%c("propensity","user")){
      data$treatvarname <- TRUE
    } else {
      stop("treatvarname is missing")
    }
  }

  if (inherits(data[,treatvarname],"logical")==FALSE){stop("treatvarname must be a logical, T-F variable")}
  treatvar <- data[,treatvarname]
  nk = length(vnames)

  if (type=="user"){
    wgt <- array(NA,dim=nrow(data))
    wgt[treatvar] <- data[treatvar,vnames[2]]/data[treatvar,vnames[1]]
  }

  if (type=="propensity"){
    if (nk>1){stop("vnames can only have one value when type = propensity")}
    wgt <- array(NA,dim=nrow(data))
    wgt[treatvar] <- (1-data[treatvar,vnames])/data[treatvar,vnames]
  } 

  if (type=="density"){
    args1 <- args0 <- list(...)
    args1$x <- data[treatvar,vnames]
    args0$x <- data[,vnames]
    if (nk==1){
      fit1 <- do.call(stats::density,args1)
      fit0 <- do.call(stats::density,args0)    
      f1 <- stats::splinefun(fit1$x,fit1$y,method="natural")
      f0 <- stats::splinefun(fit0$x,fit0$y,method="natural")
      wgt <- array(NA,dim=nrow(data))
      wgt[treatvar] <- f0(args1$x)/f1(args1$x)
    }
    if (nk>1){
      wgt <- array(NA,dim=nrow(data))
      args1$eval.points <- args0$eval.points <- args1$x
      fit1 <- do.call(ks::kde,args1)
      fit0 <- do.call(ks::kde,args0)    
      wgt[treatvar] <- fit0$estimate/fit1$estimate
    }
  }

  wgt[is.infinite(wgt)] <- 0

  if (trim>0){
    q <- stats::quantile(wgt[treatvar],c(trim,1-trim))
    sampvar <- wgt[treatvar]<q[1] | wgt[treatvar]>q[2]
    wgt[treatvar][sampvar] <- 0
  }
  wsum = sum(wgt[treatvar])
  wgt[treatvar] <- wgt[treatvar]/wsum
  return(wgt)
}

