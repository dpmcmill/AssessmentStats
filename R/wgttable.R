#' @title Inverse Probability Weights Based on Discrete Variables
#' @description Inverse probability weights for discrete variables, calculated using the table command.
#' 
#' @param vnames The name of the variable or variables used to define the categories.
#' @param treatvarname The name of the variable indicating whether an observation belongs in the "treatment" group.
#'  The values of the variable must equal TRUE for the treatment observations (group 1) and FALSE for the
#'  untreated observations (group 0).
#' @param data The data frame.
#' @param minnum The minimum number of observations required in a category for the treated observations.  
#' The weights are set to missing for categories with fewer than \emph{minnum} observations.
#' 
#' @return The vector of weights.  The weights are adjusted to sum to 1.
#' 
#' @details
#' Inverse probability weights are defined as p0/p1, where p0 is the probability that an observation occurs in the population and p1 is
#' the probability that it occurs in the subset of "treated" observations.  In the assessment ratio context, the "treated" are those observations for which 
#' assessment ratios are observed, while the population is the full assessment roll of comparable properties.
#'
#' @examples
#' sales$sale = TRUE
#' nonsales$sale = FALSE
#' nonsales$price <- NA
#' datafull <- rbind(sales[,names(nonsales)],nonsales)
#' datafull$wgt1 <- wgttable("ward","sale",datafull)
#' datafull$wgt2 <- wgttable(c("ward","multi"),"sale",datafull,minnum=10)
#'
#' # Example with a continuous variable, av:
#' brks <- stats::quantile(datafull$av,seq(0,1,.025))
#' datafull$avgrp <- findInterval(datafull$av,brks,rightmost.closed=TRUE)
#' datafull$wgt3 <- wgttable("avgrp","sale",datafull)
#' summary(datafull[,c("wgt1","wgt2","wgt3")])	
#' 
#' avdata <- datafull[datafull$sale,]
#' avstats(avdata$av,avdata$price)
#' avstats(avdata$av,avdata$price,weights=avdata$wgt1)
#' avstats(avdata$av,avdata$price,weights=avdata$wgt2)
#' avstats(avdata$av,avdata$price,weights=avdata$wgt3)
#' @export
wgttable <- function(vnames,treatvarname,data,minnum){
  if (inherits(data[,treatvarname],"logical")==FALSE){stop("Class is not logical for data[,treatvarname]")}
  idfn <- function(x){
    if (any(is.na(x))){
      out <- NA
    } else {
      out <- paste0(as.character(x),collapse=" ")
    }
    return(out)
  }
  nvar = length(vnames)
  if (nvar>1){
    data$idvar <- apply(data[,vnames],1,idfn)
  } else {
    data$idvar <- data[,vnames]
  }
  data$idvar <- as.character(data$idvar)
  treatvar <- data[,treatvarname]
  data$obsnum <- 1:nrow(data)
	
  nvect1 <- table(data$idvar[treatvar==FALSE])
  nvect0 <- table(data$idvar[treatvar==TRUE])
  if (!missing(minnum)){
    sampvar <- as.numeric(nvect1)>=minnum
    nvect1 <- nvect1[sampvar]
    nvect0 <- nvect0[sampvar]
  }
  p1 <- as.numeric(nvect1)/sum(nvect1)
  p0 <- as.numeric(nvect0)/sum(nvect0)
  ndata <- data.frame(rownames(nvect1),p1/p0)
  names(ndata) <- c("idvar","wgt")

  data <- data.frame(merge(data.table::data.table(data),data.table::data.table(ndata),by="idvar",all.x=TRUE))
  o <- order(data$obsnum)
  wgt <- data$wgt[o]
  wgt[treatvar==FALSE] <- NA
  wsum = sum(wgt,na.rm=TRUE)
  wgt <- wgt/wsum
  return(wgt)
}
