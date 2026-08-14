#' @title Vertical Equity Indicator
#' @description VEI is a measure of vertical equity in assessment ratios.  It is calculated by dividing the data into 
#' equal-sized bins based on percentiles of a measure of market value. Median assessment ratios are then calculated for each bin.
#' The VEI is the percentage difference between the median assessment ratio for bins with the highest and lowest values of 
#' of the market value proxy, i.e., 100*(medratio\[nbin\]-medratio\[1\])/rmedian, where medratio\[nbin\] is the 
#' median assessment ratio for the ratios in the bin with the highest values of \emph{proxy}, medratio\[1\] is the 
#' median assessment ratio for the bin with the lowest values of \emph{proxy}, and rmedian is the median assessment ratio 
#' for the full sample. 
#' 
#' @param av The assessed value.
#' @param price The sale price.
#' @param weights  An optional vector of weights.  The weights are re-scaled to sum to 1.  (THIS OPTION HAS NOT BEEN TESTED YET.)
#' @param avwgt The amount of weight to place on assessed values (av) for the market value proxy.
#' The proxy for market value is calculated as \emph{avwgt}*av + (1-\emph{avwgt})*price.  The IAAO suggests using \emph{avwgt} = .5.
#' @param nbin The number of bins used to aggregate the data.  The bins are constructed using the quantile command:
#' q <- quantile(proxy,seq(0,1,by=1/nbin)) 
#' 
#' @param nboot Number of bootstrap iterations for constructing standard error estimates.
#' @param graph If TRUE, presents a graph with the bin values for proxy/1000 on the x-axis and the median assessment ratio 
#' for each bin on the y-axis.  100(1-p)% confidence intervals are drawn for the bin medians if \emph{nboot}>0.
#' @param p The significance level for the bootstrap confidence intervals.
#' @param sortweights If TRUE, the data set is sorted by weights*proxy rather than proxy. THIS OPTION HAS NOT BEEN TESTED YET.)
#' 
#' @return  A list with three components.  "vei" is the value of the VEI.  "meddata" is a data frame with the midpoints
#' of the market value percentiles ("marketvalue") and the median assessment ratios ("medratio") for the bins.  If \emph{nboot} > 0, 
#' the meddata data frame also includes the lower and upper bounds for the 100(1-p)% confidence intervals for the bin medians.
#' "lonorm" and "hinorm" represent the lower and upper bounds calculated using the bootstrap standard errors based on a normal distribution. 
#' The percentile method bounds are "loperc" and "hiperc".  Comparable statistics are calculated for the VEI statistic 
#' if \emph{nboot} > 0 and are stored in a data frame called "veiboot".  The entries in "veiboot" are "bootvei" (the average 
#' of the bootstrap estimates of the VEI), "bootsd" (the standard deviation), and "lonorm", "hinorm", "loperc", and "hiperc".
#' 
#' @examples
#' av <- sales$av
#' price <- sales$price
#' vei(av,price,avwgt=0)
#' vei(av,price,avwgt=.5)
#' vei(av,price,avwgt=1)
#' 
#' vei(av,price,avwgt=0,nboot=100)
#' abline(h=1,col="blue")
#' abline(h=median(av/price),col="blue",lty="dashed")
#' 
#' @export
vei <- function(av,price,weights,avwgt=0,nbin=10,nboot=0,graph=TRUE,p=0.05,sortweights=FALSE){
  if (missing(weights)){
    weights <- array(1,dim=length(av))
    sortweights = FALSE
  }
  data <- data.frame(av,price,weights)
  data <- data[stats::complete.cases(data),]
  n = nrow(data)
  data$weights <- data$weights/(n*mean(data$weights))
  data$ratio <- data$av/data$price
  rmedian = wmedian(data$ratio,data$weights)
  data$proxy <- (1-avwgt)*data$price + avwgt*data$av
  if (sortweights==TRUE){
    o <- order(data$proxy*data$weights)
    data <- data[o,]
  }

  q <- stats::quantile(data$proxy,seq(0,1,by=1/nbin))
  q[q<min(data$proxy)] <- min(data$proxy)
  q[q>max(data$proxy)] <- max(data$proxy)
  data$qvar <- findInterval(data$proxy,q, rightmost.closed=TRUE)

  wmed <- function(wdata){wmedian(wdata[,1],wdata[,2])}
  mratio <- data.frame(cbind(1:nbin,as.numeric(by(data[,c("ratio","weights")],data$qvar,wmed))))
  names(mratio) <- c("grp","medratio")
  n = nrow(mratio)
  mratio$marketvalue <- (q[-1]+q[-n])/2
  out = 100*(mratio$medratio[n]-mratio$medratio[1])/rmedian
  out <- list(vei=out,meddata=mratio[,c(3,2)])

  if (nboot>0){
    outboot <- array(0,dim=nboot)
    outmedratio <- array(0,dim=c(nboot,nbin))
    n = nrow(data)
    for (i in 1:nboot){
      obs <- sample(1:n,n,replace=TRUE,prob=data$weights)
      bootdata <- data[obs,]
      if (sortweights==TRUE){
        o <- order(data$proxy*data$weights)
        bootdata <- bootdata[o,]
      }
      fit <- vei(bootdata$av[obs],bootdata$price[obs],avwgt=avwgt,nbin=nbin,graph=FALSE,nboot=0)
      outboot[i] <- fit$vei
      outmedratio[i,] <- fit$meddata$medratio
    }
    bootsd <- stats::sd(outboot)
    lonorm <- out$vei + stats::qnorm(p/2)*bootsd
    hinorm <- out$vei + stats::qnorm(1-p/2)*bootsd
    loperc <- stats::quantile(outboot,p/2)
    hiperc <- stats::quantile(outboot,1-p/2)
    veiboot <- c(mean(outboot),bootsd,lonorm,hinorm,loperc,hiperc)
    names(veiboot) <- c("bootvei","bootsd","lonorm","hinorm","locperc","hiperc")

    medratiosd <- apply(outmedratio,2,stats::sd)
    out$meddata$lonorm <- out$meddata$medratio + stats::qnorm(p/2)*medratiosd
    out$meddata$hinorm <- out$meddata$medratio + stats::qnorm(1-p/2)*medratiosd
    out$meddata$loperc <- apply(outmedratio,2,stats::quantile,probs=p/2)
    out$meddata$hiperc <- apply(outmedratio,2,stats::quantile,probs=1-p/2)
    out <- append(out,list(veiboot=veiboot))
  }
  if (graph==TRUE){
    if (nboot>0){ylim <- range(out$meddata$loperc,out$meddata$hiperc)} else {ylim = range(mratio$medratio)}
    plot(mratio$marketvalue/1000,mratio$medratio,xlab="Market Value ($1000)",ylab="Median Assessment Ratio",
      type="b",pch=1,lwd=3,ylim=ylim)
    if (nboot>0){
      graphics::lines(mratio$marketvalue/1000,out$meddata$loperc,lwd=2,type="b",col="red",lty="dashed")
      graphics::lines(mratio$marketvalue/1000,out$meddata$hiperc,lwd=2,type="b",col="red",lty="dashed")
      graphics::legend("topright",c("Median","Confidence Interval"),col=c("black","red"),lty=c("solid","dashed"),pch=1)
    }
  }
  return(out)
}