#' @title Target Locations for Locally Weighted Statistics
#' @description Finds a set of target points for locally weighted statistics.
#' 
#' @param x A data frame or matrix with the x and y coordinates, typically longitude and latitude.
#' @param window The window size.  Must be greater than 0 and <= 1.
#' @param kern The kernel weight function.  Choices are "tcub", "rect", "tria", "epan", "bisq", "trwt", and "gauss".
#' @param graph If TRUE, graphs the set of target points. Only works when the number of variables is <= 2.
#' @param ev If ev = "tree", uses an adaptive decision tree approach to find the targets by setting \emph{ev} = rbox() in the locfit.raw command.  
#'   The alternative is ev = "grid", in which case \emph{ev} = lfgrid() the call to locfit.raw.
#' @param addpts Additional points to be added to the target points.  Only unique points are added.  Must have the same dimension as \emph{x}.
#' 
#' @return Returns the target points.
#' 
#' @details
#' The objective for \emph{geotarget} is to identify target points for the x-y combinations. 
#' The locfit package's \emph{locfit.raw} command is used to identify the target points.  
#' The target points are identified using an adaptive decision tree approach if \emph{ev} = "tree"; see section 12.2 of Loader (1999) for details.  
#' The locfit package's \emph{locfit.raw} command sometimes fails for small window sizes.  When this happens, \emph{ev} is automatically changed 
#' to "grid" and a warning message is issued.
#'
#' @references
#' Loader, Clive. \emph{Local Regression and Likelihood.}  New York:  Springer, 1999. 
#'
#' @export
geotarget <- function(x,window=.25,kern="tcub",graph=FALSE,ev="tree",addpts){
  x <- as.matrix(x)
  n = nrow(x)
 
  worked = FALSE
  tryCatch(
  {
    if (ev=="tree"){
      fit <- locfit::locfit.raw(x,alpha=window,kern=kern,deg=1,kt="mult",ev=locfit::rbox() )
    } else {
      fit <- locfit::locfit.raw(x,alpha=window,kern=kern,deg=1,kt="mult",ev=locfit::lfgrid() )
    }
    worked = TRUE
    }, error=function(e){}
  )
  if (worked == FALSE){
   fit <- locfit::locfit.raw(x,alpha=window,kern=kern,deg=1,kt="mult",ev=locfit::lfgrid())
   warning("locfit.raw failed with ev = rbox(); ev reset to grid.")
  }
  d <- fit$mi["d"]
  target <- t(matrix(fit$eva$xev, nrow = d))

  nt = nrow(target)
  if (!missing(addpts)){
    na = nrow(addpts)
    sampvar <- c(rep(1,nt),rep(0,na))
    target <- rbind(target,addpts)
  }
  if (graph==TRUE){
    locfit::plot.eval(fit)
    if (!missing(addpts)){
      graphics::points(addpts[,1],addpts[,2],col="red",pch=19)
    }
  }

  target <- unique(target)
  return(target)
}
