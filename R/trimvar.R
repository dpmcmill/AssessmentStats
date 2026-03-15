#' Outlier Trimming
#'
#' Outlier trimming based on a variety of methods.
#'
#' @param x A numeric variable.
#' @param lomethod The method used to trim observations from the left side of the distribution.
#' @param lobound The trimming parameter for the left side of the distribution.
#' @param himethod The method used to trim observations from the right side of the distribution.
#' @param hibound The trimming parameter for the right side of the distribution.
#' 
#' @details
#' Options for \emph{lomethod} and \emph{himethod} include the following:
#'  
#' \emph{np}:  Nonparametric trimming.  The lower bound is q25 - \eqn{lobound \times}(q75 - q25) and the upper bound is q75 + \eqn{hibound \times}(q75 - q25).
#' 
#' \emph{sd}:  Nonparametric trimming with sd(x) used in place of q75 - q25 as the measure of standard deviation.
#' 
#' \emph{percent}:  The lowest 100\eqn{\times lobound} and highest 100\eqn{\times hibound} percent of the observation are trimmed.
#' 
#' \emph{absnum}:  The lowest \emph{lobound} and highest \emph{hibound} observations are trimmed.
#' 
#' \emph{xvalue}:  Observations with \eqn{x < lovalue} and \eqn{x > hivalue} are trimmed.
#' 
#' Different methods can be used for trimming low and high values by using different options for lomethod and himethod.
#' 
#' @return A list with the following:
#' 
#'   \item{trimobs}{A variable indicates whether a value of \emph{x} is identified as an outlier.  Outliers = 1; non-outliers or missing values of x = 0.}
#'   \item{n}{The number of non-missing values of \emph{x}.}
#'   \item{nmiss}{The number of missing values of \emph{x}.}
#'   \item{qvect}{A vector with the results of quantile(x, c(0,.25,.50,.75,1), na.rm=TRUE).}
#'   \item{lo}{The lower bound for trimming.}
#'   \item{hi}{The upper bound for trimming.}
#'   \item{nlo}{The number of non-missing observations with x < lo.}
#'   \item{nhi}{The number of non-missing observations with x > hi.}
#' 
#' @export
#' 
trimvar <- function(x,lomethod="np",lobound=3,himethod="np",hibound=3){
 ntotal = length(x)
 nmiss = sum(is.na(x))
 n = ntotal-nmiss
 qvect <- stats::quantile(x,c(0,.25,.50,.75,1),na.rm=TRUE)
 names(qvect) <- c("qmin","q25","q50","q75","qmax")
 qmin = qvect[1]
 q25 = qvect[2]
 q50 = qvect[3]
 q75 = qvect[4]  
 qmax = qvect[5]
 sd1 = q75-q25
 sd2 = stats::sd(x,na.rm=TRUE)
 
 if (lomethod=="np"){lo = q25 - lobound*sd1}
 if (lomethod=="sd"){lo = q25 - lobound*sd2}
 if (lomethod=="percent"){lo = stats::quantile(x,lobound,na.rm=TRUE)}
 if (lomethod=="absnum"){lo = stats::quantile(x,lobound/n,na.rm=TRUE)}
 if (lomethod=="xvalue"){lo = lobound}
 if (himethod=="np"){hi = q75 + hibound*sd1}
 if (himethod=="sd"){hi = q75 + hibound*sd2}
 if (himethod=="percent"){hi = stats::quantile(x,hibound,na.rm=TRUE)}
 if (himethod=="absnum"){hi = stats::quantile(x,1-hibound/n,na.rm=TRUE)}
 if (himethod=="xvalue"){hi = hibound}
 
 trimobs <- ifelse(x<lo|x>hi,1,0)
 trimobs[is.na(x)] <- 0
 nlo = sum(x<lo,na.rm=TRUE)
 nhi = sum(x>hi,na.rm=TRUE)
 names(lo) <- names(hi) <- NULL
   
 out <- list(trimobs,n,nmiss,qvect,lo,hi,nlo,nhi)
 names(out) <- list("trimobs","n","nmiss","qvect","lo","hi","nlo","nhi")
 return(out)
}

