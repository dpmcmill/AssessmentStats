#' Assessment Roll
#'
#' The full assessment roll for the census tracts and property classes in \emph{avfull} in 2013.
#'
#' @name avfull
#' @docType data
#' @format
#' A data frame with 22,488 rows and 11 columns:
#' \describe{
#' \item{\code{pin}}{The property identification number.} 
#' \item{\code{av}}{The assessed value for tax year 2023.}
#' \item{\code{city}}{The city.}
#' \item{\code{ctract}}{The 2020 census tract.}
#' \item{\code{exempt}}{The property tax exemption value.}
#' \item{\code{latitude}}{Latitude in degrees.}
#' \item{\code{longitude}}{Longitude in degrees.}
#' \item{\code{tax}}{The property tax bill for 2023.}
#' \item{\code{taxcode}}{The code for the tax district in which the property is located.  Properties located in the same tax district have the same tax rate.}
#' \item{\code{taxhat}}{The tax calculated using the formula \eqn{taxhat = taxrate \times pmax(av - E, 0)/100}.}
#' \item{\code{taxrate}}{The tax rate, a percentage.}
#' }
#' @details
#' The data set includes the full assessment roll for developed residential properties for Moraine and West Deerfield township in Lake County, IL, for2023.
#' The data set is a subset of a data set downloaded from \url{https://data-lakecountyil.opendata.arcgis.com/}.  
"avfull"

