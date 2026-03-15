#' Assessment Data
#'
#' Assessment and sales data for Moraine and West Deerfield townships in Lake County, IL, for tax year 2023.
#'
#' @name avdata
#' @docType data
#' @format
#' A data frame with 1,929 rows and 16 columns:
#' \describe{
#' \item{\code{pin}}{The property identification number.} 
#' \item{\code{av}}{The assessed value for tax year 2023.}
#' \item{\code{city}}{The city.}
#' \item{\code{ctract}}{The 2020 census tract.}
#' \item{\code{exempt}}{The property tax exemption value.}
#' \item{\code{latitude}}{Latitude in degrees.}
#' \item{\code{longitude}}{Longitude in degrees.}
#' \item{\code{month}}{The month of sale.} 
#' \item{\code{price}}{The sale price.}
#' \item{\code{ratio}}{The assessment ratio = av/price.}
#' \item{\code{rprice}}{The sale price adjusted to January 1, 2023 using a repeat sales price index for Lake County.}
#' \item{\code{tax}}{The property tax bill for 2023.}
#' \item{\code{taxcode}}{The code for the tax district in which the property is located.  Properties located in the same tax district have the same tax rate.}
#' \item{\code{taxhat}}{The tax calculated using the formula \eqn{taxhat = taxrate \times pmax(av - E, 0)/100}.}
#' \item{\code{taxrate}}{The tax rate, a percentage.}
#' \item{\code{year}}{The year of sale, either 2022 or 2023.}
#' }
#' @details
#' The data set includes sales of developed residential properties for Moraine and West Deerfield township in Lake County, IL, for 2022 - 2023.
#' The data set is a subset of a data set downloaded from \url{https://data-lakecountyil.opendata.arcgis.com/}. 
"avdata"

