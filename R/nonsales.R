#' Non-Sale Properties
#'
#' Assessment data on properties that did not sell in 2023 or 2024 for wards 1 and 9 in Milwaukee.
#'
#' @name nonsales
#' @docType data
#' @format
#' A data frame with 1,929 rows and 16 columns:
#' \describe{
#' \item{\code{taxkey}}{The property identification number.} 
#' \item{\code{av}}{The assessed value for tax year 2024.}
#' \item{\code{bldgarea}}{Building area in square feet.}
#' \item{\code{bldgtype}}{The building type.}
#' \item{\code{geoid20}}{The 2020 census tract.}
#' \item{\code{latitude}}{Latitude in degrees.}
#' \item{\code{longitude}}{Longitude in degrees.}
#' \item{\code{lotarea}}{The lot size in square feet.}
#' \item{\code{multi}}{Multi-family structure.} 
#' \item{\code{neigh}}{The neighborhood.}
#' \item{\code{ward}}{The ward, either 1 or 9.}
#' }
#' @details
#' The data set includes class 1 properties in Milwaukee that did sell in 2023 or 2024.
#' Class 1 includes non-condo, residential properties.  The data were downloaded from
#' \url{https://data.milwaukee.gov/dataset/historical-master-property-file}.  
#' The sample is restricted to wards 1 and 9, which border Lake Michigan, north of downtown Milwaukee.
"nonsales"

