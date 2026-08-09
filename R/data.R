#' Example Simulated BSCSM Dataset
#'
#' A simulated spatial survival dataset for illustrating the Bayesian
#' Spatially Clustered Survival Model (BSCSM). The dataset contains 500
#' observations from 25 spatial areas arranged on a 5-by-5 regular lattice
#' with rook contiguity.
#'
#' The data were generated under two spatial clusters with centers at areas
#' 3 and 23 and cluster-specific regression coefficients -1 and 1,
#' respectively.
#'
#' @format An object of class `"bscsm_simulation"` containing five components:
#' \describe{
#'   \item{data}{
#'     A data frame with 500 observations and six variables:
#'     \describe{
#'       \item{area}{Spatial area identifier.}
#'       \item{time}{Observed survival or censoring time.}
#'       \item{event}{Event indicator, equal to 1 for an observed event
#'       and 0 for censoring.}
#'       \item{x}{Covariate with a spatially clustered regression effect.}
#'       \item{z1}{First covariate with a global regression effect.}
#'       \item{z2}{Second covariate with a global regression effect.}
#'     }
#'   }
#'   \item{adjacency}{
#'     A 25-by-25 sparse rook-contiguity adjacency matrix.
#'   }
#'   \item{truth}{
#'     A list containing the true simulation quantities, including the
#'     number of clusters, cluster centers, spatial partition, cluster-specific
#'     coefficients, global coefficients, Weibull parameters, spatial
#'     variance, frailties, event times, censoring times, and censoring
#'     fraction.
#'   }
#'   \item{bscsm_data}{
#'     An object of class `"bscsm_data"` containing the area-specific
#'     survival outcomes, covariates, spatial adjacency and precision
#'     matrices, coordinates, and related quantities in the format used
#'     by BSCSM fitting functions.
#'   }
#'   \item{settings}{
#'     A list containing the settings used to generate the example,
#'     including sample sizes, standardization options, random seed,
#'     and spatial-contiguity setting.
#'   }
#' }
#'
#' @details
#' The example was generated with 20 observations per spatial area,
#' giving a total sample size of 500. The true model contains two spatial
#' clusters with cluster-specific coefficients \eqn{\beta_1=-1} and
#' \eqn{\beta_2=1}. The global regression coefficients are
#' \eqn{\alpha=(0.5,-0.5)}, the Weibull scale and shape parameters are
#' 0.5 and 1.5, respectively, and the ICAR spatial variance parameter is
#' 0.1.
#'
#' This dataset is intended for examples, demonstrations, tests, and
#' introductory vignettes. It is not a real clinical or epidemiologic
#' dataset.
#'
#' @examples
#' data("bscsm_example")
#'
#' str(bscsm_example, max.level = 1)
#' head(bscsm_example$data)
#'
#' # True number of spatial clusters
#' bscsm_example$truth$K
#'
#' # True cluster-specific coefficients
#' bscsm_example$truth$beta
#'
#' # Data object suitable for BSCSM analysis
#' dat <- bscsm_example$bscsm_data
#'
"bscsm_example"
