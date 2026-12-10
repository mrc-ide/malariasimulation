#' @title Parameterise an TBV strategy
#' @description Switches on TBV and sets tbv_timesteps, tbv_coverages and
#' tbv_ages.
#' @param parameters a list of parameters to modify
#' @param timesteps a vector of timesteps for each round of vaccinations
#' @param coverages the coverage for each round of vaccinations
#' @param ages a vector of ages of the target population (in years)
#'
#' @section Baseline parameters:
#' Switching on TBV also sets these parameters:
#'
#' * tbv_mt - effect on treated infectiousness; default = 35
#' * tbv_md - effect on diseased infectiousness; default = 46.7
#' * tbv_ma - effect on asymptomatic infectiousness; default = 3.6
#' * tbv_mu - effect on subpatent infectiousness; default = 0.8
#' * tbv_k  - scale parameter for effect on infectiousness; default = 0.9
#' * tbv_tau - peak antibody parameter; default = 22
#' * tbv_rho - antibody component parameter; default = 0.7
#' * tbv_ds - antibody short-term delay parameter; default = 45
#' * tbv_dl - antibody long-term delay parameter; default = 591
#' * tbv_tra_mu - transmission reduction parameter; default = 12.63
#' * tbv_gamma1 - transmission reduction parameter; default = 2.5
#' * tbv_gamma2 - transmission reduction parameter; default = 0.06
#' @export
set_tbv <- function(
  parameters,
  timesteps,
  coverages,
  ages
  ) {
  stopifnot(all(coverages >= 0) && all(coverages <= 1))
  if(length(coverages) != length(timesteps)){
    stop("coverages and timesteps do no align")
  }

  parameters$tbv <- TRUE
  # baseline values: also listed in optional_parameters in get_parameters()
  tbv_baseline <- list(
    tbv_mt = 35,
    tbv_md = 46.7,
    tbv_ma = 3.6,
    tbv_mu = 0.8,
    tbv_k = 0.9,
    tbv_tau = 22,
    tbv_rho = .7,
    tbv_ds = 45,
    tbv_dl = 591,
    tbv_tra_mu = 12.63,
    tbv_gamma1 = 2.5,
    tbv_gamma2 = .06
  )
  for (name in names(tbv_baseline)) {
    if (is.null(parameters[[name]])) {
      parameters[[name]] <- tbv_baseline[[name]]
    }
  }
  parameters$tbv_timesteps <- timesteps
  parameters$tbv_coverages <- coverages
  parameters$tbv_ages <- ages
  parameters
}
