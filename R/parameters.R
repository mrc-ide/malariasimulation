#' @title Get model parameters
#' @description
#' get_parameters creates a named list of parameters for use in the model. These
#' parameters are passed to process functions. 
#' 
#' The default parameters, which are for Plasmodium falciparum, are explained in
#' "The US President's Malaria Initiative, Plasmodium falciparum transmission
#' and mortality: A modelling study."
#'
#' Plasmodium vivax specific parameters are explained in
#' "Mathematical modelling of the impact of expanding levels of malaria control
#' interventions on Plasmodium vivax." by White, Michael T., et al.
#'
#' @param overrides a named list of parameter values to use instead of defaults
#' @param parasite Plasmodium parasite species ("falciparum" or "vivax"); default = "falciparum"
#'
#' The parameters are defined below.
#'
#' parasite parameter
#' * parasite - parasite species (falciparum or vivax); default = "falciparum"
#' 
#' initial state proportions:
#'
#' * s_proportion - the proportion of `human_population` that begin as susceptible; default = 0.420433246
#' * d_proportion - the proportion of `human_population` that begin with
#' clinical disease; default = 0.007215064
#' * a_proportion - the proportion of `human_population` that begin as
#' asymptomatic; default = 0.439323667
#' * u_proportion - the proportion of `human_population` that begin as
#' subpatents; default = 0.133028023
#' * t_proportion - the proportion of `human_population` that begin treated; default = 0
#'
#' human fixed state transitions:
#'
#' * dd - the delay for humans to move from state D to A; default = 5
#' * dt - the delay for humans to move from state Tr to S; default = 5
#' * da - the delay for humans to move from state A to U; default = 195
#' * du - the delay for humans to move from state U to S (p.f only); default = 110
#'
#' duration of pcr detectable infections: du (p.v only):
#'
#' * dpcr_max - Maximum duration of PCR-detectable infections: default = 53.69
#' * dpcr_min - Minimum duration of PCR-detectable infections: default = 10
#' * kpcr - Shape parameter: default = 4.021
#' * apcr50 - Scale parameter: default = 9.8
#' 
#' human demography parameters:
#'
#' * human_population - the initial number of humans to model; default = 100
#' * average_age - the average age of humans (in timesteps), this is only used
#' if custom_demography is FALSE; default = 7665
#' * custom_demography - population demography given; default = FALSE
#'
#' initial immunity values:
#'
#' * init_ib  - the initial pre-erythrocitic immunity (p.f only); default = 0
#' * init_iaa - the initial acquired anti-parasite immunity (p.v only): default = 0
#' * init_iam - the initial anti-parasite immunity at birth (p.v only); default = 0
#' * init_ica - the initial acquired immunity from clinical disease; default = 0
#' * init_icm - the initial clinical immunity at birth; default = 0
#' * init_iva - the initial acquired immunity from severe disease (p.f only); default = 0
#' * init_ivm - the initial severe immunity from severe disease at birth (p.f only); default = 0
#' * init_id  - the initial acquired immunity to lm detectability (p.f only); default = 0
#'
#' immunity decay rates:
#'
#' * rb - decay rate for acquired pre-erythrocytic immunity (p.f only); default = 3650
#' * ra - decay rate for acquired anti-parasite immunity (p.v only); default = 3650
#' * rc - decay rate for acquired immunity to clinical disease; default = 10950
#' * rva - decay rate for acquired immunity to severe disease (p.f only); default = 10950
#' * rm - decay rate for maternal immunity to clinical disease (or p.v: maternal clinical and anti-parasite immunities); default = 67.6952
#' * rvm - decay rate for maternal immunity to severe disease (p.f only); default = 76.8365
#' * rid - decay rate for acquired immunity to lm-detectability (p.f only); default = 3650
#'
#' immunity boost grace periods:
#'
#' * ub - period in which pre-erythrocytic immunity cannot be boosted (p.f only); default = 7.2
#' * ua - period in which anti-parasite immunity cannot be boosted (p.v only); default = 44.09
#' * uc - period in which clinical immunity cannot be boosted; default = 6.06
#' * uv - period in which severe immunity cannot be boosted (p.f only); default = 11.4321
#' * ud - period in which immunity to detectability cannot be boosted (p.f only); default = 9.44512
#'
#' maternal immunity parameters:
#'
#' * pcm - new-born clinical immunity (or p.v: clinical and anti-parasite immunities) relative to mother's; default = 0.774368
#' * pvm - new-born severe immunity relative to mother's (p.f only); default = 0.195768
#'
#' unique biting rate:
#'
#' * a0 - age dependent biting parameter; default = 2920
#' * rho - age dependent biting parameter; default = 0.85
#' * sigma_squared - heterogeneity parameter; default = 1.67
#' * n_heterogeneity_groups - number discretised groups for heterogeneity, used
#' for sampling mothers; default = 5
#'
#' probability of pre-erythrocytic infection (p.f only):
#'
#' * b0 - maximum probability due to no immunity; default = 0.59
#' * b1 - maximum reduction due to immunity; default = 0.5
#' * ib0 - scale parameter; default = 43.9
#' * kb - shape parameter; default = 2.16
#' 
#' probability of pre-erythrocytic infection (p.v only):
#' * b - probability of pre-erythrocytic infection: default = 0.25
#'
#' probability of detection by light-microscopy when asymptomatic (p.f only):
#'
#' * fd0 - time-scale at which immunity changes with age; default = 0.007055
#' * ad - scale parameter relating age to immunity; default = 7993.5
#' * gammad - shape parameter relating age to immunity; default = 4.8183
#' * d1 - minimum probability due to immunity; default = 0.160527
#' * id0 - scale parameter; default = 1.577533
#' * kd - shape parameter; default = 0.476614
#'
#' probability of light-microscopy detectable infections due to anti-parasite immunity (p.v only):
#'
#' * philm_max - maximum probability due to no immunity; default = 0.9329
#' * philm_min - maximum reduction due to immunity; default = 0.0131
#' * alm50 - scale parameter; default = 17.3
#' * klm - shape parameter; default = 3.202
#' 
#' probability of clinical infection:
#'
#' * phi0 - maximum probability due to no immunity; default = 0.792
#' * phi1 - maximum reduction due to immunity; default = 0.00074
#' * ic0 - scale parameter; default = 18.02366
#' * kc - shape parameter; default = 2.36949
#'
#' probability of severe infection (p.f only):
#'
#' * theta0 - maximum probability due to no immunity; default = 0.0749886
#' * theta1 - maximum reduction due to immunity; default = 0.0001191
#' * iv0 - scale parameter; default = 1.09629
#' * kv - shape parameter; default = 2.00048
#' * fv0 - age dependent modifier; default = 0.141195
#' * av - age dependent modifier; default = 2493.41
#' * gammav - age dependent modifier; default = 2.91282
#'
#' infectivity towards mosquitoes:
#'
#' * cd - infectivity of clinically diseased humans towards mosquitoes; default = 0.068
#' * ca - infectivity of asymptomatic humans towards mosquitoes (p.v only); default = 0.1
#' * gamma1 - parameter for infectivity of asymptomatic humans; default = 1.82425
#' * cu - infectivity of subpatent infection; default = 0.0062
#' * ct - infectivity of treated infection; default = 0.021896
#'
#' mosquito fixed state transitions (including mortality):
#' 
#' * del - the delay for mosquitoes to move from state E to L; default = 6.64
#' * dl - the delay for mosquitoes to move from state L to P; default = 3.72
#' * dpl - the delay mosquitoes to move from state P to Sm; default = 0.643
#' * me - early stage larval mortality rate; default = 0.0338
#' * ml - late stage larval mortality rate; default = 0.0348
#' * mup - the rate at which pupal mosquitoes die; default = 0.249
#' * mum - the rate at which developed mosquitoes die; default (An. gambiae) = .132
#'
#' paramter variation parameters:
#' please set parameter draw using the convenience function
#' \code{\link{set_parameter_draw}}
#' 
#' * parameter_draw - the index of the parameter draw assigned using set_parameter_draw; default = NULL
#'
#' vector biology:
#' species specific values are vectors
#' please set species parameters using the convenience function
#' \code{\link{set_species}}
#' 
#' * beta - the average number of eggs laid per female mosquito per day; default = 21.2
#' * total_M - the initial number of adult mosquitos in the simulation; default = 1000
#' * init_foim - the FOIM used to calculate the equilibrium state for mosquitoes; default = 0
#' * species - names of the species in the simulation; default = "gamb"
#' * species_proportions - the relative proportions of each species; default = 1
#' * blood_meal_rates - the blood meal rates for each species; default = 1/3
#' * Q0 - proportion of blood meals taken on humans; default = 0.92
#' * foraging_time - time spent taking blood meals; default = 0.69
#' * phi_indoors - proportion of bites taken indoors; default = 0.9
#' * phi_bednets - proportion of bites taken in bed; default = 0.85
#' * k0 - proportion of females bloodfed with no net; default = 0.699
#'
#' seasonality and carrying capacity parameters:
#' please set flexible carrying capacity using the convenience function
#' \code{\link{set_carrying_capacity}}
#' 
#' * model_seasonality - boolean switch TRUE iff the simulation models seasonal rainfall; default = FALSE
#' * g0 - rainfall fourier parameter; default = 2
#' * g - rainfall fourier parameter; default = 0.3, 0.6, 0.9
#' * h - rainfall fourier parameters; default = 0.1, 0.4, 0.7
#' * gamma - effect of density dependence on late instars relative to early
#' instars; default = 13.25
#' * rainfall_floor - the minimum rainfall value (must be above 0); default 0.001
#' * carrying_capacity; default = FALSE
#'
#' parasite incubation periods:
#'
#' * de - duration of the human latent period of infection; default = 12
#' * delay_gam - lag from parasites to infectious gametocytes; default = 12.5
#' * dem - extrinsic incubation period in mosquito population model; default = 10
#' 
#' hypnozoite batch parameters (p.v only):
#'
#' * f - hypnozoite batch relapse rate; default = 0.02439024
#' * gammal - hypnozoite batch clearance rate; default = 0.002610966
#' * init_hyp - initial hypnozoite batch number; default = 0
#' * kmax - maximum number of hypnozoite batches for use in the equilibrium solution; default = 10
#' 
#' All intervention-specific parameters can be found in the helper function documentation
#' 
#' treatment parameters:
#' please set treatment parameters with the convenience functions
#' \code{\link{set_drugs}} and \code{\link{set_clinical_treatment}}
#'
#' MDA, SMC and PMC parameters:
#' please set these parameters with the convenience functions
#' \code{\link{set_mda}}, \code{\link{set_smc}} and \code{\link{set_pmc}},
#' with \code{\link{peak_season_offset}}
#'
#' bednet, irs and mosquito feeding cycle parameters:
#' please set vector control strategies using \code{\link{set_bednets}} and \code{\link{set_spraying}};
#' (bednets and spraying default to FALSE; switching them on also sets
#' phi_bednets, phi_indoors and k0, see those functions for defaults. These
#' baseline values can also be given as overrides.)
#'
#' PEV parameters:
#' please set vaccine strategies with the convenience functions
#' \code{\link{set_pev_epi}} and \code{\link{set_mass_pev}}
#' (these also set the default dosing schedule, pev_doses)
#'
#' TBV parameters:
#' please set TBV strategies with the convenience function
#' \code{\link{set_tbv}} (tbv defaults to FALSE; switching it on also sets the
#' TBV efficacy and antibody parameters, see \code{\link{set_tbv}}. These
#' baseline values can also be given as overrides.)
#'
#' Antimalarial resistance parameters:
#' please set antimalarial resistance parameters with the convenience functions in
#' \code{\link{set_antimalarial_resistance}}; Antimalarial resistance is off by
#' default (antimalarial_resistance = FALSE).
#'
#' rendering:
#' All values are in timesteps and all ranges are inclusive.
#' Please set rendered age groups using the convenience function
#' \code{\link{set_epi_outputs}}. Only light microscopy and PCR prevalence
#' outputs for ages 2 to 10 years are rendered by default
#' (prevalence_rendering_min_ages = 730, prevalence_rendering_max_ages = 3650).
#'
#' mixing:
#' * rdt_intercept - the y intercept for the log logit relationship betweeen rdt
#' and PCR prevalence; default = -0.968
#' * rdt_coeff - the coefficient for the log logit relationship betweeen rdt
#' and PCR prevalence; default = 1.186
#' 
#' miscellaneous:
#' * mosquito_limit - the maximum number of mosquitoes to allow for in the
#' simulation; default = 1.00E+05
#' * individual_mosquitoes - boolean whether adult mosquitoes are modeled
#' individually or compartmentally; default = TRUE
#' * human_population_timesteps - the timesteps at which the population should
#' change; default = 0
#' * r_tol - the relative tolerance for the ode solver; default = 1e-4
#' * a_tol - the absolute tolerance for the ode solver; default = 1e-4
#' * ode_max_steps - the max number of steps for the solver; default = 1e6
#' * enable_heterogeneity - boolean whether to include heterogeneity in biting
#' rates; default = TRUE
#'
#' @export
get_parameters <- function(overrides = list(), parasite = "falciparum") {
  
  if(!parasite %in% c("falciparum","vivax")){stop("parasite must be 'falciparum' or 'vivax'")}
  
  parameters <- c(
    # human fixed state transitions 
    # initial immunities
    # immunity decay rates
    # immunity boost grace periods
    # maternal immunity parameters
    # probability of pre-erythrocytic infection/blood immunity
    # probability of asymptomatic detection (p.f only)
    # probability of light-microscopy detectable infection (due to anti-parasite immunity, p.v only)
    # probability of clinical infection
    # probability of severe infection (p.f only)
    # infectivity towards mosquitos
    # parasite incubation periods
    # hypnozoite parameters (p.v only)
    malariasimulation::parasite_parameters[[parasite]],
    list(
      # parasite
      parasite = parasite,
      # initial state proportions
      s_proportion = 0.420433246,
      d_proportion = 0.007215064,
      a_proportion = 0.439323667,
      u_proportion = 0.133028023,
      t_proportion = 0,
      # human demography parameters
      human_population = 100,
      average_age = 7663,
      custom_demography = FALSE,
      # unique biting rate
      a0    = 8 * 365,
      rho   = .85,
      sigma_squared   = 1.67,
      n_heterogeneity_groups = 5,
      enable_heterogeneity = TRUE,
      # mosquito fixed state transitions (inc. mortality)
      del   = 6.64,
      dl    = 3.72,
      dpl   = .643,
      me    = .0338,
      ml    = .0348,
      mup   = .249,
      mum   = .132,
      # species-specific vector biology (default is An. gambiae s.s)
      species             = 'gamb',
      species_proportions = 1,
      blood_meal_rates    = 1/3,
      Q0                  = .92,
      foraging_time       = .69,
      beta     = 21.2,
      phi_indoors = 0.9,
      phi_bednets = 0.85,
      k0 = 0.699,
      total_M  = 1000,
      init_foim= 0,
      # carrying capacity parameters
      model_seasonality = FALSE,
      g0    = 2,
      g     = c(.3, .6, .9),
      h     = c(.1, .4, .7),
      gamma = 13.25,
      rainfall_floor = 0.001,
      carrying_capacity = FALSE,
      # interventions
      treatment = FALSE,
      mda = FALSE,
      smc = FALSE,
      pmc = FALSE,
      bednets = FALSE,
      spraying = FALSE,
      pev = FALSE,
      tbv = FALSE,
      # antimalarial resistance
      antimalarial_resistance = FALSE,
      # mixing
      rdt_intercept = -0.968,
      rdt_coeff = 1.186,
      # misc
      mosquito_limit   = 100 * 1000,
      individual_mosquitoes = FALSE,
      human_population_timesteps = 0,
      r_tol = 1e-4,
      a_tol = 1e-4,
      ode_max_steps = 1e6,
      progress_bar = FALSE,
      # rendering: only 2-10 year prevalence is output by default, see set_epi_outputs
      prevalence_rendering_min_ages = 2 * 365,
      prevalence_rendering_max_ages = 10 * 365
    )
  )

  # Override parameters with any client specified ones
  if (!is.list(overrides)) {
    stop('overrides must be a list')
  }

  for (name in names(overrides)) {
    if (!(name %in% names(parameters))) {
      stop(paste0(
        "unknown parameter ", name,
        ". Intervention parameters should be set with the set_* functions"
      ))
    }
    parameters[[name]] <- overrides[[name]]
  }
  
  props <- c(
    parameters$s_proportion,
    parameters$d_proportion,
    parameters$a_proportion,
    parameters$u_proportion,
    parameters$t_proportion
  )
  
  if (!approx_sum(props, 1)) {
    stop("Starting proportions do not sum to 1")
  }
  
  parameters
}

#' @title Parameterise total_M and carrying capacity for mosquitos from EIR
#'
#' @description NOTE: the inital EIR is likely to change unless the rest of the
#' model is in equilibrium. NOTE: please set seasonality first, since the mosquito_limit
#' will estimate an upper bound from the peak season.
#'
#' max_total_M is calculated using the equilibrium solution from "Modelling the
#' impact of vector control interventions on Anopheles gambiae population
#' dynamics"
#'
#' @param parameters the parameters to modify
#' @param EIR to work from
#' @export
parameterise_mosquito_equilibrium <- function(parameters, EIR) {
  parameterise_total_M(parameters, equilibrium_total_M(parameters, EIR))
}

#' @title Parameterise total_M
#'
#' @description Sets total_M and an upper bound for the number of mosquitoes in
#' the simulation. NOTE: please set seasonality first, since the mosquito_limit
#' will estimate an upper bound from the peak season.
#'
#' @param parameters the parameters to modify
#' @param total_M the initial adult mosquitoes in the simulation
#' @export
parameterise_total_M <- function(parameters, total_M) {
  parameters$total_M <- total_M
  if (!parameters$individual_mosquitoes) {
    return(parameters)
  }
  max_total_M <- 0
  for (i in seq_along(parameters$species)) {
    species_M <- total_M * parameters$species_proportions[[i]]
    K0 <- calculate_carrying_capacity(parameters, species_M, i)
    R_bar <- calculate_R_bar(parameters)
    max_K <- max(vnapply(seq(365), function(t) {
      carrying_capacity(
        t,
        parameters$model_seasonality,
        parameters$g0,
        parameters$g,
        parameters$h,
        K0,
        R_bar,
        parameters$rainfall_floor
      )
    }))
    omega <- calculate_omega(parameters, i)
    mum <- weighted.mean(parameters$mum, parameters$species_proportions)
    max_total_M <- max_total_M + max_K * (
      1 / (
        2 * parameters$dl * mum * (
          1 + parameters$dpl * parameters$mup
        )
      )
    ) * (
      1 / (
        parameters$gamma * (omega + 1)
      )
    ) * (
      omega / (parameters$ml * parameters$del) - (
        1 / (parameters$ml * parameters$dl)
      ) - 1
    )
  }
  parameters$mosquito_limit <- ceiling(max_total_M * 5) #Allow for random fluctuations
  parameters
}

#' Use parameter draw from the join posterior
#' 
#' Overrides default (median) model parameters with a single draw from the fitted
#' joint posterior and appends parameter_draw to the parameters list. Must be
#' called prior to set_equilibrium.
#'
#' @param parameters the model parameters
#' @param draw the draw to use. Must be an integer between 1 and 1000
#'
#' @export
set_parameter_draw <- function(parameters, draw){
  
  if(parameters$parasite == "falciparum"){
    parameter_draws <- malariasimulation::parameter_draws_pf
  } else if (parameters$parasite == "vivax"){
    parameter_draws <- malariasimulation::parameter_draws_pv
  }
  
  if(draw > 1000 || draw < 1){
    stop("draw must be an integer between 1 and 1000")
  }
  parameter_draw <- parameter_draws[[draw]]
  for (name in names(parameter_draw)) {
    parameters[[name]] <- parameter_draw[[name]]
  }
  parameters$parameter_draw <- draw
  return(parameters)
}
