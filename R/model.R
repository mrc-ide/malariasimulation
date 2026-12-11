#' @title Run the simulation
#'
#' @description
#' Run the simulation for some time given some parameters. This currently
#' returns a dataframe with the number of individuals in each state at each
#' timestep.
#'
#' The resulting dataframe contains the following columns:
#'
#'  * timestep: the timestep for the row
#'  * infectivity: the infectivity from humans towards mosquitoes
#'  * FOIM: the force of infection towards mosquitoes (per species)
#'  * mu: the death rate of adult mosquitoes (per species)
#'  * EIR: the Entomological Inoculation Rate (per timestep, per species, over
#'  the whole population)
#'  * n_bitten: number of humans bitten by an infectious mosquito
#'  * n_treated: number of humans treated for clinical or severe malaria this timestep
#'  * n_infections: number of humans who get an asymptomatic, clinical or severe malaria this timestep
#'  * natural_deaths: number of humans who die from aging
#'  * S_count: number of humans who are Susceptible
#'  * A_count: number of humans who are Asymptomatic
#'  * D_count: number of humans who have the clinical malaria
#'  * U_count: number of subpatent infections in humans
#'  * Tr_count: number of detectable infections being treated in humans
#'  * ica_mean: the mean acquired immunity to clinical infection over the population of humans
#'  * icm_mean: the mean maternal immunity to clinical infection over the population of humans
#'  * iva_mean: the mean acquired immunity to severe infection over the population of humans
#'  * ivm_mean: the mean maternal immunity to severe infection over the population of humans
#'  * ib_mean: the mean blood immunity to all infection over the population of humans
#'  * id_mean: the mean immunity from detection through microscopy over the population of humans
#'  * n: number of humans between an inclusive age range at this timestep. This
#' defaults to n_730_3650. Other age ranges can be set with
#' prevalence_rendering_min_ages and prevalence_rendering_max_ages parameters.
#'  * n_detect_lm (or pcr): number of humans with an infection detectable by microscopy (or pcr) between an inclusive age range at this timestep. This
#' defaults to n_detect_730_3650. Other age ranges can be set with
#' prevalence_rendering_min_ages and prevalence_rendering_max_ages parameters.
#'  * p_detect_lm (or pcr): the sum of probabilities of detection by microscopy (or pcr) between an
#' inclusive age range at this timestep. This
#' defaults to p_detect_730_3650. Other age ranges can be set with
#' prevalence_rendering_min_ages and prevalence_rendering_max_ages parameters.
#'  * n_inc: number of new infections for humans between an inclusive age range at this timestep.
#' incidence columns can be set with
#' incidence_rendering_min_ages and incidence_rendering_max_ages parameters.
#'  * p_inc: sum of probabilities of infection for humans between an inclusive age range at this timestep.
#' incidence columns can be set with
#' incidence_rendering_min_ages and incidence_rendering_max_ages parameters.
#'  * n_inc_clinical: number of new clinical infections for humans between an inclusive age range at this timestep.
#' clinical incidence columns can be set with
#' clinical_incidence_rendering_min_ages and clinical_incidence_rendering_max_ages parameters.
#'  * p_inc_clinical: sub of probabilities of clinical infection for humans between an inclusive age range at this timestep.
#' clinical incidence columns can be set with
#' clinical_incidence_rendering_min_ages and clinical_incidence_rendering_max_ages parameters.
#'  * n_inc_severe: number of new severe infections for humans between an inclusive age range at this timestep.
#' severe incidence columns can be set with
#' severe_incidence_rendering_min_ages and severe_incidence_rendering_max_ages parameters.
#'  * p_inc_severe: the sum of probabilities of severe infection for humans between an inclusive age range at this timestep.
#' severe incidence columns can be set with
#' severe_incidence_rendering_min_ages and severe_incidence_rendering_max_ages parameters.
#'  * E_count: number of mosquitoes in the early larval stage (per species)
#'  * L_count: number of mosquitoes in the late larval stage (per species)
#'  * P_count: number of mosquitoes in the pupal stage (per species)
#'  * Sm_count: number of adult female mosquitoes who are Susceptible (per
#'  species)
#'  * Pm_count: number of adult female mosquitoes who are incubating (per
#'  species)
#'  * Im_count: number of adult female mosquitoes who are infectious (per
#'  species)
#'  * rate_D_A: rate that humans transition from clinical disease to
#' asymptomatic
#'  * rate_A_U: rate that humans transition from asymptomatic to
#' subpatent
#'  * rate_U_S: rate that humans transition from subpatent to
#' susceptible
#'  * net_usage: the number people protected by a bed net
#'  * mosquito_deaths: number of adult female mosquitoes who die this timestep
#'  * n_drug_efficacy_failures: number of clinically treated individuals whose treatment failed due to drug efficacy
#'  * n_early_treatment_failure: number of clinically treated individuals who experienced early treatment failure
#'  * n_successfully_treated: number of clinically treated individuals who are treated successfully (includes individuals who experience slow parasite clearance)
#'  * n_slow_parasite_clearance: number of clinically treated individuals who experienced slow parasite clearance
#'
#' @param timesteps the number of timesteps to run the simulation for (in days)
#' @param parameters a named list of parameters to use
#' @param correlations correlation parameters
#' @return dataframe of results
#' @export
run_simulation <- function(
    timesteps,
    parameters = NULL,
    correlations = NULL
) {
  run_resumable_simulation(timesteps, parameters, correlations)$data
}


#' @title Run verbose simulation wwhich outputs inidividual level outputs
#' to a csv file alongside standard simulation outputs
#'
#' @param timesteps the number of timesteps to run the simulation for
#' @param parameters a named list of parameters to use
#' @param correlations correlation parameters
#' @param parallel execute runs in parallel
#' @export
run_verbose_simulation <- function(
  timesteps,
  parameters = NULL,
  correlations = NULL,
  initial_state = NULL,
  restore_random_state = FALSE
){
  process_vector <- c()
  state_list <- c("S", "U", "A", "D", "Tr")
  parameters$state_list <- state_list
  process_ind <- 1
  if(parameters$biting_verbose){
    parameters$biting_base_value <- process_ind
    process_vector[process_ind] <- "bitten"
    process_ind <- process_ind + 1
  }
  if(parameters$mortality_verbose){
    parameters$mortality_base_value <- process_ind
    process_vector[process_ind] <- "died"
    process_ind <- process_ind + 1
    process_vector[process_ind] <- "born"
    process_ind <- process_ind + 1
  }
  if(parameters$progression_verbose){
    parameters$progression_base_value <- process_ind
    process_vector[process_ind] <- "turning_asymptomatic"
    process_ind <- process_ind + 1
    process_vector[process_ind] <- "turning_subpatent"
    process_ind <- process_ind + 1
    process_vector[process_ind] <- "turning_susceptible"
    process_ind <- process_ind + 1
  }
  if (parameters$spraying_verbose){
    parameters$spraying_base_value <- process_ind
    process_vector[process_ind] <- "sprayed"
    process_ind <- process_ind + 1
  }
  if (parameters$nets_verbose){
    parameters$nets_base_value <- process_ind
    process_vector[process_ind] <- "recieved_net"
    process_ind <- process_ind + 1
    process_vector[process_ind] <- "removed_net"
    process_ind <- process_ind + 1
  }
  if (parameters$pev_verbose){
    parameters$pev_base_value <- process_ind
    process_vector[process_ind] <- "vaccinated_epi"
    process_ind <- process_ind + 1
    process_vector[process_ind] <- "vaccinated_mass"
    process_ind <- process_ind + 1
  }
  if (parameters$states_verbose){
    parameters$states_base_value <- process_ind
    process_vector[process_ind] <- "state"
    process_ind <- process_ind + 1
  }
  if (parameters$infection_verbose){
    parameters$infection_base_value <- process_ind
    process_vector[process_ind] <- "Gone_to_A"
    process_ind <- process_ind + 1
    process_vector[process_ind] <- "Gone_to_D"
    process_ind <- process_ind + 1
    parameters$treatment_base_value <- process_ind
    process_vector[process_ind] <- "Treated"
    process_ind <- process_ind + 1
    parameters$clinical_base_value <- process_ind
    process_vector[process_ind] <- "Becomes_clinical"
    process_ind <- process_ind + 1
    parameters$severe_disease_base_value <- process_ind 
    process_vector[process_ind] <- "Developed_severe_disease"
    process_ind <- process_ind + 1
  }
  parameters$output_env <- new.env(parent = emptyenv())
  parameters$output_env$n <- 0L
  parameters$output_env$capacity <- as.integer(100000L)
  parameters$output_env$timestep <- integer(parameters$output_env$capacity)
  parameters$output_env$individual_index <- integer(parameters$output_env$capacity)
  parameters$output_env$process_index <- integer(parameters$output_env$capacity)
  parameters$output_env$state_index <- integer(parameters$output_env$capacity)
  parameters$output_env$next_state_index <- integer(parameters$output_env$capacity)

  
  parameters$output_env$snapshot_n <-0L
  parameters$output_env$snapshot_capacity <- as.integer(10000L)
  parameters$output_env$snapshot_timesteps <- integer(parameters$output_env$snapshot_capacity)
  parameters$output_env$snapshot_individual_index <- integer(parameters$output_env$snapshot_capacity)
  parameters$output_env$snapshot_ages <- integer(parameters$output_env$snapshot_capacity)
  parameters$output_env$snapshot_states <- integer(parameters$output_env$snapshot_capacity)
  

  # sink(parameters$file_name)
  # cat("timestep,individual_index,process_index,state_index,next_state_index\n")
  # sink()
  # output_env <- new.env()
  # parameters$output_env <- output_env
  # parameters$output_env$df <- data.frame(
  #   timestep = numeric(),
  #   individual_index = numeric(),
  #   process_index = numeric(),
  #   state_index = numeric()
  # )
  # parameters$output_rows <- list()
  # if (parameters$snapshot_verbose){
  #   sink(parameters$snapshot_file_name)
  #   cat("timestep,individual_index,age,state_index\n")
  #   sink()
  # }
  
  random_seed(ceiling(runif(1) * .Machine$integer.max))
  if (is.null(parameters)) {
    parameters <- get_parameters()
  }
  if (is.null(correlations)) {
    correlations <- get_correlation_parameters(parameters)
  }
  variables <- create_variables(parameters)
  events <- create_events(parameters)
  initialise_events(events, variables, parameters)
  renderer <- individual::Render$new(timesteps)
  populate_incidence_rendering_columns(renderer, parameters)
  attach_verbose_event_listeners(
    events,
    variables,
    parameters,
    correlations,
    renderer
  )
  vector_models <- parameterise_mosquito_models(parameters, timesteps)
  solvers <- parameterise_solvers(vector_models, parameters)

  lagged_eir <- create_lagged_eir(variables, solvers, parameters)
  lagged_infectivity <- create_lagged_infectivity(variables, parameters)

  stateful_objects <- list(
    RandomState$new(restore_random_state),
    correlations,
    vector_models,
    solvers,
    lagged_eir,
    lagged_infectivity)

  if (!is.null(initial_state)) {
    individual::restore_object_state(
      initial_state$timesteps,
      stateful_objects,
      initial_state$malariasimulation)
  }

  individual_state <- individual::simulation_loop(
    processes = create_verbose_processes(
      renderer,
      variables,
      events,
      parameters,
      vector_models,
      solvers,
      correlations,
      lagged_eir,
      lagged_infectivity,
      timesteps
    ),
    variables = variables,
    events = events,
    timesteps = timesteps,
    state = initial_state$individual,
    restore_random_state = restore_random_state
  )

  final_state <- list(
    timesteps = timesteps,
    individual = individual_state,
    malariasimulation = individual::save_object_state(stateful_objects)
  )

  data <- renderer$to_dataframe()
  if (!is.null(initial_state)) {
    # Drop the timesteps we didn't simulate from the data.
    # It would just be full of NA.
    data <- data[-(1:initial_state$timesteps),]
  }
  
  store <- parameters$output_env
  n <- store$n

  output_df <- data.frame(
    timestep = store$timestep[seq_len(n)],
    individual_index = store$individual_index[seq_len(n)],
    process_index = store$process_index[seq_len(n)],
    state_index = store$state_index[seq_len(n)],
    next_state_index = store$next_state_index[seq_len(n)]
  )

  snapshot_df <- data.frame(
    timestep = store$snapshot_timesteps[seq_len(store$snapshot_n)],
    individual_index = store$snapshot_individual_index[seq_len(store$snapshot_n)],
    age = store$snapshot_ages[seq_len(store$snapshot_n)],
    state_index = store$snapshot_states[seq_len(store$snapshot_n)]
  )
  list(data=data, state=final_state, process_vector = process_vector, state_list = state_list, verbose_data = output_df, snapshot_data = snapshot_df)
}

#' @title Run the simulation in a resumable way
#'
#' @description this function accepts an initial simulation state as an argument, and returns the
#' final state after running all of its timesteps. This allows one run to be resumed, possibly
#' having changed some of the parameters.
#' @param timesteps the timestep at which to stop the simulation
#' @param parameters a named list of parameters to use
#' @param correlations correlation parameters
#' @param initial_state the state from which the simulation is resumed
#' @param restore_random_state if TRUE, restore the random number generator's state from the checkpoint.
#' @return a list with two entries, one for the dataframe of results and one for the final
#' simulation state.
#' @export
run_resumable_simulation <- function(
    timesteps,
    parameters = NULL,
    correlations = NULL,
    initial_state = NULL,
    restore_random_state = FALSE
) {
  random_seed(ceiling(runif(1) * .Machine$integer.max))
  if (is.null(parameters)) {
    parameters <- get_parameters()
  }
  if (is.null(correlations)) {
    correlations <- get_correlation_parameters(parameters)
  }
  variables <- create_variables(parameters)
  events <- create_events(parameters)
  initialise_events(events, variables, parameters)
  renderer <- individual::Render$new(timesteps)
  populate_incidence_rendering_columns(renderer, parameters)
  attach_event_listeners(
    events,
    variables,
    parameters,
    correlations,
    renderer
  )
  vector_models <- parameterise_mosquito_models(parameters, timesteps)
  solvers <- parameterise_solvers(vector_models, parameters)

  lagged_eir <- create_lagged_eir(variables, solvers, parameters)
  lagged_infectivity <- create_lagged_infectivity(variables, parameters)

  stateful_objects <- list(
    RandomState$new(restore_random_state),
    correlations,
    vector_models,
    solvers,
    lagged_eir,
    lagged_infectivity)

  if (!is.null(initial_state)) {
    individual::restore_object_state(
      initial_state$timesteps,
      stateful_objects,
      initial_state$malariasimulation)
  }

  individual_state <- individual::simulation_loop(
    processes = create_processes(
      renderer,
      variables,
      events,
      parameters,
      vector_models,
      solvers,
      correlations,
      lagged_eir,
      lagged_infectivity,
      timesteps
    ),
    variables = variables,
    events = events,
    timesteps = timesteps,
    state = initial_state$individual,
    restore_random_state = restore_random_state
  )

  final_state <- list(
    timesteps = timesteps,
    individual = individual_state,
    malariasimulation = individual::save_object_state(stateful_objects)
  )

  data <- renderer$to_dataframe()
  if (!is.null(initial_state)) {
    # Drop the timesteps we didn't simulate from the data.
    # It would just be full of NA.
    data <- data[-(1:initial_state$timesteps),]
  }

  list(data=data, state=final_state)
}

#' @title Run a metapopulation model
#'
#' @param timesteps the number of timesteps to run the simulation for (in days)
#' @param parameters a list of model parameter lists for each population
#' @param correlations a list of correlation parameters for each population
#' (default: NULL)
#' @param mixing_tt a vector of time steps for each mixing matrix
#' @param export_mixing a list of matrices of coefficients for exportation of infectivity.
#' Rows = origin sites, columns = destinations. Each matrix element
#' describes the mixing pattern from destination to origin. Each matrix element must
#' be between 0 and 1. Each matrix is activated at the corresponding timestep in mixing_tt
#' @param import_mixing a list of matrices of coefficients for importation of
#' infectivity.
#' @param p_captured_tt a vector of time steps for each p_captured matrix
#' @param p_captured a list of matrices representing the probability that
#' travel between sites is intervened by a test and treat border check.
#' Dimensions are the same as for `export_mixing`
#' @param p_success the probability that an individual who has tested positive
#' (through an RDT) successfully clears their infection through treatment
#' @return a list of dataframe of model outputs as in run_simulation
#' @export
run_metapop_simulation <- function(
  timesteps,
  parameters,
  correlations = NULL,
  mixing_tt,
  export_mixing,
  import_mixing,
  p_captured_tt,
  p_captured,
  p_success
  ) {
  random_seed(ceiling(runif(1) * .Machine$integer.max))

  for (mixing in list(export_mixing, import_mixing)) {
    if (!is.list(mixing)) {
      stop('mixing arguments must be a list of mixing matrices')
    }

    if (length(mixing_tt) != length(mixing)) {
      stop('mixing_tt must be the same length as mixing matrices')
    }

    for (i in seq_along(mixing)) {
      if (nrow(mixing[[i]]) != ncol(mixing[[i]])) {
        stop(sprintf('mixing matrix %d must be square', i))
      }
      if (nrow(mixing[[i]]) != length(parameters)) {
        stop(sprintf("mixing matrix %d's rows must match length of parameters", i))
      }
      if (!all(vlapply(seq_along(parameters), function(x) approx_sum(mixing[[i]][x,], 1)))) {
        warning(sprintf("all of mixing matrix %d's rows must sum to 1", i))
      }
      if (!all(vlapply(seq_along(parameters), function(x) approx_sum(mixing[[i]][,x], 1)))) {
        warning(sprintf('mixing matrix %d is asymmetrical', i))
      }
    }
    if (length(mixing_tt) != length(mixing)) {
      stop('mixing_tt must be the same size as mixing')
    }
  }

  for (i in seq_along(p_captured)) {
    if (nrow(p_captured[[i]]) != ncol(p_captured[[i]])) {
      stop(sprintf('p_captured matrix %d must be square', i))
    }
    if (!all(diag(p_captured[[i]]) == 0)) {
      warning(sprintf('p_captured matrix %d has a non-zero diagonal', i))
    }
  }

  if (!is.numeric(mixing_tt)) {
    stop('mixing_tt must be numeric')
  }

  if (length(p_captured_tt) != length(p_captured)) {
    stop('p_captured_tt must be the same length as p_captured')
  }

  if (is.null(correlations)) {
    correlations <- lapply(parameters, get_correlation_parameters)
  }
  variables <- lapply(parameters, create_variables)
  events <- lapply(parameters, create_events)
  renderer <- lapply(parameters, function(.) individual::Render$new(timesteps))
  populate_metapopulation_incidence_rendering_columns(renderer, parameters)
  for (i in seq_along(parameters)) {
    # NOTE: forceAndCall is necessary here to make sure i refers to the current
    # iteration
    forceAndCall(
      3,
      initialise_events,
      events[[i]],
      variables[[i]],
      parameters[[i]]
    )
    forceAndCall(
      5,
      attach_event_listeners,
      events[[i]],
      variables[[i]],
      parameters[[i]],
      correlations[[i]],
      renderer[[i]]
    )
  }
  vector_models <- lapply(parameters, parameterise_mosquito_models, timesteps = timesteps)
  solvers <- lapply(
    seq_along(parameters),
    function(i) parameterise_solvers(vector_models[[i]], parameters[[i]])
  )
  lagged_eir <- lapply(
    seq_along(parameters),
    function(i) create_lagged_eir(variables[[i]], solvers[[i]], parameters[[i]])
  )
  lagged_infectivity <- lapply(
    seq_along(parameters),
    function(i) create_lagged_infectivity(variables[[i]], parameters[[i]])
  )

  mixing_fn <- time_cached(
    create_transmission_mixer(
      variables,
      parameters,
      lagged_eir,
      lagged_infectivity,
      mixing_tt,
      export_mixing,
      import_mixing,
      p_captured_tt,
      p_captured,
      p_success
    )
  )
    
  processes <- lapply(
    seq_along(parameters),
    function(i) {
      create_processes(
        renderer[[i]],
        variables[[i]],
        events[[i]],
        parameters[[i]],
        vector_models[[i]],
        solvers[[i]],
        correlations[[i]],
        lagged_eir[[i]],
        lagged_infectivity[[i]],
        timesteps,
        mixing_fn,
        i
      )
    }
  )
  individual::simulation_loop(
    processes = unlist(processes),
    variables = unlist(variables),
    events = unlist(events),
    timesteps = timesteps
  )

  lapply(renderer, function(r) r$to_dataframe())
}

#' @title Run the simulation with repetitions
#'
#' @param timesteps the number of timesteps to run the simulation for
#' @param repetitions n times to run the simulation
#' @param parameters a named list of parameters to use
#' @param correlations correlation parameters
#' @param parallel execute runs in parallel
#' @export
run_simulation_with_repetitions <- function(
    timesteps,
    repetitions,
    parameters = NULL,
    correlations = NULL,
    parallel = FALSE
) {
  if (is.null(parameters)) {
    parameters <- get_parameters()
  }
  if (parallel) {
    fapply <- parallel::mclapply
  } else {
    fapply <- lapply
  }
  dfs <- fapply(
    seq(repetitions),
    function(repetition) {
      df <- run_simulation(
        timesteps = timesteps,
        parameters = parameters,
        correlations = correlations
      )
      df$repetition <- repetition
      df
    }
  )
  do.call("rbind", dfs)
}
