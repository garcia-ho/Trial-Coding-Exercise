# Open at most one new starting dose using only recorded first-cycle outcomes.
eligible_starts <- function(open_levels, cycle_data, config, opening_n) {
  highest <- tail(open_levels, 1L)
  next_level <- match(highest, config$doses) + 1L
  if (next_level > length(config$doses)) return(open_levels)
  evaluated <- sum(cycle_data$cycle == 1L & cycle_data$dose == highest)
  if (evaluated >= opening_n) c(open_levels, config$doses[next_level]) else open_levels
}

decision_rows <- function(allocation, patient, round) {
  policy <- allocation$policy
  cbind(data.frame(patient_id = patient$id, cohort = patient$cohort,
                   round = round, cycle = patient$h$j,
                   budget = patient$budget),
        allocation$q, selected = allocation$q$action == policy$action)
}

administer_cycle <- function(patient, policy, config, round, dlt_uniform = NULL) {
  h <- patient$h
  dose <- policy$action
  p <- next_dlt_probability(h, dose, config)
  y <- if (is.null(dlt_uniform)) {
    rbinom(1L, size = 1L, prob = p)
  } else {
    as.integer(dlt_uniform < p)
  }
  next_state <- transition_state(h, dose, y, config)
  b0 <- policy$after_no_dlt$risk
  b1 <- policy$after_dlt$risk
  budget_after <- c(b0, b1)[[y + 1L]]
  reason <- terminal_reason(next_state, config)

  row <- data.frame(
    patient_id = patient$id, cohort = patient$cohort, round = round,
    cycle = h$j, previous_dose = h$previous_dose, previous_dlt = h$previous_dlt,
    dlt_before = h$r, count_budget = config$m - h$r,
    dlt_history = h$R, dose_history = h$C, dose = dose,
    dose_mg = config$amount[[dose]], p_next_dlt = p,
    budget_before = patient$budget, selected_risk = policy$risk,
    q_mg = policy$value, b_no_dlt = b0, b_dlt = b1, dlt = y,
    dlt_after = next_state$r, budget_after = budget_after,
    status_after = if (is.null(reason)) "active" else reason
  )
  patient$h <- next_state
  patient$budget <- budget_after
  patient$status <- row$status_after
  list(row = row, patient = patient)
}

summarize_patient <- function(patient, cycles) {
  rows <- which(cycles$patient_id == patient$id)
  observed <- cycles[rows, , drop = FALSE]
  dlt_cycles <- observed$cycle[observed$dlt == 1L]
  last_cycle <- nrow(observed)
  threshold <- patient$status == "DLT_threshold"
  data.frame(
    patient_id = patient$id, cohort = patient$cohort,
    enroll_round = patient$enroll_round, starting_dose = observed$dose[1L],
    doses_delivered = paste(observed$dose, collapse = "-"),
    cycles_delivered = last_cycle, total_mg = sum(observed$dose_mg),
    total_dlts = patient$h$r, first_dlt_time = if (length(dlt_cycles)) {
      dlt_cycles[[1L]]
    } else last_cycle,
    first_dlt_event = as.integer(length(dlt_cycles) > 0L),
    threshold_time = last_cycle, threshold_event = as.integer(threshold),
    final_status = patient$status, root_course_risk = patient$root_risk,
    root_expected_mg = patient$root_value
  )
}

simulate_q_trial <- function(config, solve = make_frontier_solver(config),
                             n_patients = 30L, cohort_size = 3L,
                             opening_n = cohort_size, dlt_uniforms = NULL) {
  counts <- c(n_patients, cohort_size, opening_n)
  stopifnot(length(counts) == 3L, all(is.finite(counts)), all(counts >= 1),
            all(counts == floor(counts)), n_patients %% cohort_size == 0)
  if (!is.null(dlt_uniforms)) {
    stopifnot(is.matrix(dlt_uniforms), is.numeric(dlt_uniforms),
              all(dim(dlt_uniforms) == c(n_patients, config$K)),
              all(is.finite(dlt_uniforms)),
              all(dlt_uniforms >= 0 & dlt_uniforms < 1))
  }
  patients <- list()
  cycles <- data.frame()
  decisions <- data.frame()
  cohorts <- data.frame()
  open_levels <- "L"
  accrual_suspended <- FALSE
  round <- 0L

  repeat {
    round <- round + 1L
    can_enroll <- length(patients) < n_patients && !accrual_suspended
    if (can_enroll) {
      cohort <- nrow(cohorts) + 1L
      if (cohort > 1L) {
        open_levels <- eligible_starts(open_levels, cycles, config, opening_n)
      }
      opening_counts <- table(factor(
        cycles$dose[which(cycles$cycle == 1L)], levels = config$doses
      ))
      root <- allocate_dose(initial_state(), config$epsilon, config, solve, open_levels)
      policy <- root$policy
      accrual_suspended <- policy$action == "STOP"
      cohorts <- rbind(cohorts, data.frame(
        cohort = cohort, round = round, eligible_starts = paste(open_levels, collapse = ", "),
        prior_L = as.integer(opening_counts[["L"]]),
        prior_M = as.integer(opening_counts[["M"]]),
        prior_H = as.integer(opening_counts[["H"]]),
        starting_action = policy$action,
        patients_enrolled = if (accrual_suspended) 0L else cohort_size,
        selected_risk = policy$risk, expected_mg = policy$value
      ))
      if (!accrual_suspended) {
        ids <- length(patients) + seq_len(cohort_size)
        for (id in ids) {
          patients[[id]] <- list(
            id = id, cohort = cohort, enroll_round = round,
            start_set = open_levels, h = initial_state(), budget = config$epsilon,
            status = "active", root_risk = policy$risk, root_value = policy$value
          )
        }
      }
    }

    active <- which(vapply(patients, function(patient) {
      patient$status == "active"
    }, logical(1)))
    if (!length(active)) break

    # One decision per active patient per round. All observations from round t
    # are already recorded before any decisions in round t + 1.
    for (id in active) {
      patient <- patients[[id]]
      allocation <- allocate_dose(patient$h, patient$budget, config, solve,
                                  patient$start_set)
      decisions <- rbind(decisions, decision_rows(allocation, patient, round))
      policy <- allocation$policy
      if (policy$action == "STOP") {
        patient$status <- "no_feasible_dose"
        patients[[id]] <- patient
        next
      }

      # Index by patient and treatment cycle so skipped visits do not shift
      # the random draws used in a paired simulation.
      draw <- if (is.null(dlt_uniforms)) NULL else dlt_uniforms[id, patient$h$j]
      observation <- administer_cycle(patient, policy, config, round, draw)
      cycles <- rbind(cycles, observation$row)
      patients[[id]] <- observation$patient
    }
  }

  patient_data <- do.call(rbind, lapply(patients, summarize_patient, cycles = cycles))
  list(patients = patient_data, cycles = cycles,
       decisions = decisions, cohorts = cohorts)
}
