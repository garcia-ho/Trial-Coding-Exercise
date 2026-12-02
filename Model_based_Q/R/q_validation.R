# Independent small-horizon check. Retain every policy until the root, then
# determine nondominance by direct pairwise comparisons.
enumerate_policies <- function(h, config, start_set) {
  if (!is.null(terminal_reason(h, config))) {
    return(matrix(c(as.numeric(h$r >= config$m), 0), ncol = 2L))
  }
  policies <- matrix(c(0, 0), ncol = 2L)
  for (dose in allowed_doses(h, config, start_set)) {
    p <- next_dlt_probability(h, dose, config)
    if (p > config$tau) next
    u <- enumerate_policies(transition_state(h, dose, 0L, config), config, start_set)
    v <- enumerate_policies(transition_state(h, dose, 1L, config), config, start_set)
    i <- rep(seq_len(nrow(u)), each = nrow(v))
    j <- rep(seq_len(nrow(v)), times = nrow(u))
    combinations <- (1 - p) * u[i, , drop = FALSE] + p * v[j, , drop = FALSE]
    combinations[, 2L] <- config$amount[[dose]] + combinations[, 2L]
    policies <- rbind(policies, combinations)
  }
  policies
}

exhaustive_frontier <- function(h, config, start_set) {
  pairs <- unique(enumerate_policies(h, config, start_set))
  risk <- pairs[, 1L]
  value <- pairs[, 2L]
  nondominated <- vapply(seq_len(nrow(pairs)), function(i) {
    !any(risk <= risk[i] & value >= value[i] & (risk < risk[i] | value > value[i]))
  }, logical(1))
  pairs <- pairs[nondominated, , drop = FALSE]
  pairs[order(pairs[, 1L]), , drop = FALSE]
}

# Verify both hypothetical branches using the same reallocation rule used
# in the simulator, and independently sum the endpoint and dose at the leaves.
evaluate_policy_tree <- function(h, budget, config, solve, start_set) {
  reason <- terminal_reason(h, config)
  if (!is.null(reason)) {
    risk <- as.numeric(h$r >= config$m)
    stopifnot(risk <= budget)
    return(c(risk = risk, value = 0))
  }
  allocation <- allocate_dose(h, budget, config, solve, start_set)
  policy <- allocation$policy
  stopifnot(policy$risk <= budget, policy$value == max(allocation$q$q_mg))
  dose <- policy$action
  if (dose == "STOP") {
    stopifnot(policy$risk == 0, policy$value == 0)
    return(c(risk = 0, value = 0))
  }
  stopifnot(dose %in% allowed_doses(h, config, start_set))
  p <- next_dlt_probability(h, dose, config)
  u <- policy$after_no_dlt
  v <- policy$after_dlt
  stopifnot(p <= config$tau, p == policy$probability,
            policy$risk == (1 - p) * u$risk + p * v$risk,
            policy$value == config$amount[[dose]] + (1 - p) * u$value + p * v$value)
  y0 <- evaluate_policy_tree(transition_state(h, dose, 0L, config), u$risk,
                             config, solve, start_set)
  y1 <- evaluate_policy_tree(transition_state(h, dose, 1L, config), v$risk,
                             config, solve, start_set)
  c(risk = (1 - p) * y0[["risk"]] + p * y1[["risk"]],
    value = config$amount[[dose]] + (1 - p) * y0[["value"]] + p * y1[["value"]])
}

check_q_design <- function(config) {
  base <- initial_state()
  solve <- make_frontier_solver(config)
  for (dose in config$doses) {
    level <- match(dose, config$doses)
    no <- transition_state(base, dose, 0L, config)
    yes <- transition_state(base, dose, 1L, config)
    stopifnot(identical(allowed_doses(no, config, config$doses),
                        config$doses[abs(seq_along(config$doses) - level) <= 1L]),
              identical(allowed_doses(yes, config, config$doses),
                        config$doses[seq_along(config$doses) == level - 1L]))
  }

  small <- config
  small$K <- 3L
  small$m <- 2L
  small_solve <- make_frontier_solver(small)
  for (starts in list("L", c("L", "M"), config$doses)) {
    pruned <- frontier_table(small_solve(base, starts)$frontier)
    expected <- exhaustive_frontier(base, small, starts)
    stopifnot(isTRUE(all.equal(unname(as.matrix(pruned[, c("risk", "value_mg")])),
                               expected, tolerance = 1e-12)))
  }

  for (starts in list(config$doses, "L", c("L", "M"))) {
    root <- allocate_dose(base, config$epsilon, config, solve, starts)
    stopifnot(root$policy$action %in% c(starts, "STOP"))
    actual <- evaluate_policy_tree(base, config$epsilon, config, solve, starts)
    stopifnot(isTRUE(all.equal(unname(actual), c(root$policy$risk, root$policy$value),
                               tolerance = 1e-12)))
  }

  # Check the endpoint on a final-cycle DLT, including m = 1. A budget just
  # below the modeled event probability must exclude that first action.
  one <- config
  one$K <- one$m <- 1L
  one_solve <- make_frontier_solver(one)
  after <- transition_state(base, "L", 1L, one)
  stopifnot(one_solve(after)$frontier[[1L]]$risk == 1,
            terminal_reason(after, one) == "DLT_threshold")
  p <- next_dlt_probability(base, "L", one)
  below <- allocate_dose(base, p * (1 - 1e-12), one, one_solve, "L")
  exact <- allocate_dose(base, p, one, one_solve, "L")
  stopifnot(below$policy$action == "STOP", exact$policy$action == "L")

  # A model in which even L exceeds the next-DLT limit suspends enrollment.
  unsafe <- config
  unsafe$tau <- 0
  suspended <- simulate_q_trial(unsafe)
  stopifnot(nrow(suspended$cohorts) == 1L,
            suspended$cohorts$patients_enrolled == 0L,
            nrow(suspended$cycles) == 0L)
  invisible(TRUE)
}

check_q_trial <- function(trial, config, n_patients, cohort_size) {
  cycles <- trial$cycles
  patients <- trial$patients
  decisions <- trial$decisions
  enrolled <- subset(trial$cohorts, patients_enrolled > 0L)
  stopifnot(identical(patients$patient_id, seq_len(n_patients)),
            all(enrolled$patients_enrolled == cohort_size),
            all(subset(cycles, cohort == 1L & cycle == 1L)$dose == "L"),
            all(cycles$p_next_dlt <= config$tau),
            all(cycles$selected_risk <= cycles$budget_before),
            all(cycles$selected_risk ==
                  (1 - cycles$p_next_dlt) * cycles$b_no_dlt +
                  cycles$p_next_dlt * cycles$b_dlt),
            all(cycles$budget_after == ifelse(cycles$dlt == 0L, cycles$b_no_dlt,
                                             cycles$b_dlt)),
            all(cycles$dlt_after == cycles$dlt_before + cycles$dlt),
            all(with(subset(cycles, dlt_before == config$m - 1L), b_dlt == 1)),
            all(subset(cycles, cycle == 1L)$budget_before == config$epsilon),
            !anyDuplicated(cycles[c("patient_id", "cycle")]),
            sum(decisions$selected & decisions$action %in% config$doses) == nrow(cycles))
  for (rows in split(cycles, cycles$patient_id)) {
    level <- match(rows$dose, config$doses)
    stopifnot(identical(rows$cycle, seq_len(nrow(rows))),
              all(diff(rows$round) == 1L),
              all(head(rows$status_after, -1L) == "active"),
              all(tail(rows$budget_before, -1L) == head(rows$budget_after, -1L)),
              all(tail(rows$dlt_before, -1L) == head(rows$dlt_after, -1L)),
              all(abs(diff(level)) <= 1L),
              all(diff(level)[head(rows$dlt, -1L) == 1L] == -1L),
              max(rows$dlt_after) <= config$m)
  }
  invisible(TRUE)
}
