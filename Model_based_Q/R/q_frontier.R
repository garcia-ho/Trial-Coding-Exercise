# Exact Pareto pruning with pointers to both child policies.
policy_record <- function(risk, value, action, probability = NA_real_,
                          after_no_dlt = NULL, after_dlt = NULL) {
  list(risk = risk, value = value, action = action, probability = probability,
       after_no_dlt = after_no_dlt, after_dlt = after_dlt)
}

pareto_frontier <- function(policies) {
  risk <- vapply(policies, `[[`, numeric(1), "risk")
  value <- vapply(policies, `[[`, numeric(1), "value")
  index <- order(risk, -value, method = "radix")
  ordered_value <- value[index]
  improves <- c(TRUE, ordered_value[-1L] > head(cummax(ordered_value), -1L))
  policies[index[improves]]
}

make_frontier_solver <- function(config) {
  cache <- new.env(parent = emptyenv())

  solve <- function(h, start_set = config$doses) {
    stopifnot(all(start_set %in% config$doses))
    reason <- terminal_reason(h, config)
    if (!is.null(reason)) {
      action <- if (reason == "completed") "COMPLETE" else "STOP"
      return(list(frontier = list(policy_record(as.numeric(h$r >= config$m),
                                               0, action)),
                  by_action = list(), probabilities = numeric(),
                  allowed = character()))
    }

    allowed <- allowed_doses(h, config, start_set)
    # Hexadecimal doubles distinguish exact stored histories. The start set
    # only affects cycle 1, so subsequent states can share the cache.
    start_key <- if (h$j == 1L) paste(allowed, collapse = "") else ""
    key <- paste(h$j, h$r, h$previous_dose, h$previous_dlt,
                 sprintf("%a", h$R), sprintf("%a", h$C), start_key, sep = "|")
    existing <- cache[[key]]
    if (!is.null(existing)) return(existing)

    probabilities <- vapply(allowed, function(dose) {
      next_dlt_probability(h, dose, config)
    }, numeric(1))
    by_action <- list(STOP = list(policy_record(0, 0, "STOP")))
    for (dose in allowed[probabilities <= config$tau]) {
      p <- probabilities[[dose]]
      f0 <- solve(transition_state(h, dose, 0L, config))$frontier
      f1 <- solve(transition_state(h, dose, 1L, config))$frontier
      pairs <- vector("list", length(f0) * length(f1))
      pair_index <- 0L
      for (u in f0) {
        for (v in f1) {
          pair_index <- pair_index + 1L
          pairs[[pair_index]] <- policy_record(
            risk = (1 - p) * u$risk + p * v$risk,
            value = config$amount[[dose]] + (1 - p) * u$value + p * v$value,
            action = dose, probability = p, after_no_dlt = u, after_dlt = v
          )
        }
      }
      by_action[[dose]] <- pareto_frontier(pairs)
    }

    # Pool in dose order so exact duplicates keep the lower current dose.
    combined <- unlist(by_action, recursive = FALSE, use.names = FALSE)
    result <- list(frontier = pareto_frontier(combined), by_action = by_action,
                   probabilities = probabilities, allowed = allowed)
    cache[[key]] <- result
    result
  }

  solve
}

best_feasible_policy <- function(frontier, budget) {
  if (!length(frontier)) return(NULL)
  risk <- vapply(frontier, `[[`, numeric(1), "risk")
  # A frontier is ordered by increasing risk and strictly increasing value.
  feasible <- which(risk <= budget)
  if (!length(feasible)) return(NULL)
  frontier[[tail(feasible, 1L)]]
}

allocate_dose <- function(h, budget, config, solve, start_set = config$doses) {
  stopifnot(is.numeric(budget), length(budget) == 1L, is.finite(budget),
            budget >= 0, budget <= 1)
  result <- solve(h, start_set)
  selected <- best_feasible_policy(result$frontier, budget)
  q <- data.frame(action = c(config$doses, "STOP"),
                  p_next_dlt = NA_real_, min_course_risk = NA_real_,
                  q_mg = -Inf, reason = "not_allowed")
  for (action in q$action) {
    row <- match(action, q$action)
    if (action %in% result$allowed) {
      q$p_next_dlt[row] <- result$probabilities[[action]]
      q$reason[row] <- "next_DLT_limit"
    }
    action_frontier <- result$by_action[[action]]
    if (!length(action_frontier)) next
    q$min_course_risk[row] <- action_frontier[[1L]]$risk
    policy <- best_feasible_policy(action_frontier, budget)
    q$reason[row] <- "course_budget"
    if (!is.null(policy)) {
      q$q_mg[row] <- policy$value
      q$reason[row] <- "feasible"
    }
  }
  list(policy = selected, q = q, frontier = result)
}

frontier_table <- function(frontier) {
  data.frame(
    action = vapply(frontier, `[[`, character(1), "action"),
    risk = vapply(frontier, `[[`, numeric(1), "risk"),
    value_mg = vapply(frontier, `[[`, numeric(1), "value")
  )
}
