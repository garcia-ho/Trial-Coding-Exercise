# Design inputs, clinical actions and the known recurrent-DLT model.
q_config <- function(K, m, amount, x, theta, epsilon = 0.05, tau = 0.20,
                     lambda_y = 0.5, lambda_d = 0.5) {
  unit_interval <- function(x) {
    is.numeric(x) && length(x) == 1L && is.finite(x) && x >= 0 && x <= 1
  }
  positive_integer <- function(x) {
    is.numeric(x) && length(x) == 1L && is.finite(x) &&
      x >= 1 && x < .Machine$integer.max && x == floor(x)
  }
  doses <- c("L", "M", "H")
  coefficients <- c("alpha", "beta", "gamma", "eta")
  stopifnot(
    positive_integer(K), positive_integer(m), m <= K,
    identical(names(amount), doses), is.numeric(amount),
    all(is.finite(amount)), all(amount > 0), all(diff(amount) > 0),
    identical(names(x), doses), is.numeric(x), all(is.finite(x)),
    all(diff(x) > 0),
    identical(names(theta), coefficients), is.numeric(theta),
    all(is.finite(theta)), theta[["beta"]] > 0,
    unit_interval(epsilon), unit_interval(tau),
    unit_interval(lambda_y), unit_interval(lambda_d)
  )
  list(K = as.integer(K), m = as.integer(m), doses = doses, amount = amount,
       x = x, theta = theta, epsilon = epsilon, tau = tau,
       lambda_y = lambda_y, lambda_d = lambda_d)
}

initial_state <- function() {
  list(j = 1L, r = 0L, previous_dose = NA_character_, previous_dlt = 0L,
       R = 0, C = 0)
}

terminal_reason <- function(h, config) {
  if (h$r >= config$m) return("DLT_threshold")
  if (h$j > config$K) return("completed")
  if (h$previous_dlt == 1L && h$previous_dose == "L") return("DLT_at_L")
  NULL
}

allowed_doses <- function(h, config, start_set) {
  if (!is.null(terminal_reason(h, config))) return(character())
  if (h$j == 1L) return(config$doses[config$doses %in% start_set])
  previous_level <- match(h$previous_dose, config$doses)
  if (h$previous_dlt == 1L) return(config$doses[previous_level - 1L])
  config$doses[abs(seq_along(config$doses) - previous_level) <= 1L]
}

next_dlt_probability <- function(h, dose, config) {
  theta <- config$theta
  plogis(theta[["alpha"]] + theta[["beta"]] * config$x[[dose]] +
           theta[["gamma"]] * h$R + theta[["eta"]] * h$C)
}

transition_state <- function(h, dose, y, config) {
  list(j = h$j + 1L, r = h$r + y, previous_dose = dose, previous_dlt = y,
       R = config$lambda_y * h$R + y,
       C = config$lambda_d * h$C + config$x[[dose]])
}
