#' Effective sample size using an initial-positive-sequence ACF
#' @keywords internal
effective_sample_size_simple <- function(x) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 10L || stats::sd(x) == 0) return(NA_real_)

  ac <- as.numeric(stats::acf(
    x, plot = FALSE, lag.max = min(1000L, n - 1L)
  )$acf)[-1L]

  neg <- which(ac < 0)
  if (length(neg)) {
    last <- neg[1L] - 1L
    ac <- if (last >= 1L) ac[seq_len(last)] else numeric(0)
  }

  tau <- 1 + 2 * sum(ac, na.rm = TRUE)
  n / max(tau, 1)
}

#' Summarize a single BSCSM chain
#'
#' @param fit A `bscsm_fit`.
#' @return Data frame with means, SDs and ESS.
#' @export
bscsm_diagnostics <- function(fit) {
  pars <- list(
    K = fit$K,
    loglik = fit$loglik,
    lambda = fit$lambda,
    gamma = fit$gamma,
    tau2 = fit$tau2,
    tau_beta = fit$tau_beta
  )

  if (!is.null(fit$alpha) && ncol(fit$alpha)) {
    for (j in seq_len(ncol(fit$alpha))) pars[[paste0("alpha", j)]] <- fit$alpha[, j]
  }

  data.frame(
    parameter = names(pars),
    mean = vapply(pars, mean, numeric(1), na.rm = TRUE),
    sd = vapply(pars, stats::sd, numeric(1), na.rm = TRUE),
    ess = vapply(pars, effective_sample_size_simple, numeric(1)),
    row.names = NULL
  )
}

#' Extract move acceptance rates
#'
#' @param fit A `bscsm_fit`.
#' @return Data frame of acceptance rates.
#' @export
bscsm_acceptance <- function(fit) {
  a <- attr(fit, "accept")
  t <- attr(fit, "tried")
  if (is.null(a) || is.null(t)) return(data.frame())

  scalar <- c("alpha", "v", "gamma", "birth", "death", "shift", "tau_beta")
  out <- data.frame(
    move = scalar,
    accepted = vapply(scalar, function(nm) as.numeric(a[[nm]] %||% NA), numeric(1)),
    tried = vapply(scalar, function(nm) as.numeric(t[[nm]] %||% NA), numeric(1))
  )
  out$rate <- acceptance_rate(out$accepted, out$tried)

  if (length(a$beta)) {
    b <- data.frame(
      move = paste0("beta", seq_along(a$beta)),
      accepted = as.numeric(a$beta),
      tried = as.numeric(t$beta)
    )
    b$rate <- acceptance_rate(b$accepted, b$tried)
    out <- rbind(out, b)
  }

  out
}

#' Parallel-tempering swap diagnostics
#'
#' @param fit A PT `bscsm_fit`.
#' @return Data frame with adjacent temperature-pair swap rates.
#' @export
bscsm_swap_diagnostics <- function(fit) {
  temps <- attr(fit, "temperatures")
  rates <- attr(fit, "swap_acceptance")
  if (is.null(temps) || length(temps) < 2L) return(data.frame())

  data.frame(
    lower_temperature = temps[-length(temps)],
    upper_temperature = temps[-1L],
    swap_acceptance = rates
  )
}

#' Multichain R-hat and ESS summary
#' @keywords internal
summarize_multichain_diagnostics <- function(chain_fits) {
  if (length(chain_fits) < 2L) return(data.frame())

  n <- min(vapply(chain_fits, function(x) length(x$K), integer(1)))
  make_array <- function(extractor) {
    mat <- sapply(chain_fits, function(x) extractor(x)[seq_len(n)])
    posterior::as_draws_array(array(mat, dim = c(n, length(chain_fits), 1L)))
  }

  candidates <- list(
    K = function(x) x$K,
    loglik = function(x) x$loglik,
    lambda = function(x) x$lambda,
    gamma = function(x) x$gamma,
    tau2 = function(x) x$tau2,
    tau_beta = function(x) x$tau_beta
  )

  do.call(rbind, lapply(names(candidates), function(nm) {
    d <- make_array(candidates[[nm]])
    data.frame(
      parameter = nm,
      rhat = posterior::rhat(d),
      ess_bulk = posterior::ess_bulk(d),
      ess_tail = posterior::ess_tail(d)
    )
  }))
}
