#' Combine independent BSCSM chains
#' @keywords internal
combine_chain_fits <- function(fits) {
  if (!length(fits)) stop("No chain fits supplied.", call. = FALSE)

  out <- list(
    K = unlist(lapply(fits, `[[`, "K"), use.names = FALSE),
    centers = unlist(lapply(fits, `[[`, "centers"), recursive = FALSE),
    k_of_i = unlist(lapply(fits, `[[`, "k_of_i"), recursive = FALSE),
    beta = unlist(lapply(fits, `[[`, "beta"), recursive = FALSE),
    beta_loc = do.call(rbind, lapply(fits, `[[`, "beta_loc")),
    alpha = do.call(rbind, lapply(fits, `[[`, "alpha")),
    lambda = unlist(lapply(fits, `[[`, "lambda"), use.names = FALSE),
    gamma = unlist(lapply(fits, `[[`, "gamma"), use.names = FALSE),
    tau2 = unlist(lapply(fits, `[[`, "tau2"), use.names = FALSE),
    tau_beta = unlist(lapply(fits, `[[`, "tau_beta"), use.names = FALSE),
    v = do.call(rbind, lapply(fits, `[[`, "v")),
    loglik = unlist(lapply(fits, `[[`, "loglik"), use.names = FALSE),
    chains = fits
  )
  class(out) <- c("bscsm_fit", "list")
  out
}

#' Run multiple independent BSCSM chains
#'
#' Each independent chain can itself use the full parallel-tempering ladder.
#'
#' @param data BSCSM data object.
#' @param n_chains Number of independent chains.
#' @param parallel_chains Number of chains to execute concurrently.
#' @param n_iter,burn,thin MCMC controls.
#' @param K_init Initial number of clusters.
#' @param centers_init Initial centers, or NULL.
#' @param base_seed Base RNG seed.
#' @param temperatures PT ladder.
#' @param swap_every PT swap interval.
#' @param hyper Prior settings.
#' @param verbose Print progress.
#' @return Combined `bscsm_fit` with per-chain diagnostics attached.
#' @export
run_n_chains <- function(
    data,
    n_chains = 3L,
    parallel_chains = min(n_chains, max(1L, parallel::detectCores() - 1L)),
    n_iter = 5000L,
    burn = 2500L,
    thin = 5L,
    K_init = 3L,
    centers_init = NULL,
    base_seed = 2026L,
    temperatures = bscsm_temperatures(),
    swap_every = 15L,
    hyper = bscsm_priors(),
    verbose = TRUE
) {
  n_chains <- as.integer(n_chains)
  parallel_chains <- max(1L, min(as.integer(parallel_chains), n_chains))
  if (n_chains < 1L) stop("`n_chains` must be >= 1.", call. = FALSE)

  seeds <- as.integer(base_seed + 100000L * seq_len(n_chains))

  run_one <- function(j) {
    centers_j <- centers_init
    if (is.null(centers_j)) {
      set_bscsm_seed(seeds[j])
      ids <- sample(seq_len(data$m))
      centers_j <- choose_spread_centers(data, K_init, candidate_ids = ids)
    }

    run_rjmcmc_pt(
      data = data,
      n_iter = n_iter,
      burn = burn,
      thin = thin,
      K_init = K_init,
      centers_init = centers_j,
      temperatures = temperatures,
      swap_every = swap_every,
      seed = seeds[j],
      hyper = hyper,
      verbose = isTRUE(verbose) && parallel_chains == 1L
    )
  }

  if (.Platform$OS.type == "windows" && parallel_chains > 1L) {
    cl <- parallel::makeCluster(parallel_chains)
    on.exit(parallel::stopCluster(cl), add = TRUE)

    # Package functions are loaded by namespace on workers.
    pkg <- utils::packageName()
    if (!is.null(pkg) && nzchar(pkg)) {
      parallel::clusterEvalQ(cl, library(pkg, character.only = TRUE))
    }

    fits <- parallel::parLapply(cl, seq_len(n_chains), run_one)
  } else if (parallel_chains > 1L) {
    fits <- parallel::mclapply(
      seq_len(n_chains), run_one, mc.cores = parallel_chains
    )
  } else {
    fits <- lapply(seq_len(n_chains), run_one)
  }

  combined <- combine_chain_fits(fits)
  combined$multichain_diagnostics <- summarize_multichain_diagnostics(fits)
  combined$acceptance_by_chain <- do.call(rbind, lapply(seq_along(fits), function(j) {
    x <- bscsm_acceptance(fits[[j]])
    if (nrow(x)) x$chain <- j
    x
  }))
  combined$swap_by_chain <- do.call(rbind, lapply(seq_along(fits), function(j) {
    x <- bscsm_swap_diagnostics(fits[[j]])
    if (nrow(x)) x$chain <- j
    x
  }))
  combined$chain_seeds <- seeds
  combined
}
