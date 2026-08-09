#!/usr/bin/env Rscript

############################################################
# Project: Bayesian Spatially Clustered Survival Model
# Script:  BSCSM_MAIN_3chains_parallel_tempering_fixed.R
#
# Main updates:
#   (1) Removed eps/sigma2 completely
#   (2) Cached district-level likelihoods
#   (3) Precomputed all district-to-district distances
#   (4) Parallelized Monte Carlo replications
#   (5) Generated Figure 5 performance summaries during sampling
#   (6) Changed simulation grid to m = 16 on a 4 x 4 lattice
#   (7) Runs 3 independent MCMC chains
#   (8) Uses parallel tempering within each chain
#       T = {1, 1.5, 2, 3, 4, 5, 7, 10, 15, 20}
#   (9) Attempts adjacent-temperature swaps every 15 iterations
#  (10) Retains only T = 1 draws for posterior inference
############################################################

suppressPackageStartupMessages({
  pkgs <- c(
    "Matrix", "igraph", "ggplot2", "dplyr", "tidyr",
    "purrr", "tibble", "readr", "parallel", "clue",
    "bench", "ps", "posterior"
  )
  for (p in pkgs) {
    if (!requireNamespace(p, quietly = TRUE)) {
      install.packages(p, repos = "https://cloud.r-project.org")
    }
  }
  
  library(Matrix)
  library(igraph)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(tibble)
  library(readr)
  library(parallel)
  library(clue)
  library(bench)
  library(ps)
  library(posterior)
  
})

############################################################
# 0. Global settings
############################################################

USE_COLLAPSED_BD <- TRUE
SMALL_W <- 1e-12

HYPER_DEFAULT <- list(
  D_alpha = 100,
  alpha0 = 0,
  a_lambda = 1,
  b_lambda = 1,
  a_gamma = 1,
  b_gamma = 1,
  a_tau = 1,
  b_tau = 1,
  nu_beta = as.numeric(Sys.getenv("NU_BETA", "2")),
  nu_tau_beta = as.numeric(Sys.getenv("NU_TAU_BETA", "3")),
  scale_tau_beta = as.numeric(Sys.getenv("SCALE_TAU_BETA", "5")),
  lambda_K = as.numeric(Sys.getenv("LAMBDA_K", "1")),
  K_max = as.integer(Sys.getenv("K_MAX", "5"))
)

set_seed <- function(seed = 123) {
  set.seed(seed)
  RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion")
}

`%||%` <- function(a, b) if (is.null(a)) b else a

safe_exp <- function(x, max_x = 700) {
  exp(pmin(x, max_x))
}

row_center <- function(v) {
  v - mean(v)
}

safe_prob <- function(w) {
  w <- as.numeric(w)
  w[!is.finite(w) | w < 0] <- 0
  s <- sum(w)
  if (s <= 0) rep(1 / length(w), length(w)) else w / s
}

log_half_t <- function(s, nu, scale0) {
  if (s <= 0) return(-Inf)
  log(2) + dt(s / scale0, df = nu, log = TRUE) - log(scale0)
}

log_prior_K <- function(K, lambda_K = 1, K_max = 5) {
  if (K < 1 || K > K_max) return(-Inf)
  dpois(K - 1, lambda = lambda_K, log = TRUE)
}

get_pdf_device <- function() {
  if (capabilities("cairo")) return(grDevices::cairo_pdf)
  return(grDevices::pdf)
}

############################################################
# 1. Spatial grid and precomputed distances
############################################################

make_grid_coords <- function(nx = 4, ny = 4) {
  expand.grid(x = seq_len(nx), y = seq_len(ny))
}

rook_adjacency <- function(coords) {
  m <- nrow(coords)
  W <- Matrix(0, m, m, sparse = TRUE)
  
  for (i in seq_len(m)) {
    xi <- coords$x[i]
    yi <- coords$y[i]
    nbr <- which((abs(coords$x - xi) + abs(coords$y - yi)) == 1)
    if (length(nbr)) W[i, nbr] <- 1
  }
  
  diag(W) <- 0
  W
}

icar_precision <- function(W) {
  D <- Diagonal(n = nrow(W), x = Matrix::rowSums(W))
  as(D - W, "dgCMatrix")
}

precompute_distances <- function(coords) {
  D <- as.matrix(dist(as.matrix(coords[, c("x", "y")])))
  storage.mode(D) <- "double"
  D
}

assign_to_centers_vec <- function(D_all, centers_idx) {
  Dcp <- D_all[centers_idx, , drop = FALSE]
  max.col(-t(Dcp), ties.method = "first")
}

assign_clusters <- function(m, D_all, centers_idx) {
  K <- length(centers_idx)
  k_of_i <- assign_to_centers_vec(D_all, centers_idx)
  split(seq_len(m), factor(k_of_i, levels = seq_len(K)))
}

refresh_partition <- function(data, state) {
  state$G <- assign_clusters(data$m, data$D_all, state$centers)
  state$k_of_i <- assign_to_centers_vec(data$D_all, state$centers)
  state
}

is_connected_cluster <- function(W, members) {
  members <- as.integer(members)
  if (length(members) <= 1) return(TRUE)
  
  W_sub <- as.matrix(W[members, members, drop = FALSE])
  g <- igraph::graph_from_adjacency_matrix(
    W_sub,
    mode = "undirected",
    diag = FALSE
  )
  
  igraph::is_connected(g)
}

all_clusters_connected <- function(data, state) {
  if (!isTRUE(data$enforce_contiguity)) return(TRUE)
  
  for (k in seq_len(state$K)) {
    if (!is_connected_cluster(data$W, state$G[[k]])) {
      return(FALSE)
    }
  }
  
  TRUE
}

############################################################
# 2. Simulation scenarios: m = 16, 4 x 4 grid
############################################################

get_scenario_config <- function(scenario = 3) {
  if (scenario == 1) {
    return(list(
      nx = 4,
      ny = 4,
      m = 16,
      n_i = rep(80, 16),
      K = 1,
      centers = c(6),
      beta = c(1),
      alpha = c(0.5, -0.5),
      lambda = 0.5,
      gamma = 1.5,
      tau2 = 0.10
    ))
  }
  
  if (scenario == 2) {
    return(list(
      nx = 4,
      ny = 4,
      m = 16,
      n_i = rep(80, 16),
      K = 2,
      centers = c(3, 14),
      beta = c(-1, 1),
      alpha = c(0.5, -0.5),
      lambda = 0.5,
      gamma = 1.5,
      tau2 = 0.10
    ))
  }
  
  if (scenario == 3) {
    return(list(
      nx = 4,
      ny = 4,
      m = 16,
      n_i = rep(80, 16),
      K = 3,
      centers = c(3, 10, 14),
      beta = c(-1, 1, 2),
      alpha = c(0.5, -0.5),
      lambda = 0.5,
      gamma = 1.5,
      tau2 = 0.10
    ))
  }
  
  stop("Unsupported scenario. Use 1, 2, or 3.")
}

build_index <- function(n_i) {
  ij2idx <- vector("list", length(n_i))
  cnt <- 0
  
  for (i in seq_along(n_i)) {
    idx <- seq(cnt + 1, cnt + n_i[i])
    ij2idx[[i]] <- idx
    cnt <- max(idx)
  }
  
  list(ij2idx = ij2idx, N = sum(n_i))
}

sim_bscsm_data <- function(
    m = 16,
    nx = 4,
    ny = 4,
    n_i = rep(80, 16),
    K_true = 3,
    centers_true = c(3, 10, 14),
    beta_true = c(-1, 1, 2),
    alpha_true = c(0.5, -0.5),
    lambda_true = 0.5,
    gamma_true = 1.5,
    tau2_true = 0.10,
    seed = 20250825,
    standardize_X = TRUE,
    standardize_Z = TRUE,
    enforce_contiguity = TRUE
) {
  set_seed(seed)
  
  stopifnot(m == nx * ny)
  stopifnot(length(n_i) == m)
  stopifnot(length(centers_true) == K_true)
  stopifnot(length(beta_true) == K_true)
  
  coords <- make_grid_coords(nx, ny)
  W <- rook_adjacency(coords)
  C <- icar_precision(W)
  D_all <- precompute_distances(coords)
  
  G_true <- assign_clusters(m, D_all, centers_true)
  k_of_i_true <- assign_to_centers_vec(D_all, centers_true)
  
  eig <- eigen(as.matrix(C), symmetric = TRUE)
  keep <- which(eig$values > 1e-8)
  z <- rnorm(length(keep))
  v <- as.numeric(eig$vectors[, keep, drop = FALSE] %*% (z / sqrt(eig$values[keep])))
  v <- row_center(v * sqrt(tau2_true))
  
  idx_map <- build_index(n_i)
  
  x_list <- vector("list", m)
  Z_list <- vector("list", m)
  
  for (i in seq_len(m)) {
    ni <- n_i[i]
    x_list[[i]] <- rnorm(ni)
    Z_list[[i]] <- cbind(rnorm(ni), rnorm(ni))
  }
  
  if (standardize_X) {
    x_all <- unlist(x_list, use.names = FALSE)
    mu_x <- mean(x_all)
    sc_x <- max(1e-12, 2 * sd(x_all))
    for (i in seq_len(m)) {
      x_list[[i]] <- (x_list[[i]] - mu_x) / sc_x
    }
  } else {
    mu_x <- 0
    sc_x <- 1
  }
  
  if (standardize_Z) {
    z1 <- unlist(lapply(Z_list, function(M) M[, 1]), use.names = FALSE)
    z2 <- unlist(lapply(Z_list, function(M) M[, 2]), use.names = FALSE)
    
    mu_z <- c(mean(z1), mean(z2))
    sc_z <- pmax(1e-12, 2 * c(sd(z1), sd(z2)))
    
    for (i in seq_len(m)) {
      Zi <- Z_list[[i]]
      Zi[, 1] <- (Zi[, 1] - mu_z[1]) / sc_z[1]
      Zi[, 2] <- (Zi[, 2] - mu_z[2]) / sc_z[2]
      Z_list[[i]] <- Zi
    }
  } else {
    mu_z <- c(0, 0)
    sc_z <- c(1, 1)
  }
  
  t_list <- vector("list", m)
  d_list <- vector("list", m)
  logt_list <- vector("list", m)
  
  for (i in seq_len(m)) {
    ni <- n_i[i]
    beta_i <- beta_true[k_of_i_true[i]]
    
    nu <- as.numeric(
      x_list[[i]] * beta_i +
        Z_list[[i]] %*% alpha_true +
        v[i]
    )
    
    U <- runif(ni)
    tij <- (-log(U) / (lambda_true * safe_exp(nu)))^(1 / gamma_true)
    
    Cij <- rexp(ni, rate = 0.1)
    delta <- as.integer(tij <= Cij)
    t_obs <- pmin(tij, Cij)
    
    t_list[[i]] <- t_obs
    d_list[[i]] <- delta
    logt_list[[i]] <- log(pmax(t_obs, 1e-12))
  }
  
  list(
    m = m,
    nx = nx,
    ny = ny,
    n_i = n_i,
    coords = coords,
    W = W,
    C = C,
    D_all = D_all,
    deg = as.numeric(Matrix::rowSums(W)),
    G_true = G_true,
    k_of_i_true = k_of_i_true,
    centers_true = centers_true,
    beta_true = beta_true,
    beta_true_i = beta_true[k_of_i_true],
    alpha_true = alpha_true,
    lambda_true = lambda_true,
    gamma_true = gamma_true,
    tau2_true = tau2_true,
    x = x_list,
    Z = Z_list,
    t = t_list,
    delta = d_list,
    logt = logt_list,
    v_true = v,
    x_center = mu_x,
    x_scale = sc_x,
    z_center = mu_z,
    z_scale = sc_z,
    enforce_contiguity = enforce_contiguity,
    p = ncol(Z_list[[1]])
  )
}

############################################################
# 3. Cached district-level likelihood
############################################################

district_loglik_contrib <- function(data, state, i, k_override = NULL, beta_override = NULL) {
  k <- k_override %||% state$k_of_i[i]
  beta_i <- beta_override %||% state$beta[k]
  
  xij <- data$x[[i]]
  Zij <- data$Z[[i]]
  
  nu <- as.numeric(
    xij * beta_i +
      Zij %*% state$alpha +
      state$v[i]
  )
  
  sum(
    data$delta[[i]] *
      (
        log(state$lambda) +
          log(state$gamma) +
          (state$gamma - 1) * data$logt[[i]] +
          nu
      ) -
      state$lambda * state$tpow[[i]] * safe_exp(nu)
  )
}

recompute_ll_cache <- function(data, state, districts = NULL) {
  if (is.null(districts)) {
    districts <- seq_len(data$m)
  }
  
  for (i in districts) {
    state$ll_i[i] <- district_loglik_contrib(data, state, i)
  }
  
  state$loglik <- sum(state$ll_i)
  state
}

loglik_all <- function(data, state) {
  state$loglik
}

logprior_all <- function(data, state, hyper) {
  lp <- 0
  
  lp <- lp -
    0.5 * sum(state$alpha^2) / hyper$D_alpha -
    length(state$alpha) * 0.5 * log(2 * pi * hyper$D_alpha)
  
  tb <- pmax(state$tau_beta, 1e-8)
  
  for (bk in state$beta) {
    lp <- lp + dt(bk / tb, df = hyper$nu_beta, log = TRUE) - log(tb)
  }
  
  lp <- lp + log_half_t(tb, hyper$nu_tau_beta, hyper$scale_tau_beta)
  
  lp <- lp + dgamma(
    state$lambda,
    shape = hyper$a_lambda,
    rate = hyper$b_lambda,
    log = TRUE
  )
  
  lp <- lp + dgamma(
    state$gamma,
    shape = hyper$a_gamma,
    rate = hyper$b_gamma,
    log = TRUE
  )
  
  rC <- nrow(data$C) - 1
  quad <- as.numeric(crossprod(state$v, data$C %*% state$v))
  
  lp <- lp +
    (rC / 2) * log(1 / state$tau2) -
    0.5 * quad / state$tau2
  
  lp <- lp +
    dgamma(1 / state$tau2, shape = hyper$a_tau, rate = hyper$b_tau, log = TRUE) +
    log(1 / (state$tau2^2))
  
  lp <- lp + log_prior_K(state$K, hyper$lambda_K, hyper$K_max)
  
  lp
}

logpost <- function(data, state, hyper, temperature = 1) {
  temperature <- as.numeric(temperature)
  if (!is.finite(temperature) || temperature < 1) stop("temperature must be >= 1.")
  (loglik_all(data, state) + logprior_all(data, state, hyper)) / temperature
}

############################################################
# 4. State initialization
############################################################

init_state <- function(
    data,
    K = 3,
    centers_idx = c(3, 10, 14),
    rB = 0.20,
    rD = 0.30,
    rS = 0.30,
    alpha_rw_var = 0.05,
    v_rw_var = 0.05,
    seed = 1
) {
  set_seed(seed)
  
  G <- assign_clusters(data$m, data$D_all, centers_idx)
  k_of_i <- assign_to_centers_vec(data$D_all, centers_idx)
  
  p <- data$p
  
  state <- list(
    K = K,
    centers = centers_idx,
    G = G,
    k_of_i = k_of_i,
    beta = rep(0, K),
    alpha = rep(0, p),
    lambda = 0.5,
    gamma = 1.5,
    v = rep(0, data$m),
    tau2 = 0.10,
    tau_beta = 2.5,
    tpow = lapply(data$logt, function(lt) exp(1.5 * lt)),
    ll_i = rep(NA_real_, data$m),
    loglik = NA_real_,
    rB = rB,
    rD = rD,
    rS = rS,
    ._beta_s2 = rep(0.20, K),
    ._alpha_s2 = alpha_rw_var,
    ._gamma_s2 = 0.02,
    ._v_s2 = v_rw_var,
    ._tau_beta_s2 = 0.05,
    accept = list(
      beta = rep(0, K),
      alpha = 0,
      v = 0,
      gamma = 0,
      birth = 0,
      death = 0,
      shift = 0,
      tau_beta = 0
    ),
    tried = list(
      beta = rep(0, K),
      alpha = 0,
      v = 0,
      gamma = 0,
      birth = 0,
      death = 0,
      shift = 0,
      tau_beta = 0
    )
  )
  
  state <- recompute_ll_cache(data, state)
  state
}

resize_beta_birth <- function(state, pos, val = 0) {
  state$beta <- append(state$beta, val, after = pos - 1)
  state$._beta_s2 <- append(state$._beta_s2, 0.20, after = pos - 1)
  state$accept$beta <- append(state$accept$beta, 0, after = pos - 1)
  state$tried$beta <- append(state$tried$beta, 0, after = pos - 1)
  state
}

resize_beta_death <- function(state, pos) {
  state$beta <- state$beta[-pos]
  state$._beta_s2 <- state$._beta_s2[-pos]
  state$accept$beta <- state$accept$beta[-pos]
  state$tried$beta <- state$tried$beta[-pos]
  state
}

############################################################
# 5. Parameter updates
############################################################

update_beta <- function(data, state, hyper, temperature = 1) {
  for (k in seq_len(state$K)) {
    state$tried$beta[k] <- state$tried$beta[k] + 1
    
    b_old <- state$beta[k]
    b_new <- rnorm(1, b_old, sqrt(state$._beta_s2[k]))
    
    districts <- state$G[[k]]
    
    old_ll <- sum(state$ll_i[districts])
    
    old_beta <- state$beta
    state_prop <- state
    state_prop$beta[k] <- b_new
    state_prop <- recompute_ll_cache(data, state_prop, districts)
    
    new_ll <- sum(state_prop$ll_i[districts])
    
    tb <- pmax(state$tau_beta, 1e-8)
    
    old_prior <- dt(b_old / tb, df = hyper$nu_beta, log = TRUE) - log(tb)
    new_prior <- dt(b_new / tb, df = hyper$nu_beta, log = TRUE) - log(tb)
    
    logr <- ((new_ll - old_ll) + (new_prior - old_prior)) / temperature
    
    if (is.finite(logr) && log(runif(1)) < logr) {
      state <- state_prop
      state$accept$beta[k] <- state$accept$beta[k] + 1
    } else {
      state$beta <- old_beta
    }
  }
  
  state
}

update_alpha <- function(data, state, hyper, temperature = 1) {
  state$tried$alpha <- state$tried$alpha + 1
  
  a_old <- state$alpha
  a_new <- rnorm(length(a_old), a_old, sqrt(state$._alpha_s2))
  
  old_lp <- logpost(data, state, hyper, temperature)
  
  state_prop <- state
  state_prop$alpha <- a_new
  state_prop <- recompute_ll_cache(data, state_prop)
  
  new_lp <- logpost(data, state_prop, hyper, temperature)
  
  logr <- new_lp - old_lp
  
  if (is.finite(logr) && log(runif(1)) < logr) {
    state <- state_prop
    state$accept$alpha <- state$accept$alpha + 1
  }
  
  state
}

update_v <- function(data, state, hyper, temperature = 1) {
  state$tried$v <- state$tried$v + 1
  
  old_lp <- logpost(data, state, hyper, temperature)
  
  v_new <- state$v + rnorm(data$m, 0, sqrt(state$._v_s2))
  v_new <- row_center(v_new)
  
  state_prop <- state
  state_prop$v <- v_new
  state_prop <- recompute_ll_cache(data, state_prop)
  
  new_lp <- logpost(data, state_prop, hyper, temperature)
  
  logr <- new_lp - old_lp
  
  if (is.finite(logr) && log(runif(1)) < logr) {
    state <- state_prop
    state$accept$v <- state$accept$v + 1
  }
  
  state
}

update_lambda <- function(data, state, hyper, temperature = 1) {
  total_events <- sum(unlist(data$delta, use.names = FALSE))
  
  denom <- 0
  
  for (i in seq_len(data$m)) {
    k <- state$k_of_i[i]
    beta_i <- state$beta[k]
    
    nu <- as.numeric(
      data$x[[i]] * beta_i +
        data$Z[[i]] %*% state$alpha +
        state$v[i]
    )
    
    denom <- denom + sum(state$tpow[[i]] * safe_exp(nu))
  }
  
  state$lambda <- rgamma(
    1,
    shape = 1 + (hyper$a_lambda + total_events - 1) / temperature,
    rate = (hyper$b_lambda + denom) / temperature
  )
  
  state <- recompute_ll_cache(data, state)
  state
}

update_gamma <- function(data, state, hyper, temperature = 1) {
  state$tried$gamma <- state$tried$gamma + 1
  
  g_old <- state$gamma
  logg_new <- rnorm(1, log(g_old), sqrt(state$._gamma_s2))
  g_new <- exp(logg_new)
  
  old_lp <- logpost(data, state, hyper, temperature)
  
  state_prop <- state
  state_prop$gamma <- g_new
  state_prop$tpow <- lapply(data$logt, function(lt) exp(g_new * lt))
  state_prop <- recompute_ll_cache(data, state_prop)
  
  new_lp <- logpost(data, state_prop, hyper, temperature)
  
  logr <- new_lp - old_lp + logg_new - log(g_old)
  
  if (is.finite(logr) && log(runif(1)) < logr) {
    state <- state_prop
    state$accept$gamma <- state$accept$gamma + 1
  }
  
  state
}

update_tau2 <- function(data, state, hyper, temperature = 1) {
  rC <- nrow(data$C) - 1
  quad <- as.numeric(crossprod(state$v, data$C %*% state$v))
  
  prec <- rgamma(
    1,
    shape = 1 + (hyper$a_tau + rC / 2 - 1) / temperature,
    rate = (hyper$b_tau + 0.5 * quad) / temperature
  )
  
  state$tau2 <- 1 / prec
  state
}

update_tau_beta <- function(data, state, hyper, temperature = 1) {
  state$tried$tau_beta <- state$tried$tau_beta + 1
  
  old_lp <- logpost(data, state, hyper, temperature)
  
  old <- state$tau_beta
  log_new <- rnorm(1, log(old), sqrt(state$._tau_beta_s2))
  new <- exp(log_new)
  
  state_prop <- state
  state_prop$tau_beta <- new
  
  new_lp <- logpost(data, state_prop, hyper, temperature)
  
  logr <- new_lp - old_lp + log_new - log(old)
  
  if (is.finite(logr) && log(runif(1)) < logr) {
    state <- state_prop
    state$accept$tau_beta <- state$accept$tau_beta + 1
  }
  
  state
}

############################################################
# 6. RJMCMC cluster moves
############################################################

propose_birth <- function(data, state, hyper, temperature = 1) {
  state$tried$birth <- state$tried$birth + 1
  
  if (state$K >= hyper$K_max) return(state)
  
  candidates <- setdiff(seq_len(data$m), state$centers)
  if (!length(candidates)) return(state)
  
  new_center <- sample(candidates, 1)
  
  state_prop <- state
  state_prop$K <- state$K + 1
  state_prop$centers <- c(state$centers, new_center)
  state_prop <- resize_beta_birth(state_prop, pos = state_prop$K, val = rnorm(1, 0, 0.5))
  state_prop <- refresh_partition(data, state_prop)
  
  if (!all_clusters_connected(data, state_prop)) return(state)
  
  state_prop <- recompute_ll_cache(data, state_prop)
  
  old_lp <- logpost(data, state, hyper, temperature)
  new_lp <- logpost(data, state_prop, hyper, temperature)
  
  q_forward <- -log(length(candidates))
  q_backward <- -log(state_prop$K)
  
  logr <- new_lp - old_lp + q_backward - q_forward
  
  if (is.finite(logr) && log(runif(1)) < logr) {
    state_prop$accept$birth <- state_prop$accept$birth + 1
    return(state_prop)
  }
  
  state
}

propose_death <- function(data, state, hyper, temperature = 1) {
  state$tried$death <- state$tried$death + 1
  
  if (state$K <= 1) return(state)
  
  remove_pos <- sample(seq_len(state$K), 1)
  
  state_prop <- state
  state_prop$centers <- state$centers[-remove_pos]
  state_prop$K <- state$K - 1
  state_prop <- resize_beta_death(state_prop, remove_pos)
  state_prop <- refresh_partition(data, state_prop)
  
  if (!all_clusters_connected(data, state_prop)) return(state)
  
  state_prop <- recompute_ll_cache(data, state_prop)
  
  old_lp <- logpost(data, state, hyper, temperature)
  new_lp <- logpost(data, state_prop, hyper, temperature)
  
  candidates_reverse <- setdiff(seq_len(data$m), state_prop$centers)
  
  q_forward <- -log(state$K)
  q_backward <- -log(length(candidates_reverse))
  
  logr <- new_lp - old_lp + q_backward - q_forward
  
  if (is.finite(logr) && log(runif(1)) < logr) {
    state_prop$accept$death <- state_prop$accept$death + 1
    return(state_prop)
  }
  
  state
}

propose_shift <- function(data, state, hyper, temperature = 1) {
  state$tried$shift <- state$tried$shift + 1
  
  pos <- sample(seq_len(state$K), 1)
  old_center <- state$centers[pos]
  
  nbrs <- which(as.numeric(data$W[old_center, ]) > 0)
  nbrs <- setdiff(nbrs, state$centers)
  
  if (!length(nbrs)) return(state)
  
  new_center <- sample(nbrs, 1)
  
  state_prop <- state
  state_prop$centers[pos] <- new_center
  state_prop <- refresh_partition(data, state_prop)
  
  if (!all_clusters_connected(data, state_prop)) return(state)
  
  state_prop <- recompute_ll_cache(data, state_prop)
  
  old_lp <- logpost(data, state, hyper, temperature)
  new_lp <- logpost(data, state_prop, hyper, temperature)
  
  logr <- new_lp - old_lp
  
  if (is.finite(logr) && log(runif(1)) < logr) {
    state_prop$accept$shift <- state_prop$accept$shift + 1
    return(state_prop)
  }
  
  state
}

update_cluster_move <- function(data, state, hyper, temperature = 1) {
  u <- runif(1)
  
  if (u < state$rB) {
    state <- propose_birth(data, state, hyper, temperature)
  } else if (u < state$rB + state$rD) {
    state <- propose_death(data, state, hyper, temperature)
  } else {
    state <- propose_shift(data, state, hyper, temperature)
  }
  
  state
}

############################################################
# 7. Figure 5 progress diagnostics
############################################################

current_beta_by_location <- function(state, m) {
  state$beta[state$k_of_i[seq_len(m)]]
}

fig5_progress_summary <- function(beta_loc_mat, beta_true_i) {
  if (is.null(beta_loc_mat)) return(NULL)
  
  med <- apply(beta_loc_mat, 2, median)
  lo <- apply(beta_loc_mat, 2, quantile, probs = 0.025)
  hi <- apply(beta_loc_mat, 2, quantile, probs = 0.975)
  
  tibble(
    district = seq_along(beta_true_i),
    beta_true = beta_true_i,
    beta_med = med,
    beta_lo = lo,
    beta_hi = hi,
    covered = beta_true >= beta_lo & beta_true <= beta_hi,
    abs_error = abs(beta_med - beta_true)
  )
}

fig5_metrics_row <- function(iter, beta_loc_mat, beta_true_i) {
  s <- fig5_progress_summary(beta_loc_mat, beta_true_i)
  
  tibble(
    iter = iter,
    n_saved = nrow(beta_loc_mat),
    bias = mean(s$beta_med - s$beta_true),
    mae = mean(abs(s$beta_med - s$beta_true)),
    rmse = sqrt(mean((s$beta_med - s$beta_true)^2)),
    coverage = mean(s$covered),
    avg_width = mean(s$beta_hi - s$beta_lo)
  )
}

plot_fig5_progress <- function(summary_tbl, coords, scenario, iter = NULL) {
  df <- summary_tbl %>%
    mutate(
      x = coords$x[district],
      y = coords$y[district],
      district = factor(district)
    )
  
  ggplot(df, aes(x = district, y = beta_med)) +
    geom_hline(yintercept = 0, linetype = 2, linewidth = 0.3) +
    geom_errorbar(aes(ymin = beta_lo, ymax = beta_hi), width = 0.15) +
    geom_point(size = 2) +
    geom_point(aes(y = beta_true), color = "red", size = 2) +
    labs(
      title = sprintf(
        "Figure 5 progress: scenario %d%s",
        scenario,
        ifelse(is.null(iter), "", sprintf(", iteration %d", iter))
      ),
      subtitle = "Black intervals: running 95% CrI; black points: running posterior medians; red points: truth",
      x = "District",
      y = expression(beta[i])
    ) +
    theme_minimal(base_size = 12)
}

save_fig5_progress <- function(beta_loc_mat, data, scenario, iter, outdir) {
  s <- fig5_progress_summary(beta_loc_mat, data$beta_true_i)
  
  readr::write_csv(
    s,
    file.path(outdir, sprintf("fig5_progress_scen%d_iter%06d.csv", scenario, iter))
  )
  
  p <- plot_fig5_progress(s, data$coords, scenario, iter)
  
  ggsave(
    file.path(outdir, sprintf("fig5_progress_scen%d_iter%06d.png", scenario, iter)),
    p,
    width = 9,
    height = 4.5,
    dpi = 200
  )
  
  invisible(s)
}

############################################################
# System / MCMC diagnostics helpers
############################################################

get_system_info <- function() {
  tibble(
    cpu_cores_logical = parallel::detectCores(logical = TRUE),
    cpu_cores_physical = parallel::detectCores(logical = FALSE),
    ram_gb = round(as.numeric(ps::ps_system_memory()$total) / 1024^3, 2),
    platform = paste(R.version$platform, R.version$version.string)
  )
}

effective_sample_size_simple <- function(x) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  
  n <- length(x)
  if (n < 10 || sd(x) == 0) return(NA_real_)
  
  acf_vals <- as.numeric(stats::acf(x, plot = FALSE, lag.max = min(1000, n - 1))$acf)[-1]
  
  # Initial positive sequence
  pos <- which(acf_vals < 0)
  if (length(pos) > 0) {
    acf_vals <- acf_vals[seq_len(pos[1] - 1)]
  }
  
  tau <- 1 + 2 * sum(acf_vals, na.rm = TRUE)
  n / max(tau, 1)
}

summarize_mcmc_diagnostics <- function(samples) {
  
  diag_tbl <- tibble::tibble(
    parameter = c(
      "K",
      "loglik",
      "lambda",
      "gamma",
      "tau2",
      paste0("alpha", seq_len(ncol(samples$alpha)))
    ),
    mean = c(
      mean(samples$K),
      mean(samples$loglik),
      mean(samples$lambda),
      mean(samples$gamma),
      mean(samples$tau2),
      colMeans(samples$alpha)
    ),
    sd = c(
      sd(samples$K),
      sd(samples$loglik),
      sd(samples$lambda),
      sd(samples$gamma),
      sd(samples$tau2),
      apply(samples$alpha, 2, sd)
    ),
    ess = c(
      effective_sample_size_simple(samples$K),
      effective_sample_size_simple(samples$loglik),
      effective_sample_size_simple(samples$lambda),
      effective_sample_size_simple(samples$gamma),
      effective_sample_size_simple(samples$tau2),
      apply(samples$alpha, 2, effective_sample_size_simple)
    )
  )
  
  diag_tbl
}

make_trace_data <- function(samples) {
  
  n_keep <- length(samples$K)
  
  alpha_df <- as.data.frame(samples$alpha)
  names(alpha_df) <- paste0("alpha", seq_len(ncol(samples$alpha)))
  
  beta_loc_df <- as.data.frame(samples$beta_loc)
  names(beta_loc_df) <- paste0("beta_loc", seq_len(ncol(samples$beta_loc)))
  
  v_df <- NULL
  if (!is.null(samples$v)) {
    v_df <- as.data.frame(samples$v)
    names(v_df) <- paste0("v", seq_len(ncol(samples$v)))
  }
  
  trace_df <- tibble::tibble(
    iter_saved = seq_len(n_keep),
    K = samples$K,
    loglik = samples$loglik,
    lambda = samples$lambda,
    gamma = samples$gamma,
    tau2 = samples$tau2
  ) |>
    dplyr::bind_cols(alpha_df)
  
  if (!is.null(v_df)) {
    trace_df <- dplyr::bind_cols(trace_df, v_df)
  }
  
  trace_df <- dplyr::bind_cols(trace_df, beta_loc_df)
  
  trace_df
}

save_acceptance_diagnostics <- function(samples, outdir) {
  
  acc   <- attr(samples, "accept")
  tried <- attr(samples, "tried")
  
  if (is.null(acc) || !is.list(acc)) {
    warning("Acceptance object is missing or not a list. Skipping acceptance diagnostics.")
    return(tibble::tibble())
  }
  
  if (is.null(tried) || !is.list(tried)) {
    warning("Tried object is missing or not a list. Skipping acceptance diagnostics.")
    return(tibble::tibble())
  }
  
  safe_get <- function(x, name) {
    if (!is.list(x)) return(NA_real_)
    if (is.null(x[[name]])) return(NA_real_)
    x[[name]]
  }
  
  safe_rate <- function(a, t) {
    ifelse(is.finite(t) & t > 0, a / t, NA_real_)
  }
  
  move_names <- c(
    "birth", "death", "shift",
    "alpha", "v", "gamma", "tau_beta"
  )
  
  acc_tbl <- tibble::tibble(
    move = move_names,
    accepted = purrr::map_dbl(move_names, ~ as.numeric(safe_get(acc, .x))[1]),
    tried = purrr::map_dbl(move_names, ~ as.numeric(safe_get(tried, .x))[1])
  ) |>
    dplyr::mutate(rate = safe_rate(accepted, tried))
  
  beta_acc <- safe_get(acc, "beta")
  beta_try <- safe_get(tried, "beta")
  
  beta_tbl <- tibble::tibble()
  
  if (length(beta_acc) > 0 && length(beta_try) > 0) {
    L <- min(length(beta_acc), length(beta_try))
    
    beta_tbl <- tibble::tibble(
      move = paste0("beta", seq_len(L)),
      accepted = as.numeric(beta_acc[seq_len(L)]),
      tried = as.numeric(beta_try[seq_len(L)])
    ) |>
      dplyr::mutate(rate = safe_rate(accepted, tried))
  }
  
  out <- dplyr::bind_rows(acc_tbl, beta_tbl)
  
  readr::write_csv(
    out,
    file.path(outdir, "mcmc_acceptance_rates.csv")
  )
  
  out
}

save_trace_plots <- function(trace_df, outdir) {
  
  if (is.null(trace_df) || nrow(trace_df) == 0L) {
    warning("trace_df is empty. Trace plots were not created.")
    return(invisible(NULL))
  }
  
  ############################################################
  # Global-parameter traces
  ############################################################
  
  global_candidates <- c(
    "K", "loglik", "lambda", "gamma", "tau2"
  )
  
  global_cols <- intersect(
    c(
      global_candidates,
      grep("^alpha[0-9]+$", names(trace_df), value = TRUE)
    ),
    names(trace_df)
  )
  
  trace_long <- trace_df |>
    dplyr::select(
      iter_saved,
      dplyr::all_of(global_cols)
    ) |>
    tidyr::pivot_longer(
      cols = -iter_saved,
      names_to = "parameter",
      values_to = "value"
    )
  
  p1 <- ggplot(
    trace_long,
    aes(x = iter_saved, y = value)
  ) +
    geom_line(linewidth = 0.25) +
    facet_wrap(
      ~ parameter,
      scales = "free_y",
      ncol = 2
    ) +
    labs(
      title = "MCMC trace plots",
      x = "Saved iteration",
      y = "Value"
    ) +
    theme_bw(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold"),
      strip.background = element_rect(
        fill = "grey85",
        color = "black"
      ),
      strip.text = element_text(face = "bold"),
      panel.grid.minor = element_blank()
    )
  
  ggsave(
    file.path(outdir, "trace_global_parameters.png"),
    p1,
    width = 9,
    height = 7,
    dpi = 300
  )
  
  ggsave(
    file.path(outdir, "trace_global_parameters.pdf"),
    p1,
    width = 9,
    height = 7
  )
  
  ############################################################
  # Location-specific beta traces
  ############################################################
  
  beta_cols <- grep(
    "^beta_loc[0-9]+$",
    names(trace_df),
    value = TRUE
  )
  
  n_locations <- length(beta_cols)
  
  if (n_locations == 0L) {
    warning("No location-specific beta columns were found.")
    return(invisible(list(global = p1, beta_location = NULL)))
  }
  
  beta_loc_long <- trace_df |>
    dplyr::select(
      iter_saved,
      dplyr::all_of(beta_cols)
    ) |>
    tidyr::pivot_longer(
      cols = -iter_saved,
      names_to = "location",
      values_to = "value"
    ) |>
    dplyr::mutate(
      location_num = as.integer(
        sub("^beta_loc", "", location)
      ),
      location = factor(
        location_num,
        levels = seq_len(n_locations)
      )
    )
  
  ncol_beta <- if (n_locations <= 16L) {
    4L
  } else if (n_locations <= 36L) {
    6L
  } else {
    8L
  }
  
  nrow_beta <- ceiling(n_locations / ncol_beta)
  
  p2 <- ggplot(
    beta_loc_long,
    aes(x = iter_saved, y = value)
  ) +
    geom_line(linewidth = 0.20) +
    facet_wrap(
      ~ location,
      scales = "free_y",
      ncol = ncol_beta
    ) +
    labs(
      title = expression(
        "Trace plots for location-specific " * beta[i]
      ),
      subtitle = paste0(
        "Number of spatial locations = ",
        n_locations
      ),
      x = "Saved iteration",
      y = expression(beta[i])
    ) +
    theme_bw(base_size = 9) +
    theme(
      plot.title = element_text(face = "bold"),
      strip.background = element_rect(
        fill = "grey85",
        color = "black"
      ),
      strip.text = element_text(
        face = "bold",
        size = 8
      ),
      panel.grid.minor = element_blank()
    )
  
  plot_height <- max(8, 1.75 * nrow_beta)
  
  ggsave(
    file.path(outdir, "trace_beta_by_location.png"),
    p2,
    width = 12,
    height = plot_height,
    dpi = 300,
    limitsize = FALSE
  )
  
  ggsave(
    file.path(outdir, "trace_beta_by_location.pdf"),
    p2,
    width = 12,
    height = plot_height,
    limitsize = FALSE
  )
  
  invisible(
    list(
      global = p1,
      beta_location = p2
    )
  )
}

save_k_posterior_plot <- function(samples, outdir) {
  
  k_df <- tibble::tibble(K = samples$K) |>
    dplyr::count(K) |>
    dplyr::mutate(prop = n / sum(n))
  
  p <- ggplot(k_df, aes(x = factor(K), y = prop)) +
    geom_col(width = 0.65) +
    labs(
      title = expression("Posterior distribution of " * K),
      x = expression(K),
      y = "Posterior probability"
    ) +
    theme_bw(base_size = 12)
  
  ggsave(
    file.path(outdir, "posterior_K_distribution.png"),
    p,
    width = 5,
    height = 4,
    dpi = 300
  )
  
  ggsave(
    file.path(outdir, "posterior_K_distribution.pdf"),
    p,
    width = 5,
    height = 4
  )
  
  readr::write_csv(k_df, file.path(outdir, "posterior_K_distribution.csv"))
  
  invisible(p)
}

save_autocorrelation_plots <- function(trace_df, outdir) {
  
  params <- c("K", "loglik", "lambda", "gamma", "tau2")
  acf_df <- purrr::map_dfr(params, function(par) {
    
    acf_obj <- stats::acf(
      trace_df[[par]],
      plot = FALSE,
      lag.max = min(100, nrow(trace_df) - 1)
    )
    
    tibble::tibble(
      parameter = par,
      lag = seq_along(as.numeric(acf_obj$acf)) - 1,
      acf = as.numeric(acf_obj$acf)
    )
    
  })
  
  p <- ggplot(acf_df, aes(x = lag, y = acf)) +
    geom_hline(yintercept = 0, linewidth = 0.3) +
    geom_col(width = 0.8) +
    facet_wrap(~ parameter, scales = "free_y", ncol = 2) +
    labs(
      title = "Autocorrelation diagnostics",
      x = "Lag",
      y = "ACF"
    ) +
    theme_bw(base_size = 11)
  
  ggsave(
    file.path(outdir, "acf_global_parameters.png"),
    p,
    width = 8,
    height = 6,
    dpi = 300
  )
  
  ggsave(
    file.path(outdir, "acf_global_parameters.pdf"),
    p,
    width = 8,
    height = 6
  )
  
  readr::write_csv(acf_df, file.path(outdir, "acf_global_parameters.csv"))
  
  invisible(p)
}

save_all_mcmc_diagnostics <- function(
    samples,
    outdir,
    save_plots = TRUE
){
  
  out <- list(
    trace = NULL,
    ess = NULL,
    acceptance = NULL
  )
  
  try({
    trace_df <- make_trace_data(samples)
    
    readr::write_csv(
      trace_df,
      file.path(outdir, "mcmc_trace_samples.csv")
    )
    
    out$trace <- trace_df
  }, silent = FALSE)
  
  try({
    diag_tbl <- summarize_mcmc_diagnostics(samples)
    
    readr::write_csv(
      diag_tbl,
      file.path(outdir, "mcmc_ess_summary.csv")
    )
    
    out$ess <- diag_tbl
  }, silent = FALSE)
  
  try({
    out$acceptance <- save_acceptance_diagnostics(samples, outdir)
  }, silent = FALSE)
  
  if (save_plots) {
    
    try({
      save_trace_plots(out$trace, outdir)
    }, silent = FALSE)
    
    try({
      save_k_posterior_plot(samples, outdir)
    }, silent = FALSE)
    
    try({
      save_autocorrelation_plots(out$trace, outdir)
    }, silent = FALSE)
  }
  
  out
}

############################################################
# 8. MCMC sampler
############################################################

run_rjmcmc <- function(
    data,
    n_iter = 5000,
    burn = 2500,
    thin = 5,
    K_init = 3,
    centers_init = c(3, 10, 14),
    seed = 20250826,
    hyper = HYPER_DEFAULT,
    monitor_fig5 = TRUE,
    fig5_every = 50,
    outdir = "results/progress",
    scenario = 3,
    verbose = TRUE,
    save_plots = TRUE
){
  set_seed(seed)
  
  if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)
  
  # Simulation truth is available only for simulated datasets.
  has_beta_truth <- (
    !is.null(data$beta_true_i) &&
      length(data$beta_true_i) == data$m &&
      all(is.finite(data$beta_true_i))
  )
  
  if (monitor_fig5 && !has_beta_truth) {
    warning(
      "monitor_fig5=TRUE, but data$beta_true_i is unavailable. ",
      "Simulation performance monitoring will be disabled."
    )
    monitor_fig5 <- FALSE
  }
  
  state <- init_state(
    data,
    K = K_init,
    centers_idx = centers_init,
    seed = seed + 1
  )
  
  n_keep <- floor((n_iter - burn) / thin)
  
  samples <- list(
    K = integer(n_keep),
    centers = vector("list", n_keep),
    k_of_i = vector("list", n_keep),
    beta = vector("list", n_keep),
    alpha = matrix(NA_real_, n_keep, data$p),
    v = matrix(NA_real_, n_keep, data$m),
    lambda = numeric(n_keep),
    gamma = numeric(n_keep),
    tau2 = numeric(n_keep),
    loglik = numeric(n_keep),
    beta_loc = matrix(NA_real_, n_keep, data$m)
  )
  
  fig5_metrics <- list()
  beta_loc_running <- NULL
  
  keep_idx <- 0
  
  for (iter in seq_len(n_iter)) {
    state <- update_cluster_move(data, state, hyper)
    state <- update_beta(data, state, hyper)
    state <- update_alpha(data, state, hyper)
    state <- update_v(data, state, hyper)
    state <- update_lambda(data, state, hyper)
    state <- update_gamma(data, state, hyper)
    state <- update_tau2(data, state, hyper)
    state <- update_tau_beta(data, state, hyper)
    
    if (iter > burn && ((iter - burn) %% thin == 0)) {
      keep_idx <- keep_idx + 1
      
      beta_loc <- current_beta_by_location(state, data$m)
      
      samples$K[keep_idx] <- state$K
      samples$centers[[keep_idx]] <- state$centers
      samples$k_of_i[[keep_idx]] <- state$k_of_i
      samples$beta[[keep_idx]] <- state$beta
      samples$alpha[keep_idx, ] <- state$alpha
      samples$v[keep_idx, ] <- state$v
      samples$lambda[keep_idx] <- state$lambda
      samples$gamma[keep_idx] <- state$gamma
      samples$tau2[keep_idx] <- state$tau2
      samples$loglik[keep_idx] <- state$loglik
      samples$beta_loc[keep_idx, ] <- beta_loc
      
      beta_loc_running <- samples$beta_loc[
        seq_len(keep_idx),
        ,
        drop = FALSE
      ]
      
      # Figure 5 performance metrics require known simulation truth.
      if (has_beta_truth) {
        
        fig5_metrics[[length(fig5_metrics) + 1]] <-
          fig5_metrics_row(
            iter = iter,
            beta_loc_mat = beta_loc_running,
            beta_true_i = data$beta_true_i
          )
        
        if (
          monitor_fig5 &&
          save_plots &&
          keep_idx >= 2 &&
          iter %% fig5_every == 0
        ) {
          save_fig5_progress(
            beta_loc_mat = beta_loc_running,
            data = data,
            scenario = scenario,
            iter = iter,
            outdir = outdir
          )
        }
      }
    }
    
    if (verbose && iter %% max(1, floor(n_iter / 10)) == 0) {
      msg <- sprintf(
        "iter %d/%d | K=%d | loglik=%.2f | lambda=%.3f | gamma=%.3f | tau2=%.3f",
        iter,
        n_iter,
        state$K,
        state$loglik,
        state$lambda,
        state$gamma,
        state$tau2
      )
      message(msg)
    }
  }
  
  samples <- lapply(samples, function(x) {
    if (is.matrix(x)) x[seq_len(keep_idx), , drop = FALSE]
    else if (is.vector(x) && !is.list(x)) x[seq_len(keep_idx)]
    else if (is.list(x)) x[seq_len(keep_idx)]
    else x
  })
  
  ############################################################
  # Simulation-performance or real-data beta summaries
  ############################################################
  
  if (has_beta_truth) {
    
    metrics_tbl <- dplyr::bind_rows(fig5_metrics)
    
    readr::write_csv(
      metrics_tbl,
      file.path(
        outdir,
        sprintf("fig5_metrics_scen%d_seed%d.csv", scenario, seed)
      )
    )
    
    final_summary <- fig5_progress_summary(
      beta_loc_mat = samples$beta_loc,
      beta_true_i = data$beta_true_i
    )
    
    readr::write_csv(
      final_summary,
      file.path(
        outdir,
        sprintf("fig5_final_summary_scen%d_seed%d.csv", scenario, seed)
      )
    )
    
    if (save_plots) {
      
      p_final <- plot_fig5_progress(
        summary_tbl = final_summary,
        coords = data$coords,
        scenario = scenario,
        iter = n_iter
      )
      
      ggsave(
        file.path(
          outdir,
          sprintf("fig5_final_scen%d_seed%d.png", scenario, seed)
        ),
        p_final,
        width = 9,
        height = 4.5,
        dpi = 300
      )
    }
    
  } else {
    
    # Real-data location-specific posterior summaries.
    metrics_tbl <- tibble::tibble()
    
    final_summary <- tibble::tibble(
      location = seq_len(data$m),
      beta_mean = colMeans(samples$beta_loc, na.rm = TRUE),
      beta_med = apply(
        samples$beta_loc,
        2,
        stats::median,
        na.rm = TRUE
      ),
      beta_sd = apply(
        samples$beta_loc,
        2,
        stats::sd,
        na.rm = TRUE
      ),
      beta_lo = apply(
        samples$beta_loc,
        2,
        stats::quantile,
        probs = 0.025,
        na.rm = TRUE
      ),
      beta_hi = apply(
        samples$beta_loc,
        2,
        stats::quantile,
        probs = 0.975,
        na.rm = TRUE
      )
    )
    
    readr::write_csv(
      final_summary,
      file.path(
        outdir,
        sprintf("beta_location_summary_seed%d.csv", seed)
      )
    )
  }
  
  attr(samples, "accept") <- state$accept
  attr(samples, "tried") <- state$tried
  attr(samples, "fig5_metrics") <- metrics_tbl
  attr(samples, "fig5_final_summary") <- final_summary
  attr(samples, "beta_location_summary") <- final_summary
  
  ############################################################
  # Save MCMC diagnostics
  ############################################################
  
  mcmc_diagnostics <- save_all_mcmc_diagnostics(
    samples = samples,
    outdir = outdir,
    save_plots = save_plots
  )
  
  attr(samples, "mcmc_diagnostics") <- mcmc_diagnostics
  
  samples
}


############################################################
# 8B. Parallel-tempering RJMCMC sampler
############################################################

run_parallel_tempering_rjmcmc <- function(
    data,
    temperatures = c(1, 1.5, 2, 3, 4, 5, 7, 10, 15, 20),
    swap_every = 15L,
    n_iter = 5000,
    burn = 2500,
    thin = 5,
    K_init = 3,
    centers_init = c(3, 10, 14),
    alpha_rw_var = 0.05,
    v_rw_var = 0.05,
    seed = 20250826,
    hyper = HYPER_DEFAULT,
    monitor_fig5 = TRUE,
    fig5_every = 50,
    outdir = "results/progress",
    scenario = 3,
    verbose = TRUE,
    save_plots = TRUE
) {
  set_seed(seed)
  temperatures <- as.numeric(temperatures)
  if (!length(temperatures) || temperatures[1] != 1 || any(!is.finite(temperatures)) ||
      any(temperatures < 1) || is.unsorted(temperatures, strictly = TRUE)) {
    stop("temperatures must be a strictly increasing numeric vector beginning with 1.")
  }
  swap_every <- as.integer(swap_every)
  if (swap_every < 1L) stop("swap_every must be at least 1.")
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

  has_beta_truth <- !is.null(data$beta_true_i) && length(data$beta_true_i) == data$m &&
    all(is.finite(data$beta_true_i))
  if (monitor_fig5 && !has_beta_truth) monitor_fig5 <- FALSE

  n_temp <- length(temperatures)
  states <- lapply(seq_len(n_temp), function(j) {
    init_state(data, K = K_init, centers_idx = centers_init, alpha_rw_var = alpha_rw_var, v_rw_var = v_rw_var, seed = seed + 1000L * j)
  })

  swap_tried <- integer(max(0L, n_temp - 1L))
  swap_accept <- integer(max(0L, n_temp - 1L))
  n_keep <- floor((n_iter - burn) / thin)
  samples <- list(
    K = integer(n_keep), centers = vector("list", n_keep),
    k_of_i = vector("list", n_keep), beta = vector("list", n_keep),
    alpha = matrix(NA_real_, n_keep, data$p),
    v = matrix(NA_real_, n_keep, data$m), lambda = numeric(n_keep),
    gamma = numeric(n_keep), tau2 = numeric(n_keep), loglik = numeric(n_keep),
    beta_loc = matrix(NA_real_, n_keep, data$m)
  )
  fig5_metrics <- list(); keep_idx <- 0L

  for (iter in seq_len(n_iter)) {
    for (j in seq_len(n_temp)) {
      Tj <- temperatures[j]
      st <- states[[j]]
      st <- update_cluster_move(data, st, hyper, Tj)
      st <- update_beta(data, st, hyper, Tj)
      st <- update_alpha(data, st, hyper, Tj)
      st <- update_v(data, st, hyper, Tj)
      st <- update_lambda(data, st, hyper, Tj)
      st <- update_gamma(data, st, hyper, Tj)
      st <- update_tau2(data, st, hyper, Tj)
      st <- update_tau_beta(data, st, hyper, Tj)
      states[[j]] <- st
    }

    if (n_temp > 1L && iter %% swap_every == 0L) {
      parity <- if ((iter / swap_every) %% 2L == 1L) 1L else 2L
      pairs <- if (parity <= n_temp - 1L) seq.int(parity, n_temp - 1L, by = 2L) else integer()
      for (j in pairs) {
        swap_tried[j] <- swap_tried[j] + 1L
        lp_j <- loglik_all(data, states[[j]]) + logprior_all(data, states[[j]], hyper)
        lp_k <- loglik_all(data, states[[j + 1L]]) + logprior_all(data, states[[j + 1L]], hyper)
        loga <- (1 / temperatures[j] - 1 / temperatures[j + 1L]) * (lp_k - lp_j)
        if (is.finite(loga) && log(runif(1)) < loga) {
          tmp <- states[[j]]; states[[j]] <- states[[j + 1L]]; states[[j + 1L]] <- tmp
          swap_accept[j] <- swap_accept[j] + 1L
        }
      }
    }

    cold <- states[[1L]]
    if (iter > burn && ((iter - burn) %% thin == 0L)) {
      keep_idx <- keep_idx + 1L
      beta_loc <- current_beta_by_location(cold, data$m)
      samples$K[keep_idx] <- cold$K; samples$centers[[keep_idx]] <- cold$centers
      samples$k_of_i[[keep_idx]] <- cold$k_of_i; samples$beta[[keep_idx]] <- cold$beta
      samples$alpha[keep_idx, ] <- cold$alpha; samples$v[keep_idx, ] <- cold$v
      samples$lambda[keep_idx] <- cold$lambda; samples$gamma[keep_idx] <- cold$gamma
      samples$tau2[keep_idx] <- cold$tau2; samples$loglik[keep_idx] <- cold$loglik
      samples$beta_loc[keep_idx, ] <- beta_loc
      if (has_beta_truth) {
        fig5_metrics[[length(fig5_metrics) + 1L]] <- fig5_metrics_row(
          iter, samples$beta_loc[seq_len(keep_idx), , drop = FALSE], data$beta_true_i)
      }
    }
    if (verbose && iter %% max(1L, floor(n_iter / 10L)) == 0L) {
      message(sprintf("iter %d/%d | cold K=%d | cold loglik=%.2f | swaps=%d/%d",
        iter, n_iter, cold$K, cold$loglik, sum(swap_accept), sum(swap_tried)))
    }
  }

  samples <- lapply(samples, function(x) {
    if (is.matrix(x)) x[seq_len(keep_idx), , drop = FALSE]
    else if (is.vector(x) && !is.list(x)) x[seq_len(keep_idx)]
    else if (is.list(x)) x[seq_len(keep_idx)] else x
  })

  metrics_tbl <- if (length(fig5_metrics)) dplyr::bind_rows(fig5_metrics) else tibble::tibble()
  final_summary <- if (has_beta_truth) {
    fig5_progress_summary(samples$beta_loc, data$beta_true_i)
  } else {
    tibble::tibble(
      location = seq_len(data$m), beta_mean = colMeans(samples$beta_loc, na.rm = TRUE),
      beta_med = apply(samples$beta_loc, 2, stats::median, na.rm = TRUE),
      beta_sd = apply(samples$beta_loc, 2, stats::sd, na.rm = TRUE),
      beta_lo = apply(samples$beta_loc, 2, stats::quantile, probs = 0.025, na.rm = TRUE),
      beta_hi = apply(samples$beta_loc, 2, stats::quantile, probs = 0.975, na.rm = TRUE)
    )
  }
  swap_tbl <- tibble::tibble(
    lower_temperature = temperatures[-n_temp], upper_temperature = temperatures[-1L],
    accepted = swap_accept, tried = swap_tried,
    rate = ifelse(swap_tried > 0L, swap_accept / swap_tried, NA_real_)
  )
  readr::write_csv(swap_tbl, file.path(outdir, "parallel_tempering_swap_acceptance.csv"))
  readr::write_csv(tibble::tibble(temperature = temperatures), file.path(outdir, "temperature_ladder.csv"))
  readr::write_csv(final_summary, file.path(outdir, "cold_chain_beta_location_summary.csv"))
  if (nrow(metrics_tbl)) readr::write_csv(metrics_tbl, file.path(outdir, "cold_chain_fig5_metrics.csv"))

  attr(samples, "accept") <- states[[1L]]$accept
  attr(samples, "tried") <- states[[1L]]$tried
  attr(samples, "fig5_metrics") <- metrics_tbl
  attr(samples, "fig5_final_summary") <- final_summary
  attr(samples, "beta_location_summary") <- final_summary
  attr(samples, "temperatures") <- temperatures
  attr(samples, "swap_acceptance") <- swap_tbl
  attr(samples, "mcmc_diagnostics") <- save_all_mcmc_diagnostics(samples, outdir, save_plots)
  samples
}

############################################################
# 9. Posterior clustering summaries
############################################################

similarity_matrix <- function(samples, m) {
  R <- length(samples$k_of_i)
  S <- matrix(0, m, m)
  
  for (r in seq_len(R)) {
    z <- samples$k_of_i[[r]]
    S <- S + outer(z, z, FUN = "==")
  }
  
  S / R
}

spectral_partition <- function(S, Khat) {
  if (Khat <= 1) return(rep(1, nrow(S)))
  
  eig <- eigen(S, symmetric = TRUE)
  U <- eig$vectors[, seq_len(Khat), drop = FALSE]
  
  U <- U / sqrt(rowSums(U^2) + 1e-12)
  
  km <- kmeans(U, centers = Khat, nstart = 50)
  km$cluster
}

cluster_accuracy <- function(z_hat, z_true) {
  tab <- table(z_hat, z_true)
  
  if (nrow(tab) != ncol(tab)) {
    K <- max(nrow(tab), ncol(tab))
    full <- matrix(0, K, K)
    full[seq_len(nrow(tab)), seq_len(ncol(tab))] <- tab
    tab <- full
  }
  
  assignment <- clue::solve_LSAP(max(tab) - tab)
  matched <- sum(tab[cbind(seq_len(nrow(tab)), assignment)])
  matched / length(z_true)
}

posterior_decision <- function(out) {
  smp <- out$samples
  data <- out$data
  
  Khat <- as.integer(names(sort(table(smp$K), decreasing = TRUE))[1])
  S <- similarity_matrix(smp, data$m)
  z_hat <- spectral_partition(S, Khat)
  
  list(
    Khat = Khat,
    S = S,
    z_hat = z_hat,
    accuracy = cluster_accuracy(z_hat, data$k_of_i_true)
  )
}


############################################################
# 10. Independent multi-chain RJMCMC
############################################################

make_valid_initial_centers <- function(
    data,
    K_init,
    reference_centers = NULL,
    chain_id = 1L,
    max_attempts = 500L
) {
  if (
    chain_id == 1L &&
    !is.null(reference_centers) &&
    length(reference_centers) == K_init
  ) {
    return(as.integer(reference_centers))
  }
  
  for (attempt in seq_len(max_attempts)) {
    centers_try <- sort(sample(seq_len(data$m), K_init, replace = FALSE))
    G_try <- assign_clusters(data$m, data$D_all, centers_try)
    state_try <- list(K = K_init, centers = centers_try, G = G_try)
    if (all_clusters_connected(data, state_try)) return(centers_try)
  }
  
  warning(
    "Unable to generate a valid alternative initial center configuration for chain ",
    chain_id, ". Using the supplied centers."
  )
  as.integer(reference_centers)
}

chain_to_fixed_matrix <- function(fit) {
  required <- c("K", "loglik", "lambda", "gamma", "tau2", "alpha", "beta_loc")
  missing <- setdiff(required, names(fit))
  if (length(missing)) stop("Chain fit is missing: ", paste(missing, collapse = ", "))
  
  alpha_mat <- as.matrix(fit$alpha)
  colnames(alpha_mat) <- paste0("alpha", seq_len(ncol(alpha_mat)))
  beta_loc_mat <- as.matrix(fit$beta_loc)
  colnames(beta_loc_mat) <- paste0("beta_loc", seq_len(ncol(beta_loc_mat)))
  
  pieces <- list(
    K = as.numeric(fit$K),
    loglik = as.numeric(fit$loglik),
    lambda = as.numeric(fit$lambda),
    gamma = as.numeric(fit$gamma),
    tau2 = as.numeric(fit$tau2),
    alpha = alpha_mat
  )
  
  if (!is.null(fit$v)) {
    v_mat <- as.matrix(fit$v)
    colnames(v_mat) <- paste0("v", seq_len(ncol(v_mat)))
    pieces$v <- v_mat
  }
  
  pieces$beta_loc <- beta_loc_mat
  ans <- do.call(cbind, pieces)
  storage.mode(ans) <- "double"
  ans
}

combine_chain_fits <- function(chain_fits) {
  if (!length(chain_fits)) stop("chain_fits is empty.")
  n_saved <- vapply(chain_fits, function(z) length(z$K), integer(1))
  
  ans <- list(
    K = unlist(lapply(chain_fits, `[[`, "K"), use.names = FALSE),
    centers = unlist(lapply(chain_fits, `[[`, "centers"), recursive = FALSE),
    k_of_i = unlist(lapply(chain_fits, `[[`, "k_of_i"), recursive = FALSE),
    beta = unlist(lapply(chain_fits, `[[`, "beta"), recursive = FALSE),
    alpha = do.call(rbind, lapply(chain_fits, `[[`, "alpha")),
    lambda = unlist(lapply(chain_fits, `[[`, "lambda"), use.names = FALSE),
    gamma = unlist(lapply(chain_fits, `[[`, "gamma"), use.names = FALSE),
    tau2 = unlist(lapply(chain_fits, `[[`, "tau2"), use.names = FALSE),
    loglik = unlist(lapply(chain_fits, `[[`, "loglik"), use.names = FALSE),
    beta_loc = do.call(rbind, lapply(chain_fits, `[[`, "beta_loc")),
    chain_id = rep(seq_along(chain_fits), times = n_saved),
    draw_in_chain = unlist(lapply(n_saved, seq_len), use.names = FALSE),
    chains = chain_fits,
    n_chains = length(chain_fits),
    n_saved_by_chain = n_saved
  )
  
  if (all(vapply(chain_fits, function(z) !is.null(z$v), logical(1)))) {
    ans$v <- do.call(rbind, lapply(chain_fits, `[[`, "v"))
  }
  ans
}

make_multichain_draws_array <- function(chain_fits) {
  mats <- lapply(chain_fits, chain_to_fixed_matrix)
  common <- Reduce(intersect, lapply(mats, colnames))
  min_draws <- min(vapply(mats, nrow, integer(1)))
  arr <- array(
    NA_real_,
    dim = c(min_draws, length(mats), length(common)),
    dimnames = list(
      iteration = seq_len(min_draws),
      chain = paste0("chain", seq_along(mats)),
      variable = common
    )
  )
  for (cc in seq_along(mats)) {
    arr[, cc, ] <- mats[[cc]][seq_len(min_draws), common, drop = FALSE]
  }
  posterior::as_draws_array(arr)
}

summarize_multichain_diagnostics <- function(chain_fits) {
  draws <- make_multichain_draws_array(chain_fits)
  posterior::summarise_draws(
    draws,
    mean,
    sd,
    posterior::rhat,
    posterior::ess_bulk,
    posterior::ess_tail
  ) |>
    tibble::as_tibble()
}

make_multichain_trace_data <- function(chain_fits) {
  purrr::map2_dfr(chain_fits, seq_along(chain_fits), function(fit, cc) {
    tibble::as_tibble(chain_to_fixed_matrix(fit)) |>
      dplyr::mutate(saved_iteration = dplyr::row_number(), chain = factor(cc))
  })
}

extract_chain_acceptance <- function(fit, chain_id) {
  acc <- attr(fit, "accept")
  tried <- attr(fit, "tried")
  if (!is.list(acc) || !is.list(tried)) return(tibble::tibble())
  rate <- function(a, t) ifelse(is.finite(t) & t > 0, a / t, NA_real_)
  
  moves <- c("birth", "death", "shift", "alpha", "v", "gamma", "tau_beta")
  out1 <- purrr::map_dfr(moves, function(nm) {
    a <- as.numeric(acc[[nm]])[1]
    t <- as.numeric(tried[[nm]])[1]
    tibble::tibble(chain = chain_id, move = nm, accepted = a, tried = t, rate = rate(a, t))
  })
  
  out2 <- tibble::tibble()
  if (!is.null(acc$beta) && !is.null(tried$beta)) {
    L <- min(length(acc$beta), length(tried$beta))
    out2 <- tibble::tibble(
      chain = chain_id,
      move = paste0("beta", seq_len(L)),
      accepted = as.numeric(acc$beta[seq_len(L)]),
      tried = as.numeric(tried$beta[seq_len(L)])
    ) |>
      dplyr::mutate(rate = rate(accepted, tried))
  }
  dplyr::bind_rows(out1, out2)
}

save_multichain_trace_plots <- function(chain_fits, outdir) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  dat <- make_multichain_trace_data(chain_fits)
  readr::write_csv(dat, file.path(outdir, "multichain_trace_samples.csv"))
  
  globals <- intersect(
    c("K", "loglik", "lambda", "gamma", "tau2", grep("^alpha[0-9]+$", names(dat), value = TRUE)),
    names(dat)
  )
  long <- dat |>
    dplyr::select(saved_iteration, chain, dplyr::all_of(globals)) |>
    tidyr::pivot_longer(-c(saved_iteration, chain), names_to = "parameter", values_to = "value")
  
  p1 <- ggplot(long, aes(saved_iteration, value, color = chain, group = chain)) +
    geom_line(linewidth = 0.25, alpha = 0.8) +
    facet_wrap(~parameter, scales = "free_y", ncol = 2) +
    labs(title = "Independent-chain MCMC trace plots", x = "Saved iteration", y = "Value", color = "Chain") +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(face = "bold"), panel.grid.minor = element_blank(), legend.position = "bottom")
  ggsave(file.path(outdir, "multichain_trace_global.png"), p1, width = 9, height = 7, dpi = 300)
  ggsave(file.path(outdir, "multichain_trace_global.pdf"), p1, width = 9, height = 7)
  
  beta_cols <- grep("^beta_loc[0-9]+$", names(dat), value = TRUE)
  p2 <- NULL
  if (length(beta_cols)) {
    bdat <- dat |>
      dplyr::select(saved_iteration, chain, dplyr::all_of(beta_cols)) |>
      tidyr::pivot_longer(-c(saved_iteration, chain), names_to = "location", values_to = "value") |>
      dplyr::mutate(
        location_num = as.integer(sub("^beta_loc", "", location)),
        location = factor(location_num, levels = seq_len(length(beta_cols)))
      )
    nc <- if (length(beta_cols) <= 16) 4L else if (length(beta_cols) <= 36) 6L else 8L
    nr <- ceiling(length(beta_cols) / nc)
    p2 <- ggplot(bdat, aes(saved_iteration, value, color = chain, group = chain)) +
      geom_line(linewidth = 0.18, alpha = 0.75) +
      facet_wrap(~location, scales = "free_y", ncol = nc) +
      labs(
        title = expression("Independent-chain traces for location-specific " * beta[i]),
        subtitle = paste0("Number of spatial locations = ", length(beta_cols)),
        x = "Saved iteration", y = expression(beta[i]), color = "Chain"
      ) +
      theme_bw(base_size = 9) +
      theme(plot.title = element_text(face = "bold"), strip.text = element_text(size = 8), panel.grid.minor = element_blank(), legend.position = "bottom")
    h <- max(8, 1.75 * nr)
    ggsave(file.path(outdir, "multichain_trace_beta_location.png"), p2, width = 12, height = h, dpi = 300, limitsize = FALSE)
    ggsave(file.path(outdir, "multichain_trace_beta_location.pdf"), p2, width = 12, height = h, limitsize = FALSE)
  }
  invisible(list(global = p1, beta_location = p2))
}

summarize_combined_beta <- function(combined_fit, data, outdir, scenario, seed) {
  has_truth <- !is.null(data$beta_true_i) && length(data$beta_true_i) == data$m
  if (has_truth) {
    ans <- fig5_progress_summary(combined_fit$beta_loc, data$beta_true_i)
    readr::write_csv(ans, file.path(outdir, sprintf("fig5_combined_summary_scen%d_seed%d.csv", scenario, seed)))
  } else {
    ans <- tibble::tibble(
      location = seq_len(data$m),
      beta_mean = colMeans(combined_fit$beta_loc, na.rm = TRUE),
      beta_med = apply(combined_fit$beta_loc, 2, stats::median, na.rm = TRUE),
      beta_sd = apply(combined_fit$beta_loc, 2, stats::sd, na.rm = TRUE),
      beta_lo = apply(combined_fit$beta_loc, 2, stats::quantile, probs = 0.025, na.rm = TRUE),
      beta_hi = apply(combined_fit$beta_loc, 2, stats::quantile, probs = 0.975, na.rm = TRUE)
    )
    readr::write_csv(ans, file.path(outdir, sprintf("beta_location_combined_summary_seed%d.csv", seed)))
  }
  ans
}

run_n_chains <- function(
    data,
    n_chains = 3L,
    parallel_chains = min(n_chains, max(1L, parallel::detectCores() - 1L)),
    temperatures = c(1, 1.5, 2, 3, 4, 5, 7, 10, 15, 20),
    swap_every = 15L,
    n_iter = 5000,
    burn = 2500,
    thin = 5,
    K_init = 3,
    centers_init = c(3, 10, 14),
    alpha_rw_var = 0.05,
    v_rw_var = 0.05,
    base_seed = 2026,
    hyper = HYPER_DEFAULT,
    monitor_fig5 = FALSE,
    fig5_every = 100,
    outdir = "results/multichain",
    scenario = 0,
    verbose = TRUE,
    save_plots = TRUE
) {
  n_chains <- as.integer(n_chains)
  parallel_chains <- max(1L, min(as.integer(parallel_chains), n_chains))
  if (n_chains < 1L) stop("n_chains must be at least 1.")
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  
  seeds <- base_seed + 100000L * seq_len(n_chains)
  centers_list <- lapply(seq_len(n_chains), function(cc) {
    set.seed(seeds[cc])
    make_valid_initial_centers(data, K_init, centers_init, cc)
  })
  
  run_one <- function(cc) {
    cdir <- file.path(outdir, sprintf("chain_%02d", cc))
    dir.create(cdir, recursive = TRUE, showWarnings = FALSE)
    fit <- run_parallel_tempering_rjmcmc(
      data = data,
      temperatures = temperatures,
      swap_every = swap_every,
      n_iter = n_iter,
      burn = burn,
      thin = thin,
      K_init = K_init,
      centers_init = centers_list[[cc]],
      alpha_rw_var = alpha_rw_var,
      v_rw_var = v_rw_var,
      seed = seeds[cc],
      hyper = hyper,
      monitor_fig5 = monitor_fig5,
      fig5_every = fig5_every,
      outdir = cdir,
      scenario = scenario,
      verbose = verbose,
      save_plots = save_plots
    )
    saveRDS(fit, file.path(cdir, "chain_fit.rds"))
    fit
  }
  
  if (parallel_chains > 1L && .Platform$OS.type == "windows") {
    cl <- parallel::makeCluster(parallel_chains)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterEvalQ(cl, {
      library(Matrix); library(igraph); library(ggplot2); library(dplyr)
      library(tidyr); library(purrr); library(tibble); library(readr)
      library(clue); library(posterior); library(ps)
    })
    parallel::clusterExport(cl, varlist = ls(envir = .GlobalEnv), envir = .GlobalEnv)
    fits <- parallel::parLapply(cl, seq_len(n_chains), run_one)
  } else if (parallel_chains > 1L) {
    fits <- parallel::mclapply(seq_len(n_chains), run_one, mc.cores = parallel_chains)
  } else {
    fits <- lapply(seq_len(n_chains), run_one)
  }
  
  combined <- combine_chain_fits(fits)
  diagnostics <- if (n_chains >= 2L) summarize_multichain_diagnostics(fits) else tibble::tibble()
  acceptance <- purrr::map2_dfr(fits, seq_along(fits), extract_chain_acceptance)
  acceptance_summary <- acceptance |>
    dplyr::group_by(move) |>
    dplyr::summarise(mean_rate = mean(rate, na.rm = TRUE), min_rate = min(rate, na.rm = TRUE), max_rate = max(rate, na.rm = TRUE), .groups = "drop")
  
  if (nrow(diagnostics)) readr::write_csv(diagnostics, file.path(outdir, "multichain_rhat_ess_summary.csv"))
  readr::write_csv(acceptance, file.path(outdir, "multichain_acceptance_by_chain.csv"))
  readr::write_csv(acceptance_summary, file.path(outdir, "multichain_acceptance_summary.csv"))
  if (save_plots) {
    save_multichain_trace_plots(
      chain_fits = fits,
      outdir = outdir
    )
  }
  
  final_summary <- summarize_combined_beta(combined, data, outdir, scenario, base_seed)
  attr(combined, "fig5_final_summary") <- final_summary
  attr(combined, "beta_location_summary") <- final_summary
  attr(combined, "fig5_metrics") <- tibble::tibble()
  
  combined$multichain_diagnostics <- diagnostics
  combined$acceptance_by_chain <- acceptance
  combined$acceptance_summary <- acceptance_summary
  combined$chain_seeds <- seeds
  combined$initial_centers_by_chain <- centers_list
  combined$temperatures <- temperatures
  combined$swap_every <- swap_every
  combined$parallel_tempering_swap_acceptance <- lapply(fits, function(z) attr(z, "swap_acceptance"))
  saveRDS(combined, file.path(outdir, "combined_multichain_fit.rds"))
  combined
}

############################################################
# 11. Single replication
############################################################

run_one_replication <- function(
    rep_id = 1,
    scenario = 3,
    base_seed = 20260709,
    n_iter = 5000,
    burn = 2500,
    thin = 5,
    n_chains = 3L,
    parallel_chains = 1L,
    temperatures = c(1, 1.5, 2, 3, 4, 5, 7, 10, 15, 20),
    swap_every = 15L,
    monitor_fig5 = TRUE,
    fig5_every = 50,
    outdir = "results",
    verbose = FALSE,
    return_full = FALSE
) {
  seed <- base_seed + 1000 * scenario + rep_id
  cfg <- get_scenario_config(scenario)
  
  dat <- sim_bscsm_data(
    m = cfg$m,
    nx = cfg$nx,
    ny = cfg$ny,
    n_i = cfg$n_i,
    K_true = cfg$K,
    centers_true = cfg$centers,
    beta_true = cfg$beta,
    alpha_true = cfg$alpha,
    lambda_true = cfg$lambda,
    gamma_true = cfg$gamma,
    tau2_true = cfg$tau2,
    seed = seed,
    standardize_X = TRUE,
    standardize_Z = TRUE,
    enforce_contiguity = TRUE
  )
  
  rep_outdir <- file.path(
    outdir,
    sprintf("scenario_%d", scenario),
    sprintf("rep_%03d", rep_id)
  )
  
  gc()
  mem_before_gb <- sum(gc()[, "used"]) / 1024
  time_start <- Sys.time()
  
  smp <- run_n_chains(
    data = dat,
    n_chains = n_chains,
    parallel_chains = parallel_chains,
    temperatures = temperatures,
    swap_every = swap_every,
    n_iter = n_iter,
    burn = burn,
    thin = thin,
    K_init = cfg$K,
    centers_init = cfg$centers,
    base_seed = seed + 1,
    monitor_fig5 = monitor_fig5,
    fig5_every = fig5_every,
    outdir = rep_outdir,
    scenario = scenario,
    verbose = verbose,
    save_plots = FALSE
  )
  
  time_end <- Sys.time()
  gc()
  mem_after_gb <- sum(gc()[, "used"]) / 1024
  
  runtime_min <- as.numeric(
    difftime(time_end, time_start, units = "mins")
  )
  
  memory_used_gb <- max(mem_before_gb, mem_after_gb)
  system_info <- get_system_info()
  
  out <- list(
    scenario = scenario,
    rep_id = rep_id,
    seed = seed,
    config = cfg,
    data = dat,
    samples = smp
  )
  
  dec <- posterior_decision(out)
  
  final_fig5 <- attr(smp, "fig5_final_summary")
  metrics <- attr(smp, "fig5_metrics")
  
  perf <- tibble(
    scenario = scenario,
    rep_id = rep_id,
    seed = seed,
    K_true = cfg$K,
    Khat = dec$Khat,
    cluster_accuracy = dec$accuracy,
    beta_bias = mean(final_fig5$beta_med - final_fig5$beta_true),
    beta_mae = mean(abs(final_fig5$beta_med - final_fig5$beta_true)),
    beta_rmse = sqrt(mean((final_fig5$beta_med - final_fig5$beta_true)^2)),
    beta_coverage = mean(final_fig5$covered),
    beta_avg_width = mean(final_fig5$beta_hi - final_fig5$beta_lo),
    runtime_min = runtime_min,
    memory_used_gb = memory_used_gb,
    cpu_cores_logical = system_info$cpu_cores_logical,
    cpu_cores_physical = system_info$cpu_cores_physical,
    ram_gb = system_info$ram_gb,
    platform = system_info$platform
  )
  
  if (!dir.exists(rep_outdir)) dir.create(rep_outdir, recursive = TRUE)
  
  saveRDS(out, file.path(rep_outdir, "replication_output.rds"))
  readr::write_csv(perf, file.path(rep_outdir, "replication_performance.csv"))
  readr::write_csv(metrics, file.path(rep_outdir, "fig5_metrics_trace.csv"))
  
  compact_result <- list(
    rep_id = rep_id,
    decision = dec,
    performance = perf,
    fig5_final = final_fig5,
    fig5_metrics = metrics,
    replication_file = file.path(rep_outdir, "replication_output.rds")
  )

  if (isTRUE(return_full)) {
    compact_result$out <- out
  }

  compact_result
}

############################################################
# 12. Parallel Monte Carlo replications
############################################################

run_parallel_replications <- function(
    scenario = 3,
    n_rep = 30,
    n_cores = max(1, parallel::detectCores() - 1),
    base_seed = 20260709,
    n_iter = 5000,
    burn = 2500,
    thin = 5,
    n_chains = 3L,
    parallel_chains = 1L,
    temperatures = c(1, 1.5, 2, 3, 4, 5, 7, 10, 15, 20),
    swap_every = 15L,
    monitor_fig5 = TRUE,
    fig5_every = 50,
    outdir = "results_m16_cached",
    verbose = FALSE
) {
  if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)
  
  rep_ids <- seq_len(n_rep)

  n_cores <- max(1L, min(as.integer(n_cores), length(rep_ids)))
  parallel_chains <- max(1L, min(as.integer(parallel_chains), as.integer(n_chains)))

  # Do not create a PSOCK cluster inside another PSOCK worker.
  # When replications are parallelized, each worker runs its three chains
  # sequentially; every chain still uses the full parallel-tempering ladder.
  effective_parallel_chains <- parallel_chains
  if (n_cores > 1L && parallel_chains > 1L) {
    warning(
      sprintf(
        paste0(
          "Nested parallelism disabled: n_cores=%d and parallel_chains=%d. ",
          "Replications will use %d outer workers and the %d MCMC chains ",
          "will run sequentially within each replication. All chains retain ",
          "the complete parallel-tempering scheme."
        ),
        n_cores, parallel_chains, n_cores, n_chains
      ),
      call. = FALSE
    )
    effective_parallel_chains <- 1L
  }
  
  if (.Platform$OS.type == "windows") {
    cl <- parallel::makeCluster(n_cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    
    parallel::clusterEvalQ(cl, {
      library(Matrix)
      library(igraph)
      library(ggplot2)
      library(dplyr)
      library(tidyr)
      library(purrr)
      library(tibble)
      library(readr)
      library(clue)
      library(posterior)
      library(ps)
    })
    
    parallel::clusterExport(
      cl,
      varlist = ls(envir = .GlobalEnv),
      envir = .GlobalEnv
    )
    
    res <- parallel::parLapply(
      cl,
      rep_ids,
      function(r) {
        run_one_replication(
          rep_id = r,
          scenario = scenario,
          base_seed = base_seed,
          n_iter = n_iter,
          burn = burn,
          thin = thin,
          n_chains = n_chains,
          parallel_chains = effective_parallel_chains,
          temperatures = temperatures,
          swap_every = swap_every,
          monitor_fig5 = monitor_fig5,
          fig5_every = fig5_every,
          outdir = outdir,
          verbose = verbose,
          return_full = FALSE
        )
      }
    )
  } else {
    res <- parallel::mclapply(
      rep_ids,
      function(r) {
        run_one_replication(
          rep_id = r,
          scenario = scenario,
          base_seed = base_seed,
          n_iter = n_iter,
          burn = burn,
          thin = thin,
          n_chains = n_chains,
          parallel_chains = effective_parallel_chains,
          temperatures = temperatures,
          swap_every = swap_every,
          monitor_fig5 = monitor_fig5,
          fig5_every = fig5_every,
          outdir = outdir,
          verbose = verbose,
          return_full = FALSE
        )
      },
      mc.cores = n_cores
    )
  }
  
  ############################################################
  # Collect replication-level performance
  ############################################################
  
  perf_all <- bind_rows(
    lapply(res, `[[`, "performance")
  )
  
  
  ############################################################
  # Computational cost summary
  ############################################################
  
  compute_runtime_summary <- function(perf_all) {
    
    perf_all |>
      group_by(scenario) |>
      summarise(
        
        # runtime
        mean_runtime_min =
          mean(runtime_min, na.rm = TRUE),
        
        median_runtime_min =
          median(runtime_min, na.rm = TRUE),
        
        sd_runtime_min =
          sd(runtime_min, na.rm = TRUE),
        
        min_runtime_min =
          min(runtime_min, na.rm = TRUE),
        
        max_runtime_min =
          max(runtime_min, na.rm = TRUE),
        
        
        # memory
        peak_memory_gb =
          max(memory_used_gb, na.rm = TRUE),
        
        
        # machine information
        cpu_cores_logical =
          first(cpu_cores_logical),
        
        cpu_cores_physical =
          first(cpu_cores_physical),
        
        ram_gb =
          first(ram_gb),
        
        platform =
          first(platform),
        
        .groups = "drop"
      )
  }
  
  
  runtime_summary <-
    compute_runtime_summary(perf_all)
  
  
  readr::write_csv(
    runtime_summary,
    file.path(
      outdir,
      sprintf(
        "runtime_summary_scen%d.csv",
        scenario
      )
    )
  )
  
  
  ############################################################
  # Continue existing Figure 5 summaries
  ############################################################
  
  fig5_all <- bind_rows(lapply(res, function(x) {
    
    x$fig5_final |>
      mutate(
        scenario = scenario,
        rep_id = x$rep_id
      )
    
  }))
  
  fig5_avg <- fig5_all %>%
    group_by(scenario, district) %>%
    summarise(
      beta_true = first(beta_true),
      beta_med = mean(beta_med),
      beta_lo = mean(beta_lo),
      beta_hi = mean(beta_hi),
      coverage_rate = mean(covered),
      mean_abs_error = mean(abs_error),
      .groups = "drop"
    )
  
  readr::write_csv(
    perf_all,
    file.path(outdir, sprintf("performance_all_scen%d.csv", scenario))
  )
  
  readr::write_csv(
    fig5_all,
    file.path(outdir, sprintf("fig5_all_reps_scen%d.csv", scenario))
  )
  
  readr::write_csv(
    fig5_avg,
    file.path(outdir, sprintf("fig5_average_over_reps_scen%d.csv", scenario))
  )
  
  p_avg <- ggplot(fig5_avg, aes(x = factor(district), y = beta_med)) +
    geom_hline(yintercept = 0, linetype = 2, linewidth = 0.3) +
    geom_errorbar(aes(ymin = beta_lo, ymax = beta_hi), width = 0.15) +
    geom_point(size = 2) +
    geom_point(aes(y = beta_true), color = "red", size = 2) +
    labs(
      title = sprintf("Figure 5 average over replications: scenario %d", scenario),
      subtitle = "Black intervals: average 95% CrI limits; black points: average posterior medians; red points: truth",
      x = "District",
      y = expression(beta[i])
    ) +
    theme_minimal(base_size = 12)
  
  ggsave(
    file.path(outdir, sprintf("figure5_average_over_reps_scen%d.png", scenario)),
    p_avg,
    width = 9,
    height = 4.5,
    dpi = 300
  )
  
  ggsave(
    file.path(outdir, sprintf("figure5_average_over_reps_scen%d.pdf", scenario)),
    p_avg,
    width = 9,
    height = 4.5,
    device = get_pdf_device()
  )
  
  list(
    results = res,
    performance_all = perf_all,
    runtime_summary = runtime_summary,
    fig5_all = fig5_all,
    fig5_average = fig5_avg
  )
}

############################################################
# 13. Command-line interface
############################################################

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  
  scenario <- ifelse(length(args) >= 1, as.integer(args[1]), 3L)
  n_rep <- ifelse(length(args) >= 2, as.integer(args[2]), 30L)
  n_iter <- ifelse(length(args) >= 3, as.integer(args[3]), 5000L)
  burn <- ifelse(length(args) >= 4, as.integer(args[4]), 2500L)
  thin <- ifelse(length(args) >= 5, as.integer(args[5]), 5L)
  n_cores <- ifelse(length(args) >= 6, as.integer(args[6]), max(1, parallel::detectCores() - 1))
  fig5_every <- ifelse(length(args) >= 7, as.integer(args[7]), 50L)
  n_chains <- ifelse(length(args) >= 8, as.integer(args[8]), 3L)
  parallel_chains <- ifelse(length(args) >= 9, as.integer(args[9]), 1L)
  swap_every <- ifelse(length(args) >= 10, as.integer(args[10]), 15L)
  temperatures <- c(1, 1.5, 2, 3, 4, 5, 7, 10, 15, 20)
  
  outdir <- sprintf("results_m16_cached_scen%d", scenario)
  
  message("============================================================")
  message("Running BSCSM updated main script")
  message(sprintf("Scenario      : %d", scenario))
  message(sprintf("Replications  : %d", n_rep))
  message(sprintf("Iterations    : %d", n_iter))
  message(sprintf("Burn-in       : %d", burn))
  message(sprintf("Thin          : %d", thin))
  message(sprintf("Cores         : %d", n_cores))
  message(sprintf("Figure5 every : %d iterations", fig5_every))
  message(sprintf("MCMC chains   : %d", n_chains))
  message(sprintf("Parallel chains within replication: %d", parallel_chains))
  message(sprintf("Temperature ladder: %s", paste(temperatures, collapse = ", ")))
  message(sprintf("Swap interval: every %d iterations", swap_every))
  message(sprintf("Output dir    : %s", outdir))
  message("Model         : nu_ij = x_ij beta_k(i) + Z_ij alpha + v_i")
  message("Grid          : 4 x 4, m = 16")
  message("============================================================")
  
  res <- run_parallel_replications(
    scenario = scenario,
    n_rep = n_rep,
    n_cores = n_cores,
    n_iter = n_iter,
    burn = burn,
    thin = thin,
    n_chains = n_chains,
    parallel_chains = parallel_chains,
    temperatures = temperatures,
    swap_every = swap_every,
    fig5_every = fig5_every,
    outdir = outdir,
    verbose = FALSE
  )
  
  saveRDS(
    res,
    file.path(outdir, sprintf("all_results_scen%d.rds", scenario))
  )
  
  message("Done.")
}

if (sys.nframe() == 0) {
  main()
}