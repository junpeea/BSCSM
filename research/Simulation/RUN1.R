
graphics.off()
gc()
source("BSCSM_260701/BSCSM_MAIN_3chains_parallel_tempering_fixed.R")

res2 <- run_parallel_replications(
  scenario = 2,
  n_rep = 30,
  n_cores = 8,
  n_chains = 3,
  parallel_chains = 3,
  n_iter = 15000,
  burn = 5000,
  thin = 5,
  fig5_every = 500
)

res1 <- run_parallel_replications(
  scenario = 1,
  n_rep = 30,
  n_cores = 8,
  n_chains = 3,
  parallel_chains = 3,
  n_iter = 15000,
  burn = 5000,
  thin = 5,
  fig5_every = 500
)

res3 <- run_parallel_replications(
  scenario = 3,
  n_rep = 30,
  n_cores = 8,
  n_chains = 3,
  parallel_chains = 3,
  n_iter = 15000,
  burn = 5000,
  thin = 5,
  fig5_every = 500
)


# res1 <- run_parallel_replications(
#   scenario = 1,
#   n_rep = 30,
#   n_cores = 8,
#   n_iter = 15000,
#   burn = 5000,
#   thin = 5,
#   fig5_every = 100
# )
# 
# res2 <- run_parallel_replications(
#   scenario = 2,
#   n_rep = 30,
#   n_cores = 8,
#   n_iter = 15000,
#   burn = 5000,
#   thin = 5,
#   fig5_every = 100
# )
# 
# res3 <- run_parallel_replications(
#   scenario = 3,
#   n_rep = 30,
#   n_cores = 8,
#   n_iter = 15000,
#   burn = 5000,
#   thin = 5,
#   fig5_every = 100
# )


