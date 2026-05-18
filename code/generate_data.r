library(dplyr)
library(tidyverse)

set.seed(20260309)

#--------------------------------------------------------------------------------
# Setup
#--------------------------------------------------------------------------------

source("code/aux_fun.r")

ps <- c(3, 10, 50, 100)
n_rep <- 500

beta <- lapply(ps, runif)
sigma <- 1
save(beta, sigma, file = "data/true_params.RData")

dkl_beta <- function(c, b, s = sigma) {
  (c-1)^2 * sum(b^2) / (2 * s^2)
}
dkl_sigma <- function(c) {
  -log(c) + c^2/2 - 1/2
}

#--------------------------------------------------------------------------------
# Discrepancy
#--------------------------------------------------------------------------------

eps_cong <- c(1, 0.5, 0)
eps_sm_cong <- c(1.5,1,0.5)
eps_incong <- c(2, 1.5, 1)
eps_cong_neutral <- c(0,0,0)
eps_sm_cong_neutral <- c(1,1,1)
eps_incong_neutral <- c(2, 2, 2)


#------------------------------------------------------------------------------------
# varying beta, fixed sigma (n0 > n)
#------------------------------------------------------------------------------------

r <- 1.5
n <- 100
K <- 3
n0 <- rep(floor(n * r/K), K)

data_list_high_cong <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  delta_high_cong <- sapply(eps_cong, function(eps) optimize(function(c) abs(dkl_beta(c, b=betap)  - eps), lower = 1e-10, upper = 10)$minimum)
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_high_cong)
  data %>% write.csv(paste0("data/sim_data_high_cong_varying_beta_p", p, "_n0_ge_n.csv"),
                     row.names = FALSE)
  return(data)
})


data_list_small_cong <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  delta_small_cong <- sapply(eps_sm_cong, function(eps) optimize(function(c) abs(dkl_beta(c, b=betap) - eps), lower = 1e-10, upper = 10)$minimum)
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_small_cong)
  data %>% write.csv(paste0("data/sim_data_small_cong_varying_beta_p", p, "_n0_ge_n.csv"),
                     row.names = FALSE)
  return(data)
})


data_list_no_cong <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  delta_no_cong <- sapply(eps_incong, function(eps) optimize(function(c) abs(dkl_beta(c, b=betap) - eps), lower = 1e-10, upper = 10)$minimum)
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_no_cong)
  data %>% write.csv(paste0("data/sim_data_no_cong_varying_beta_p", p, "_n0_ge_n.csv"),
                     row.names = FALSE)
  return(data)
})


data_list_high_cong_neutral <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  delta_high_cong <- sapply(eps_cong_neutral, function(eps) optimize(function(c) abs(dkl_beta(c, b=betap) - eps), lower = 1e-10, upper = 10)$minimum)
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_high_cong)
  data %>% write.csv(paste0("data/sim_data_high_cong_neutral_varying_beta_p", p, "_n0_ge_n.csv"),
                     row.names = FALSE)
  return(data)
})


data_list_small_cong_neutral <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  delta_small_cong <- sapply(eps_sm_cong_neutral, function(eps) optimize(function(c) abs(dkl_beta(c, b=betap) - eps), lower = 1e-10, upper = 10)$minimum)
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_small_cong)
  data %>% write.csv(paste0("data/sim_data_small_cong_neutral_varying_beta_p", p, "_n0_ge_n.csv"),
                     row.names = FALSE)
  return(data)
})


data_list_no_cong_neutral <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  delta_no_cong <- sapply(eps_incong_neutral, function(eps) optimize(function(c) abs(dkl_beta(c, b=betap) - eps), lower = 1e-10, upper = 10)$minimum)
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_no_cong)
  data %>% write.csv(paste0("data/sim_data_no_cong_neutral_varying_beta_p", p, "_n0_ge_n.csv"),
                     row.names = FALSE)
  return(data)
})


#------------------------------------------------------------------------------------
# varying beta, fixed sigma (n0 < n)
#------------------------------------------------------------------------------------

r <- 1/1.5
n <- 100
K <- 3
n0 <- rep(floor(n * r/K), K)

data_list_high_cong <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  delta_high_cong <- sapply(eps_cong, function(eps) optimize(function(c) abs(dkl_beta(c, b=betap)  - eps), lower = 1e-10, upper = 10)$minimum)
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_high_cong)
  data %>% write.csv(paste0("data/sim_data_high_cong_varying_beta_p", p, "_n0_le_n.csv"),
                     row.names = FALSE)
  return(data)
})


data_list_small_cong <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  delta_small_cong <- sapply(eps_sm_cong, function(eps) optimize(function(c) abs(dkl_beta(c, b=betap) - eps), lower = 1e-10, upper = 10)$minimum)
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_small_cong)
  data %>% write.csv(paste0("data/sim_data_small_cong_varying_beta_p", p, "_n0_le_n.csv"),
                     row.names = FALSE)
  return(data)
})


data_list_no_cong <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  delta_no_cong <- sapply(eps_incong, function(eps) optimize(function(c) abs(dkl_beta(c, b=betap) - eps), lower = 1e-10, upper = 10)$minimum)
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_no_cong)
  data %>% write.csv(paste0("data/sim_data_no_cong_varying_beta_p", p, "_n0_le_n.csv"),
                     row.names = FALSE)
  return(data)
})


data_list_high_cong_neutral <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  delta_high_cong <- sapply(eps_cong_neutral, function(eps) optimize(function(c) abs(dkl_beta(c, b=betap) - eps), lower = 1e-10, upper = 10)$minimum)
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_high_cong)
  data %>% write.csv(paste0("data/sim_data_high_cong_neutral_varying_beta_p", p, "_n0_le_n.csv"),
                     row.names = FALSE)
  return(data)
})


data_list_small_cong_neutral <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  delta_small_cong <- sapply(eps_sm_cong_neutral, function(eps) optimize(function(c) abs(dkl_beta(c, b=betap) - eps), lower = 1e-10, upper = 10)$minimum)
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_small_cong)
  data %>% write.csv(paste0("data/sim_data_small_cong_neutral_varying_beta_p", p, "_n0_le_n.csv"),
                     row.names = FALSE)
  return(data)
})


data_list_no_cong_neutral <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  delta_no_cong <- sapply(eps_incong_neutral, function(eps) optimize(function(c) abs(dkl_beta(c, b=betap) - eps), lower = 1e-10, upper = 10)$minimum)
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_no_cong)
  data %>% write.csv(paste0("data/sim_data_no_cong_neutral_varying_beta_p", p, "_n0_le_n.csv"),
                     row.names = FALSE)
  return(data)
})


#------------------------------------------------------------------------------------
# varying sigma, fixed beta (n0 > n)
#------------------------------------------------------------------------------------

r <- 1.5
n <- 100
K <- 3
n0 <- rep(floor(n * r/K), K)

data_list_high_cong <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  delta_high_cong <- sapply(eps_cong, function(eps) optimize(function(c) abs(dkl_sigma(c) - eps), lower = 1, upper = 10)$minimum)
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_high_cong, varying_beta = FALSE)
  data %>% write.csv(paste0("data/sim_data_high_cong_varying_sigma_p", p, "_n0_ge_n.csv"),
                     row.names = FALSE)
  return(data)
})


data_list_small_cong <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  delta_small_cong <- sapply(eps_sm_cong, function(eps) optimize(function(c) abs(dkl_sigma(c) - eps), lower = 1, upper = 10)$minimum)
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_small_cong, varying_beta = FALSE)
  data %>% write.csv(paste0("data/sim_data_small_cong_varying_sigma_p", p, "_n0_ge_n.csv"),
                     row.names = FALSE)
  return(data)
})


data_list_no_cong <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  delta_no_cong <- sapply(eps_incong, function(eps) optimize(function(c) abs(dkl_sigma(c) - eps), lower = 1, upper = 10)$minimum)
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_no_cong, varying_beta = FALSE)
  data %>% write.csv(paste0("data/sim_data_no_cong_varying_sigma_p", p, "_n0_ge_n.csv"),
                     row.names = FALSE)
  return(data)
})


data_list_high_cong_neutral <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  delta_high_cong <- sapply(eps_cong_neutral, function(eps) optimize(function(c) abs(dkl_sigma(c) - eps), lower = 1, upper = 10)$minimum)
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_high_cong, varying_beta = FALSE)
  data %>% write.csv(paste0("data/sim_data_high_cong_neutral_varying_sigma_p", p, "_n0_ge_n.csv"),
                     row.names = FALSE)
  return(data)
})


data_list_small_cong_neutral <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  delta_small_cong <- sapply(eps_sm_cong_neutral, function(eps) optimize(function(c) abs(dkl_sigma(c) - eps), lower = 1, upper = 10)$minimum)
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_small_cong, varying_beta = FALSE)
  data %>% write.csv(paste0("data/sim_data_small_cong_neutral_varying_sigma_p", p, "_n0_ge_n.csv"),
                     row.names = FALSE)
  return(data)
})


data_list_no_cong_neutral <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  delta_no_cong <- sapply(eps_incong_neutral, function(eps) optimize(function(c) abs(dkl_sigma(c) - eps), lower = 1, upper = 10)$minimum)
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_no_cong, varying_beta = FALSE)
  data %>% write.csv(paste0("data/sim_data_no_cong_neutral_varying_sigma_p", p, "_n0_ge_n.csv"),
                     row.names = FALSE)
  return(data)
})


#------------------------------------------------------------------------------------
# varying sigma, fixed beta (n0 < n)
#------------------------------------------------------------------------------------

r <- 1/1.5
n <- 100
K <- 3
n0 <- rep(floor(n * r/K), K)


data_list_high_cong <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  delta_high_cong <- sapply(eps_cong, function(eps) optimize(function(c) abs(dkl_sigma(c) - eps), lower = 1, upper = 10)$minimum)
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_high_cong, varying_beta = FALSE)
  data %>% write.csv(paste0("data/sim_data_high_cong_varying_sigma_p", p, "_n0_le_n.csv"),
                     row.names = FALSE)
  return(data)
})


data_list_small_cong <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  delta_small_cong <- sapply(eps_sm_cong, function(eps) optimize(function(c) abs(dkl_sigma(c) - eps), lower = 1, upper = 10)$minimum)
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_small_cong, varying_beta = FALSE)
  data %>% write.csv(paste0("data/sim_data_small_cong_varying_sigma_p", p, "_n0_le_n.csv"),
                     row.names = FALSE)
  return(data)
})


data_list_no_cong <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  delta_no_cong <- sapply(eps_incong, function(eps) optimize(function(c) abs(dkl_sigma(c) - eps), lower = 1, upper = 10)$minimum)
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_no_cong, varying_beta = FALSE)
  data %>% write.csv(paste0("data/sim_data_no_cong_varying_sigma_p", p, "_n0_le_n.csv"),
                     row.names = FALSE)
  return(data)
})


data_list_high_cong_neutral <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  delta_high_cong <- sapply(eps_cong_neutral, function(eps) optimize(function(c) abs(dkl_sigma(c) - eps), lower = 1, upper = 10)$minimum)
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_high_cong, varying_beta = FALSE)
  data %>% write.csv(paste0("data/sim_data_high_cong_neutral_varying_sigma_p", p, "_n0_le_n.csv"),
                     row.names = FALSE)
  return(data)
})


data_list_small_cong_neutral <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  delta_small_cong <- sapply(eps_sm_cong_neutral, function(eps) optimize(function(c) abs(dkl_sigma(c) - eps), lower = 1, upper = 10)$minimum)
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_small_cong, varying_beta = FALSE)
  data %>% write.csv(paste0("data/sim_data_small_cong_neutral_varying_sigma_p", p, "_n0_le_n.csv"),
                     row.names = FALSE)
  return(data)
})


data_list_no_cong_neutral <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  delta_no_cong <- sapply(eps_incong_neutral, function(eps) optimize(function(c) abs(dkl_sigma(c) - eps), lower = 1, upper = 10)$minimum)
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_no_cong, varying_beta = FALSE)
  data %>% write.csv(paste0("data/sim_data_no_cong_neutral_varying_sigma_p", p, "_n0_le_n.csv"),
                     row.names = FALSE)
  return(data)
})
