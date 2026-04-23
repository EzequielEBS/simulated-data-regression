library(dplyr)
library(tidyverse)

set.seed(20260309)

source("code/aux_fun.r")

n <- 50
n0 <- c(50, 50, 50)
ps <- c(3, 10, 50, 100)
n_rep <- 500

beta <- lapply(ps, runif)
sigma <- 1
save(beta, sigma, file = "data/true_params.RData")

dkl_beta <- function(c) {
  -log(c) + c^2/2 - 1/2
}

eps_cong <- c(2, 1, 0)
delta_high_cong <- sapply(eps_cong, function(eps) optimize(function(c) abs(dkl_beta(c) - eps), lower = 1e-10, upper = 10)$minimum)
data_list_high_cong <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_high_cong)
  data %>% write.csv(paste0("data/sim_data_high_cong_p", p, ".csv"),
                     row.names = FALSE)
  return(data)
})


eps_sm_cong <- c(3,2,1)
delta_small_cong <- sapply(eps_sm_cong, function(eps) optimize(function(c) abs(dkl_beta(c) - eps), lower = 1e-10, upper = 10)$minimum)
data_list_small_cong <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_small_cong)
  data %>% write.csv(paste0("data/sim_data_small_cong_p", p, ".csv"),
                     row.names = FALSE)
  return(data)
})


eps_incong <- c(4, 3, 2)
delta_no_cong <- sapply(eps_incong, function(eps) optimize(function(c) abs(dkl_beta(c) - eps), lower = 1e-10, upper = 10)$minimum)
data_list_no_cong <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_no_cong)
  data %>% write.csv(paste0("data/sim_data_no_cong_p", p, ".csv"),
                     row.names = FALSE)
  return(data)
})

eps_cong_neutral <- c(0,0,0)
delta_high_cong_neutral <- sapply(eps_cong_neutral, function(eps) optimize(function(c) abs(dkl_beta(c) - eps), lower = 1e-10, upper = 10)$minimum)
data_list_high_cong_neutral <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_high_cong)
  data %>% write.csv(paste0("data/sim_data_high_cong_neutral_p", p, ".csv"),
                     row.names = FALSE)
  return(data)
})

eps_sm_cong_neutral <- c(2,2,2)
delta_small_cong_neutral <- sapply(eps_sm_cong_neutral, function(eps) optimize(function(c) abs(dkl_beta(c) - eps), lower = 1e-10, upper = 10)$minimum)
data_list_small_cong_neutral <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_small_cong)
  data %>% write.csv(paste0("data/sim_data_small_cong_neutral_p", p, ".csv"),
                     row.names = FALSE)
  return(data)
})


eps_incong_neutral <- c(4, 4, 4)
delta_no_cong_neutral <- sapply(eps_incong_neutral, function(eps) optimize(function(c) abs(dkl_beta(c) - eps), lower = 1e-10, upper = 10)$minimum)
data_list_no_cong_neutral <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_no_cong)
  data %>% write.csv(paste0("data/sim_data_no_cong_neutral_p", p, ".csv"),
                     row.names = FALSE)
  return(data)
})
