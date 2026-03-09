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

delta_high_cong <- c(1, 0.8, 0.6)
data_list_high_cong <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_high_cong)
  data %>% write.csv(paste0("data/sim_data_high_cong_p", p, ".csv"),
                     row.names = FALSE)
  return(data)
})


delta_small_cong <- c(0.8, 0.6, 0.4)
data_list_small_cong <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_small_cong)
  data %>% write.csv(paste0("data/sim_data_small_cong_p", p, ".csv"),
                     row.names = FALSE)
  return(data)
})

delta_no_cong <- c(0.5, 0.3, 0.1)
data_list_no_cong <- lapply(1:length(ps), function(i) {
  betap <- beta[[i]]
  p <- ps[i]
  data <- generate_rep_sce(n, n0, p, betap, sigma, n_rep, delta_no_cong)
  data %>% write.csv(paste0("data/sim_data_no_cong_p", p, ".csv"),
                     row.names = FALSE)
  return(data)
})
