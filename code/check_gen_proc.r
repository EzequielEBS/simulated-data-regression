library(ggplot2)
library(patchwork)
library(tidyverse)

n <- 100
n0 <- c(100, 100, 100)
p <- 3

X0 <- lapply(n0, function(nk) cbind(rep(1, nk), matrix(rnorm(nk * (p - 1)), nrow = nk)))
X <- cbind(rep(1, n), matrix(rnorm(n * (p - 1)), nrow = n))
beta <- c(1, 0.5, -0.5)
sigma <- 1

gen_y_beta <- function(c) {
  K <- length(c)
  y0 <- lapply(1:K, function(k) {
    data.frame(
      y = c[k] * (X0[[k]] %*% beta) + rnorm(n0[k], mean = 0, sd = sigma),
      data = paste0("y0_", k)
    )
  })
  y <- data.frame(
    y = X %*% beta + rnorm(n, mean = 0, sd = sigma),
    data = "y"
  )
  return(do.call(rbind, c(y0, list(y))))
}

gen_y_sigma <- function(c) {
  K <- length(c)
  y0 <- lapply(1:K, function(k) {
    data.frame(
      y = X0[[k]] %*% beta + rnorm(n0[k], mean = 0, sd = c[k] * sigma),
      data = paste0("y0_", k)
    )
  })
  y <- data.frame(
    y = X %*% beta + rnorm(n, mean = 0, sd = sigma),
    data = "y"
  )
  return(do.call(rbind, c(y0, list(y))))
}

dkl_beta <- function(c, s = sigma) {
  (c-1)^2 * sum(beta^2) / (2 * s^2)
}

curve(dkl_beta, from = 0.5e-1, to = 10, xlab = expression(c[beta]), ylab = "D_KL")

dkl_sigma <- function(c) {
  -log(c) + c^2/2 - 1/2
}

curve(dkl_sigma, from = 1, to = 10, xlab = expression(c[sigma]), ylab = "D_KL")


eps_cong <- c(1, 0.5, 0)
eps_sm_cong <- c(1.5,1,0.5)
eps_incong <- c(2, 1.5, 1)


#------------------------------------------------------------------------------------
# varying beta, fixed sigma
#------------------------------------------------------------------------------------

# congruent scenario: c = 1, so y0 and y have the same distribution

c_cong <- sapply(eps_cong, function(eps) optimize(function(c) abs(dkl_beta(c) - eps), lower = 1e-10, upper = 10)$minimum)
data_cong <- gen_y_beta(c_cong) 
delta_cong <- lapply(1:100, function(i) {
  data_cong <- gen_y_beta(c_cong)
  hat_beta0_cong <- sapply(1:length(n0), function(k) solve(t(X0[[k]]) %*% X0[[k]]) %*% t(X0[[k]]) %*% data_cong$y[data_cong$data == paste0("y0_", k)])
  hat_beta_cong <- solve(t(X) %*% X) %*% t(X) %*% data_cong$y[data_cong$data == "y"]
  sapply(1:length(n0), function(k) sqrt(sum((hat_beta0_cong[,k] - hat_beta_cong)^2)))
}
) %>% do.call(rbind, .) %>% colMeans()

plot_cong <- ggplot(data_cong, aes(x = y, fill = data)) +
  geom_density(alpha = 0.5) +
  theme_minimal() +
  labs(
        title = bquote(
          atop(
            "No discrepancy",
            paste(
              c[beta] == .(paste0("(", paste(round(c_cong, 2), collapse = ", "), ")")),
              ", ",
              epsilon == .(paste0("(", paste(eps_cong, collapse = ", "), ")"))
            )
          )
        ),
        subtitle = parse(text = 
          paste0(
            "hat(delta)==\"(", paste(round(delta_cong, 2), collapse = ", "), ")\""
          )),
        x = "", 
        y = "", 
        fill = "Data") +
  scale_fill_manual(values = viridis::viridis(length(n0) + 1),
                    breaks = c(paste0("y0_", 1:length(n0)), "y"),
                    labels = c(paste0("y0_", 1:length(n0)), "y"))


c_sm_cong <- sapply(eps_sm_cong, function(eps) optimize(function(c) abs(dkl_beta(c) - eps), lower = 1e-10, upper = 10)$minimum)
data_sm_cong <- gen_y_beta(c_sm_cong)
delta_sm_cong <- lapply(1:100, function(i) {
  data_sm_cong <- gen_y_beta(c_sm_cong)
  hat_beta0_sm_cong <- sapply(1:length(n0), function(k) solve(t(X0[[k]]) %*% X0[[k]]) %*% t(X0[[k]]) %*% data_sm_cong$y[data_sm_cong$data == paste0("y0_", k)])
  hat_beta_sm_cong <- solve(t(X) %*% X) %*% t(X) %*% data_sm_cong$y[data_sm_cong$data == "y"]
  sapply(1:length(n0), function(k) sqrt(sum((hat_beta0_sm_cong[,k] - hat_beta_sm_cong)^2)))
}
) %>% do.call(rbind, .) %>% colMeans()

plot_sm_cong <- ggplot(data_sm_cong, aes(x = y, fill = data)) +
  geom_density(alpha = 0.5) +
  theme_minimal() +
  labs(
  title = bquote(
    atop(
      "Small discrepancy",
      paste(
        c[beta] == .(paste0("(", paste(round(c_sm_cong, 2), collapse = ", "), ")")),
        ", ",
        epsilon == .(paste0("(", paste(eps_sm_cong, collapse = ", "), ")"))
      )
    )
  ),
  subtitle = parse(text = 
    paste0(
      "hat(delta)==\"(", paste(round(delta_sm_cong, 2), collapse = ", "), ")\""
    )),
  x = "",
  y = "",
  fill = "Data"
) +
  scale_fill_manual(values = viridis::viridis(length(n0) + 1),
                    breaks = c(paste0("y0_", 1:length(n0)), "y"),
                    labels = c(paste0("y0_", 1:length(n0)), "y"))


c_incong <- sapply(eps_incong, function(eps) optimize(function(c) abs(dkl_beta(c) - eps), lower = 1e-10, upper = 10)$minimum)
data_incong <- gen_y_beta(c_incong)
delta_incong <- lapply(1:100, function(i) {
  data_incong <- gen_y_beta(c_incong)
  hat_beta0_incong <- sapply(1:length(n0), function(k) solve(t(X0[[k]]) %*% X0[[k]]) %*% t(X0[[k]]) %*% data_incong$y[data_incong$data == paste0("y0_", k)])
  hat_beta_incong <- solve(t(X) %*% X) %*% t(X) %*% data_incong$y[data_incong$data == "y"]
  sapply(1:length(n0), function(k) sqrt(sum((hat_beta0_incong[,k] - hat_beta_incong)^2)))
}
) %>% do.call(rbind, .) %>% colMeans()

plot_incong <- ggplot(data_incong, aes(x = y, fill = data)) +
  geom_density(alpha = 0.5) +
  theme_minimal() +
  labs(
    title = bquote(
      atop(
        "Large discrepancy",
        paste(
          c[beta] == .(paste0("(", paste(round(c_incong, 2), collapse = ", "), ")")),
          ", ",
          epsilon == .(paste0("(", paste(eps_incong, collapse = ", "), ")"))
        )
      )
    ),
    subtitle = parse(text = 
      paste0(
        "delta==\"(", paste(round(delta_incong, 2), collapse = ", "), ")\""
      )),
    x = "",
    y = "",
    fill = "Data"
  ) +
  scale_fill_manual(values = viridis::viridis(length(n0) + 1),
                    breaks = c(paste0("y0_", 1:length(n0)), "y"),
                    labels = c(paste0("y0_", 1:length(n0)), "y"))

plot_var_beta <- plot_cong + plot_sm_cong + plot_incong + plot_layout(guides = "collect") & 
  theme(legend.position = "bottom")

ggsave(plot_var_beta, filename = "plots/var_beta_check.png", width = 12, height = 4)

#------------------------------------------------------------------------------------
# varying sigma, fixed beta
#------------------------------------------------------------------------------------

# congruent scenario: c = 1, so y0 and y have the same distribution
c_cong <- sapply(eps_cong, function(eps) optimize(function(c) abs(dkl_sigma(c) - eps), lower = 1, upper = 10)$minimum)
data_cong <- gen_y_sigma(c_cong)
delta_cong <- lapply(1:100, function(i) {
  data_cong <- gen_y_sigma(c_cong)
  hat_beta0_cong <- sapply(1:length(n0), function(k) solve(t(X0[[k]]) %*% X0[[k]]) %*% t(X0[[k]]) %*% data_cong$y[data_cong$data == paste0("y0_", k)])
  hat_beta_cong <- solve(t(X) %*% X) %*% t(X) %*% data_cong$y[data_cong$data == "y"]
  hat_s02_cong <- 
    sapply(1:length(n0), function(k) 
      sum((data_cong$y[data_cong$data == paste0("y0_", k)] - X0[[k]] %*% hat_beta0_cong[,k])^2) / n0[k])
  hat_s2_cong <- sum((data_cong$y[data_cong$data == "y"] - X %*% hat_beta_cong)^2) / n
  sapply(1:length(n0), function(k) abs(hat_s02_cong[k] - hat_s2_cong))
}) %>% do.call(rbind, .) %>% colMeans()


plot_cong <- ggplot(data_cong, aes(x = y, fill = data)) +
  geom_density(alpha = 0.5) +
  theme_minimal() +
  labs(
        title = bquote(
          atop(
            "No discrepancy",
            paste(
              c[sigma] == .(paste0("(", paste(round(c_cong, 2), collapse = ", "), ")")),
              ", ",
              epsilon == .(paste0("(", paste(eps_cong, collapse = ", "), ")"))
            )
          )
        ),
        subtitle = parse(text = 
          paste0(
            "hat(delta)==\"(", paste(round(delta_cong, 2), collapse = ", "), ")\""
          )),
        x = "", 
        y = "", 
        fill = "Data") +
  scale_fill_manual(values = viridis::viridis(length(n0) + 1),
                    breaks = c(paste0("y0_", 1:length(n0)), "y"),
                    labels = c(paste0("y0_", 1:length(n0)), "y"))


c_sm_cong <- sapply(eps_sm_cong, function(eps) optimize(function(c) abs(dkl_sigma(c) - eps), lower = 1, upper = 10)$minimum)
data_sm_cong <- gen_y_sigma(c_sm_cong)
delta_sm_cong <- lapply(1:100, function(i) {
  data_sm_cong <- gen_y_sigma(c_sm_cong)
  hat_beta0_sm_cong <- sapply(1:length(n0), function(k) solve(t(X0[[k]]) %*% X0[[k]]) %*% t(X0[[k]]) %*% data_sm_cong$y[data_sm_cong$data == paste0("y0_", k)])
  hat_beta_sm_cong <- solve(t(X) %*% X) %*% t(X) %*% data_sm_cong$y[data_sm_cong$data == "y"]
  hat_s02_sm_cong <- 
    sapply(1:length(n0), function(k) 
      sum((data_sm_cong$y[data_sm_cong$data == paste0("y0_", k)] - X0[[k]] %*% hat_beta0_sm_cong[,k])^2) / n0[k])
  hat_s2_sm_cong <- sum((data_sm_cong$y[data_sm_cong$data == "y"] - X %*% hat_beta_sm_cong)^2) / n
  sapply(1:length(n0), function(k) abs(hat_s02_sm_cong[k] - hat_s2_sm_cong))
}) %>% do.call(rbind, .) %>% colMeans()

plot_sm_cong <- ggplot(data_sm_cong, aes(x = y, fill = data)) +
  geom_density(alpha = 0.5) +
  theme_minimal() +
  labs(
  title = bquote(
    atop(
      "Small discrepancy",
      paste(
        c[sigma] == .(paste0("(", paste(round(c_sm_cong, 2), collapse = ", "), ")")),
        ", ",
        epsilon == .(paste0("(", paste(eps_sm_cong, collapse = ", "), ")"))
      )
    )
  ),
  subtitle = parse(text = 
    paste0(
      "hat(delta)==\"(", paste(round(delta_sm_cong, 2), collapse = ", "), ")\""
    )),
  x = "",
  y = "",
  fill = "Data"
) +
  scale_fill_manual(values = viridis::viridis(length(n0) + 1),
                    breaks = c(paste0("y0_", 1:length(n0)), "y"),
                    labels = c(paste0("y0_", 1:length(n0)), "y"))


c_incong <- sapply(eps_incong, function(eps) optimize(function(c) abs(dkl_sigma(c) - eps), lower = 1, upper = 10)$minimum)
data_incong <- gen_y_sigma(c_incong)
delta_incong <- lapply(1:100, function(i) {
  data_incong <- gen_y_sigma(c_incong)
  hat_beta0_incong <- sapply(1:length(n0), function(k) solve(t(X0[[k]]) %*% X0[[k]]) %*% t(X0[[k]]) %*% data_incong$y[data_incong$data == paste0("y0_", k)])
  hat_beta_incong <- solve(t(X) %*% X) %*% t(X) %*% data_incong$y[data_incong$data == "y"]
  hat_s02_incong <- 
    sapply(1:length(n0), function(k) 
      sum((data_incong$y[data_incong$data == paste0("y0_", k)] - X0[[k]] %*% hat_beta0_incong[,k])^2) / n0[k])
  hat_s2_incong <- sum((data_incong$y[data_incong$data == "y"] - X %*% hat_beta_incong)^2) / n
  sapply(1:length(n0), function(k) abs(hat_s02_incong[k] - hat_s2_incong))
}) %>% do.call(rbind, .) %>% colMeans()

plot_incong <- ggplot(data_incong, aes(x = y, fill = data)) +
  geom_density(alpha = 0.5) +
  theme_minimal() +
  labs(
    title = bquote(
      atop(
        "Large discrepancy",
        paste(
          c[sigma] == .(paste0("(", paste(round(c_incong, 2), collapse = ", "), ")")),
          ", ",
          epsilon == .(paste0("(", paste(eps_incong, collapse = ", "), ")"))
        )
      )
    ),
    subtitle = parse(text = 
      paste0(
        "hat(delta)==\"(", paste(round(delta_incong, 2), collapse = ", "), ")\""
      )),
    x = "",
    y = "",
    fill = "Data"
  ) +
  scale_fill_manual(values = viridis::viridis(length(n0) + 1),
                    breaks = c(paste0("y0_", 1:length(n0)), "y"),
                    labels = c(paste0("y0_", 1:length(n0)), "y"))

plot_var_sigma <- plot_cong + plot_sm_cong + plot_incong + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
ggsave(plot_var_sigma, filename = "plots/var_sigma_check.png", width = 12, height = 4)

plot_all <- plot_var_beta / plot_var_sigma + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
