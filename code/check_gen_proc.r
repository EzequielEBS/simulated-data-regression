library(ggplot2)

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
    y = X %*% beta + rnorm(n, mean = 0, sd = c[K] * sigma),
    data = "y"
  )
  return(do.call(rbind, c(y0, list(y))))
}

dkl_sigma <- function(c) {
  (c-1)^2 * sum(beta^2) / 2
}

curve(dkl_sigma, from = 0.5e-1, to = 4, xlab = expression(c[sigma]), ylab = "D_KL")

dkl_beta <- function(c) {
  -log(c) + c^2/2 - 1/2
}

curve(dkl_beta, from = 0.5, to = 1.5, xlab = expression(c[beta]), ylab = "D_KL")


# congruent scenario: c = 1, so y0 and y have the same distribution
eps_cong <- c(2, 1, 0)
c_cong <- sapply(eps_cong, function(eps) optimize(function(c) abs(dkl_beta(c) - eps), lower = 1e-10, upper = 10)$minimum)
data_cong <- gen_y_beta(c_cong) 
hat_beta0_cong <- sapply(1:length(n0), function(k) solve(t(X0[[k]]) %*% X0[[k]]) %*% t(X0[[k]]) %*% data_cong$y[data_cong$data == paste0("y0_", k)])
hat_beta_cong <- solve(t(X) %*% X) %*% t(X) %*% data_cong$y[data_cong$data == "y"]
delta_cong <- sapply(1:length(n0), function(k) sqrt(sum((hat_beta0_cong[,k] - hat_beta_cong)^2)))

ggplot(data_cong, aes(x = y, fill = data)) +
  geom_density(alpha = 0.5) +
  theme_minimal() +
  labs(
        title = parse(text = 
          paste0(
            "c[beta]==\"(", paste(round(c_cong, 2), collapse = ", "), ")\"~','~",
            "epsilon==\"(", paste(eps_cong, collapse = ", "), ")\""
          )),
        subtitle = parse(text = 
          paste0(
            "delta==\"(", paste(round(delta_cong, 2), collapse = ", "), ")\""
          )),
        x = "", 
        y = "", 
        fill = "Data") +
  scale_fill_manual(values = viridis::viridis(length(n0) + 1))

eps_sm_cong <- c(3,2,1)
c_sm_cong <- sapply(eps_sm_cong, function(eps) optimize(function(c) abs(dkl_beta(c) - eps), lower = 1e-10, upper = 10)$minimum)
data_sm_cong <- gen_y_beta(c_sm_cong)
hat_beta0_sm_cong <- sapply(1:length(n0), function(k) solve(t(X0[[k]]) %*% X0[[k]]) %*% t(X0[[k]]) %*% data_sm_cong$y[data_sm_cong$data == paste0("y0_", k)])
hat_beta_sm_cong <- solve(t(X) %*% X) %*% t(X) %*% data_sm_cong$y[data_sm_cong$data == "y"]
ggplot(data_sm_cong, aes(x = y, fill = data)) +
  geom_density(alpha = 0.5) +
  theme_minimal() +
  labs(
  title = parse(text = 
    paste0(
      "c[beta]==\"(", paste(round(c_sm_cong, 2), collapse = ", "), ")\"~','~",
      "epsilon==\"(", paste(eps_sm_cong, collapse = ", "), ")\""
    )),
  subtitle = parse(text = 
    paste0(
      "delta==\"(", paste(round(sqrt(colSums((hat_beta0_sm_cong - matrix(hat_beta_sm_cong, nrow = p, ncol = length(n0)))^2)), 2), collapse = ", "), ")\""
    )),
  x = "",
  y = "",
  fill = "Group"
) +
  scale_fill_manual(values = viridis::viridis(length(n0) + 1))

eps_incong <- c(4, 3, 2)
c_incong <- sapply(eps_incong, function(eps) optimize(function(c) abs(dkl_beta(c) - eps), lower = 1e-10, upper = 10)$minimum)
data_incong <- gen_y_beta(c_incong)
hat_beta0_incong <- sapply(1:length(n0), function(k) solve(t(X0[[k]]) %*% X0[[k]]) %*% t(X0[[k]]) %*% data_incong$y[data_incong$data == paste0("y0_", k)])
hat_beta_incong <- solve(t(X) %*% X) %*% t(X) %*% data_incong$y[data_incong$data == "y"]
ggplot(data_incong, aes(x = y, fill = data)) +
  geom_density(alpha = 0.5) +
  theme_minimal() +
  labs(
    title = parse(text = 
      paste0(
        "c[beta]==\"(", paste(round(c_incong, 2), collapse = ", "), ")\"~','~",
        "epsilon==\"(", paste(eps_incong, collapse = ", "), ")\""
      )),
    subtitle = parse(text = 
      paste0(
        "delta==\"(", paste(round(sqrt(colSums((hat_beta0_incong - matrix(hat_beta_incong, nrow = p, ncol = length(n0)))^2)), 2), collapse = ", "), ")\""
      )),
    x = "",
    y = "",
    fill = "Group"
  ) +
  scale_fill_manual(values = viridis::viridis(length(n0) + 1))

print(sqrt(sum((hat_beta0_sm_cong - hat_beta_sm_cong)^2)))  # should be larger than congruent

ggplot(data.frame(x = c(y0, y), group = rep(c("y0", "y"), c(n0, n))), aes(x = x, fill = group)) +
  geom_density(alpha = 0.5) +
  theme_minimal() +
  labs(title = "Density of y0 and y", x = "Value", fill = "Group")

# # helper: safely find a bracketing interval then run uniroot
# find_root_safe <- function(f, lower = 1e-10, upper = 10, ngrid = 1000) {
#   f_low <- f(lower); f_high <- f(upper)
#   if (is.na(f_low) || is.na(f_high)) stop("f evaluated to NA at an endpoint")
#   if (f_low * f_high <= 0) {
#     return(uniroot(f, lower = lower, upper = upper)$root)
#   }
#   # scan log-spaced grid to locate sign change
#   xs <- exp(seq(log(lower), log(upper), length.out = ngrid))
#   ys <- vapply(xs, f, numeric(1))
#   br <- which(ys[-1] * ys[-length(ys)] <= 0)
#   if (length(br) == 0) stop("No sign change found in [lower, upper]; no root there")
#   # use the first bracket found
#   i <- br[1]
#   uniroot(f, lower = xs[i], upper = xs[i + 1])$root
# }

# # run safely (returns numeric root or errors with a clear message)
# root0 <- optimize(dkl_beta, lower = 1e-10, upper = 10)$minimum
# root0
# root1 <- find_root_safe(function(c) dkl_beta(c) - 100, lower = 1e-10, upper = 10)
# root,1
# root2 <- find_root_safe(function(c) dkl_beta(c) - 1000, lower = 1e-10, upper = 10)
# root2

# y0 <- root1*X0 %*% beta + rnorm(n0, mean = 0, sd = sigma)
# y <- X %*% beta + rnorm(n, mean = 0, sd = sigma)


