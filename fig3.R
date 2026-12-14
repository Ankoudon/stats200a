set.seed(123)

n <- 300

U <- (seq_len(n) - 0.5) / n

# ==================================================
# 2. Generate standard normal samples
# ==================================================

X <- rnorm(n, mean = 0, sd = 1)


# ==================================================
# 3. True CDF and quantile function
# ==================================================

F_true <- function(x) {
  pnorm(x, mean = 0, sd = 1)
}

Q_true <- function(u) {
  qnorm(u, mean = 0, sd = 1)
}


# ==================================================
# 4. Empirical quantile function
# ==================================================

Q_empirical <- function(u) {
  
  quantile(
    X,
    probs = u,
    type = 1,
    names = FALSE
  )
}


# ==================================================
# 5. Squared Euclidean cost matrix
# ==================================================

C <- outer(U, X, "-")^2

a <- rep(1 / length(U), length(U))
b <- rep(1 / length(X), length(X))

log_a <- log(a)
log_b <- log(b)

logsumexp <- function(z) {
  
  zmax <- max(z)
  
  zmax + log(sum(exp(z - zmax)))
}


# ==================================================
# 6. Log-domain Sinkhorn algorithm
# ==================================================

sinkhorn <- function(epsilon,
                     max_iter = 3000,
                     tol = 1e-6) {
  
  alpha <- rep(0, length(U))
  beta  <- rep(0, length(X))
  
  error <- Inf
  
  for (iter in seq_len(max_iter)) {
    
    # Update alpha
    alpha <- epsilon * (
      log_a -
        apply(
          sweep(-C, 2, beta, "+") / epsilon,
          1, logsumexp
        )
    )
    
    # Update beta
    beta <- epsilon * (
      log_b -
        apply(
          sweep(-C, 1, alpha, "+") / epsilon,
          2, logsumexp
        )
    )
    
    # Center the dual potentials
    shift <- mean(alpha)
    
    alpha <- alpha - shift
    beta  <- beta + shift
    
    # Check convergence
    if (iter %% 20 == 0) {
      
      log_P <- (
        sweep(
          sweep(-C, 1, alpha, "+"),
          2, beta, "+"
        )
      ) / epsilon
      
      row_mass <- exp(
        apply(log_P, 1, logsumexp)
      )
      
      error <- max(abs(row_mass / a - 1))
      
      if (!is.finite(error)) {
        stop("Numerical instability detected.")
      }
      
      if (error < tol) break
    }
  }
  
  cat(
    "Epsilon:", epsilon,
    "Iterations:", iter,
    "Error:", error, "\n"
  )
  
  if (error >= tol) {
    warning("Sinkhorn algorithm has not converged.")
  }
  
  return(beta)
}


# ==================================================
# 7. Approximate quantile function
# ==================================================

Q_hat <- function(w, beta, epsilon) {
  
  D <- outer(w, X, "-")^2
  
  log_weights <- sweep(
    -D, 2, beta, "+"
  ) / epsilon
  
  # Numerical stabilization
  log_weights <- sweep(
    log_weights,
    1, apply(log_weights, 1, max),
    "-"
  )
  
  weights <- exp(log_weights)
  
  weights <- weights / rowSums(weights)
  
  as.vector(weights %*% X)
}


# ==================================================
# 8. Compute quantile functions
# ==================================================

u_grid <- seq(
  0.001, 0.999,
  length.out = 1000
)

epsilon_values <- c(0.1, 0.05, 0.01)

colors <- c(
  "#0072B2",
  "#009E73",
  "#D55E00"
)

true_quantiles <- Q_true(u_grid)

empirical_quantiles <- Q_empirical(u_grid)

approx_quantiles <- lapply(
  epsilon_values,
  function(epsilon) {
    
    beta <- sinkhorn(epsilon)
    
    Q_hat(u_grid, beta, epsilon)
  }
)


# ==================================================
# 9. Compare quantile functions
# ==================================================

par(
  mar = c(4.5, 4.5, 2.5, 1),
  mgp = c(2.7, 0.8, 0),
  cex.lab = 1.5,
  cex.axis = 1.2,
  cex.main = 1.4
)

plot(
  u_grid,
  true_quantiles,
  type = "l",
  lwd = 3,
  col = "black",
  xlab = expression(u),
  ylab = expression(Q[X](u)),
  main = ""
)


for (i in seq_along(epsilon_values)) {
  
  lines(
    u_grid,
    approx_quantiles[[i]],
    col = colors[i],
    lwd = 2.5
  )
}

legend(
  "topleft",
  legend = c(
    "True Quantile",
    paste0("OT: epsilon = ", epsilon_values)
  ),
  col = c("black", colors),
  lty = 1,
  lwd = c(3, 2, 2, 2),
  bty = "n"
)


# ==================================================
# 10. Compute approximation errors
# ==================================================

results <- data.frame(
  epsilon = epsilon_values,
  
  RMSE_true = sapply(
    approx_quantiles,
    function(q) {
      sqrt(mean((q - true_quantiles)^2))
    }
  ),
  
  RMSE_empirical = sapply(
    approx_quantiles,
    function(q) {
      sqrt(mean((q - empirical_quantiles)^2))
    }
  )
)

print(results)

RMSE_empirical_true <- sqrt(
  mean(
    (empirical_quantiles - true_quantiles)^2
  )
)

print(RMSE_empirical_true)

