set.seed(123)

# ==================================================
# 1. Generate uniform samples
# ==================================================

n <- 2000

U <- matrix(runif(2 * n), ncol = 2)


# ==================================================
# 2. Generate Gaussian mixture samples
# ==================================================

mu1 <- c(-2, -1)
mu2 <- c(2, 1)

Sigma1 <- matrix(
  c(1, 0.7, 0.7, 1),
  nrow = 2
)

Sigma2 <- matrix(
  c(1, -0.7, -0.7, 1),
  nrow = 2
)

group <- rbinom(n, 1, 0.5)

X <- matrix(0, nrow = n, ncol = 2)

for (k in 0:1) {
  
  idx <- which(group == k)
  
  mu <- if (k == 0) mu1 else mu2
  Sigma <- if (k == 0) Sigma1 else Sigma2
  
  Z <- matrix(
    rnorm(2 * length(idx)),
    ncol = 2
  )
  
  X[idx, ] <- sweep(
    Z %*% chol(Sigma),
    2, mu, "+"
  )
}


# ==================================================
# 3. Squared Euclidean cost matrix
# ==================================================

sqdist <- function(A, B) {
  
  pmax(
    outer(rowSums(A^2), rowSums(B^2), "+") -
      2 * tcrossprod(A, B),
    0
  )
}

C <- sqdist(U, X)


# ==================================================
# 4. Entropic regularization
# ==================================================

epsilon <- 0.05

a <- rep(1 / nrow(U), nrow(U))
b <- rep(1 / nrow(X), nrow(X))

log_a <- log(a)
log_b <- log(b)

# Stable log-sum-exp function
logsumexp <- function(z) {
  
  zmax <- max(z)
  
  zmax + log(sum(exp(z - zmax)))
}


# ==================================================
# 5. Log-domain Sinkhorn algorithm
# ==================================================

alpha <- rep(0, nrow(U))
beta  <- rep(0, nrow(X))

max_iter <- 3000
tol <- 1e-6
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
    
    if (iter %% 100 == 0) {
      cat(
        "Iteration:", iter,
        "Error:", error, "\n"
      )
    }
    
    if (error < tol) break
  }
}

cat("Final iterations:", iter, "\n")
cat("Final marginal error:", error, "\n")

if (error >= tol) {
  warning("Sinkhorn algorithm has not converged.")
}


# ==================================================
# 6. Approximate quantile function
# ==================================================

Q_hat <- function(W) {
  
  D <- sqdist(W, X)
  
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
  
  weights %*% X
}


# ==================================================
# 7. Boundary of a centered square
# ==================================================

square_boundary <- function(p, resolution = 200) {
  
  lower <- (1 - sqrt(p)) / 2
  upper <- (1 + sqrt(p)) / 2
  
  s <- seq(
    lower, upper,
    length.out = resolution
  )
  
  rbind(
    cbind(s, lower),
    cbind(upper, s),
    cbind(rev(s), upper),
    cbind(lower, rev(s))
  )
}


# ==================================================
# 8. Compute approximate quantile contours
# ==================================================

levels <- c(0.25, 0.50, 0.75, 0.95)

colors <- c(
  "#0072B2",
  "#009E73",
  "#E69F00",
  "#D55E00"
)

contours <- lapply(
  levels,
  function(p) {
    Q_hat(square_boundary(p))
  }
)


# ==================================================
# 9. Plot layout
# ==================================================

layout(
  matrix(c(1, 2, 3), ncol = 1),
  heights = c(1, 1, 0.15)
)

par(
  mar = c(4.2, 4.2, 2.5, 0.5),
  mgp = c(2.7, 0.8, 0),
  cex.lab = 1.8,
  cex.axis = 1.4,
  cex.main = 1.6
)


# ==================================================
# 10. Uniform distribution
# ==================================================

plot(
  U[, 1], U[, 2],
  pch = 16,
  cex = 0.8,
  col = adjustcolor("gray40", alpha.f = 0.35),
  xlim = c(0, 1),
  ylim = c(0, 1),
  xlab = expression(u[1]),
  ylab = expression(u[2]),
  asp = 1,
  main = "Uniform Distribution",
)

for (i in seq_along(levels)) {
  
  lower <- (1 - sqrt(levels[i])) / 2
  upper <- (1 + sqrt(levels[i])) / 2
  
  rect(
    lower, lower,
    upper, upper,
    border = colors[i],
    lwd = 2.5
  )
}


# ==================================================
# 11. Gaussian mixture distribution
# ==================================================

plot(
  X[, 1], X[, 2],
  pch = 16,
  cex = 0.8,
  col = adjustcolor("gray40", alpha.f = 0.35),
  xlim = range(X[, 1]),
  ylim = range(X[, 2]),
  xlab = expression(x[1]),
  ylab = expression(x[2]),
  asp = 1,
  main ="Gaussian Mixture"
  )

for (i in seq_along(levels)) {
  
  lines(
    contours[[i]][, 1],
    contours[[i]][, 2],
    col = colors[i],
    lwd = 2.5
  )
}


# ==================================================
# 12. Shared legend
# ==================================================

par(mar = c(0, 0, 0, 0))

plot.new()

legend(
  "center",
  legend = paste0(100 * levels, "%"),
  col = colors,
  lwd = 2.5,
  horiz = TRUE,
  bty = "n",
  cex = 1.5,
  x.intersp = 0.6,
  seg.len = 1.5
)