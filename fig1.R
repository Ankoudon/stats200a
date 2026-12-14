set.seed(123)

# ==================================================
# 1. Generate uniform samples
# ==================================================

n <- 2000

U <- matrix(runif(2 * n), ncol = 2)


# ==================================================
# 2. Optimal transport map
# ==================================================

X <- qnorm(U)


# ==================================================
# 3. Central quantile regions
# ==================================================

levels <- c(0.25, 0.50, 0.75, 0.95)

colors <- c(
  "#0072B2",
  "#009E73",
  "#E69F00",
  "#D55E00"
)


# ==================================================
# 4. Plot layout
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
# 5. Uniform distribution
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
  main = "Uniform Distribution"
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
# 6. Standard bivariate Gaussian distribution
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
  main = "Standard Gaussian Distribution"
)

for (i in seq_along(levels)) {
  
  lower <- (1 - sqrt(levels[i])) / 2
  upper <- (1 + sqrt(levels[i])) / 2
  
  rect(
    qnorm(lower), qnorm(lower),
    qnorm(upper), qnorm(upper),
    border = colors[i],
    lwd = 2.5
  )
}


# ==================================================
# 7. Shared legend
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