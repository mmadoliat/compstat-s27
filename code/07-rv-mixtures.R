# MATH 4750 / MSSC 5750 Computational Statistics: Transformations, Mixtures,<br>Multivariate Generators
# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/07-rv-mixtures.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 7: Transformations, Mixtures and Multivariate Generators ------------

navy <- "#003366"; gold <- "#FFCC00"; sky <- "#A7D5E8"; orange <- "#e36414"; pink <- "#F26BAA"


# Two Riders, Two Buses -------------------------------------------------------

par(mar = c(5, 1, 1, 1))
curve(dnorm(x, 20, 2), 10, 50, n = 400, lwd = 6, col = navy, xlab = "minutes", ylab = "", yaxt = "n", ylim = c(0, .22), cex.lab = 1.6, cex.axis = 1.5)
curve(dnorm(x, 35, 3), add = TRUE, n = 400, lwd = 6, col = orange)
text(20, .212, "express", cex = 1.8, col = navy); text(35, .146, "local", cex = 1.8, col = orange)


# Box-Muller: A Random Distance and a Random Angle ----------------------------

n <- 5000
set.seed(4750)
u <- runif(n); v <- runif(n)
r <- sqrt(-2 * log(u))         # distance
z1 <- r * cos(2 * pi * v)      # angle 2 pi v
z2 <- r * sin(2 * pi * v)
round(c(mean = mean(z1), sd = sd(z1),
        cor = cor(z1, z2)), 3)

par(mar = c(5, 5, 1, 1), pty = "s")
plot(z1, z2, pch = 16, cex = .7, col = "#00336655", xlim = c(-4, 4), ylim = c(-4, 4), xlab = expression(z[1]), ylab = expression(z[2]), cex.lab = 1.7, cex.axis = 1.4)
i <- which(r > 2.4 & r < 2.6 & v > .08 & v < .14)[1]
arrows(0, 0, z1[i], z2[i], lwd = 6, col = orange, length = .15); aa <- seq(0, 2 * pi * v[i], length = 50); lines(1.2 * cos(aa), 1.2 * sin(aa), lwd = 5, col = gold); segments(0, 0, 3.9, 0, lwd = 3, lty = 2, col = orange)
text(z1[i] * .75 - .25, z2[i] * .75 + .5, "R", cex = 2, col = orange, font = 2)


# Example 3.8: Beta From Two Gammas -------------------------------------------

n <- 1000; a <- 3; b <- 2
set.seed(4750)
u <- rgamma(n, shape = a, rate = 1)
v <- rgamma(n, shape = b, rate = 1)
x <- u / (u + v)
q <- qbeta(ppoints(n), a, b)
qqplot(q, x)
abline(0, 1)

par(mar = c(5, 5, 1, 1))
qqplot(q, x, pch = 16, cex = .9, col = "#00336688", xlab = "Beta(3, 2) quantiles", ylab = "Sample", cex.lab = 1.6, cex.axis = 1.4); abline(0, 1, lwd = 4, col = orange)


# Example 3.9: Logarithmic Distribution, Version 2 ----------------------------

n <- 1000; theta <- 0.5
set.seed(4750); u <- runif(n); v <- runif(n)
x <- floor(1 + log(v) / log(1 - (1 - theta)^u))
k <- 1:7; p <- -1 / log(1 - theta) * theta^k / k     # the first 7 probabilities
se <- sqrt(p * (1 - p) / n)
round(rbind(p.hat = tabulate(x, nbins = 7) / n, p, se), 3)


# Example 3.10: A Sum (Convolution) -------------------------------------------

n <- 1000
nu <- 2
set.seed(4750)
X <- matrix(rnorm(n * nu), n, nu)^2        # matrix of squared normals
y <- rowSums(X)                            # sum across each row
round(rbind(sample = c(mean = mean(y), EY2 = mean(y^2)),
            theory = c(nu, 2 * nu + nu^2)), 3)


# Sum and Mixture, Draw by Draw -----------------------------------------------

set.seed(4750); M <- 5000; x1 <- rnorm(M, 20, 2); x2 <- rnorm(M, 35, 3); k <- 1 + (runif(M) > .5)
s <- x1 + x2; x <- ifelse(k == 1, x1, x2); br <- seq(0, 80, 1)
panel <- function(v, d, main, col, dens) {
  h <- hist(v[1:d], breaks = br, plot = FALSE)$counts / d
  plot(NULL, xlim = c(10, 70), ylim = c(0, if (d < 100) max(h, .1) * 1.12 else .17), xlab = "minutes", ylab = "", yaxt = "n", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.6, main = main)
  rect(br[-81], 0, br[-1], h, col = col, border = "white")
  if (d >= 100) lines(seq(10, 70, .1), dens(seq(10, 70, .1)), lwd = 5, col = navy) else points(v[d], 0, pch = 17, cex = 2.6, col = orange, xpd = NA)
}
for (d in c(1:8, 20, 100, 500, 5000)) {
  par(mfrow = c(1, 2), mar = c(5, 1, 3.5, 1))
  big <- d >= 20
  panel(s, d, if (d == M) sprintf("SUM: mean %.1f, sd %.1f, one bump", mean(s), sd(s)) else if (big) sprintf("SUM: %d days", d) else sprintf("SUM, day %d: %.1f + %.1f = %.1f", d, x1[d], x2[d], s[d]), sky, function(t) dnorm(t, 55, sqrt(13)))
  panel(x, d, if (d == M) sprintf("MIXTURE: mean %.1f, sd %.1f, two bumps", mean(x), sd(x)) else if (big) sprintf("MIXTURE: %d days", d) else sprintf("MIXTURE, day %d: coin says %s, %.1f", d, c("express", "local")[k[d]], x[d]), gold, function(t) .5 * dnorm(t, 20, 2) + .5 * dnorm(t, 35, 3))
}


# Three Lines That Look Alike -------------------------------------------------

n <- 10000; set.seed(4750); x1 <- rnorm(n, 20, 2); x2 <- rnorm(n, 35, 3)
k <- as.integer(runif(n) > 0.5)       # 0 or 1
s <- x1 + x2                          # sum
a <- 0.5 * x1 + 0.5 * x2              # average: still a sum
x <- k * x1 + (1 - k) * x2            # mixture: k switches between the two
round(sapply(list(s = s, a = a, x = x), function(v) c(mean = mean(v), sd = sd(v))), 2)

par(mfrow = c(1, 3), mar = c(2.5, 1, 2.6, 1))
for (j in 1:3) hist(list(s, a, x)[[j]], breaks = seq(5, 75, 1), col = c(sky, "grey80", gold)[j], border = "white", main = c("s: sum", "a: average", "x: mixture")[j], xlab = "", ylab = "", yaxt = "n", cex.axis = 1.6, cex.main = 2)


# Why the Mixture Varies So Much ----------------------------------------------

theta <- c(.5, .5); mu <- c(20, 35); sigma <- c(2, 3)
EX <- sum(theta * mu)
within <- sum(theta * sigma^2); between <- sum(theta * (mu - EX)^2)
c(EX = EX, within = within, between = between, sd = sqrt(within + between))


# Example 3.11: The Same With Gamma Variables ---------------------------------

n <- 1000; set.seed(4750)
x1 <- rgamma(n, 2, 2); x2 <- rgamma(n, 2, 4)
s <- x1 + x2                    # the convolution
u <- runif(n)
k <- as.integer(u > 0.5)        # vector of 0's and 1's
x <- k * x1 + (1 - k) * x2      # the mixture

par(mfrow = c(1, 2), mar = c(2.6, 1, 2.6, 1))
hist(s, prob = TRUE, breaks = seq(0, 9, .2), xlim = c(0, 5), ylim = c(0, 1.05), col = sky, border = "white", main = "Convolution S", xlab = "", ylab = "", yaxt = "n", cex.axis = 1.4, cex.main = 1.7)
hist(x, prob = TRUE, breaks = seq(0, 9, .2), xlim = c(0, 5), ylim = c(0, 1.05), col = gold, border = "white", main = "Mixture X", xlab = "", ylab = "", yaxt = "n", cex.axis = 1.4, cex.main = 1.7)
curve(.5 * dgamma(x, 2, 2) + .5 * dgamma(x, 2, 4), add = TRUE, lwd = 4, col = navy, n = 300)


# Example 3.13: Many Components Without a Loop --------------------------------

n <- 5000; p <- c(.1, .2, .2, .3, .2); lambda <- c(1, 1.5, 2, 2.5, 3)
set.seed(4750)
k <- sample(1:5, size = n, replace = TRUE, prob = p)      # n labels
rate <- lambda[k]                                         # n rates
x <- rgamma(n, shape = 3, rate = rate)                    # one value per rate
k[1:8]
rate[1:8]


# Example 3.14: The Density of the Mixture ------------------------------------

f <- function(x, lambda, theta) sum(dgamma(x, 3, lambda) * theta)     # at ONE point x
x0 <- seq(0, 8, length = 200)
y <- sapply(x0, f, lambda = lambda, theta = p)                        # along the grid
plot(x0, y, type = "l", ylim = c(0, .85), lwd = 3, ylab = "Density")
for (j in 1:5) lines(x0, dgamma(x0, 3, lambda[j]))

par(mar = c(4.5, 5, .5, 1))
hist(x, prob = TRUE, breaks = 80, col = "#FFCC0077", border = "white", xlim = c(0, 8), ylim = c(0, .85), main = "", xlab = "x", ylab = "Density", cex.lab = 1.5, cex.axis = 1.4)
for (j in 1:5) { lines(x0, dgamma(x0, 3, lambda[j]), lwd = 2, col = "grey45"); m <- 2 / lambda[j]; text(m + .12, dgamma(m, 3, lambda[j]) + .02, bquote(lambda == .(lambda[j])), adj = 0, cex = 1.2, col = "grey30") }
lines(x0, y, lwd = 6, col = navy)


# Example 3.15: A Poisson-Gamma Mixture ---------------------------------------

n <- 1000
r <- 4
beta <- 3
set.seed(4750)
lambda <- rgamma(n, r, beta)              # lambda is random
x <- rpois(n, lambda)                     # the mixture
negbin <- dnbinom(0:6, r, beta / (1 + beta))
se <- sqrt(negbin * (1 - negbin) / n)
round(rbind(mix = tabulate(x + 1, nbins = 7) / n, negbin, se), 3)


# Checking the Activity -------------------------------------------------------

n <- 10000; set.seed(4750); small <- runif(n) < 0.8
claim <- ifelse(small, rgamma(n, 2, 1), rgamma(n, 10, 0.5))   # 1: mixture
commute <- runif(n, 0, 10) + rnorm(n, 15, 2)                  # 2: sum
customers <- rpois(n, lambda = rgamma(n, 4, 0.5))             # 3: continuous mixture
grade <- 0.4 * rnorm(n, 75, 10) + 0.6 * rnorm(n, 70, 12)      # 4: weighted sum
X <- cbind(claim, commute, customers, grade)
round(rbind(by.hand = c(5.6, 20, 8, 72), mean = colMeans(X), sd = apply(X, 2, sd)), 2)

par(mfrow = c(1, 4), mar = c(2.8, 1, 2.8, 1))
for (j in 1:4) hist(X[, j], breaks = if (j == 3) seq(-.5, max(X[, 3]) + .5, 1) else 60, col = c(gold, sky, gold, sky)[j], border = "white", main = colnames(X)[j], xlab = "", ylab = "", yaxt = "n", cex.axis = 1.6, cex.main = 2.1)


# From a Round Cloud to an Ellipse --------------------------------------------

set.seed(4750); Z <- matrix(rnorm(1000), ncol = 2); Z <- scale(Z) %*% solve(chol(cor(Z))); Sigma <- matrix(c(1, .9, .9, 1), 2); Q <- chol(Sigma)
a <- seq(0, 2 * pi, length = 200); circ <- 2 * cbind(cos(a), sin(a)); q <- ifelse(Z[, 1] > 0, ifelse(Z[, 2] > 0, 1, 2), ifelse(Z[, 2] > 0, 3, 4))
frame <- function(b, d, main, mu = c(0, 0)) {              # X1 = Z1, X2 = b Z1 + d Z2
  A <- matrix(c(1, 0, b, d), 2); X <- sweep(Z %*% A, 2, mu, "+"); E <- sweep(circ %*% A, 2, mu, "+")
  par(mar = c(5, 5, 3.5, 1)); layout(matrix(1:2, 1), widths = c(1.25, 1))
  plot(X, pch = 16, cex = 1.2, col = adjustcolor(c(navy, orange, pink, gold)[q], .65), xlim = c(-4, 4), ylim = c(-3.5, 3.5), xlab = expression(x[1]), ylab = expression(x[2]), cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.55, main = main)
  abline(h = 0, v = 0, col = "grey70"); lines(E, lwd = 5, col = "black")
  par(mar = c(1, 1, 3.5, 1)); plot(NULL, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "", main = "The formula now", cex.main = 1.55)
  text(.02, .82, expression(x[1] == z[1]), adj = 0, cex = 2.1); text(.02, .64, bquote(x[2] == .(sprintf("%.2f", b)) * z[1] + .(sprintf("%.2f", d)) * z[2]), adj = 0, cex = 2.1)
  text(.02, .40, sprintf("sd of x2: %.2f", sd(X[, 2])), adj = 0, cex = 1.9, col = navy); text(.02, .24, sprintf("correlation: %.2f", cor(X)[1, 2]), adj = 0, cex = 1.9, col = orange)
}
frame(0, 1, "Start: independent standard normals")
for (d in seq(1, Q[2, 2], length = 5)[-1]) frame(0, d, "Step 1: compress z2, keep z1")
for (b in seq(0, .9, length = 8)[-1]) frame(b, Q[2, 2], "Step 2: add a multiple of z1 to x2")
frame(.9, Q[2, 2], "Done: sd 1 and 1, correlation 0.9")


# Example 3.16: Spectral Decomposition ----------------------------------------

rmvn.eigen <- function(n, mu, Sigma) {
  d <- length(mu)                                    # dimension
  ev <- eigen(Sigma, symmetric = TRUE); V <- ev$vectors
  R <- V %*% diag(sqrt(ev$values)) %*% t(V)          # square root of Sigma
  Z <- matrix(rnorm(n * d), nrow = n, ncol = d)
  Z %*% R + matrix(mu, n, d, byrow = TRUE)
}
mu <- c(0, 0); Sigma <- matrix(c(1, .9, .9, 1), nrow = 2, ncol = 2)
set.seed(4750); X <- rmvn.eigen(1000, mu, Sigma)
round(rbind(colMeans(X), cor(X)), 3)                 # means, then correlations


# Example 3.18: Choleski Factorization ----------------------------------------

rmvn.Choleski <- function(n, mu, Sigma) {
  d <- length(mu); Q <- chol(Sigma)                  # upper triangular factor
  Z <- matrix(rnorm(n * d), nrow = n, ncol = d)
  Z %*% Q + matrix(mu, n, d, byrow = TRUE)
}
y <- subset(iris, Species == "virginica")[, 1:4]     # four measurements
mu <- unname(colMeans(y)); Sigma <- unname(cov(y))
set.seed(4750); X <- rmvn.Choleski(200, mu, Sigma)
round(cbind(Sigma, cov(X)), 2)                       # left: target, right: sample


# Examples 3.17 and 3.19: SVD, and Which One Is Fastest? ----------------------

rmvn.svd <- function(n, mu, Sigma) {
  d <- length(mu); S <- svd(Sigma)
  R <- S$u %*% diag(sqrt(S$d)) %*% t(S$v)
  matrix(rnorm(n * d), nrow = n, ncol = d) %*% R + matrix(mu, n, d, byrow = TRUE)
}
n <- 100; d <- 30; N <- 2000; mu <- numeric(d)       # sample size, dimension, repeats
set.seed(100); Sigma <- cov(matrix(rnorm(n * d), n, d))
gen <- list(eigen = rmvn.eigen, svd = rmvn.svd, Choleski = rmvn.Choleski,
            mvrnorm = MASS::mvrnorm)
sapply(gen, function(g) system.time(for (i in 1:N) g(n, mu, Sigma))[["elapsed"]])


# Example 3.20: A Multivariate Normal Mixture ---------------------------------

library(MASS)                                        # for mvrnorm
loc.mix <- function(n, p, mu1, mu2, Sigma) {
  n1 <- rbinom(1, size = n, prob = p)                # how many from component 1
  x1 <- mvrnorm(n1, mu = mu1, Sigma)
  x2 <- mvrnorm(n - n1, mu = mu2, Sigma)
  rbind(x1, x2)[sample(1:n), ]                       # combine, then shuffle the rows
}
set.seed(4750); x <- loc.mix(1000, .5, rep(0, 4), 2:5, Sigma = diag(4))

par(mfrow = c(1, 4), mar = c(2.8, 1, 2.8, 1))
for (i in 1:4) { hist(x[, i], xlim = c(-4, 9), ylim = c(0, .3), freq = FALSE, breaks = seq(-5, 10, .5), col = gold, border = "white", main = paste("Variable", i), xlab = "", ylab = "", yaxt = "n", cex.axis = 1.6, cex.main = 2)
  curve(.5 * dnorm(x) + .5 * dnorm(x, i + 1), add = TRUE, lwd = 4, col = navy) }


# Example 3.21: Uniform on the Sphere -----------------------------------------

runif.sphere <- function(n, d) {
  M <- matrix(rnorm(n * d), n, d)
  L <- sqrt(rowSums(M^2))     # norms
  M / L                       # row / norm
}
set.seed(4750)
X <- runif.sphere(200, 2)
range(rowSums(X^2))

par(mfrow = c(1, 2), mar = c(1, 1, 3.5, 1), pty = "s"); set.seed(4750)
V <- matrix(runif(400, -1, 1), 200); V <- V / sqrt(rowSums(V^2)); a <- seq(0, 2 * pi, length = 200)
BG <- list(matrix(rnorm(1e5), ncol = 2), matrix(runif(1e5, -1, 1), ncol = 2))
for (j in 1:2) { W <- list(X, V)[[j]]; W2 <- BG[[j]]; plot(1.1 * cos(a), 1.1 * sin(a), type = "n", asp = 1, axes = FALSE, xlab = "", ylab = "", main = c("from normals", "from a square")[j], cex.main = 1.7)
  lines(cos(a), sin(a), col = "grey70"); an <- atan2(W2[, 2], W2[, 1]); an <- ifelse(an < -pi + pi / 24, an + 2 * pi, an); m <- seq(-pi, pi, length = 25)
  b <- table(cut(an, m + pi / 24)) / 50000 * 24; m <- m[-1]
  points(W, pch = 16, cex = 1.1, col = adjustcolor(c(navy, orange)[j], .6)); segments(0, 0, .55 * b * cos(m), .55 * b * sin(m), lwd = 9, col = c(sky, gold)[j], lend = 1) }


# Into the Package: CompStat 0.0.7 --------------------------------------------

# (not run on the slide)
# # remotes::install_github("mmadoliat/CompStat@main")
# library(CompStat)
# set.seed(4750)
# trip <- r_norm_mix(1000, p = c(.5, .5), mean = c(20, 35), sd = c(2, 3))     # Rider A
# X <- r_mvn(1000, mu = c(10, 20), Sigma = matrix(c(4, 2, 2, 5), 2), method = "chol")

