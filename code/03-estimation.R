# MATH 4750 / MSSC 5750 Computational Statistics: Point Estimation:<br>MOM, MLE and Bayes
# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/03-estimation.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 3: Point Estimation -------------------------------------------------

navy <- "#003366"; gold <- "#FFCC00"; sky <- "#A7D5E8"; orange <- "#e36414"; pink <- "#F26BAA"


# How Many Taxis Are There? ---------------------------------------------------

taxi <- c(14, 57, 92, 23, 71)

par(mar = c(4, 1, .5, 1)); plot(NULL, xlim = c(0, 200), ylim = c(0, 1.2), yaxt = "n", ylab = "", xlab = "taxi number", cex.lab = 1.5, cex.axis = 1.5, bty = "n")
rect(taxi - 4, .25, taxi + 4, .95, col = gold, border = navy, lwd = 2); text(taxi, .6, taxi, cex = 1.6, font = 2); segments(taxi, 0, taxi, .25, lwd = 2, col = navy); text(170, .6, "N = ?", cex = 2, font = 2, col = orange)


# One Unknown Parameter -------------------------------------------------------

c(mean = mean(taxi), N.mom = 2 * mean(taxi) - 1)


# Two Unknown Parameters ------------------------------------------------------

set.seed(4750); x <- rgamma(200, shape = 3, rate = 2)       # r = 3, lambda = 2
gamma_mom <- function(x) {
  s2u <- mean(x^2) - mean(x)^2
  c(shape = mean(x)^2 / s2u, rate = mean(x) / s2u)
}
gamma_mom(x)


# Every Observation Updates the Likelihood ------------------------------------

set.seed(4842); shots <- rbinom(100, 1, 0.7); p <- seq(0, 1, .002)
ll <- function(k) { h <- sum(shots[seq_len(k)]); v <- h * log(pmax(p, 1e-300)) + (k - h) * log(pmax(1 - p, 1e-300)); exp(v - max(v)) }
steps <- c(0:8, 10, 15, 20, 30, 50, 100); par(mfrow = c(1, 2)); prev <- 0
for (k in steps) {
  new <- if (k == 0) integer(0) else shots[(prev + 1):k]; h <- sum(shots[seq_len(k)]); par(mar = c(5, 5, 3.5, 1))
  fac <- p^sum(new) * (1 - p)^sum(1 - new); fac <- fac / max(fac)
  plot(p, fac, type = "l", lwd = 5, col = orange, ylim = c(0, 1.05), xlab = "p", ylab = "factor (max = 1)", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.5,
       main = if (k == 0) "Before the first shot: no factor yet" else if (length(new) == 1) sprintf("Shot %d: %s", k, if (new == 1) "HIT, factor p" else "MISS, factor 1 - p") else sprintf("Shots %d to %d: %d hits", prev + 1, k, sum(new)))
  plot(p, ll(k), type = "l", lwd = 5, col = navy, ylim = c(0, 1.05), xlab = "p", ylab = "likelihood (max = 1)", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.5,
       main = if (k == 0) "No data: every p is equally good" else sprintf("Hits: %d of %d. MLE = %.2f", h, k, h / k))
  if (k > 0) { lines(p, ll(prev), lwd = 3, lty = 2, col = "grey60"); abline(v = h / k, lwd = 3, col = gold) }
  prev <- k
}


# Log-Likelihood --------------------------------------------------------------

set.seed(4750); y <- rnorm(1000, mean = 5)
c(L = prod(dnorm(y, mean = 5)), log.L = sum(dnorm(y, mean = 5, log = TRUE)))


# Two Curves, One Maximum -----------------------------------------------------

set.seed(4750); x10 <- rnorm(10, mean = 5)
Like    <- function(mu, data) prod(dnorm(data, mean = mu))
logLike <- function(mu, data) sum(dnorm(data, mean = mu, log = TRUE))
ctrl <- list(fnscale = -1)                        # -1: maximize, not minimize
max.L    <- optim(1, Like,    data = x10, method = "BFGS", control = ctrl)$par
max.logL <- optim(1, logLike, data = x10, method = "BFGS", control = ctrl)$par
c(start = 1, max.L = max.L, max.logL = max.logL, xbar = mean(x10))

par(mfrow = c(1, 2), mar = c(4.5, 5, .5, 1)); mus <- seq(0, 10, length = 200)
plot(mus, sapply(mus, Like, data = x10), type = "l", lwd = 4, col = navy, xlab = expression(mu), ylab = expression(L(mu)), cex.lab = 1.6, cex.axis = 1.4); abline(v = max.L, col = orange, lwd = 4); abline(v = mean(x10), lty = 2, lwd = 2)
plot(mus, sapply(mus, logLike, data = x10), type = "l", lwd = 4, col = navy, xlab = expression(mu), ylab = expression(l(mu)), cex.lab = 1.6, cex.axis = 1.4); abline(v = max.logL, col = orange, lwd = 4); abline(v = mean(x10), lty = 2, lwd = 2)


# When Calculus Fails: The Taxis Again ----------------------------------------

N <- 60:200; L <- ifelse(N >= max(taxi), (N / max(taxi))^-5, 0); par(mar = c(5, 5, 3, 1))
plot(N, L, type = "h", lwd = 4, col = ifelse(N == 92, orange, navy), xlab = "N", ylab = "likelihood (max = 1)", main = "Likelihood of N for the five taxis", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.5)
points(2 * mean(taxi) - 1, 0, pch = 17, cex = 2.6, col = pink); text(104, .97, "MLE = 92", cex = 1.6, col = orange, font = 2, adj = 0); text(120, .72, "triangle: MOM = 101.8", cex = 1.5, adj = 0)


# Numerical MLE: The Gamma Distribution ---------------------------------------

nll <- function(theta, x) -sum(dgamma(x, shape = theta[1], rate = theta[2], log = TRUE))
fit <- optim(gamma_mom(x), nll, x = x, method = "L-BFGS-B", lower = c(1e-6, 1e-6),
             hessian = TRUE)
rbind(MOM = gamma_mom(x), MLE = fit$par, se = sqrt(diag(solve(fit$hessian))))


# MOM or MLE? Let the Simulation Decide ---------------------------------------

set.seed(4750); low <- c(1e-6, 1e-6)
est <- t(replicate(2000, {                     # 2000 samples of size 50
  x <- rgamma(50, shape = 3, rate = 2); mom <- gamma_mom(x)
  mle <- optim(mom, nll, x = x, method = "L-BFGS-B", lower = low)$par
  c(MOM = mom[["shape"]], MLE = mle[["shape"]])
}))
rbind(bias = colMeans(est) - 3, se = apply(est, 2, sd), mse = colMeans((est - 3)^2))

par(mar = c(4.5, 6, .5, 1)); boxplot(est[, 2:1], horizontal = TRUE, col = c(sky, gold), las = 1, xlab = "estimate of r (true value 3)", cex.lab = 1.5, cex.axis = 1.5, lwd = 2); abline(v = 3, lwd = 4, lty = 2, col = orange)


# Bayesian Methods ------------------------------------------------------------

p <- seq(0.0005, 0.9995, by = 0.001)                 # a grid of possible values of p
prior <- dbeta(p, 2, 2)
like <- dbinom(7, size = 10, prob = p)
post <- like * prior / sum(like * prior)             # the sum plays the role of m(x)
c(posterior.mean = sum(p * post), P.p.above.half = sum(post[p > 0.5]))


# Example: The Binomial Bayes Estimator ---------------------------------------

binom_bayes <- function(y, n, alpha = 1, beta = 1, level = 0.95) {
  a <- alpha + y; b <- beta + n - y                  # posterior Beta(a, b)
  c(mean = a / (a + b), var = a * b / ((a + b)^2 * (a + b + 1)),
    lower = qbeta((1 - level) / 2, a, b), upper = qbeta((1 + level) / 2, a, b))
}
binom_bayes(7, 10, 2, 2)


# Two People, Two Priors, the Same Data ---------------------------------------

set.seed(4842); s <- rbinom(1000, 1, .7); p <- seq(0, 1, .002); pr <- rbind(c(2, 8), c(8, 2))
for (k in c(0, 1, 2, 3, 5, 10, 20, 50, 100, 300, 1000)) {
  h <- sum(s[seq_len(k)]); A <- pr[, 1] + h; B <- pr[, 2] + k - h; d <- sapply(1:2, function(j) dbeta(p, A[j], B[j])); par(mar = c(5, 1, 3.5, 1))
  matplot(p, d / max(d), type = "l", lty = 1, lwd = 6, col = c(pink, "#0b76b3"), ylim = c(0, 1.5), xlab = "p, probability of a hit", ylab = "", yaxt = "n", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.6,
          main = if (k == 0) "Before any data: they disagree completely" else sprintf("Hits: %d of %d. Posterior means %.2f and %.2f, apart by %.3f", h, k, A[1] / (A[1] + B[1]), A[2] / (A[2] + B[2]), diff(A / (A + B))))
  if (k > 0) abline(v = h / k, lwd = 3, lty = 2, col = navy)
  legend("topleft", c("Pessimist, prior Beta(2, 8)", "Optimist, prior Beta(8, 2)", "MLE"), col = c(pink, "#0b76b3", navy), lty = c(1, 1, 2), lwd = 5, bty = "n", cex = 1.5)
}


# The Bias-Variance Trade-off -------------------------------------------------

p <- seq(0, 1, length = 501); n <- 20
a <- b <- 2; w <- n / (a + b + n)
v <- p * (1 - p) / n     # MSE of the MLE
bias <- (1 - w) * (a / (a + b) - p)
mse.b <- w^2 * v + bias^2
range(p[mse.b < v])      # Bayes better

par(mar = c(5, 5, 3, 1)); matplot(p, cbind(v, mse.b, w^2 * v), type = "l", lty = c(1, 1, 3), lwd = c(5, 5, 4), col = c(navy, orange, orange), xlab = "true p", ylab = "MSE", ylim = c(0, .018), main = "n = 20, prior Beta(2, 2)", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.6)
legend("top", c("MLE x/n", "Bayes", "variance part of Bayes"), col = c(navy, orange, orange), lty = c(1, 1, 3), lwd = 5, bty = "n", cex = 1.5)


# Checking the Activity: 20,000 Rounds ----------------------------------------

taxi_est <- function(x) {
  N <- max(20, x):200
  c(MOM = 2 * mean(x) - 1, MLE = max(x), Bayes = sum(N * N^-4) / sum(N^-4))
}
set.seed(4750); N.true <- sample(20:200, 20000, replace = TRUE)
err <- t(sapply(N.true, function(N) taxi_est(sample(1:N, 4, replace = TRUE)) - N))
rbind(bias = colMeans(err), se = apply(err, 2, sd), rmse = sqrt(colMeans(err^2)),
      closest = tabulate(apply(abs(err), 1, which.min), 3) / 20000)


# Into the Package: CompStat 0.0.3 --------------------------------------------

# (not run on the slide)
# # remotes::install_github("mmadoliat/CompStat@main")
# library(CompStat)
# set.seed(4750)
# x <- rgamma(200, shape = 3, rate = 2)
# gamma_mle(x)
# binom_bayes(14, 20, alpha = 2, beta = 2)$interval

