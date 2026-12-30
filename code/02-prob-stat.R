# MATH 4750 / MSSC 5750 Computational Statistics: Probability and<br>Statistics Review
# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/02-prob-stat.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 2: Probability and Statistics Review --------------------------------

navy <- "#003366"; gold <- "#FFCC00"; sky <- "#A7D5E8"; orange <- "#e36414"; pink <- "#F26BAA"


# Same Average, Same Risk? ----------------------------------------------------

set.seed(4752); k <- 20
A <- rbinom(k, sample(1:6, k, TRUE) + sample(1:6, k, TRUE), .5); B <- rbinom(k, 7, .5)
stack <- function(x) ave(x, x, FUN = seq_along) - 1
par(mar = c(5, 2, 3, 1))
plot(NULL, xlim = c(-.5, 8.5), ylim = c(-.5, 17.5), yaxt = "n", ylab = "", xlab = "dollars in one round", main = "20 rounds of each player", cex.lab = 1.6, cex.axis = 1.5, cex.main = 1.7)
points(B, stack(B), pch = 21, bg = sky, col = navy, cex = 3, lwd = 2); points(A, 9.5 + stack(A), pch = 21, bg = gold, col = navy, cex = 3, lwd = 2)
abline(h = 8.7, lty = 2, col = "grey60"); text(8.4, c(7.6, 16.6), c("Player B", "Player A"), cex = 1.7, font = 2, col = navy, adj = 1)


# Moments (Rizzo 2.1) ---------------------------------------------------------

set.seed(4750)
x <- rnorm(100000); y <- x^2                       # y is a function of x
c(cor = cor(x, y), P.y.over.4 = mean(y > 4), given.big.x = mean(y[abs(x) > 2] > 4))


# Check It by Simulation ------------------------------------------------------

m <- 100000
set.seed(4750)
N <- sample(1:6, m, replace = TRUE) + sample(1:6, m, replace = TRUE)     # stage 1
X <- rbinom(m, size = N, prob = 1/2)                                     # stage 2
c(mean = mean(X), var = var(X))

w       <- table(N) / m                  # how often each N occurs
within  <- tapply(X, N, var)             # Var(X | N = n) for n = 2, ..., 12
between <- tapply(X, N, mean)            # E[X | N = n]
c(within = sum(w * within), between = sum(w * (between - mean(X))^2))


# Two Stages, Two Sources of Variance -----------------------------------------

set.seed(4754); k <- 600
Nn <- sample(1:6, k, TRUE) + sample(1:6, k, TRUE); Xn <- rbinom(k, Nn, .5); jx <- Nn + runif(k, -.28, .28); jy <- Xn + runif(k, -.25, .25)
sc <- function(main, grey = FALSE, r = k) {
  par(mar = c(5, 5, 3.5, 1)); plot(NULL, xlim = c(1.5, 12.5), ylim = c(-.3, 10), xlab = "N, sum of the two dice", ylab = "X, number of heads", main = main, cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.5)
  points(jx[1:r], jy[1:r], pch = 21, bg = if (grey) "grey93" else gold, col = if (grey) "grey75" else navy, cex = 1.4) }
par(mfrow = c(1, 2))
for (r in c(1:4, 20, 100, 600)) {
  sc(if (r < 5) sprintf("Round %d: N = %d, then X = %d", r, Nn[r], Xn[r]) else sprintf("%d rounds", r), r = r)
  if (r < 5) points(jx[r], jy[r], pch = 21, bg = orange, col = navy, cex = 3)
  h <- table(factor(Xn[1:r], levels = 0:10)) / r
  barplot(h, horiz = TRUE, col = gold, border = "white", xlim = c(0, if (r < 20) 1 else .42), xlab = "proportion", ylab = "X", cex.lab = 1.5, cex.axis = 1.4, cex.names = 1.3, cex.main = 1.5, las = 1,
          main = if (r < 5) "X alone" else sprintf("X alone: variance %.2f", var(Xn[1:r])))
}
v <- rbind(within = c(1.75, 1.75, 1.75), between = c(0, 35 / 24, 0)); n <- 2:12
bars <- function(show, main) { par(mar = c(5, 5, 3.5, 1)); z <- v[, 1:2]; colnames(z) <- c("player B", "player A"); z <- z[, 2:1]
  barplot(z * show, col = c(sky, orange), border = NA, ylim = c(0, 4), ylab = "variance", main = main, cex.lab = 1.5, cex.axis = 1.4, cex.names = 1.6, cex.main = 1.5) }
sc("Inside a column: the coins, variance N/4", TRUE); segments(n, n / 2 - sqrt(n / 4), n, n / 2 + sqrt(n / 4), lwd = 9, col = "#0b76b3", lend = 1)
bars(c(1, 0), "On average 7/4 = 1.75"); text(.7, .9, "within", cex = 1.6)
sc("The column means N/2 move with the dice", TRUE); lines(n, n / 2, lwd = 3, col = orange); points(n, n / 2, pch = 19, cex = 1 + 9 * (6 - abs(n - 7)) / 36, col = orange)
bars(c(0, 1), "Their variance: (35/6)/4 = 1.46"); text(.7, .7, "between", cex = 1.6)
sc("Both sources together", TRUE); segments(n, n / 2 - sqrt(n / 4), n, n / 2 + sqrt(n / 4), lwd = 9, col = "#0b76b3", lend = 1); points(n, n / 2, pch = 19, cex = 1 + 9 * (6 - abs(n - 7)) / 36, col = orange)
bars(c(1, 1), "Player A: 1.75 + 1.46 = 3.21. Player B: 1.75"); text(.7, c(.9, 2.45), c("within", "between"), cex = 1.6)


# Checking the Activity: Exact and Simulated ----------------------------------

cond <- sapply(1:6, function(n) dbinom(0:6, size = n, prob = 1/2))   # one column per n
p.x <- rowMeans(cond)                    # every N has probability 1/6
set.seed(4750)
sim <- rbinom(100000, size = sample(1:6, 100000, replace = TRUE), prob = 1/2)
round(rbind(exact = p.x, simulated = table(sim) / 100000), 4)
E <- sum(0:6 * p.x)
rbind(exact = c(mean = E, var = sum((0:6 - E)^2 * p.x)),
      simulated = c(mean(sim), var(sim)))


# A Model to Copy: Normal With Random Mean and Variance -----------------------

mu <- 5; sig <- 2; df <- 3; set.seed(4750)
sims <- replicate(100, {                         # 100 samples of size 1000
  Y <- rnorm(1000, mean = mu, sd = sig)
  Z <- rchisq(1000, df)
  X <- rnorm(1000, mean = Y, sd = sqrt(Z))       # R wants the standard deviation
  c(mean = mean(X), var = var(X))
})
rbind(theory = c(mu, df + sig^2), average = rowMeans(sims),
      se = apply(sims, 1, sd) / sqrt(100))


# Four Letters for Every Distribution -----------------------------------------

par(mar = c(5, 1, 1, 1)); z <- seq(-3.2, 3.2, .01); set.seed(4750)
plot(z, dnorm(z), type = "n", xlab = "x", ylab = "", yaxt = "n", ylim = c(-.05, .44), cex.lab = 1.5, cex.axis = 1.4)
s <- z[z <= 1]; polygon(c(s, 1, -3.2), c(dnorm(s), 0, 0), col = sky, border = NA); lines(z, dnorm(z), lwd = 4, col = navy); abline(h = 0)
segments(1, 0, 1, dnorm(1), lwd = 5, col = orange); text(1.2, .25, "height: d", adj = 0, cex = 1.7, col = orange, font = 2)
text(-.5, .12, "area: p", cex = 1.7, col = navy, font = 2); points(1, 0, pch = 17, cex = 2.2); arrows(1.75, .1, 1.08, .012, lwd = 3, length = .12); text(1.8, .11, "location: q", cex = 1.7, font = 2, adj = 0)
rug(rnorm(40), lwd = 2, col = "grey40", side = 1, ticksize = .06, line = -.2); text(-3.2, .1, "points: r", cex = 1.7, font = 2, col = "grey30", adj = 0); arrows(-2.6, .08, -1.7, -.02, lwd = 3, length = .12, col = "grey30")


# Discrete Families (Rizzo 2.2) -----------------------------------------------

p <- 0.25; x <- 0:4
set.seed(4750)
rbind(formula = 1 - (1 - p)^(x + 1), pgeom = pgeom(x, p),
      simulated = colMeans(outer(rgeom(100000, p), x, "<=")))


# Where the Negative Binomial Comes From --------------------------------------

set.seed(4750)
r <- 4; beta <- 2; n <- 100000
lambda <- rgamma(n, r, rate = beta)
x <- rpois(n, lambda)
c(mean(x), var(x))

k <- 0:9; obs <- as.numeric(table(factor(x, levels = k))) / n; par(mar = c(5, 5, 1, 1))
barplot(rbind(obs, dnbinom(k, size = r, prob = beta / (1 + beta)), dpois(k, r / beta)), beside = TRUE, names.arg = k, col = c(gold, navy, "grey80"), border = NA,
        xlab = "x", ylab = "probability", ylim = c(0, .29), cex.lab = 1.5, cex.axis = 1.4, cex.names = 1.4,
        legend.text = c("simulated", "NegBin(4, 2/3)", "Poisson(2)"), args.legend = list(bty = "n", cex = 1.6, border = NA))


# Continuous Families (Rizzo 2.3) ---------------------------------------------

set.seed(4750); q <- c(.90, .95, .99)
z <- rnorm(100000); v <- rchisq(100000, df = 5)
rbind(simulated = quantile(z / sqrt(v / 5), q), qt = qt(q, df = 5))


# The Exponential Has No Memory (Examples 2.3 - 2.4) --------------------------

set.seed(4750)
x <- rexp(1000000, rate = 0.5); s <- 2; t <- 3
c(given.s = mean(x[x > s] > s + t), from.start = mean(x > t), exact = exp(-0.5 * 3))


# Multivariate Normal (Rizzo 2.4) ---------------------------------------------

rho <- 0.8; set.seed(4750)
x <- rnorm(5000)
y <- rho * x + sqrt(1 - rho^2) * rnorm(5000)
slice <- abs(x - 1) < 0.1        # x near 1
c(mean = mean(y[slice]), sd = sd(y[slice]))

par(mar = c(5, 5, 1, 1))
plot(x, y, pch = 16, col = ifelse(slice, orange, "#00336630"), cex = ifelse(slice, 1.2, .8), xlab = "x", ylab = "y", xlim = c(-3.5, 3.5), ylim = c(-3.5, 3.5), cex.lab = 1.5, cex.axis = 1.4)
abline(0, rho, lwd = 4, col = gold)


# Limit Theorems (Rizzo 2.5) --------------------------------------------------

set.seed(4755); n <- 10000; cl <- c(navy, orange, pink, "#0b76b3", "#6a4c93"); run <- function(f) apply(replicate(5, f(n)), 2, cumsum) / 1:n
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
matplot(run(rexp), type = "l", lty = 1, lwd = 2.5, log = "x", col = cl, ylim = c(-1, 3), xlab = "n", ylab = "mean of n values", main = "Exponential(1): five running means settle at 1", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.6); abline(h = 1, lty = 2, lwd = 2)
matplot(run(rcauchy), type = "l", lty = 1, lwd = 2.5, log = "x", col = cl, ylim = c(-8, 8), xlab = "n", ylab = "", main = "Cauchy: they never settle", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.6); abline(h = 0, lty = 2, lwd = 2)


# The Central Limit Theorem at Work -------------------------------------------

set.seed(4750); ns <- c(1, 2, 3, 5, 10, 20, 30, 50, 100, 200)
up <- pgamma(ns + 1.645 * sqrt(ns), ns, lower.tail = FALSE); lo <- pgamma(pmax(ns - 1.645 * sqrt(ns), 0), ns)
par(mfrow = c(1, 2))
for (i in seq_along(ns)) {
  n <- ns[i]; Z <- (rgamma(40000, n) - n) / sqrt(n); par(mar = c(5, 1, 3.5, 1))
  hist(Z[abs(Z) < 4], breaks = seq(-4, 4, .2), freq = FALSE, col = gold, border = "white", xlim = c(-4, 4), ylim = c(0, 1), xlab = expression(Z[n]), ylab = "", yaxt = "n", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.6,
       main = sprintf("Means of n = %d exponential values", n))
  curve(dnorm(x), add = TRUE, lwd = 4, col = navy)
  par(mar = c(5, 5, 3.5, 1)); plot(NULL, xlim = c(1, 200), ylim = c(0, .1), log = "x", xlab = "n (log scale)", ylab = "tail probability", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.6,
       main = sprintf("Right tail %.3f, left tail %.3f", up[i], lo[i]))
  abline(h = .05, lty = 2, lwd = 3, col = "grey50"); lines(ns[1:i], up[1:i], type = "b", pch = 19, cex = 1.8, lwd = 3, col = orange); lines(ns[1:i], lo[1:i], type = "b", pch = 15, cex = 1.8, lwd = 3, col = "#0b76b3")
  text(c(1, 14), c(.084, .012), c("right tail, above 1.645", "left tail, below -1.645"), adj = 0, cex = 1.5, col = c(orange, "#0b76b3"))
}


# The Empirical CDF and Quantiles (Rizzo 2.6) ---------------------------------

set.seed(4750); x <- rnorm(25)
c(Fn = mean(x <= 1), F = pnorm(1))
q <- c(.1, .5)
rbind(type7 = quantile(x, q),
      type1 = quantile(x, q, type = 1))

par(mar = c(5, 5, 3, 1)); plot(ecdf(x), main = "25 normal values", xlab = "x", ylab = "proportion at or below x", col = navy, lwd = 4, cex = 1.2, xlim = c(-3, 3), cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.6)
curve(pnorm(x), add = TRUE, lwd = 4, col = orange); legend("topleft", c("ecdf", "true cdf"), col = c(navy, orange), lwd = 4, bty = "n", cex = 1.5)


# Three Numbers for Every Estimator: Bias, se, MSE ----------------------------

mc_summary <- function(estimates, truth) {
  c(mean = mean(estimates), bias = mean(estimates) - truth,
    se = sd(estimates), mse = mean((estimates - truth)^2))
}
set.seed(4750); n <- 10; sigma2 <- 4
S2 <- replicate(50000, var(rnorm(n, sd = 2)))                      # divisor n - 1
rbind(S2 = mc_summary(S2, sigma2), sigma2.hat = mc_summary((n - 1) / n * S2, sigma2))


# Maximum Likelihood in One Slide (Examples 2.5 - 2.6) ------------------------

lambda <- 0.5; eta <- 3
set.seed(4750)
x <- eta + rexp(50, rate = lambda)
rbind(truth = c(eta = eta, lambda = lambda, median = eta + log(2) / lambda),
      MLE = c(min(x), 1 / (mean(x) - min(x)), min(x) + (mean(x) - min(x)) * log(2)))


# Bayes' Theorem in One Slide (Rizzo 2.7) -------------------------------------

set.seed(4750); m <- 1000000
phishing <- runif(m) < 0.01
flagged <- runif(m) < ifelse(phishing, 0.95, 0.04)
mean(phishing[flagged])                         # conditioning = keep the flagged ones


# Markov Chains: Example 2.7 --------------------------------------------------

alpha <- 0.1
P <- matrix(alpha, 4, 4); diag(P) <- 1 - 3 * alpha       # rows sum to 1
P2 <- P %*% P; P4 <- P2 %*% P2; P8 <- P4 %*% P4; P16 <- P8 %*% P8
round(rbind(step.1 = P[1, ], step.2 = P2[1, ], step.8 = P8[1, ], step.16 = P16[1, ]), 4)


# Simulate the Chain ----------------------------------------------------------

markov_chain <- function(n, P, init = 1) {
  x <- numeric(n); x[1] <- init
  for (t in 2:n) x[t] <- sample(nrow(P), 1, prob = P[x[t - 1], ])    # row x[t-1] of P
  x
}
set.seed(4750); chain <- markov_chain(20000, P)
table(chain) / 20000

par(mar = c(4, 6, 2.2, 1)); k <- 1:80
plot(k, chain[k], type = "s", lwd = 3, col = navy, ylim = c(.7, 4.3), yaxt = "n", ylab = "", xlab = "step t", main = "The first 80 steps", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.5)
points(k, chain[k], pch = 21, bg = gold, cex = 1.4); axis(2, 1:4, c("A", "C", "G", "T"), las = 1, cex.axis = 1.5)


# Example 2.8: Random Walk ----------------------------------------------------

set.seed(4750); w <- apply(matrix(sample(c(-1, 1), 1000 * 30, TRUE), 1000), 2, cumsum); t <- 1:1000
par(mar = c(4.5, 4.5, 1, 1)); matplot(w, type = "l", lty = 1, lwd = 1.5, col = c(navy, "#0b76b3", sky, "grey60", gold), xlab = "t", ylab = "position", ylim = c(-75, 90), cex.lab = 1.5, cex.axis = 1.4)
lines(t, 2 * sqrt(t), lwd = 5, col = orange); lines(t, -2 * sqrt(t), lwd = 5, col = orange)

set.seed(4750)                       # 100,000 walks with 20 steps
S <- colSums(matrix(sample(c(-1, 1), 20 * 100000, replace = TRUE), nrow = 20))
c(P.at.0 = mean(S == 0), formula = choose(20, 10) / 2^20, sd = sd(S), sqrt.t = sqrt(20))


# Into the Package: CompStat 0.0.2 --------------------------------------------

# (not run on the slide)
# # remotes::install_github("mmadoliat/CompStat@main")
# library(CompStat)
# P <- rbind(sunny = c(0.8, 0.2), rainy = c(0.4, 0.6))
# stationary(P)
# set.seed(4750)
# table(markov_chain(10000, P, init = 2)) / 10000

