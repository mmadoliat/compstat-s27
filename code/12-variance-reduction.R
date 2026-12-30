# MATH 4750 / MSSC 5750 Computational Statistics: Variance Reduction
# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/12-variance-reduction.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 12: Variance Reduction ----------------------------------------------

navy <- "#003366"; gold <- "#FFCC00"; sky <- "#A7D5E8"; orange <- "#e36414"; grey <- "#E0E0E0"


# A Simulator That Needs One Hour per Run -------------------------------------

damage <- function(u) 8 * u^3; uu <- seq(0, 1, .01)
par(mfrow = c(1, 1), mar = c(5, 5.5, 3.5, 1), pty = "m")
plot(uu, damage(uu), type = "l", lwd = 5, col = navy, xlab = "storm strength u", ylab = "damage g(u)", cex.lab = 1.7, cex.axis = 1.4, cex.main = 1.8, main = "One pair of Plan B")
v <- c(.2, .8); segments(v, 0, v, damage(v), lwd = 4, col = c(orange, gold)); points(v, damage(v), pch = 21, cex = 3, lwd = 2, col = navy, bg = c(orange, gold))
text(v, damage(v), c("u = 0.2", "1 - u = 0.8"), pos = c(3, 2), offset = 1.2, cex = 1.7)


# Plan A Against Plan B -------------------------------------------------------

g <- function(u) 8 * u^3
set.seed(4750)
plan.A <- replicate(5000, mean(g(runif(1000))))
plan.B <- replicate(5000, { u <- runif(500); mean(c(g(u), g(1 - u))) })
c(sd.A = sd(plan.A), sd.B = sd(plan.B),
  percent.reduction = 100 * (var(plan.A) - var(plan.B)) / var(plan.A))

par(mfrow = c(1, 2), mar = c(4.5, 1, 2.5, 1), pty = "m"); br <- seq(1.6, 2.4, .02)
hist(plan.A, breaks = br, col = sky, border = "white", ylim = c(0, 1050), yaxt = "n", ylab = "", xlab = "estimate", main = "Plan A: 1000 independent values", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.6)
hist(plan.B, breaks = br, col = gold, border = "white", ylim = c(0, 1050), yaxt = "n", ylab = "", xlab = "estimate", main = "Plan B: 500 pairs", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.6)


# Pairs Move in Opposite Directions -------------------------------------------

set.seed(4756); K <- 500; u <- runif(K); v <- runif(2 * K)
pair <- (g(u) + g(1 - u)) / 2; anti <- cumsum(pair) / 1:K; simple <- (cumsum(g(v)) / 1:(2 * K))[2 * (1:K)]
par(mfrow = c(1, 2))
for (j in c(1:8, 15, 30, 60, 120, 250, 500)) {
  par(mar = c(5, 5, 3.5, 1))
  plot(uu, g(uu), type = "l", lwd = 4, col = "grey60", xlab = "u", ylab = "g(u)", xlim = c(-.1, 1.1), ylim = c(-.2, 8.2), cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.5,
       main = sprintf("Pair %d: %.2f and %.2f, mean %.2f", j, g(u[j]), g(1 - u[j]), pair[j]))
  abline(h = 2, lwd = 3, lty = 2, col = navy)
  segments(c(u[j], 1 - u[j]), 2, c(u[j], 1 - u[j]), g(c(u[j], 1 - u[j])), lwd = 4, col = c(orange, gold))
  points(c(u[j], 1 - u[j]), g(c(u[j], 1 - u[j])), pch = 21, cex = 3, lwd = 2, col = navy, bg = c(orange, gold))
  text(c(u[j], 1 - u[j]), g(c(u[j], 1 - u[j])) + .3, c("u", "1-u"), pos = if (u[j] < .5) c(2, 4) else c(4, 2), offset = .9, cex = 1.6)
  points(.5, pair[j], pch = 18, cex = 3.4, col = navy)
  plot(NULL, xlim = c(2, 2 * K), ylim = c(0, 4.5), log = "x", xlab = "evaluations of g (log scale)", ylab = "estimate", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.5,
       main = sprintf("After %d evaluations: simple %.2f, pairs %.2f", 2 * j, simple[j], anti[j]))
  abline(h = 2, lwd = 3, lty = 2, col = navy)
  lines(2 * (1:j), simple[1:j], lwd = 4, col = "#5BA7C7"); lines(2 * (1:j), anti[1:j], lwd = 4, col = orange)
  points(2 * j, simple[j], pch = 19, cex = 2, col = "#5BA7C7"); points(2 * j, anti[j], pch = 19, cex = 2, col = orange)
  legend("topright", c("simple", "antithetic pairs"), col = c("#5BA7C7", orange), lwd = 5, bty = "n", cex = 1.5)
}


# When It Helps and When It Hurts ---------------------------------------------

fs <- list("8u^3" = function(u) 8 * u^3, "I(u > 0.7)" = function(u) as.numeric(u > .7), "sin(2 pi u)" = function(u) sin(2 * pi * u), "(u - 0.5)^2" = function(u) (u - .5)^2)
u5 <- (1:1e5 - .5) / 1e5; rho <- sapply(fs, function(f) cor(f(u5), f(1 - u5)))
par(mfrow = c(1, 4), mar = c(5, 3, 3.5, 1), pty = "m")
for (k in 1:4) { plot(uu, fs[[k]](uu), type = "l", lwd = 5, col = navy, xlab = "u", ylab = "", cex.lab = 1.9, cex.axis = 1.6, cex.main = 2.1, main = names(fs)[k])
  lines(uu, fs[[k]](1 - uu), lwd = 5, lty = 3, col = orange) }

round(rbind(correlation = rho, percent.reduction = -100 * rho), 2)


# Antithetic Estimate With a Standard Error -----------------------------------

mc_antithetic <- function(g, a, b, m = 10000) {
  u <- runif(m / 2, a, b)
  y <- (b - a) * (g(u) + g(a + b - u)) / 2          # one value per pair
  list(estimate = mean(y), se = sd(y) / sqrt(m / 2))
}
set.seed(4750)
unlist(mc_antithetic(g, 0, 1, m = 1000))


# Example 6.6: The Code -------------------------------------------------------

MC.Phi <- function(x, R = 10000, antithetic = TRUE) {
  u <- runif(R / 2)
  if (!antithetic) v <- runif(R / 2) else v <- 1 - u
  u <- c(u, v); cdf <- numeric(length(x))
  for (i in 1:length(x))
    cdf[i] <- mean(x[i] * exp(-(u * x[i])^2 / 2)) / sqrt(2 * pi) + 0.5
  cdf
}

x <- seq(.1, 2.5, length = 5)
set.seed(123); MC1 <- MC.Phi(x, anti = FALSE)
set.seed(123); MC2 <- MC.Phi(x)
print(round(rbind(x, MC1, MC2, Phi = pnorm(x)), 5), digits = 5)


# Example 6.6: How Much Did We Save? ------------------------------------------

m <- 1000; x <- 1.95
MC1 <- MC2 <- numeric(m)
set.seed(4750)
for (i in 1:m) {
  MC1[i] <- MC.Phi(x, R = 1000, anti = FALSE)
  MC2[i] <- MC.Phi(x, R = 1000)
}
round(c(sd.simple = sd(MC1), sd.antithetic = sd(MC2),
        percent.reduction = 100 * (var(MC1) - var(MC2)) / var(MC1)), 5)


# Correct What You Can See ----------------------------------------------------

set.seed(4754)
U <- runif(10)
c(mean.U = mean(U), mean.expU = mean(exp(U)))

par(mfrow = c(1, 1), mar = c(5, 5.5, 3.5, 1), pty = "m")
plot(uu, exp(uu), type = "l", lwd = 4, col = "grey60", xlab = "u", ylab = expression(e^u), cex.lab = 1.7, cex.axis = 1.4, cex.main = 1.8, main = "Ten points and their mean")
points(U, exp(U), pch = 21, bg = "grey85", col = "grey50", cex = 2.2); abline(v = .5, lty = 2, lwd = 3, col = navy)
b <- 12 * (1 - (exp(1) - 1) / 2); arrows(mean(U), mean(exp(U)), .5, mean(exp(U)) + b * (.5 - mean(U)), lwd = 5, col = orange, length = .15)
points(mean(U), mean(exp(U)), pch = 21, bg = sky, col = navy, cex = 3.4, lwd = 2)


# Every Sample Gets Its Own Correction ----------------------------------------

set.seed(4751); N <- 1000; ge <- function(u) exp(u); S <- matrix(runif(10 * N), 10)
fbar <- colMeans(S); gbar <- colMeans(ge(S)); cc <- 12 - 6 * (exp(1) - 1); corr <- gbar + cc * (.5 - fbar); th <- exp(1) - 1
par(mfrow = c(1, 2)); br <- seq(1, 2.5, .025)
for (s in c(1:12, 50, 200, 1000)) {
  par(mar = c(5, 5, 3.5, 1))
  plot(uu, ge(uu), type = "l", lwd = 4, col = "grey60", xlab = "u", ylab = "g(u)", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.5,
       main = sprintf("Sample %d: mean of u is %.2f, move %s", s, fbar[s], if (fbar[s] < .5) "up" else "down"))
  abline(v = .5, lty = 2, lwd = 3, col = navy); points(S[, s], ge(S[, s]), pch = 21, bg = "grey85", col = "grey50", cex = 2)
  arrows(fbar[s], gbar[s], .5, corr[s], lwd = 5, col = orange, length = .15)
  points(fbar[s], gbar[s], pch = 21, cex = 3, lwd = 2, bg = sky, col = navy); points(.5, corr[s], pch = 23, cex = 3, lwd = 2, bg = gold, col = navy)
  if (s <= 12) {
    plot(NULL, xlim = c(1.3, 2.2), ylim = c(12.5, .5), xlab = "estimate", ylab = "sample", las = 1, cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.5, main = sprintf("%.3f is corrected to %.3f", gbar[s], corr[s]))
    abline(v = th, lty = 2, lwd = 3, col = navy); segments(gbar[1:s], 1:s, corr[1:s], 1:s, lwd = 3, col = orange)
    points(gbar[1:s], 1:s, pch = 21, cex = 2.6, lwd = 2, bg = sky, col = navy); points(corr[1:s], 1:s, pch = 23, cex = 2.6, lwd = 2, bg = gold, col = navy)
  } else {
    hist(corr[1:s], breaks = br, col = gold, border = "white", xlim = c(1.3, 2.2), xlab = "estimate", ylab = "", yaxt = "n", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.5, main = sprintf("%d samples: sd %.3f simple, %.3f corrected", s, sd(gbar[1:s]), sd(corr[1:s])))
    hist(gbar[1:s], breaks = br, col = "#5BA7C799", border = "white", add = TRUE); abline(v = th, lty = 2, lwd = 3, col = navy)
  }
}


# Example 6.7: Simulation -----------------------------------------------------

m <- 10000
a <- -12 + 6 * (exp(1) - 1)                   # the optimal c*
set.seed(4750)
U <- runif(m)
T1 <- exp(U)                                  # simple MC
T2 <- exp(U) + a * (U - 1/2)                  # controlled
c(T1 = mean(T1), T2 = mean(T2), exact = exp(1) - 1)
round(c(var.T1 = var(T1), var.T2 = var(T2),
        percent.reduction = 100 * (var(T1) - var(T2)) / var(T1)), 5)


# Checking the Activity -------------------------------------------------------

one.round <- function() {
  u <- runif(4); v <- c(u[1:2], 1 - u[1:2])
  c(S = mean(u^2), A = mean(v^2), C = mean(u^2) - (mean(u) - 0.5))
}
set.seed(4750); rounds <- replicate(10000, one.round())
rbind(mean = rowMeans(rounds), sd = apply(rounds, 1, sd),
      percent.reduction = 100 * (1 - apply(rounds, 1, var) / var(rounds["S", ])))

par(mfrow = c(1, 3), mar = c(4.5, 1, 3, 1), pty = "m"); lab <- c("S: simple", "A: antithetic", "C: control variate")
for (k in 1:3) { hist(rounds[k, ], breaks = seq(-.05, 1.05, .02), xlim = c(0, .85), ylim = c(0, 2300), col = c(sky, gold, orange)[k], border = "white", yaxt = "n", ylab = "", xlab = "estimate", main = lab[k], cex.lab = 1.7, cex.axis = 1.6, cex.main = 2)
  abline(v = 1/3, lwd = 3, lty = 2, col = navy) }


# Example 6.8: Estimate c^ From a Pilot Sample --------------------------------

f <- function(u) exp(-.5) / (1 + u^2)
g <- function(u) exp(-u) / (1 + u^2)
set.seed(510)                                 # needed later
u <- runif(10000)                             # pilot sample
B <- f(u); A <- g(u)
a <- -cov(A, B) / var(B)                      # estimate of c*
m <- 100000; u <- runif(m)                    # new, larger sample
T1 <- g(u)
T2 <- T1 + a * (f(u) - exp(-.5) * pi / 4)
c(cor = cor(A, B), c.star = a, T1 = mean(T1), T2 = mean(T2),
  reduction = 100 * (var(T1) - var(T2)) / var(T1))


# Example 6.9: The Same Thing With lm() ---------------------------------------

set.seed(510); u <- runif(10000)
mu <- exp(-.5) * pi / 4
L <- lm(g(u) ~ f(u))
c(c.star = -L$coeff[[2]],
  theta.hat = sum(L$coeff * c(1, mu)),
  R2 = summary(L)$r.squared)

par(mfrow = c(1, 1), mar = c(5, 5.5, 3.5, 1), pty = "m"); i <- 1:400
plot(f(u[i]), g(u[i]), pch = 21, bg = "#A7D5E888", col = "#00336655", cex = 1.6, xlab = "control variate f(u)", ylab = "g(u)", cex.lab = 1.7, cex.axis = 1.4, cex.main = 1.8, main = "The estimate is the line at mu")
abline(L, lwd = 5, col = orange); th <- sum(L$coeff * c(1, mu)); segments(mu, 0, mu, th, lwd = 3, lty = 2, col = navy); segments(0, th, mu, th, lwd = 3, lty = 2, col = navy)
points(mu, th, pch = 23, cex = 3.4, lwd = 2, bg = gold, col = navy); text(mu, .22, "mu", pos = 4, cex = 1.8, col = navy); text(.35, th, "theta.hat", pos = 3, cex = 1.8, col = navy)


# A Function for Control Variates ---------------------------------------------

mc_control <- function(g, f, mu_f, a, b, m = 10000) {
  x <- runif(m, a, b)
  y <- (b - a) * g(x)
  fx <- f(x)
  fit <- lm(y ~ fx)
  list(estimate = sum(coef(fit) * c(1, mu_f)),      # fitted value at mu_f
       se = summary(fit)$sigma / sqrt(m))
}
set.seed(4750)
unlist(mc_control(g, f, mu, 0, 1))


# Example 6.10: Two Control Variates ------------------------------------------

f2 <- function(u) exp(-u) / (1 - exp(-1))
mu <- c(exp(-.5) * pi / 4, 1)                 # E[f(U)], E[f2(U)]
L2 <- lm(g(u) ~ f(u) + f2(u))                 # multiple regression
MSE <- c(naive = var(g(u)), one = summary(L)$sigma^2, two = summary(L2)$sigma^2)
est <- c(mean(g(u)), sum(L$coeff * c(1, mu[1])), sum(L2$coeff * c(1, mu)))
cbind(estimate = est, se = sqrt(MSE / 10000),
      percent.reduction = 100 * (1 - MSE / MSE[1]))


# Into the Package: CompStat 0.0.12 -------------------------------------------

# (not run on the slide)
# # remotes::install_github("mmadoliat/CompStat@main")
# library(CompStat)
# g <- function(x) exp(-x) / (1 + x^2)
# set.seed(4750)
# mc_integrate(g, 0, 1)$se                                       # Lecture 11
# mc_antithetic(g, 0, 1)$se
# mc_control(g, function(x) exp(-.5) / (1 + x^2), exp(-.5) * pi / 4, 0, 1)$se

