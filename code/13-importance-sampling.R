# MATH 4750 / MSSC 5750 Computational Statistics: Importance and Stratified Sampling
# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/13-importance-sampling.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 13: Importance and Stratified Sampling ------------------------------

navy <- "#003366"; gold <- "#FFCC00"; sky <- "#A7D5E8"; orange <- "#e36414"; grey <- "#E0E0E0"; pink <- "#F26BAA"; blue <- "#5BA7C7"


# A One-in-30,000 Event -------------------------------------------------------

par(mfrow = c(1, 1), mar = c(5, 5, 3.5, 1), pty = "m"); xx <- seq(-4.5, 6.5, .02)
plot(xx, dnorm(xx), type = "l", lwd = 5, col = navy, xlab = "z", ylab = "density", cex.lab = 1.7, cex.axis = 1.4, cex.main = 1.8, main = "The failure region is far out in the tail")
rect(4, -.01, 6.5, .06, col = "#e3641433", border = orange, lwd = 3); text(5.25, .085, "failure: z > 4", cex = 1.7, col = orange, font = 2)


# Simple Monte Carlo Finds Nothing --------------------------------------------

set.seed(4750)
z <- rnorm(10000)
hit <- (z > 4)
c(hits = sum(hit), estimate = mean(hit), se = sd(hit) / sqrt(10000), largest.z = max(z))


# Look Where It Happens -------------------------------------------------------

set.seed(4750)
x <- rnorm(10000, mean = 4)                              # density: dnorm(x, 4)
y <- (x > 4) * dnorm(x) / dnorm(x, mean = 4)             # hit times weight
c(hits = sum(x > 4), estimate = mean(y), se = sd(y) / sqrt(10000), exact = pnorm(-4))


# Naive Points and Important Points -------------------------------------------

set.seed(4750); M <- 10000; z <- rnorm(M); x <- rnorm(M, 4); w <- (x > 4) * exp(8 - 4 * x)
run <- 1e5 * cumsum(w) / 1:M; naive <- 1e5 * cumsum(z > 4) / 1:M; hz <- runif(M, .05, .38); hx <- runif(M, .05, .38)
par(mfrow = c(1, 2)); gridx <- seq(-4, 8, .02)
for (m in c(5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000)) {
  par(mar = c(5, 2, 3.5, 1)); i <- 1:min(m, 400)
  plot(NULL, xlim = c(-4, 8), ylim = c(0, 2.1), yaxt = "n", ylab = "", xlab = "value of the draw", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.5,
       main = sprintf("%d draws each: %d hits above, %d below", m, sum(z[1:m] > 4), sum(x[1:m] > 4)))
  rect(4, -1, 9, 3, col = "#e3641422", border = NA); abline(v = 4, lwd = 3, col = orange); abline(h = 1.05, col = "grey60")
  lines(gridx, 1.1 + 2.2 * dnorm(gridx), lwd = 3, col = navy); lines(gridx, 2.2 * dnorm(gridx, 4), lwd = 3, col = navy)
  points(z[i], 1.1 + hz[i], pch = 21, bg = sky, col = navy, cex = if (m > 200) 1 else 1.5)
  out <- i[x[i] <= 4]; hit <- i[x[i] > 4]; points(x[out], hx[out], pch = 4, col = "grey55", cex = 1.1, lwd = 2)
  points(x[hit], hx[hit], pch = 21, bg = gold, col = navy, cex = .5 + 3.2 * sqrt(w[hit] / exp(-8)))
  text(-3.9, c(2, .95), c("N(0,1)", "N(4,1)"), adj = 0, cex = 1.6, font = 2, col = navy)
  par(mar = c(5, 5, 3.5, 1))
  plot(NULL, xlim = c(5, M), ylim = c(0, 10), log = "x", xlab = "number of draws m (log scale)", ylab = "estimate x 100,000", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.5,
       main = sprintf("Naive: %.1f    Importance: %.2f", naive[m], run[m]))
  abline(h = 1e5 * pnorm(-4), lwd = 3, lty = 2, col = navy); lines(5:m, naive[5:m], lwd = 5, col = blue); lines(5:m, run[5:m], lwd = 5, col = orange)
  points(m, naive[m], pch = 19, cex = 2, col = blue, xpd = NA); points(m, run[m], pch = 19, cex = 2, col = orange)
}


# Example 6.11: Five Candidates -----------------------------------------------

g <- function(x) exp(-x - log(1 + x^2)) * (x > 0) * (x < 1)
xx <- seq(.001, .999, length = 300); co <- c("grey40", blue, pink, orange, gold)
fs <- list(f0 = function(x) rep(1, length(x)), f1 = function(x) exp(-x), f2 = function(x) dcauchy(x), f3 = function(x) exp(-x) / (1 - exp(-1)), f4 = function(x) 4 / ((1 + x^2) * pi))
par(mfrow = c(1, 2), mar = c(5, 4, 3, 1), pty = "m")
plot(xx, g(xx), type = "l", lwd = 6, col = navy, ylim = c(0, 2), xlab = "x", ylab = "", main = "g(x) and the five densities", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.6)
for (k in 1:5) lines(xx, fs[[k]](xx), lwd = 4, col = co[k], lty = c(3, 2, 4, 1, 1)[k]); legend("topright", c("g", names(fs)), col = c(navy, co), lwd = 5, lty = c(1, 3, 2, 4, 1, 1), ncol = 3, bty = "n", cex = 1.4)
plot(NULL, xlim = 0:1, ylim = c(0, 3.4), xlab = "x", ylab = "", main = "Ratios g(x) / f(x)", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.6)
for (k in 1:5) lines(xx, g(xx) / fs[[k]](xx), lwd = 5, col = co[k], lty = c(3, 2, 4, 1, 1)[k]); legend("topright", names(fs), col = co, lwd = 5, lty = c(3, 2, 4, 1, 1), ncol = 3, bty = "n", cex = 1.4)


# Drawing From the Five Candidates --------------------------------------------

m <- 10000
g <- function(x) exp(-x - log(1 + x^2)) * (x > 0) * (x < 1)
set.seed(4750)
x0 <- runif(m)                                 # f0
x1 <- rexp(m, 1)                               # f1
x2 <- rcauchy(m)                               # f2
x2[x2 < 0 | x2 > 1] <- 2                       # avoid overflow in exp(-x); g(2) = 0
x3 <- -log(1 - runif(m) * (1 - exp(-1)))       # f3
x4 <- tan(pi * runif(m) / 4)                   # f4


# Example 6.11: Comparing the Five Candidates ---------------------------------

imp <- function(x, f) {
  fg <- g(x) / f
  c(theta.hat = mean(fg), se = sd(fg) / sqrt(m), zeros = mean(fg == 0))
}
tab <- rbind(f0 = imp(x0, 1), f1 = imp(x1, exp(-x1)),
             f2 = imp(x2, dcauchy(x2)),
             f3 = imp(x3, exp(-x3) / (1 - exp(-1))),
             f4 = imp(x4, 4 / ((1 + x4^2) * pi)))
cbind(tab, percent.reduction = 100 * (1 - tab[, "se"]^2 / tab["f0", "se"]^2))


# Group Activity: Choose the Importance Function ------------------------------

ga <- function(x) x * (3 - x); fa <- list(A = function(x) rep(1, length(x)), B = function(x) 2 * x, C = function(x) 2 * (1 - x), D = function(x) 3 * x^2); xx <- seq(0, 1, .01)
par(mfrow = c(2, 2), mar = c(3, 3, 3, 1), pty = "m")
for (k in names(fa)) { plot(xx, ga(xx), type = "l", lwd = 5, col = navy, ylim = c(0, 3), xlab = "", ylab = "", main = paste0("g (solid) and f", k), cex.axis = 1.4, cex.main = 1.7); lines(xx, fa[[k]](xx), lwd = 5, lty = 2, col = orange) }


# Checking the Activity -------------------------------------------------------

u <- c(0.12, 0.25, 0.37, 0.61, 0.85)          # both samples come from these
yA <- u * (3 - u)                             # f_A: x = u
yB <- (3 - sqrt(u)) / 2                       # f_B: F(x) = x^2, so x = sqrt(u)
est <- function(y) c(estimate = mean(y), se = sd(y) / sqrt(5))
rbind(A = est(yA), B = est(yB))
h <- list(A = function(x) x^2 * (3 - x)^2, B = function(x) x * (3 - x)^2 / 2,
          D = function(x) (3 - x)^2 / 3)                     # g^2 / f
v <- sapply(h, function(h) integrate(h, 0, 1)$value) - (7/6)^2
round(c(v, C = Inf), 4)                                      # exact variances of g / f


# Too Light Tails: Infinite Variance ------------------------------------------

covers <- function(lambda, m = 1000) {
  x <- rexp(m, lambda)
  y <- dexp(x) / dexp(x, lambda)
  abs(mean(y) - 1) < 1.96 * sd(y) / sqrt(m)
}
set.seed(4750)
sapply(c(0.5, 1.5, 3), function(la)
  mean(replicate(2000, covers(la))))

set.seed(4759); M <- 10000
par(mfrow = c(2, 1), mar = c(4.5, 5, 3, 1), pty = "m")
for (la in c(.5, 3)) { plot(NULL, xlim = c(1, M), ylim = c(.6, 1.4), xlab = "m", ylab = "estimate", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.7, main = if (la < 2) "lambda = 0.5: heavier tail, safe" else "lambda = 3: lighter tail, jumps")
  for (r in 1:4) { x <- rexp(M, la); lines(cumsum(dexp(x) / dexp(x, la)) / 1:M, lwd = 3, col = c(navy, blue, orange, gold)[r]) }
  abline(h = 1, lwd = 3, lty = 2) }


# A Better Function for the Tail ----------------------------------------------

mc_importance <- function(g, r_phi, d_phi, m = 10000) {
  x <- r_phi(m)                                   # draws from the importance function
  y <- g(x) / d_phi(x)
  list(estimate = mean(y), se = sd(y) / sqrt(m))
}
tail4 <- function(x) dnorm(x) * (x > 4)
set.seed(4750)
a <- mc_importance(tail4, function(m) rnorm(m, 4), function(x) dnorm(x, 4))
b <- mc_importance(tail4, function(m) 4 + rexp(m, 4), function(x) dexp(x - 4, 4))
rbind(normal.at.4 = unlist(a), exponential = unlist(b), exact = c(pnorm(-4), 0))


# Clumps and Gaps -------------------------------------------------------------

set.seed(4753); M <- 20; S <- 6; xx <- seq(.001, .999, length = 200); th <- integrate(g, 0, 1)$value
A <- matrix(runif(M * S), M); B <- matrix((rep(0:3, 5 * S) + runif(M * S)) / 4, M)
draw <- function(x, m, s, lab) { x <- x[1:m]
  plot(NULL, xlim = 0:1, ylim = c(-.12, 1), xaxs = "i", xlab = "x", ylab = "g(x)", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.5, main = sprintf("%s, sample %d: %d points, estimate %.3f", lab, s, m, mean(g(x))))
  rect(c(0, .5), -1, c(.25, .75), 2, col = "#E0E0E077", border = NA); abline(v = 1:3 / 4, col = "grey60", lwd = 2); lines(xx, g(xx), lwd = 4, col = navy)
  segments(x, 0, x, g(x), lwd = 3, col = "#00336677"); points(x, g(x), pch = 21, bg = gold, col = navy, cex = 2, lwd = 2)
  n <- tabulate(ceiling(4 * x), 4); text(1:4 / 4 - .125, -.075, n, cex = 1.8, font = 2, col = ifelse(n == m / 4, navy, orange)) }
par(mfrow = c(1, 2))
for (f in list(c(4, 1), c(8, 1), c(12, 1), c(16, 1), c(20, 1), c(20, 2), c(20, 3), c(20, 4), c(20, 5), c(20, 6))) { par(mar = c(5, 5, 3.5, 1))
  draw(A[, f[2]], f[1], f[2], "Simple"); draw(B[, f[2]], f[1], f[2], "Stratified") }
est <- cbind(replicate(2000, mean(g(runif(M)))), replicate(2000, mean(g((rep(0:3, 5) + runif(M)) / 4))))
for (k in 1:2) { hist(est[, k], breaks = seq(.3, .76, .01), col = c(sky, gold)[k], border = "white", ylim = c(0, 620), yaxt = "n", ylab = "", xlab = "estimate", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.5,
  main = sprintf("%s: 2000 samples, sd = %.3f", c("Simple", "Stratified")[k], sd(est[, k]))); abline(v = th, lwd = 3, lty = 2, col = navy) }


# Example 6.12: Four Strata, 20 Points ----------------------------------------

M <- 20; T2 <- numeric(4)                      # M = number of replicates
estimates <- matrix(0, 10000, 2)
set.seed(4750)
for (i in 1:10000) {
  estimates[i, 1] <- mean(g(runif(M)))
  for (j in 1:4) T2[j] <- mean(g(runif(M / 4, (j - 1) / 4, j / 4)))
  estimates[i, 2] <- mean(T2)
}
colnames(estimates) <- c("simple", "stratified")
v <- apply(estimates, 2, var)
rbind(mean = colMeans(estimates), var = v, reduction = 100 * (1 - v / v[1]))


# Example 6.13: Any Number of Strata ------------------------------------------

mc_stratified <- function(g, a, b, m = 10000, k = 10) {
  r <- m / k                                             # replicates per stratum
  left <- rep(a + (b - a) * (0:(k - 1)) / k, each = r)   # left ends of the strata
  y <- matrix((b - a) * g(left + runif(m) * (b - a) / k), r, k)
  list(estimate = mean(y), se = sqrt(sum(apply(y, 2, var)) / r) / k)
}
set.seed(4750)
se <- sapply(c(k1 = 1, k2 = 2, k5 = 5, k10 = 10, k50 = 50),
             function(k) mc_stratified(g, 0, 1, m = 10000, k = k)$se)
round(rbind("1000 x se" = 1000 * se, "reduction (%)" = 100 * (1 - se^2 / se[1]^2)), 3)


# Stratified Importance Sampling ----------------------------------------------

q3 <- function(p) -log(1 - p * (1 - exp(-1))); f3 <- function(x) exp(-x) / (1 - exp(-1)); ends <- q3(0:5 / 5); xx <- seq(0, 1, .005)
par(mfrow = c(1, 1), mar = c(5, 3, 3.5, 1), pty = "m")
plot(NULL, xlim = 0:1, ylim = c(0, 1.65), xaxs = "i", yaxs = "i", xlab = "x", ylab = "", cex.lab = 1.7, cex.axis = 1.4, cex.main = 1.7, main = "k = 5 strata with area 1/5 under f3")
for (j in 1:5) { s <- seq(ends[j], ends[j + 1], length = 40); polygon(c(s, rev(s)), c(f3(s), 0 * s), col = c(sky, "#FFCC0099")[1 + j %% 2], border = navy, lwd = 2); text(mean(ends[j + 0:1]), .3, "1/5", cex = 1.6, font = 2) }
lines(xx, f3(xx), lwd = 5, col = orange); text(.3, 1.45, "f3", cex = 2, col = orange, font = 2)


# Example 6.14: One Integral, Every Method ------------------------------------

k <- 5; r <- 2000; set.seed(4750)                       # M = k * r = 10000
u <- (rep(0:(k - 1), each = r) + runif(k * r)) / k      # r uniforms per stratum
x <- -log(1 - u * (1 - exp(-1)))                        # inverse transform for f3
fg <- matrix(g(x) / (k * exp(-x) / (1 - exp(-1))), r)   # one column per stratum
SI <- c(sum(colMeans(fg)), sqrt(sum(apply(fg, 2, var)) / r))

set.seed(4750); u <- runif(10000); h <- exp(-.5) / (1 + u^2); L <- lm(g(u) ~ h); mu <- exp(-.5) * pi / 4; s5 <- mc_stratified(g, 0, 1, k = 5)
all <- rbind("simple Monte Carlo (L11)" = tab["f0", 1:2], "control variate, Example 6.8 (L12)" = c(sum(coef(L) * c(1, mu)), summary(L)$sigma / 100),
  "importance sampling with f3" = tab["f3", 1:2], "stratified, k = 5" = unlist(s5), "stratified importance, f3, k = 5" = SI)
out <- data.frame(estimate = sprintf("%.5f", all[, 1]), se = sprintf("%.6f", all[, 2]), reduction = sprintf("%.1f%%", 100 * (1 - all[, 2]^2 / all[1, 2]^2)), row.names = rownames(all)); out


# Into the Package: CompStat 0.0.13 -------------------------------------------

# (not run on the slide)
# # remotes::install_github("mmadoliat/CompStat@main")
# library(CompStat)
# set.seed(4750)
# mc_importance(function(x) dnorm(x) * (x > 4),
#               r_phi = function(m) 4 + rexp(m, 4), d_phi = function(x) dexp(x - 4, 4))
# mc_stratified(function(x) exp(-x) / (1 + x^2), 0, 1, m = 10000, k = 10)

