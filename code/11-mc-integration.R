# MATH 4750 / MSSC 5750 Computational Statistics: Monte Carlo Integration
# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/11-mc-integration.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 11: Monte Carlo Integration -----------------------------------------

navy <- "#003366"; gold <- "#FFCC00"; sky <- "#A7D5E8"; orange <- "#e36414"; grey <- "#E0E0E0"
big <- list(cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.6)


# Lost at the Festival --------------------------------------------------------

set.seed(4752); k <- 7
P <- matrix(runif(4 * k), k)
par(mfrow = c(1, 1), mar = c(1, 1, 3, 1), pty = "s")
plot(NULL, xlim = 0:1, ylim = 0:1, xaxs = "i", yaxs = "i", xaxt = "n", yaxt = "n", xlab = "", ylab = "",
     main = "Seven random pairs of friends", cex.main = 1.9)
segments(P[, 1], P[, 2], P[, 3], P[, 4], lwd = 3, col = "grey55")
points(P[, 1], P[, 2], pch = 21, bg = gold, col = navy, cex = 3, lwd = 2)
points(P[, 3], P[, 4], pch = 21, bg = navy, col = navy, cex = 3, lwd = 2)


# The Festival in Three Lines -------------------------------------------------

set.seed(4750)
m <- 10000                                        # number of simulated pairs
d <- sqrt((runif(m) - runif(m))^2 + (runif(m) - runif(m))^2)
c(estimate = mean(d), exact = (2 + sqrt(2) + 5 * log(1 + sqrt(2))) / 15)


# Example 6.1: Simple Monte Carlo on (0, 1) -----------------------------------

set.seed(4750)
m <- 10000
x <- runif(m)
theta.hat <- mean(exp(-x))
c(theta.hat = theta.hat, exact = 1 - exp(-1))


# Average Height Times Base ---------------------------------------------------

set.seed(4757); M <- 5000; g <- function(x) exp(-x); th <- 1 - exp(-1)
x <- runif(M); y <- g(x); run <- cumsum(y) / 1:M
s <- c(NA, sapply(2:M, function(i) if (i <= 400 || i %% 20 == 0) sd(y[1:i]) / sqrt(i) else NA))
s <- approx(which(!is.na(s)), s[!is.na(s)], 1:M, rule = 2)$y
xx <- seq(0, 1, .01)
par(mfrow = c(1, 2))
for (m in c(1:8, 15, 30, 60, 120, 250, 500, 1000, 2000, 5000)) {
  par(mar = c(5, 5, 3.5, 1))
  plot(NULL, xlim = 0:1, ylim = c(0, 1.05), xlab = "x", ylab = "g(x)", xaxs = "i", yaxs = "i", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.6,
       main = if (m == 1) sprintf("1 point: height %.3f", y[1]) else sprintf("%d heights: average %.3f", m, run[m]))
  rect(0, 0, 1, run[m], col = "#FFCC0066", border = NA)
  k <- min(m, 60); segments(x[1:k], 0, x[1:k], y[1:k], col = if (m <= 8) navy else "#00336655", lwd = if (m <= 8) 3 else 2)
  if (m <= 60) points(x[1:k], y[1:k], pch = 21, bg = gold, col = navy, cex = 2, lwd = 2)
  lines(xx, g(xx), lwd = 4, col = navy); abline(h = run[m], lwd = 4, col = orange)
  plot(NULL, xlim = c(1, M), ylim = c(.3, 1), log = "x", xlab = "number of points m (log scale)", ylab = "estimate", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.6,
       main = if (m == 1) "One point: no standard error yet" else sprintf("Estimate %.3f, two standard errors %.3f", run[m], 2 * s[m]))
  if (m > 1) polygon(c(2:m, m:2), c((run - 2 * s)[2:m], (run + 2 * s)[m:2]), col = sky, border = NA)
  lines(1:m, run[1:m], lwd = 4, col = orange); points(m, run[m], pch = 19, col = orange, cex = 1.8)
  abline(h = th, lwd = 3, lty = 2, col = navy)
}


# Example 6.2: A General Interval (a,b) ---------------------------------------

set.seed(4750)
m <- 10000
x <- runif(m, min = 2, max = 4)
theta.hat <- mean(exp(-x)) * 2                # base (4 - 2) times average height
c(theta.hat = theta.hat, exact = exp(-2) - exp(-4))


# Example 6.3: The Code -------------------------------------------------------

x <- seq(.1, 2.5, length = 10)
m <- 10000
set.seed(4750)
u <- runif(m)
cdf <- numeric(length(x))
for (i in 1:length(x)) {
  g <- x[i] * exp(-(u * x[i])^2 / 2)          # m values, one for each u
  cdf[i] <- mean(g) / sqrt(2 * pi) + 0.5
}
Phi <- pnorm(x)
round(rbind(x, cdf, Phi), 3)


# Example 6.4: Just Count -----------------------------------------------------

set.seed(4750)
z <- rnorm(m)
dim(x) <- length(x)
p <- apply(x, MARGIN = 1, FUN = function(x, z) mean(z < x), z = z)
x <- as.vector(x)
round(rbind(x, cdf, p, Phi), 3)


# Example 6.5: Error Bounds for \Phi(2) and \Phi(2.5) -------------------------

bounds <- function(x, z) {
  g <- (z < x)                                # the indicator function
  v <- mean((g - mean(g))^2) / length(z)      # estimated variance (6.1)
  cdf <- mean(g)
  c(x = x, cdf = cdf, v = v, lower = cdf - 1.96 * sqrt(v),
    upper = cdf + 1.96 * sqrt(v), exact = pnorm(x))
}
set.seed(4750)
z <- rnorm(10000)
rbind(bounds(2, z), bounds(2.5, z))


# One Function for Every Finite Interval --------------------------------------

mc_integrate <- function(g, a, b, m = 10000, level = 0.95) {
  x <- runif(m, a, b)
  y <- (b - a) * g(x)                         # each point gives one estimate
  se <- sd(y) / sqrt(m)
  ci <- mean(y) + c(-1, 1) * qnorm((1 + level) / 2) * se
  list(estimate = mean(y), se = se, ci = ci)
}
arc <- function(x) sqrt(1 + cos(x)^2)         # length of the curve y = sin(x)
set.seed(4750)
round(c(unlist(mc_integrate(arc, 0, pi)), integrate = integrate(arc, 0, pi)$value), 4)


# Areas by Throwing Points ----------------------------------------------------

set.seed(4750); X <- runif(60); Y <- runif(60); hit <- Y <= exp(-X); xx <- seq(0, 1, .01)
par(mfrow = c(1, 1), mar = c(5, 5, 3.5, 1), pty = "m")
plot(NULL, xlim = 0:1, ylim = 0:1, xaxs = "i", yaxs = "i", xlab = "x", ylab = "y", cex.lab = 1.7, cex.axis = 1.4, cex.main = 1.8,
     main = sprintf("%d of 60 points are hits: %.3f", sum(hit), mean(hit)))
polygon(c(0, xx, 1), c(0, exp(-xx), 0), col = "#A7D5E888", border = NA); lines(xx, exp(-xx), lwd = 4, col = navy)
points(X, Y, pch = 21, cex = 2.2, lwd = 2, bg = ifelse(hit, gold, "white"), col = ifelse(hit, navy, "grey50"), xpd = NA)


# Group Activity: How Large Is the Lake? --------------------------------------

r.lake <- function(t) 36 + 6 * cos(2 * t) + 4 * sin(3 * t)       # shore in polar coordinates
inside <- function(x, y) sqrt((x - 50)^2 + (y - 52)^2) <= r.lake(atan2(y - 52, x - 50))
lake <- function(...) {
  t <- seq(0, 2 * pi, length = 400)
  plot(NULL, xlim = c(0, 100), ylim = c(0, 100), xaxs = "i", yaxs = "i", axes = FALSE, xlab = "", ylab = "", ...)
  polygon(50 + r.lake(t) * cos(t), 52 + r.lake(t) * sin(t), col = sky, border = navy, lwd = 4)
  abline(h = seq(5, 95, 10), v = seq(5, 95, 10), col = "grey85"); abline(h = seq(0, 100, 10), v = seq(0, 100, 10), col = "grey55")
  axis(1, seq(0, 100, 10), cex.axis = 1.6); axis(2, seq(0, 100, 10), las = 1, cex.axis = 1.6); box(lwd = 2)
}
par(mfrow = c(1, 1), mar = c(3, 3.5, 1, 1.5), pty = "s"); lake()


# Checking the Activity -------------------------------------------------------

set.seed(4750)
hits <- replicate(6, sum(inside(runif(30, 0, 100), runif(30, 0, 100))))     # 6 groups
p <- c(hits / 30, sum(hits) / 180)                                          # last: class
se <- 100 * sqrt(p * (1 - p) / c(rep(30, 6), 180))
round(rbind(hits = c(hits, sum(hits)), estimate = 100 * p, se), 1)

par(mfrow = c(1, 1), mar = c(4.2, 7, .3, 1), pty = "m"); truth <- pi * (36^2 + 26) / 100
plot(100 * p, 7:1, xlim = c(8, 72), ylim = c(.6, 7.4), type = "n", yaxt = "n", ylab = "", xlab = "hectares", cex.lab = 1.5, cex.axis = 1.4)
abline(v = truth, lwd = 3, lty = 2, col = navy)
segments(100 * p - 2 * se, 7:1, 100 * p + 2 * se, 7:1, lwd = c(rep(7, 6), 12), col = c(rep(sky, 6), gold))
points(100 * p, 7:1, pch = 19, cex = 1.8, col = c(rep(navy, 6), orange)); axis(2, 7:1, c(paste("group", 1:6), "class"), las = 1, cex.axis = 1.2, tick = FALSE)


# Two Methods, the Same Area --------------------------------------------------

set.seed(4751); M <- 200; g <- function(x) exp(-x); X <- runif(M); Y <- runif(M); hit <- Y <= g(X)
frame <- function(lab) { plot(NULL, xlim = 0:1, ylim = 0:1, xaxs = "i", yaxs = "i", xlab = "x", ylab = "", main = lab, cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.6)
  polygon(c(0, xx, 1), c(0, g(xx), 0), col = "#A7D5E866", border = NA); lines(xx, g(xx), lwd = 4, col = navy) }
par(mfrow = c(1, 2))
for (m in c(1:6, 10, 20, 50, 100, 200)) {
  par(mar = c(5, 3, 3.5, 1.5)); i <- 1:m
  frame(sprintf("Hit-or-miss: %d of %d hits, estimate %.3f", sum(hit[i]), m, mean(hit[i])))
  points(X[i], Y[i], pch = 21, cex = if (m > 20) 1.5 else 2.4, lwd = 2, bg = ifelse(hit[i], gold, "white"), col = ifelse(hit[i], navy, "grey50"), xpd = NA)
  frame(sprintf("Mean value: average of %d height%s = %.3f", m, if (m > 1) "s" else "", mean(g(X[i]))))
  segments(X[i], 0, X[i], g(X[i]), lwd = if (m > 20) 1 else 3, col = if (m > 20) "#00336666" else navy)
  points(X[i], g(X[i]), pch = 21, cex = if (m > 20) 1.5 else 2.4, lwd = 2, bg = gold, col = navy, xpd = NA)
}
rep.hit <- replicate(2000, mean(runif(100) <= g(runif(100)))); rep.mean <- replicate(2000, mean(g(runif(100))))
for (k in 1:2) { v <- list(rep.hit, rep.mean)[[k]]
  hist(v, breaks = seq(.4, .84, .01), col = c(sky, gold)[k], border = "white", ylim = c(0, 480), yaxt = "n", ylab = "", xlab = "estimate from 100 points", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.6,
       main = sprintf("%s: 2000 repetitions, sd = %.3f", c("Hit-or-miss", "Mean value")[k], sd(v)))
  abline(v = 1 - exp(-1), lwd = 3, lty = 2, col = navy) }


# Which Method Is More Efficient? ---------------------------------------------

theta <- 1 - exp(-1)
v.hit <- theta * (1 - theta)                  # variance of I(Y <= g(X))
v.mean <- (1 - exp(-2)) / 2 - theta^2         # E[g(X)^2] - theta^2
c(hit.or.miss = v.hit, mean.value = v.mean, ratio = v.hit / v.mean)


# Which Method for the Normal cdf? --------------------------------------------

m <- 10000; x <- seq(0, 3, length = 301)                            # exact standard errors
v1 <- x * (pnorm(x * sqrt(2)) - .5) / (2 * sqrt(pi)) - (pnorm(x) - .5)^2     # Var(x * phi(x * U))
se1 <- sqrt(pmax(v1, 0) / m); se2 <- sqrt(pnorm(x) * pnorm(-x) / m)          # uniform, counting
par(mfrow = c(1, 1), mar = c(5, 5.5, 3, 1), pty = "m")
plot(x, 1000 * se1, type = "l", lwd = 5, col = orange, ylim = c(0, 5.2), xlab = "x", ylab = "standard error x 1000", cex.lab = 1.7, cex.axis = 1.5, cex.main = 1.7, main = "Precision depends on x")
lines(x, 1000 * se2, lwd = 5, col = navy)
text(c(1.95, .5), c(4.3, 4.95), c("uniform (6.3)", "counting (6.4)"), col = c(orange, navy), cex = 1.7, font = 2, pos = 4, offset = 0)
abline(v = x[which(se1 > se2)[1]], lty = 2, lwd = 3, col = "grey50")


# How Many Points? The 1/\sqrt m Law ------------------------------------------

sigma <- sd(d)
eps <- c(10, 1, 0.1)            # meters
m <- (1.96 * 1000 * sigma / eps)^2
data.frame(eps, m = ceiling(m))

set.seed(4750); ms <- round(10^seq(1, 4.5, length = 15)); g <- function(u) exp(-u)
s <- sapply(ms, function(m) sd(replicate(300, mean(g(runif(m))))))
par(mfrow = c(1, 1), mar = c(5, 5.5, 3, 1), pty = "m")
plot(ms, s, log = "xy", pch = 21, bg = gold, col = navy, cex = 2.4, lwd = 2, xlab = "m", ylab = "sd of the estimate", cex.lab = 1.7, cex.axis = 1.4, cex.main = 1.7, main = "Slope -1/2 on the log-log scale")
lines(ms, sqrt(v.mean / ms), lwd = 4, col = orange)


# In One Dimension a Grid Wins ------------------------------------------------

midpoint <- function(n) mean(exp(-(1:n - 0.5) / n))
n <- c(10, 100, 1000)
rbind(n = n,
      error.grid = abs(sapply(n, midpoint) - (1 - exp(-1))),
      se.random = sqrt(v.mean / n))


# Volume of a Ball in d Dimensions --------------------------------------------

ball <- function(d, N = 1e5) {
  k <- floor(N^(1 / d))                                  # grid points per axis
  s <- ((2 * (1:k) - 1) / k - 1)^2; r2 <- 0
  for (j in 1:d) r2 <- as.vector(outer(r2, s, "+"))      # all k^d grid points
  p <- mean(rowSums(matrix(runif(N * d, -1, 1), N)^2) <= 1)
  c(d = d, k = k, grid = 2^d * mean(r2 <= 1), MC = 2^d * p,
    se = 2^d * sqrt(p * (1 - p) / N), exact = pi^(d / 2) / gamma(d / 2 + 1))
}
set.seed(4750)
round(t(sapply(c(2, 4, 6, 10), ball)), 3)


# Into the Package: CompStat 0.0.11 -------------------------------------------

# (not run on the slide)
# # remotes::install_github("mmadoliat/CompStat@main")
# library(CompStat)
# set.seed(4750)
# mc_integrate(function(x) sqrt(1 + cos(x)^2), 0, pi)
# mc_integrate(function(x) 1, 0, 2)          # error message: g must return m values

