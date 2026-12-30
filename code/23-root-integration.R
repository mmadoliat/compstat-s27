# MATH 4750 / MSSC 5750 Computational Statistics: Roots, Integrals and MLE
# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/23-root-integration.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 23: Roots, Integrals and MLE ----------------------------------------

navy <- "#003366"; gold <- "#FFCC00"; sky <- "#A7D5E8"; orange <- "#e36414"; pink <- "#F26BAA"
P <- function(...) par(cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.6, ...)


# Which Difference Can We Detect? ---------------------------------------------

power <- function(d, n = 20, alpha = 0.05) {
  df <- 2 * n - 2; q <- qt(1 - alpha / 2, df)
  ncp <- d * sqrt(n / 2)                          # noncentral t distribution
  1 - pt(q, df, ncp) + pt(-q, df, ncp)
}
power(c(0, 2))


# Example 13.6: Solving f(y)=0 ------------------------------------------------

f <- function(y, a, n) a^2 + y^2 + 2 * a * y / (n - 1) - (n - 2)
a <- 0.5; n <- 20; b0 <- 0; b1 <- 5 * n
it <- 0; eps <- .Machine$double.eps^0.25
r <- seq(b0, b1, length = 3); y <- f(r, a, n)      # left end, midpoint, right end
while (it < 1000 && abs(y[2]) > eps) {
  it <- it + 1
  if (y[1] * y[2] < 0) { r[3] <- r[2]; y[3] <- y[2] }
  else                 { r[1] <- r[2]; y[1] <- y[2] }
  r[2] <- (r[1] + r[3]) / 2; y[2] <- f(r[2], a, n)
}
print(c(root = r[2], f.root = y[2], steps = it), digits = 7)


# Check Against the Exact Solution --------------------------------------------

sgn <- c(plus.a2 = 1, minus.a2 = -1)
exact <- -a / (n - 1) + sqrt(n - 2 + sgn * a^2 + (a / (n - 1))^2)
print(rbind(y = exact, f.of.y = f(exact, a, n)), digits = 7)


# Bisection and Newton, Step by Step ------------------------------------------

g <- function(d) power(d) - 0.8; dg <- function(d) (g(d + 1e-5) - g(d - 1e-5)) / 2e-5
root <- uniroot(g, c(0, 2), tol = 1e-14)$root
S <- 16; A <- B <- M <- numeric(S); lo <- 0; hi <- 2
for (k in 1:S) { A[k] <- lo; B[k] <- hi; M[k] <- (lo + hi) / 2; if (g(M[k]) > 0) hi <- M[k] else lo <- M[k] }
newton <- function(d) { for (k in 1:S) d[k + 1] <- d[k] - g(d[k]) / dg(d[k]); abs(d - root) }
eb <- abs(M - root); e1 <- pmax(newton(1.2), 1e-16); e2 <- newton(1.4)
for (k in 0:S) {
  P(mfrow = c(1, 2), mar = c(5, 5, 3.5, 1))
  z <- if (k <= 4) c(0, 2) else { w <- 2^(-(k - 4) + 1); root + c(-1, 1) * w / 2 * 1.6 }
  x <- seq(z[1], z[2], length = 201); yl <- if (k <= 4) c(-.8, .25) else range(g(x))
  plot(x, g(x), type = "n", ylim = yl, xlab = "d", ylab = "power(d) - 0.8",
       main = if (k == 0) "Start: opposite signs at 0 and 2" else sprintf("Step %d: power(%.4f) too %s, go %s", k, M[k], if (g(M[k]) > 0) "high" else "low", if (g(M[k]) > 0) "left" else "right"))
  if (k == 0) rect(0, -9, 2, 9, col = "#FFCC0055", border = NA) else { keep <- if (g(M[k]) > 0) c(A[k], M[k]) else c(M[k], B[k])
    rect(A[k], -9, B[k], 9, col = "grey92", border = NA); rect(keep[1], -9, keep[2], 9, col = "#FFCC0077", border = NA) }
  abline(h = 0, lwd = 2, lty = 2); lines(x, g(x), lwd = 5, col = navy)
  if (k > 0) points(M[k], g(M[k]), pch = 21, bg = orange, cex = 2.8, lwd = 2) else points(c(0, 2), g(c(0, 2)), pch = 21, bg = orange, cex = 2.8, lwd = 2)
  plot(NULL, xlim = c(0, S), ylim = c(1e-16, 20), log = "y", xlab = "step", ylab = "distance to the root", main = if (k == 0) "Error on a log scale" else sprintf("Error: bisection %.0e, Newton %s", eb[k], if (e1[k + 1] <= 1e-15) "< 1e-15" else sprintf("%.0e", e1[k + 1])))
  lines(1:S, 2 / 2^(1:S), lty = 3, lwd = 3, col = "grey60"); i <- 0:k
  lines(i, e2[i + 1], type = "b", pch = 15, cex = 1.6, lwd = 4, col = pink); lines(i, e1[i + 1], type = "b", pch = 17, cex = 1.7, lwd = 4, col = orange)
  if (k > 0) lines(1:k, eb[1:k], type = "b", pch = 19, cex = 1.7, lwd = 4, col = navy)
  legend(7, 1e-7, c("bisection", "its bound", "Newton from 1.2", "Newton from 1.4"), col = c(navy, "grey60", orange, pink), lwd = 4, lty = c(1, 3, 1, 1), pch = c(19, NA, 17, 15), bty = "n", cex = 1.3)
}


# Newton's Method: Fast, but No Guarantee -------------------------------------

y <- 100; err <- numeric(9)
for (k in 1:9) {
  y <- y - f(y, a, n) / (2*y + 2*a/(n-1))
  err[k] <- abs(y - exact[["minus.a2"]])
}
signif(err, 2)

y <- 1.5
for (k in 1:5) {
  y <- y - atan(y) * (1 + y^2); cat(y, "")
}

P(mar = c(4, 4.5, .5, 1)); curve(atan(x), -6, 4, lwd = 5, col = navy, ylab = "arctan(y)", xlab = "y", n = 300); abline(h = 0, lty = 2, lwd = 2)
y <- 1.5; for (k in 1:3) { z <- y - atan(y) * (1 + y^2); segments(y, atan(y), z, 0, lwd = 3, col = orange); segments(z, 0, z, atan(z), lwd = 2, lty = 3, col = orange); points(y, atan(y), pch = 21, bg = gold, cex = 2.4, lwd = 2); y <- z }


# Checking the Activity -------------------------------------------------------

bisection <- function(f, a, b, tol = 1e-6) {
  if (f(a) * f(b) > 0) stop("no sign change")
  trace <- NULL
  while (b - a > tol) {
    m <- (a + b) / 2; fm <- f(m)
    trace <- rbind(trace, c(a, b, m, fm))
    if (f(a) * fm <= 0) b <- m else a <- m
  }
  list(root = (a + b) / 2,
       iter = nrow(trace), trace = trace)
}

Fx <- function(x) 1 - (1 + x) * exp(-x)
out <- bisection(function(x)
  Fx(x) - 0.5, a = 0, b = 4)
head(out$trace, 5)

c(root = out$root, iter = out$iter, qgamma = qgamma(0.5, shape = 2), log2 = log2(4e6))


# Example 13.7: Brent's Method, uniroot() -------------------------------------

a <- 0.5; n <- 20                                     # f(y, a, n) from Example 13.6
out <- uniroot(function(y) f(y, a, n), lower = 0, upper = n * 5)
print(unlist(out[c("root", "f.root", "iter", "estim.prec")]), digits = 7)
out10 <- uniroot(function(y) f(y, a, n), lower = 0, upper = n * 5, tol = 1e-10)
c(default = out$root, small.tol = out10$root) - exact[["minus.a2"]]          # errors

uniroot(function(d) power(d) - 0.8, lower = 0, upper = 2, tol = 1e-8)$root


# Trapezoid and Simpson -------------------------------------------------------

P(mfrow = c(1, 2), mar = c(4.5, 1, 2.6, 1)); h2 <- function(x) dnorm(x, 0, .55) + .15; xs <- seq(-1, 1.4, length = 5)
for (rule in c("Trapezoid: lines, n = 4", "Simpson: parabolas, n = 4")) {
  plot(NULL, xlim = c(-1.1, 1.5), ylim = c(0, .95), yaxt = "n", ylab = "", xlab = "x", main = rule)
  u <- seq(-1, 1.4, length = 400)
  v <- if (grepl("Trap", rule)) approx(xs, h2(xs), u)$y else { p1 <- lm(h2(xs[1:3]) ~ poly(xs[1:3], 2, raw = TRUE)); p2 <- lm(h2(xs[3:5]) ~ poly(xs[3:5], 2, raw = TRUE)); ifelse(u <= xs[3], cbind(1, u, u^2) %*% coef(p1), cbind(1, u, u^2) %*% coef(p2)) }
  polygon(c(u, rev(u)), c(v, 0 * v), col = "#FFCC0066", border = NA); lines(u, v, lwd = 3, col = orange); lines(u, h2(u), lwd = 5, col = navy); segments(xs, 0, xs, h2(xs), lwd = 2, lty = 2); points(xs, h2(xs), pch = 21, bg = "white", cex = 2, lwd = 2)
}


# How Fast Does the Error Fall? -----------------------------------------------

trapezoid <- function(f, a, b, n) {
  x <- seq(a, b, length.out = n + 1)
  w <- c(1, rep(2, n - 1), 1)
  (b - a) / n / 2 * sum(w * f(x))
}

simpson <- function(f, a, b, n) {   # n even
  x <- seq(a, b, length.out = n + 1)
  w <- c(1, rep(c(4, 2), length = n - 1), 1)
  (b - a) / n / 3 * sum(w * f(x))
}

exact.p <- pnorm(2) - pnorm(0)
n <- c("n=4" = 4, "n=8" = 8, "n=16" = 16, "n=32" = 32)
error <- function(rule) sapply(n, function(k) rule(dnorm, 0, 2, k) - exact.p)
signif(rbind(trapezoid = error(trapezoid), simpson = error(simpson)), 3)


# Quadrature or Monte Carlo? --------------------------------------------------

set.seed(4750); mm <- 2^(1:13); P(mar = c(5, 5, 1, 1)); par(las = 1)
mc <- sapply(mm, function(m) sqrt(mean(replicate(40, (2 * mean(dnorm(runif(m, 0, 2))) - exact.p)^2))))
plot(mm, mc, log = "xy", type = "b", pch = 15, lwd = 4, col = "grey50", ylim = c(1e-16, 1), xlab = "number of function values", ylab = "", yaxt = "n", cex = 1.5)
axis(2, 10^c(0, -4, -8, -12, -16), c("1", "1e-4", "1e-8", "1e-12", "1e-16"), cex.axis = 1.3)
lines(mm, abs(sapply(mm, function(m) trapezoid(dnorm, 0, 2, m)) - exact.p), type = "b", pch = 19, lwd = 4, col = navy, cex = 1.5)
lines(mm, pmax(1e-16, abs(sapply(mm, function(m) simpson(dnorm, 0, 2, m)) - exact.p)), type = "b", pch = 17, lwd = 4, col = orange, cex = 1.5)
legend("bottomleft", c("Monte Carlo", "trapezoid", "Simpson"), col = c("grey50", navy, orange), pch = c(15, 19, 17), lwd = 4, bty = "n", cex = 1.6)


# Example 13.8: integrate() ---------------------------------------------------

f <- function(y, N, r, rho) (cosh(y) - rho * r)^(1 - N)
out <- integrate(f, lower = 0, upper = Inf, rel.tol = .Machine$double.eps^0.25,
                 N = 10, r = 0.5, rho = 0.2)
print(out, digits = 7)


# When integrate() Fails ------------------------------------------------------

integrate(dnorm, 0, 20000)                       # should be 0.5
integrate(dnorm, 0, Inf)

try(integrate(function(x) 1, 0, 1))              # not vectorized


# Example 13.9: Density of the Sample Correlation -----------------------------

.dcorr <- function(r, N, rho = 0) {
  if (abs(r) > 1 || abs(rho) > 1) return(0)
  if (N < 4) return(NA)
  if (isTRUE(all.equal(rho, 0.0)))                   # see Example 13.2
    return(exp(lgamma((N-1)/2) - lgamma((N-2)/2)) / sqrt(pi) * (1 - r^2)^((N-4)/2))
  f <- function(w, R, N, rho) (cosh(w) - rho * R)^(1 - N)
  i <- integrate(f, lower = 0, upper = Inf, R = r, N = N, rho = rho)$value
  (N-2) * (1 - rho^2)^((N-1)/2) * (1 - r^2)^((N-4)/2) / pi * i
}
dcorr <- function(r, N, rho = 0) sapply(r, .dcorr, N = N, rho = rho)     # vectorized


# Is It a Density? Two Checks -------------------------------------------------

sapply(c(0, 0.5, -0.5), function(rho) integrate(dcorr, -1, 1, N = 10, rho = rho)$value)

set.seed(4750); N <- 10; m <- 20000; X <- matrix(rnorm(N * m), N); Y <- .5 * X + sqrt(.75) * matrix(rnorm(N * m), N)
cx <- sweep(X, 2, colMeans(X)); cy <- sweep(Y, 2, colMeans(Y)); rs <- colSums(cx * cy) / sqrt(colSums(cx^2) * colSums(cy^2))
P(mfrow = c(1, 2), mar = c(5, 5, 3, 1)); u <- seq(-1, 1, .01)
plot(u, dcorr(u, 10, .5), type = "l", lwd = 5, col = navy, xlab = "r", ylab = "density", main = "n = 10", ylim = c(0, 2.4)); lines(u, dcorr(u, 10), lwd = 5, col = "grey55"); lines(u, dcorr(u, 10, -.5), lwd = 5, col = orange)
legend("top", c("rho = -0.5", "rho = 0", "rho = 0.5"), col = c(orange, "grey55", navy), lwd = 5, bty = "n", cex = 1.4, horiz = TRUE)
hist(rs, breaks = 60, freq = FALSE, col = gold, border = "white", main = "rho = 0.5: 20,000 simulated samples", xlab = "r", ylab = "density", xlim = c(-1, 1)); lines(u, dcorr(u, 10, .5), lwd = 5, col = navy)


# Example 13.10: MLE for an Exponential Rate ----------------------------------

y <- c(0.04304550, 0.50263474)
mlogL <- function(theta = 1) -(length(y) * log(theta) - theta * sum(y))
library(stats4); fit <- mle(mlogL)                       # minimizes minus log-likelihood
score <- function(theta) 2 / theta - sum(y)
c(coef(fit), se = sqrt(vcov(fit)[1]), formula = 2 / sum(y),
  root.of.score = uniroot(score, c(0.01, 100), tol = 1e-9)$root)


# No Formula: The Gamma Shape -------------------------------------------------

x <- boot::aircondit$hours
g <- function(r) log(r) - digamma(r) -
  (log(mean(x)) - mean(log(x)))
r <- uniroot(g, c(0.01, 100),
             tol = 1e-9)$root
c(r = r, lambda = r / mean(x))

P(mar = c(5, 5, 3, 1)); u <- seq(.25, 2, .01)
plot(u, g(u), type = "l", lwd = 5, col = navy, xlab = "shape r", ylab = "g(r)", main = "The score equation has one root"); abline(h = 0, lwd = 2, lty = 2); points(r, 0, pch = 21, bg = orange, cex = 3, lwd = 2)


# Application: \E|y-X|^\beta in Three Ways (13.11 - 13.12) --------------------

f1 <- function(x, y, s, a, b) (abs(y - x))^b * a * s^a / x^(a + 1)      # |y-x|^b f(x)
g2 <- function(y, s, b) {                                # formula (13.9)
  y0 <- (y - s) / y; k <- 0:20000
  c0 <- sum((b + 1) / (b + 1 + k) * y0^k)                # Gauss hypergeometric function
  (y - s)^b - s * b * y^(b-1) * (y0^b / b + c0 * y0^(b+1) / (b+1)) +
    s * y^(b-1) * beta(b+1, 1-b)
}
set.seed(4750)
int <- integrate(f1, lower = 1, upper = Inf, y = 2, s = 1, a = 1, b = 0.5)$value
mc <- mean(abs(2 - 1 / runif(1e6))^0.5)
print(c(integrate = int, formula = g2(2, s = 1, b = 0.5), monte.carlo = mc), digits = 7)


# Example 13.13: The Expected Distance Function -------------------------------

p <- c(ppoints(50) / 100, ppoints(50))
x <- 1 / (1 - p)                                         # Pareto quantiles, sigma = 1
ex <- sapply(x, g2, s = 1, b = 0.5)
num <- sapply(x, function(y) integrate(f1, 1, y, y = y, s = 1, a = 1, b = 0.5)$value +
                             integrate(f1, y, Inf, y = y, s = 1, a = 1, b = 0.5)$value)

P(mar = c(4.8, 5, .5, 1))
plot(log(x), log(ex), type = "l", lwd = 5, col = navy, xlab = "log(y)", ylab = expression(log ~ E ~ "|" * y - X * "|"^0.5)); points(log(x), log(num), pch = 21, bg = gold, cex = 1.5)
legend("topleft", c("formula", "integrate(), split at y"), col = c(navy, "black"), lwd = c(5, NA), pch = c(NA, 21), pt.bg = gold, pt.cex = 1.8, bty = "n", cex = 1.5)


# Into the Package: CompStat 0.0.23 -------------------------------------------

# (not run on the slide)
# # remotes::install_github("mmadoliat/CompStat@main")
# library(CompStat)
# out <- bisection(function(x) pgamma(x, shape = 2) - 0.5, a = 0, b = 4, tol = 1e-6)
# out$root; out$iter; head(out$trace, 5)                    # the activity
# simpson(dnorm, a = 0, b = 2, n = 4)                       # 0.4772

