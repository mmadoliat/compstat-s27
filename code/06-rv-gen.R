# MATH 4750 / MSSC 5750 Computational Statistics: Generating Random Variables
# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/06-rv-gen.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 6: Generating Random Variables --------------------------------------

navy <- "#003366"; gold <- "#FFCC00"; sky <- "#A7D5E8"; orange <- "#e36414"; pink <- "#F26BAA"


# One Random Button -----------------------------------------------------------

par(mar = c(5, 1, 1, 1))
curve(dexp(x, 1/5), 0, 22, lwd = 5, col = navy, ylim = c(0, .215), xlab = "waiting time (minutes)", ylab = "", yaxt = "n", cex.lab = 1.6, cex.axis = 1.5)
z <- c(4, qexp(.8, 1/5), qexp(.2, 1/5)); lab <- c("A", "B", "C")
segments(z, 0, z, dexp(z, 1/5), lwd = 3, lty = 2, col = orange)
points(z, rep(0, 3), pch = 21, bg = gold, col = navy, cex = 3, lwd = 2, xpd = NA)
text(z, dexp(z, 1/5) + .014, sprintf("%s: %.1f", lab, z), cex = 1.8, font = 2, col = orange, adj = c(0, .3))


# Pseudo-Random Numbers -------------------------------------------------------

RNGkind()[1]                          # the default generator in R
set.seed(4750); u1 <- runif(3)
u2 <- runif(3)                        # continues the sequence
set.seed(4750); u3 <- runif(3)        # starts the sequence again
rbind(u1, u2, u3)


# A Generator You Can Run by Hand ---------------------------------------------

lcg <- function(n, seed, a, c, m) {
  x <- numeric(n); x[1] <- seed
  for (k in 2:n)
    x[k] <- (a * x[k - 1] + c) %% m
  x
}
lcg(18, seed = 7, a = 5, c = 3, m = 16)

par(mar = c(5, 5, 3, 1))
v <- lcg(2048, 7, 5, 3, 2048) / 2048
plot(v[-2048], v[-1], pch = 16, cex = .7, col = navy, xlab = expression(u[k]), ylab = expression(u[k + 1]), main = "Neighbors for a = 5, c = 3, m = 2048", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.7)


# Example 3.1: sample() for a Finite Population -------------------------------

set.seed(4750)
sample(0:1, size = 10, replace = TRUE)                 # toss some coins
sample(1:100, size = 6, replace = FALSE)               # lottery numbers
sample(letters)                                        # a random permutation
x <- sample(1:3, size = 100, replace = TRUE, prob = c(.2, .3, .5))
table(x)                                               # multinomial sampling


# The Inverse Transform, Step by Step -----------------------------------------

set.seed(4750); u <- c(0.80, runif(4999)); x <- qexp(u, 1/5); xmax <- 20
draw <- function(k, main, band = FALSE, single = FALSE) {
  layout(matrix(1:2, 2), heights = c(1.2, 1)); par(mar = c(0.6, 6, 3, 1))
  plot(NULL, xlim = c(0, xmax), ylim = c(0, 1), xaxt = "n", xlab = "", ylab = "u = F(x)", las = 1, cex.lab = 1.5, cex.axis = 1.3, main = main, cex.main = 1.7)
  if (band) for (j in seq(1, 9, 2)) { q <- qexp(c(j - 1, j) / 10, 1/5)
    rect(-1, (j - 1) / 10, q[1], j / 10, col = "#FFCC0066", border = NA); polygon(c(q[1], q[1], q[2], q[2]), c(-1, (j - 1) / 10, j / 10, -1), col = "#FFCC0066", border = NA) }
  curve(pexp(x, 1/5), 0, xmax, add = TRUE, lwd = 5, col = navy)
  i <- seq_len(min(k, 200)); points(rep(0, length(i)), u[i], pch = 16, col = "#e3641499", cex = 1.6, xpd = NA)
  if (single) { arrows(0, u[k], x[k], u[k], lwd = 4, col = orange, length = .12); arrows(x[k], u[k], x[k], -.03, lwd = 4, col = orange, length = .12) }
  par(mar = c(4.2, 6, 0.6, 1))
  h <- hist(x[seq_len(k)][x[seq_len(k)] < xmax], breaks = 0:20, plot = FALSE); dens <- h$counts / k
  plot(NULL, xlim = c(0, xmax), ylim = c(0, if (k < 40) max(dens) * 1.15 else .23), xlab = "x (minutes)", ylab = "", yaxt = "n", cex.lab = 1.5, cex.axis = 1.3)
  rect(0:19, 0, 1:20, dens, col = sky, border = "white")
  if (k >= 40) curve(dexp(x, 1/5), 0, xmax, add = TRUE, lwd = 4, col = navy)
  if (band) for (j in seq(1, 9, 2)) { q <- qexp(c(j - 1, j) / 10, 1/5); rect(q[1], 0, q[2], .012, col = gold, border = NA) }
  if (single) points(x[k], 0, pch = 17, cex = 2.4, col = orange, xpd = NA)
}
for (k in 1:6) draw(k, sprintf("u = %.2f: go across to the curve, then down to x = %.2f", u[k], x[k]), single = TRUE)
for (k in c(20, 50, 100, 200, 500, 1000, 5000)) draw(k, sprintf("%d points: the heights u are uniform, the x values follow the density f", k))
draw(5000, "Every gold band catches 10% of the u's. A steep F squeezes it into a short x interval", band = TRUE)


# Example 3.2: The Density f(x)=3x^2 on (0, 1) --------------------------------

n <- 1000
set.seed(4750)
u <- runif(n)
x <- u^(1/3)
hist(x, prob = TRUE)  # sample
y <- seq(0, 1, .01)
lines(y, 3 * y^2)     # density f(x)

par(mar = c(5, 5, 3, 1))
hist(x, prob = TRUE, breaks = 25, col = sky, border = "white", main = expression(f(x) == 3 * x^2), xlim = c(0, 1), ylim = c(0, 3.4), cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.8)
lines(y, 3 * y^2, lwd = 5, col = navy)


# Example 3.3: The Exponential Distribution -----------------------------------

n <- 10000; lambda <- 1 / 5
set.seed(4750); u <- runif(n)
B <- -log(1 - u) / lambda             # rule B: the inverse transform
C <- -log(u) / lambda                 # rule C: 1 - U is uniform, too
A <- 5 * u                            # rule A
p <- c(.1, .25, .5, .75, .9, .99)
round(rbind(exact = qexp(p, lambda), B = quantile(B, p),
            C = quantile(C, p), A = quantile(A, p)), 2)


# Inverse Transform: Discrete Case --------------------------------------------

Fk <- cumsum(c(.2, .5, .3))
u <- 0.45
sum(u > Fk) + 1

par(mar = c(5, 5, 1, 1))
plot(NULL, xlim = c(0, 4), ylim = c(0, 1.04), xlab = "x", ylab = "F(x)", las = 1, xaxt = "n", cex.lab = 1.6, cex.axis = 1.4); axis(1, 1:3, cex.axis = 1.5)
Fx <- c(0, Fk); rect(-1, Fx[1:3], 1:3, Fx[2:4], col = c("#A7D5E855", "#FFCC0044", "#F26BAA33"), border = NA)
segments(0:3, Fx, 1:4, Fx, lwd = 5, col = navy); segments(1:3, Fx[1:3], 1:3, Fx[2:4], lwd = 3, lty = 3, col = navy)
for (z in list(c(.45, 2), c(.12, 1), c(.86, 3))) { arrows(0, z[1], z[2], z[1], col = orange, lwd = 4, length = .14); arrows(z[2], z[1], z[2], 0, col = orange, lwd = 4, length = .14); text(.32, z[1] + .035, paste("u =", z[1]), cex = 1.4, col = orange) }


# Example 3.4: Two Point Distribution -----------------------------------------

n <- 1000
p <- 0.4
set.seed(4750); u <- runif(n)
x <- as.integer(u > 0.6)              # (u > 0.6) is a logical vector
rbind(sample = c(mean = mean(x), var = var(x)),
      theory = c(p, p * (1 - p)))


# Example 3.5: Geometric Distribution -----------------------------------------

n <- 1000; p <- 0.25
set.seed(4750); u <- runif(n)
k <- floor(log(u) / log(1 - p))       # 1 - U is uniform, and ceiling - 1 = floor
f <- dgeom(0:6, p); se <- sqrt(f * (1 - f) / n)
round(rbind(p.hat = tabulate(k + 1, nbins = 7) / n, f, se), 3)


# Example 3.6: The Logarithmic Distribution -----------------------------------

theta <- 0.5; k <- 1:7
a <- -1 / log(1 - theta)
fk <- exp(log(a) + k * log(theta) - log(k))      # safer than a * theta^k / k
Fk <- cumsum(fk)
round(rbind(k, fk, Fk), 3)


# Example 3.6: The Generator and Its Check ------------------------------------

rlogarithmic <- function(n, theta) {
  u <- runif(n)
  N <- ceiling(-16 / log10(theta))               # length of the stored cdf
  k <- 1:N
  a <- -1 / log(1 - theta)
  Fk <- cumsum(exp(log(a) + k * log(theta) - log(k)))
  sapply(u, function(ui) sum(ui > Fk)) + 1       # F^{-1}(u)
}
set.seed(4750); n <- 1000; x <- rlogarithmic(n, theta = 0.5)
p <- fk[1:7]; se <- sqrt(p * (1 - p) / n)
round(rbind(p.hat = tabulate(x, nbins = 7) / n, p, se), 3)


# The Idea: Throw Points, Keep Those Under the Curve --------------------------

f <- function(x) 6 * x * (1 - x)
par(mar = c(5, 1, 1, 1))
plot(NULL, xlim = c(0, 1), ylim = c(0, 1.75), xlab = "t", ylab = "", yaxt = "n", cex.lab = 1.6, cex.axis = 1.4)
tt <- seq(0, 1, .01); polygon(tt, f(tt), col = "#A7D5E888", border = NA)
curve(f(x), add = TRUE, lwd = 5, col = navy); segments(0, 1.5, 1, 1.5, lwd = 5, lty = 2, col = orange)
segments(.12, 0, .12, 1.5, lwd = 3, col = "grey50"); points(c(.12, .12), c(.4, 1.3), pch = c(19, 4), cex = 2.6, lwd = 4, col = c(navy, orange))
text(.145, .4, "accept", adj = 0, cex = 1.9, col = navy); text(.105, 1.3, "reject", adj = 1, cex = 1.9, col = orange)
text(.98, 1.63, "c g(t)", adj = 1, cex = 1.9, col = orange); text(.9, .85, "f(t)", adj = 0, cex = 1.9, col = navy); text(.125, .07, "y", cex = 1.9, adj = 0)


# Acceptance-Rejection, Step by Step ------------------------------------------

set.seed(4752); m <- 3000; y <- runif(m); u <- runif(m); f <- function(x) 6 * x * (1 - x); cc <- 1.5
ok <- u < f(y) / cc; tt <- seq(0, 1, .01)
draw <- function(k, main1, main2, slice = FALSE) {
  i <- seq_len(k); par(mfrow = c(1, 2), mar = c(5, 1, 3.5, 1))
  plot(NULL, xlim = c(0, 1), ylim = c(0, 1.6), xlab = "proposal y", ylab = "", yaxt = "n", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.5, main = main1)
  if (slice) { rect(.1, 0, .2, 1.5, border = gold, lwd = 6); rect(.45, 0, .55, 1.5, border = gold, lwd = 6) }
  points(y[i], u[i] * cc, pch = ifelse(ok[i], 16, 4), col = ifelse(ok[i], "#00336699", "#e3641499"), cex = if (k < 30) 2.2 else if (k < 400) 1.3 else .8, lwd = 2)
  if (k < 30) points(y[k], u[k] * cc, cex = 4, lwd = 3)
  lines(tt, f(tt), lwd = 5, col = navy); segments(0, cc, 1, cc, lwd = 4, lty = 2, col = orange)
  a <- y[i][ok[i]]; h <- hist(a, breaks = seq(0, 1, .1), plot = FALSE); d <- h$counts / max(1, length(a)) / .1
  plot(NULL, xlim = c(0, 1), ylim = c(0, if (k < 100) max(2.1, max(d)) else 2.1), xlab = "accepted values x", ylab = "", yaxt = "n", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.5, main = main2)
  rect(seq(0, .9, .1), 0, seq(.1, 1, .1), d, col = sky, border = "white"); if (k >= 100) lines(tt, f(tt), lwd = 5, col = navy)
}
rate <- function(k) sprintf("accepted %d of %d: rate %.2f", sum(ok[1:k]), k, mean(ok[1:k]))
for (k in 1:8) draw(k, if (ok[k]) sprintf("y = %.2f is below f: accept", y[k]) else sprintf("y = %.2f is above f: REJECT", y[k]), rate(k))
for (k in c(20, 50, 100, 300, 1000, 3000)) draw(k, sprintf("%d points, uniform under the line c g", k), if (k < 3000) rate(k) else sprintf("rate %.3f, and 1/c = %.3f", mean(ok), 1 / cc))
sl <- function(a, b) 100 * mean(ok[y > a & y < b])
draw(3000, "Both strips receive about the same number of points", sprintf("kept: %.0f%% of the left strip, %.0f%% of the right one", sl(.1, .2), sl(.45, .55)), slice = TRUE)


# The Cost: On Average c Tries per Value --------------------------------------

par(mfrow = c(1, 3), mar = c(4.5, 1, 3, 1))
for (cc in c(6, 1.5, 1.2)) {
  plot(NULL, xlim = c(0, 1), ylim = c(0, if (cc == 6) 6.4 else 1.75), xlab = "t", ylab = "", yaxt = "n", cex.lab = 1.7, cex.axis = 1.5, cex.main = 1.9,
       main = c("6" = "c = 6: works, but wasteful", "1.5" = "c = 1.5: the best choice", "1.2" = "c = 1.2: WRONG")[as.character(cc)])
  rect(0, 0, 1, cc, col = "#e3641433", border = NA); polygon(tt, f(tt), col = sky, border = NA); lines(tt, f(tt), lwd = 5, col = navy)
  segments(0, cc, 1, cc, lwd = 5, lty = 2, col = orange)
  text(.5, if (cc == 6) 4 else .5, if (cc == 6) "5 of 6 points are wasted" else if (cc == 1.5) "1 of 3 is wasted" else "the top of f is cut off", cex = 1.8)
}


# Example 3.7: Beta(2, 2) by Acceptance-Rejection -----------------------------

n <- 1000
k <- 0; j <- 0                 # k counts accepted values, j counts iterations
y <- numeric(n)
set.seed(4750)
while (k < n) {
  u <- runif(1)
  j <- j + 1
  x <- runif(1)                # random variate from g
  if (x * (1 - x) > u) { k <- k + 1; y[k] <- x }       # we accept x
}
c(iterations = j, expected = 6 * n)


# Example 3.7: Check the Sample -----------------------------------------------

p <- seq(.1, .9, .1)
Qhat <- quantile(y, p)                                # quantiles of sample
Q <- qbeta(p, 2, 2)                                   # theoretical quantiles
se <- sqrt(p * (1 - p) / (n * dbeta(Q, 2, 2)^2))      # se of a sample quantile
round(rbind(Qhat, Q, se), 3)

par(mar = c(4.5, 1, 2.6, 1), mfrow = c(1, 2)); xx <- seq(0, 1, .01)
hist(y, prob = TRUE, breaks = 25, col = sky, border = "white", main = "Histogram and Beta(2, 2) density", xlab = "y", ylab = "", yaxt = "n", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.6); lines(xx, dbeta(xx, 2, 2), lwd = 5, col = navy)
qqplot(qbeta(ppoints(n), 2, 2), y, xlab = "Beta(2, 2) quantiles", ylab = "", pch = 16, col = "#00336688", main = "QQ plot: sample against theory", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.6); abline(0, 1, lwd = 4, col = orange)


# Group Activity: One Distribution, Two Generators ----------------------------

set.seed(4756)
dg <- matrix(sample(0:9, 300, replace = TRUE), 10)
five <- function(v) paste(tapply(v, rep(1:6, each = 5), paste, collapse = ""), collapse = " ")
cat(sprintf("%2d  %s", 1:10, apply(dg, 1, five)), sep = "\n")


# Checking the Activity -------------------------------------------------------

f <- c(.10, .25, .20, .25, .15, .05); n <- 10000
set.seed(4750)
u <- runif(n)
inverse <- sapply(u, function(ui) sum(ui > cumsum(f)) + 1)   # inverse transform
y <- sample(1:6, 1.5 * n, replace = TRUE)                    # rolls of the die
u <- runif(1.5 * n)
accepted <- y[u < f[y] / (1.5 / 6)]                          # accept or reject
round(rbind(f, inverse = tabulate(inverse) / n,
            accept.reject = tabulate(accepted) / length(accepted)), 3)


# Acceptance-Rejection as a Function ------------------------------------------

accept.reject <- function(n, f, rg, dg, c) {
  x <- numeric(0); tried <- 0; m <- ceiling(c * n)
  while (length(x) < n) {
    y <- rg(m); u <- runif(m)                 # propose many values at once
    x <- c(x, y[u < f(y) / (c * dg(y))])
    tried <- tried + m
  }
  list(x = x[1:n], rate = length(x) / tried)
}
set.seed(4750); beta22 <- function(x) 6 * x * (1 - x)
sapply(c(6, 1.5), function(cc) accept.reject(1e4, beta22, runif, dunif, cc)$rate)


# Into the Package: CompStat 0.0.6 --------------------------------------------

# (not run on the slide)
# # remotes::install_github("mmadoliat/CompStat@main")
# library(CompStat)
# set.seed(4750)
# b <- accept_reject(1000, target = function(x) 6 * x * (1 - x),
#                    r_prop = runif, d_prop = dunif, c = 1.5)
# c(b$tried, b$rate)

