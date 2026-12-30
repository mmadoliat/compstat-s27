# MATH 4750 / MSSC 5750 Computational Statistics: Computer Arithmetic
# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/22-numerical.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 22: Computer Arithmetic ---------------------------------------------

navy <- "#003366"; gold <- "#FFCC00"; sky <- "#A7D5E8"; orange <- "#e36414"; pink <- "#F26BAA"
P <- function(...) par(cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.6, ...)


# TRUE or FALSE? --------------------------------------------------------------

# (not run on the slide)
# 1 == 1
# 3 - 2 == 1
# 0.3 - 0.2 == 0.1
# 0.4 - 0.2 == 0.2

# (not run on the slide)
# 0 == 0
# 1 - 1 == 0
# 1 - 1 + .1 == .1
# 1 + .1 - 1 == .1


# The Computer's Answers ------------------------------------------------------

c(1 == 1, 3 - 2 == 1)
c(0.3 - 0.2 == 0.1, 0.4 - 0.2 == 0.2)

c(0 == 0, 1 - 1 == 0)
c(1 - 1 + .1 == .1, 1 + .1 - 1 == .1)

sprintf("%.20f", c(0.3 - 0.2, 0.1, 1 + .1 - 1))


# Why Should a Statistician Care? ---------------------------------------------

set.seed(4750); x <- rnorm(1000)
prod(dnorm(x))                                   # the likelihood of 1000 observations

gamma(399 / 2) / gamma(398 / 2)                  # the density of a correlation, n = 400

y <- 1e9 + c(4, 7, 13, 16); n <- 4
c(shortcut = (sum(y^2) - n * mean(y)^2) / (n - 1), var = var(y))


# Numbers in Base 2 -----------------------------------------------------------

bits <- function(x, k)     # first k digits
  paste(floor(x * 2^(1:k)) %% 2,
        collapse = "")
c(bits(0.625, 24), bits(0.2, 24))
bits(0.1, 24)


# Floating-Point Numbers ------------------------------------------------------

unlist(.Machine[c("double.eps", "double.xmax", "double.xmin", "integer.max")])
c(overflow = 2^1024, underflow = 2^-1075)
c(1e16 + 1 == 1e16, .Machine$integer.max == 2^31 - 1)


# A Toy Computer, Step by Step ------------------------------------------------

toy <- c(outer(1 + 0:3 / 4, 2^(-1:3)), 16)
fl2 <- function(x) { g <- 2^(floor(log2(x)) - 2); round(x / g) * g }          # round to 3 significant bits
base <- function(main, hi = NULL) {
  P(mar = c(4.5, 1, 3.5, 1)); par(cex.axis = 1.6)
  plot(NULL, xlim = c(0, 16.3), ylim = c(0, 3), yaxt = "n", ylab = "", xlab = "", bty = "n", main = main, xaxt = "n")
  axis(1, at = c(0, 1, 2, 4, 8, 16)); segments(0, 1, 16, 1, lwd = 2, col = "grey60")
  if (!is.null(hi)) { rect(hi, 0.72, 2 * hi, 1.28, col = "#FFCC0066", border = NA); text(1.5 * hi, 0.45, sprintf("gap %g", hi / 4), cex = 1.8, col = orange, font = 2) }
  segments(toy, .8, toy, 1.2, lwd = 5, col = navy)
}
dot <- function(x, y = 1, col = navy, lab = format(x)) { points(x, y, pch = 21, bg = col, cex = 3.2, lwd = 2); text(x, y + .38, lab, cex = 1.8, col = col, font = 2) }
note <- function(s, col = navy, y = 2.7) text(8, y, s, cex = 1.8, col = col, font = 2)
base("A toy computer keeps 3 binary digits: 1.b1b2 x 2^e. These are ALL its numbers from 0.5 to 16")
for (hi in c(1, 2, 4, 8)) base(sprintf("Between %g and %g there are four steps, so the gap is %g", hi, 2 * hi, hi / 4), hi)
base("Task: add 8 + 0.75 + 0.75. The exact answer is 9.5"); dot(9.5, 1, orange)
base("Large number first: 8 + 0.75 = 8.75, but this number does not exist here"); dot(8); dot(8.75, 1.55, orange); arrows(8.12, 1.1, 8.62, 1.45, lwd = 4, col = "grey50", length = .15); note("(8 + 0.75) + 0.75")
base("Round to the nearest number: 8. The 0.75 is lost"); dot(8); points(8.75, 1.55, pch = 21, bg = "white", cex = 3, col = orange, lwd = 3); arrows(8.7, 1.5, 8.15, 1.1, lwd = 4, col = orange, length = .15); note("(8 + 0.75) + 0.75")
base("Add 0.75 again: rounded to 8 again. Final result 8"); dot(8, lab = "8 (computed)"); dot(9.5, 1, orange, "9.5"); note("(8 + 0.75) + 0.75 = 8", orange)
base("Small numbers first: 0.75 + 0.75 = 1.5 exists, so there is no rounding"); dot(1.5); note("(0.75 + 0.75) + 8")
base("Then 1.5 + 8 = 9.5, which is rounded to the nearest number: 10"); dot(9.5, 1.55, orange); arrows(9.55, 1.5, 9.9, 1.15, lwd = 4, col = orange, length = .15); dot(10, lab = ""); note("(0.75 + 0.75) + 8 = 10")
base("The same three numbers: 8 or 10, depending on the order. The exact sum is 9.5"); dot(8, lab = "large first"); dot(10, lab = ""); text(11.2, 1.38, "small first", cex = 1.8, col = navy, font = 2); dot(9.5, 2.2, orange, "exact 9.5")
stopifnot(fl2(fl2(8 + .75) + .75) == 8, fl2(fl2(.75 + .75) + 8) == 10)


# Machine Epsilon: The Size of One Rounding Error -----------------------------

eps <- .Machine$double.eps
c(1 + eps == 1, 1 + eps / 2 == 1)
gap <- function(x) 2^(floor(log2(abs(x))) - 52)          # distance to the next number
sapply(c(one = 1, thousand = 1e3, billion = 1e9, "10^18" = 1e18), gap)


# Example 13.1: Identical and Nearly Equal ------------------------------------

.2 - (.3 - .1)
isTRUE(all.equal(.2, .3 - .1))
all.equal(.2, .3)       # not a logical
isTRUE(all.equal(.2, .3))

x <- 1:4
y <- 2
x == y            # not a single logical
identical(x, y)
identical(y, 2)


# Example 13.2: Ratio of Two Large Numbers ------------------------------------

n <- 400
gamma((n - 1) / 2) / (sqrt(pi) * gamma((n - 2) / 2))              # Inf / Inf
exp(lgamma((n - 1) / 2) - lgamma((n - 2) / 2)) / sqrt(pi)         # logs first

set.seed(4750); x <- rnorm(1000)
c(likelihood = prod(dnorm(x)), log.likelihood = sum(dnorm(x, log = TRUE)),
  zero.after = which(cumprod(dnorm(x)) == 0)[1])       # so many factors are enough


# When We Need a Sum: Log-Sum-Exp ---------------------------------------------

a <- c(-1000, -1001, -1003)
exp(a) / sum(exp(a))                          # 0 / 0

log_sum_exp <- function(a) { m <- max(a); m + log(sum(exp(a - m))) }
c(log.sum = log_sum_exp(a), posterior = exp(a - log_sum_exp(a)))


# Addition Is Not Associative -------------------------------------------------

set.seed(4750)
n <- 1000; M <- 2^100
A <- rnorm(n, mean = M, sd = M)
B <- rnorm(n, mean = -M, sd = M)
err <- max(abs(A + B - A - B))
c(good = max(abs(A - A + B - B)),
  bad = err, bad.relative = err / M)

N <- 1e6; up <- down <- 0
for (k in seq(1, N)) up <- up + 1 / k^2
for (k in seq(N, 1)) down <- down + 1 / k^2
exact <- pi^2 / 6 - 1 / N + 1 / (2 * N^2)
c(large.first = up - exact,
  small.first = down - exact)


# Checking the Activity -------------------------------------------------------

fl <- function(x) signif(x, 3)                                # our three-digit computer
add <- function(v) Reduce(function(s, a) fl(s + a), v)        # rounds after every step
x <- c(107, 108, 109); n <- 3; xbar <- fl(add(x) / n)
A <- fl(add(fl(fl(x - xbar)^2)) / (n - 1))
B <- fl(fl(add(fl(x^2)) - fl(n * fl(xbar^2))) / (n - 1))
c(A = A, B = B, exact = var(x))
r1 <- fl(sqrt(401)); r0 <- fl(sqrt(400))
c(difference = fl(r1 - r0), rewritten = fl(1 / fl(r1 + r0)), exact = sqrt(401) - 20)

c(1 - pnorm(9), pnorm(9, lower.tail = FALSE))              # a small p-value
c(log(1 + 1e-17), log1p(1e-17))                            # log(1 + x) for small x


# Two Formulas for the Sample Variance ----------------------------------------

shortcut <- function(x) {
  n <- length(x); s1 <- s2 <- 0
  for (v in x) {
    s1 <- s1 + v
    s2 <- s2 + v^2
  }
  (s2 - s1^2 / n) / (n - 1)
}

var_online <- function(x) {
  m <- S <- 0
  for (k in seq_along(x)) {
    d <- x[k] - m; m <- m + d / k
    S <- S + d * (x[k] - m)
  }
  S / (length(x) - 1)
}

set.seed(4750); z <- rnorm(1000)
shift <- c("0" = 0, "1e4" = 1e4, "1e6" = 1e6, "1e8" = 1e8, "1e10" = 1e10)
all3 <- function(x) c(shortcut = shortcut(x), online = var_online(x), var = var(x))
sapply(shift, function(M) all3(z + M))


# Example 13.3: Taylor Expansion ----------------------------------------------

a0 <- pi / 6
a <- numeric(24); a[1] <- -a0^3 / 6
for (i in 2:24)
  a[i] <- -a0^2 * a[i-1] / ((2*i + 1) * (2*i))
a0 + sum(a)

K <- 2 * (0:24) + 1
i <- rep(c(1, -1), length = 25)
sum(i * (pi / 6)^K / factorial(K))

abs(cumsum(i * (pi / 6)^K / factorial(K)) - 0.5)[1:6]


# A Series That Fails: e^ at x=-20 --------------------------------------------

exp_series <- function(x, K = 120) {
  term <- s <- 1
  for (k in 1:K) { term <- term * x / k; s <- s + term }
  s
}
c(series = exp_series(-20), rewritten = 1 / exp_series(20), exp = exp(-20))
max(20^(0:60) / factorial(0:60))                   # the largest term


# Smaller h Is Better, Until It Is Not ----------------------------------------

hs <- 10^-(1:15); f <- exp; ex <- exp(1)
fwd <- abs((f(1 + hs) - f(1)) / hs - ex); ctr <- abs((f(1 + hs) - f(1 - hs)) / (2 * hs) - ex)
digs <- function(v, y, same, lab) { ch <- strsplit(sprintf("%.15f", v), "")[[1]]; text(0.02, y + .09, lab, adj = 0, cex = 1.5, font = 2, col = navy)
  text(seq(.05, .95, length = 17), y, ch, cex = 2.1, family = "mono", font = 2, col = ifelse(seq_along(ch) <= same, "grey65", orange)) }
for (j in seq_along(hs)) {
  P(mfrow = c(1, 2), mar = c(2, 1, 3.5, 1))
  a <- strsplit(sprintf("%.15f", f(1 + hs[j])), "")[[1]]; b <- strsplit(sprintf("%.15f", f(1)), "")[[1]]
  same <- which(a != b)[1] - 1; left <- min(16, 17 - same)
  plot(NULL, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "", main = sprintf("h = 1e-%d: %d digit%s left after the subtraction", j, left, if (left > 1) "s are" else " is"))
  digs(f(1 + hs[j]), .74, same, "f(1 + h)"); digs(f(1), .48, same, "f(1)")
  text(.02, .27, sprintf("forward difference  %.10f", (f(1 + hs[j]) - f(1)) / hs[j]), adj = 0, cex = 1.6, font = 2); text(.02, .12, sprintf("true derivative        %.10f", ex), adj = 0, cex = 1.6, font = 2, col = "grey40")
  par(mar = c(5, 5, 3.5, 1)); i <- 1:j
  word <- if (j <= 7) "truncation error, falls with h" else if (j == 8) "the best h: both errors are small" else "rounding error, grows like 1/h"
  plot(NULL, xlim = c(1e-15, 1e-1), ylim = c(1e-12, 1), log = "xy", xlab = "h", ylab = "absolute error", main = paste("Forward:", word))
  abline(v = sqrt(2.2e-16), lty = 3, lwd = 2, col = "grey60")
  lines(hs[i], fwd[i], type = "b", pch = 19, cex = 1.8, lwd = 4, col = navy); lines(hs[i], ctr[i], type = "b", pch = 17, cex = 1.8, lwd = 3, col = orange)
  legend("bottomleft", c("forward", "central"), col = c(navy, orange), pch = c(19, 17), lwd = 4, bty = "n", cex = 1.5)
}


# Choosing h ------------------------------------------------------------------

num_deriv <- function(f, x, method = "central") {
  eps <- .Machine$double.eps
  h <- pmax(1, abs(x)) * (if (method == "central") eps^(1/3) else eps^(1/2))
  h <- (x + h) - x                                 # now x + h - x is exactly h
  if (method == "central") (f(x + h) - f(x - h)) / (2 * h) else (f(x + h) - f(x)) / h
}
x <- c(0.5, 1, 2); exact <- -x * dnorm(x)           # derivative of the normal density
rbind(central = num_deriv(dnorm, x) - exact,
      forward = num_deriv(dnorm, x, method = "forward") - exact)


# Examples 13.4 - 13.5: Derivative of the Zeta Function -----------------------

zeta.deriv <- function(a) {                            # five Stieltjes constants
  g <- c(-.7281584548367672e-1, -.9690363192872318e-2, .2053834420303346e-2,
         .2325370065467300e-2, .7933238173010627e-3)
  -1 / (a - 1)^2 + sum(c(-1, 1, -1, 1, -1) * g * (a - 1)^(0:4) / factorial(0:4))
}
zeta <- function(a, N = 20)                            # N - 1 terms + the rest
  sum((1:(N - 1))^-a) + N^(1 - a) / (a - 1) + N^-a / 2 + a * N^(-a - 1) / 12
z <- c(1.001, 2, 5); h <- .Machine$double.eps^0.5
dq <- sapply(z, function(a) (zeta(a + h) - zeta(a - h)) / (2 * h))
print(cbind(z, dz = sapply(z, zeta.deriv), dq), digits = 7)


# Into the Package: CompStat 0.0.22 -------------------------------------------

# (not run on the slide)
# # remotes::install_github("mmadoliat/CompStat@main")
# library(CompStat)
# log_sum_exp(c(-1000, -1001, -1003))
# num_deriv(sin, x = pi / 3)                          # cos(pi / 3) = 0.5
# var_online(1e9 + c(4, 7, 13, 16))                   # 30, not 0

