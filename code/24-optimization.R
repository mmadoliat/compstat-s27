# MATH 4750 / MSSC 5750 Computational Statistics: Optimization in R
# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/24-optimization.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 24: Optimization in R -----------------------------------------------

library(stats4); library(boot)
navy <- "#003366"; gold <- "#FFCC00"; sky <- "#A7D5E8"; orange <- "#e36414"; pink <- "#F26BAA"


# Two Students, Two Answers ---------------------------------------------------

x <- c(2.1, 2.9, 3.4, 9.6, 10.1)
nll <- function(theta) sum(log(1 + (x - theta)^2))      # minus log-likelihood + constant
ana <- optim(par = mean(x), fn = nll, method = "BFGS")  # Ana starts at the mean
ben <- optim(par = max(x), fn = nll, method = "BFGS")   # Ben starts at the last reading
rbind(ana = unlist(ana[c("par", "convergence")]),
      ben = unlist(ben[c("par", "convergence")]))


# Example 14.1: One-Dimensional Optimization ----------------------------------

f <- function(x)
  log(x + log(x)) / log(1 + x)
o <- optimize(f, lower = 4, upper = 8,
              maximum = TRUE)
unlist(o)

par(mfrow = c(1, 1), mar = c(5, 5, 1, 1))
curve(f(x), from = 2, to = 15, ylab = "f(x)", lwd = 4, col = navy, cex.lab = 1.6, cex.axis = 1.4, n = 300)
rect(4, 0, 8, 2, col = "#A7D5E855", border = NA)
abline(v = o$maximum, lty = 2, lwd = 3, col = orange); points(o$maximum, o$objective, pch = 19, cex = 2.2, col = orange)


# Golden-Section Search, Step by Step -----------------------------------------

g <- function(x) -f(x); phi <- (sqrt(5) - 1) / 2
a <- 2.5; b <- 12; x1 <- b - phi * (b - a); x2 <- a + phi * (b - a); new <- "both"
par(mfrow = c(1, 1), mar = c(5, 5.5, 3.5, 1))
for (k in 0:9) {
  left <- g(x1) < g(x2)
  curve(g(x), from = 2.5, to = 12, n = 400, lwd = 4, col = navy, ylim = c(-1.0575, -1.005), ylab = "g(x) = -f(x)", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.5,
        main = sprintf("Step %d: bracket [%.2f, %.2f]. g(x1) %s g(x2), so drop the part %s", k, a, b, if (left) "<" else ">", if (left) "right of x2" else "left of x1"))
  rect(a, -2, b, 0, col = "#A7D5E855", border = NA); abline(v = c(a, b), lwd = 3, col = navy)
  drop <- if (left) c(x2, b) else c(a, x1); rect(drop[1], -2, drop[2], 0, col = "#80808055", border = NA)
  p <- c(x1, x2); col <- if (new == "both") c(orange, orange) else if (new == "x1") c(orange, gold) else c(gold, orange)
  segments(p, -2, p, g(p), lwd = 2, lty = 2); points(p, g(p), pch = 21, bg = col, cex = 2.8, lwd = 2)
  if (k < 4) text(p, g(p) + .0042, c("x1", "x2"), cex = 1.5, font = 2)
  legend("topright", c("new evaluation", "reused from the last step"), pch = 21, pt.bg = c(orange, gold), pt.cex = 2.2, cex = 1.35, bg = "white", box.col = "grey80", inset = .01)
  if (left) { b <- x2; x2 <- x1; x1 <- b - phi * (b - a); new <- "x1" } else { a <- x1; x1 <- x2; x2 <- a + phi * (b - a); new <- "x2" }
}


# Golden-Section Search in Ten Lines ------------------------------------------

golden <- function(f, a, b, tol = 1e-6) {                  # minimize f on [a, b]
  phi <- (sqrt(5) - 1) / 2;  k <- 0
  x1 <- b - phi * (b - a);   f1 <- f(x1)
  x2 <- a + phi * (b - a);   f2 <- f(x2)
  while (b - a > tol) {
    if (f1 < f2) { b <- x2; x2 <- x1; f2 <- f1; x1 <- b - phi * (b - a); f1 <- f(x1) }
    else         { a <- x1; x1 <- x2; f1 <- f2; x2 <- a + phi * (b - a); f2 <- f(x2) }
    k <- k + 1
  }
  c(par = (a + b) / 2, iter = k)
}

golden(function(x) -f(x), 4, 8)


# Example 14.2: How Good Is the MLE? ------------------------------------------

m <- 20000; est <- matrix(0, m, 2)
obj <- function(lambda, xbar, logx.bar)
  digamma(lambda * xbar) -
    logx.bar - log(lambda)
set.seed(4750)
for (i in 1:m) {
  s <- rgamma(200, 5, 2); xbar <- mean(s)
  u <- uniroot(obj, c(.001, 10e5), xbar,
               mean(log(s)))$root
  est[i, ] <- c(xbar * u, u)
}

ML <- colMeans(est); ML
apply(est, 2, sd)

par(mfrow = c(2, 1), mar = c(4.8, 5, 1, 1))
hist(est[, 1], breaks = "scott", freq = FALSE, xlab = "r", main = "", col = sky, border = "white", cex.lab = 1.6, cex.axis = 1.4)
points(ML[1], 0, cex = 2, pch = 19, col = orange, xpd = NA); abline(v = 5, lwd = 3, lty = 2, col = navy)
hist(est[, 2], breaks = "scott", freq = FALSE, xlab = expression(lambda), main = "", col = gold, border = "white", cex.lab = 1.6, cex.axis = 1.4)
points(ML[2], 0, cex = 2, pch = 19, col = orange, xpd = NA); abline(v = 2, lwd = 3, lty = 2, col = navy)


# mle(): Estimates With Standard Errors ---------------------------------------

library(stats4);  set.seed(4750)
x <- rgamma(200, shape = 5, rate = 2)                     # one sample
minuslogl <- function(r, lambda)
  -sum(dgamma(x, shape = r, rate = lambda, log = TRUE))
start <- list(r = mean(x)^2 / var(x), lambda = mean(x) / var(x))    # method of moments
fit <- mle(minuslogl, start = start)
cbind(summary(fit)@coef, confint(profile(fit)))


# Newton's Method: Replace \ell by a Parabola ---------------------------------

par(mfrow = c(1, 1), mar = c(5, 5, 3, 1))
l <- function(t) log(t) - 4 * t; t0 <- .13; d1 <- 1 / t0 - 4; d2 <- -1 / t0^2; t1 <- t0 - d1 / d2
curve(l(x), .06, .42, lwd = 4, col = navy, xlab = expression(theta), ylab = expression(l(theta)), ylim = c(-3.1, -2.2), cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.5, main = "One Newton step")
curve(l(t0) + d1 * (x - t0) + d2 * (x - t0)^2 / 2, add = TRUE, lwd = 4, lty = 2, col = orange)
points(c(t0, t1), c(l(t0), l(t0) + d1 * (t1 - t0) + d2 * (t1 - t0)^2 / 2), pch = 19, cex = 2.2, col = c(navy, orange))
segments(c(t0, t1), -4, c(t0, t1), c(l(t0), l(t0) + d1 * (t1 - t0) + d2 * (t1 - t0)^2 / 2), lty = 3, lwd = 3)
text(c(t0, t1), -3.08, c(expression(theta[k]), expression(theta[k + 1])), pos = 4, cex = 1.7)
legend("topright", c("log-likelihood", "parabola"), col = c(navy, orange), lwd = 4, lty = 1:2, cex = 1.4, bty = "n")


# Gradient Descent and Newton on the Gamma Likelihood -------------------------

sl <- mean(log(x)); mx <- mean(x)
fn <- function(t) -(t[1] * log(t[2]) - lgamma(t[1]) + (t[1] - 1) * sl - t[2] * mx)
gr <- function(t) c(digamma(t[1]) - log(t[2]) - sl, mx - t[1] / t[2])
he <- function(t) matrix(c(trigamma(t[1]), -1 / t[2], -1 / t[2], t[1] / t[2]^2), 2)
t0 <- c(2, .5); K <- 400; GD <- NT <- matrix(t0, K + 1, 2, byrow = TRUE)
for (k in 1:K) { GD[k + 1, ] <- GD[k, ] - .5 * gr(GD[k, ]); NT[k + 1, ] <- NT[k, ] - solve(he(NT[k, ]), gr(NT[k, ])) }
best <- fn(NT[K + 1, ]); gG <- apply(GD, 1, fn) - best; gN <- pmax(apply(NT, 1, fn) - best, 1e-16)
rr <- seq(.8, 7, length = 120); ll <- seq(.25, 3, length = 120); z <- outer(rr, ll, Vectorize(function(a, b) fn(c(a, b)) - best))
par(mfrow = c(1, 2))
for (k in c(0:6, 10, 20, 50, 100, 200, 400)) {
  kn <- min(k, 6); par(mar = c(5, 5, 3.5, 1))
  contour(rr, ll, z, levels = c(.002, .01, .03, .08, .2, .4, .8, 1.5, 3), drawlabels = FALSE, col = "grey60", xlab = "r", ylab = expression(lambda), cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.45,
          main = if (k == 0) "Same start for both: (2, 0.5)" else if (k <= 6) sprintf("Step %d: Newton is at (%.2f, %.2f)", k, NT[k + 1, 1], NT[k + 1, 2]) else sprintf("Step %d: gradient descent at (%.2f, %.2f)", k, GD[k + 1, 1], GD[k + 1, 2]))
  points(NT[K + 1, 1], NT[K + 1, 2], pch = 3, cex = 2.5, lwd = 4)
  lines(GD[1:(k + 1), 1], GD[1:(k + 1), 2], type = "o", pch = 19, col = orange, lwd = 2, cex = 1.2); lines(NT[1:(kn + 1), 1], NT[1:(kn + 1), 2], type = "o", pch = 17, col = navy, lwd = 4, cex = 1.8)
  legend("topleft", c("gradient descent, step 0.5", "Newton"), col = c(orange, navy), pch = c(19, 17), lwd = 3, cex = 1.25, bty = "n")
  par(mar = c(5, 7, 3.5, 1))
  plot(0:k, gG[1:(k + 1)], log = "y", type = "o", pch = 19, col = orange, lwd = 2, xlim = c(0, max(10, k)), ylim = c(1e-10, 1), xlab = "step", ylab = "", yaxt = "n", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.45,
       main = sprintf("Gap: Newton %s, gradient descent %.0e", if (gN[kn + 1] < 1e-10) "< 1e-10" else sprintf("%.0e", gN[kn + 1]), gG[k + 1]))
  axis(2, 10^c(0, -2, -4, -6, -8, -10), c("1", "1e-2", "1e-4", "1e-6", "1e-8", "1e-10"), las = 1, cex.axis = 1.2); mtext("f - minimum", 2, line = 5, cex = 1.5)
  lines(0:kn, pmax(gN[1:(kn + 1)], 1e-10), type = "o", pch = 17, col = navy, lwd = 4, cex = 1.6)
}


# Checking the Activity -------------------------------------------------------

xbar <- 4; lambda <- c(A = 0.10, B = 0.40, C = 0.60); eta <- log(0.60)
tab <- c(k = 0, lambda, error.A = 0.10 - 1 / xbar, C.log = 0.60)
for (k in 1:4) {
  lambda <- lambda * (2 - lambda * xbar)         # Newton step for lambda
  eta <- eta - 1 + 1 / (xbar * exp(eta))         # Newton step for eta = log(lambda)
  tab <- rbind(tab, c(k, lambda, lambda["A"] - 1 / xbar, exp(eta)))
}
rownames(tab) <- NULL; round(tab, 5)


# Example 14.3: Two-Dimensional Optimization ----------------------------------

LL <- function(theta, sx, slogx, n) {
  r <- theta[1]
  lambda <- theta[2]
  loglik <- n * r * log(lambda) + (r - 1) * slogx -
    lambda * sx - n * log(gamma(r))
  - loglik
}
out <- optim(c(1, 1), LL, sx = sum(x), slogx = sum(log(x)), n = length(x))
c(par = out$par, value = out$value, convergence = out$convergence)


# Which Method Should I Use? --------------------------------------------------

gr.LL <- function(theta, sx, slogx, n)          # gradient of LL
  c(n * digamma(theta[1]) - n * log(theta[2]) - slogx, sx - n * theta[1] / theta[2])
run <- function(...) {
  o <- optim(c(2, 0.5), LL, sx = sum(x), slogx = sum(log(x)), n = length(x), ...)
  c(r = o$par[1], lambda = o$par[2], value = o$value, o$counts, code = o$convergence)
}
rbind("Nelder-Mead"      = run(),  "BFGS" = run(method = "BFGS"),
      "BFGS + gradient"  = run(gr = gr.LL, method = "BFGS"),
      "L-BFGS-B, bounds" = run(gr = gr.LL, method = "L-BFGS-B", lower = c(.01, .01)))


# Reparametrize Instead of Constraining ---------------------------------------

LL2 <- function(eta)
  -sum(dgamma(x, shape = exp(eta[1]), rate = exp(eta[2]), log = TRUE))
fit2 <- optim(c(0, 0), LL2, method = "BFGS", hessian = TRUE)
theta.hat <- exp(fit2$par)                          # back to r and lambda
se.eta <- sqrt(diag(solve(fit2$hessian)))           # se of log r and log lambda
rbind(estimate = theta.hat, se = theta.hat * se.eta)


# Local Optima: Back to Ana and Ben -------------------------------------------

xs <- c(2.1, 2.9, 3.4, 9.6, 10.1); nll <- function(theta) sum(log(1 + (xs - theta)^2))
par(mfrow = c(1, 2), mar = c(5, 5, 3, 1))
th <- seq(-4, 16, .02); plot(th, -sapply(th, nll), type = "l", lwd = 4, col = navy, xlab = expression(theta), ylab = "log-likelihood", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.6, main = "Two peaks", ylim = c(-22, -7))
rug(xs, lwd = 4, col = orange, ticksize = .06); points(c(ana$par, ben$par), -c(ana$value, ben$value), pch = 19, cex = 2.2, col = c(gold, pink)); text(c(ana$par, ben$par), -c(ana$value, ben$value), c("Ana", "Ben"), pos = 4, cex = 1.6, offset = 1)
s <- seq(-4, 16, .1); e <- sapply(s, function(a) optim(a, nll, method = "BFGS")$par)
plot(s, e, pch = 19, cex = .8, col = navy, xlab = "starting value", ylab = "answer of optim()", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.6, main = "The start decides", ylim = c(1, 12)); abline(v = c(mean(xs), max(xs)), lty = 2, lwd = 3, col = c(gold, pink))
text(c(mean(xs), max(xs)), 1.6, c("Ana", "Ben"), pos = 4, cex = 1.5)

fits <- lapply(seq(-2, 14, by = 2), optim, fn = nll, method = "BFGS")   # 9 starts
best <- fits[[which.min(sapply(fits, function(o) o$value))]]            # keep the best
c(best = best$par, value = best$value, optimize = optimize(nll, c(0, 15))$minimum)


# Simulated Annealing: method = "SANN" ----------------------------------------

rough <- function(u) sum(u^2) / 20 - cos(3 * u[1]) * cos(3 * u[2])     # minimum: -1
set.seed(4750)
starts <- matrix(runif(40, -4, 4), 20)                                 # 20 starts
value <- function(...) apply(starts, 1, function(s) optim(s, rough, ...)$value)
bfgs <- value(method = "BFGS")
sann <- value(method = "SANN", control = list(maxit = 5000))

par(mfrow = c(1, 1), mar = c(4.8, 6, .5, 1))
boxplot(list(BFGS = bfgs, SANN = sann), horizontal = TRUE, col = c(sky, gold), las = 1, cex.axis = 1.5, xlab = "value of the function at the end", cex.lab = 1.5)


# Example 14.4: A Mixture of Three Gamma Distributions ------------------------

LL <- function(lambda, y) {
  lambda3 <- 1 - sum(lambda)                 # the lambdas add to 1
  f1 <- dgamma(y, shape = 1/2, rate = 1 / (2 * lambda[1]))
  f2 <- dgamma(y, shape = 1/2, rate = 1 / (2 * lambda[2]))
  f3 <- dgamma(y, shape = 1/2, rate = 1 / (2 * lambda3))
  -sum(log(f1 / 3 + f2 / 3 + f3 / 3))        # minus log-likelihood of the mixture
}
set.seed(543, sample.kind = "Rounding")      # sampler of R < 3.6, data of the book
lam <- sample(c(.6, .25, .15), size = 2000, replace = TRUE)
y <- rgamma(2000, shape = .5, rate = 1 / (2 * lam))

opt <- optim(c(.5, .3), LL, y = y)
c(lambda = c(opt$par, 1 - sum(opt$par)), value = opt$value, code = opt$convergence)

RNGkind(sample.kind = "Rejection")


# Example 14.6: The Simplex Method --------------------------------------------

library(boot)                 # for simplex()
A1 <- rbind(c(-2, 1, 1), c(4, -1, 3))
b1 <- c(1, 3)
a <- c(2, 2, 3)
s <- simplex(a = a, A1 = A1, b1 = b1,
             maxi = TRUE)
c(s$soln, value = unname(s$value))

M <- rbind(A1, diag(3)); rhs <- c(b1, 0, 0, 0)
V <- t(apply(combn(5, 3), 2, function(k) if (abs(det(M[k, ])) > 1e-9) solve(M[k, ], rhs[k]) else rep(NA, 3)))
ok <- apply(V, 1, function(v) !anyNA(v) && all(v >= -1e-9) && all(A1 %*% v <= b1 + 1e-9))
V <- unique(round(V[ok, ], 6)); V <- cbind(V, V %*% a); V <- V[order(V[, 4]), ]
dimnames(V) <- list(rep("", nrow(V)), c("x", "y", "z", "value")); V


# Example 14.7: The Morra Game (Read at Home) ---------------------------------

S <- expand.grid(guess = 1:3, show = 1:3)
payoff <- function(i, j) {                       # gain of player 1
  right1 <- S$guess[i] == S$show[j];  right2 <- S$guess[j] == S$show[i]
  (right1 - right2) * (S$show[i] + S$show[j])
}
A <- outer(1:9, 1:9, payoff)                     # Table 14.1
dimnames(A) <- rep(list(paste0(S$show, "-", S$guess)), 2)
A[1:4, ]


# Example 14.7: Solving the Game (Read at Home) -------------------------------

solve.player1 <- function(A) {               # first half of solve.game() in the book
  min.A <- min(A);  max.A <- max(A - min.A)
  B <- (A - min.A) / max.A                   # payoffs in [0, 1], so v >= 0
  m <- nrow(B);  n <- ncol(B)
  s <- simplex(a = c(rep(0, m), 1), maxi = TRUE, n.iter = n^3,
               A1 = cbind(-t(B), 1), b1 = rep(0, n),       # gain >= v for all j
               A3 = t(c(rep(1, m), 0)), b3 = 1)            # probabilities add to 1
  list(x = unname(s$soln[1:m]), v = unname(s$soln[m + 1]) * max.A + min.A)
}
sol <- solve.player1(A)
data.frame(strategy = colnames(A), x = sol$x, x.61 = 61 * sol$x)[sol$x > 1e-8, ]


# Into the Package: CompStat 0.0.24 -------------------------------------------

# (not run on the slide)
# # remotes::install_github("mmadoliat/CompStat@main")
# library(CompStat)
# newton_opt(gr   = function(l) -(1 / l - 4),       # gradient of minus the log-likelihood
#            hess = function(l) 1 / l^2,            # and its second derivative
#            x0   = 0.1)$trace

