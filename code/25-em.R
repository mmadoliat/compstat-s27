# MATH 4750 / MSSC 5750 Computational Statistics: The EM Algorithm
# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/25-em.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 25: The EM Algorithm ------------------------------------------------

navy <- "#003366"; gold <- "#FFCC00"; sky <- "#A7D5E8"; orange <- "#e36414"; pink <- "#F26BAA"


# Example 12.1 (Pawitan): The Model Behind the Table --------------------------

y <- c(10, 22, 15, 23, 17)
X <- cbind(mu     = 1,
           alpha1 = c(1, -1, 1, -1, 1),
           beta1  = c(1, 1, 0, 0, -1),
           beta2  = c(0, 0, 1, 1, -1))
b <- solve(crossprod(X), crossprod(X, y))
round(t(b), 3)


# Fill In, Estimate, Repeat ---------------------------------------------------

Y <- matrix(c(10, 22, 15, 23, 17, NA), nrow = 2);  out <- NULL
Y[2, 3] <- mean(Y, na.rm = TRUE)                                       # start: 17.4
for (k in 1:21) {
  mu <- mean(Y); alpha <- rowMeans(Y) - mu; beta <- colMeans(Y) - mu   # estimate
  out <- rbind(out, c(k = k, y23 = Y[2, 3], mu = mu, a = alpha[1], b = beta[1:2]))
  Y[2, 3] <- mu + alpha[2] + beta[3]                                   # fill in again
}
round(out[c(1, 2, 3, 10, 21), ], 3)


# Example 12.2: E Step and M Step ---------------------------------------------

loglik <- function(theta)
  y[1] * log(2 + theta) + (y[2] + y[3]) * log(1 - theta) + y[4] * log(theta)

y <- c(125, 18, 20, 34)
theta <- 4 * 34 / 197                                   # start: from the last class only
for (k in 1:4) {
  x2 <- y[1] * (theta / 4) / (1 / 2 + theta / 4)        # E step
  theta <- (x2 + y[4]) / (x2 + y[2] + y[3] + y[4])      # M step
  cat(sprintf("iteration %d:  x2 = %.3f  theta = %.5f\n", k, x2, theta))
}


# What the Two Steps Do to the Likelihood -------------------------------------

Q <- function(t, t0) { x2 <- y[1] * t0 / (2 + t0); (x2 + y[4]) * log(t) + (y[2] + y[3]) * log(1 - t) }
M <- function(t0) { x2 <- y[1] * t0 / (2 + t0); (x2 + y[4]) / (x2 + sum(y[2:4])) }
tt <- seq(.02, .97, length = 600); that <- optimize(loglik, c(0, 1), maximum = TRUE, tol = 1e-10)$maximum
pic <- function(t0, stage, k, zoom) {
  t1 <- M(t0); low <- Q(tt, t0) - Q(t0, t0) + loglik(t0)
  par(mar = c(5, 5, 3.5, 1))
  xl <- if (zoom) c(.5, .72) else c(.05, .95); yl <- if (zoom) c(62.5, 67.6) else c(-60, 82)
  plot(tt, loglik(tt), type = "l", lwd = 5, col = navy, xlim = xl, ylim = yl, xlab = expression(theta), ylab = "", cex.lab = 1.7, cex.axis = 1.4, cex.main = 1.4,
       main = if (zoom) "Zoom near the maximum" else switch(stage + 1, sprintf("Start at %.2f", t0), sprintf("Iteration %d, E step: Q touches log L at %.3f", k, t0), sprintf("Iteration %d, M step: go to the peak, %.3f", k, t1)))
  abline(v = that, lty = 3, lwd = 3, col = "grey50")
  if (stage > 0) lines(tt, low, lwd = 4, lty = 2, col = orange)
  points(t0, loglik(t0), pch = 21, bg = if (stage == 2) "white" else gold, cex = 2.6, lwd = 2)
  if (stage == 2) { segments(t1, max(low), t1, loglik(t1), lwd = 4, col = pink); points(t1, max(low), pch = 21, bg = orange, cex = 2.4); points(t1, loglik(t1), pch = 21, bg = gold, cex = 2.6, lwd = 2) }
  if (!zoom) legend("bottomright", c("log L(theta; y)", "Q, shifted to touch", "current value"), lty = c(1, 2, NA), pch = c(NA, NA, 21), pt.bg = gold, lwd = c(5, 4, 2), pt.cex = 2.2, col = c(navy, orange, "black"), cex = 1.3, bty = "n")
}
par(mfrow = c(1, 2)); t0 <- .2
pic(t0, 0, 0, FALSE); pic(t0, 0, 0, TRUE)
for (k in 1:4) { for (st in 1:2) { pic(t0, st, k, FALSE); pic(t0, st, k, TRUE) }; t0 <- M(t0) }


# Checking the Activity -------------------------------------------------------

h <- c(5, 4, 3, 2, 1, 1);  f <- function(t) dbinom(h, 5, t)
ll <- function(theta) sum(log((f(theta[1]) + f(theta[2])) / 2))      # log-likelihood
em.coins <- function(theta) {                          # theta = c(theta.A, theta.B)
  p <- f(theta[1]) / (f(theta[1]) + f(theta[2]))                     # E step
  c(sum(p * h) / (5 * sum(p)), sum((1 - p) * h) / (5 * sum(1 - p)))  # M step
}
theta <- c(2/3, 1/3);  tab <- c(k = 0, A = theta[1], B = theta[2], loglik = ll(theta))
for (k in 1:30) { theta <- em.coins(theta); tab <- rbind(tab, c(k, theta, ll(theta))) }
rownames(tab) <- NULL;  round(tab[c(1, 2, 31), ], 4)


# One EM Step in R ------------------------------------------------------------

log_sum_exp <- function(v) max(v) + log(sum(exp(v - max(v))))      # Lecture 22
em.step <- function(y, prob, mu, sigma) {
  L <- sapply(seq_along(prob), function(j)                         # n x J matrix
    log(prob[j]) + dnorm(y, mu[j], sigma[j], log = TRUE))
  log.f <- apply(L, 1, log_sum_exp)                                # log density
  p.hat <- exp(L - log.f)                                          # E step
  n.j <- colSums(p.hat);  mu <- colSums(p.hat * y) / n.j           # M step
  sigma <- sqrt(colSums(p.hat * outer(y, mu, "-")^2) / n.j)
  list(prob = n.j / length(y), mu = mu, sigma = sigma, p.hat = p.hat,
       loglik = sum(log.f))
}

em.step(c(60, 1000), prob = c(.3, .7), mu = c(55, 80), sigma = c(4, 7))$p.hat    # no NaN


# Old Faithful, Step by Step --------------------------------------------------

waiting <- read.csv("data/geyser.csv")$waiting
trace <- list(list(prob = c(.5, .5), mu = c(50, 60), sigma = c(10, 10)))
for (k in 1:40) { s <- trace[[k]]; trace[[k + 1]] <- em.step(waiting, s$prob, s$mu, s$sigma) }
llk <- sapply(trace[-1], function(s) s$loglik)
set.seed(1); jit <- runif(length(waiting), -.0125, -.0015); jx <- waiting + runif(length(waiting), -.4, .4); u <- seq(35, 115, .25)
pal <- colorRampPalette(c(orange, "#EFD9C7", navy))(101)
show <- function(k, stage) {
  s <- trace[[k + (stage == "M")]]; p <- if (k == 0) NULL else trace[[k + 1]]$p.hat[, 2]
  par(mar = c(5, 1, 3.5, 1))
  hist(waiting, breaks = seq(40, 110, 2.5), freq = FALSE, col = "grey90", border = "white", ylim = c(-.013, .056), xlim = c(38, 112), yaxt = "n", ylab = "", xlab = "waiting time (minutes)", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.4,
       main = if (k == 0) "Start: means 50 and 60, sd 10" else if (stage == "E") sprintf("Iteration %d, E step: color = P(navy group)", k) else sprintf("Iteration %d, M step: means %.1f and %.1f, sd %.1f and %.1f", k, s$mu[1], s$mu[2], s$sigma[1], s$sigma[2]))
  points(jx, jit, pch = 21, cex = 1.2, bg = if (is.null(p)) "white" else pal[1 + round(100 * p)], col = "grey40")
  lines(u, s$prob[1] * dnorm(u, s$mu[1], s$sigma[1]), lwd = 5, col = orange); lines(u, s$prob[2] * dnorm(u, s$mu[2], s$sigma[2]), lwd = 5, col = navy)
  par(mar = c(5, 5, 3.5, 1)); shown <- if (stage == "M") k + 1 else max(k, 1)
  plot(seq_len(shown) - 1, llk[seq_len(shown)], type = "o", pch = 19, lwd = 3, cex = 1.6, col = navy, xlim = c(0, 12), ylim = c(-1240, -1150), xlab = "iteration", ylab = "log-likelihood", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.4,
       main = if (llk[shown] < -1240) sprintf("log-likelihood %.1f (below the plot)", llk[shown]) else sprintf("log-likelihood %.1f", llk[shown]))
  abline(h = max(llk), lty = 3, lwd = 3, col = "grey50")
}
par(mfrow = c(1, 2)); show(0, "M")
for (k in 1:3) { show(k, "E"); show(k, "M") }
for (k in c(4:10, 12)) show(k, "M")


# Example 12.3: Results for Old Faithful --------------------------------------

s <- list(prob = c(.3, .7), mu = c(55, 80), sigma = c(4, 7));  tab <- NULL
for (k in 1:25) {
  s <- em.step(waiting, s$prob, s$mu, s$sigma)
  tab <- rbind(tab, c(k = k, pi1 = s$prob[1], mu1 = s$mu[1], sigma1 = s$sigma[1],
                      mu2 = s$mu[2], sigma2 = s$sigma[2], loglik = s$loglik))
}
print(tab[c(1, 2, 3, 10, 25), ], digits = 5)


# Soft and Hard Assignment ----------------------------------------------------

par(mfrow = c(1, 2), mar = c(4.8, 5, 2.5, 1))
hist(waiting, breaks = seq(40, 110, 5), freq = FALSE, col = "grey88", border = "white", xlab = "waiting time (minutes)", main = "Fitted density", ylim = c(0, .042), cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.6)
c1 <- s$prob[1] * dnorm(u, s$mu[1], s$sigma[1]); c2 <- s$prob[2] * dnorm(u, s$mu[2], s$sigma[2])
lines(u, c1 + c2, lwd = 6, col = gold); lines(u, c1, lwd = 4, lty = 2, col = orange); lines(u, c2, lwd = 4, lty = 2, col = navy)
km <- kmeans(waiting, c(55, 80)); cut <- mean(km$centers)
plot(u, c1 / (c1 + c2), type = "l", lwd = 5, col = orange, xlim = c(40, 110), xlab = "waiting time (minutes)", ylab = "P(short group)", main = "Who belongs to the short group?", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.6)
lines(c(40, cut, cut, 110), c(1, 1, 0, 0), lwd = 3, lty = 2, col = navy); abline(v = 65, lwd = 2, lty = 3)
legend("topright", c("EM: probability", "K-means: yes or no"), col = c(orange, navy), lwd = c(5, 3), lty = 1:2, cex = 1.4, bty = "n", inset = .02)


# A Trap: The Likelihood Has No Maximum ---------------------------------------

sigma1 <- 10^c(0, -1, -2, -4, -8, -16)
ll <- sapply(sigma1, function(s1)
  sum(log(0.05 * dnorm(waiting, 50, s1) +
          0.95 * dnorm(waiting, mean(waiting), sd(waiting)))))
round(setNames(ll, paste("sd", sigma1)), 1)


# How Many Components? --------------------------------------------------------

fit.k <- function(J, y) {
  mu <- quantile(y, (1:J - 0.5) / J)  # start
  prob <- rep(1/J, J); sigma <- rep(sd(y)/J, J)
  for (k in 1:1000) {
    s <- em.step(y, prob, mu, sigma)
    prob <- s$prob;  mu <- s$mu
    sigma <- pmax(s$sigma, 1)         # limit
  }
  c(J = J, loglik = s$loglik, BIC =
    (3*J - 1) * log(length(y)) - 2*s$loglik)
}

tab <- t(sapply(1:5, fit.k, waiting))
print(tab, digits = 5)


# Rizzo, Example 14.5: Three Gamma Components ---------------------------------

suppressWarnings(set.seed(543, sample.kind = "Rounding"))
lam <- sample(c(.6, .25, .15), size = 2000, replace = TRUE)
y <- rgamma(2000, shape = .5, rate = 1 / (2 * lam))
RNGkind(sample.kind = "Rejection")

N <- 10000; L <- c(.5, .4, .1)                 # y: the 2000 values of Example 14.4
tol <- .Machine$double.eps^0.5; L.old <- L + 1
for (j in 1:N) {
  f <- sapply(L, function(l) dgamma(y, shape = 1/2, rate = 1 / (2 * l)))
  post <- f / rowSums(f)                       # E step: posterior probabilities
  L <- colSums(post * y) / colSums(post)       # M step: weighted means
  L <- L / sum(L)                              # the lambdas add to 1
  if (sum(abs(L - L.old) / L.old) < tol) break
  L.old <- L
}
c(lambda = L, iterations = j)


# Pros and Cons ---------------------------------------------------------------

logL <- function(theta) 125 * log(2 + theta) + 38 * log(1 - theta) + 34 * log(theta)
H <- optimHess(0.62682, logL)                 # second derivative at the EM solution
c(theta = 0.62682, se = sqrt(1 / -H[1, 1]))


# How Fast Is EM? The Missing Information Principle ---------------------------

y <- c(125, 18, 20, 34); that <- 0.6268215; x2 <- y[1] * that / (2 + that)
I.y <- y[1] / (2 + that)^2 + (y[2] + y[3]) / (1 - that)^2 + y[4] / that^2   # observed
I.x <- (x2 + y[4]) / that^2 + (y[2] + y[3]) / (1 - that)^2                  # complete
em <- function(t) { x2 <- y[1] * t / (2 + t); (x2 + y[4]) / (x2 + sum(y[2:4])) }
err <- Reduce(function(t, k) em(t), 1:5, 0.2, accumulate = TRUE) - that     # 5 steps
round(c(missing = 1 - I.y / I.x, ratio = err[-1] / err[-6]), 4)


# Phone Calls in Belgium ------------------------------------------------------

phones <- as.data.frame(MASS::phones); ls.fit <- lm(calls ~ year, phones)

em.t.reg <- function(X, y, k, tol = 1e-10) {
  beta <- solve(crossprod(X), crossprod(X, y)); s2 <- mean((y - X %*% beta)^2)
  repeat {
    w <- drop((k + 1) / (k + (y - X %*% beta)^2 / s2))                 # E step
    old <- beta;  beta <- solve(crossprod(X, w * X), crossprod(X, w * y))      # M step
    s2 <- mean(w * (y - X %*% beta)^2)
    if (max(abs(beta - old)) < tol) return(list(beta = drop(beta), w = w))
  }
}
fit <- em.t.reg(cbind(1, phones$year), phones$calls, k = 2)            # MASS::phones

par(mfrow = c(1, 1), mar = c(4.8, 5, .5, 1))
plot(calls ~ year, phones, pch = 21, cex = 2.6, lwd = 2, bg = grey(1 - fit$w / max(fit$w)), xlab = "year (19..)", ylab = "millions of calls", cex.lab = 1.5, cex.axis = 1.4, ylim = c(-15, 220))
abline(ls.fit, lwd = 5, col = orange, lty = 2); abline(fit$beta, lwd = 5, col = navy)
legend("topleft", c(sprintf("least squares: slope %.2f", coef(ls.fit)[2]), sprintf("EM, t errors, k = 2: slope %.2f", fit$beta[2]), "dark point = large weight"), lwd = c(5, 5, NA), lty = c(2, 1, NA), pch = c(NA, NA, 21), pt.bg = "black", pt.cex = 2.4, col = c(orange, navy, "black"), cex = 1.35, bty = "n")


# Into the Package: CompStat 0.0.25 -------------------------------------------

# (not run on the slide)
# # remotes::install_github("mmadoliat/CompStat@main")
# library(CompStat)
# fit <- em_normal_mix(faithful$waiting, k = 2)       # another Old Faithful data set, in R
# fit[c("p", "mean", "sd")]
# plot(fit$loglik, type = "b")                        # must never go down
# table(fit$posterior[, 1] > 0.5)

