# MATH 4750 / MSSC 5750 Computational Statistics: Monte Carlo Methods for Hypothesis Tests
# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/15-mc-tests.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 15: Monte Carlo Methods for Hypothesis Tests ------------------------

navy <- "#003366"; gold <- "#FFCC00"; sky <- "#A7D5E8"; orange <- "#e36414"; pink <- "#F26BAA"


# A Test Without a Formula ----------------------------------------------------

set.seed(4869); a <- round(rnorm(20, 500, 2), 1); b <- round(rnorm(20, 500, 2.6), 1); A <- a - mean(a); B <- b - mean(b)
par(mar = c(4.8, 8, 1, 1)); plot(NULL, xlim = c(-7.2, 7.2), ylim = c(.5, 2.5), yaxt = "n", ylab = "", xlab = "volume minus machine average (ml)", cex.lab = 1.6, cex.axis = 1.4)
axis(2, 1:2, c("machine B", "machine A"), las = 1, cex.axis = 1.5); abline(v = range(A), lty = 2, lwd = 3, col = navy)
points(A, rep(2, 20), pch = 21, bg = sky, col = navy, cex = 2.8, lwd = 2); ex <- B > max(A) | B < min(A)
points(B, rep(1, 20), pch = 21, bg = ifelse(ex, orange, sky), col = navy, cex = 2.8, lwd = 2)


# The Elements of a Test ------------------------------------------------------

prop.test(c(6, 4), c(25, 25), alternative = "greater", correct = FALSE)$p.value


# Testing a Mean: The z Test --------------------------------------------------

z <- (121.5 - 120) / (5 / sqrt(100))
c(z = z, critical = qnorm(.95), p.value = 1 - pnorm(z))


# We Did Not Reject. Is H_0 True? ---------------------------------------------

se <- 8.4 / sqrt(35)
z <- (31.2 - 33) / se
c(z = z, critical = -qnorm(.95), p.value = pnorm(z))

c(power = pnorm(-qnorm(.95) + (33 - 31) / se))        # P(z < -1.645 when mu = 31)


# Example 7.7: Empirical Type I Error Rate of the t Test ----------------------

n <- 20; alpha <- .05
mu0 <- 500; sigma <- 100
m <- 10000                                   # number of replicates
p <- numeric(m)                              # storage for p-values
set.seed(4750)
for (j in 1:m) {
  x <- rnorm(n, mu0, sigma)                  # H0 is true
  p[j] <- t.test(x, alternative = "greater", mu = mu0)$p.value
}
p.hat <- mean(p < alpha)
c(p.hat = p.hat, se.hat = sqrt(p.hat * (1 - p.hat) / m))


# P-Values Under the Null Hypothesis ------------------------------------------

set.seed(4750); par(mfrow = c(1, 2), mar = c(5, 5, 3, 1))
p1 <- replicate(10000, t.test(rnorm(n, 550, sigma), alternative = "greater", mu = mu0)$p.value)
for (k in 1:2) { v <- list(p, p1)[[k]]; h <- hist(v, breaks = seq(0, 1, .05), plot = FALSE)
  plot(h, col = c(orange, rep(sky, 19)), border = "white", xlab = "p-value", ylab = "samples", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.6, ylim = c(0, if (k == 1) 1500 else 7500),
       main = sprintf("%s: %.1f%% below 0.05", c("H0 true (mean 500)", "H0 false (mean 550)")[k], 100 * mean(v < .05))) }


# Is the t Test Robust? -------------------------------------------------------

t.stat <- function(x, mu0) (mean(x) - mu0) / (sd(x) / sqrt(length(x)))
rate <- function(rgen, m = 10000, n = 20) {
  t <- replicate(m, t.stat(rgen(n), mu0 = 1))
  c(greater = mean(t > qt(.95, n - 1)), less = mean(t < -qt(.95, n - 1)))
}
set.seed(4750)
round(rbind(normal    = rate(function(n) rnorm(n, mean = 1)),
            t5        = rate(function(n) 1 + rt(n, df = 5)),
            lognormal = rate(function(n) rlnorm(n, meanlog = -.5))), 3)


# Example 7.8: A Skewness Test of Normality -----------------------------------

sk <- function(x) {                           # sample skewness coefficient
  xbar <- mean(x)
  m3 <- mean((x - xbar)^3)
  m2 <- mean((x - xbar)^2)
  m3 / m2^1.5
}
n <- c(10, 20, 30, 50, 100, 500)              # sample sizes
cv <- qnorm(.975, 0, sqrt(6 / n))             # critical values from the formula


# Example 7.8: The Result -----------------------------------------------------

cv2 <- qnorm(.975, 0, sqrt(6 * (n - 2) / ((n + 1) * (n + 3))))      # exact variance
m <- 10000
p.reject <- p.reject2 <- numeric(length(n))
set.seed(4750)
for (i in 1:length(n)) {                                # one simulation for each n
  sktests <- replicate(m, sk(rnorm(n[i])))
  p.reject[i]  <- mean(abs(sktests) >= cv[i])
  p.reject2[i] <- mean(abs(sktests) >= cv2[i])
}
tab <- rbind(asymptotic = p.reject, exact.variance = p.reject2)
colnames(tab) <- paste("n =", n); round(tab, 3)


# Two Sampling Distributions Move Apart ---------------------------------------

s <- 100; m0 <- 500; pw <- function(mu, n) 1 - pnorm(qnorm(.95) - (mu - m0) / (s / sqrt(n)))
shade <- function(a, b, mu, se, col) { x <- seq(a, b, length.out = 200); polygon(c(a, x, b), c(0, dnorm(x, mu, se), 0), col = col, border = NA) }
steps <- rbind(cbind(seq(500, 600, 10), 20), cbind(540, c(20, 30, 45, 60, 80, 100))); par(mfrow = c(1, 2))
for (i in seq_len(nrow(steps))) {
  mu <- steps[i, 1]; n <- steps[i, 2]; se <- s / sqrt(n); cr <- m0 + qnorm(.95) * se; P <- pw(mu, n); lo <- 410; hi <- 690; par(mar = c(5, 1, 3.5, 1))
  plot(NULL, xlim = c(lo, hi), ylim = c(0, 1.12 * dnorm(0, 0, se)), yaxt = "n", ylab = "", xlab = "sample mean", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.5,
       main = if (i == 1) "H0 is true: we reject 5% of the time" else if (i <= 11) sprintf("n = 20, true mean %d: power %.2f", mu, P) else sprintf("true mean 540, n = %d: power %.2f", n, P))
  if (mu > m0) { shade(lo, cr, mu, se, "grey85"); shade(cr, hi, mu, se, gold) }
  shade(cr, hi, m0, se, orange); curve(dnorm(x, m0, se), lo, hi, add = TRUE, lwd = 4, col = navy, n = 400)
  if (mu > m0) curve(dnorm(x, mu, se), lo, hi, add = TRUE, lwd = 4, col = "grey40", lty = 2, n = 400)
  abline(v = cr, lwd = 3); legend("topleft", c("H0", if (mu > m0) "truth", expression(alpha), if (mu > m0) c(expression(beta), "power")), bty = "n", cex = 1.35,
    col = c(navy, if (mu > m0) "grey40", orange, if (mu > m0) c("grey70", gold)), lwd = c(4, if (mu > m0) 4, 12, if (mu > m0) c(12, 12)), lty = c(1, if (mu > m0) 2, 1, if (mu > m0) c(1, 1)))
  par(mar = c(5, 5, 3.5, 1))
  if (i <= 11) { plot(steps[1:i, 1], pw(steps[1:i, 1], 20), type = "b", pch = 19, cex = 1.7, lwd = 3, col = navy, xlim = c(500, 600), ylim = c(0, 1), xlab = "true mean", ylab = "power", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.5, main = "Power curve: larger effect, more power"); points(mu, P, pch = 19, cex = 2.6, col = gold)
  } else { plot(steps[12:i, 2], pw(540, steps[12:i, 2]), type = "b", pch = 19, cex = 1.7, lwd = 3, col = navy, xlim = c(20, 100), ylim = c(0, 1), xlab = "sample size n", ylab = "power", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.5, main = "Same effect, more data, more power"); points(n, P, pch = 19, cex = 2.6, col = gold) }
  abline(h = .05, lwd = 2, lty = 3, col = orange)
}


# Example 7.9: Empirical Power of the t Test ----------------------------------

n <- 20; m <- 1000
mu0 <- 500; sigma <- 100
mu <- c(seq(450, 650, 10))                     # alternatives
power <- numeric(length(mu))
set.seed(4750)
for (i in 1:length(mu)) {
  pvalues <- replicate(m, t.test(rnorm(n, mean = mu[i], sd = sigma),
                                 alternative = "greater", mu = mu0)$p.value)
  power[i] <- mean(pvalues <= .05)
}
se <- sqrt(power * (1 - power) / m)


# Example 7.9: The Power Curve ------------------------------------------------

df <- data.frame(mu, power, se)
ggplot(df, aes(mu, power)) +
  geom_errorbar(width = 5,
    aes(ymin = power - 2 * se,
        ymax = power + 2 * se)) +
  geom_point(size = 3) +
  geom_hline(yintercept = .05, lty = 2)

exact <- 1 - pt(qt(.95, n - 1), n - 1,
  ncp = (mu - mu0) * sqrt(n) / sigma)
max(abs(power - exact))

ggplot(df, aes(mu, power)) + geom_line(aes(y = exact), linewidth = 1.8, color = "#e36414") +
  geom_errorbar(width = 5, linewidth = 1, aes(ymin = power - 2 * se, ymax = power + 2 * se)) + geom_point(size = 3.5, color = "#003366") +
  geom_hline(yintercept = .05, lty = 2, linewidth = 1) + theme_bw(base_size = 24) + labs(x = expression("true mean " * mu), y = "power")


# Choosing the Sample Size ----------------------------------------------------

n <- .225^2 * (qnorm(.95) + qnorm(.99))^2 / .10^2
set.seed(4750)
reject <- replicate(10000, { y <- rnorm(80, mean = 16.27, sd = .225)
  (mean(y) - 16.37) / (.225 / sqrt(80)) < -qnorm(.95) })
c(n.formula = n, simulated.power = mean(reject))


# Group Activity: Plan a Taste Test -------------------------------------------

par(mar = c(5, 6, 3.5, 1)); N <- c(10, 20, 30, 40); cc <- sapply(N, function(n) min(which(1 - pbinom(0:n - 1, n, .5) <= .05)) - 1); g <- seq(.5, 1, .005); cl <- c("grey60", pink, orange, navy)
plot(NULL, xlim = c(.5, .95), ylim = c(0, 1), xlab = "true p", ylab = "", main = "Probability of rejecting H0 (level at most 0.05)", cex.lab = 1.7, cex.axis = 1.5, cex.main = 1.6, yaxt = "n"); axis(2, seq(0, 1, .2), cex.axis = 1.5, las = 1); mtext("P(reject H0)", 2, 4.2, cex = 1.7)
abline(h = seq(0, 1, .1), v = seq(.5, .95, .05), col = "grey88"); for (k in 1:4) lines(g, 1 - pbinom(cc[k] - 1, N[k], g), lwd = 5, col = cl[k])
legend("bottomright", rev(sprintf("n = %d: reject if %d+ correct", N, cc)), col = rev(cl), lwd = 5, cex = 1.45, bg = "white")


# Checking the Activity: Power for Every n ------------------------------------

taste <- function(n) {
  reject <- function(k, p) 1 - pbinom(k - 1, n, p)           # P(X >= k)
  crit <- min(which(reject(0:n, .5) <= .05)) - 1             # smallest cutoff
  c(n = n, crit = crit, alpha = reject(crit, .5),
    power.75 = reject(crit, .75), power.60 = reject(crit, .6))
}
tab <- t(sapply(10:40, taste))
tab[tab[, "power.75"] >= .8, ][1:3, ]                        # first n that work
set.seed(4750)
mean(rbinom(10000, 23, .75) >= 16)                           # simulate n = 23


# Example 7.10: Power of the Skewness Test ------------------------------------

alpha <- .1; n <- 30; m <- 2500
epsilon <- c(seq(0, .15, .01), seq(.2, 1, .05))
v <- 6 * (n - 2) / ((n + 1) * (n + 3))
cv <- qnorm(1 - alpha / 2, 0, sqrt(v))
set.seed(4750)
pwr <- sapply(epsilon, function(e)
  mean(replicate(m, {
    sigma <- sample(c(1, 10), n, TRUE,
                    prob = c(1 - e, e))
    abs(sk(rnorm(n, 0, sigma))) >= cv
  })))

se <- sqrt(pwr * (1 - pwr) / m); par(mar = c(5, 5, 1, 1))
plot(epsilon, pwr, type = "b", pch = 19, col = navy, lwd = 3, cex = 1.5, ylim = c(0, 1), xlab = expression(epsilon), ylab = "power", cex.lab = 1.7, cex.axis = 1.4)
arrows(epsilon, pwr - 2 * se, epsilon, pwr + 2 * se, angle = 90, code = 3, length = .04, lwd = 2, col = navy); abline(h = alpha, lty = 2, lwd = 3, col = orange)


# Example 7.11: Three Tests of Normality --------------------------------------

library(energy); set.seed(4750); m <- 1000        # install.packages("energy")
cv.e <- quantile(replicate(5000, mvnorm.e(rnorm(n))), 1 - alpha)
power3 <- function(e) rowMeans(replicate(m, {
  x <- rnorm(n, 0, sample(c(1, 10), n, replace = TRUE, prob = c(1 - e, e)))
  c(skewness = abs(sk(x)) >= cv, shapiro = shapiro.test(x)$p.value <= alpha,
    energy = unname(mvnorm.e(x) >= cv.e)) }))
eps <- c(0, .05, .1, .2, .4, .6, .8, 1)
tab <- sapply(eps, power3); colnames(tab) <- eps; round(tab, 2)


# Count Five, Examples 7.12 - 7.13: Extreme Points Under H_0 ------------------

maxout <- function(x, y) { X <- x - mean(x); Y <- y - mean(y)
  c(sum(X > max(Y)) + sum(X < min(Y)), sum(Y > max(X)) + sum(Y < min(X))) }
set.seed(4758); M <- 5000; XX <- matrix(rnorm(20 * M), 20); YY <- matrix(rnorm(20 * M), 20)
ct <- sapply(1:M, function(j) max(maxout(XX[, j], YY[, j]))); ji <- rep(c(-.12, 0, .12, .06, -.06), 4); par(mfrow = c(1, 2))
for (j in c(1:12, 25, 50, 200, 5000)) {
  X <- XX[, j] - mean(XX[, j]); Y <- YY[, j] - mean(YY[, j]); par(mar = c(5, 1, 3.5, 1))
  plot(NULL, xlim = c(-3.4, 3.4), ylim = c(.4, 2.6), yaxt = "n", ylab = "", xlab = "centered values", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.5,
       main = sprintf("Pair %d, same spread: larger count = %d%s", j, ct[j], if (ct[j] > 5) ", false alarm" else ""))
  ex <- X > max(Y) | X < min(Y); ey <- Y > max(X) | Y < min(X)
  points(X, 2 + ji, pch = 21, cex = 2.6, lwd = 2, col = navy, bg = ifelse(ex, orange, sky)); points(Y, 1 + ji, pch = 21, cex = 2.6, lwd = 2, col = navy, bg = ifelse(ey, orange, sky))
  par(mar = c(5, 5, 3.5, 1)); tb <- table(factor(ct[1:j], levels = 0:12))
  barplot(tb, ylim = c(0, max(5, 1.05 * max(tb))), col = ifelse(0:12 > 5, orange, sky), border = "white", xlab = "larger count of extreme points", ylab = "pairs of samples", cex.lab = 1.5, cex.axis = 1.4, cex.names = 1.2, cex.main = 1.5,
          main = sprintf("%d %s, %d false %s (%.1f%%)", j, if (j == 1) "pair" else "pairs", sum(ct[1:j] > 5), if (sum(ct[1:j] > 5) == 1) "alarm" else "alarms", 100 * mean(ct[1:j] > 5)))
}


# Examples 7.14 - 7.15: Does Count Five Control the Error? --------------------

count5test <- function(x, y) {
  X <- x - mean(x); Y <- y - mean(y)
  outx <- sum(X > max(Y)) + sum(X < min(Y))
  outy <- sum(Y > max(X)) + sum(Y < min(X))
  as.integer(max(c(outx, outy)) > 5)                 # 1 = reject H0, 0 = do not
}
set.seed(4750); m <- 10000
size <- function(n1, n2) mean(replicate(m, count5test(rnorm(n1), rnorm(n2))))
c("20 and 20" = size(20, 20), "20 and 30" = size(20, 30), "20 and 50" = size(20, 50))


# Example 7.16: Power of Count Five -------------------------------------------

set.seed(4750)
sigma2 <- c(1, 1.25, 1.5, 2, 3)                       # spread of the second sample
power <- sapply(sigma2, function(s)
  mean(replicate(m, count5test(rnorm(20, 0, 1), rnorm(20, 0, s)))))
tab <- rbind(power, se = sqrt(power * (1 - power) / m))
colnames(tab) <- paste("sd", sigma2); round(tab, 3)


# Into the Package: CompStat 0.0.15 -------------------------------------------

# (not run on the slide)
# # remotes::install_github("mmadoliat/CompStat@main")
# library(CompStat)
# set.seed(4750)
# p_t <- function(x) t.test(x, mu = 500, alternative = "greater")$p.value
# mc_power(p_t, function() rnorm(20, 500, 100), m = 10000, alpha = .05)     # Type I error
# mc_power(p_t, function() rnorm(20, 560, 100), m = 10000, alpha = .05)     # power
# count_five(rnorm(20), rnorm(20, sd = 3))

