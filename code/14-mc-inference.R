# MATH 4750 / MSSC 5750 Computational Statistics: Monte Carlo Methods in Inference
# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/14-mc-inference.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 14: Monte Carlo Methods in Inference --------------------------------

navy <- "#003366"; gold <- "#FFCC00"; sky <- "#A7D5E8"; orange <- "#e36414"; pink <- "#F26BAA"


# What Does "95% Confidence" Mean? --------------------------------------------

wait <- c(.2, .2, .2, .2, .5, .6, .7, .8, 1,
  1.1, 1.2, 1.2, 1.3, 1.4, 2.5, 3, 3.5,
  3.5, 3.7, 4.4)
UCL <- 19 * var(wait) / qchisq(.05, df = 19)
c(S2 = var(wait), UCL = UCL)

par(mar = c(5, 5, 1, 1))
hist(wait, breaks = seq(0, 5, .5), col = sky, border = "white", main = "", xlab = "waiting time (minutes)", ylab = "customers", cex.lab = 1.6, cex.axis = 1.4)
rug(wait, lwd = 4, col = navy)


# The General Recipe ----------------------------------------------------------

par(mar = c(0, 0, 0, 0)); plot(NULL, xlim = c(0, 14), ylim = c(0, 3.3), axes = FALSE, xlab = "", ylab = "")
bx <- function(x, y, lab, bg, w = 1.45, h = .4, cex = 1.55) {
  rect(x - w, y - h, x + w, y + h, col = bg, border = navy, lwd = 2); text(x, y, lab, cex = cex) }
bx(1.55, 1.65, "", gold, h = .75); text(1.55, c(1.95, 1.35), c("known model F", "true value of \u03b8"), cex = 1.5)
ys <- c(2.85, 1.95, .45); lab <- c("1", "2", "m")
for (i in 1:3) {
  arrows(3.1, 1.65, 4.25, ys[i], lwd = 3, col = orange, length = .13)
  bx(5.85, ys[i], bquote("sample " * .(lab[i]) * ": " ~ x[1] * ", ..., " * x[n]), sky, w = 1.55)
  arrows(7.45, ys[i], 8.55, ys[i], lwd = 3, col = orange, length = .13)
  bx(9.4, ys[i], bquote(hat(theta)^(.(lab[i]))), sky, w = .8)
  arrows(10.25, ys[i], 11.15, 1.65, lwd = 3, col = orange, length = .13)
}
text(5.85, 1.22, "...", cex = 2.4); text(9.4, 1.22, "...", cex = 2.4)
bx(12.5, 1.65, "", gold, w = 1.3, h = .75); text(12.5, c(1.95, 1.35), c("mean, sd,", "proportion"), cex = 1.5)


# Example 7.1: Basic Monte Carlo Estimation -----------------------------------

m <- 1000
g <- numeric(m)
set.seed(4750)
for (i in 1:m) {
  x <- rnorm(2)                     # one new sample of size 2
  g[i] <- abs(x[1] - x[2])          # one replicate
}
est <- mean(g)
c(estimate = est, exact = 2 / sqrt(pi))


# The Standard Error of a Monte Carlo Estimate --------------------------------

c(book  = sqrt(sum((g - mean(g))^2)) / m,
  sd    = sd(g) / sqrt(m),
  exact = sqrt((2 - 4 / pi) / m))

set.seed(4750); M <- 20000; gg <- abs(rnorm(M) - rnorm(M)); i <- seq(20, M, by = 20)
th <- 2 / sqrt(pi); s <- sqrt(2 - 4 / pi)
par(mar = c(5, 5, 3, 1))
plot(i, (cumsum(gg) / seq_len(M))[i], type = "l", lwd = 3, col = navy, ylim = th + c(-.09, .09), xlab = "m (replicates)", ylab = "estimate", main = "Running estimate, and exact value \u00b1 2 se", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.5)
lines(i, th + 2 * s / sqrt(i), lwd = 3, lty = 2, col = orange); lines(i, th - 2 * s / sqrt(i), lwd = 3, lty = 2, col = orange); abline(h = th, col = "grey60")


# Two Sample Sizes: n and m ---------------------------------------------------

mse.mean <- function(n, m) {
  xbar <- replicate(m, mean(rnorm(n, mean = 3)))      # m replicates, theta = 3
  d <- (xbar - 3)^2
  c(n = n, m = m, mse = mean(d), se = sd(d) / sqrt(m), exact = 1 / n)
}
set.seed(4750)
round(rbind(mse.mean(20, 1000), mse.mean(20, 16000),
            mse.mean(80, 1000), mse.mean(80, 16000)), 5)


# The Trimmed Mean ------------------------------------------------------------

x <- c(2, 4, 5, 6, 7, 9, 58)
n <- length(x)
sapply(c(k0 = 0, k1 = 1, k2 = 2, k3 = 3), function(k) mean(sort(x)[(k + 1):(n - k)]))


# Example 7.2: MSE of a Trimmed Mean ------------------------------------------

n <- 20
m <- 1000
tmean <- numeric(m)
set.seed(4750)
for (i in 1:m) {
  x <- sort(rnorm(n))
  tmean[i] <- sum(x[2:(n - 1)]) / (n - 2)       # without x(1) and x(n)
}
mse <- mean(tmean^2)                            # theta = 0
c(mse = mse, se = sd(tmean^2) / sqrt(m))


# Same Samples for Every Estimator --------------------------------------------

set.seed(4750); m <- 10000
est <- replicate(m, { x <- rnorm(n)
  c(mean = mean(x), trim1 = mean(x, trim = 1 / n), median = median(x)) })
d <- est^2                                          # squared errors, theta = 0
rbind(mse = rowMeans(d), se = apply(d, 1, sd) / sqrt(m))
diff <- d["trim1", ] - d["mean", ]                  # compare within each sample
c(difference = mean(diff), se.same = sd(diff) / sqrt(m),
  se.separate = sqrt(sum(apply(d[1:2, ], 1, var)) / m))


# Example 7.3: Contaminated Data ----------------------------------------------

set.seed(4757); par(mfrow = c(1, 2), mar = c(4.5, 6, 2.5, 1))
for (p in c(1, .9)) {
  plot(NULL, xlim = c(-22, 22), ylim = c(.5, 6.5), xlab = "x", ylab = "", yaxt = "n", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.6,
       main = if (p == 1) "p = 1: clean normal samples" else "p = 0.9: about 2 of 20 values have sd 10")
  axis(2, 1:6, paste("sample", 1:6), las = 1, cex.axis = 1.2); abline(v = 0, col = "grey70", lwd = 2)
  for (s in 1:6) { x <- rnorm(20, 0, sample(c(1, 10), 20, TRUE, c(p, 1 - p)))
    points(x, rep(s, 20), pch = 16, col = "#00336655", cex = 1.6)
    points(mean(x), s, pch = 23, bg = orange, cex = 2.2, lwd = 2); points(median(x), s, pch = 24, bg = gold, cex = 1.7, lwd = 2) }
}


# Trimming, Step by Step ------------------------------------------------------

n <- 20; M <- 8000; set.seed(4750)
simT <- function(p) { X <- matrix(rnorm(n * M, 0, sample(c(1, 10), n * M, TRUE, c(p, 1 - p))), n)
  X <- apply(X, 2, sort); sapply(0:9, function(k) n * mean(colMeans(X[(k + 1):(n - k), , drop = FALSE])^2)) }
curve1 <- simT(1); curve9 <- simT(.9)
set.seed(4759); x <- sort(rnorm(n, 0, sample(c(1, 10), n, TRUE, c(.9, .1))))
par(mfrow = c(1, 2)); jit <- rep(c(.28, .4, .52, .64), 5)
for (k in 0:9) {
  keep <- (k + 1):(n - k); tm <- mean(x[keep]); par(mar = c(5, 1, 3.5, 1))
  plot(NULL, xlim = range(x) + c(-1, 1), ylim = c(0, 1), yaxt = "n", ylab = "", xlab = "one contaminated sample, n = 20", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.5,
       main = sprintf("k = %d: average of the middle %d values = %.2f", k, length(keep), tm))
  abline(v = 0, col = "grey70", lwd = 2); points(x, jit, pch = 21, cex = 2.2, lwd = 2, bg = ifelse(seq_len(n) %in% keep, gold, "white"), col = ifelse(seq_len(n) %in% keep, navy, "grey75"))
  segments(tm, .12, tm, .8, lwd = 4, col = orange); points(tm, .1, pch = 17, cex = 2.6, col = orange)
  par(mar = c(5, 5, 3.5, 1))
  plot(NULL, xlim = c(0, 9), ylim = c(0.8, 14), log = "y", xlab = "k", ylab = "n x MSE (log scale)", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.5,
       main = if (k == 0) "Over many samples: the mean suffers most" else if (k == 9) "k = 9 is the median: safe, not the best" else if (which.min(curve9[1:(k + 1)]) == k + 1) "Contaminated: trimming more still helps" else "Contaminated: now we trim good values")
  lines(0:k, curve1[0:k + 1], type = "b", pch = 19, cex = 1.6, lwd = 3, col = navy); lines(0:k, curve9[0:k + 1], type = "b", pch = 19, cex = 1.6, lwd = 3, col = orange)
  legend("topright", c("contaminated, p = 0.9", "normal, p = 1"), col = c(orange, navy), lwd = 3, pch = 19, bty = "n", cex = 1.4)
}


# Example 7.3: The Function ---------------------------------------------------

trimmed.mse <- function(n, m, k, p) {
  tmean <- numeric(m)
  for (i in 1:m) {
    sigma <- sample(c(1, 10), size = n, replace = TRUE, prob = c(p, 1 - p))
    x <- sort(rnorm(n, 0, sigma))                    # one sd for each value
    tmean[i] <- sum(x[(k + 1):(n - k)]) / (n - 2 * k)
  }
  c(mse = mean(tmean^2), se = sd(tmean^2) / sqrt(m))
}

set.seed(522); n <- 20; K <- n / 2 - 1; m <- 1000
mse <- lapply(c(p1 = 1, p95 = .95, p90 = .9), function(p)
  t(sapply(0:K, function(k) n * trimmed.mse(n, m, k, p))))    # n x MSE, n x se


# Example 7.3: The Result -----------------------------------------------------

par(mar = c(5, 5, 1, 1)); cols <- c(navy, pink, orange)
plot(NULL, xlim = c(0, 9), ylim = c(.8, 14), log = "y", xlab = "k (k = 9 is the median)", ylab = "n x MSE, with 2 se bars", cex.lab = 1.6, cex.axis = 1.4)
for (j in 1:3) { v <- mse[[j]]; xx <- 0:9 + (j - 2) * .07; lines(xx, v[, 1], type = "b", pch = 19, lwd = 3, cex = 1.5, col = cols[j])
  arrows(xx, v[, 1] - 2 * v[, 2], xx, v[, 1] + 2 * v[, 2], angle = 90, code = 3, length = .05, lwd = 2, col = cols[j]) }
legend("topright", c("p = 0.90", "p = 0.95", "p = 1 (normal)"), col = rev(cols), lwd = 3, pch = 19, bty = "n", cex = 1.5)

tab <- sapply(mse, function(v) v[c(1, 2, 3, 5, 10), 1])
rownames(tab) <- paste("k =", c(0, 1, 2, 4, 9))
round(tab, 2)


# Example 7.4: Confidence Interval for a Variance -----------------------------

n <- 20; alpha <- .05
set.seed(4750)
x <- rnorm(n, mean = 0, sd = 2)                       # true variance: 4
UCL <- (n - 1) * var(x) / qchisq(alpha, df = n - 1)   # upper confidence limit
UCL


# Example 7.5: Is It 95% for Normal Data? -------------------------------------

n <- 20
alpha <- .05
set.seed(4750)
UCL <- replicate(1000, expr = {
  x <- rnorm(n, mean = 0, sd = 2)
  (n - 1) * var(x) / qchisq(alpha, df = n - 1)
})
level <- mean(UCL > 4)                          # proportion of hits
round(c(hits = sum(UCL > 4), level = level, se = sqrt(level * (1 - level) / 1000)), 4)


# Checking the Activity: The Exact Answer -------------------------------------

y <- 0:10
p.hat <- y / 10
se <- sqrt(p.hat * (1 - p.hat) / 10)
hit <- abs(p.hat - 1/6) <= 1.96 * se
y[hit]
c(true.level = sum(dbinom(y, 10, 1/6)[hit]))
set.seed(4750)
mean(rbinom(10000, 10, 1/6) %in% y[hit])

par(mar = c(5, 5, 3, 1))
b <- barplot(dbinom(0:7, 10, 1/6), names.arg = 0:7, col = ifelse(hit[1:8], sky, orange), border = "white", xlab = "number of sixes y", ylab = "probability", main = "Hits (blue) and misses (orange)", cex.lab = 1.6, cex.axis = 1.4, cex.names = 1.4, cex.main = 1.6)


# Hits and Misses: Normal and Skewed Data -------------------------------------

set.seed(4752); M <- 3000; n <- 20; q <- qchisq(.05, n - 1)
U <- list(normal = replicate(M, (n - 1) * var(rnorm(n, 0, 2)) / q), skewed = replicate(M, (n - 1) * var(rchisq(n, 2)) / q))
nm <- c("Normal data", "Skewed data"); par(mfrow = c(1, 2))
for (m in c(1:8, 12, 16, 24, 32, 40, 50, 60)) for (j in 1:2) {
  u <- U[[j]][1:m]; hit <- u > 4; par(mar = c(5, 1, 3.5, 1))
  plot(NULL, xlim = c(0, 18), ylim = c(61, 0), yaxt = "n", ylab = "", xlab = expression("interval (0, UCL) for " * sigma^2), cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.6,
       main = sprintf("%s: %d of %d contain the true value 4", nm[j], sum(hit), m))
  segments(0, 1:m, pmin(u, 18.5), 1:m, lwd = 4, col = ifelse(hit, sky, orange)); segments(0, m, min(u[m], 18.5), m, lwd = 8, col = if (hit[m]) navy else orange)
  abline(v = 4, lwd = 3, lty = 2, col = navy)
}
for (j in 1:2) { h <- U[[j]] > 4; par(mar = c(5, 5, 3.5, 1))
  plot(20:M, (cumsum(h) / seq_len(M))[20:M], type = "l", lwd = 3, col = if (j == 1) navy else orange, ylim = c(.65, 1), xlab = "number of samples", ylab = "running coverage", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.6,
       main = sprintf("%s: %.1f%% after %d samples", nm[j], 100 * mean(h), M)); abline(h = .95, lwd = 3, lty = 2, col = "grey50") }


# Example 7.6: The Same Interval, Skewed Data ---------------------------------

n <- 20
alpha <- .05
set.seed(4750)
UCL <- replicate(1000, expr = {
  x <- rchisq(n, df = 2)                         # was: rnorm(n, 0, 2)
  (n - 1) * var(x) / qchisq(alpha, df = n - 1)
})
level <- mean(UCL > 4)
round(c(hits = sum(UCL > 4), level = level, se = sqrt(level * (1 - level) / 1000)), 4)


# What Goes Wrong? ------------------------------------------------------------

set.seed(4750); par(mfrow = c(1, 2), mar = c(4.8, 1, 2.6, 1)); q <- qchisq(.05, 19)
for (j in 1:2) { v <- replicate(10000, 19 * var(if (j == 1) rnorm(20, 0, 2) else rchisq(20, 2)) / 4)
  hist(v[v < 69], breaks = seq(0, 69, 1.5), freq = FALSE, col = sky, border = "white", ylim = c(0, .075), xlim = c(0, 65), yaxt = "n", ylab = "", xlab = "V = 19 S\u00b2 / 4", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.6,
       main = sprintf("%s: P(V < %.1f) = %.2f", c("Normal data", "Chi-square(2) data")[j], q, mean(v < q)))
  rect(0, 0, q, .075, col = "#e3641433", border = NA); curve(dchisq(x, 19), 0, 70, add = TRUE, lwd = 4, col = navy); abline(v = q, lwd = 3, lty = 2, col = orange) }


# More Data Does Not Repair It ------------------------------------------------

level <- function(n, m, rgen)
  mean(replicate(m, (n - 1) * var(rgen(n)) / qchisq(.05, df = n - 1)) > 4)
set.seed(4750)
n <- c("n = 20" = 20, "n = 50" = 50, "n = 200" = 200, "n = 1000" = 1000)
round(rbind(normal = sapply(n, level, m = 5000, rgen = function(n) rnorm(n, 0, 2)),
            skewed = sapply(n, level, m = 5000, rgen = function(n) rchisq(n, 2))), 3)


# How Many Replicates, and What to Report -------------------------------------

m <- c(100, 1000, 10000)
se <- function(p) sqrt(p * (1 - p) / m)
tab <- rbind(p.95 = se(.95),
             p.50 = se(.5))
colnames(tab) <- m
tab


# Into the Package: CompStat 0.0.14 -------------------------------------------

# (not run on the slide)
# # remotes::install_github("mmadoliat/CompStat@main")
# library(CompStat)
# set.seed(4750)
# mc_mse(median, function() rnorm(20), theta = 0, m = 10000)
# upper <- function(x) c(0, 19 * var(x) / qchisq(.05, 19))        # lower and upper limit
# mc_coverage(upper, function() rchisq(20, df = 2), theta = 4, m = 10000)

