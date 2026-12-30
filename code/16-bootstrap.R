# MATH 4750 / MSSC 5750 Computational Statistics: The Bootstrap
# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/16-bootstrap.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 16: The Bootstrap ---------------------------------------------------

law <- data.frame(
  LSAT = c(576, 635, 558, 578, 666, 580, 555, 661, 651, 605, 653, 575, 545, 572, 594),
  GPA = c(3.39, 3.30, 2.81, 3.03, 3.44, 3.07, 3.00, 3.43, 3.36, 3.13, 3.12, 2.74, 2.76, 2.88, 2.96))
patch <- data.frame(
  subject = 1:8,
  z = c(8406, 2342, 8187, 8459, 4795, 3516, 4796, 10238),         # oldpatch - placebo
  y = c(-1200, 2601, -2705, 1982, -1290, 351, -638, -2719))       # newpatch - oldpatch
navy <- "#003366"; gold <- "#FFCC00"; sky <- "#A7D5E8"; orange <- "#e36414"
big <- list(cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.6)


# One Sample, One Number ------------------------------------------------------

cor(law$LSAT, law$GPA)

par(mar = c(5, 5, 1, 1))
plot(GPA ~ LSAT, law, pch = 21, bg = gold, col = navy, cex = 2.6, lwd = 2, cex.lab = 1.6, cex.axis = 1.4)


# Two Worlds ------------------------------------------------------------------

par(mar = c(0, 0, 0, 0)); plot(NULL, xlim = c(0, 14), ylim = c(0, 4.2), axes = FALSE, xlab = "", ylab = "")
box3 <- function(x, y, lab, bg, tc = "black", w = 1.55) {
  rect(x - w, y - .62, x + w, y + .62, col = bg, border = navy, lwd = 2); text(x, y, lab, cex = 1.75, col = tc) }
arr <- function(a, b, y, lab) { arrows(a, y, b, y, lwd = 3, col = orange, length = .15); text((a + b) / 2, y + .32, lab, cex = 1.4, col = orange) }
text(0.1, 3.95, "Real world: we see it once", adj = 0, cex = 1.7, font = 2, col = navy)
text(0.1, 1.85, "Bootstrap world: we can repeat it as often as we like", adj = 0, cex = 1.7, font = 2, col = navy)
box3(1.7, 2.95, expression(paste("unknown ", F)), "grey90"); box3(7, 2.95, expression(x[1] * ", ..., " * x[n]), sky); box3(12.2, 2.95, expression(hat(theta) == s(x)), sky)
arr(3.35, 5.35, 2.95, "sample n"); arr(8.65, 10.55, 2.95, "compute")
box3(1.7, .85, expression(paste("known ", F[n])), gold); box3(7, .85, expression(x[1]^"*" * ", ..., " * x[n]^"*"), gold); box3(12.2, .85, expression(hat(theta)^"*" == s(x^"*")), gold)
arr(3.35, 5.35, .85, "resample n"); arr(8.65, 10.55, .85, "compute")


# Example 8.1: F_n Is a Distribution ------------------------------------------

x <- c(2, 2, 1, 1, 5, 4, 4, 3, 1, 2)
set.seed(4750)
xstar <- replicate(10000, sample(x, replace = TRUE))
rbind(Fn = table(x) / length(x), resampled = table(xstar) / length(xstar))


# Bootstrapping the Correlation, Step by Step ---------------------------------

set.seed(4750); B <- 2000; n <- nrow(law)
I <- replicate(B, sample(1:n, n, replace = TRUE)); R <- apply(I, 2, function(i) cor(law[i, 1], law[i, 2]))
steps <- c(0:10, 25, 50, 100, 200, 500, 2000); br <- seq(-0.4, 1, by = 0.04)
par(mfrow = c(1, 2))
for (b in steps) {
  k <- if (b == 0) rep(1, n) else tabulate(I[, b], n)
  par(mar = c(5, 5, 3.5, 1))
  plot(GPA ~ LSAT, law, type = "n", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.5,
       main = if (b == 0) "The original 15 schools" else sprintf("Bootstrap sample %d: %d schools are missing", b, sum(k == 0)))
  points(law, pch = 21, cex = 1.6 + 1.5 * k, bg = ifelse(k == 0, "white", gold), col = ifelse(k == 0, "grey75", navy), lwd = 2)
  text(law, labels = ifelse(k == 0, "", k), cex = 1.3, font = 2)
  if (b == 0) {
    plot(NULL, xlim = c(0, 1), ylim = c(0, 4), xlab = "r*", ylab = "", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.5,
         main = sprintf("Observed r = %.3f", cor(law)[1, 2]), yaxt = "n")
  } else {
    hist(R[1:b], breaks = br, col = sky, border = "white", xlim = c(0, 1), xlab = "r*", ylab = "", yaxt = "n", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.5,
         main = if (b == 1) sprintf("r* = %.3f", R[1]) else sprintf("%d replicates, sd = %.3f", b, sd(R[1:b])))
    points(R[b], 0, pch = 17, cex = 2.2, col = orange, xpd = NA)
  }
  abline(v = cor(law)[1, 2], lwd = 3, col = navy, lty = 2)
}


# Example 8.2: Standard Error of a Correlation --------------------------------

B <- 200                            # number of replicates
n <- nrow(law)                      # sample size
R <- numeric(B)                     # storage for replicates
set.seed(4750)
for (b in 1:B) {
  i <- sample(1:n, size = n, replace = TRUE)     # randomly select the indices
  R[b] <- cor(law$LSAT[i], law$GPA[i])           # i is a vector of indices
}
c(theta.hat = cor(law$LSAT, law$GPA), se.R = sd(R))


# Checking the Activity: All 6^6 Samples --------------------------------------

minutes <- c(5, 8, 10, 14, 20, 45)
all.samples <- expand.grid(rep(list(minutes), 6))      # one row per sample
medians <- apply(all.samples, 1, median)
means <- rowMeans(all.samples)
c(samples = nrow(all.samples), se.median = sd(medians), se.mean = sd(means))

par(mfrow = c(1, 2), mar = c(5, 1, 2.5, 1))
hist(medians, breaks = seq(4, 46, 1), col = gold, border = "white", main = "Exact bootstrap distribution: median", xlab = "minutes", yaxt = "n", ylab = "", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.5)
hist(means, breaks = seq(4, 46, 1), col = sky, border = "white", main = "Exact bootstrap distribution: mean", xlab = "minutes", yaxt = "n", ylab = "", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.5)


# Example 8.3: The Function boot() --------------------------------------------

library(boot)
r <- function(x, i) cor(x[i, 1], x[i, 2])      # correlation of columns 1 and 2
set.seed(4750)
obj <- boot(data = law, statistic = r, R = 2000)
obj


# Bootstrap Estimate of Bias --------------------------------------------------

theta.hat <- cor(law$LSAT, law$GPA)
bias <- mean(obj$t) - theta.hat
c(bias = bias, se = sd(obj$t), ratio = bias / sd(obj$t))


# Example 8.5: Bias of a Ratio Estimate ---------------------------------------

n <- nrow(patch)                    # in bootstrap package: data(patch)
B <- 2000
theta.b <- numeric(B)
theta.hat <- mean(patch$y) / mean(patch$z)
set.seed(4750)
for (b in 1:B) {
  i <- sample(1:n, size = n, replace = TRUE)
  theta.b[b] <- mean(patch$y[i]) / mean(patch$z[i])
}
c(est = theta.hat, bias = mean(theta.b) - theta.hat, se = sd(theta.b))


# Example 8.10: Intervals for the Correlation (Law Data) ----------------------

alpha <- 0.05; th0 <- obj$t0
q <- unname(quantile(obj$t, c(alpha / 2, 1 - alpha / 2), type = 1))
rbind(normal     = th0 + c(-1, 1) * qnorm(1 - alpha / 2) * sd(obj$t),
      basic      = 2 * th0 - rev(q),
      percentile = q)


# Why Is the Basic Interval Flipped? ------------------------------------------

par(mar = c(4.5, 1, 0.5, 1))
hist(obj$t, breaks = 60, col = "grey88", border = "white", main = "", xlab = "r*", yaxt = "n", ylab = "", xlim = c(0.1, 1.15), ylim = c(0, 215), cex.lab = 1.5, cex.axis = 1.4)
abline(v = th0, lwd = 3, lty = 2, col = navy)
seg <- function(a, y, col, lab) { segments(a[1], y, a[2], y, lwd = 9, col = col, lend = 1); text(a[1] - .01, y, lab, adj = 1, cex = 1.5, col = col, font = 2) }
seg(q, 185, navy, "percentile"); seg(2 * th0 - rev(q), 155, orange, "basic")


# Example 8.9: boot.ci() for the Patch Data -----------------------------------

theta.boot <- function(dat, ind) mean(dat[ind, "y"]) / mean(dat[ind, "z"])
set.seed(4750)
boot.obj <- boot(patch, statistic = theta.boot, R = 2000)
boot.ci(boot.obj, type = c("basic", "norm", "perc"))


# Does a 95% Interval Really Cover 95%? ---------------------------------------

set.seed(4753); M <- 1000; n <- 10; mu <- 1
CI <- t(replicate(M, { x <- rexp(n, 1 / mu)
  quantile(colMeans(matrix(sample(x, n * 500, replace = TRUE), n)), c(.025, .975)) }))
hit <- CI[, 1] <= mu & mu <= CI[, 2]
par(mar = c(5, 1, 3.5, 1))
for (m in c(1:12, 20, 30, 40, 60)) {
  plot(NULL, xlim = c(0, 3), ylim = c(60, 0), yaxt = "n", ylab = "", xlab = expression(mu), cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.5,
       main = sprintf("Sample %d: the interval %s the true mean. Covered so far: %d of %d", m, if (hit[m]) "covers" else "MISSES", sum(hit[1:m]), m))
  segments(CI[1:m, 1], 1:m, CI[1:m, 2], 1:m, lwd = 5, col = ifelse(hit[1:m], sky, orange))
  segments(CI[m, 1], m, CI[m, 2], m, lwd = 8, col = if (hit[m]) navy else orange)
  abline(v = mu, lwd = 3, lty = 2, col = navy)
}
par(mar = c(5, 6, 3.5, 1), las = 1)
plot(cumsum(hit) / seq_len(M), type = "l", lwd = 4, col = navy, ylim = c(.7, 1), xlab = "number of samples", ylab = "", yaxt = "n", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.5,
     main = sprintf("After %d samples: coverage %.1f%%, not 95%%", M, 100 * mean(hit)))
axis(2, c(.7, .8, .9, 1), c("70%", "80%", "90%", "100%"), cex.axis = 1.4)
abline(h = .95, lwd = 3, lty = 2, col = orange); text(M, .965, "promised: 95%", adj = 1, cex = 1.5, col = orange, font = 2)


# Example 8.11: The Bootstrap t Interval --------------------------------------

boot.t.ci <- function(x, statistic, B = 500, R = 100, level = .95) {
  resample <- function(y) y[sample(nrow(y), replace = TRUE), , drop = FALSE]
  stat0 <- statistic(x); stat <- se <- numeric(B)
  for (b in 1:B) {
    y <- resample(x)
    stat[b] <- statistic(y)
    se[b] <- sd(replicate(R, statistic(resample(y))))     # inner bootstrap
  }
  p <- (1 + c(level, -level)) / 2
  stat0 - quantile((stat - stat0) / se, p, type = 1) * sd(stat)
}


# Example 8.12: Bootstrap t for the Patch Ratio -------------------------------

dat <- as.matrix(patch[, c("y", "z")])
ratio <- function(dat) mean(dat[, 1]) / mean(dat[, 2])
set.seed(4750)
ci.t <- unname(boot.t.ci(dat, statistic = ratio, B = 2000, R = 200))
rbind(bootstrap.t = ci.t, percentile = unname(quantile(boot.obj$t, c(.025, .975))))


# Examples 8.13 - 8.15: Computing BCa -----------------------------------------

boot.BCa <- function(x, th0, th, stat, conf = .95) {
  n <- nrow(x)
  zalpha <- qnorm((1 + c(-conf, conf)) / 2)
  z0 <- qnorm(sum(th < th0) / length(th))                      # bias correction
  th.jack <- sapply(1:n, function(i) stat(x[-i, , drop = FALSE]))
  L <- mean(th.jack) - th.jack
  a <- sum(L^3) / (6 * sum(L^2)^1.5)                           # acceleration
  adj.alpha <- pnorm(z0 + (z0 + zalpha) / (1 - a * (z0 + zalpha)))
  quantile(th, adj.alpha, type = 6)
}
boot.BCa(dat, th0 = ratio(dat), th = boot.obj$t, stat = ratio)
boot.ci(boot.obj, type = "bca")$bca[4:5]                       # from the boot package


# When the Bootstrap Fails ----------------------------------------------------

set.seed(4750)
x <- runif(50)                # theta = 1
bmax <- replicate(2000,
  max(sample(x, replace = TRUE)))
mean(bmax == max(x))

par(mar = c(5, 1, 3, 1)); true <- replicate(2000, max(runif(50)))
hist(true, breaks = seq(.8, 1, .004), col = "#A7D5E8", border = "white", ylim = c(0, 1350), main = "2000 maxima: truth (blue), bootstrap (gold)", xlab = expression(hat(theta)), yaxt = "n", ylab = "", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.5)
hist(bmax, breaks = seq(.8, 1, .004), col = "#FFCC00AA", border = "white", add = TRUE)


# Example 8.16: Four Models for the Iron Data ---------------------------------

iron <- as.data.frame(matrix(scan("data/iron.dat", quiet = TRUE), ncol = 2, byrow = TRUE)); names(iron) <- c("chemical", "magnetic")
a <- data.frame(chemical = seq(10, 33, .1)); par(mfrow = c(1, 4), mar = c(5, 5, 3, 1))
f <- list(Linear = lm(magnetic ~ chemical, iron), Quadratic = lm(magnetic ~ chemical + I(chemical^2), iron),
          Exponential = lm(log(magnetic) ~ chemical, iron), "Log-log" = lm(log(magnetic) ~ log(chemical), iron))
for (k in 1:4) { plot(iron, pch = 16, col = "#00336688", cex = 1.6, main = names(f)[k], cex.lab = 1.7, cex.axis = 1.5, cex.main = 1.9)
  p <- predict(f[[k]], a); lines(a$chemical, if (k > 2) exp(p) else p, lwd = 4, col = orange) }


# Example 8.17: Leave-One-Out Cross-Validation --------------------------------

models <- list(linear      = magnetic ~ chemical,
               quadratic   = magnetic ~ chemical + I(chemical^2),
               exponential = log(magnetic) ~ chemical,
               loglog      = log(magnetic) ~ log(chemical))
loocv <- function(formula, data, back = identity) {
  e <- sapply(1:nrow(data), function(k)          # leave out row k, predict row k
    data$magnetic[k] - back(predict(lm(formula, data[-k, ]), data[k, ])))
  mean(e^2)
}
back <- list(identity, identity, exp, exp)       # back to the scale of Y
round(mapply(loocv, models, back = back, MoreArgs = list(data = iron)), 2)


# Into the Package: CompStat 0.0.16 -------------------------------------------

# (not run on the slide)
# # remotes::install_github("mmadoliat/CompStat@main")
# library(CompStat)
# set.seed(4750)
# boot_ci(law, function(d) cor(d[, 1], d[, 2]), B = 2000, type = "bca")

