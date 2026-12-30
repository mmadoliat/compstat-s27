# MATH 4750 / MSSC 5750 Computational Statistics: The Jackknife and Resampling Applications
# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/20-jackknife.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 20: The Jackknife and Resampling Applications -----------------------

library(boot)
navy <- "#003366"; gold <- "#FFCC00"; sky <- "#A7D5E8"; orange <- "#e36414"; pink <- "#F26BAA"
patch <- data.frame(subject = 1:8,
  z = c(8406, 2342, 8187, 8459, 4795, 3516, 4796, 10238),         # oldpatch - placebo
  y = c(-1200, 2601, -2705, 1982, -1290, 351, -638, -2719))       # newpatch - oldpatch
iron <- as.data.frame(matrix(scan("data/iron.dat", quiet = TRUE), ncol = 2, byrow = TRUE))
names(iron) <- c("chemical", "magnetic")


# What If One Person Had Missed the Study? ------------------------------------

y <- patch$y; z <- patch$z
theta.hat <- mean(y) / mean(z)
theta.hat

par(mar = c(5, 6, 1, 1)); plot(y ~ z, patch, pch = 21, bg = sky, col = navy, cex = 4.6, lwd = 2, xlim = c(0, 11000), ylim = c(-3300, 3200), xlab = "z: old patch - placebo", ylab = "y: new patch - old patch", cex.lab = 1.7, cex.axis = 1.4)
abline(h = 0, v = 0, col = "grey70", lwd = 2); text(patch$z, patch$y, patch$subject, cex = 1.5, font = 2)
abline(0, theta.hat, lwd = 4, col = orange); points(mean(patch$z), mean(patch$y), pch = 23, bg = orange, cex = 2.8, lwd = 2)


# Recap: The Bootstrap in One Picture -----------------------------------------

par(mar = c(0, 0, 0, 0)); plot(NULL, xlim = c(0, 14), ylim = c(0, 4.2), axes = FALSE, xlab = "", ylab = "")
box3 <- function(x, y, lab, bg, w = 1.55) { rect(x - w, y - .62, x + w, y + .62, col = bg, border = navy, lwd = 2); text(x, y, lab, cex = 1.75) }
arr <- function(a, b, y, lab) { arrows(a, y, b, y, lwd = 3, col = orange, length = .15); text((a + b) / 2, y + .32, lab, cex = 1.4, col = orange) }
text(0.1, 3.95, "Real world: once", adj = 0, cex = 1.7, font = 2, col = navy); text(0.1, 1.85, "Bootstrap world: B times", adj = 0, cex = 1.7, font = 2, col = navy)
box3(1.7, 2.95, expression(paste("unknown ", F)), "grey90"); box3(7, 2.95, expression(x[1] * ", ..., " * x[n]), sky); box3(12.2, 2.95, expression(hat(theta) == s(x)), sky)
arr(3.35, 5.35, 2.95, "sample n"); arr(8.65, 10.55, 2.95, "compute")
box3(1.7, .85, expression(paste("known ", F[n])), gold); box3(7, .85, expression(x[1]^"*" * ", ..., " * x[n]^"*"), gold); box3(12.2, .85, expression(hat(theta)^"*" == s(x^"*")), gold)
arr(3.35, 5.35, .85, "with replacement"); arr(8.65, 10.55, .85, "compute")


# Recap: Three Results From the Same Replicates -------------------------------

set.seed(4750)
n <- nrow(patch)
theta.b <- replicate(2000, {
  i <- sample(1:n, size = n, replace = TRUE)
  mean(patch$y[i]) / mean(patch$z[i])
})
c(se = sd(theta.b), bias = mean(theta.b) - theta.hat, quantile(theta.b, c(.025, .975)))


# Jackknife Samples and Replicates --------------------------------------------

x <- 1:5
sapply(1:5, function(i) x[-i])           # column i = jackknife sample i


# Leave One Out, Step by Step -------------------------------------------------

theta.jack <- sapply(1:8, function(i) mean(patch$y[-i]) / mean(patch$z[-i])); par(mfrow = c(1, 2))
for (i in 0:10) {
  k <- if (i %in% 1:8) setdiff(1:8, i) else 1:8; th <- if (i %in% 1:8) theta.jack[i] else theta.hat; par(mar = c(5, 5, 3.5, 1))
  plot(NULL, xlim = c(0, 11000), ylim = c(-3300, 3200), xlab = "z", ylab = "y", cex.lab = 1.5, cex.axis = 1.3, cex.main = 1.5,
       main = if (i == 0) sprintf("All 8 people: slope = %.3f", theta.hat) else if (i <= 8) sprintf("Without person %d: slope = %.3f", i, th) else "Each person was left out once")
  abline(h = 0, v = 0, col = "grey75", lwd = 2); abline(0, theta.hat, lwd = 3, lty = 3, col = "grey50"); if (i <= 8) abline(0, th, lwd = 4, col = orange)
  points(patch$z, patch$y, pch = 21, cex = 4, lwd = 2, bg = ifelse(1:8 %in% k, sky, "white"), col = ifelse(1:8 %in% k, navy, "grey75")); text(patch$z, patch$y, 1:8, cex = 1.3, font = 2, col = ifelse(1:8 %in% k, "black", "grey75"))
  par(mar = c(5, 1, 3.5, 1)); m <- min(i, 8); se <- sqrt(7 * mean((theta.jack - mean(theta.jack))^2))
  plot(NULL, xlim = c(-.36, .26), ylim = c(0, 9.6), yaxt = "n", ylab = "", xlab = "replicate", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.5,
       main = if (i == 0) "Dashed line: the estimate from all data" else if (i <= 8) sprintf("Influence: 7 x (all - without) = %.2f", 7 * (theta.hat - th)) else if (i == 9) sprintf("8 replicates: sd only %.3f", sd(theta.jack)) else sprintf("sd x 7/sqrt(8) = %.3f, bootstrap se = %.3f", se, sd(theta.b)))
  if (i == 10) { h <- hist(theta.b, breaks = 50, plot = FALSE); rect(h$breaks[-length(h$breaks)], 0, h$breaks[-1], 8.5 * h$counts / max(h$counts), col = "#FFCC0099", border = "white") }
  abline(v = theta.hat, lwd = 3, lty = 2, col = navy)
  if (m > 0) { points(theta.jack[1:m], 9 - 1:m, pch = 21, cex = 3.6, lwd = 2, bg = if (i <= 8) ifelse(1:m == m, orange, sky) else sky, col = navy); text(theta.jack[1:m], 9 - 1:m, 1:m, cex = 1.2, font = 2) }
}


# Examples 8.6 - 8.7: The Patch Ratio -----------------------------------------

n <- nrow(patch)
y <- patch$y; z <- patch$z
theta.hat <- mean(y) / mean(z)
theta.jack <- numeric(n)
for (i in 1:n)                                       # leave-one-out estimates
  theta.jack[i] <- mean(y[-i]) / mean(z[-i])
bias <- (n - 1) * (mean(theta.jack) - theta.hat)
se <- sqrt((n - 1) * mean((theta.jack - mean(theta.jack))^2))
rbind(jackknife = c(bias = bias, se = se),
      bootstrap = c(mean(theta.b) - theta.hat, sd(theta.b)))


# Checking the Activity -------------------------------------------------------

x <- c(2, 6, 6, 10, 26); n <- length(x)
plug.var <- function(x) mean((x - mean(x))^2)              # divides by n
th <- plug.var(x)
th.jack <- sapply(1:n, function(i) plug.var(x[-i]))
th.jack
bias.jack <- (n - 1) * (mean(th.jack) - th)
se.jack <- sqrt((n - 1) / n * sum((th.jack - mean(th.jack))^2))
c(theta.hat = th, bias = bias.jack, corrected = th - bias.jack, S2 = var(x),
  se = se.jack)


# Pseudovalues ----------------------------------------------------------------

pseudo <- n * th - (n - 1) * th.jack
pseudo
c(mean = mean(pseudo), se = sd(pseudo) / sqrt(n))         # as if they were data


# Example 8.8: When the Jackknife Fails ---------------------------------------

x <- c(29, 79, 41, 86, 91, 5, 50, 83, 51, 42)             # the sample in the book
n <- length(x)
M <- numeric(n); for (i in 1:n) M[i] <- median(x[-i])
M
set.seed(4750)
Mb <- replicate(1000, median(sample(x, size = n, replace = TRUE)))
c(jackknife = sqrt((n - 1) / n * sum((M - mean(M))^2)), bootstrap = sd(Mb))


# The Delete-d Jackknife ------------------------------------------------------

djack.se <- function(x, d, stat, R = 500) {
  n <- length(x)
  th <- replicate(R, stat(x[-sample(n, d)]))
  sqrt((n - d) / d * mean((th - mean(th))^2))
}

set.seed(4750); n <- 40; true.se <- sd(replicate(20000, median(rnorm(n))))
S <- replicate(200, { x <- rnorm(n); M <- sapply(1:n, function(i) median(x[-i]))
  c(sqrt((n - 1) * mean((M - mean(M))^2)), djack.se(x, 10, median, 300), sd(replicate(300, median(x[sample.int(n, n, TRUE)])))) })
par(mar = c(4.6, 10, .3, 1)); stripchart(list(bootstrap = S[3, ], "delete-10" = S[2, ], "delete-1" = S[1, ]), method = "jitter", jitter = .28, pch = 16, cex = 1.5, col = c("#e3641466", "#FFCC0099", "#00336655"), las = 1, xlab = "estimated standard error of the median, 200 samples of size 40", cex.lab = 1.5, cex.axis = 1.4)
abline(v = true.se, lwd = 4, col = orange, lty = 2)


# Example: The Upper Bound of a Uniform ---------------------------------------

one <- function(n) {                                      # theta = 5
  s <- sort(runif(n, 0, 5)); jack <- s[n] + (n - 1) / n * (s[n] - s[n - 1])
  c(max.error = s[n] - 5, jack.error = jack - 5, closer = abs(jack - 5) < abs(s[n] - 5))
}
set.seed(4750); N <- c("n = 10" = 10, "n = 30" = 30, "n = 100" = 100)
round(sapply(N, function(n) rowMeans(replicate(20000, one(n)))), 4)


# Jackknife-after-Bootstrap, Step by Step -------------------------------------

theta.boot <- function(patch, i) mean(patch[i, "y"]) / mean(patch[i, "z"])
set.seed(1111); boot.out <- boot(patch, statistic = theta.boot, R = 2000); A <- boot.array(boot.out); th <- boot.out$t[, 1]
js <- sapply(1:8, function(i) sd(th[A[, i] == 0])); up <- sapply(1:8, function(i) sum(abs(js[seq_len(i - 1)] - js[i]) < .003)); R <- 16; layout(matrix(1:2, 1), widths = c(1.05, 1))
for (i in 0:9) {
  keep <- if (i %in% 1:8) A[, i] == 0 else rep(TRUE, 2000); par(mar = c(1, 6.5, 5.2, 1))
  plot(NULL, xlim = c(.5, 8.5), ylim = c(R + .5, .5), axes = FALSE, xlab = "", ylab = "")
  title(main = if (i == 0) "How often each person was drawn" else if (i <= 8) sprintf("Keep the samples without person %d", i) else "Every person was left out once", cex.main = 1.5, line = 3.3)
  axis(3, 1:8, 1:8, cex.axis = 1.4, tick = FALSE, line = -.8); axis(2, 1:R, paste("sample", 1:R), las = 1, tick = FALSE, cex.axis = 1.1, line = -.6)
  for (r in 1:R) for (j in 1:8) { rect(j - .47, r - .45, j + .47, r + .45, border = NA, col = if (!keep[r]) "grey95" else if (j == i) "#e3641466" else sky); text(j, r, A[r, j], cex = 1.2, font = if (keep[r]) 2 else 1, col = if (keep[r]) "black" else "grey80") }
  par(mar = c(5, 1, 3.5, 1)); v <- th[keep]
  hist(th, breaks = seq(-1, 1, .02), col = "grey90", border = "white", xlim = c(-.4, .4), ylim = c(-130, 190), yaxt = "n", ylab = "", xlab = "bootstrap replicates of the patch ratio", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.5,
       main = if (i == 0) sprintf("All 2000 samples: se = %.3f", sd(th)) else if (i <= 8) sprintf("%d samples without person %d: se = %.3f", sum(keep), i, js[i]) else sprintf("Jackknife of the 8 values: se(se) = %.3f", sqrt(7 * mean((js - mean(js))^2))))
  if (i %in% 1:8) hist(v, breaks = seq(-1, 1, .02), col = gold, border = "white", add = TRUE)
  abline(h = 0, col = navy); at <- function(s) -.4 + (s - .06) / .07 * .8; if (i > 0) { m <- min(i, 8); segments(-.4, -110, .4, -110, lwd = 2, col = "grey60"); text(-.4, -20, "standard error without person", adj = 0, cex = 1.3)
    text(at(c(.07, .09, .11)), -125, c("0.07", "0.09", "0.11"), cex = 1.2); y <- -98 + 20 * up[1:m]; points(at(js[1:m]), y, pch = 21, cex = 3, bg = ifelse(1:m == i, orange, sky), col = navy, lwd = 2); text(at(js[1:m]), y, 1:m, cex = 1.1) }
}


# Examples 9.1 - 9.2: Jackknife-after-Bootstrap in R --------------------------

theta.boot <- function(patch, i) mean(patch[i, "y"]) / mean(patch[i, "z"])
set.seed(1111)
boot.out <- boot(patch, statistic = theta.boot, R = 2000)
A <- boot.array(boot.out)                      # B x n matrix: how often was x_i drawn?
theta.b <- boot.out$t
n <- NROW(patch)
jack.se <- numeric(n)
for (i in 1:n) jack.se[i] <- sd(theta.b[A[, i] == 0])      # only samples without x_i
round(jack.se, 3)
c(se.boot = sd(theta.b), se.of.se = sqrt((n - 1) * mean((jack.se - mean(jack.se))^2)))


# Examples 9.10 - 9.11: Influence ---------------------------------------------

round(empinf(boot.out, type = "jack"), 3)

jack.after.boot(boot.out, useJ = TRUE,
                stinf = FALSE)

par(mar = c(5, 5, .5, 1)); pr <- c(.05, .1, .16, .5, .84, .9, .95); tb <- boot.out$t[, 1]
J <- sapply(1:8, function(i) mean(tb[A[, i] == 0])); lx <- 7 * (mean(J) - J); Q <- sapply(1:8, function(i) quantile(tb[A[, i] == 0], pr) - J[i]); o <- order(lx)
plot(NULL, xlim = range(lx) + c(-.03, .03), ylim = c(-.29, .2), xlab = "influence (from the bootstrap samples)", ylab = "quantiles 5, 10, 16, 50, 84, 90, 95%", cex.lab = 1.5, cex.axis = 1.3)
abline(h = quantile(tb, pr) - mean(tb), lty = 2, col = "grey60", lwd = 2); for (k in 1:7) lines(lx[o], Q[k, o], type = "b", pch = 8, lwd = 2.5, cex = 1.4, col = if (k == 4) orange else navy)
text(lx, -.235 + c(0, 0, 0, 0, -.04, 0, 0, -.04), 1:8, cex = 1.7, font = 2)


# Examples 9.5 - 9.6: Resampling Cases (Iron Data) ----------------------------

x <- iron$chemical; y <- iron$magnetic
L1 <- lm(y ~ x)
m <- 2000; n <- NROW(x)
set.seed(4750)
out <- replicate(m, expr = {
  i <- sample(1:n, replace = TRUE, size = n)
  xstar <- x[i]; ystar <- y[i]
  lm(ystar ~ xstar)$coeff
})

rbind(estimate = L1$coeff,
      bias = rowMeans(out) - L1$coeff,
      se.boot = apply(out, 1, sd),
      se.lm = summary(L1)$coeff[, 2])

par(mar = c(5, 5, 3, 1)); plot(x, y, pch = 16, cex = 1.6, col = navy, xlab = "chemical", ylab = "magnetic", main = "Fits of 100 bootstrap samples", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.6)
for (b in 1:100) abline(out[1, b], out[2, b], col = "#e3641433", lwd = 2); abline(L1, lwd = 4, col = navy)


# Examples 9.7 - 9.8: Resampling Errors (Mammals) -----------------------------

x <- log(MASS::mammals$body)
y <- log(MASS::mammals$brain)
L <- lm(y ~ x)
r <- rstandard(L, sd = 1); r <- r - mean(r)
set.seed(4750)
ests <- replicate(2000, expr = {
  estar <- sample(r, replace = TRUE)
  ystar <- L$fitted.values + estar
  lm(ystar ~ x)$coeff
})

rbind(estimate = L$coeff,
      se.boot = apply(ests, 1, sd),
      se.lm = summary(L)$coeff[, 2])

par(mar = c(5, 5, 3, 1)); plot(x, y, pch = 16, cex = 1.6, col = navy, xlab = "log(body weight)", ylab = "log(brain weight)", main = sprintf("slope %.2f", coef(L)[2]), cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.6); abline(L, lwd = 4, col = orange)


# Example 9.9: A Trap With the Index ------------------------------------------

full <- data.frame(x, yhat = L$fitted.values, r)     # r: centered modified residuals
version.A <- function(d, i) data.frame(x = d$x,    y = d$yhat    + d$r[i])
version.B <- function(d, i) data.frame(x = d$x[i], y = d$yhat[i] + d$r[i])
d <- full[1:4, ]; i <- c(3, 1, 3, 2)                 # only four species, one index i
round(data.frame(x = d$x, y = d$yhat + d$r,
                 A = version.A(d, i), B = version.B(d, i)), 2)

set.seed(4750)
b9 <- boot(full, function(d, i) lm(y ~ x, version.A(d, i))$coeff[2], R = 2000)


# Into the Package: CompStat 0.0.20 -------------------------------------------

# (not run on the slide)
# # remotes::install_github("mmadoliat/CompStat@main")
# library(CompStat)
# ratio <- function(d) mean(d$y) / mean(d$z)
# jackknife(patch, ratio)[c("estimate", "bias", "se")]
# set.seed(4750)
# jack_after_boot(patch, ratio, B = 2000)
# boot_lm(log(brain) ~ log(body), MASS::mammals, method = "residuals", B = 2000)$se

