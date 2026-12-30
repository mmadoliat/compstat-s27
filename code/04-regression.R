# MATH 4750 / MSSC 5750 Computational Statistics: Linear Regression
# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/04-regression.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 4: Linear Regression ------------------------------------------------

library(MASS)                       # whiteside and Cars93 (MASS comes with R)
Advertising <- read.csv("data/Advertising.csv")[, -1]
navy <- "#003366"; gold <- "#FFCC00"; sky <- "#A7D5E8"; orange <- "#e36414"; pink <- "#F26BAA"
big <- list(cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.6)


# What Does a TV Budget Buy? --------------------------------------------------

par(mfrow = c(1, 3), mar = c(5, 5, 1, 1))
for (v in c("TV", "radio", "newspaper"))
  plot(Advertising[[v]], Advertising$sales, pch = 21, bg = gold, col = navy, cex = 1.7, xlab = v, ylab = "sales", cex.lab = 1.9, cex.axis = 1.6)


# The Linear Regression Model -------------------------------------------------

f <- function(x) 4 + 0.35 * x + 0.6 * sin(x); x <- seq(1.5, 8.5, length = 100)
par(mar = c(5, 5, 1, 1)); plot(x, f(x), type = "l", lwd = 5, col = orange, ylab = "f(x)", cex.lab = 1.6, cex.axis = 1.4)
abline(lm(f(x) ~ x), lwd = 5, col = navy)
legend("topleft", c("true f(x)", "best line"), col = c(orange, navy), lwd = 5, bty = "n", cex = 1.7)


# Estimation by Least Squares -------------------------------------------------

x <- Advertising$TV; y <- Advertising$sales
b1 <- sum((x - mean(x)) * (y - mean(y))) / sum((x - mean(x))^2)
b0 <- mean(y) - b1 * mean(x)
rbind(formula = c(b0, b1), lm = coef(lm(sales ~ TV, data = Advertising)))


# Why This Slope? Rotate the Line ---------------------------------------------

Sxx <- sum((x - mean(x))^2); Sxy <- sum((x - mean(x)) * (y - mean(y))); Syy <- sum((y - mean(y))^2)
rss <- function(b) Syy - 2 * b * Sxy + b^2 * Sxx
bs <- c(seq(-0.01, 0.10, by = 0.01), b1); par(mfrow = c(1, 2))
for (k in seq_along(bs)) {
  b <- bs[k]; last <- k == length(bs); fit <- mean(y) + b * (x - mean(x))
  par(mar = c(5, 5, 3.5, 1))
  plot(x, y, type = "n", ylim = c(0, 28), xlab = "TV", ylab = "sales", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.5,
       main = if (last) sprintf("Least squares: slope %.4f", b) else sprintf("Try the slope %.2f", b))
  segments(x, y, x, fit, col = "grey70", lwd = 1.5); points(x, y, pch = 21, bg = gold, col = navy, cex = 1.3)
  abline(mean(y) - b * mean(x), b, lwd = 5, col = if (last) navy else orange); points(mean(x), mean(y), pch = 23, bg = "white", cex = 2.6, lwd = 3)
  plot(NULL, xlim = c(-0.015, 0.105), ylim = c(0, 11), xlab = "slope", ylab = "RSS / 1000", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.5,
       main = if (last) sprintf("Smallest RSS = %.0f, at Sxy / Sxx", rss(b)) else sprintf("RSS = %.0f%s", rss(b), if (k > 1) if (rss(b) < rss(bs[k - 1])) ", going down" else ", going up again" else ""))
  if (last) curve(rss(x) / 1000, -0.015, 0.105, add = TRUE, lwd = 3, col = "grey60")
  points(bs[1:k], rss(bs[1:k]) / 1000, pch = 19, cex = 2, col = orange)
  if (last) { abline(v = b1, lty = 2, lwd = 3, col = navy); points(b1, rss(b1) / 1000, pch = 19, cex = 3, col = navy) }
}


# Checking the Activity -------------------------------------------------------

five <- data.frame(hours = 0:4,
                   score = c(3, 5, 4, 8, 10))
two  <- data.frame(hours = 2:3, score = c(7, 7))
fit  <- lm(score ~ hours, data = five)
line <- function(h) cbind(1, h) %*% coef(fit)
nearest <- function(h) sapply(h, function(z)
  five$score[which.min(abs(five$hours - z))])
sse <- function(data, rule)
  sum((data$score - rule(data$hours))^2)
rules <- list(line = line, nearest = nearest)
sapply(rules, sse, data = five)
sapply(rules, sse, data = two)

par(mfrow = c(2, 1), mar = c(4.5, 5, 2.5, 1)); g <- seq(0, 4, .005)
for (i in 1:2) {
  plot(score ~ hours, five, pch = 21, bg = gold, col = navy, cex = 2.4, lwd = 2, ylim = c(2, 11), cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.5,
       main = c(sprintf("Least squares: y = %.1f + %.1f x", coef(fit)[1], coef(fit)[2]), "The nearest student")[i])
  lines(g, if (i == 1) line(g) else nearest(g), lwd = 5, col = navy)
  points(two, pch = 24, bg = orange, cex = 2.2, lwd = 2)
}


# How Much Would the Slope Change? --------------------------------------------

set.seed(4750); par(mar = c(5, 5, 3, 1)); xs <- runif(30, -2, 2)
plot(NULL, xlim = c(-2, 2), ylim = c(-7, 11), xlab = "x", ylab = "y", main = "Ten samples from one model, ten lines", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.6)
for (r in 1:10) { ys <- 2 + 3 * xs + rnorm(30, sd = 4); if (r == 1) points(xs, ys, pch = 21, bg = gold, col = navy, cex = 1.6); abline(lm(ys ~ xs), lwd = 3, col = sky) }
abline(2, 3, lwd = 6, col = orange); legend("topleft", c("true line", "estimated lines"), col = c(orange, sky), lwd = 5, bty = "n", cex = 1.6)


# Simulating the Sampling Distribution of \hat\beta_1 -------------------------

set.seed(4750);  xs <- runif(100, -2, 2)                   # a fixed design
beta0 <- 2;  beta1 <- 3;  sigma <- 2                       # the truth
sims <- t(replicate(2000, {
  ys <- beta0 + beta1 * xs + rnorm(100, sd = sigma)        # a new sample
  summary(lm(ys ~ xs))$coefficients[2, 1:2]                # slope and its se
}))
covered <- abs(sims[, 1] - beta1) <= qt(.975, 98) * sims[, 2]
c(sd.of.slopes = sd(sims[, 1]), formula = sigma / sqrt(sum((xs - mean(xs))^2)),
  coverage = mean(covered))

par(mar = c(4.5, 1, 1, 1)); hist(sims[, 1], breaks = 50, col = gold, border = "white", main = "", yaxt = "n", ylab = "", xlab = "2000 estimated slopes (true slope: 3)", cex.lab = 1.5, cex.axis = 1.4)
abline(v = beta1, lwd = 4, lty = 2, col = navy)


# Tests and Measures of Fit ---------------------------------------------------

fit_tv <- lm(sales ~ TV, data = Advertising)
round(summary(fit_tv)$coefficients, 4)
RSS <- sum(resid(fit_tv)^2); TSS <- sum((y - mean(y))^2)
c(RSE = sqrt(RSS / (length(y) - 2)), R2 = 1 - RSS / TSS, r.squared = cor(x, y)^2)


# Many Predictors -------------------------------------------------------------

fit_p <- lm(sales ~ TV + radio, Advertising); gx <- seq(0, 300, 25); gy <- seq(0, 50, 5)
par(mar = c(0, 1, 0, 1)); s <- Advertising[seq(3, 200, by = 5), ]
V <- persp(gx, gy, outer(gx, gy, function(a, b) predict(fit_p, data.frame(TV = a, radio = b))), theta = -30, phi = 12, expand = 0.62, col = "#A7D5E8AA", border = "#00336655",
           xlab = "TV", ylab = "radio", zlab = "sales", zlim = c(0, 28), cex.lab = 1.7)
a <- trans3d(s$TV, s$radio, s$sales, V); b <- trans3d(s$TV, s$radio, predict(fit_p, s), V)
segments(a$x, a$y, b$x, b$y, lwd = 3, col = orange); points(a, pch = 21, bg = ifelse(s$sales > predict(fit_p, s), gold, "white"), col = navy, cex = 2, lwd = 2)


# The Same Idea With Matrices -------------------------------------------------

X <- cbind(one = 1, as.matrix(Advertising[, c("TV", "radio", "newspaper")]))
y <- Advertising$sales
inverse <- drop(solve(t(X) %*% X) %*% t(X) %*% y)     # the formula, word for word
normal  <- drop(solve(crossprod(X), crossprod(X, y))) # no inverse
qr.fit  <- qr.coef(qr(X), y)                          # QR: what lm() does
round(cbind(inverse, normal, qr.fit), 5)


# Why lm() Uses QR ------------------------------------------------------------

try(x6 <- outer(1:20, 0:6, "^"))
try(y6 <- x6 %*% rep(1, 7))
try(max(abs(qr.coef(qr(x6), y6) - 1)))
try(solve(crossprod(x6), crossprod(x6, y6)))


# Our Own lm() ----------------------------------------------------------------

ols <- function(X, y) {                # X has the column of ones, and p counts it
  n <- nrow(X); p <- ncol(X); QR <- qr(X); beta <- qr.coef(QR, y)
  rss <- sum((y - X %*% beta)^2); sigma <- sqrt(rss / (n - p)) # RSE
  se <- sigma * sqrt(diag(chol2inv(qr.R(QR)))); t <- beta / se # (X'X)^-1 from R
  list(coefficients = cbind(beta, se, t, p.value = 2 * pt(-abs(t), n - p)),
       sigma = sigma, r2 = 1 - rss / sum((y - mean(y))^2))
}
fit <- ols(X, y);  round(fit$coefficients, 4)


# The Newspaper Puzzle --------------------------------------------------------

round(cor(Advertising), 3)


# The Woes of Interpreting Coefficients ---------------------------------------

set.seed(4750); n <- 200                      # 200 pockets
quarters <- rpois(n, 3)
small <- matrix(rpois(3 * n, 2), n)           # pennies, nickels, dimes
pocket <- data.frame(money = drop(0.25 * quarters + small %*% c(0.01, 0.05, 0.10)),
                     coins = quarters + rowSums(small), small.coins = rowSums(small))
coef(lm(money ~ small.coins, pocket))
coef(lm(money ~ coins + small.coins, pocket))


# Is Any Predictor Useful? Which Ones? ----------------------------------------

fit3 <- lm(sales ~ TV + radio + newspaper, data = Advertising)
round(summary(fit3)$fstatistic, 1)


# Two Different Intervals -----------------------------------------------------

fit_tv <- lm(sales ~ TV, data = Advertising);  new <- data.frame(TV = 100)
ci <- predict(fit_tv, new, interval = "confidence")
pred <- predict(fit_tv, new, interval = "prediction")
rbind(confidence = ci[1, ], prediction = pred[1, ])

g <- data.frame(TV = 0:300); C <- predict(fit_tv, g, interval = "confidence"); P <- predict(fit_tv, g, interval = "prediction")
par(mar = c(4.5, 5, .5, 1)); plot(sales ~ TV, Advertising, type = "n", ylim = c(-1, 29), cex.lab = 1.5, cex.axis = 1.4)
polygon(c(0:300, 300:0), c(P[, 2], rev(P[, 3])), col = "#A7D5E877", border = NA); polygon(c(0:300, 300:0), c(C[, 2], rev(C[, 3])), col = "#FFCC00CC", border = NA)
points(sales ~ TV, Advertising, pch = 19, col = "#00336688", cex = 1.1); abline(fit_tv, lwd = 4, col = navy); abline(v = 100, lty = 2, lwd = 3, col = orange)
legend("topleft", c("prediction interval", "confidence interval"), fill = c(sky, gold), bty = "n", cex = 1.5)


# Two Groups: Dummy Variables -------------------------------------------------

fit_w <- lm(Gas ~ Temp * Insul,
            data = whiteside)
setNames(round(coef(fit_w), 2),
         paste0("b", 0:3))

par(mar = c(5, 5, 1, 1)); cw <- c(Before = navy, After = orange)
plot(Gas ~ Temp, whiteside, pch = 21, bg = cw[as.character(Insul)], col = "white", cex = 2.2, xlab = "outside temperature (C)", ylab = "gas (1000 cubic feet)", cex.lab = 1.6, cex.axis = 1.4)
for (g in names(cw)) { z <- data.frame(Temp = c(-1, 10.5), Insul = g); lines(z$Temp, predict(fit_w, z), lwd = 5, col = cw[g]) }
legend("topright", names(cw), col = cw, lwd = 5, pch = 19, bty = "n", cex = 1.7)


# Synergy: The Interaction of TV and Radio ------------------------------------

fit_add <- lm(sales ~ TV + radio, data = Advertising)
fit_int <- lm(sales ~ TV * radio, data = Advertising)
round(summary(fit_int)$coefficients, 4)

r2 <- c(summary(fit_add)$r.squared, summary(fit_int)$r.squared)


# Non-Linear Effects ----------------------------------------------------------

par(mar = c(4.5, 5, .5, 1)); plot(MPG.city ~ Horsepower, Cars93, pch = 21, bg = "grey85", col = "grey40", cex = 1.8, cex.lab = 1.5, cex.axis = 1.4)
hp <- data.frame(Horsepower = 55:300); co <- c(gold, navy, orange); dg <- c(1, 2, 5)
for (k in 1:3) lines(hp$Horsepower, predict(lm(MPG.city ~ poly(Horsepower, dg[k]), Cars93), hp), lwd = 5, col = co[k])
legend("topright", c("linear", "degree 2", "degree 5"), col = co, lwd = 5, bty = "n", cex = 1.6)

fit2 <- lm(MPG.city ~ Horsepower + I(Horsepower^2), data = Cars93)
round(summary(fit2)$coefficients, 5)


# Potential Problems ----------------------------------------------------------

vif <- function(X) sapply(colnames(X),
  function(j) 1 / (1 - summary(
    lm(X[, j] ~ X[, colnames(X) != j])
  )$r.squared))
A <- as.matrix(Advertising[, 1:3])
round(vif(A), 2)
M <- as.matrix(mtcars[, c("cyl", "disp", "hp",
                          "wt", "qsec")])
round(vif(M), 1)


# K Nearest Neighbors ---------------------------------------------------------

knn_reg <- function(X_train, y_train,
                    X_new, k) {
  X_train <- as.matrix(X_train)
  X_new <- as.matrix(X_new)
  apply(X_new, 1, function(x0) {
    d <- colSums((t(X_train) - x0)^2)
    mean(y_train[order(d)[1:k]])
  })
}

set.seed(4750); n <- 100; truth <- function(x) sin(1.6 * x) + 0.3 * x
xtr <- runif(n, 0, 6); ytr <- truth(xtr) + rnorm(n, sd = 0.45); g <- seq(0, 6, .02)
nb <- order(abs(xtr - 4))[1:15]; par(mar = c(5, 5, 3, 1))
plot(xtr, ytr, pch = 21, bg = "grey85", col = "grey40", cex = 1.8, xlab = "x", ylab = "y", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.6, main = "K = 15 neighbors of x = 4")
rect(min(xtr[nb]), -9, max(xtr[nb]), 9, col = "#A7D5E866", border = NA); points(xtr[nb], ytr[nb], pch = 21, bg = gold, col = navy, cex = 2)
lines(g, knn_reg(xtr, ytr, g, 15), lwd = 4, col = navy); points(4, knn_reg(xtr, ytr, 4, 15), pch = 19, col = orange, cex = 3)


# From K=1 to K=n -------------------------------------------------------------

set.seed(4751); xte <- runif(1000, 0, 6); yte <- truth(xte) + rnorm(1000, sd = 0.45)
Ks <- c(1, 2, 3, 5, 8, 12, 18, 25, 35, 50, 70, 85, 100)
e <- sapply(Ks, function(k) c(mean((ytr - knn_reg(xtr, ytr, xtr, k))^2), mean((yte - knn_reg(xtr, ytr, xte, k))^2)))
lm.e <- mean((yte - predict(lm(ytr ~ xtr), data.frame(xtr = xte)))^2); best <- which.min(e[2, ]); par(mfrow = c(1, 2))
for (i in seq_along(Ks)) {
  k <- Ks[i]; par(mar = c(5, 5, 3.5, 1))
  plot(xtr, ytr, pch = 21, bg = "grey85", col = "grey50", cex = 1.4, xlab = "x", ylab = "y", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.5,
       main = sprintf("K = %d: %s", k, if (k == 1) "through every point" else if (e[2, i] < 1.05 * min(e[2, ])) "close to the truth" else if (i < best) "still chasing the noise" else if (k == n) "the mean of all points" else if (e[2, i] < 1.25 * min(e[2, ])) "a little too smooth" else "too smooth"))
  lines(g, truth(g), lwd = 4, col = orange, lty = 2); lines(g, knn_reg(xtr, ytr, g, k), lwd = 5, col = navy)
  plot(NULL, log = "x", xlim = c(1, 100), ylim = c(0, max(e)), xlab = "K (log scale)", ylab = "mean squared error", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.5, main = sprintf("Training error %.2f, test error %.2f", e[1, i], e[2, i]))
  abline(h = lm.e, lty = 2, lwd = 3, col = "grey50"); text(1, lm.e, "test error of the line", adj = c(0, -.5), cex = 1.3, col = "grey40")
  lines(Ks[1:i], e[1, 1:i], type = "o", pch = 19, lwd = 4, cex = 1.5, col = sky); lines(Ks[1:i], e[2, 1:i], type = "o", pch = 19, lwd = 4, cex = 1.5, col = navy)
  legend("bottomright", c("test (new data)", "training"), col = c(navy, sky), lwd = 4, pch = 19, bty = "n", cex = 1.4)
}


# Not So Good in High Dimensions ----------------------------------------------

f1 <- function(X) 2 + 2 * X[, 1] + 0.9 * sin(4 * X[, 1]); ks <- c(1, 2, 3, 5, 7, 9); m <- 50
one <- function(p) {
  A <- matrix(runif(m * p, -1, 1), m); N <- matrix(runif(300 * p, -1, 1), 300); ya <- f1(A) + rnorm(m, sd = .3); yn <- f1(N) + rnorm(300, sd = .3)
  O <- apply(outer(rowSums(N^2), rowSums(A^2), "+") - 2 * N %*% t(A), 1, order)
  c(sapply(ks, function(k) mean((yn - colMeans(matrix(ya[O[1:k, ]], k)))^2)), mean((yn - cbind(1, N) %*% coef(lm(ya ~ A)))^2)) }
set.seed(4750); ps <- c(1, 2, 3, 4, 10, 20); r <- sapply(ps, function(p) rowMeans(replicate(30, one(p)))); par(mfrow = c(1, 6), mar = c(5, 4.5, 3, .5))
for (i in 1:6) { plot(1 / ks, r[1:6, i], type = "o", pch = 19, lwd = 4, cex = 1.8, col = navy, ylim = c(0, 2.4), xlab = "1/K", ylab = if (i == 1) "test MSE" else "", main = paste("p =", ps[i]), cex.lab = 1.9, cex.axis = 1.5, cex.main = 2.2); abline(h = r[7, i], lty = 2, lwd = 4, col = orange) }


# Into the Package: CompStat 0.0.4 --------------------------------------------

# (not run on the slide)
# # remotes::install_github("mmadoliat/CompStat@main")
# library(CompStat)
# A <- as.matrix(Advertising[, c("TV", "radio", "newspaper")])
# ols(A, Advertising$sales)$coefficients
# vif(A)
# knn_reg(A, Advertising$sales, X_new = rbind(c(100, 20, 10)), k = 9)

