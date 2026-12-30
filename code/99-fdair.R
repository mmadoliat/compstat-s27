# MATH 4750 / MSSC 5750 Computational Statistics: Functional Data with R
# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/99-fdair.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Functional Data with R ------------------------------------------------------

library(splines)
navy <- "#003366"; gold <- "#FFCC00"; sky <- "#A7D5E8"; orange <- "#e36414"; pink <- "#F26BAA"; grey <- "#E0E0E0"
temp <- as.matrix(read.csv("data/temp_ca.csv", check.names = FALSE))       # 365 days x 35 stations
precip <- as.matrix(read.csv("data/precip_ca.csv", check.names = FALSE))
day <- (1:365) - 0.5
one <- list(cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.8)


# 35 Weather Stations ---------------------------------------------------------

par(mfrow = c(1, 2), mar = c(5, 5, 3, 1))
for (v in 1:2) { M <- list(temp, precip)[[v]]; graphics::matplot(day, M, type = "l", lty = 1, lwd = 1.5, col = "#00336655", xlab = "day", ylab = c("degrees C", "mm per day")[v], main = c("Temperature", "Precipitation")[v], cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.8); lines(day, M[, "Vancouver"], lwd = 5, col = orange) }


# What Makes Data Functional? -------------------------------------------------

par(mfrow = c(2, 1), mar = c(4.5, 5, 2.5, 1))
plot(day, temp[, "Vancouver"], pch = 20, col = navy, xlab = "day", ylab = "degrees C", main = "Vancouver: little noise", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.6)
plot(day, precip[, "Vancouver"], pch = 20, col = navy, xlab = "day", ylab = "mm per day", main = "Vancouver: a lot of noise", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.6)


# A Basis Expansion Is a Regression -------------------------------------------

y <- temp[, "Vancouver"]; tt <- day / 365
c(monomials = kappa(outer(tt, 0:7, `^`)), orthogonal = kappa(cbind(1, poly(tt, 7))))


# The Fourier Basis: For Periodic Data ----------------------------------------

fourier_basis <- function(t, K, P = 365) {
  B <- matrix(1, length(t), 1)
  for (k in seq_len(K)) B <- cbind(B, sin(2 * pi * k * t / P), cos(2 * pi * k * t / P))
  B
}
fit <- lm.fit(fourier_basis(day, 3), y)                  # 7 basis functions

par(mfrow = c(1, 2), mar = c(4.5, 5, 2.5, 1))
graphics::matplot(day, fourier_basis(day, 2)[, 2:5], type = "l", lty = c(1, 2, 1, 2), col = c(navy, navy, orange, orange), lwd = 4, xlab = "day", ylab = "", main = "sine and cosine, once and twice per year", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.7)
plot(day, y, pch = 20, col = "#00336666", xlab = "day", ylab = "degrees C", main = "Vancouver with 7 basis functions", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.7); lines(day, fit$fitted.values, lwd = 5, col = orange)


# Splines: Polynomials in Pieces ----------------------------------------------

kn <- seq(0, 365, length.out = 9)[2:8]
Phi <- bs(day, knots = kn,
          intercept = TRUE)
c(functions = ncol(Phi),
  zeros = mean(Phi == 0))

fit <- lm.fit(Phi, y); par(mar = c(5, 5, 3, 1)); plot(day, y, pch = 20, col = "#00336655", xlab = "day", ylab = "degrees C", ylim = c(0, 20), main = "11 B-splines and their weighted sum", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.8)
abline(v = kn, lty = 3, col = "grey60"); for (k in 1:11) lines(day, ifelse(Phi[, k] > 0, Phi[, k] * fit$coefficients[k], NA), lwd = 3, col = hcl.colors(11, "Dark 3")[k]); lines(day, fit$fitted.values, lwd = 6, col = orange)


# How Many Basis Functions? ---------------------------------------------------

yp <- precip[, "Vancouver"]; ocv <- sapply(0:20, function(K) { P <- fourier_basis(day, K); f <- lm.fit(P, yp); mean((f$residuals / (1 - rowSums(qr.Q(f$qr)^2)))^2) }); nb <- 2 * (0:20) + 1; best <- nb[which.min(ocv)]
par(mfrow = c(1, 3), mar = c(5, 5, 3, 1))
for (K in c(1, 60)) { plot(day, yp, pch = 20, col = "#00336655", xlab = "day", ylab = "mm per day", main = sprintf("%d functions: too %s", 2 * K + 1, if (K == 1) "few" else "many"), cex.lab = 1.7, cex.axis = 1.5, cex.main = 2); lines(day, lm.fit(fourier_basis(day, K), yp)$fitted.values, lwd = 4, col = orange) }
plot(nb[-1], ocv[-1], type = "b", pch = 21, bg = gold, col = navy, lwd = 3, cex = 2, xlab = "number of functions", ylab = "", main = "cross-validation error", cex.lab = 1.7, cex.axis = 1.5, cex.main = 2); abline(v = best, lty = 2, lwd = 3, col = orange)


# A Band Around the Curve -----------------------------------------------------

P <- fourier_basis(day, 6)                                     # 13 functions
f <- lm.fit(P, yp); S.diag <- rowSums(qr.Q(f$qr)^2)
se <- sqrt(sum(f$residuals^2) / (365 - 13) * S.diag)

par(mar = c(4.5, 5, 2.5, 1)); plot(day, yp, pch = 20, col = "grey60", xlab = "day", ylab = "mm per day", main = "Vancouver precipitation, fit and fit +/- 2 standard errors", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.7)
polygon(c(day, rev(day)), c(f$fitted.values + 2 * se, rev(f$fitted.values - 2 * se)), col = "#FFCC0099", border = NA); lines(day, f$fitted.values, lwd = 5, col = navy)


# Measuring Roughness ---------------------------------------------------------

curv <- function(K) { B <- matrix(0, 365, 1); for (k in seq_len(K)) { w <- 2 * pi * k / 365; B <- cbind(B, -w^2 * sin(w * day), -w^2 * cos(w * day)) }; drop(B %*% lm.fit(fourier_basis(day, K), yp)$coefficients) }
par(mfrow = c(1, 2), mar = c(4.5, 5, 3, 1)); J <- c(sum(curv(3)^2), sum(curv(26)^2))
plot(day, yp, pch = 20, col = "grey70", xlab = "day", ylab = "mm per day", main = "7 and 53 Fourier functions", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.8); lines(day, lm.fit(fourier_basis(day, 26), yp)$fitted.values, lwd = 3, col = orange); lines(day, lm.fit(fourier_basis(day, 3), yp)$fitted.values, lwd = 6, col = navy)
plot(day, curv(26), type = "l", lwd = 3, col = orange, xlab = "day", ylab = "", main = sprintf("their second derivatives: J = %.4f and %.2f", J[1], J[2]), cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.8); lines(day, curv(3), lwd = 6, col = navy)


# Penalized Least Squares -----------------------------------------------------

kn <- seq(-3, 40) * 365 / 37; Phi <- splineDesign(kn, day)     # 40 cubic B-splines
R <- crossprod(splineDesign(kn, day, derivs = rep(2, 365)))    # sum over days = integral
psmooth <- function(y, lambda) {
  S <- Phi %*% solve(crossprod(Phi) + lambda * R, t(Phi))
  df <- sum(diag(S)); fit <- drop(S %*% y); n <- length(y)
  list(fit = fit, df = df, gcv = n * sum((y - fit)^2) / (n - df)^2)
}
sapply(c(0, 1000, 1e12), function(l) psmooth(yp, l)$df)


# From Too Wiggly to Too Smooth -----------------------------------------------

L <- seq(1, 9, by = 0.5); fits <- lapply(10^L, function(l) psmooth(yp, l)); g <- sapply(fits, `[[`, "gcv"); b <- which.min(g); par(mfrow = c(1, 2))
for (k in seq_along(L)) {
  say <- if (k == b) "The GCV choice" else if (k < b - 1) "The curve follows the noise" else if (abs(k - b) <= 2) "Almost as good" else if (fits[[k]]$df > 3.5) "Real features disappear" else if (fits[[k]]$df > 2.3) "Only a slow trend is left" else "Almost a straight line"
  par(mar = c(5, 5, 3.5, 1)); plot(day, yp, pch = 20, col = "grey65", xlab = "day", ylab = "mm per day", main = say, cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.8); lines(day, fits[[k]]$fit, lwd = 6, col = if (k == b) navy else orange)
  plot(L, g, type = "l", lwd = 4, col = "grey75", xlab = expression(log[10](lambda)), ylab = "GCV", log = "y", main = sprintf("log lambda = %.1f: %.1f degrees of freedom", L[k], fits[[k]]$df), cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.7); abline(v = L[b], lty = 2, col = navy, lwd = 2); points(L[k], g[k], pch = 21, cex = 3, bg = if (k == b) navy else orange, col = navy, lwd = 2)
}


# The Same With smooth.spline() -----------------------------------------------

ss <- smooth.spline(day, yp)     # base R
ours <- psmooth(yp, 1000)
c(df.spline = ss$df, df.ours = ours$df,
  gcv.spline = ss$cv.crit,
  gcv.ours = ours$gcv)
mean(abs(fitted(ss) - ours$fit))

par(mar = c(5, 5, 1, 1)); plot(day, yp, pch = 20, col = "grey70", xlab = "day", ylab = "mm per day", cex.lab = 1.6, cex.axis = 1.4); lines(day, fitted(ss), lwd = 8, col = sky); lines(day, ours$fit, lwd = 3, col = navy, lty = 1)
legend("top", c("smooth.spline()", "40 B-splines, lambda = 1000"), lwd = c(8, 3), col = c(sky, navy), bty = "n", cex = 1.6)


# Surfaces: Tensor Products ---------------------------------------------------

zv <- volcano; xg <- seq(0, 1, length.out = 87); yg <- seq(0, 1, length.out = 61)
B <- kronecker(bs(yg, df = 8, intercept = TRUE), bs(xg, df = 10, intercept = TRUE))
fit <- lm.fit(B, as.vector(zv))
c(values = length(zv), coefficients = ncol(B), R2 = cor(fit$fitted.values, c(zv))^2)

par(mfrow = c(1, 2), mar = c(.5, .5, 2.5, .5))
persp(xg, yg, zv, theta = 130, phi = 30, expand = .5, col = gold, border = NA, shade = .5, box = FALSE, main = "volcano: 5307 values", cex.main = 1.7); persp(xg, yg, matrix(fit$fitted.values, 87), theta = 130, phi = 30, expand = .5, col = sky, border = NA, shade = .5, box = FALSE, main = "80 tensor product B-splines", cex.main = 1.7)


# Mean Curve and Covariance Surface -------------------------------------------

Xt <- t(temp)        # row = station
C <- cov(Xt)
range(diag(C))       # variances

k <- seq(3, 363, by = 5); par(mar = c(5, 5, 3, 1)); image(day[k], day[k], C[k, k], col = hcl.colors(40, "YlOrRd", rev = TRUE), xlab = "day s", ylab = "day t", main = "covariance surface C(s, t)", cex.lab = 1.7, cex.axis = 1.5, cex.main = 1.9); contour(day[k], day[k], C[k, k], add = TRUE, levels = seq(20, 100, 20), labcex = 1.6, lwd = 2, col = navy)


# Singular Value Decomposition ------------------------------------------------

Z <- volcano - mean(volcano); sv <- svd(Z); par(mfrow = c(1, 5), mar = c(1, 1, 3, 1))
for (k in c(1, 2, 5, 20)) image(sv$u[, 1:k, drop = FALSE] %*% diag(sv$d[1:k], k) %*% t(sv$v[, 1:k, drop = FALSE]), axes = FALSE, col = hcl.colors(60, "Terrain 2"), main = sprintf("rank %d: %.1f%%", k, 100 * sum(sv$d[1:k]^2) / sum(sv$d^2)), cex.main = 2)
image(Z, axes = FALSE, col = hcl.colors(60, "Terrain 2"), main = "original", cex.main = 2)


# PCA Is an SVD of Centered Data ----------------------------------------------

Xc <- scale(Xt, scale = FALSE)                          # 35 stations x 365 days
s <- svd(Xc)
flip <- diag(sign(colSums(s$v))); s$v <- s$v %*% flip; s$u <- s$u %*% flip
e <- eigen(cov(Xt), symmetric = TRUE)$values[1:4]
v <- s$d[1:4]^2; round(rbind(eigen = e, svd = v / 34, percent = 100 * v / sum(s$d^2)), 1)


# Functional PCA: The Directions Are Curves -----------------------------------

par(mfrow = c(1, 3), mar = c(5, 5, 3, 1)); mu <- colMeans(Xt); share <- 100 * s$d^2 / sum(s$d^2)
graphics::matplot(day, s$v[, 1:3], type = "l", lty = 1, lwd = 5, col = c(navy, orange, sky), xlab = "day", ylab = "", main = "eigenfunctions", cex.lab = 1.7, cex.axis = 1.5, cex.main = 2, ylim = c(-.12, .17)); abline(h = 0, col = "grey60"); legend("top", sprintf("PC%d: %.1f%%", 1:3, share[1:3]), lwd = 5, col = c(navy, orange, sky), bty = "n", cex = 1.5, ncol = 2)
for (k in 1:2) { a <- 2 * s$d[k] / sqrt(34) * s$v[, k]; plot(day, mu, type = "l", lwd = 5, ylim = c(-36, 26), xlab = "day", ylab = "degrees C", main = sprintf("mean +/- 2 sd of PC%d", k), cex.lab = 1.7, cex.axis = 1.5, cex.main = 2); lines(day, mu + a, lwd = 4, col = orange, lty = 2); lines(day, mu - a, lwd = 4, col = navy, lty = 3); legend("topleft", c("+", "-"), col = c(orange, navy), lwd = 4, lty = 2:3, bty = "n", cex = 1.6) }


# The Map That PCA Finds ------------------------------------------------------

sc <- s$u[, 1:2] %*% diag(s$d[1:2]); par(mar = c(4.5, 5, 1, 1)); west <- colnames(temp) %in% c("Vancouver", "Victoria", "Pr. Rupert"); north <- colnames(temp) %in% c("Resolute", "Iqaluit", "Inuvik", "Churchill", "Yellowknife", "Dawson")
plot(sc, type = "n", xlab = "score on PC1 (right: warm)", ylab = "score on PC2", cex.lab = 1.6, cex.axis = 1.4, xlim = c(-370, 215), ylim = c(-112, 66)); abline(h = 0, v = 0, col = "grey80"); cl <- ifelse(west, orange, ifelse(north, "#16a5f5", navy)); points(sc, pch = 21, bg = cl, col = "white", cex = 1.8)
show <- colnames(temp) %in% c("Vancouver", "Victoria", "Pr. Rupert", "Resolute", "Iqaluit", "Inuvik", "Churchill", "Yellowknife", "Dawson", "Winnipeg", "Toronto", "Kamloops", "Whitehorse", "Halifax", "St. Johns", "Montreal", "Edmonton"); text(sc[show, ], labels = colnames(temp)[show], pos = c(Vancouver = 3, Dawson = 3, Kamloops = 4, Winnipeg = 3, Montreal = 4, Edmonton = 1, Toronto = 1)[colnames(temp)[show]] |> (\(p) ifelse(is.na(p), 1, p))(), cex = 1.35, font = 2, col = cl[show])


# Smooth Eigenfunctions and Missing Data --------------------------------------

Om <- crossprod(diff(diag(365), differences = 2)); set.seed(4750)
N <- Xc + rnorm(length(Xc), sd = 8)              # add a lot of noise
v <- svd(N)$v[, 1]; v.raw <- v
for (it in 1:50) {
  u <- N %*% v
  v <- solve(diag(365) + 1e4 * Om, crossprod(N, u)); v <- v / sqrt(sum(v^2))
}
abs(c(raw = cor(v.raw, s$v[, 1]), smooth = cor(v, s$v[, 1])))     # compare with PC1


# A Relative of PCA: Independent Components -----------------------------------

set.seed(4750); tm <- seq(0, 10, length.out = 1000); src <- cbind(sin(2 * tm), sign(sin(3 * tm))); mix <- src %*% matrix(c(1, 1, -1, 2), 2); ica <- fastICA::fastICA(mix, n.comp = 2)$S; pcs <- prcomp(mix)$x
par(mfcol = c(2, 4), mar = c(.5, .5, 3, .5)); nm <- c("sources", "microphones", "PCA", "ICA"); L4 <- list(src, mix, scale(pcs), ica)
for (j in 1:4) for (i in 1:2) { plot(tm, L4[[j]][, i], type = "l", lwd = 4, col = c(navy, orange)[i], axes = FALSE, xlab = "", ylab = "", main = if (i == 1) nm[j] else "", cex.main = 2); box(col = "grey70") }


# Objects of the fda Package --------------------------------------------------

suppressPackageStartupMessages(library(fda))
basis <- create.fourier.basis(rangeval = c(0, 365), nbasis = 65)
smooth <- smooth.basis(day, temp, fdPar(basis, int2Lfd(2), lambda = 10))
c(df = smooth$df, mean.gcv = mean(smooth$gcv))
tempfd <- smooth$fd                          # 35 functions in one object
round(eval.fd(c(15, 196), tempfd)[, c("Vancouver", "Resolute")], 1)      # Jan 15, Jul 15


# Functional PCA With fda -----------------------------------------------------

pc <- pca.fd(tempfd, nharm = 3)
share <- s$d[1:3]^2 / sum(s$d^2)
round(rbind(fda = pc$varprop,
            svd = share), 3)
abs(cor(pc$scores[, 1], s$u[, 1]))

V <- deriv.fd(smooth.basis(day, temp, fdPar(basis, int2Lfd(2), lambda = 1e5))$fd, 1); g <- seq(0, 365, length.out = 200); M <- eval.fd(g, V)[, c("Vancouver", "Winnipeg", "Resolute")]; par(mar = c(5, 5, 3, 1))
graphics::matplot(g, M, type = "l", lty = 1, lwd = 5, col = c(orange, navy, "#16a5f5"), xlab = "day", ylab = "degrees C per day", main = "first derivative: how fast does it warm up?", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.6); abline(h = 0, col = "grey60"); legend("topright", colnames(M), lwd = 5, col = c(orange, navy, "#16a5f5"), bty = "n", cex = 1.5)

