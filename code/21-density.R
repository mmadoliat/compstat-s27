# MATH 4750 / MSSC 5750 Computational Statistics: Density Estimation
# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/21-density.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 21: Density Estimation ----------------------------------------------

library(MASS)
navy <- "#003366"; gold <- "#FFCC00"; sky <- "#A7D5E8"; orange <- "#e36414"; pink <- "#F26BAA"
P <- function(...) par(cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.6, ...)


# Same Data, Three Stories ----------------------------------------------------

waiting <- geyser$waiting; n <- length(waiting)
P(mfrow = c(1, 3), mar = c(5, 1, 3, 1))
for (h in c(1, 8, 24)) hist(waiting, breaks = seq(40, 112, by = h), prob = TRUE, col = gold, border = "white", yaxt = "n", ylab = "", xlab = "waiting time (minutes)", main = paste("bin width", h))


# The Histogram as a Density Estimate -----------------------------------------

set.seed(4750); n <- 1000; x <- rnorm(n); x0 <- .1
nclass <- ceiling(1 + log2(n))                       # Sturges' rule
cwidth <- diff(range(x)) / nclass                    # bin width h
breaks <- min(x) + cwidth * 0:nclass
h.sturges <- hist(x, breaks = breaks, plot = FALSE)
b <- which.min(h.sturges$breaks <= x0) - 1           # the bin that contains x0
fhat <- h.sturges$counts[b] / (n * cwidth)
c(bin = b, count = h.sturges$counts[b], fhat = fhat, true = dnorm(x0))


# Three Rules for the Bin Width -----------------------------------------------

set.seed(4750)
N <- c(n20 = 20, n100 = 100, n1000 = 1000, n10000 = 10000)
rules <- function(x)
  c(Sturges = nclass.Sturges(x), Scott = nclass.scott(x), FD = nclass.FD(x))
sapply(N, function(m) rules(rnorm(m)))


# Example 12.3: Old Faithful With Scott's Rule --------------------------------

waiting <- geyser$waiting      # library(MASS)
n <- length(waiting)
h <- 3.5 * sd(waiting) * n^(-1/3)
m <- min(waiting)
M <- max(waiting)
nclass <- ceiling((M - m) / h)
breaks <- m + h * 0:nclass
h.scott <- hist(waiting, breaks, freq = FALSE)
h.auto <- hist(waiting, "scott", freq = FALSE)
c(h = h, nclass = nclass,
  used.by.hist = length(h.auto$counts))

P(mfrow = c(2, 1), mar = c(4.5, 5, 2.6, 1))
plot(h.scott, freq = FALSE, col = gold, border = "white", main = "our breaks: width 7.27", xlab = "waiting", xlim = c(40, 112))
plot(h.auto, freq = FALSE, col = sky, border = "white", main = 'breaks = "scott": width 10', xlab = "waiting", xlim = c(40, 112))


# Example 12.4: Frequency Polygon ---------------------------------------------

h <- 2.15 * sqrt(var(waiting)) * n^(-1/5)
br <- pretty(waiting, diff(range(waiting)) / h)
histg <- hist(waiting, br, freq = FALSE)
vx <- histg$mids; vy <- histg$density
delta <- diff(vx)[1]         # h after pretty()
vx <- c(vx[1] - delta, vx, max(vx) + delta)
vy <- c(0, vy, 0)            # close the ends
polygon(vx, vy)
fpoly <- approxfun(vx, vy)   # fhat, a function
integrate(fpoly, min(vx), max(vx))

P(mar = c(4.8, 5, 0.5, 1))
hist(waiting, breaks = br, freq = FALSE, col = "grey88", border = "white", main = "", xlim = range(vx))
lines(vx, vy, lwd = 5, col = navy); points(vx, vy, pch = 21, bg = gold, cex = 2)


# Where Do the Bins Start? ----------------------------------------------------

P(mfrow = c(1, 4), mar = c(4.8, 1, 2.6, 0.5))
for (s in 0:3) hist(waiting, breaks = seq(34 + s * 7.27 / 4, by = 7.27, length = 12), freq = FALSE, col = if (s %% 2) sky else gold, border = "white", ylim = c(0, .036), ylab = "", yaxt = "n", xlab = "waiting", main = paste("shift", s, "/ 4"))


# Example 12.6: ASH for Old Faithful ------------------------------------------

m <- 20; h <- 7.27037
a <- min(waiting) - .5; b <- max(waiting) + .5
delta <- h / m                   # fine grid
br <- seq(a - delta*m, b + 2*delta*m, delta)
nk <- hist(waiting, br, plot = FALSE)$counts
K <- abs((1 - m):(m - 1))
fhat <- function(x) {
  i <- max(which(x > br))        # cell of x
  k <- (i - m + 1):(i + m - 1)   # neighbors
  sum((1 - K / m) * nk[k]) / (n * h)
}

P(mar = c(5, 5, 1, 1))
z <- seq(a, b + h, .1); f.ash <- sapply(z, fhat)
hist(waiting, breaks = seq(a, b + h, h), freq = FALSE, col = "grey90", border = "white", main = "", ylim = c(0, max(f.ash)))
lines(z, f.ash, lwd = 5, col = navy)


# One Bump per Observation, Step by Step --------------------------------------

y <- c(-0.77, -0.60, -0.25, 0.14, 0.45, 0.64, 0.65, 1.19, 1.71, 1.74)     # the 10 points of Figure 12.6
ord <- c(4, 9, 1, 6, 2, 10, 3, 7, 8, 5); set.seed(4750); more <- rnorm(990)
g <- seq(-4, 4, length = 401); h <- 0.4
frame <- function(x, h, main, bumps = TRUE, new = NULL, truth = FALSE, total = length(x), ymax = .5) {
  P(mar = c(4.5, 1, 3.5, 1))
  plot(NULL, xlim = c(-3.5, 4), ylim = c(0, ymax), xlab = "x", ylab = "", yaxt = "n", main = main)
  if (truth) lines(g, dnorm(g), lwd = 4, lty = 2, col = orange)
  if (length(x)) {
    B <- sapply(x, function(a) dnorm((g - a) / h) / (total * h))
    if (bumps) matlines(g, B, lty = 1, lwd = if (length(x) > 60) 0.6 else 2.5, col = if (length(x) > 60) "#A7D5E888" else sky)
    lines(g, rowSums(B), lwd = 6, col = navy)
    if (!is.null(new)) { polygon(g, B[, new], col = "#FFCC0099", border = gold); segments(x[new], 0, x[new], dnorm(0) / (total * h), lty = 3, lwd = 2) }
    if (length(x) <= 60) points(x, rep(0, length(x)), pch = 21, bg = gold, cex = 2, lwd = 2, xpd = NA)
  }
}
frame(numeric(0), h, "Ten observations, bandwidth h = 0.4"); points(y, rep(0, 10), pch = 21, bg = gold, cex = 2.4, lwd = 2, xpd = NA)
for (k in 1:10) { frame(y[ord[1:k]], h, sprintf("Observation %d: add a bump with area 1/10. Area under the sum: %d/10", k, k), new = k, total = 10)
  points(y, rep(0, 10), pch = 21, bg = ifelse(1:10 %in% ord[1:k], gold, "white"), cex = 2.4, lwd = 2, xpd = NA) }
frame(y, h, "All 10 bumps are placed: their sum is the estimate. Where bumps overlap, it is high")
for (N in c(50, 200, 1000)) { x <- c(y, more)[1:N]; frame(x, 1.06 * N^(-1/5), sprintf("%d observations, h = %.2f: many low bumps. The sum approaches f (dashed)", N, 1.06 * N^(-1/5)), truth = TRUE) }


# Checking the Activity -------------------------------------------------------

x <- c(2, 3, 5, 6, 10)
K <- function(t) pmax(0, 1 - abs(t))                          # triangular kernel
fhat <- function(at, h) sapply(at, function(a) mean(K((a - x) / h)) / h)
rbind(x = c(4, 6, 8), h2 = fhat(c(4, 6, 8), h = 2), h4 = fhat(c(4, 6, 8), h = 4))

P(mfrow = c(1, 2), mar = c(4.8, 5, 2.6, 1))
for (h in c(2, 4)) {
  plot(NULL, xlim = c(-2, 14), ylim = c(0, .16), xlab = "minutes late", ylab = "", main = sprintf("h = %d", h), las = 1)
  abline(h = seq(0, .175, .025), v = -2:14, col = "grey92")
  for (a in x) polygon(c(a - h, a, a + h), c(0, 1 / (5 * h), 0), col = "#FFCC0055", border = gold, lwd = 2)
  lines(-2:14, fhat(-2:14, h), lwd = 5, col = navy); points(c(4, 6, 8), fhat(c(4, 6, 8), h), pch = 21, bg = orange, cex = 2.2, lwd = 2)
}


# The Kernel Matters Little ---------------------------------------------------

P(mar = c(5, 1, 3, 1))
k <- c("gaussian", "epanechnikov", "rectangular", "triangular", "biweight"); kc <- c(navy, orange, "grey50", pink, "#2a9d8f")
plot(NULL, xlim = c(35, 115), ylim = c(0, .036), xlab = "waiting", ylab = "", yaxt = "n", main = "Old Faithful: five kernels, the same bw")
for (j in 1:5) lines(density(waiting, bw = 4, kernel = k[j]), col = kc[j], lwd = 4)
legend("topleft", k, col = kc, lwd = 4, bty = "n", cex = 1.4)


# Bandwidth: From Too Small to Too Large --------------------------------------

f <- function(x) .35 * dnorm(x, 54, 6) + .65 * dnorm(x, 80, 8)
g <- seq(25, 115, length = 181); dx <- g[2] - g[1]; M <- 100; N <- 100
set.seed(4750); S <- replicate(M, { z <- runif(N) < .35; ifelse(z, rnorm(N, 54, 6), rnorm(N, 80, 8)) })
hh <- c(.5, .75, 1, 1.5, 2, 3, 4, 5, 6.5, 8, 10, 12.5, 16)
E <- lapply(hh, function(h) apply(S, 2, function(s) density(s, bw = h, from = 25, to = 115, n = 181)$y))
v <- sapply(E, function(e) sum(apply(e, 1, var)) * dx); b2 <- sapply(E, function(e) sum((rowMeans(e) - f(g))^2) * dx)
for (j in seq_along(hh)) {
  P(mfrow = c(1, 2), mar = c(5, 1, 3.5, 1.5))
  word <- if (v[j] > 2 * b2[j]) "the samples disagree (variance)" else if (b2[j] > 2 * v[j]) "all wrong in the same way (bias)" else "a good compromise"
  plot(NULL, xlim = c(30, 110), ylim = c(0, .088), xlab = "waiting time", ylab = "", yaxt = "n", main = sprintf("h = %g: %s", hh[j], word))
  matlines(g, E[[j]][, 1:25], lty = 1, lwd = 1.5, col = "#A7D5E8"); lines(g, rowMeans(E[[j]]), lwd = 6, col = navy); lines(g, f(g), lwd = 5, lty = 2, col = orange)
  legend("topleft", c("25 samples", "average estimate", "true f"), col = c(sky, navy, orange), lwd = c(3, 6, 5), lty = c(1, 1, 2), bty = "n", cex = 1.3)
  par(mar = c(5, 1.5, 3.5, 1)); i <- 1:j
  plot(NULL, xlim = range(hh), ylim = c(0, .0062), log = "x", xlab = "bandwidth h (log scale)", ylab = "", yaxt = "n", main = sprintf("1000 x MISE = %.1f (variance) + %.1f (bias squared)", 1000 * v[j], 1000 * b2[j]))
  lines(hh[i], v[i], type = "b", lwd = 4, pch = 19, col = sky); lines(hh[i], b2[i], type = "b", lwd = 4, pch = 19, col = orange); lines(hh[i], (v + b2)[i], type = "b", lwd = 5, pch = 19, col = navy)
  legend("top", c("variance", "bias squared", "sum = MISE"), col = c(sky, orange, navy), lwd = 5, bty = "n", cex = 1.3)
}


# Example 12.7: Rules of Thumb ------------------------------------------------

h1 <- 1.06 * sd(waiting) * n^(-1/5)
h2 <- .9 * min(c(IQR(waiting) / 1.34, sd(waiting))) * n^(-1/5)
c(h1 = h1, h2 = h2, nrd = bw.nrd(waiting), nrd0 = bw.nrd0(waiting), SJ = bw.SJ(waiting))

P(mfrow = c(1, 4), mar = c(4.8, 1, 2.8, 0.5))
for (bw in list(1, "SJ", "nrd0", 10)) { d <- density(waiting, bw = bw)
  plot(d, lwd = 4, col = navy, ylab = "", yaxt = "n", xlab = "waiting", ylim = c(0, .045), main = sprintf("%sbw = %.2f", if (is.character(bw)) paste0(bw, ": ") else "", d$bw)); rug(waiting, col = orange) }


# Cross-Validation: Let the Data Choose ---------------------------------------

lcv <- function(h, x) {
  n <- length(x)
  D <- dnorm(outer(x, x, "-") / h) / h
  loo <- (rowSums(D) - diag(D)) / (n - 1)
  sum(log(loo))
}
h <- seq(1.5, 8, by = 0.25)
score <- sapply(h, lcv, x = waiting)
c(lcv = h[which.max(score)], ucv = bw.ucv(waiting))

P(mar = c(5, 5, 1, 1))
plot(h, score, type = "b", pch = 19, lwd = 3, col = navy, xlab = "h", ylab = "LCV(h)", yaxt = "n"); axis(2, c(-1190, -1180, -1170), cex.axis = 1.4); abline(v = h[which.max(score)], lwd = 3, lty = 2, col = orange)


# Examples 12.8 - 12.9: Precipitation in 70 Cities ----------------------------

d <- density(precip)                        # default: bw.nrd0
fhat <- approxfun(d$x, d$y)                 # linear interpolation: a function of x
xnew <- seq(0, 70, 10)
round(setNames(fhat(xnew), xnew), 4)

P(mfrow = c(1, 3), mar = c(4.8, 1, 2.8, 0.5))
for (bw in list("nrd0", 1.06 * sd(precip) * 70^(-1/5), bw.ucv(as.numeric(precip)))) { e <- density(precip, bw = bw)
  plot(e, lwd = 4, col = navy, ylab = "", yaxt = "n", xlab = "inches per year", ylim = c(0, .037), main = sprintf("bw = %.2f", e$bw)); rug(precip, col = orange); abline(v = 0, lty = 2, lwd = 2) }


# Examples 12.10 - 12.11: The Boundary Problem --------------------------------

set.seed(4750)
x <- rexp(1000, 1)
d <- density(x)                     # ordinary
xx <- c(x, -x)                      # reflect
g <- density(xx, bw = bw.nrd0(x))
ghat <- approx(g$x, g$y, xout = 0)$y
c(ordinary = approx(d$x, d$y, xout = 0)$y,
  reflected = 2 * ghat, true = dexp(0))

P(mar = c(5, 5, 1, 1))
plot(NULL, xlim = c(-1, 4), ylim = c(0, 1), xlab = "x", ylab = "density"); rect(-2, -1, 0, 2, col = "grey92", border = NA)
u <- seq(0, 4, .01); lines(u, dexp(u), lwd = 4, lty = 2, col = orange); lines(d, lwd = 5, col = sky); lines(g$x[g$x >= 0], 2 * g$y[g$x >= 0], lwd = 5, col = navy)
legend("topright", c("ordinary", "reflected", "true f"), col = c(sky, navy, orange), lwd = 5, lty = c(1, 1, 2), bty = "n", cex = 1.6)


# Examples 12.12 - 12.13: Binning in Two Dimensions ---------------------------

bin2d <- function(x, rule = "Sturges") {
  h1 <- hist(x[, 1], rule, plot = FALSE)
  h2 <- hist(x[, 2], rule, plot = FALSE)
  freq <- table(cut(x[, 1], h1$breaks),
                cut(x[, 2], h2$breaks))
  area <- outer(diff(h1$breaks),
                diff(h2$breaks))
  list(freq = freq, mids1 = h1$mids,
       mids2 = h2$mids,
       fhat = freq / (nrow(x) * area))
}

set.seed(4750); x <- matrix(rnorm(4000), 2000, 2); b <- bin2d(x)
par(mar = c(1, 1, 0, 1))
persp(b$mids1, b$mids2, unclass(b$fhat), shade = .4, col = gold, theta = 45, phi = 30, ltheta = 60, xlab = "X", ylab = "Y", zlab = "density", cex.lab = 1.4)


# Examples 12.14 - 12.15: Smooth Surfaces -------------------------------------

set.seed(4750)
Sig <- matrix(c(1, .9, .9, 1), 2); Z <- mvrnorm(2000, c(0, 0), Sig)
mu <- matrix(c(0, 1, 4, 0, 3, -1), 3, 2); i <- sample(1:3, 2000, replace = TRUE, prob = c(.2, .3, .5))
X <- mu[i, ] + matrix(rnorm(4000), 2000)
x <- X[, 1]; y <- X[, 2]
est <- ash::ash2(ash::bin2(Z, nbin = c(30, 30)), m = c(5, 5), kopt = c(1, 0))$z   # bivariate ASH

fhat <- kde2d(x, y, n = 60)                              # normal reference bandwidths
fhat.cv <- kde2d(x, y, h = c(ucv(x), ucv(y)), n = 60)    # bandwidths by cross-validation

P(mfrow = c(1, 3), mar = c(3, 3, 2.8, 1))
r <- apply(Z, 2, range); s <- function(k) seq(r[1, k], r[2, k], length = 30)
contour(s(1), s(2), est, main = "ASH, normal, rho = 0.9", col = navy, lwd = 2, drawlabels = FALSE)
contour(fhat, main = "Mixture: normal reference", col = navy, lwd = 2, drawlabels = FALSE); points(mu, pch = 17, col = orange, cex = 2.5)
contour(fhat.cv, main = "Mixture: cross-validation", col = navy, lwd = 2, drawlabels = FALSE); points(mu, pch = 17, col = orange, cex = 2.5)


# The Curse of Dimensionality -------------------------------------------------

d <- c(1, 2, 3, 5, 10)
data.frame(d = d,
           rate = sprintf("n^(-%.2f)", 4 / (4 + d)),    # of the best AMISE
           n.needed = round(100^((4 + d) / 5)),         # to match n = 100, d = 1
           side = round(0.10^(1 / d), 2))               # cube with 10% of the data


# Into the Package: CompStat 0.0.21 -------------------------------------------

# (not run on the slide)
# # remotes::install_github("mmadoliat/CompStat@main")
# library(CompStat)
# kde(c(2, 3, 5, 6, 10), at = c(4, 6, 8), h = 2, kernel = "triangular")     # the activity
# best <- bw_lcv(MASS::geyser$waiting, h = seq(1.5, 8, by = 0.25))
# best$h

