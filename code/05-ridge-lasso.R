# MATH 4750 / MSSC 5750 Computational Statistics: Ridge Regression and the Lasso
# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/05-ridge-lasso.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 5: Ridge Regression and the Lasso -----------------------------------

navy <- "#003366"; gold <- "#FFCC00"; sky <- "#A7D5E8"; orange <- "#e36414"; pink <- "#F26BAA"


# Ten Predictors, Not One Significant -----------------------------------------

fit <- summary(lm(mpg ~ ., data = mtcars))
round(t(fit$coefficients[-1, c("Estimate", "Pr(>|t|)")]), 2)
c(R2 = fit$r.squared, fit$fstatistic)


# Why Could a Biased Estimate Be Better? --------------------------------------

par(mar = c(5, 5, 3, 1)); cc <- seq(0, 1, .01); th <- 1; s2 <- 1
plot(cc, cc^2 * s2 + (1 - cc)^2 * th^2, type = "l", lwd = 7, col = navy, ylim = c(0, 1.05), xlab = "c", ylab = "", main = expression(paste("Example: ", theta == 1, ", ", sigma == 1)), cex.lab = 1.7, cex.axis = 1.4, cex.main = 1.7)
lines(cc, cc^2 * s2, lwd = 5, col = orange); lines(cc, (1 - cc)^2 * th^2, lwd = 5, col = gold); points(.5, .5, pch = 19, cex = 3, col = navy)
legend(.28, 1.06, c("MSE", expression(bias^2), "variance"), col = c(navy, gold, orange), lwd = 6, cex = 1.6, bty = "n")


# Ridge Regression From Scratch -----------------------------------------------

X <- as.matrix(mtcars[, -1]); y <- mtcars$mpg; n <- nrow(X)
sd.n <- function(x) sqrt(mean((x - mean(x))^2))        # divisor n, as in our formulas
Xs <- scale(X, scale = apply(X, 2, sd.n))              # mean 0, standard deviation 1
yc <- y - mean(y)
ridge <- function(X, y, lambda)
  drop(solve(crossprod(X) + lambda * diag(ncol(X)), crossprod(X, y)))
B <- sapply(c(0, 10, 100, 1000), function(l) ridge(Xs, yc, l))
dimnames(B) <- list(colnames(X), paste0("lambda=", c(0, 10, 100, 1000)))
round(t(B), 2)


# Ridge Coefficient Paths -----------------------------------------------------

lams <- 10^seq(-2, 4, length = 100); BR <- sapply(lams, function(l) ridge(Xs, yc, l))
hl <- c(cyl = orange, disp = "#7A3E9D", hp = "#2E8B57", wt = navy); cols <- ifelse(colnames(X) %in% names(hl), hl[colnames(X)], "grey75"); lw <- ifelse(colnames(X) %in% names(hl), 6, 3)
par(mfrow = c(1, 2), mar = c(5.5, 5.5, 1, 1))
matplot(lams, t(BR), type = "l", lty = 1, lwd = lw, col = cols, log = "x", xlab = expression(lambda), ylab = "standardized coefficients", cex.lab = 1.7, cex.axis = 1.4); abline(h = 0)
legend("bottomright", names(hl), col = hl, lwd = 6, bty = "n", cex = 1.6)
ratio <- sqrt(colSums(BR^2)) / sqrt(sum(ridge(Xs, yc, 0)^2))
matplot(ratio, t(BR), type = "l", lty = 1, lwd = lw, col = cols, xlab = "size relative to least squares", ylab = "", cex.lab = 1.7, cex.axis = 1.4, xlim = c(0, 1)); abline(h = 0)


# Scaling of the Predictors ---------------------------------------------------

Xc <- scale(X, scale = FALSE)                       # centered only, original units
X.lb <- Xc;  X.lb[, "wt"] <- 1000 * Xc[, "wt"]      # weight in lb
c(least.squares   = unname(coef(lm(mpg ~ ., mtcars))["wt"]),
  ridge.in.1000lb = ridge(Xc, yc, 10)[["wt"]],
  ridge.in.lb     = 1000 * ridge(X.lb, yc, 10)[["wt"]])      # all per 1000 lb


# Bias and Variance for the Cars ----------------------------------------------

set.seed(4750); beta <- ridge(Xs, yc, 12); mu <- drop(Xs %*% beta); lam <- 10^seq(-1, 3.5, length = 40)
H <- lapply(lam, function(l) Xs %*% solve(crossprod(Xs) + l * diag(10), t(Xs)))
Y <- mu + matrix(rnorm(n * 1000, sd = 2.65), n)
r <- sapply(H, function(h) { f <- h %*% Y; c(mean((rowMeans(f) - mu)^2), mean(apply(f, 1, var))) })
par(mar = c(5, 5, .5, 1)); matplot(lam, cbind(r[1, ], r[2, ], colSums(r)), type = "l", lty = 1, lwd = c(5, 5, 7), col = c(gold, orange, navy), log = "x", ylim = c(0, 4), xlab = expression(lambda), ylab = "average over the 32 cars", cex.lab = 1.6, cex.axis = 1.4)
b <- which.min(colSums(r)); points(lam[b], colSums(r)[b], pch = 19, cex = 3, col = navy)
legend("topleft", c("MSE of the fit", expression(bias^2), "variance"), col = c(navy, gold, orange), lwd = 6, bty = "n", cex = 1.6)


# Why Exactly Zero? The Budget Region Grows -----------------------------------

A <- matrix(c(1, -.6, -.6, 1), 2); bh <- c(0.8, 2.4); q <- function(b) drop(t(b - bh) %*% A %*% (b - bh))
soft <- function(z, g) sign(z) * pmax(abs(z) - g, 0)
las <- function(l) { b <- c(0, 0); g <- drop(A %*% bh); for (i in 1:300) for (j in 1:2) b[j] <- soft(g[j] - A[j, 3 - j] * b[3 - j], l / 2); b }
rid <- function(l) drop(solve(A + l * diag(2), A %*% bh))
at <- function(f, norm, t) if (t >= 1) bh else f(uniroot(function(l) norm(f(l)) - t * norm(bh), c(0, 500), tol = 1e-9)$root)
L1 <- function(b) sum(abs(b)); L2 <- function(b) sqrt(sum(b^2)); gx <- seq(-2.2, 3.6, length = 150); Q <- outer(gx, gx, Vectorize(function(a, b) q(c(a, b))))
trace <- list(NULL, NULL); par(mfrow = c(1, 2))
for (t in c(seq(.1, 1, by = .1))) {
  for (m in 1:2) {
    b <- if (m == 1) at(las, L1, t) else at(rid, L2, t); trace[[m]] <- rbind(trace[[m]], b); par(mar = c(4.5, 4.5, 3.5, .5))
    plot(NULL, xlim = c(-2.6, 3), ylim = c(-1.4, 3.2), asp = 1, xlab = expression(beta[1]), ylab = expression(beta[2]), cex.lab = 1.5, cex.axis = 1.3, cex.main = 1.5,
         main = sprintf("%s: solution (%.2f, %.2f)%s", c("Lasso", "Ridge")[m], b[1] + 0, b[2], if (m == 1 && abs(b[1]) < 1e-6) ", a corner!" else if (t == 1) " = least squares" else ""))
    if (m == 1) { s <- L1(b); polygon(c(s, 0, -s, 0), c(0, s, 0, -s), col = sky, border = navy) } else { a <- seq(0, 2 * pi, length = 200); polygon(L2(b) * cos(a), L2(b) * sin(a), col = sky, border = navy) }
    abline(h = 0, v = 0, col = "grey40"); contour(gx, gx, Q, levels = unique(c(.15, .6, 1.5, if (t < 1) q(b))), add = TRUE, drawlabels = FALSE, col = orange, lwd = 2)
    if (t < 1) contour(gx, gx, Q, levels = q(b), add = TRUE, drawlabels = FALSE, col = orange, lwd = 5)
    lines(trace[[m]], lwd = 4, col = navy, lty = 3); points(t(bh), pch = 4, cex = 2, lwd = 4); points(t(b), pch = 19, cex = 2.8, col = navy)
  }
}


# One Coefficient: Soft-Thresholding ------------------------------------------

soft_threshold <- function(z, g)
  sign(z) * pmax(abs(z) - g, 0)
soft_threshold(c(-5, -1, 0.5, 3), 2)

par(mar = c(5, 5, 1, 1)); z <- seq(-4, 4, .01)
plot(z, z, type = "l", lty = 2, lwd = 4, col = "grey50", xlab = "z (least squares)", ylab = "estimate", cex.lab = 1.7, cex.axis = 1.4); abline(h = 0, v = 0, col = "grey80")
lines(z, z / 2, lwd = 6, col = gold); lines(z, soft_threshold(z, 1), lwd = 6, col = navy)
legend("topleft", c("least squares", expression(paste("ridge, ", lambda == 1)), expression(paste("lasso, ", lambda == 2))), col = c("grey50", gold, navy), lty = c(2, 1, 1), lwd = 6, bty = "n", cex = 1.6)


# Checking the Activity -------------------------------------------------------

z <- c(b1 = 24, b2 = -15, b3 = 9, b4 = -4)
lambda <- c(L0 = 0, L10 = 10, L20 = 20, L40 = 40)
lasso.tab <- sapply(lambda, function(l) soft_threshold(z, l / 2) / 10)
ridge.tab <- sapply(lambda, function(l) z / (10 + l))
cbind(lasso.tab, NA, round(ridge.tab, 2))

par(mfrow = c(1, 2), mar = c(4.5, 5, 2.2, 1)); l <- seq(0, 60, .1); co <- c(navy, orange, "#2E8B57", "#7A3E9D")
for (m in 1:2) { matplot(l, t(sapply(l, function(l) if (m == 1) soft_threshold(z, l / 2) / 10 else z / (10 + l))), type = "l", lty = 1, lwd = 5, col = co, xlab = expression(lambda), ylab = "", main = c("Lasso: straight lines that end", "Ridge: curves that never end")[m], cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.6); abline(h = 0)
  if (m == 1) points(2 * abs(z), rep(0, 4), pch = 19, cex = 2.2, col = co, xpd = NA) }


# The Lasso by Coordinate Descent ---------------------------------------------

lasso_cd <- function(X, y, lambda, tol = 1e-6) {
  beta <- rep(0, ncol(X));  xx <- colSums(X^2);  r <- y
  repeat {
    old <- beta
    for (j in seq_along(beta)) {
      z <- sum(X[, j] * r) + xx[j] * beta[j]             # predictor j taken out
      beta[j] <- soft_threshold(z, lambda / 2) / xx[j]
      r <- r - X[, j] * (beta[j] - old[j])               # new residuals
    }
    if (max(abs(beta - old)) < tol) return(beta)
  }
}


# Coordinate Descent in the Plane ---------------------------------------------

g0 <- drop(A %*% bh); obj <- function(b, l) q(b) + l * sum(abs(b)); gx <- seq(-.5, 3, length = 180); par(mfrow = c(1, 2))
run <- function(l, start, m) { b <- start; P <- rbind(b); for (s in 1:m) { j <- (s - 1) %% 2 + 1; b[j] <- soft(g0[j] - A[j, 3 - j] * b[3 - j], l / 2); P <- rbind(P, b) }; P }
lv <- c(.2, 1.6); PP <- lapply(lv, run, start = c(2.6, 0), m = 10); ZZ <- lapply(lv, function(l) outer(gx, gx, Vectorize(function(a, b) obj(c(a, b), l))))
for (s in 0:10) for (m in 1:2) {
  P <- PP[[m]][1:(s + 1), , drop = FALSE]; b <- P[s + 1, ]; j <- (s - 1) %% 2 + 1; par(mar = c(4.5, 4.5, 3.5, .5))
  contour(gx, gx, ZZ[[m]], nlevels = 22, drawlabels = FALSE, col = "grey70", xlab = expression(beta[1]), ylab = expression(beta[2]), cex.lab = 1.5, cex.axis = 1.3, cex.main = 1.5,
          main = if (s == 0) sprintf("lambda = %.1f: start at (2.6, 0)", lv[m]) else if (s > 2 && max(abs(b - P[s - 1, ])) < 1e-6) sprintf("lambda = %.1f, step %d: at the minimum", lv[m], s) else
                 sprintf("lambda = %.1f, step %d: beta%d = %.2f%s", lv[m], s, j, b[j] + 0, if (b[j] == 0) " (zero)" else ""))
  abline(h = 0, v = 0, lwd = 2); lines(P, lwd = 5, col = orange); points(P, pch = 19, cex = 1.3, col = orange); points(t(b), pch = 19, cex = 2.8, col = navy)
}


# Lasso Coefficient Paths for the Cars ----------------------------------------

lamL <- 10^seq(-0.5, 2.6, length = 60); BL <- sapply(lamL, function(l) lasso_cd(Xs, yc, l)); rownames(BL) <- colnames(X)
par(mfrow = c(1, 2), mar = c(5.5, 5.5, 3, 1)); at <- c(1, 5, 20, 50, 100, 200)
matplot(lamL, t(BL), type = "l", lty = 1, lwd = lw, col = cols, log = "x", xlab = expression(lambda), ylab = "standardized coefficients", cex.lab = 1.7, cex.axis = 1.4); abline(h = 0)
axis(3, at = at, labels = sapply(at, function(a) sum(BL[, which.min(abs(lamL - a))] != 0)), cex.axis = 1.4); mtext("number of nonzero coefficients", 3, line = 2, cex = 1.4)
r1 <- colSums(abs(BL)) / sum(abs(ridge(Xs, yc, 0)))
matplot(r1, t(BL), type = "l", lty = 1, lwd = lw, col = cols, xlab = "sum of |beta|, relative to least squares", ylab = "", cex.lab = 1.7, cex.axis = 1.4, xlim = c(0, 1)); abline(h = 0)
legend("topleft", names(hl), col = hl, lwd = 6, bty = "n", cex = 1.4, ncol = 2)

for (l in c(150, 100, 20)) cat(l, ":", colnames(X)[lasso_cd(Xs, yc, l) != 0], "\n")


# The Same Lasso With glmnet --------------------------------------------------

library(glmnet)                                 # not part of base R: install it once
lambda <- 50
g <- glmnet(X, y, alpha = 1, lambda = lambda / (2 * n))      # standardizes X itself
ours <- lasso_cd(Xs, yc, lambda) / apply(X, 2, sd.n)         # back to original units
round(rbind(ours = ours, glmnet = as.vector(coef(g))[-1]), 3)


# Choosing \lambda by Cross-Validation ----------------------------------------

cv_error <- function(X, y, lambdas, fit, K = 8) {
  fold <- sample(rep(1:K, length.out = nrow(X)))
  E <- sapply(1:K, function(k) {
    tr <- fold != k;  m <- colMeans(X[tr, ]);  s <- apply(X[tr, ], 2, sd.n)
    Z <- scale(X[tr, ], m, s);  Z.new <- scale(X[!tr, ], m, s)
    y.tr <- y[tr] - mean(y[tr]);  y.new <- y[!tr] - mean(y[tr])
    sapply(lambdas, function(l) mean((y.new - Z.new %*% fit(Z, y.tr, l))^2))
  })                                                       # one column per fold
  cbind(cv = rowMeans(E), se = apply(E, 1, sd) / sqrt(K))
}


# Cross-Validation for the Cars -----------------------------------------------

lr <- c(0, 10^seq(-1, 3.5, length = 37))                 # ridge, starts with 0
ll <- 10^seq(-0.5, 2.6, length = 32)                     # lasso
set.seed(4750); cv.r <- cv_error(X, y, lr, ridge)
set.seed(4750); cv.l <- cv_error(X, y, ll, lasso_cd)

pick <- function(l, e) { i <- which.min(e[, 1]); c(best = l[i], cv = unname(e[i, 1]), one.se = max(l[e[, 1] <= sum(e[i, ])])) }
pr <- pick(lr, cv.r); pl <- pick(ll, cv.l); par(mfrow = c(1, 2), mar = c(5, 5, 2.5, 1))
for (m in 1:2) { l <- if (m == 1) lr[-1] else ll; e <- if (m == 1) cv.r[-1, ] else cv.l; p <- if (m == 1) pr else pl
  plot(l, e[, 1], log = "x", ylim = c(0, 24), type = "n", xlab = expression(lambda), ylab = "CV error", main = c("Ridge", "Lasso")[m], cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.7)
  segments(l, e[, 1] - e[, 2], l, e[, 1] + e[, 2], col = sky, lwd = 5); points(l, e[, 1], pch = 19, cex = 1.5, col = navy)
  abline(h = cv.r[1, 1], lty = 2, lwd = 3, col = "grey50"); abline(v = p[c(1, 3)], lwd = 4, lty = c(1, 3), col = orange); legend("topleft", "least squares", lty = 2, lwd = 3, col = "grey50", bty = "n", cex = 1.5) }


# The Chosen Models -----------------------------------------------------------

tab <- rbind(least.squares = ridge(Xs, yc, 0),
             ridge         = ridge(Xs, yc, pr[["best"]]),
             lasso         = lasso_cd(Xs, yc, pl[["best"]]),
             lasso.1se     = lasso_cd(Xs, yc, pl[["one.se"]]))
round(tab, 2)


# What the Lasso Does Not Promise ---------------------------------------------

S <- sapply(1:n, function(i) {
  Z <- scale(X[-i, ], scale = apply(X[-i, ], 2, sd.n))
  lasso_cd(Z, y[-i] - mean(y[-i]), pl[["best"]]) != 0
})
setNames(rowSums(S), colnames(X))          # out of 32


# Into the Package: CompStat 0.0.5 --------------------------------------------

# (not run on the slide)
# # remotes::install_github("mmadoliat/CompStat@main")
# library(CompStat)
# X <- as.matrix(mtcars[, -1])
# set.seed(4750)
# cv <- cv_lambda(X, mtcars$mpg, lambdas = 10^seq(-0.5, 2.5, length = 30),
#                 method = "lasso", K = 8)
# lasso_cd(X, mtcars$mpg, lambda = cv$best)

