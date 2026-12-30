# MATH 4750 / MSSC 5750 Computational Statistics: K-Means Clustering
# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/08-kmeans.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 8: K-Means Clustering -----------------------------------------------

library(png)                        # reads the picture
navy <- "#003366"; gold <- "#FFCC00"; sky <- "#A7D5E8"; orange <- "#e36414"; pink <- "#F26BAA"; purple <- "#7A3E9D"; green <- "#2E8B57"
pal <- c(navy, orange, green, pink)
seal <- readPNG("mu-bg.png")[seq(44, 330, 2), seq(808, 1114, 2), 1:3]      # every 2nd pixel of the seal
show_image <- function(P, main = "") { plot(NULL, xlim = c(0, dim(seal)[2]), ylim = c(0, dim(seal)[1]), axes = FALSE, asp = 1, xlab = "", ylab = "", main = main, cex.main = 2.2)
  rasterImage(array(P, dim(seal)), 0, 0, dim(seal)[2], dim(seal)[1], interpolate = FALSE) }
P <- matrix(seal, ncol = 3, dimnames = list(NULL, c("red", "green", "blue")))
recolor <- function(k) { set.seed(4750); f <- kmeans(P, k, nstart = 5, iter.max = 50); f$centers[f$cluster, ] }


# How Few Colors Do You Need? -------------------------------------------------

par(mfrow = c(1, 2), mar = c(0, 0, 3, 0)); show_image(P, sprintf("The original: %s colors", format(nrow(unique(round(255 * P))), big.mark = ","))); show_image(recolor(2), "The best 2 colors")


# Don't Confuse Clustering and Classification! --------------------------------

set.seed(4750); B3 <- rbind(c(0, 2.6), c(3, 2.8), c(1.8, 0))[rep(1:3, each = 18), ] + matrix(rnorm(108, sd = .45), 54)
par(mfrow = c(1, 2), mar = c(1, 1, 3, 1)); f <- kmeans(B3, 3, nstart = 10)
plot(B3, pch = 22, bg = "grey75", cex = 2.4, axes = FALSE, frame = TRUE, main = "What we observe", cex.main = 1.8)
plot(B3, pch = 22, bg = c(gold, orange, navy)[f$cluster], cex = 2.4, axes = FALSE, frame = TRUE, main = "What clustering finds", cex.main = 1.8)


# Five Points, Two Clusterings ------------------------------------------------

X5 <- rbind(c(0.7, 0), c(1, 0.4), c(0, 0.7),
            c(0.3, 0.6), c(0.4, 1))
D <- as.matrix(dist(X5))^2
round(D, 2)
scatter <- function(D, cl)
  sum(sapply(unique(cl), function(k)
    sum(D[cl == k, cl == k]) / sum(cl == k))) / 2
c(orange = scatter(D, c(1, 1, 2, 1, 2)),
  blue   = scatter(D, c(1, 1, 2, 2, 2)))

par(mar = c(4.5, 4.5, .5, .5)); plot(X5, xlim = c(-.15, 1.15), ylim = c(-.15, 1.15), xlab = "Dimension 1", ylab = "Dimension 2", type = "n", asp = 1, cex.lab = 1.5, cex.axis = 1.3)
blob <- function(i, col, r) { a <- seq(0, 2 * pi, length = 60); Q <- do.call(rbind, lapply(i, function(j) cbind(X5[j, 1] + r * cos(a), X5[j, 2] + r * sin(a)))); h <- chull(Q); polygon(Q[h, ], border = col, lwd = 5) }
blob(c(1, 2, 4), orange, .07); blob(c(3, 5), orange, .07); blob(1:2, navy, .11); blob(3:5, navy, .11)
points(X5, pch = 19, cex = 2); text(X5, labels = 1:5, pos = c(4, 4, 2, 1, 3), offset = 1.1, cex = 1.8, font = 2)


# Why Not Try All Clusterings? ------------------------------------------------

A <- function(n, K) sum((-1)^(K - 1:K) * choose(K, 1:K) * (1:K)^n) / factorial(K)
ways <- c("A(5,2)" = A(5, 2), "A(10,4)" = A(10, 4), "A(25,4)" = A(25, 4))
noquote(formatC(ways, format = "f", digits = 0, big.mark = ","))

all.cl <- as.matrix(expand.grid(1, 1:2, 1:2, 1:2, 1:2))[-1, ]     # point 1 is in group 1
W.all <- apply(all.cl, 1, function(cl) scatter(D, cl))
cat("best:", all.cl[which.min(W.all), ], "  W =", round(sort(W.all), 2)[1:5], "...")


# Rewriting the Within-Cluster Scatter ----------------------------------------

wcss <- function(X, cluster)
  sum(sapply(unique(cluster), function(k)
    sum(scale(X[cluster == k, , drop = FALSE], scale = FALSE)^2)))   # minus mean
c(pairs = scatter(D, c(1, 1, 2, 2, 2)), centers = wcss(X5, c(1, 1, 2, 2, 2)))


# K-Means at Work: n=300, K=3 -------------------------------------------------

set.seed(0)
X300 <- rbind(matrix(rnorm(200, sd = 0.2), ncol = 2), scale(matrix(rnorm(200, sd = 0.3), ncol = 2), center = -c(1, 1), scale = FALSE),
              scale(matrix(rnorm(200, sd = 0.2), ncol = 2), center = -c(0, 1), scale = FALSE))
C <- rbind(c(0.5, 1), c(1, 0), c(0, 0.5)); crit <- function(cl, C) sum((X300 - C[cl, ])^2); W <- NULL; cl <- NULL; par(mfrow = c(1, 2))
draw <- function(main, old = NULL) {
  par(mar = c(3, 3, 3.5, 1)); plot(X300, pch = 21, bg = if (is.null(cl)) "grey85" else adjustcolor(pal[cl], .45), col = "grey40", cex = 1.3, xlab = "", ylab = "", cex.axis = 1.3, main = main, cex.main = 1.5)
  if (!is.null(old)) segments(old[, 1], old[, 2], C[, 1], C[, 2], lwd = 4)
  points(C, pch = 23, bg = pal[1:3], col = "white", cex = 3.6, lwd = 3)
  par(mar = c(5, 5, 3.5, 1)); plot(NULL, xlim = c(1, 16), ylim = c(0, 100), xlab = "step (1: label, 2: move, 1, 2, ...)", ylab = "criterion", cex.lab = 1.5, cex.axis = 1.3, cex.main = 1.5, main = if (length(W)) sprintf("Criterion = %.1f", W[length(W)]) else "No clustering yet")
  if (length(W)) { lines(W, lwd = 4, col = "grey70"); points(W, pch = 19, cex = 1.9, col = ifelse(seq_along(W) %% 2 == 1, gold, navy)) }
}
draw("Three starting centers")
for (r in 1:9) {
  new <- max.col(-sapply(1:3, function(k) colSums((t(X300) - C[k, ])^2)), ties.method = "first")
  if (!is.null(cl) && all(new == cl)) { draw(sprintf("Round %d: no label changes. Stop.", r)); break }
  moved <- if (is.null(cl)) 300 else sum(new != cl); cl <- new; W <- c(W, crit(cl, C)); draw(sprintf("Round %d, label: %s", r, if (r == 1) "closest center" else paste(moved, "points change")))
  old <- C; C <- t(sapply(1:3, function(k) colMeans(X300[cl == k, ]))); W <- c(W, crit(cl, C)); draw(sprintf("Round %d, move: centers to the averages", r), old)
}


# K-Means From Scratch --------------------------------------------------------

kmeans_lloyd <- function(X, centers, max_iter = 100) {
  K <- nrow(centers);  cluster <- rep(0, nrow(X));  W <- NULL
  for (it in 1:max_iter) {
    D <- sapply(1:K, function(k) colSums((t(X) - centers[k, ])^2))     # n x K squared distances
    new <- max.col(-D, ties.method = "first")                          # 1. label
    if (all(new == cluster)) break
    cluster <- new
    for (k in 1:K)
      centers[k, ] <- colMeans(X[cluster == k, , drop = FALSE])        # 2. move
    W <- c(W, wcss(X, cluster))
  }
  list(cluster = cluster, centers = centers, wcss = W, rounds = it)
}

start <- rbind(c(0.5, 1), c(1, 0), c(0, 0.5))
ours <- kmeans_lloyd(X300, start)
builtin <- kmeans(X300, centers = start, algorithm = "Lloyd")
c(rounds = ours$rounds, ours = tail(ours$wcss, 1), builtin = builtin$tot.withinss,
  different.labels = sum(ours$cluster != builtin$cluster))


# Group Activity: K-Means on Paper --------------------------------------------

six <- rbind(A = c(5, 6), B = c(6, 6), C = c(7, 6), D = c(3, 2), E = c(7, 2), F = c(8, 2))
par(mar = c(4.5, 4.5, .5, .5)); plot(NULL, xlim = c(2, 9), ylim = c(1, 7), asp = 1, xlab = expression(x[1]), ylab = expression(x[2]), cex.lab = 1.6, cex.axis = 1.4, xaxp = c(0, 10, 10), yaxp = c(0, 10, 10))
abline(h = 0:10, v = 0:12, col = "grey85"); points(six, pch = 21, bg = gold, col = navy, cex = 5, lwd = 3); text(six, labels = rownames(six), font = 2, cex = 1.6)


# Checking the Activity -------------------------------------------------------

six <- cbind(x1 = c(5, 6, 7, 3, 7, 8),
             x2 = c(6, 6, 6, 2, 2, 2))
I  <- kmeans_lloyd(six, six[c(2, 4), ])
II <- kmeans_lloyd(six, six[c(1, 2), ])
rbind(I = I$cluster, II = II$cluster)
I$wcss
II$wcss

cl <- as.matrix(expand.grid(1, 1:2, 1:2,
                     1:2, 1:2, 1:2))[-1, ]
W <- apply(cl, 1, function(k) wcss(six, k))
sort(round(W, 1))[1:5]
W.end <- combn(6, 2, function(i)
  min(kmeans_lloyd(six, six[i, ])$wcss))
table(round(W.end, 2))


# A Good Start and a Bad Start ------------------------------------------------

set.seed(4750); cen <- rbind(c(0, 0), c(1, 0), c(0.2, 0.62), c(1, 1)); g <- rep(1:4, c(55, 50, 55, 90))
X250 <- cen[g, ] + matrix(rnorm(500, sd = c(.17, .19, .21, .2)[g]), 250)
S <- list(good = rbind(c(.4, .1), c(.6, .5), c(.3, .9), c(1.1, .7)), bad = rbind(c(0, -.3), c(1.1, -.1), c(1.4, .2), c(.9, 1)))
lab <- function(C) max.col(-sapply(1:4, function(k) colSums((t(X250) - C[k, ])^2)), ties.method = "first")
runs <- lapply(S, function(C) { L <- list(list(C = C, cl = lab(C))); repeat { p <- L[[length(L)]]; C <- t(sapply(1:4, function(k) colMeans(X250[p$cl == k, ]))); n <- lab(C); L <- c(L, list(list(C = C, cl = n))); if (all(n == p$cl)) break }; L })
m <- max(lengths(runs)); par(mfrow = c(1, 2))
for (t in 1:m) for (s in 1:2) {
  L <- runs[[s]]; done <- t >= length(L); z <- L[[min(t, length(L))]]; par(mar = c(3, 3, 3.5, 1))
  plot(X250, pch = 21, bg = adjustcolor(pal[z$cl], .5), col = "grey40", cex = 1.3, xlab = "", ylab = "", cex.axis = 1.3, cex.main = 1.5,
       main = if (t == 1) paste(c("Good", "Bad")[s], "start: label by the closest center") else sprintf("%s start, round %d: W = %.1f%s", c("Good", "Bad")[s], min(t, length(L)), wcss(X250, z$cl), if (done) " (stopped)" else ""))
  if (t > 1) lines_ <- sapply(1:4, function(k) lines(t(sapply(L[1:min(t, length(L))], function(q) q$C[k, ])), lwd = 3, col = "black"))
  points(z$C, pch = 23, bg = pal, col = "white", cex = 3.6, lwd = 3)
}


# Many Starts, One Winner -----------------------------------------------------

set.seed(4750)
W <- replicate(1000, {
  start <- X250[sample(250, 4), ]
  tail(kmeans_lloyd(X250, start)$wcss, 1)
})
table(round(W, 1))

par(mfrow = c(2, 1), mar = c(3, 3, 3, 1)); ends <- lapply(runs, function(L) L[[length(L)]])
for (s in 1:2) { z <- ends[[s]]; plot(X250, pch = 21, bg = adjustcolor(pal[z$cl], .5), col = "grey40", cex = 1.2, xlab = "", ylab = "", cex.axis = 1.3, cex.main = 1.6, main = sprintf("%s: W = %.1f", c("Best solution", "A local minimum")[s], wcss(X250, z$cl))); points(z$C, pch = 23, bg = pal, col = "white", cex = 3.2, lwd = 3) }


# kmeans() in R, and the Scale of the Variables -------------------------------

kmeans(X250, centers = 4, nstart = 20)$tot.withinss      # 20 starts, keeps the best

explained <- function(cl) sapply(USArrests, function(x)        # R^2 of each variable
  summary(lm(x ~ factor(cl)))$r.squared)
set.seed(4750)
round(rbind(variance = sapply(USArrests, var),
  R2.raw    = explained(kmeans(USArrests, 3, nstart = 20)$cluster),
  R2.scaled = explained(kmeans(scale(USArrests), 3, nstart = 20)$cluster)), 2)


# K-Medoids: Centers That Are Data Points -------------------------------------

library(cluster)      # comes with R
set.seed(4750)
Z <- rbind(matrix(rnorm(30, 0, .5), 15),
           matrix(rnorm(30, 3, .5), 15),
           c(18, 3))      # an outlier
pm <- pam(Z, k = 2)

par(mfrow = c(2, 1), mar = c(3, 3, 3, 1))
km <- kmeans(Z, 2, nstart = 20)
for (m in 1:2) { cl <- if (m == 1) km$cluster else pm$clustering; ce <- if (m == 1) km$centers else pm$medoids
  plot(Z, pch = 21, bg = adjustcolor(pal[cl], .6), cex = 2, xlab = "", ylab = "", cex.axis = 1.3, main = c("K-means", "K-medoids")[m], cex.main = 1.7); points(ce, pch = 4, cex = 3.5, lwd = 7, col = gold); points(ce, pch = 4, cex = 3, lwd = 3) }


# When K-Means Is the Wrong Tool ----------------------------------------------

set.seed(4750); a <- runif(200, 0, 2 * pi); rr <- rep(c(1, 3), each = 100) + rnorm(200, sd = .15); R1 <- cbind(rr * cos(a), rr * sin(a))
R2 <- rbind(cbind(rnorm(100, 0, 3), rnorm(100, 0, .3)), cbind(rnorm(100, 0, 3), rnorm(100, 2.2, .3))); R3 <- rbind(matrix(rnorm(600, 0, 1), 300), cbind(rnorm(25, 3.3, .25), rnorm(25, 0, .25)))
par(mfrow = c(1, 3), mar = c(1, 1, 3.5, 1)); lb <- list(rep(1:2, each = 100), rep(1:2, each = 100), rep(1:2, c(300, 25)))
for (i in 1:3) { M <- list(R1, R2, R3)[[i]]; f <- kmeans(M, 2, nstart = 20); plot(M, asp = 1, pch = c(21, 24)[lb[[i]]], bg = adjustcolor(c(navy, gold)[f$cluster], .7), cex = 1.7, axes = FALSE, frame = TRUE, main = c("Rings", "Long, thin groups", "Large and small group")[i], cex.main = 2.1); points(f$centers, pch = 4, cex = 4, lwd = 6, col = orange) }


# Back to the Colors ----------------------------------------------------------

par(mfrow = c(1, 4), mar = c(0, 0, 3.5, 0)); for (k in c(2, 4, 8)) show_image(recolor(k), paste("K =", k)); show_image(P, "original")

# (not run on the slide)
# seal <- png::readPNG("seal.png")[, , 1:3]      # any picture; package png
# P <- matrix(seal, ncol = 3)                    # one row per pixel: red, green, blue
# fit <- kmeans(P, centers = 8, nstart = 5)      # 8 groups of pixels
# new.image <- fit$centers[fit$cluster, ]        # each pixel gets the color of its center


# Into the Package: CompStat 0.0.8 --------------------------------------------

# (not run on the slide)
# # remotes::install_github("mmadoliat/CompStat@main")
# library(CompStat)
# set.seed(4750)
# fit <- kmeans_lloyd(scale(USArrests), K = 3, n_start = 20)
# fit$wcss
# split(rownames(USArrests), fit$cluster)

