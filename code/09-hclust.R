# MATH 4750 / MSSC 5750 Computational Statistics: Hierarchical Clustering
# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/09-hclust.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 9: Hierarchical Clustering ------------------------------------------

library(cluster)
navy <- "#003366"; gold <- "#FFCC00"; sky <- "#A7D5E8"; orange <- "#e36414"; pink <- "#F26BAA"; green <- "#2E8B57"
pal <- c(navy, orange, green, pink, gold)
wcss <- function(X, cluster) sum(sapply(unique(cluster), function(k) sum(scale(X[cluster == k, , drop = FALSE], scale = FALSE)^2)))   # Lecture 8


# Which Side Is Denver On? ----------------------------------------------------

D.us <- as.matrix(UScitiesD)
D.us[c("Chicago", "Houston", "Seattle"),
     c("Denver", "LosAngeles", "Miami")]

M <- cmdscale(UScitiesD); M[, 1] <- M[, 1] * sign(M["NewYork", 1] - M["LosAngeles", 1]); M[, 2] <- M[, 2] * sign(M["Seattle", 2] - M["Miami", 2])
nm <- c("Atlanta", "Chicago", "Denver", "Houston", "Los Angeles", "Miami", "New York", "San Francisco", "Seattle", "Washington")
par(mar = c(1, 1, 3, 1)); plot(M, asp = 1, pch = 21, bg = c(rep(gold, 2), orange, rep(gold, 7)), cex = 2.8, lwd = 2, axes = FALSE, frame = TRUE, xlim = c(-1750, 1400), ylim = c(-900, 900), main = "A map drawn from the distances alone", cex.main = 1.6)
text(M, labels = nm, pos = c(1, 1, 3, 1, 1, 1, 3, 3, 3, 1), offset = .9, cex = 1.5)


# Seven Points, Six Merges ----------------------------------------------------

P7 <- rbind(c(.89, .95), c(.27, .66), c(.38, .63), c(.57, .06), c(.90, .20), c(.20, .17), c(.89, .69))
hc7 <- hclust(dist(P7), method = "average"); n <- 7; grp <- as.list(1:n); mem <- list(); set.of <- function(i) if (i < 0) -i else mem[[i]]
xpos <- match(1:n, hc7$order); xm <- function(i) if (i < 0) xpos[-i] else mid[i]; hm <- function(i) if (i < 0) 0 else hc7$height[i]; mid <- numeric(6); lab <- function(s) paste0("{", paste(sort(s), collapse = ","), "}")
hull <- function(s, r = .045) { a <- seq(0, 2 * pi, length = 40); Q <- do.call(rbind, lapply(s, function(j) cbind(P7[j, 1] + r * cos(a), P7[j, 2] + r * sin(a)))); h <- chull(Q); polygon(Q[h, ], border = navy, lwd = 3, col = "#A7D5E833") }
frame7 <- function(s, look) {
  par(mar = c(4.5, 4.5, 3.5, .5)); plot(P7, xlim = c(.05, 1), ylim = c(-.02, 1.02), type = "n", xlab = "Dimension 1", ylab = "Dimension 2", cex.lab = 1.5, cex.axis = 1.3, cex.main = 1.5,
    main = if (s == 0) "Seven groups with one point each" else sprintf(if (look) "Closest groups: %s and %s" else "Merged: %s and %s", lab(set.of(hc7$merge[s, 1])), lab(set.of(hc7$merge[s, 2]))))
  if (s > 0) { for (t in seq_len(s - look)) hull(mem[[t]], .045 + .008 * t)
    if (look) for (i in set.of(hc7$merge[s, 1])) for (j in set.of(hc7$merge[s, 2])) segments(P7[i, 1], P7[i, 2], P7[j, 1], P7[j, 2], lwd = 4, col = orange) }
  points(P7, pch = 21, bg = gold, cex = 3.6, lwd = 2); text(P7, labels = 1:7, cex = 1.2, font = 2)
  plot(NULL, xlim = c(.5, 7.5), ylim = c(-.05, .78), xaxt = "n", xlab = "", ylab = "height", cex.lab = 1.5, cex.axis = 1.3, cex.main = 1.5, main = if (s == 0) "The leaves" else sprintf(if (look) { if (s < 4) "Length of the orange line: %.2f" else "Average length of the orange lines: %.2f" } else "Join at height %.2f", hc7$height[s]))
  text(xpos, -.04, 1:7, cex = 1.6, font = 2)
  for (t in seq_len(if (s == 0) 0 else s - look)) { m <- hc7$merge[t, ]; mid[t] <<- mean(c(xm(m[1]), xm(m[2]))); for (i in m) segments(xm(i), hm(i), xm(i), hc7$height[t], lwd = 5, col = if (t == s) orange else navy); segments(xm(m[1]), hc7$height[t], xm(m[2]), hc7$height[t], lwd = 5, col = if (t == s) orange else navy) }
  if (s > 0 && look) abline(h = hc7$height[s], lty = 2, lwd = 3, col = orange)
}
for (s in 1:6) mem[[s]] <- c(set.of(hc7$merge[s, 1]), set.of(hc7$merge[s, 2]))
par(mfrow = c(1, 2)); frame7(0, FALSE); for (s in 1:6) { frame7(s, TRUE); frame7(s, FALSE) }


# How to Read a Dendrogram ----------------------------------------------------

cutree(hc7, h = 0.55)      # cut at a height
cutree(hc7, k = 2)         # 2 clusters

par(mar = c(1, 5, 1, 1), lwd = 4, cex = 1.5); plot(hc7, hang = -1, main = "", xlab = "", sub = "", ylab = "height", cex.lab = 1.1)
abline(h = .55, lty = 2, col = orange, lwd = 4); text(2.5, .575, "cut at 0.55", col = orange, cex = 1.1)


# Three Linkages --------------------------------------------------------------

set.seed(4752); G <- cbind(rnorm(30, -1.1, .65), rnorm(30, -.8, .65)); H <- cbind(rnorm(30, 1.1, .65), rnorm(30, .9, .65)); DD <- as.matrix(dist(rbind(G, H)))[1:30, 31:60]
par(mfrow = c(1, 3), mar = c(1, 1, 3.5, 1))
for (m in 1:3) { plot(rbind(G, H), type = "n", asp = 1, axes = FALSE, frame = TRUE, main = c("single: the closest pair", "complete: the furthest pair", "average: all pairs (lines of one point)")[m], cex.main = 1.9)
  if (m < 3) { w <- which(DD == (if (m == 1) min(DD) else max(DD)), arr.ind = TRUE)[1, ]; segments(G[w[1], 1], G[w[1], 2], H[w[2], 1], H[w[2], 2], lwd = 6, col = "black") } else { j <- which.min(colMeans(DD)); segments(G[, 1], G[, 2], H[j, 1], H[j, 2], lwd = 1.5, col = "grey40") }
  points(G, pch = 21, bg = sky, cex = 2.2, lwd = 2); points(H, pch = 21, bg = orange, cex = 2.2, lwd = 2) }


# Agglomerative Clustering From Scratch ---------------------------------------

hclust_simple <- function(D, link) {                 # link: min, max or mean
  D <- as.matrix(D);  groups <- as.list(rownames(D));  out <- NULL
  while (length(groups) > 1) {
    pairs <- combn(length(groups), 2)                # all pairs of groups
    d <- apply(pairs, 2, function(p) link(D[groups[[p[1]]], groups[[p[2]]]]))
    p <- pairs[, which.min(d)]                       # the closest pair
    new <- unlist(groups[p])
    groups <- c(groups[-p], list(new))               # merge it
    out <- rbind(out, data.frame(height = min(d), merged = paste(new, collapse = " ")))
  }
  out
}

hclust_simple(dist(P7), mean)                        # the seven points of the animation


# Denver: It Depends ----------------------------------------------------------

par(mfrow = c(1, 2), mar = c(8, 5, 2.5, 1)); U <- UScitiesD; attr(U, "Labels") <- nm
for (m in c("single", "complete")) { h <- as.dendrogram(hclust(U, m)); h <- dendrapply(h, function(z) { if (is.leaf(z) && attr(z, "label") == "Denver") attr(z, "nodePar") <- list(pch = 19, col = orange, cex = 2.5, lab.col = orange, lab.cex = 1.5, lab.font = 2) else if (is.leaf(z)) attr(z, "nodePar") <- list(pch = NA, lab.cex = 1.4); z })
  plot(h, main = paste(m, "linkage"), ylab = "miles", cex.main = 1.8, cex.lab = 1.6, cex.axis = 1.3, edgePar = list(lwd = 4, col = navy)) }

sapply(c("single", "complete", "average"), function(m)
  cutree(hclust(UScitiesD, m), k = 2)[c("Chicago", "Denver", "LosAngeles")])


# Checking the Activity -------------------------------------------------------

x <- c(A = 9, B = 22, C = 0, D = 15, E = 4)
hs <- hclust(dist(x), "single")
hc <- hclust(dist(x), "complete")
rbind(single   = hs$height,
      complete = hc$height)
rbind(single   = cutree(hs, k = 2),
      complete = cutree(hc, k = 2))

layout(matrix(c(1, 1, 2, 3), 2, byrow = TRUE), heights = c(1, 2.2)); par(mar = c(3, 2, 2.5, 1)); plot(x, rep(0, 5), pch = 21, bg = gold, cex = 5, lwd = 2, ylim = c(-1, 1), xlim = c(-1, 23), yaxt = "n", ylab = "", xlab = "", main = "The five points", cex.main = 1.8, cex.axis = 1.5, bty = "n"); text(x, 0, names(x), cex = 1.6, font = 2)
par(mar = c(3, 4, 3, 1)); for (h in list(hs, hc)) { par(cex.main = 1.8); plot(as.dendrogram(h), main = h$method, cex.axis = 1.5, nodePar = list(pch = NA, lab.cex = 2), edgePar = list(lwd = 5, col = navy)) }


# Sixty Points, Three Linkages ------------------------------------------------

set.seed(0); X60 <- rbind(matrix(rnorm(40, mean = -1), ncol = 2), matrix(rnorm(60, mean = 1), ncol = 2)); X60 <- rbind(X60, matrix(runif(20, min(X60), max(X60)), ncol = 2)); d60 <- dist(X60)
cut <- c(single = .9, complete = 5, average = 2.5); par(mfcol = c(2, 3), mar = c(2.5, 5, 3, 1))
for (m in names(cut)) { h <- hclust(d60, m); plot(X60, pch = 21, bg = pal[cutree(h, h = cut[[m]])], cex = 2.2, xlab = "", ylab = "", main = sprintf("%s linkage, cut at h = %.1f", m, cut[[m]]), cex.main = 2, cex.axis = 1.4)
  par(lwd = 2); plot(h, labels = FALSE, hang = -1, main = "", xlab = "", sub = "", ylab = "height", cex.lab = 1.7, cex.axis = 1.4); abline(h = cut[[m]], lty = 2, lwd = 4, col = orange); par(lwd = 1) }


# Chaining and Crowding -------------------------------------------------------

set.seed(4750); L <- rbind(cbind(rnorm(40, 0, .45), rnorm(40, 0, .45)), cbind(rnorm(40, 5, .45), rnorm(40, 0, .45)), cbind(seq(1.2, 3.8, length = 11), rnorm(11, 0, .06)))
a <- runif(200, 0, 2 * pi); rr <- rep(c(1, 3), each = 100) + rnorm(200, sd = .15); R1 <- cbind(rr * cos(a), rr * sin(a)); W2 <- cbind(runif(150, 0, 6), runif(150, 0, 1.6))
par(mfrow = c(1, 3), mar = c(1, 1, 3.5, 1)); show <- function(X, m, k, main) plot(X, asp = 1, pch = 21, bg = pal[cutree(hclust(dist(X), m), k = k)], cex = 1.9, axes = FALSE, frame = TRUE, main = main, cex.main = 2)
show(L, "single", 2, "single: chaining"); show(L, "complete", 2, "complete: no chaining"); show(R1, "single", 2, "single: here the chain helps")


# Average Linkage Depends on the Scale of d -----------------------------------

A1 <- cutree(hclust(d60, "average"), k = 3); A2 <- cutree(hclust(d60^2, "average"), k = 3); A2 <- match(A2, c(A2[which(A1 == 1 & A2 != A2[which.max(X60[, 1])])[1]], A2[which(A1 == 2)[1]], A2[which(A1 == 3)[1]]))
par(mfrow = c(1, 2), mar = c(2.5, 2.5, 3, 1)); plot(X60, pch = 21, bg = pal[A1], cex = 2, main = "average linkage, distance", cex.main = 1.7, cex.axis = 1.3); plot(X60, pch = ifelse(A1 == A2, 21, 24), bg = pal[A2], cex = ifelse(A1 == A2, 2, 2.4), main = "average linkage, squared distance", cex.main = 1.7, cex.axis = 1.3)

same <- function(m)              # are the 3 clusters the same for d and for d^2 ?
  sum(table(cutree(hclust(d60, m), 3), cutree(hclust(d60^2, m), 3)) > 0) == 3
sapply(c(single = "single", complete = "complete", average = "average"), same)


# Centroid Linkage and Inversions ---------------------------------------------

T3 <- rbind(c(0, 0), c(1, 0), c(0.5, 0.95))
round(dist(T3), 2)
h3 <- hclust(dist(T3)^2, method = "centroid")
sqrt(h3$height)          # back to distances

par(mfrow = c(2, 1), mar = c(2.5, 5, 3, 1)); plot(T3, asp = 1, pch = 21, bg = gold, cex = 4, lwd = 2, xlim = c(-.6, 1.6), ylim = c(-.1, 1.1), xlab = "", ylab = "", main = "Merge 1 and 2 first (distance 1)", cex.main = 1.6, cex.axis = 1.2)
segments(.5, 0, .5, .95, lwd = 5, col = orange); segments(0, 0, 1, 0, lwd = 5, col = navy); points(T3, pch = 21, bg = gold, cex = 4, lwd = 2); text(T3, labels = 1:3, font = 2, cex = 1.3); points(.5, 0, pch = 23, bg = "white", cex = 2.4, lwd = 2); text(.57, .5, "0.95", adj = 0, cex = 1.5, col = orange)
h60 <- hclust(d60^2, "centroid"); h60$height <- sqrt(h60$height); par(lwd = 2); plot(h60, labels = FALSE, hang = -1, main = sprintf("The 60 points: %d inversions", sum(diff(h60$height) < 0)), xlab = "", sub = "", ylab = "height", cex.main = 1.6, cex.lab = 1.4, cex.axis = 1.2)


# Minimax Linkage: Clusters With a Prototype ----------------------------------

library(protoclust);  mm <- protoclust(d60)
pc <- protocut(mm, h = 2.5)
rbind(size = table(pc$cl),
      prototype = pc$protos)

par(mar = c(3, 3, 3, 1)); plot(X60, asp = 1, pch = 21, bg = pal[pc$cl], cex = 1.9, xlab = "", ylab = "", main = "Minimax linkage, cut at h = 2.5", cex.main = 1.7, cex.axis = 1.3, xlim = c(-3.5, 4), ylim = c(-3, 4))
a <- seq(0, 2 * pi, length = 200); for (k in seq_along(pc$protos)) { p <- X60[pc$protos[k], ]; r <- max(as.matrix(d60)[pc$protos[k], pc$cl == k]); lines(p[1] + r * cos(a), p[2] + r * sin(a), lwd = 3, lty = 2, col = pal[k]); points(p[1], p[2], pch = 23, bg = gold, cex = 3.4, lwd = 3) }


# Within and Between ----------------------------------------------------------

set.seed(4750); cen <- rbind(c(0, 0), c(1, 0), c(0.2, 0.62), c(1, 1)); g <- rep(1:4, c(55, 50, 55, 90)); X250 <- cen[g, ] + matrix(rnorm(500, sd = c(.17, .19, .21, .2)[g]), 250)
fits <- lapply(1:10, function(k) kmeans(X250, k, nstart = 20)); Wk <- sapply(fits, `[[`, "tot.withinss"); Bk <- sapply(fits, `[[`, "betweenss")
par(mfrow = c(1, 4), mar = c(4.8, 5, 3, 1)); plot(X250, pch = 21, bg = "grey80", cex = 1.6, xlab = "", ylab = "", main = "250 points (Lecture 8)", cex.main = 1.9, cex.axis = 1.4)
f2 <- fits[[2]]; o <- colMeans(X250); plot(X250, type = "n", xlab = "", ylab = "", main = "K = 2: W thin, B thick", cex.main = 1.9, cex.axis = 1.4); segments(X250[, 1], X250[, 2], f2$centers[f2$cluster, 1], f2$centers[f2$cluster, 2], col = c(sky, "#F0B48C")[f2$cluster], lwd = 1.5)
points(X250, pch = 21, bg = c(navy, orange)[f2$cluster], col = "white", cex = 1.2); segments(o[1], o[2], f2$centers[, 1], f2$centers[, 2], lwd = 7); points(f2$centers, pch = 23, bg = c(navy, orange), col = "white", cex = 3.4, lwd = 3); points(o[1], o[2], pch = 23, bg = "white", cex = 3, lwd = 3)
plot(1:10, Wk, type = "o", pch = 19, lwd = 4, cex = 2, col = navy, xlab = "K", ylab = "W(K)", main = "Within: always down", cex.main = 1.9, cex.lab = 1.7, cex.axis = 1.4); plot(1:10, Bk, type = "o", pch = 19, lwd = 4, cex = 2, col = orange, xlab = "K", ylab = "B(K)", main = "Between: always up", cex.main = 1.9, cex.lab = 1.7, cex.axis = 1.4)


# The CH Index ----------------------------------------------------------------

ch_index <- function(X, cl) {
  n <- nrow(X); K <- length(unique(cl))
  W <- wcss(X, cl)             # Lecture 8
  B <- wcss(X, rep(1, n)) - W  # total - W
  (B / (K - 1)) / (W / (n - K))
}
tree <- hclust(dist(X250), "average")
round(sapply(2:10, function(k)
  ch_index(X250, cutree(tree, k))))

cuts <- sapply(2:10, function(k) ch_index(X250, cutree(tree, k))); chk <- sapply(2:10, function(k) ch_index(X250, fits[[k]]$cluster)); par(mar = c(5, 5, 1, 1)); plot(2:10, chk, type = "o", pch = 19, lwd = 5, cex = 2, col = navy, ylim = range(chk, cuts), xlab = "K", ylab = "CH index", cex.lab = 1.6, cex.axis = 1.4); lines(2:10, cuts, type = "o", pch = 17, lwd = 5, cex = 2, col = orange); legend("topright", c("K-means", "average linkage"), col = c(navy, orange), pch = c(19, 17), lwd = 5, bty = "n", cex = 1.5)


# Two More Criteria -----------------------------------------------------------

sil <- sapply(2:10, function(k) mean(silhouette(fits[[k]]$cluster, dist(X250))[, 3])); set.seed(4750); gp <- clusGap(X250, kmeans, K.max = 10, B = 50, nstart = 10, verbose = FALSE)$Tab
kg <- maxSE(gp[, "gap"], gp[, "SE.sim"], method = "Tibs2001SEmax"); par(mfrow = c(1, 2), mar = c(4.8, 5, 1, 1)); plot(2:10, sil, type = "o", pch = 19, lwd = 5, cex = 2, col = navy, xlab = "K", ylab = "average silhouette", cex.lab = 1.6, cex.axis = 1.4)
plot(1:10, gp[, "gap"], type = "o", pch = 19, lwd = 5, cex = 2, col = navy, ylim = range(gp[, "gap"] + gp[, "SE.sim"], gp[, "gap"] - gp[, "SE.sim"]), xlab = "K", ylab = "gap", cex.lab = 1.6, cex.axis = 1.4); segments(1:10, gp[, "gap"] - gp[, "SE.sim"], 1:10, gp[, "gap"] + gp[, "SE.sim"], lwd = 4, col = orange)


# Into the Package: CompStat 0.0.9 --------------------------------------------

# (not run on the slide)
# # remotes::install_github("mmadoliat/CompStat@main")
# library(CompStat)
# fit <- hclust_simple(UScitiesD, linkage = "average")
# data.frame(fit$merge, height = fit$height)
# Z <- scale(USArrests)
# tree <- hclust(dist(Z), "complete")
# sapply(2:8, function(k) ch_index(Z, cutree(tree, k)))

