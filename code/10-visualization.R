# MATH 4750 / MSSC 5750 Computational Statistics: Visualization of<br>Multivariate Data
# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/10-visualization.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
library(lattice)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 10: Visualization of Multivariate Data ------------------------------

navy <- "#003366"; gold <- "#FFCC00"; sky <- "#A7D5E8"; orange <- "#e36414"; pink <- "#F26BAA"
col3 <- c(navy, orange, gold)


# Would You Trust These Random Numbers? ---------------------------------------

par(mfrow = c(1, 3), mar = c(5, 5, 1, 1))
for (v in list(1:2, 2:3, c(1, 3))) plot(randu[, v], pch = 16, cex = 1.6, col = "#003366AA", cex.lab = 2, cex.axis = 1.6)


# Example 5.1: Scatterplot Matrix ---------------------------------------------

panel.d <- function(x, ...) {
  usr <- par("usr")
  on.exit(par(usr = usr))
  par(usr = c(usr[1:2], 0, .5))
  lines(density(x))
}
x <- scale(iris[101:150, 1:4])
r <- range(x)
pairs(x, diag.panel = panel.d,
      xlim = r, ylim = r)

pd <- function(x, ...) { usr <- par("usr"); on.exit(par(usr = usr)); par(usr = c(usr[1:2], 0, .75)); lines(density(x), lwd = 3, col = orange) }
pairs(x, diag.panel = pd, xlim = r, ylim = r, pch = 16, col = "#003366AA", cex = 1.2, cex.labels = 1.9, cex.axis = 1.3, gap = .4, oma = c(2, 2, 2, 2))


# Example 5.1: Do the Clusters Show? ------------------------------------------

library(lattice)
splom(iris[, 1:4],
      groups = iris$Species)

splom(iris[, 1:4], groups = iris$Species, pscales = 0, varname.cex = 1.15, xlab = "",
      par.settings = list(superpose.symbol = list(col = col3, pch = 16, cex = .8), fontsize = list(text = 16)),
      auto.key = list(columns = 3, cex = 1.3))


# Example 5.2: Correlation Plot -----------------------------------------------

decathlon <- read.csv(
  "data/decathlon.csv", row.names = 1)
corrMat <- cor(decathlon)
hc <- hclust(as.dist(1 - corrMat))
o <- hc$order    # similar ones together
levelplot(corrMat[o, o])

levelplot(corrMat[o, o], at = seq(-1, 1, length = 21), col.regions = colorRampPalette(c(orange, "white", navy))(20), xlab = "", ylab = "",
          scales = list(x = list(rot = 45), cex = 1.35), colorkey = list(labels = list(cex = 1.3)),
          panel = function(x, y, z, ...) { panel.levelplot(x, y, z, ...); panel.text(x, y, sprintf("%.1f", round(z, 1) + 0), cex = 1.25, col = ifelse(abs(z) > .45, "white", "grey20")) })


# Examples 5.3 and 5.5: A Function as a Surface -------------------------------

f <- function(x, y)
  (1 / (2 * pi)) * exp(-.5 * (x^2 + y^2))
x <- y <- seq(-3, 3, length = 50)
z <- outer(x, y, f)       # 50 x 50 matrix
persp(x, y, z, theta = 45, phi = 30,
      expand = 0.6, shade = 0.75)

par(mar = c(0, 1, 0, 0)); persp(x, y, z, theta = 45, phi = 30, expand = 0.6, ltheta = 120, shade = 0.75, ticktype = "detailed", col = gold, border = NA, xlab = "X", ylab = "Y", zlab = "f(x, y)", cex.lab = 1.5, cex.axis = 1.1)

xy <- expand.grid(x = x, y = y)
xy$z <- f(xy$x, xy$y)   # one row each
dim(xy)
wireframe(z ~ x * y, data = xy)

wireframe(z ~ x * y, data = xy, col = navy, zoom = .95, scales = list(arrows = TRUE, cex = 1.2), par.settings = list(axis.line = list(col = "transparent"), fontsize = list(text = 18), layout.heights = list(top.padding = -3, bottom.padding = -2)))


# Example 5.4: Add Points and Lines to a Surface ------------------------------

M <- persp(x, y, z, theta = 45, phi = 30,
           expand = .4, box = FALSE)
a <- seq(-pi, pi, pi / 16)  # circle, z = 0
points(trans3d(2 * cos(a), 2 * sin(a), 0, M))
x2 <- seq(-3, 3, .1); y2 <- -x2^2 / 3
z2 <- dnorm(x2) * dnorm(y2)
lines(trans3d(x2, y2, z2, M))

par(mar = c(1.5, 0, 0, 0))
M <- persp(x, y, z, theta = 45, phi = 30, expand = .4, box = FALSE, col = "#A7D5E855", border = "grey65")
points(trans3d(2 * cos(a), 2 * sin(a), 0, M), pch = 16, cex = 1.7, col = orange); lines(trans3d(x2, y2, z2, M), lwd = 6, col = navy)
text(trans3d(0, 0, .185, M), "f(x, y)", cex = 1.8); text(trans3d(3.2, -1.9, 0, M), expression(y == -x^2 / 3), cex = 1.7, col = navy, xpd = NA)


# Example 5.6: 3D Scatterplot With cloud() ------------------------------------

cloud(Petal.Length ~
        Sepal.Length * Sepal.Width,
      data = iris, groups = Species,
      screen = list(z = 30, x = -55,
                    y = 0))

ts <- list(superpose.symbol = list(col = col3, pch = 16, cex = 1.1), axis.line = list(col = "transparent"), fontsize = list(text = 17))
cloud(Petal.Length ~ Sepal.Length * Sepal.Width, data = iris, groups = Species, screen = list(z = 30, x = -55, y = 0), par.settings = ts, auto.key = list(columns = 3), scales = list(col = "black", cex = .9))


# Turning the Cloud Until the Structure Appears -------------------------------

R3 <- as.matrix(randu); nn <- c(9, -6, 1) / sqrt(118); v <- c(-1, 0, 9); v <- v / sqrt(82)          # planes 9x - 6y + z = integer
b2 <- c(nn[2] * v[3] - nn[3] * v[2], nn[3] * v[1] - nn[1] * v[3], nn[1] * v[2] - nn[2] * v[1])
C3 <- scale(R3, scale = FALSE)
for (deg in c(70, 60, 50, 40, 30, 20, 15, 10, 8, 6, 4, 3, 2, 1, 0)) {
  th <- deg * pi / 180; h <- C3 %*% (cos(th) * nn - sin(th) * v); w <- C3 %*% b2
  par(mfrow = c(1, 2), mar = c(4.5, 1, 3.5, 1))
  plot(h, w, pch = 16, cex = 1.3, col = "#003366AA", xlim = c(-.95, .95), ylim = c(-.8, .8), xaxt = "n", yaxt = "n", xlab = "first coordinate of the view", ylab = "", cex.lab = 1.5, cex.main = 1.6,
       main = if (deg > 4) sprintf("%d degrees away: looks random", deg) else if (deg > 0) sprintf("%d degrees away: stripes appear", deg) else "The right angle: 15 planes, seen from the side")
  hist(h, breaks = seq(-1.2, 1.2, length = 150), col = orange, border = orange, main = "First coordinate of the view", xlab = "", ylab = "", yaxt = "n", cex.axis = 1.3, cex.main = 1.6, ylim = c(0, 42))
}


# Examples 5.7 and 5.8: Contour Plots -----------------------------------------

contour(volcano, asp = 1, labcex = 1)

par(mar = c(1, 1, .5, 1)); contour(volcano, asp = 61 / 87, labcex = 1.4, lwd = 2, col = navy, axes = FALSE)

image(volcano, col = terrain.colors(100))
contour(volcano, add = TRUE)

par(mar = c(1, 1, .5, 1)); image(volcano, col = terrain.colors(100), axes = FALSE, asp = 61 / 87); contour(volcano, levels = seq(100, 200, by = 10), add = TRUE, labcex = 1.3, lwd = 2)


# Example 5.9: 2D Histogram With Hexagonal Bins -------------------------------

set.seed(4750)
x <- matrix(rnorm(4000), 2000, 2)
x <- data.frame(x1 = x[, 1],
                x2 = x[, 2])
ggplot(x, aes(x1, x2)) +
  geom_hex()   # package hexbin

library(patchwork)
th <- theme_bw(base_size = 19) + theme(plot.title = element_text(size = 19))
(ggplot(x, aes(x1, x2)) + geom_point(color = navy, size = 2) + coord_equal(xlim = c(-3.7, 3.7), ylim = c(-3.7, 3.7)) + labs(title = "2000 points") + th) +
  (ggplot(x, aes(x1, x2)) + geom_hex(bins = 25) + coord_equal(xlim = c(-3.7, 3.7), ylim = c(-3.7, 3.7)) + scale_fill_gradient(low = sky, high = navy) + labs(title = "counts per hexagon") + th)


# Example 5.10: Andrews Curves for Four Variables -----------------------------

f <- function(a, v) {
  v[1] / sqrt(2) + v[2] * sin(a) +
    v[3] * cos(a) + v[4] * sin(2 * a)
}
x <- scale(iris[, 1:4])
a <- seq(-pi, pi, len = 101)
y <- apply(x, 1, function(v) f(a, v))
dim(y)        # columns = flowers
matplot(a, y, type = "l", lty = 1,
        col = iris$Species)

par(mar = c(5, 5, 1, 1))
matplot(a, y, type = "l", lty = 1, lwd = 1.5, col = adjustcolor(col3, .55)[iris$Species], xlab = "t", ylab = "f(t)", cex.lab = 1.6, cex.axis = 1.4)
legend("topright", levels(iris$Species), col = col3, lwd = 6, bty = "n", cex = 1.5)


# Example 5.11: Parallel Coordinates ------------------------------------------

x <- MASS::crabs[seq(5, 200, 5), ]
p1 <- parallelplot(~ x[4:8] | sp * sex, x)       # raw measurements
a <- x$CW * x$CL                                 # area of the carapace (shell)
x[4:8] <- x[4:8] / sqrt(a)                       # adjust for size
p2 <- parallelplot(~ x[4:8] | sp * sex, x)       # print(p1); print(p2)

x0 <- MASS::crabs[seq(5, 200, 5), ]; ps <- list(superpose.line = list(col = navy), plot.line = list(col = navy), fontsize = list(text = 16), strip.background = list(col = sky))
pp <- function(d, main) parallelplot(~ d[4:8] | sp * sex, d, main = main, col = navy, lwd = 1.5, layout = c(4, 1), par.settings = ps, scales = list(x = list(draw = FALSE), y = list(cex = 1.2)))
print(pp(x0, "Raw measurements"), split = c(1, 1, 2, 1), more = TRUE); print(pp(x, "Divided by the size of the crab"), split = c(2, 1, 2, 1))


# Example 5.12: Segment Plot --------------------------------------------------

m <- subset(x, sex == "M")
stars(m[4:8], draw.segments = TRUE,
      labels = as.character(m$sp),
      nrow = 4)

par(mar = c(0, 0, 0, 0)); palette(c(navy, gold, sky, orange, pink))
stars(m[4:8], draw.segments = TRUE, labels = as.character(m$sp), nrow = 4, key.loc = c(14.6, 5.5), cex = 1.6, lwd = 1, mar = c(0, 0, 0, 0), xlim = c(1.5, 15.5))
palette("default")


# The Same 20 Coffees, Four Displays ------------------------------------------

set.seed(4754); g <- rep(1:3, c(8, 7, 5))
mu <- rbind(c(8, 3, 6), c(3, 8, 3), c(5, 5, 8))                   # acidity, body, sweetness
X <- mu[g, ] + matrix(rnorm(60, sd = .6), 20)
coffee <- data.frame(acidity = X[, 1], body = X[, 2], bitterness = X[, 2] + rnorm(20, 0, .25), sweetness = X[, 3])
coffee[13, "acidity"] <- 8.4; shuffle <- sample(20)               # one odd coffee, then shuffle
coffee <- round(coffee[shuffle, ], 1); truth <- g[shuffle]; odd <- which(shuffle == 13); rownames(coffee) <- 1:20

pairs(coffee, panel = function(x, y, ...) text(x, y, 1:20, cex = 1.75, col = navy, xpd = NA), gap = .3, xaxt = "n", yaxt = "n", cex.labels = 2, oma = c(.3, 2.5, .3, .3)); mtext("A", side = 2, line = 2.6, las = 1, cex = 2, font = 2, at = .5)

par(mar = c(3, 3.5, 2, 3.5), cex.axis = 1.6); MASS::parcoord(coffee, col = navy, lwd = 2.5, main = "C", cex.main = 2)

par(mar = c(4, 2.5, 2, 1)); a <- seq(-pi, pi, len = 201)
matplot(a, apply(scale(coffee), 1, function(v) f(a, v)), type = "l", lty = 1, lwd = 2.5, col = navy, main = "B", cex.main = 2, xlab = "t", ylab = "", cex.lab = 1.5, cex.axis = 1.2)

palette(c(navy, gold, sky, orange)); par(mar = c(0, 0, 0, 0)); stars(coffee, draw.segments = TRUE, labels = 1:20, locations = as.matrix(expand.grid(2.05 * (1:7), 2.7 * (3:1)))[1:20, ], key.loc = c(17.4, 3.6), key.labels = c("acid", "body", "bitter", "sweet"), len = 1, cex = 1.4, mar = c(0, 0, 0, 0), xlim = c(.6, 19.8), ylim = c(1.4, 9)); text(17.4, 8.2, "D", cex = 2, font = 2); palette("default")


# Checking the Activity -------------------------------------------------------

round(cor(coffee), 2)

set.seed(4750); km <- kmeans(scale(coffee), 3, nstart = 20)
agree <- sum(apply(table(km$cluster, truth), 1, max))

p <- prcomp(coffee, scale. = TRUE); par(mar = c(4.5, 4.5, 2.5, 1))
plot(p$x[, 1:2], type = "n", main = sprintf("Best flat view: %.0f%% of the variance", 100 * sum(p$sdev[1:2]^2) / 4), cex.main = 1.6, cex.lab = 1.5, cex.axis = 1.2); text(p$x[, 1:2], labels = 1:20, col = c(navy, orange, "#7a6200")[truth], font = 2, cex = 1.7)


# Turning Toward the Principal Component Plane --------------------------------

Xs <- scale(iris[, 1:4]); S <- cor(iris[, 1:4]); V <- eigen(S)$vectors[, 1:2]; B0 <- diag(4)[, 1:2]
sv <- svd(t(V) %*% B0); B1 <- V %*% sv$u %*% t(sv$v)                         # same plane, turned toward the start
orth <- function(B) { q <- qr(B); qr.Q(q) %*% diag(sign(diag(qr.R(q)))) }; share <- function(B) sum(diag(t(B) %*% S %*% B)) / 4
V <- V %*% diag(sign(diag(t(V) %*% B1)))                                     # signs close to the present view
path <- c(lapply(seq(0, 1, length = 13), function(s) orth((1 - s) * B0 + s * B1)), lapply(c(.4, .7, 1), function(s) orth((1 - s) * B1 + s * V))); sh <- sapply(path, share)
for (i in seq_along(path)) {
  par(mar = c(4.5, 4.5, 3.5, 1)); layout(matrix(1:2, 1), widths = c(1.4, 1)); P <- Xs %*% path[[i]]
  plot(P, pch = 16, cex = 1.5, col = adjustcolor(col3, .8)[iris$Species], xlim = c(-3.6, 3.6), ylim = c(-3.7, 3.7), xlab = if (i < length(path)) "view coordinate 1" else "PC1", ylab = if (i < length(path)) "view coordinate 2" else "PC2", cex.lab = 1.5, cex.axis = 1.2, cex.main = 1.55,
       main = if (i == 1) sprintf("Sepal length and sepal width: %.0f%% of the variance", 100 * sh[1]) else if (i < 13) sprintf("Turning: this view keeps %.0f%% of the variance", 100 * sh[i]) else if (i == 13) sprintf("The best plane: %.0f%%, no flat view keeps more", 100 * sh[i]) else "Same plane, only the axes turn: PC1 across, PC2 up")
  plot(seq_along(path), 100 * sh, type = "l", lwd = 3, col = "grey75", ylim = c(45, 100), xlab = "step", ylab = "% of variance in the view", cex.lab = 1.5, cex.axis = 1.2, main = "How much do we see?", cex.main = 1.55)
  lines(seq_len(i), 100 * sh[seq_len(i)], lwd = 6, col = navy); points(i, 100 * sh[i], pch = 21, bg = gold, col = navy, cex = 3, lwd = 2)
}


# Example 5.13: Exam Scores of 88 Students ------------------------------------

scor <- read.csv("data/scor.csv")          # in the bootstrap package: data(scor)
x <- scale(scor)                           # center and scale
s <- cov(x)                                # = the correlation matrix
e <- eigen(s)
lam <- e$values                            # vector of eigenvalues
P <- e$vectors                             # matrix of eigenvectors
round(rbind(lam, share = lam / sum(lam), total = cumsum(lam) / sum(lam)), 3)


# Example 5.13: The Components, by Hand and With prcomp() ---------------------

z <- x %*% P                                      # all components: Z = X P
pc <- prcomp(scor, center = TRUE, scale. = TRUE)
round(rbind(by.hand = z[1, ], prcomp = pc$x[1, ]), 3)        # student 1
round(pc$rotation, 2)                                        # loadings


# Example 5.14: The Biplot ----------------------------------------------------

biplot(pc, pc.biplot = TRUE)

par(mar = c(5, 5, 2, 2)); biplot(pc, pc.biplot = TRUE, cex = c(1.1, 1.8), col = c("grey45", orange), cex.lab = 1.5, cex.axis = 1.2, arrow.len = .12)


# Do the Clusters Show? And When Not? -----------------------------------------

set.seed(4750); km <- kmeans(scale(iris[, 1:4]), 3, nstart = 20); pi4 <- prcomp(iris[, 1:4], scale. = TRUE)
par(mar = c(5, 5, 2.5, 1)); plot(pi4$x[, 1:2], pch = c(16, 17, 15)[iris$Species], col = c(navy, orange, pink)[km$cluster], cex = 1.7, main = "iris: colors = K-means, symbols = species", cex.lab = 1.5, cex.axis = 1.3, cex.main = 1.5)

v <- prcomp(randu)$sdev^2
round(v / sum(v), 2)      # shares


# Into the Package: CompStat 0.0.10 -------------------------------------------

# (not run on the slide)
# # remotes::install_github("mmadoliat/CompStat@main")
# library(CompStat)
# plot_andrews(iris[, 1:4], group = iris$Species)
# p <- pca_svd(iris[, 1:4], scale = TRUE)
# round(p$prop_var, 3)
# plot(p$scores[, 1:2], col = iris$Species)

