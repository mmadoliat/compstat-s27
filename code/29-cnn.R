# MATH 4750 / MSSC 5750 Computational Statistics: Convolutional Networks
# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/29-cnn.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 29: Convolutional Networks ------------------------------------------

navy <- "#003366"; gold <- "#FFCC00"; sky <- "#A7D5E8"; orange <- "#e36414"; pink <- "#F26BAA"; grey <- "#E0E0E0"
cnn <- readRDS("data/mnist-cnn.rds")          # written by R/keras-mnist-cnn.R
fcn <- readRDS("data/mnist-fcn.rds")          # written by R/keras-mnist-fcn.R
pct <- function(x, d = 1) sprintf("%.*f%%", d, 100 * x)
gray_ink <- gray(seq(1, 0, length.out = 64)); diverge <- hcl.colors(65, "Blue-Red 3")   # red = positive
# a matrix as a picture (first row on top)
show_map <- function(m, main = "", col = gray_ink, zlim = range(m), cex.main = 1.8, ...) {
  image(seq_len(ncol(m)), seq_len(nrow(m)), t(m[nrow(m):1, , drop = FALSE]), col = col, zlim = zlim, axes = FALSE,
        asp = 1, xlab = "", ylab = "", main = main, cex.main = cex.main, ...)
}
blank <- function(xlim, ylim, mar = c(0, 0, 0, 0), asp = NA) {
  par(mar = mar); plot(NULL, xlim = xlim, ylim = ylim, axes = FALSE, xlab = "", ylab = "", asp = asp)
}
# a matrix as a grid of numbers; (x, y) = upper left corner, s = cell size
grid_mat <- function(M, x, y, s = 1, bg = "white", cex = 1.6, lab = M, col = "black", border = navy, lwd = 1.5) {
  bg <- matrix(rep_len(bg, length(M)), nrow(M)); col <- matrix(rep_len(col, length(M)), nrow(M))
  for (i in seq_len(nrow(M))) for (j in seq_len(ncol(M))) {
    rect(x + (j - 1) * s, y - i * s, x + j * s, y - (i - 1) * s, col = bg[i, j], border = border, lwd = lwd)
    if (!is.na(lab[i, j])) text(x + (j - .5) * s, y - (i - .5) * s, lab[i, j], cex = cex, col = col[i, j])
  }
}
frame_cells <- function(i, j, f, x, y, s = 1, col = orange, lwd = 7, lty = 1) rect(x + (j - 1) * s, y - (i - 1 + f) * s, x + (j - 1 + f) * s, y - (i - 1) * s, border = col, lwd = lwd, lty = lty)


# Shuffle the Pixels ----------------------------------------------------------

k <- c(3, 8, 5, 11, 16, 20, 14, 18); par(mfrow = c(2, 8), mar = c(.4, .4, .4, .4))
for (j in k) { show_map(fcn$sample_digits[j, , ]); box(col = "grey70") }
for (j in k) { v <- c(t(fcn$sample_digits[j, , ])); show_map(matrix(v[cnn$shuffled$order_pixels], 28, byrow = TRUE)); box(col = "grey70") }


# Why Not Fully Connected? ----------------------------------------------------

inputs <- 100 * 140 * 3
c(inputs = inputs,
  weights = inputs * 100)


# Convolution in 1-D ----------------------------------------------------------

x <- c(0, 1, 2, 3, 3); w <- c(2, -1, 1)
blank(c(0, 16), c(-.2, 3))
for (p in 1:3) { x0 <- (p - 1) * 5.4 + .1; y <- sum(x[p:(p + 2)] * w)
  grid_mat(t(x), x0, 2.9, .85, bg = ifelse(seq_along(x) %in% p:(p + 2), sky, "white"), cex = 2); grid_mat(t(w), x0 + (p - 1) * .85, 1.95, .85, bg = gold, cex = 2)
  text(x0, .5, paste0(paste0(x[p:(p + 2)], "\u00B7", ifelse(w < 0, paste0("(", w, ")"), w), collapse = " + "), " = ", y), cex = 2, adj = 0, font = 2, col = orange) }

x <- c(0, 1, 2, 3, 3); w <- c(2, -1, 1)
sapply(1:3, function(i) sum(x[i:(i + 2)] * w))
round(convolve(x, w, type = "open"))


# Convolution in 2-D ----------------------------------------------------------

seven <- rbind(0, c(0, 1, 1, 1, 1, 0), c(0, 0, 0, 0, 1, 0), c(0, 0, 0, 1, 0, 0), c(0, 0, 1, 0, 0, 0), c(0, 0, 1, 0, 0, 0))
K <- rbind(-1, c(2, 2, 2), -1); A <- matrix(NA, 4, 4); val <- function(v) ifelse(is.na(v), "grey93", ifelse(v > 0, colorRampPalette(c("#ffe9dc", orange))(8)[pmin(pmax(v, 1), 8)], ifelse(v < 0, sky, "white")))
for (p in 0:16) {
  blank(c(0, 20.5), c(-.9, 6.4), mar = c(0, 0, 3, 0), asp = 1)
  grid_mat(seven, 0, 6, 1, bg = ifelse(seven == 1, "grey55", "white"), col = ifelse(seven == 1, "white", "grey40"), cex = 1.7)
  text(c(3, 8.5, 13, 18.2), -.5, c("image", "filter", "products", "feature map"), cex = 1.7, font = 2, col = navy)
  grid_mat(K, 7, 4.5, 1, bg = gold, cex = 1.8)
  if (p > 0) { i <- (p - 1) %/% 4 + 1; j <- (p - 1) %% 4 + 1; W <- seven[i:(i + 2), j:(j + 2)] * K; A[i, j] <- sum(W)
    frame_cells(i, j, 3, 0, 6); text(6.5, 3, "x", cex = 2.2); text(10.75, 3, "=", cex = 2.2); text(15.3, 3, "sum", cex = 1.5)
    grid_mat(W, 11.5, 4.5, 1, bg = val(W), cex = 1.8) }
  grid_mat(A, 16.2, 5, 1, bg = val(c(A)), cex = 1.8); if (p > 0) frame_cells(i, j, 1, 16.2, 5)
  title(if (p == 0) "This filter looks for horizontal lines" else sprintf("Position %d of 16: the nine products add up to %g%s", p, A[i, j], if (A[i, j] >= 4) ". A horizontal line!" else ""), cex.main = 1.9)
}


# conv2d() From Scratch -------------------------------------------------------

conv_size <- function(n, f, padding = 0, stride = 1)
  floor((n - f + 2 * padding) / stride) + 1

conv2d <- function(X, K, padding = 0, stride = 1) {
  f <- nrow(K); p <- padding; n <- nrow(X); m <- ncol(X)
  P <- matrix(0, n + 2 * p, m + 2 * p); P[p + 1:n, p + 1:m] <- X      # zero padding
  A <- matrix(0, conv_size(n, f, p, stride), conv_size(m, f, p, stride))
  for (i in 1:nrow(A)) for (j in 1:ncol(A))
    A[i, j] <- sum(P[(i - 1) * stride + 1:f, (j - 1) * stride + 1:f] * K)
  A
}

conv2d(seven, K)


# A Filter Extracts a Feature -------------------------------------------------

five <- fcn$first_digits[1, , ] / 255
F <- list("average (blur)" = matrix(1, 3, 3) / 9, "vertical edges" = cbind(-1, c(0, 0, 0), 1), "horizontal edges" = rbind(-1, c(0, 0, 0), 1), "outline" = matrix(-1, 3, 3) + diag(c(0, 9, 0)))
layout(matrix(1:10, 2), heights = c(1, 1.9)); blank(c(0, 1), c(0, 1)); text(.5, .5, "input", cex = 2.6, font = 2, col = navy); par(mar = c(.5, .5, .5, .5)); show_map(five); box(col = "grey70")
for (k in names(F)) { blank(c(-2, 5), c(-.2, 4.2), asp = 1); grid_mat(F[[k]], 0, 3.2, 1, bg = gold, cex = 1.7, lab = if (k == "average (blur)") matrix("1/9", 3, 3) else F[[k]]); text(1.5, 3.8, k, cex = 2.1, font = 2, col = navy)
  a <- conv2d(five, F[[k]]); par(mar = c(.5, .5, .5, .5)); if (min(a) < -1e-9) show_map(a, col = diverge, zlim = c(-1, 1) * max(abs(a))) else show_map(a); box(col = "grey70") }


# Stride: How Far the Filter Jumps --------------------------------------------

par(mfrow = c(1, 3)); Z <- matrix(NA, 7, 7)
for (S in 1:3) { blank(c(-.3, 9.6), c(-1.1, 7.2), asp = 1); pos <- (0:((7 - 3) %/% S)) * S + 1; bg <- matrix("white", 7, 7); bg[pos + 1, pos + 1] <- if (S == 3) grey else sky
  grid_mat(Z, .5, 7, 1, bg = bg, lab = Z); frame_cells(1, 1, 3, .5, 7); frame_cells(1, 1 + S, 3, .5, 7, col = navy, lty = 2)
  if (S == 3) frame_cells(1, 7, 3, .5, 7, col = pink, lty = 3)
  text(4, -.5, c("stride 1: output 5 x 5", "stride 2: output 3 x 3", "stride 3: does not fit")[S], cex = 2.3, font = 2, col = if (S == 3) orange else navy) }

(7 - 3 + 2 * 0) / 1:3 + 1        # N = 7, F = 3, no padding, stride 1, 2, 3


# Padding: Zeros Around the Image ---------------------------------------------

blank(c(-.2, 7.2), c(-.9, 7.2), asp = 1); set.seed(2); M <- matrix(0, 7, 7); M[2:6, 2:6] <- sample(1:9, 25, TRUE); bg <- matrix(grey, 7, 7); bg[2:6, 2:6] <- sky
grid_mat(M, 0, 7, 1, bg = bg, cex = 1.9, col = ifelse(bg == grey, "grey55", "black")); frame_cells(1, 1, 3, 0, 7)
text(3.5, -.5, "5 x 5 image with padding 1", cex = 1.9, font = 2, col = navy)

s1 <- conv_size(32, 5); c(32, s1, conv_size(s1, 5))

c(F3.P1 = conv_size(32, 3, padding = 1),
  F5.P2 = conv_size(32, 5, padding = 2))


# Max Pooling -----------------------------------------------------------------

M <- rbind(c(5, 6, 7, 8), c(2, 10, 4, 11), c(7, 9, 3, 5), c(8, 6, 7, 1)); cols <- c(sky, gold, "#f7c9a9", pink)
q <- outer(1:4, 1:4, function(i, j) (i > 2) * 2 + (j > 2) + 1); bg <- matrix(cols[q], 4)
blank(c(-.1, 8.6), c(-.1, 4.2), asp = 1); grid_mat(M, 0, 4, 1, bg = bg, cex = 2.1); arrows(4.4, 2, 5.7, 2, lwd = 5, col = navy, length = .2)
grid_mat(rbind(c(10, 11), c(9, 7)), 6.1, 3, 1, bg = matrix(cols, 2, byrow = TRUE), cex = 2.1)

max_pool <- function(X, size = 2) {
  r <- (row(X) - 1) %/% size + 1; c <- (col(X) - 1) %/% size + 1    # block numbers
  keep <- r <= nrow(X) %/% size & c <= ncol(X) %/% size             # complete blocks
  unname(tapply(X[keep], list(r[keep], c[keep]), max))
}
max_pool(rbind(c(5, 6, 7, 8), c(2, 10, 4, 11), c(7, 9, 3, 5), c(8, 6, 7, 1)))


# Group Activity: Find the Edge by Hand ---------------------------------------

X <- rbind(c(0, 3, 3, 0, 0), c(0, 3, 3, 0, 0), c(0, 0, 3, 3, 0), c(0, 0, 3, 3, 0), c(0, 0, 0, 3, 3)); K <- rbind(c(-1, 1), c(-1, 1))
blank(c(-.2, 8), c(-.9, 7), asp = 1); grid_mat(X, 0, 6.4, 1, bg = ifelse(X > 0, "grey55", "white"), col = ifelse(X > 0, "white", "grey30"), cex = 2.2)
text(2.5, 6.8, "image", cex = 2, font = 2, col = navy); grid_mat(K, 5.9, 4.9, 1, bg = gold, cex = 2.2); text(6.9, 5.3, "filter", cex = 2, font = 2, col = navy)
text(2.7, .7, "Deliverable: the feature map,\nthe pooled map, two counts", cex = 1.9, col = navy)


# Checking the Activity -------------------------------------------------------

X <- rbind(c(0, 3, 3, 0, 0), c(0, 3, 3, 0, 0), c(0, 0, 3, 3, 0),
           c(0, 0, 3, 3, 0), c(0, 0, 0, 3, 3))
K <- rbind(c(-1, 1), c(-1, 1))
A <- conv2d(X, K); pooled <- max_pool(pmax(A, 0))
moved <- cbind(0, X[, 1:4])                      # the bar one pixel to the right

A
pooled

conv2d(moved, K)

c(conv = 2 * 2 + 1,
  dense = (25 + 1) * 16)


# Many Filters, Many Channels -------------------------------------------------

slab <- function(x, y, h, d, n, bg, gap = .12) for (k in n:1) { o <- (k - 1) * gap; polygon(x + o + c(0, d, d, 0), y + o * .9 + c(0, d * .45, h + d * .45, h), col = bg, border = navy, lwd = 1.5) }
blank(c(0, 16), c(-.75, 3.3)); slab(.3, .2, 1.9, 1.1, 3, pink); text(1, -.5, "32 x 32 x 3", cex = 1.7, font = 2)
arrows(2.4, 1.5, 4.4, 1.5, lwd = 5, col = navy, length = .18); text(3.4, 2.15, "6 filters\n5 x 5 x 3", cex = 1.6, col = navy)
slab(5, .3, 1.6, .95, 6, sky); text(6, -.5, "28 x 28 x 6", cex = 1.7, font = 2)
arrows(7.6, 1.5, 9.6, 1.5, lwd = 5, col = navy, length = .18); text(8.6, 2.15, "10 filters\n5 x 5 x 6", cex = 1.6, col = navy)
slab(10.2, .4, 1.3, .8, 10, gold); text(11.4, -.5, "24 x 24 x 10", cex = 1.7, font = 2); text(13.5, 1.5, "...", cex = 3)

conv_params <- function(f, channels, filters) (f * f * channels + 1) * filters
c(first = conv_params(5, 3, 6), second = conv_params(5, 6, 10))


# Our Architecture for MNIST --------------------------------------------------

blank(c(0, 16.6), c(-1.7, 3.2)); slab(.2, .3, 2, 1, 1, "white"); D <- cnn$digit; for (i in 1:28) for (j in 1:28) if (D[i, j] > 60) { u <- .2 + (j - .5) / 28; points(u, .3 + 2 * (1 - (i - .5) / 28) + (j - .5) / 28 * .45, pch = 15, cex = .55, col = navy) }
slab(2.5, .3, 1.8, .95, 8, sky, .1); slab(5.4, .6, .95, .55, 8, sky, .1); slab(7.8, .6, .8, .5, 12, gold, .08); slab(10.6, .8, .45, .3, 12, gold, .08)
rect(12.9, -.2, 13.15, 2.9, col = grey, border = navy, lwd = 2); points(rep(15, 10), seq(2.75, -.05, length.out = 10), pch = 21, bg = orange, col = navy, cex = 2.4); text(15.35, seq(2.75, -.05, length.out = 10), 0:9, cex = 1.4)
segments(13.2, c(2.8, 1.3, 0), 14.8, rep(seq(2.75, -.05, length.out = 10), each = 3), col = "#00336633")
text(c(.7, 3.4, 6.1, 8.7, 11.3, 13, 15), -.65, c("28 x 28 x 1", "26 x 26 x 32", "13 x 13 x 32", "11 x 11 x 64", "5 x 5 x 64", "1600", "10"), cex = 1.6, font = 2)
text(c(.7, 3.4, 6.1, 8.7, 11.3, 13, 15), -1.3, c("image", "conv 3 x 3", "max pool", "conv 3 x 3", "max pool", "flatten", "softmax"), cex = 1.6, col = navy)

a <- conv_size(28, 3); b <- a %/% 2; d <- conv_size(b, 3); e <- d %/% 2
c(conv1 = a, pool1 = b, conv2 = d, pool2 = e, flat = e * e * 64)


# The Model in Keras ----------------------------------------------------------

# (not run on the slide)
# x_train <- array_reshape(x_train, c(60000, 28, 28, 1)) / 255      # one channel
# 
# model <- keras_model_sequential(input_shape = c(28, 28, 1)) |>
#   layer_conv_2d(filters = 32, kernel_size = c(3, 3), activation = "relu") |>
#   layer_max_pooling_2d(pool_size = c(2, 2)) |>
#   layer_conv_2d(filters = 64, kernel_size = c(3, 3), activation = "relu") |>
#   layer_max_pooling_2d(pool_size = c(2, 2)) |>
#   layer_flatten() |>
#   layer_dropout(rate = 0.5) |>
#   layer_dense(units = 10, activation = "softmax")

n <- c(conv1 = conv_params(3, 1, 32), conv2 = conv_params(3, 32, 64),
       dense = (1600 + 1) * 10)
c(n, total = sum(n), keras = cnn$n_param, fcn = fcn$n_param)


# Does It Read Better? --------------------------------------------------------

truth <- cnn$labels_test
wrong <- cbind(dense = fcn$pred != truth,
               conv = cnn$pred != truth)
data.frame(
  parameters = c(fcn$n_param, cnn$n_param),
  mistakes = colSums(wrong),
  accuracy = 1 - colMeans(wrong))
table(dense.wrong = wrong[, 1],
      conv.wrong = wrong[, 2])

par(mar = c(5, 5, 3, 1))
matplot(1:10, cbind(fcn$history$val_accuracy, cnn$history$val_accuracy), type = "b", pch = c(24, 21), lty = 1, lwd = 5, cex = 2.2, bg = c(sky, gold), col = c(navy, orange), xlab = "epoch", ylab = "", ylim = c(.945, .995), main = "validation accuracy", cex.main = 1.9, cex.lab = 1.7, cex.axis = 1.5)
legend("bottomright", c("convolutional", "fully connected"), pch = c(21, 24), pt.bg = c(gold, sky), col = c(orange, navy), lwd = 5, bty = "n", cex = 1.7)


# What Did the Filters Learn? -------------------------------------------------

W1 <- cnn$weights[[1]]; m <- max(abs(W1)); layout(matrix(1:27, 3, byrow = TRUE), widths = c(1.45, rep(1, 8)))
lab <- function(s) { blank(c(0, 1), c(0, 1)); text(.02, .5, s, cex = 1.9, font = 2, col = navy, adj = 0) }
draw <- function(a, ...) { par(mar = c(.5, .5, .5, .5)); show_map(a, ...); box(col = "grey60") }
lab("layer 1:\n8 of 32 filters"); for (k in 1:8) draw(W1[, , 1, k], col = diverge, zlim = c(-m, m))
lab("their feature maps\n(26 x 26)"); for (k in 1:8) draw(cnn$activation1[, , k])
lab("layer 2:\n8 of 64 maps\n(11 x 11)"); for (k in 1:8) draw(cnn$activation2[, , k])


# No Magic: The Whole Network in Base R ---------------------------------------

W <- cnn$weights; x <- cnn$digit / 255; relu <- function(a) pmax(a, 0)
maps1 <- lapply(1:32, function(k)
  max_pool(relu(conv2d(x, W[[1]][, , 1, k]) + W[[2]][k])))
maps2 <- lapply(1:64, function(k) {
  a <- lapply(1:32, function(j) conv2d(maps1[[j]], W[[3]][, , j, k]))
  max_pool(relu(Reduce(`+`, a) + W[[4]][k]))
})
v <- c(aperm(simplify2array(maps2), 3:1))        # flatten: 1600 numbers
z <- drop(v %*% W[[5]]) + W[[6]]                 # dense layer: 10 scores
p <- exp(z - max(z)) / sum(exp(z - max(z)))      # softmax
which.max(p) - 1                                 # the digit
max(abs(p - cnn$digit_prob))                     # largest difference to Keras


# Back to the Shuffled Pixels -------------------------------------------------

par(mar = c(3.5, 5, 3, 1))
acc <- 100 * cbind(dense = c(fcn$test[["accuracy"]], cnn$shuffled$test_fcn[["accuracy"]]), convolutional = c(cnn$test[["accuracy"]], cnn$shuffled$test[["accuracy"]]))
b <- barplot(acc, beside = TRUE, ylim = c(94, 100), xpd = FALSE, col = c(navy, gold), border = NA, names.arg = c("fully connected", "convolutional"), cex.names = 1.8, cex.axis = 1.4, cex.lab = 1.6, ylab = "test accuracy (%), axis starts at 94", main = "Original and shuffled images", cex.main = 1.9)
text(b, acc + .35, sprintf("%.1f", acc), cex = 1.9, font = 2); legend("topleft", c("original", "shuffled"), fill = c(navy, gold), border = NA, bty = "n", cex = 1.7)


# Beyond Images ---------------------------------------------------------------

# (not run on the slide)
# model <- keras_model_sequential() |>              # is a movie review positive?
#   layer_embedding(input_dim = 10000, output_dim = 8) |>
#   layer_lstm(units = 32) |>
#   layer_dense(units = 1, activation = "sigmoid")


# Autoencoders: Nonlinear PCA -------------------------------------------------

# (not run on the slide)
# ae <- keras_model_sequential(
#     input_shape = 784) |>
#   layer_dense(64, activation = "relu") |>
#   layer_dense(32, activation = "relu") |>
#   layer_dense(64, activation = "relu") |>
#   layer_dense(784, activation = "sigmoid")
# ae |> compile(loss = "mse", optimizer = "adam")
# ae |> fit(x_train, x_train, epochs = 20)
# # x_train: 60000 x 784, as in Lecture 28

Xs <- fcn$small$x_train / 255; pc <- prcomp(Xs); ex <- match(c(2, 0, 5, 8, 3), fcn$small$y_train)
par(mfrow = c(3, 6), mar = c(.3, .3, .3, .3))
for (k in c(196, 32, 4)) { blank(c(0, 1), c(0, 1)); text(.02, .5, if (k == 196) "input" else paste0("PCA,\n", k, " numbers"), cex = 2, font = 2, col = navy, adj = 0)
  R <- sweep(pc$x[ex, 1:k] %*% t(pc$rotation[, 1:k]), 2, pc$center, "+"); R <- pmin(pmax(R, 0), 1); for (i in 1:5) { show_map(matrix(R[i, ], 14, byrow = FALSE), zlim = c(0, 1)); box(col = "grey70") } }


# Into the Package: CompStat 0.0.29 -------------------------------------------

# (not run on the slide)
# # remotes::install_github("mmadoliat/CompStat@main")
# library(CompStat)
# edges <- conv2d(volcano, rbind(c(-1, 0, 1), c(-2, 0, 2), c(-1, 0, 1)))
# image(max_pool(abs(edges)))

