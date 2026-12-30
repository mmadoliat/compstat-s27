# MATH 4750 / MSSC 5750 Computational Statistics: Fully Connected Networks
# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/28-fcn.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 28: Fully Connected Networks ----------------------------------------

navy <- "#003366"; gold <- "#FFCC00"; sky <- "#A7D5E8"; orange <- "#e36414"; pink <- "#F26BAA"; grey <- "#E0E0E0"
res <- readRDS("data/mnist-fcn.rds")          # written by R/keras-mnist-fcn.R
show_digit <- function(m, main = "", cex.main = 1.8, col.main = "black") {
  k <- nrow(m)
  image(1:k, 1:k, t(m[k:1, ]), col = gray(seq(1, 0, length.out = 64)), axes = FALSE, asp = 1,
        xlab = "", ylab = "", main = main, cex.main = cex.main, col.main = col.main)
  box(col = "grey70")
}
blank <- function(xlim, ylim, mar = c(0, 0, 0, 0)) {
  par(mar = mar); plot(NULL, xlim = xlim, ylim = ylim, axes = FALSE, xlab = "", ylab = "")
}
box2 <- function(x, y, w, h, lab, bg = "white", cex = 1.6, col = "black", font = 1) {
  rect(x - w, y - h, x + w, y + h, col = bg, border = navy, lwd = 2); text(x, y, lab, cex = cex, col = col, font = font)
}
pct <- function(x, d = 1) sprintf("%.*f%%", d, 100 * x)


# Can You Read These? ---------------------------------------------------------

hard <- c(1, 6, 3, 10, 4, 2, 5, 8)
par(mfrow = c(1, 8), mar = c(.5, .5, 2.6, .5))
for (k in 1:8) show_digit(res$wrong$digits[hard[k], , ], main = LETTERS[k], cex.main = 2.6)


# Why TensorFlow and Keras? ---------------------------------------------------

blank(c(0, 9), c(0, 6.6))
box2(4.5, 5.9, 4.2, .5, "R code with keras3", sky, 1.9, font = 2); box2(4.5, 4.55, 4.2, .5, "Keras", orange, 2, "white", 2)
for (k in 1:3) box2(c(1.6, 4.5, 7.4)[k], 3.2, 1.3, .5, c("TensorFlow", "JAX", "PyTorch")[k], gold, 1.7)
for (k in 1:2) box2(c(2.35, 6.65)[k], 1.85, 2.05, .5, c("CUDA, cuDNN", "BLAS, Eigen")[k], grey, 1.7)
for (k in 1:2) box2(c(2.35, 6.65)[k], .5, 2.05, .5, c("GPU", "CPU")[k], "white", 1.8)
arrows(4.5, 5.35, 4.5, 5.1, lwd = 3, length = .1, col = navy); arrows(c(1.6, 4.5, 7.4), 4, c(1.6, 4.5, 7.4), 3.75, lwd = 3, length = .1, col = navy)
arrows(c(2.35, 6.65), 2.65, c(2.35, 6.65), 2.4, lwd = 3, length = .1, col = navy); arrows(c(2.35, 6.65), 1.3, c(2.35, 6.65), 1.05, lwd = 3, length = .1, col = navy)


# Data Are Tensors ------------------------------------------------------------

x <- array(c(1, 4, 2, 5, 3, 6), c(1, 2, 3))
x[1, , ]             # one 2 x 3 image

rbind(by.column = c(x[1, , ]),
      by.row = c(t(x[1, , ])))


# Installing Keras ------------------------------------------------------------

# (not run on the slide)
# install.packages("keras3")
# keras3::install_keras(backend = "tensorflow")     # once; downloads several hundred MB
# 
# library(keras3)                                    # check:
# op_convert_to_tensor(1:3)


# The Four Steps --------------------------------------------------------------

par(fig = c(0, .15, 0, 1), mar = c(1, .5, 1, .5)); show_digit(res$first_digits[1, , ])
par(fig = c(.15, 1, 0, 1), new = TRUE); blank(c(0, 13.6), c(-1.65, 1.65)); set.seed(1)
nx <- c(1, 4.6, 8.2, 11.6); ny <- list(seq(-1.35, 1.35, length.out = 14), seq(-1.2, 1.2, length.out = 10), seq(-1, 1, length.out = 7), seq(-1.35, 1.35, length.out = 10))
for (l in 1:3) for (a in ny[[l]]) for (b in ny[[l + 1]]) segments(nx[l], a, nx[l + 1], b, col = "#00336622", lwd = 1.5)
for (l in 1:4) points(rep(nx[l], length(ny[[l]])), ny[[l]], pch = 21, cex = 2.2, bg = c(sky, gold, gold, orange)[l], col = navy)
arrows(0, 0, .7, 0, lwd = 4, col = navy, length = .15); text(nx[4] + .35, ny[[4]], 0:9, cex = 1.5, adj = 0)
text(c(2.8, 6.4, 9.9), 1.52, c("256 units, ReLU", "128 units, ReLU", "10 units, softmax"), cex = 1.5, col = navy, font = 2); text(1.0, -1.6, "784 inputs", cex = 1.4)


# Step 1: Data ----------------------------------------------------------------

# (not run on the slide)
# library(keras3)
# c(c(x_train, y_train), c(x_test, y_test)) %<-% dataset_mnist()
# 
# x_train <- array_reshape(x_train, c(nrow(x_train), 784)) / 255    # flatten, scale
# x_test  <- array_reshape(x_test,  c(nrow(x_test),  784)) / 255
# y_train <- to_categorical(y_train, 10)                        # one-hot encoding
# y_test  <- to_categorical(y_test, 10)

par(mfrow = c(2, 10), mar = c(.3, .3, .3, .3))
for (k in 1:20) show_digit(res$sample_digits[k, , ])


# One-Hot Encoding ------------------------------------------------------------

one_hot <- function(y,
              classes = sort(unique(y))) {
  Y <- outer(y, classes, "==") * 1
  dimnames(Y) <- list(y, classes)
  Y
}
one_hot(res$first_labels, classes = 0:9)


# Step 2: Model ---------------------------------------------------------------

# (not run on the slide)
# model <- keras_model_sequential(input_shape = c(784)) |>
#   layer_dense(units = 256, activation = "relu") |>
#   layer_dropout(rate = 0.4) |>
#   layer_dense(units = 128, activation = "relu") |>
#   layer_dropout(rate = 0.3) |>
#   layer_dense(units = 10, activation = "softmax")
# summary(model)

dense <- function(inputs, units) (inputs + 1) * units      # weights + biases
n <- c(layer1 = dense(784, 256), layer2 = dense(256, 128), output = dense(128, 10))
c(n, total = sum(n))


# Softmax: From Scores to Probabilities ---------------------------------------

softmax <- function(Z) {
  # subtract the maximum: no overflow
  E <- exp(Z - apply(Z, 1, max))
  E / rowSums(E)
}
Z <- rbind(c(2, 1, 0),
           c(1002, 1001, 1000),
           c(4, 2, 0))
round(softmax(Z), 3)


# Cross-Entropy: The Loss for Probabilities -----------------------------------

cross_entropy <- function(P, Y) {
  -mean(log(rowSums(P * Y)))
}
P <- rbind(c(.7, .2, .1), c(.1, .3, .6))
Y <- rbind(c(1, 0, 0),    c(0, 1, 0))
c(loss = cross_entropy(P, Y),
  by.hand = -(log(.7) + log(.3)) / 2)

par(mar = c(5, 5, 3, 1)); p <- seq(.005, 1, length.out = 400)
plot(p, -log(p), type = "l", lwd = 6, col = navy, xlab = "probability of the true class", ylab = "loss", cex.lab = 1.7, cex.axis = 1.5, main = "Confident and wrong is expensive", cex.main = 1.8)
q <- c(.7, .3, .01); points(q, -log(q), pch = 21, cex = 3, bg = c(gold, gold, orange), col = navy, lwd = 2); text(q + .03, -log(q) + .25, sprintf("%.2f", -log(q)), cex = 1.7, adj = 0)


# Which Output Layer, Which Loss? ---------------------------------------------

z <- c(sun = 3, moon = -2, cloud = 2)
round(rbind(softmax = softmax(rbind(z))[1, ],
            sigmoid = plogis(z)), 2)


# Checking the Activity -------------------------------------------------------

design <- data.frame(problem = c("A house", "B movie", "C tumor"),
                     inputs = c(12, 5000, 2000), outputs = c(1, 20, 4),
                     activation = c("none", "sigmoid", "softmax"),
                     n = c(2000, 10000, 300))
design$parameters <- dense(design$inputs, 32) + dense(32, design$outputs)
design$param.per.obs <- round(design$parameters / design$n, 1)
design


# Steps 3 and 4: Compile and Fit ----------------------------------------------

# (not run on the slide)
# model |> compile(
#   loss = "categorical_crossentropy",
#   optimizer = optimizer_rmsprop(),
#   metrics = c("accuracy"))
# 
# history <- model |> fit(
#   x_train, y_train,
#   batch_size = 128,
#   epochs = 10,
#   validation_split = 0.2)


# The Training History --------------------------------------------------------

h <- res$history; par(mfrow = c(1, 2), mar = c(5, 5, 3, 1))
hp <- function(a, b, main, ylim, pos) { matplot(h$epoch, cbind(a, b), type = "b", pch = c(21, 24), lty = 1, lwd = 4, cex = 2.2, bg = c(gold, sky), col = c(orange, navy), ylim = ylim, xlab = "epoch", ylab = "", main = main, cex.main = 1.9, cex.lab = 1.7, cex.axis = 1.5)
  legend(pos, c("training", "validation"), pch = c(21, 24), pt.bg = c(gold, sky), col = c(orange, navy), lwd = 4, bty = "n", cex = 1.7) }
hp(h$loss, h$val_loss, "loss (cross-entropy)", c(0, .45), "topright"); hp(h$accuracy, h$val_accuracy, "accuracy", c(.86, 1), "bottomright")


# Watching the Network Learn to Read ------------------------------------------

S <- res$snapshots; nb <- sapply(S, `[[`, "batch"); acc <- sapply(S, `[[`, "val_acc"); truth <- res$watch_labels
for (s in seq_along(S)) {
  layout(rbind(c(1:6, 13), 7:13), widths = c(rep(1, 6), 2.6), heights = c(1, 1.15)); par(oma = c(0, 0, 4, 0))
  p <- S[[s]]$prob; best <- max.col(p, ties.method = "first") - 1
  par(mar = c(.5, .8, .5, .8)); for (k in 1:6) show_digit(res$watch_digits[k, , ])
  par(mar = c(3.4, .8, 2.6, .8))
  for (k in 1:6) { b <- barplot(p[k, ], ylim = c(0, 1), yaxt = "n", border = NA, col = ifelse(0:9 == truth[k], navy, ifelse(0:9 == best[k], orange, "grey75")), main = sprintf("reads %d", best[k]), cex.main = 1.8, col.main = if (best[k] == truth[k]) navy else orange)
    axis(1, b, 0:9, tick = FALSE, line = -1, cex.axis = 1.25); abline(h = 0) }
  par(mar = c(5, 5, 1, 1)); plot(pmax(nb, .5), acc, log = "x", type = "l", lwd = 4, col = "grey75", ylim = c(0, 1), xlab = "batches of 128 images", ylab = "validation accuracy", cex.lab = 1.6, cex.axis = 1.4, xaxt = "n"); axis(1, c(.5, 1, 10, 100, 1000), c(0, 1, 10, 100, 1000), cex.axis = 1.4)
  abline(v = 375, lty = 2, col = navy); text(375, .1, "1 epoch ", adj = 1, cex = 1.4, col = navy); points(pmax(nb[s], .5), acc[s], pch = 21, cex = 3, bg = orange, col = navy, lwd = 2)
  mtext(if (s == 1) sprintf("Before training: ten nearly equal probabilities, accuracy %.0f%%", 100 * acc[s]) else sprintf("After %d batch%s: %d of these 6 are right, validation accuracy %.1f%%", nb[s], if (nb[s] == 1) "" else "es", sum(best == truth), 100 * acc[s]), outer = TRUE, cex = 1.5, font = 2, line = 1)
}


# Evaluation and Prediction ---------------------------------------------------

# (not run on the slide)
# model |> evaluate(x_test, y_test)
# prob <- model |> predict(x_test)            # a 10000 x 10 matrix of probabilities
# pred <- max.col(prob) - 1                   # most likely digit; column 1 is digit 0

acc <- mean(res$pred == res$labels_test); n.test <- length(res$pred)
c(accuracy = acc, mistakes = sum(res$pred != res$labels_test),
  lower = acc - 1.96 * sqrt(acc * (1 - acc) / n.test),
  upper = acc + 1.96 * sqrt(acc * (1 - acc) / n.test))
P <- res$prob_first[7:9, ]; dimnames(P) <- list(paste("image", 7:9), 0:9); round(P, 3)


# Where Are the Mistakes? -----------------------------------------------------

conf <- table(truth = res$labels_test, pred = res$pred)
blank(c(-1.2, 10), c(10, -1.1)); m <- conf
for (i in 0:9) for (j in 0:9) { v <- m[i + 1, j + 1]; rect(j, i, j + 1, i + 1, border = "white", col = if (i == j) navy else if (v == 0) "grey96" else adjustcolor(orange, min(1, .15 + v / 14)))
  text(j + .5, i + .5, v, cex = 1.45, col = if (i == j) "white" else if (v == 0) "grey75" else "black") }
text(0:9 + .5, -.3, 0:9, cex = 1.7, font = 2); text(-.3, 0:9 + .5, 0:9, cex = 1.7, font = 2); text(5, -.85, "predicted", cex = 1.7, col = navy); text(-.95, 5, "truth", cex = 1.7, srt = 90, col = navy)

# (not run on the slide)
# conf <- table(truth = labels_test,
#               pred = pred)

recall <- diag(conf) / rowSums(conf)
sort(round(100 * recall, 1))[1:5]


# The Most Confident Mistakes -------------------------------------------------

par(mfrow = c(1, 8), mar = c(4.6, .5, 2.6, .5))
for (k in 1:8) { j <- hard[k]; show_digit(res$wrong$digits[j, , ], main = LETTERS[k], cex.main = 2.4)
  mtext(sprintf("truth: %d", res$wrong$truth[j]), 1, line = 1.4, cex = 1.35, col = navy, font = 2); mtext(sprintf("network: %d", res$wrong$pred[j]), 1, line = 3.3, cex = 1.35, col = orange, font = 2) }


# Overfitting: The Same Network Without Dropout -------------------------------

u <- res$history_nodrop; par(mfrow = c(1, 2), mar = c(5, 5, 3, 1))
lp <- function(h, main) { matplot(h$epoch, cbind(h$loss, h$val_loss), type = "b", pch = c(21, 24), lty = 1, lwd = 4, cex = 2.2, bg = c(gold, sky), col = c(orange, navy), ylim = c(0, .3), xlab = "epoch", ylab = "loss", main = main, cex.main = 1.9, cex.lab = 1.7, cex.axis = 1.5)
  legend("topright", c("training", "validation"), pch = c(21, 24), pt.bg = c(gold, sky), col = c(orange, navy), lwd = 4, bty = "n", cex = 1.6) }
lp(res$history, "with dropout"); lp(u, "without dropout"); b <- which.min(u$val_loss); abline(v = b, lty = 2, lwd = 3, col = navy)


# What Dropout Does -----------------------------------------------------------

set.seed(4751); ly <- list(seq(1, -1, length.out = 4), seq(1.25, -1.25, length.out = 6), seq(1.25, -1.25, length.out = 6), c(.6, -.6)); lx <- c(1, 3, 5, 7)
for (f in 0:9) {
  on <- list(rep(TRUE, 4), if (f %in% 1:8) seq_len(6) %in% sample(6, 3) else rep(TRUE, 6), if (f %in% 1:8) seq_len(6) %in% sample(6, 3) else rep(TRUE, 6), rep(TRUE, 2))
  blank(c(.5, 7.5), c(-1.55, 1.5), mar = c(0, 0, 3.2, 0))
  title(if (f == 0) "The full network" else if (f == 9) "Prediction: all units are on" else sprintf("Batch %d: a new random half of the hidden units is off", f), cex.main = 1.9)
  for (l in 1:3) for (i in seq_along(ly[[l]])) for (j in seq_along(ly[[l + 1]])) if (on[[l]][i] && on[[l + 1]][j]) segments(lx[l], ly[[l]][i], lx[l + 1], ly[[l + 1]][j], col = "#00336688", lwd = 2)
  for (l in 1:4) points(rep(lx[l], length(ly[[l]])), ly[[l]], pch = ifelse(on[[l]], 21, 13), cex = 4, lwd = 2, col = ifelse(on[[l]], navy, "grey60"), bg = c(sky, gold, gold, orange)[l])
}

set.seed(4750); z <- rep(5, 1e5); on <- runif(1e5) > 0.4          # rate = 0.4
c(without.dropout = mean(z), with.dropout = mean(z * on / (1 - 0.4)))


# A Network You Can Run Now ---------------------------------------------------

library(nnet)
small <- res$small                       # x: 14 x 14 = 196 columns, y: labels
X <- small$x_train / 255; X.test <- small$x_test / 255
set.seed(4750)
fit <- nnet(X, one_hot(small$y_train), size = 10, softmax = TRUE,
            decay = 0.5, maxit = 60, MaxNWts = 5000, trace = FALSE)
pred <- max.col(predict(fit, X.test)) - 1
c(parameters = length(fit$wts), train = mean(max.col(fitted(fit)) - 1 == small$y_train),
  test = mean(pred == small$y_test))


# Into the Package: CompStat 0.0.28 -------------------------------------------

# (not run on the slide)
# # remotes::install_github("mmadoliat/CompStat@main")
# library(CompStat)
# P <- softmax(rbind(c(2, 1, 0), c(0, 3, 1)))
# cross_entropy(P, one_hot(c("a", "b", "c"))[1:2, ])
# confusion(truth = c("a", "b", "b", "c"), pred = c("a", "b", "c", "c"))

