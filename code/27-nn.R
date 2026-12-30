# MATH 4750 / MSSC 5750 Computational Statistics: Neural Networks in R
# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/27-nn.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 27: Neural Network Fundamentals -------------------------------------

navy <- "#003366"; gold <- "#FFCC00"; sky <- "#A7D5E8"; orange <- "#e36414"; pink <- "#F26BAA"; grey <- "#E0E0E0"
mnist <- readRDS("data/mnist-fcn.rds")
# one digit as a picture: dark ink on white
show_digit <- function(m, main = "", cex.main = 1.8, col.main = "black") {
  image(1:28, 1:28, t(m[28:1, ]), col = gray(seq(1, 0, length.out = 64)), axes = FALSE, asp = 1,
        xlab = "", ylab = "", main = main, cex.main = cex.main, col.main = col.main)
  box(col = "grey70")
}
blank <- function(xlim, ylim, mar = c(0, 0, 0, 0)) {
  par(mar = mar); plot(NULL, xlim = xlim, ylim = ylim, axes = FALSE, xlab = "", ylab = "")
}
box2 <- function(x, y, w, h, lab, bg = "white", cex = 1.6, col = "black", font = 1, border = navy) {
  rect(x - w, y - h, x + w, y + h, col = bg, border = border, lwd = 2); text(x, y, lab, cex = cex, col = col, font = font)
}
arr <- function(x0, y0, x1, y1, col = navy, lwd = 3) arrows(x0, y0, x1, y1, lwd = lwd, col = col, length = .14)
# a fully connected network: sizes = units per layer, labels = list of labels per layer
draw_net <- function(sizes, labels, cols, x = seq_along(sizes), edge = "grey65", r = 1.5, cex = 1.5, lwd = 2) {
  Y <- lapply(sizes, function(k) if (k == 1) 0 else seq(1, -1, length.out = k) * min(1, k / 3))
  for (l in seq_len(length(sizes) - 1)) for (i in seq_len(sizes[l])) for (j in seq_len(sizes[l + 1]))
    segments(x[l], Y[[l]][i], x[l + 1], Y[[l + 1]][j], col = rep_len(edge, length(sizes) - 1)[l], lwd = lwd)
  for (l in seq_along(sizes)) {
    points(rep(x[l], sizes[l]), Y[[l]], pch = 21, cex = 5 * r, bg = cols[l], col = navy, lwd = 2)
    text(rep(x[l], sizes[l]), Y[[l]], labels[[l]], cex = cex)
  }
  invisible(Y)
}


# Tell a 4 From a 9 -----------------------------------------------------------

pick <- c(which(mnist$sample_labels == 4), which(mnist$sample_labels == 9))[c(5, 1, 2, 6, 7, 3, 8, 4)]
par(mfrow = c(1, 8), mar = c(.5, .5, 2.6, .5))
for (k in 1:8) show_digit(mnist$sample_digits[pick[k], , ], main = LETTERS[k], cex.main = 2.6)


# Deep Learning: Myths and Truths ---------------------------------------------

library(grid)
grid.newpage()
rr <- function(w, h, y, bg) grid.roundrect(.5, y, w, h, r = unit(.12, "snpc"), gp = gpar(fill = bg, col = navy, lwd = 3))
tt <- function(s, y, col, cex = 1.9, face = "bold") grid.text(s, .5, y, gp = gpar(col = col, cex = cex, fontface = face))
rr(.98, .96, .5, sky);  tt("Artificial intelligence", .905, navy); tt("chess programs with fixed rules", .82, navy, 1.35, "plain")
rr(.80, .64, .40, gold); tt("Machine learning", .645, navy); tt("regression, lasso, k-means, EM", .565, navy, 1.35, "plain")
rr(.60, .34, .30, navy); tt("Deep learning", .355, "white"); tt("many layers", .265, "white", 1.35, "plain")


# Classical Programming and Machine Learning ----------------------------------

blank(c(0, 16), c(0, 2.4))
flow <- function(x, a, b, lab, out, bg, tc = "black") {
  text(x, c(1.75, .65), c(a, b), cex = 2, adj = 1); arr(x + .15, 1.75, x + 1.15, 1.45); arr(x + .15, .65, x + 1.15, .95)
  box2(x + 2.55, 1.2, 1.3, .85, lab, bg, cex = 2, col = tc); arr(x + 3.95, 1.2, x + 4.95, 1.2); text(x + 5.1, 1.2, out, cex = 2, adj = 0, font = 2, col = orange)
}
flow(1.2, "Rules", "Data", "Classical\nprogramming", "Answers", grey); flow(9.4, "Data", "Answers", "Machine\nlearning", "Rules", gold)


# Anatomy of a Neural Network -------------------------------------------------

blank(c(0, 10), c(0, 8.2))
text(5.2, 7.95, "Input X", cex = 1.9, font = 2); arr(5.2, 7.65, 5.2, 7.12)
box2(5.2, 6.5, 1.75, .58, "Layer 1", sky, 1.9); arr(5.2, 5.9, 5.2, 5.32); box2(5.2, 4.7, 1.75, .58, "Layer 2", sky, 1.9)
box2(1.5, 6.5, 1.1, .45, "Weights", gold, 1.7); box2(1.5, 4.7, 1.1, .45, "Weights", gold, 1.7); arr(2.62, 6.5, 3.42, 6.5); arr(2.62, 4.7, 3.42, 4.7)
arr(5.2, 4.1, 5.2, 3.52); box2(5.2, 2.95, 1.5, .55, "Predictions", "white", 1.7); box2(8.5, 2.95, 1.3, .55, "Targets Y", "white", 1.7)
arr(5.6, 2.38, 6.3, 1.72); arr(8.3, 2.38, 7.6, 1.72); box2(6.95, 1.15, 1.9, .55, "Loss function", pink, 1.8)
arr(5.0, 1.15, 3.1, 1.15); box2(1.75, 1.15, 1.3, .55, "Optimizer", orange, 1.8, "white"); arr(1.5, 1.72, 1.5, 4.22, orange, 4)
text(.95, 3.0, "update", cex = 1.6, col = orange, srt = 90); text(4.05, 1.5, "score", cex = 1.6)


# LeNet-5, and Why It Took So Long --------------------------------------------

par(mar = c(3.2, 1, 3, 1))
acc <- c("2011" = 74.3, "2012" = 83.6, "2014 (VGG16)" = 92.7)
bp <- barplot(acc, col = c(grey, gold, gold), border = navy, ylim = c(0, 112), yaxt = "n", cex.names = 1.6, main = "ImageNet: top-5 accuracy (%)", cex.main = 1.8)
text(bp, acc + 7, acc, cex = 1.8, font = 2, col = navy)


# One Neuron ------------------------------------------------------------------

blank(c(0, 10), c(-3.2, 3.2))
ys <- c(2.2, 0, -2.2)
for (k in 1:3) {
  segments(1.1, ys[k], 5, 0, lwd = 4, col = navy)
  points(1.1, ys[k], pch = 21, cex = 8, bg = sky, col = navy, lwd = 2); text(1.1, ys[k], bquote(x[.(k)]), cex = 2)
  text(2.6, c(1.95, .32, -1.95)[k], bquote(w[.(k)]), cex = 2, col = orange)
}
segments(5, 2.4, 5, 0, lwd = 4, col = navy); points(5, 2.4, pch = 21, cex = 8, bg = gold, col = navy, lwd = 2); text(5, 2.4, "1", cex = 2); text(5.4, 1.35, "b", cex = 2, col = orange)
arr(5, 0, 8.9, 0, lwd = 4)
points(5, 0, pch = 21, cex = 10, bg = "white", col = navy, lwd = 3); text(5, 0, expression(Sigma), cex = 2.6)
points(7, 0, pch = 22, cex = 9, bg = pink, col = navy, lwd = 3); text(7, 0, expression(sigma), cex = 2.6); text(9.4, 0, "z", cex = 2.2, font = 2)
text(7, -1.3, "activation\nfunction", cex = 1.6); text(2.9, -3, "weights and bias: estimated from data", cex = 1.6, col = orange)


# Activation Functions --------------------------------------------------------

a <- seq(-4, 4, length.out = 401); par(mfrow = c(1, 4), mar = c(4.5, 3, 3, 1))
f <- list(identity = a, sigmoid = plogis(a), tanh = tanh(a), ReLU = pmax(a, 0))
for (k in names(f)) { plot(a, f[[k]], type = "n", main = k, xlab = "a", ylab = "", cex.main = 2.4, cex.axis = 1.5, cex.lab = 1.8)
  abline(h = 0, v = 0, col = "grey75"); lines(a, f[[k]], lwd = 6, col = if (k == "identity") "grey50" else orange) }


# A Layer Is a Matrix Product -------------------------------------------------

blank(c(.7, 3.3), c(-1.45, 1.35))
draw_net(c(3, 4, 1), list(expression(x[1], x[2], x[3]), expression(z[1], z[2], z[3], z[4]), expression(hat(y))), c(sky, gold, orange), edge = c("#7f99b2", "#f0a070"), cex = 1.8)
text(1:3, -1.38, c("input", "hidden layer", "output"), cex = 1.7, font = 2, col = navy)

set.seed(4750)
W1 <- matrix(rnorm(12), 4, 3); b1 <- rnorm(4)
W2 <- matrix(rnorm(4), 1, 4);  b2 <- rnorm(1)
x <- c(1, 0.5, -1)
z <- tanh(W1 %*% x + b1)       # hidden layer
drop(W2 %*% z + b2)            # output
length(W1) + length(b1) + length(W2) + length(b2)


# Group Activity: Be a Neural Network -----------------------------------------

blank(c(.6, 3.3), c(-1.9, 1.75))
draw_net(c(2, 2, 1), list(expression(x[1], x[2]), expression(z[1], z[2]), expression(hat(y))), c(sky, gold, orange), edge = c("#7f99b2", "#f0a070"), cex = 2.1, r = 1.8, lwd = 4)
lab <- function(x, y, s, col = navy) text(x, y, s, cex = 2, font = 2, col = col)
lab(1.5, .82, "1"); lab(1.5, -.84, "1"); lab(1.22, .30, "-1"); lab(1.22, -.30, "-1"); lab(2.55, .50, "2", orange); lab(2.55, -.50, "2", orange)
text(2, 1.3, "bias 0", cex = 1.7); text(2, -1.35, "bias 0", cex = 1.7); text(3.02, -.6, "bias 1", cex = 1.7)
text(1.95, -1.8, "ReLU: max(0, a)", cex = 1.8, col = navy)


# Checking the Activity -------------------------------------------------------

W1 <- rbind(c(1, -1), c(-1, 1)); b1 <- c(0, 0); W2 <- c(2, 2); b2 <- 1
relu <- function(a) pmax(a, 0)
network <- function(x, act) sum(W2 * act(drop(W1 %*% x) + b1)) + b2
inputs <- rbind(c(3, 1), c(1, 4), c(2, 2), c(-1, 2.5))
out <- cbind(inputs, relu = apply(inputs, 1, network, act = relu),
             formula = 1 + 2 * abs(inputs[, 1] - inputs[, 2]),
             identity = apply(inputs, 1, network, act = identity))

out

g <- seq(-3, 3, length.out = 25); par(mfrow = c(1, 2), mar = c(.5, 1, 2.2, 1))
surf <- function(act, main, bg) persp(g, g, outer(g, g, Vectorize(function(u, v) network(c(u, v), act))), theta = 25, phi = 18, zlim = c(0, 13), col = bg, border = navy, xlab = "x1", ylab = "x2", zlab = "output", main = main, cex.main = 1.7, cex.lab = 1.4, expand = .55, r = 10)
surf(relu, "ReLU: a valley along x1 = x2", gold); surf(identity, "identity: a flat plane", grey)


# Linear Activation: The Hidden Layer Disappears ------------------------------

par(mfrow = c(1, 2)); X3 <- expression(x[1], x[2], x[3]); green <- "#2a7f3f"
blank(c(.6, 3.4), c(-1.5, 1.4)); draw_net(c(3, 3, 2), list(X3, expression(z[1], z[2], z[3]), expression(y[1], y[2])), c(sky, "white", orange), edge = c(green, orange), cex = 1.7, r = 1.3, lwd = 3)
text(1.5, 1.28, expression(W[1]), cex = 2, col = green); text(2.5, 1.2, expression(W[2]), cex = 2, col = orange)
blank(c(-.2, 3.4), c(-1.5, 1.4)); draw_net(c(3, 2), list(X3, expression(y[1], y[2])), c(sky, orange), x = c(1, 3), edge = navy, cex = 1.7, r = 1.3, lwd = 3)
text(2, 1.15, expression(W * "*" == W[2] * W[1]), cex = 1.9, col = navy); text(.05, 0, "=", cex = 4, font = 2)


# Residual (Sur)Realism: The Data ---------------------------------------------

mu.logo <- read.csv("data/mu-logo.csv")
dim(mu.logo)
lm.fit <- lm(Y ~ X1 + X2 + X3 + X4 + X5, data = mu.logo)
round(summary(lm.fit)$coefficients, 3)


# Always Plot the Residuals ---------------------------------------------------

set.seed(4750); noise <- matrix(rnorm(5 * nrow(mu.logo)), ncol = 5)
par(mfrow = c(1, 4), mar = c(5, 5, 3.5, 1))
rp <- function(f, main, col = navy) plot(fitted(f), resid(f), pch = 20, cex = 0.6, col = col, main = main, xlab = expression(hat(Y)), ylab = expression(hat(e)), cex.main = 2.1, cex.lab = 1.9, cex.axis = 1.5)
rp(update(lm.fit, . ~ . - X1), "without X1"); rp(update(lm.fit, . ~ . - X4), "without X4"); rp(lm.fit, "all five predictors"); rp(lm(Y ~ . + noise, mu.logo), "all five + 5 noise columns")


# Gradient Descent and Backpropagation ----------------------------------------

fwd <- function(w, x = 3, y = 4) { a <- w[["w1"]] * x + w[["b1"]]; z <- max(0, a); yhat <- w[["w2"]] * z + w[["b2"]]; c(x = x, a = a, z = z, yhat = yhat, L = (yhat - y)^2) }
w <- c(w1 = 1, b1 = -1, w2 = 2, b2 = 1); v <- fwd(w); d <- c(yhat = 2 * (v[["yhat"]] - 4))
d["w2"] <- d["yhat"] * v["z"]; d["b2"] <- d["yhat"]; d["z"] <- d["yhat"] * w["w2"]; d["a"] <- d["z"] * (v["a"] > 0); d["w1"] <- d["a"] * v["x"]; d["b1"] <- d["a"]
new <- w - 0.01 * d[names(w)]; v2 <- fwd(new)
say <- c("Forward, step 1: a = 1 * 3 - 1 = 2", "Forward, step 2: z = max(0, 2) = 2", "Forward, step 3: prediction = 2 * 2 + 1 = 5", "Forward, step 4: loss = (5 - 4)^2 = 1. All values are stored",
  "Backward: dL/d(prediction) = 2 (5 - 4) = 2", "Output weight: 2 (signal) times z = 2 gives 4. Bias: 2", "Go back through the weight 2: dL/dz = 2 * 2 = 4", "Go back through ReLU (slope 1, because a > 0): dL/da = 4 * 1 = 4", "Hidden weight: 4 (signal) times x = 3 gives 12. Bias: 4",
  sprintf("One step with step size 0.01: the loss falls from %g to %.3f", v[["L"]], v2[["L"]]))
px <- c(x = 1, a = 4.2, z = 7, yhat = 10.2, L = 13.4); nm <- expression(x, a, z, hat(y), L); lb <- c("w1 =", "b1 =", "w2 =", "b2 =")
for (k in 1:10) {
  blank(c(.2, 14.4), c(-2.4, 2.5), mar = c(0, 0, 3, 0)); title(say[k], cex.main = 1.9)
  show <- c(TRUE, k >= 1, k >= 2, k >= 3, k >= 4); back <- c(yhat = 5, z = 7, a = 8); val <- if (k == 10) v2 else v; ww <- if (k == 10) new else w
  for (i in 1:4) arrows(px[i] + .55, 0, px[i + 1] - .6, 0, lwd = 4, col = "grey60", length = .14)
  points(px, rep(0, 5), pch = 21, cex = 10, lwd = 3, col = navy, bg = c(sky, "white", gold, orange, pink)); text(px, 0, nm, cex = 2.1)
  text(px[show], 1.0, sprintf("%.4g", round(val[show], 3)), cex = 2.1, font = 2, col = navy)
  text(c(2.6, 2.6, 8.6, 8.6), c(2.15, 1.55, 2.15, 1.55), paste(lb, sprintf("%.4g", ww)), cex = 1.7, col = navy); text(5.6, .4, "ReLU", cex = 1.5, col = "grey40"); text(11.8, .4, "target 4", cex = 1.5, col = "grey40")
  if (k < 10) { for (q in names(back)) if (k >= back[[q]]) text(px[[q]], -1.05, d[[q]], cex = 2.1, font = 2, col = orange)
    if (k >= 6) text(8.6, -1.75, sprintf("dL/dw2 = %g,  dL/db2 = %g", d[["w2"]], d[["b2"]]), cex = 1.7, col = orange, font = 2); if (k >= 9) text(2.7, -1.75, sprintf("dL/dw1 = %g,  dL/db1 = %g", d[["w1"]], d[["b1"]]), cex = 1.7, col = orange, font = 2) }
}


# Backpropagation in Base R ---------------------------------------------------

nn_grad <- function(w, X, y, act = tanh, slope = function(z) 1 - z^2) {
  Z <- act(X %*% t(w$W1) + rep(w$b1, each = nrow(X)))   # forward: rows = observations
  yhat <- drop(Z %*% w$W2) + w$b2
  g <- 2 * (yhat - y) / nrow(X)                         # backward
  D <- outer(g, w$W2) * slope(Z)
  list(W1 = t(D) %*% X, b1 = colSums(D), W2 = drop(t(Z) %*% g), b2 = sum(g),
       loss = mean((yhat - y)^2))
}

set.seed(4750); X <- matrix(rnorm(60), 20, 3); y <- rnorm(20); h <- 1e-5
w <- list(W1 = matrix(rnorm(12), 4, 3), b1 = rnorm(4), W2 = rnorm(4), b2 = 0)
up <- down <- w; up$W1[2, 3] <- w$W1[2, 3] + h; down$W1[2, 3] <- w$W1[2, 3] - h
c(backprop = nn_grad(w, X, y)$W1[2, 3],
  numerical = (nn_grad(up, X, y)$loss - nn_grad(down, X, y)$loss) / (2 * h))


# The Training Loop -----------------------------------------------------------

nn_fit <- function(X, y, hidden = 10, step = 0.1, epochs = 1000, seed = 4750, ...) {
  set.seed(seed)
  w <- list(W1 = matrix(rnorm(hidden * ncol(X)), hidden), b1 = rnorm(hidden),
            W2 = rnorm(hidden, sd = 1 / sqrt(hidden)), b2 = 0)
  loss <- numeric(epochs)
  for (e in 1:epochs) {
    G <- nn_grad(w, X, y, ...); loss[e] <- G$loss
    for (k in names(w)) w[[k]] <- w[[k]] - step * G[[k]]     # gradient descent
  }
  c(w, list(loss = loss))
}


# A Linear Network Finds the Logo ---------------------------------------------

X <- scale(as.matrix(mu.logo[, -1])); y <- mu.logo$Y; H <- 10
b.lm <- coef(lm(y ~ X))
set.seed(4750); w <- list(W1 = matrix(rnorm(H * 5), H), b1 = rnorm(H), W2 = rnorm(H, sd = 1 / sqrt(H)), b2 = 0)
frames <- c(0, 1, 2, 5, 10, 20, 50, 100, 200, 400, 800, 1200, 2000); par(mfrow = c(1, 2)); e <- 0
for (f in frames) {
  while (e < f) { G <- nn_grad(w, X, y, act = identity, slope = function(z) 1); for (k in names(w)) w[[k]] <- w[[k]] - 0.02 * G[[k]]; e <- e + 1 }
  b <- c(w$b2 + sum(w$W2 * w$b1), drop(w$W2 %*% w$W1)); yhat <- b[1] + drop(X %*% b[-1])
  par(mar = c(5, 5, 4.6, 1)); plot(yhat, y - yhat, pch = 20, cex = 0.45, col = navy, xlab = "network output", ylab = "residual", cex.lab = 1.6, cex.axis = 1.4)
  title(if (f == 0) "Random weights" else if (f <= 5) "The loss falls fast" else if (f <= 100) "The logo appears, blurred" else if (f < 1200) "The logo gets sharper" else "Least squares reached", cex.main = 1.9, line = 2.3); mtext(sprintf("epoch %d, loss %.4f", f, mean((y - yhat)^2)), line = .6, cex = 1.5)
  plot(0:5, b.lm, pch = 1, cex = 4, lwd = 3, col = navy, ylim = c(-1.1, 2.1), xaxt = "n", xlab = "", ylab = "coefficient", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.7, main = "circles: lm(),  dots: network")
  axis(1, 0:5, c("b*", paste0("X", 1:5)), cex.axis = 1.6); abline(h = 0, col = "grey70"); points(0:5, b, pch = 19, cex = 2.2, col = orange)
}


# A Curve That No Line Can Fit ------------------------------------------------

set.seed(4750)
x <- sort(runif(200, -3, 3))
y <- sin(2 * x) + 0.3 * x +
  rnorm(200, sd = 0.2)
fit <- nn_fit(cbind(x), y, hidden = 10,
              epochs = 4000)
c(line = mean(resid(lm(y ~ x))^2),
  network = fit$loss[4000])

par(mar = c(5, 5, 1, 1))
plot(x, y, pch = 21, bg = sky, col = navy, cex = 1.6, cex.lab = 1.7, cex.axis = 1.5)
abline(lm(y ~ x), lwd = 5, col = "grey55"); lines(x, sin(2 * x) + .3 * x, lwd = 4, lty = 2, col = navy)
legend("topleft", c("true curve", "regression line"), lwd = 4, lty = c(2, 1), col = c(navy, "grey55"), bty = "n", cex = 1.6)


# Watching the Network Learn --------------------------------------------------

frames <- c(0, 2, 5, 10, 20, 40, 80, 150, 300, 600, 1000, 1500, 2000, 3000, 4000)
say <- c("Random start", rep("Only the trend", 3), rep("A bend near x = -1", 2), rep("A second bend near x = 1", 3), rep("The left end turns down", 2), rep("The bend near x = 2.3", 4)); names(say) <- frames
predict_w <- function(w, x) drop(tanh(cbind(x) %*% t(w$W1) + rep(w$b1, each = length(x))) %*% w$W2) + w$b2
g <- seq(-3, 3, length.out = 300); par(mfrow = c(1, 2))
for (f in frames) {
  w <- nn_fit(cbind(x), y, hidden = 10, epochs = max(f, 1), step = if (f == 0) 0 else 0.1)
  par(mar = c(5, 5, 3.5, 1)); plot(x, y, pch = 20, cex = 1.2, col = "#00336655", ylim = c(-2.2, 2.2), cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.7, main = say[as.character(f)])
  lines(g, predict_w(w, g), lwd = 6, col = orange)
  plot(fit$loss, type = "l", log = "xy", lwd = 4, col = "grey75", xlab = "epoch", ylab = "training loss", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.7, ylim = c(.033, 3.4), main = sprintf("Epoch %d: loss = %.3f", f, fit$loss[max(f, 1)]))
  points(max(f, 1), fit$loss[max(f, 1)], pch = 21, cex = 3, bg = orange, col = navy, lwd = 2); abline(h = .04, lty = 2, lwd = 3, col = navy)
}


# Where Does the Curve Come From? ---------------------------------------------

R <- sapply(1:10, function(j) fit$W2[j] * tanh(fit$W1[j, 1] * g + fit$b1[j])); pal <- c(navy, orange, pink, "#2a7f3f", gold, "#6a4c93", "#16a5f5", "grey50", "#8c564b", "black")
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
matplot(g, R, type = "l", lty = 1, lwd = 5, col = pal, xlab = "x", ylab = "", main = "10 hidden units, each a soft step", cex.main = 1.8, cex.axis = 1.4, cex.lab = 1.6)
plot(x, y, pch = 20, col = "#00336655", ylab = "", main = "their sum plus the bias: the fitted curve", cex.main = 1.8, cex.axis = 1.4, cex.lab = 1.6); lines(g, rowSums(R) + fit$b2, lwd = 6, col = orange)


# Neural Network Packages in R ------------------------------------------------

library(nnet); set.seed(4750)
small <- nnet(cbind(x), y, size = 10, linout = TRUE, maxit = 500, trace = FALSE)
c(parameters = length(small$wts), mse = small$value / length(y))     # the curve again

# (not run on the slide)
# net <- neuralnet::neuralnet(Y ~ X1 + X2 + X3 + X4 + X5, data = mu.logo,
#               hidden = c(10, 10), act.fct = function(x) x)     # the logo again
# plot(net); plot(net$net.result[[1]], mu.logo$Y - net$net.result[[1]])


# Into the Package: CompStat 0.0.27 -------------------------------------------

# (not run on the slide)
# # remotes::install_github("mmadoliat/CompStat@main")
# library(CompStat)
# fit <- nn_fit(scale(cars$speed), cars$dist / 10, hidden = 3, epochs = 2000)
# plot(fit$loss, type = "l", log = "y")
# nn_predict(fit, scale(cars$speed)[1:5, , drop = FALSE])

