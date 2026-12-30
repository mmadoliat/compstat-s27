# MATH 4750 / MSSC 5750 Computational Statistics: Object-Oriented<br>Programming in R
# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/18-oop.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 18: Object-Oriented Programming in R --------------------------------

library(R6)
library(S7)
navy <- "#003366"; gold <- "#FFCC00"; sky <- "#A7D5E8"; orange <- "#e36414"


# Welcome Back: Four Quick Questions ------------------------------------------

x <- c(1, 2, 3)
y <- x
y[1] <- 99


# One Function, Three Pictures ------------------------------------------------

par(mfrow = c(1, 3), mar = c(5, 5, 3, 1), cex.lab = 1.7, cex.axis = 1.5, cex.main = 1.7, pch = 19, col = navy)
fit <- lm(mpg ~ wt, data = mtcars)
plot(mtcars$wt)                    # a numeric vector
plot(iris$Species, col = sky)      # a factor
plot(lm(mpg ~ wt, data = mtcars), which = 1)     # a fitted model

length(methods("plot"))


# Base Types and Objects with a Class -----------------------------------------

f <- factor(c("low", "high", "low"))
c(is.object(1:3), is.object(f))
typeof(f)
attributes(f)


# An S3 Object Is a Base Type with a Class ------------------------------------

obj <- list(x = 1:3, y = c(2, 4, 6))
class(obj) <- "my_class"                        # that is all
inherits(obj, "my_class")

fit <- lm(log(mpg) ~ log(disp), data = mtcars)
class(fit) <- "Date"                            # turn a regression into a date?
try(print(fit))


# Three Functions for a Good S3 Class -----------------------------------------

new_knnreg <- function(x, y, k) {
  stopifnot(is.matrix(x), is.numeric(y), is.integer(k))
  structure(
    list(x = x, y = y, k = k, center = colMeans(x), scale = apply(x, 2, sd)),
    class = "knnreg")
}


# The Validator and the Helper ------------------------------------------------

validate_knnreg <- function(obj) {
  n <- nrow(obj$x)
  if (n != length(obj$y)) stop("`x` and `y` need the same number of rows", call. = FALSE)
  if (obj$k < 1 || obj$k > n) stop("`k` must be between 1 and n", call. = FALSE)
  obj                                              # return the object
}
knnreg <- function(x, y, k = 5) {
  validate_knnreg(new_knnreg(as.matrix(x), as.numeric(y), as.integer(k)))
}

X <- mtcars[, c("wt", "qsec")]
fit <- knnreg(X, mtcars$mpg, k = 5)
try(knnreg(X, mtcars$mpg, k = 100))


# A Generic Does Almost Nothing -----------------------------------------------

print

sloop::s3_dispatch(print(ordered("low")))


# Methods for knnreg: print() and predict() -----------------------------------

print.knnreg <- function(x, ...) {
  cat("k-NN regression with k =", x$k, "on n =", nrow(x$x), "observations\n")
  invisible(x)
}
predict.knnreg <- function(object, newdata = object$x, k = object$k, ...) {
  train <- t(scale(object$x, object$center, object$scale))
  new <- scale(as.matrix(newdata), object$center, object$scale)
  apply(new, 1, function(x0) mean(object$y[order(colSums((train - x0)^2))[1:k]]))
}

fit                                                # calls print(fit)
predict(fit, newdata = data.frame(wt = c(2, 3.5), qsec = c(20, 17)))


# Methods for knnreg: summary() and plot() ------------------------------------

summary.knnreg <- function(object, ...) {
  y <- object$y; e <- y - predict(object)
  c(k = object$k, rmse = sqrt(mean(e^2)),
    r2 = 1 - sum(e^2) / sum((y - mean(y))^2))
}
plot.knnreg <- function(x, ...) {
  plot(predict(x), x$y, xlab = "fitted",
       ylab = "observed", ...)
  abline(0, 1, lty = 2)
}
summary(fit)
plot(fit, pch = 19, main = "k = 5")

par(mar = c(5, 5, 3, 1)); plot(fit, pch = 19, main = "k = 5", col = navy, cex = 1.8, cex.lab = 1.6, cex.axis = 1.5, cex.main = 1.7)


# A New Generic: cv_error() ---------------------------------------------------

cv_error <- function(object, ...)
  UseMethod("cv_error")          # the generic
cv_error.knnreg <- function(object, ks, ...) {
  n <- nrow(object$x)
  sapply(ks, function(k) mean(sapply(1:n,
    function(i) {                # leave out i
      f <- knnreg(object$x[-i, ], object$y[-i], k)
      new <- object$x[i, , drop = FALSE]
      (object$y[i] - predict(f, new))^2
    })))
}

ks <- 1:15; cv <- cv_error(fit, ks); par(mar = c(5, 5, 1, 1))
plot(ks, cv, type = "b", pch = 19, lwd = 3, col = navy, cex = 1.6, xlab = "k", ylab = "LOOCV error", cex.lab = 1.6, cex.axis = 1.4)
points(which.min(cv), min(cv), cex = 3.4, lwd = 4, col = orange)


# Inheritance: A Weighted Version ---------------------------------------------

wknnreg <- function(x, y, k = 5) {
  obj <- knnreg(x, y, k)
  class(obj) <- c("wknnreg", class(obj))           # the new class comes first
  obj
}
print.wknnreg <- function(x, ...) {
  cat("distance-weighted ")
  NextMethod()                                     # continue with print.knnreg
}
wfit <- wknnreg(X, mtcars$mpg, k = 5)
wfit


# Method Dispatch, Step by Step -----------------------------------------------

search_steps <- function(generic, obj) {           # the search of UseMethod(), with a record
  steps <- list(); cls <- c(class(obj), "default"); found <- FALSE
  for (i in seq_along(cls)) {
    ok <- !is.null(getS3method(generic, cls[i], optional = TRUE))
    steps[[length(steps) + 1]] <- list(i = i, what = if (ok) "found" else "missing")
    if (ok) { steps[[length(steps) + 1]] <- list(i = i, what = "run")
      body.text <- deparse(getS3method(generic, cls[i])); if (!any(grepl("NextMethod", body.text))) break
      steps[[length(steps) + 1]] <- list(i = i, what = "next") }
  }
  steps
}
result <- list(print = c("distance-weighted ", "k-NN regression with k = 5 on n = 32 observations"),
               predict = sprintf("%s ...", paste(sprintf("%.2f", predict(wfit)[1:5]), collapse = "  ")), coef = "NULL")
stopifnot(identical(paste0(result$print, collapse = ""), capture.output(print(wfit))), is.null(coef(wfit)))
draw_d <- function(g, state, msg, out, arrow = 0) {
  cls <- c(class(wfit), "default"); y <- c(3.1, 2.1, 1.1)
  par(mar = c(0, 0, 3, 0)); plot(NULL, xlim = c(0, 13), ylim = c(-.35, 4.1), axes = FALSE, xlab = "", ylab = "", main = msg, cex.main = 1.7, col.main = navy)
  text(.1, 3.85, "class(wfit)", adj = 0, cex = 1.6, font = 2, col = navy); text(4.1, 3.85, sprintf("methods of %s()", g), adj = 0, cex = 1.6, font = 2, col = navy)
  text(9.1, 3.85, "status", adj = 0, cex = 1.6, font = 2, col = navy)
  for (i in 1:3) {
    rect(.1, y[i] - .38, 3.2, y[i] + .38, col = if (i < 3) sky else "white", border = navy, lwd = 2, lty = if (i < 3) 1 else 2)
    text(1.65, y[i], if (i < 3) sprintf('"%s"', cls[i]) else "(default)", cex = 1.55)
    rect(4.1, y[i] - .38, 8.6, y[i] + .38, col = c(wait = "white", missing = "grey88", found = "white", run = gold, done = "#FFF3C4")[state[i]],
         border = if (state[i] %in% c("found", "run")) orange else navy, lwd = if (state[i] %in% c("found", "run")) 5 else 2)
    text(6.35, y[i], sprintf("%s.%s()", g, cls[i]), cex = 1.55, font = if (state[i] == "run") 2 else 1, col = if (state[i] == "missing") "grey55" else "black")
    text(9.1, y[i], c(wait = "", missing = "does not exist", found = "exists", run = "RUNS", done = "has started")[state[i]], adj = 0, cex = 1.6, font = 2, col = if (state[i] == "missing") "grey50" else orange)
  }
  if (arrow > 0) { arrows(12.2, y[arrow], 12.2, y[arrow + 1], lwd = 5, col = orange, length = .15); text(12, mean(y[arrow + 0:1]), "NextMethod()", adj = 1, cex = 1.5, col = orange, font = 2) }
  text(.1, -.05, paste0("output:  ", out), adj = 0, cex = 1.55, family = "mono")
}
for (g in c("print", "predict", "coef")) {
  state <- rep("wait", 3); out <- ""; nrun <- 0; nm <- c(class(wfit), "default")
  draw_d(g, state, sprintf("The call %s(wfit): start with the first class", g), out)
  for (s in search_steps(g, wfit)) {
    if (s$what == "next") { state[s$i] <- "done"; draw_d(g, state, "NextMethod(): continue the search one class further", out, arrow = s$i); next }
    state[s$i] <- s$what; m <- sprintf("%s.%s()", g, nm[s$i])
    if (s$what == "run") { nrun <- nrun + 1; out <- paste0(out, result[[g]][nrun]) }
    draw_d(g, state, switch(s$what, missing = sprintf("There is no %s: go on to the next class", m), found = sprintf("%s exists: the search stops here", m), run = sprintf("%s runs", m)), out)
  }
}


# Override One Method, Keep the Rest ------------------------------------------

predict.wknnreg <- function(object, newdata = object$x, k = object$k, ...) {
  train <- t(scale(object$x, object$center, object$scale))
  new <- scale(as.matrix(newdata), object$center, object$scale)
  apply(new, 1, function(x0) {
    d <- sqrt(colSums((train - x0)^2)); id <- order(d)[1:k]
    weighted.mean(object$y[id], w = 1 / (d[id] + 0.01))
  })
}
sapply(list(knnreg = fit, wknnreg = wfit), predict, data.frame(wt = 3.5, qsec = 17))
rbind(knnreg = summary(fit), wknnreg = summary(wfit))


# Checking the Activity -------------------------------------------------------

mc_result <- function(draws) {
  stopifnot(is.numeric(draws), length(draws) > 1)
  structure(list(draws = draws, est = mean(draws),
    se = sd(draws) / sqrt(length(draws))),
    class = "mc_result")
}
print.mc_result <- function(x, ...) {
  ci <- x$est + c(-1.96, 1.96) * x$se
  cat("est", x$est, " se", x$se, " CI", ci, "\n")
  invisible(x)
}

plot.mc_result <- function(x, ...) {
  m <- seq_along(x$draws)
  plot(m, cumsum(x$draws) / m,
       type = "l", ...)
  abline(h = x$est, lty = 2)
}

par(mar = c(4.5, 5, 1, 1), cex.lab = 1.5, cex.axis = 1.4)
set.seed(4750); r <- mc_result(exp(-runif(10000)))
plot(r, ylab = "running mean", ylim = c(0.61, 0.66), lwd = 3, col = navy)

set.seed(4750); r <- mc_result(exp(-runif(10000))); r


# S4: Classes with Slots ------------------------------------------------------

setClass("KNNReg",
  slots = c(x = "matrix", y = "numeric", k = "integer"),
  validity = function(object) {
    if (nrow(object@x) != length(object@y)) return("x and y have different sizes")
    if (object@k < 1L) return("k must be positive")
    TRUE
  })
m4 <- new("KNNReg", x = as.matrix(X), y = mtcars$mpg, k = 5L)
m4@k                                                # a slot, with @ and not $
try(new("KNNReg", x = as.matrix(X), y = 1:3, k = 1L))


# S4: Generics, Methods, Two Arguments ----------------------------------------

setGeneric("rmse", function(object) standardGeneric("rmse"))
setMethod("rmse", "KNNReg", function(object)
  sqrt(mean((object@y - predict(knnreg(object@x, object@y, object@k)))^2)))

setGeneric("compare", function(a, b) standardGeneric("compare"))
setMethod("compare", c("KNNReg", "KNNReg"), function(a, b) rmse(a) - rmse(b))
setMethod("compare", c("KNNReg", "numeric"), function(a, b) rmse(a) - b)

m1 <- new("KNNReg", x = as.matrix(X), y = mtcars$mpg, k = 1L)
c(with.model = compare(m4, m1), with.number = compare(m4, sd(mtcars$mpg)))


# R6: Methods Live in the Object ----------------------------------------------

Accumulator <- R6Class("Accumulator",
  public = list(
    sum = 0,
    add = function(x = 1) {
      self$sum <- self$sum + x
      invisible(self)         # allows chaining
    }))
a <- Accumulator$new()
a$add(4)
a$add(10)$add(10)$sum


# Copy or Same Object? --------------------------------------------------------

address <- function(x) paste0("...", substring(rlang::obj_address(x), nchar(rlang::obj_address(x)) - 4))
snap <- function(env) { v <- intersect(c("a", "b", "c"), ls(env)); lapply(setNames(v, v), function(n) { o <- get(n, env); list(id = address(o), sum = o$sum) }) }
frames <- list(); add <- function(left, right, msg) { eval(parse(text = left), L); eval(parse(text = right), R)
  frames[[length(frames) + 1]] <<- list(left = snap(L), right = snap(R), lc = left, rc = right, msg = msg) }
L <- new.env(); R <- new.env()
add("a <- list(sum = 24)", "a <- Accumulator$new()$add(24)", "One name, one object, on both sides")
add("b <- a", "b <- a", "A second name: nothing is copied yet, on either side")
add("b$sum <- b$sum + 100", "b$add(100)", "Now we change b: the list is copied, the R6 object is not")
add("a$sum", "a$sum", "The list a is unchanged. The R6 object a has changed too!")
add("c <- a", "c <- a$clone()", "For an independent R6 object, ask for a copy with clone()")
add("c$sum <- c$sum + 1", "c$add(1)", "Now both sides behave in the same way")
side <- function(sn, code, x0, title) {
  text(x0 + 3, 4.55, title, cex = 1.75, font = 2, col = navy); text(x0 + 3, 4, code, cex = 1.55, family = "mono", col = orange, font = 2)
  ids <- unique(vapply(sn, `[[`, "", "id")); yo <- 3.05 - (seq_along(ids) - 1) * 1.2
  for (k in seq_along(ids)) { s <- sn[[which(vapply(sn, `[[`, "", "id") == ids[k])[1]]]$sum
    rect(x0 + 2.9, yo[k] - .45, x0 + 6, yo[k] + .45, col = gold, border = navy, lwd = 2); text(x0 + 4.45, yo[k] + .15, paste("sum =", s), cex = 1.6, font = 2); text(x0 + 4.45, yo[k] - .24, ids[k], cex = 1.2, family = "mono") }
  yn <- 3.05 - (seq_along(sn) - 1) * 1.2
  for (n in seq_along(sn)) { rect(x0, yn[n] - .3, x0 + .8, yn[n] + .3, col = sky, border = navy, lwd = 2); text(x0 + .4, yn[n], names(sn)[n], cex = 1.7, font = 2)
    arrows(x0 + .9, yn[n], x0 + 2.8, yo[match(sn[[n]]$id, ids)], lwd = 3, col = "grey40", length = .13) }
}
for (f in frames) for (half in 1:2) {
  if (half == 1 && length(f$left) == 1) next                       # first frame: no "before" picture needed
  if (half == 1) { f.now <- prev; f.now$msg <- paste("Next step, left:", f$lc, "  right:", f$rc); f.now$lc <- f$lc; f.now$rc <- f$rc } else f.now <- f
  par(mar = c(0, 0, 3, 0)); plot(NULL, xlim = c(-.2, 14), ylim = c(-.1, 4.8), axes = FALSE, xlab = "", ylab = "", main = f.now$msg, cex.main = 1.65, col.main = navy)
  segments(6.9, 0, 6.9, 4.7, col = "grey70", lwd = 2, lty = 2); side(f.now$left, f.now$lc, 0, "list (S3, S4): copy on modify"); side(f.now$right, f.now$rc, 7.6, "R6: reference")
  if (half == 2) prev <- f
}


# An Online Learner in R6: Mean and Variance in Batches -----------------------

RunningMoments <- R6Class("RunningMoments",
  private = list(n = 0, m = 0, ss = 0),                          # the state
  active = list(mean = function() private$m,
                var = function() private$ss / (private$n - 1)),
  public = list(update = function(x) {
    for (xi in x) {
      private$n <- private$n + 1; d <- xi - private$m
      private$m <- private$m + d / private$n
      private$ss <- private$ss + d * (xi - private$m)
    }
    invisible(self) }))

set.seed(4750); x <- rnorm(1000, mean = 10); s <- RunningMoments$new()
s$update(x[1:400])$update(x[401:1000])               # two batches
rbind(online = c(mean = s$mean, var = s$var), all.data = c(mean(x), var(x)))


# S7: The New System ----------------------------------------------------------

Interval <- new_class("Interval",
  properties = list(lower = class_double, upper = class_double),
  validator = function(self) if (self@lower > self@upper) "@lower is above @upper")
width <- new_generic("width", "x")
method(width, Interval) <- function(x) x@upper - x@lower
ci <- Interval(lower = 0.6, upper = 0.7)
width(ci)
try(ci@upper <- 0.5)


# Into the Package: CompStat 0.0.18 -------------------------------------------

# (not run on the slide)
# # remotes::install_github("mmadoliat/CompStat@main")
# library(CompStat)
# fit <- knnreg(faithful["waiting"], faithful$eruptions, k = 20)
# predict(fit, data.frame(waiting = c(50, 80)))
# summary(fit)
# methods(class = "knnreg")

