# MATH 4750 / MSSC 5750 Computational Statistics: Interactive Apps with Shiny
# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/17-shiny.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
library(shiny)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 17: Interactive Apps with Shiny -------------------------------------

navy <- "#003366"; gold <- "#FFCC00"; sky <- "#A7D5E8"; orange <- "#e36414"


# How Smooth Is Too Smooth? ---------------------------------------------------

par(mar = c(5, 5, 2.5, 1))
hist(faithful$eruptions, breaks = 20, probability = TRUE, col = sky, border = "white", xlab = "eruption duration (minutes)",
     main = "bandwidth adjustment = 1", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.5)
lines(density(faithful$eruptions), lwd = 4, col = navy)


# The Structure of an App -----------------------------------------------------

par(mar = c(0, 0, 0, 0)); plot(NULL, xlim = c(0, 10), ylim = c(0, 5.2), axes = FALSE, xlab = "", ylab = "")
rect(.1, .5, 3.7, 4.7, col = sky, border = navy, lwd = 3); rect(6.3, .5, 9.9, 4.7, col = gold, border = navy, lwd = 3)
text(1.9, 4.2, "Browser", cex = 2, font = 2, col = navy); text(8.1, 4.2, "R session", cex = 2, font = 2, col = navy)
text(1.9, 2.4, "ui\n\nsliders, buttons,\nplaces for output", cex = 1.6); text(8.1, 2.4, "server\n\nyour R code", cex = 1.6)
arrows(3.8, 3.3, 6.2, 3.3, lwd = 4, col = orange, length = .15); text(5, 3.65, "input$n", cex = 1.6, col = orange, font = 2)
arrows(6.2, 1.6, 3.8, 1.6, lwd = 4, col = orange, length = .15); text(5, 1.95, "output$hist", cex = 1.6, col = orange, font = 2)


# The Same Computation Without Shiny ------------------------------------------

humps <- function(adjust) {
  y <- density(faithful$eruptions, adjust = adjust)$y
  sum(diff(sign(diff(y))) == -2)                    # number of local maxima
}
adj <- c(0.4, 1, 2, 2.6)
setNames(sapply(adj, humps), adj)

par(mfrow = c(1, 4), mar = c(4.5, 1, 3, 1))
for (a in adj) {
  hist(faithful$eruptions, probability = TRUE, breaks = 20, col = "grey88", border = "white", yaxt = "n", ylab = "",
       main = paste("adjust =", a), xlab = "minutes", cex.lab = 1.7, cex.axis = 1.5, cex.main = 1.9)
  lines(density(faithful$eruptions, adjust = a), col = navy, lwd = 4)
}

grid <- seq(1, 6, 0.05); merge.at <- grid[which(sapply(grid, humps) == 1)[1]]


# Testing the Server Without a Browser ----------------------------------------

testServer("apps/geyser", {
  session$setInputs(n_breaks = "20", individual_obs = FALSE, density = FALSE,
                    bw_adjust = 1)
  first <- output$main_plot$src                       # the picture as text
  session$setInputs(bw_adjust = 3)
  cat("box off, slider moved: new plot?", !identical(first, output$main_plot$src), "\n")
  session$setInputs(density = TRUE)
  second <- output$main_plot$src
  session$setInputs(bw_adjust = 1)
  cat("box on,  slider moved: new plot?", !identical(second, output$main_plot$src), "\n")
})


# Two Outputs, Two Samples ----------------------------------------------------

set.seed(4750)

server.bug <- function(input, output, session) {
  output$title <- renderText(mean(rnorm(input$n)))
  output$mean  <- renderText(mean(rnorm(input$n)))
}
testServer(server.bug, {
  session$setInputs(n = 50)
  cat("in the title:", output$title, "   below the plot:", output$mean)
})


# One reactive(), One Sample --------------------------------------------------

set.seed(4750)

server.ok <- function(input, output, session) {
  x <- reactive({
    message("rnorm() runs")
    rnorm(input$n)
  })
  output$title <- renderText(mean(x()))          # call it like a function
  output$mean  <- renderText(mean(x()))
}

testServer(server.ok, {
  session$setInputs(n = 50)
  cat("in the title:", output$title, "   below the plot:", output$mean, "\n")
})


# The Reactive Graph, Step by Step --------------------------------------------

trace <- data.frame(node = character(), what = character(), from = character())
note <- function(node, what, from = "") trace[nrow(trace) + 1, ] <<- list(node, what, from)
begin <- function(node) { note(node, "run"); shiny:::getCurrentContext()$onInvalidate(function() note(node, "stale")) }
app <- function(input, output, session) {          # the "simulate" app with a logbook
  x <- reactive({ begin("x"); note("x", "read", "n"); v <- rnorm(input$n); note("x", "done"); v })
  output$hist <- renderText({ begin("hist"); note("hist", "read", "x"); v <- x(); note("hist", "read", "bins"); input$bins; note("hist", "done"); length(v) })
  output$mean <- renderText({ begin("mean"); note("mean", "read", "x"); v <- x(); note("mean", "done"); mean(v) })
}
testServer(app, { note("user", "start"); session$setInputs(n = 50, bins = 10); note("user", "bins"); session$setInputs(bins = 20)
  note("user", "n"); session$setInputs(n = 200); note("user", "end"); trace.done <<- trace })
trace <- trace.done[seq_len(which(trace.done$what == "end") - 1), ]
# x() itself is marked first and then tells its readers; its logbook entry is only written last
i <- tail(which(trace$what == "stale"), 3); trace[i, ] <- trace[i[order(trace$node[i] != "x")], ]
pos <- list(n = c(1.5, 3.3), bins = c(1.5, 1), x = c(5.6, 3.3), hist = c(10, 3.3), mean = c(10, 1))
lab <- c(n = "input$n", bins = "input$bins", x = "x()", hist = "output$hist", mean = "output$mean")
state <- c(n = "ok", bins = "ok", x = "none", hist = "none", mean = "none"); val <- c(n = 50, bins = 10); edges <- list(); runs <- 0
followed <- c(trace$what[-1] == "done" & trace$node[-1] == trace$node[-nrow(trace)], FALSE)       # "read" and "done" in one frame
for (s in seq_len(nrow(trace))) {
  a <- trace$node[s]; w <- trace$what[s]; f <- trace$from[s]; hot <- a; new <- NULL
  if (w == "done" && a != "x" && followed[s - 1]) next
  if (w == "start") msg <- "The app starts: no output has a value yet"
  if (w == "bins") { val["bins"] <- 20; hot <- "bins"; msg <- "The user moves the slider for the bins" }
  if (w == "n") { val["n"] <- 200; hot <- "n"; msg <- "The user moves the slider for the sample size" }
  if (w == "run") { state[a] <- "run"; msg <- if (a == "x") "x() has no valid value, so its code runs" else paste(lab[a], "needs a value: its code runs") }
  if (w == "read") { new <- c(f, a); edges[[paste(f, a)]] <- new
    msg <- if (f != "x") sprintf("%s reads %s: Shiny records the arrow", lab[a], lab[f]) else if (state["x"] == "ok")
      sprintf("%s asks for x(): the stored value is still valid, no new rnorm()", lab[a]) else sprintf("%s asks for x(), which is not ready", lab[a])
    if (a != "x" && followed[s]) state[a] <- "ok" }
  if (w == "done") { state[a] <- "ok"; runs <- runs + (a == "x"); msg <- if (a == "x") "rnorm() is done: x() keeps its value" else paste(lab[a], "is ready") }
  if (w == "stale") { state[a] <- "stale"; edges <- edges[!vapply(edges, function(e) e[2] == a, NA)]
    msg <- paste(lab[a], "is out of date: the arrows that lead to it are deleted") }
  par(mar = c(0, 0, 3, 0)); plot(NULL, xlim = c(0, 11.6), ylim = c(-.1, 4.1), axes = FALSE, xlab = "", ylab = "", main = msg, cex.main = 1.7, col.main = navy)
  for (e in edges) { p <- pos[[e[1]]]; q <- pos[[e[2]]]; h <- identical(e, new)
    x0 <- p[1] + 1.45; x1 <- q[1] - 1.5; arrows(x0, p[2], x1, q[2] + if (e[1] == "bins") -.25 else 0, lwd = if (h) 6 else 3, col = if (h) orange else "grey45", length = .16) }
  for (k in names(pos)) { p <- pos[[k]]
    rect(p[1] - 1.4, p[2] - .5, p[1] + 1.4, p[2] + .5, col = c(ok = sky, run = gold, stale = "grey92", none = "white")[state[k]],
         border = if (k == hot) orange else navy, lwd = if (k == hot) 5 else 2, lty = if (state[k] %in% c("stale", "none")) 2 else 1)
    text(p[1], p[2] + if (k %in% names(val)) .14 else 0, lab[k], cex = 1.7, font = 2, col = if (state[k] == "stale") "grey50" else "black")
    if (k %in% names(val)) text(p[1], p[2] - .27, val[k], cex = 1.5) }
  text(5.6, .75, sprintf("rnorm() has run %d time%s", runs, if (runs == 1) "" else "s"), cex = 1.6, col = navy)
  legend("bottom", c("value is valid", "running", "out of date"), fill = c(sky, gold, "grey92"), horiz = TRUE, bty = "n", cex = 1.4)
}


# A Button for Expensive Code -------------------------------------------------

set.seed(4750)
testServer("apps/bootstrap", {
  session$setInputs(stat = "mean", B = 1000, go = 0); cat("start:            ", output$se, "\n")
  session$setInputs(B = 200); cat("slider at 200:    ", output$se, "\n")
  session$setInputs(go = 1); cat("after the click:  ", output$se, "\n")
})


# in the server; the plot now uses x() ----------------------------------------

testServer("apps/geyser-plus", {
  session$setInputs(variable = "eruptions", n_breaks = "20", individual_obs = FALSE, density = FALSE, bw_adjust = 1)
  cat("eruptions: ", output$summary, "\n"); session$setInputs(variable = "waiting"); cat("waiting:   ", output$summary, "\n")
})


# Step 1: The Computations, Without Shiny -------------------------------------

knn_pred <- function(train_x, train_y, test_x, k) {
  train_x <- scale(as.matrix(train_x))
  test_x <- scale(as.matrix(test_x), attr(train_x, "scaled:center"),
                  attr(train_x, "scaled:scale"))         # scale of the TRAINING data
  ids <- matrix(apply(test_x, 1, function(x0) {
    order(colSums((t(train_x) - x0)^2))[seq_len(k)]
  }), nrow = k)                                         # column j: neighbors of point j
  list(preds = colMeans(matrix(train_y[ids], nrow = k)), ids = ids)
}

make_split <- function(data, prop = 0.8) {
  idx <- sample(nrow(data), size = floor(prop * nrow(data)))
  list(train = data[idx, ], test = data[-idx, ])
}
set.seed(4750); sp <- make_split(mtcars); v <- c("wt", "qsec")
p <- knn_pred(sp$train[, v], sp$train$mpg, sp$test[, v], k = 5)
c(cars = nrow(sp$test), test.mse = mean((sp$test$mpg - p$preds)^2))


# What the Slider Should Teach ------------------------------------------------

set.seed(4750); ks <- 1:20
err <- replicate(200, { sp <- make_split(mtcars); tr <- sp$train; te <- sp$test
  sapply(ks, function(k) c(mean((tr$mpg - knn_pred(tr[, v], tr$mpg, tr[, v], k)$preds)^2), mean((te$mpg - knn_pred(tr[, v], tr$mpg, te[, v], k)$preds)^2))) })
m <- apply(err, 1:2, mean); best <- which.min(m[2, ])
par(mar = c(5, 5, 1, 1))
plot(ks, m[2, ], type = "b", pch = 19, lwd = 3, cex = 1.6, col = navy, ylim = range(0, m), xlab = "number of neighbors k", ylab = "average MSE", cex.lab = 1.5, cex.axis = 1.4)
lines(ks, m[1, ], type = "b", pch = 21, bg = gold, lwd = 3, cex = 1.6, col = orange); abline(v = best, lty = 2, lwd = 2, col = "grey50")
legend("topleft", c("test data", "training data"), col = c(navy, orange), pch = 19, lwd = 3, cex = 1.5, bty = "n")


# Into the Package: CompStat 0.0.17 -------------------------------------------

# (not run on the slide)
# # remotes::install_github("mmadoliat/CompStat@main")
# library(CompStat)
# run_app()                                   # "geyser" "knn-explorer"
# run_app("knn-explorer")
# 
# # the source file, to copy and change
# system.file("shiny/geyser/app.R", package = "CompStat")

