# MATH 4750 / MSSC 5750 Computational Statistics: Developing an R Package
# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/19-rpkg.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 19: Developing an R Package -----------------------------------------

navy <- "#003366"; gold <- "#FFCC00"; sky <- "#A7D5E8"; orange <- "#e36414"
set.seed(4750)


# It Worked on My Laptop ------------------------------------------------------

se.cor <- function(B = 1000) {
  r <- replicate(B, cor(resample(law))[1, 2])      # bootstrap a correlation
  sd(r)
}
try(se.cor())


# library() or ::? ------------------------------------------------------------

status <- function(p) c(loaded = p %in% loadedNamespaces(),
                        attached = paste0("package:", p) %in% search())
b <- boot::boot(1:5, function(x, i) mean(x[i]), R = 99)     # use one function
status("boot")

library(boot)
status("boot")


# Step 1: A Folder and Two Files ----------------------------------------------

pkg <- file.path(tempdir(), "knnreg")
dir.create(file.path(pkg, "R"), recursive = TRUE)
dir.create(file.path(pkg, "tests", "testthat"), recursive = TRUE)
writeLines(c(
  "Package: knnreg",
  "Title: k-Nearest-Neighbor Regression",
  "Version: 0.0.1",
  "Authors@R: person('Math', 'Student', email = 'student@marquette.edu',",
  "    role = c('aut', 'cre'))",
  "Description: Predicts by the mean of the k nearest neighbors.",
  "License: GPL (>= 2)", "Encoding: UTF-8"), file.path(pkg, "DESCRIPTION"))

cat("Suggests: testthat (>= 3.0.0)\nConfig/testthat/edition: 3\n", file = file.path(pkg, "DESCRIPTION"), append = TRUE)
writeLines(c("library(testthat)", "library(knnreg)", 'test_check("knnreg")'), file.path(pkg, "tests", "testthat.R"))


# Step 2: The Code, with Comments for the Help Page ---------------------------

writeLines(r"---(
#' k-nearest-neighbor regression
#'
#' @param x A data frame of predictors.
#' @param y A numeric response vector.
#' @param k Number of neighbors.
#' @return An object of class "knnreg".
#' @export
knnreg <- function(x, y, k = 5) {
  structure(list(x = as.matrix(x), y = y,
                 k = k), class = "knnreg")
}
)---", con <- file(file.path(pkg, "R", "knnreg.R"), "w")); close(con)

writeLines(r"---(
#' @export
predict.knnreg <- function(object,
                           newdata, ...) {
  train <- t(scale(object$x))
  new <- scale(as.matrix(newdata))
  apply(new, 1, function(x0) {
    d <- colSums((train - x0)^2)
    id <- order(d)[1:object$k]
    mean(object$y[id])
  })
}
)---", con <- file(file.path(pkg, "R", "knnreg.R"), "a")); close(con)


# Step 3: Two Tests -----------------------------------------------------------

writeLines(r"---(
X <- mtcars[, c("wt", "qsec")]
test_that("with k = n we predict the mean", {
  fit <- knnreg(X, mtcars$mpg, k = 32)
  expect_equal(predict(fit, data.frame(wt = 3, qsec = 18)), mean(mtcars$mpg))
})
test_that("with k = 1 a training point predicts itself", {
  fit <- knnreg(X, mtcars$mpg, k = 1)
  expect_equal(predict(fit, X[8, ]), mtcars$mpg[8], ignore_attr = TRUE)
})
)---", con <- file(file.path(pkg, "tests", "testthat", "test-knnreg.R"), "w")); close(con)

rox <- function() suppressMessages(capture.output(roxygen2::roxygenise(pkg, load_code = "source"), type = "message"))
run.tests <- function() testthat::test_local(pkg, reporter = "silent", stop_on_failure = FALSE)
invisible(rox()); ns1 <- readLines(file.path(pkg, "NAMESPACE"))
test1 <- run.tests()

show.tests <- function(r) { d <- as.data.frame(r)[, c("test", "passed", "failed")]; names(d)[1] <- "test "; print(d, right = FALSE, row.names = FALSE) }
show.tests(test1)
fail1 <- strsplit(test1[[2]]$results[[1]]$message, "\n")[[1]]
cat("\nsecond test:", paste(trimws(gsub("`", "", fail1[3:4])), collapse = "   "), "\n")


# From a Failing Test to an Installed Package ---------------------------------

src <- file.path(pkg, "R", "knnreg.R"); bad <- "new <- scale(as.matrix(newdata))"
good <- c("new <- scale(as.matrix(newdata), colMeans(object$x),", "               apply(object$x, 2, sd))")
edit <- function(from, to) { x <- paste(readLines(src), collapse = "\n"); stopifnot(grepl(from, x, fixed = TRUE)); writeLines(sub(from, to, x, fixed = TRUE), src) }
R.cmd <- function(...) system2(file.path(R.home("bin"), "R"), c("CMD", ...), stdout = TRUE, stderr = TRUE)
edit(bad, paste0(good[1], "\n", good[2])); test2 <- run.tests()
owd <- setwd(tempdir()); R.cmd("build", "knnreg"); tarball <- "knnreg_0.0.1.tar.gz"
check1 <- R.cmd("check", "--no-manual", "--no-tests", "--no-examples", tarball)
edit("#' @export\npredict.knnreg", "#' @importFrom stats sd\n#' @export\npredict.knnreg"); rox(); ns2 <- readLines(file.path(pkg, "NAMESPACE")); test3 <- run.tests()
R.cmd("build", "knnreg"); check2 <- R.cmd("check", "--no-manual", tarball)
lib <- file.path(tempdir(), "lib"); dir.create(lib, showWarnings = FALSE); inst <- R.cmd("INSTALL", shQuote(paste0("--library=", lib)), tarball); setwd(owd)
stopifnot(any(grepl("Status: 1 NOTE", check1)), any(grepl("Status: OK", check2)), any(grepl("DONE", inst)), sum(as.data.frame(test3)$failed) == 0)
invisible(loadNamespace("knnreg", lib.loc = lib)); X <- mtcars[, c("wt", "qsec")]
pred8 <- unname(predict(knnreg::knnreg(X, mtcars$mpg, k = 1), X[8, ])); stopifnot(all.equal(pred8, mtcars$mpg[8]))

tl <- function(r) { d <- as.data.frame(r); sprintf("%s  %s", ifelse(d$failed > 0, "FAIL", "pass"), d$test) }
n.check <- sum(grepl("^\\* checking", check2)); note1 <- grep("no visible", check1, value = TRUE)[1]
ns.show <- function(x) x[nzchar(x) & !grepl("^#", x)]
stage <- c("edit R/", "document()", "test()", "check()", "install()")
steps <- list(                                            # state of the five stages, title, real output
  list(c(2, 0, 0, 0, 0), "The code is written", c("R/knnreg.R", "tests/testthat/test-knnreg.R")),
  list(c(1, 2, 0, 0, 0), "document(): comments become NAMESPACE and help pages", c("NAMESPACE:", ns.show(ns1), "man/knnreg.Rd")),
  list(c(1, 1, 2, 0, 0), "test(): run what should be true", tl(test1)[1]),
  list(c(1, 1, 3, 0, 0), "One test FAILS: a wrong number, and R gave no error", c(tl(test1), fail1[3:4])),
  list(c(2, 0, 0, 0, 0), "Back to the editor: the new data use their own mean and sd", c("- new <- scale(as.matrix(newdata))")),
  list(c(2, 0, 0, 0, 0), "Repair: use the mean and sd of the training data", c("- new <- scale(as.matrix(newdata))", paste("+", good))),
  list(c(1, 1, 2, 0, 0), "test() again: both tests pass", tl(test2)),
  list(c(1, 1, 1, 2, 0), sprintf("check(): R looks at the whole package, %d checks", n.check), grep("^\\* checking (if this is a source|whether package .* can be inst|S3 generic|for missing doc|examples).* OK$", check2, value = TRUE)),
  list(c(1, 1, 1, 3, 0), "check() finds something that our tests did not see", c("Status: 1 NOTE", note1)),
  list(c(2, 0, 0, 0, 0), "Back to the editor: say where sd() comes from", c("+ #' @importFrom stats sd", "  #' @export", "  predict.knnreg <- function(object, newdata, ...) {")),
  list(c(1, 2, 0, 0, 0), "document(): NAMESPACE has a new line", ns.show(ns2)),
  list(c(1, 1, 2, 0, 0), "test(): did the change break anything? No", tl(test3)),
  list(c(1, 1, 1, 2, 0), "check() again: nothing to complain about", grep("^Status", check2, value = TRUE)),
  list(c(1, 1, 1, 1, 2), "install(): the package goes into the library", grep("DONE", inst, value = TRUE)),
  list(c(1, 1, 1, 1, 1), "Ready: library(knnreg) works in every script", c("> library(knnreg)", "> predict(knnreg(X, mtcars$mpg, k = 1), X[8, ])", format(pred8))))
for (s in steps) {
  par(mar = c(0, 0, 3, 0)); plot(NULL, xlim = c(0, 15), ylim = c(-.3, 5.6), axes = FALSE, xlab = "", ylab = "", main = s[[2]], cex.main = 1.75, col.main = if (3 %in% s[[1]]) orange else navy)
  for (i in 1:5) { x0 <- 3 * i - 2.9; st <- s[[1]][i]
    rect(x0, 4.1, x0 + 2.4, 5.3, col = c("white", sky, gold, orange)[st + 1], border = navy, lwd = if (st >= 2) 5 else 2, lty = if (st == 0) 2 else 1)
    text(x0 + 1.2, 4.7, stage[i], cex = 1.6, font = if (st >= 2) 2 else 1, col = if (st == 0) "grey50" else if (st == 3) "white" else "black")
    if (i < 5) arrows(x0 + 2.45, 4.7, x0 + 2.95, 4.7, lwd = 3, col = "grey40", length = .1) }
  if (s[[1]][1] == 2 && !identical(s, steps[[1]])) { j <- if (identical(s[[2]], steps[[10]][[2]])) 4 else 3
    segments(3 * j - 1.7, 4.05, 3 * j - 1.7, 3.75, lwd = 4, col = orange); segments(3 * j - 1.7, 3.75, 1.3, 3.75, lwd = 4, col = orange); arrows(1.3, 3.75, 1.3, 4.05, lwd = 4, col = orange, length = .12) }
  rect(.1, -.2, 14.5, 3.45, col = "grey96", border = "grey70")
  for (k in seq_along(s[[3]])) { tx <- s[[3]][k]
    text(.4, 3.05 - .62 * (k - 1), tx, adj = 0, cex = 1.5, family = "mono", col = if (grepl("^(FAIL|- |Status: 1|.actual)", tx)) orange else if (grepl("^\\+", tx)) "#00703C" else "black", font = if (grepl("^(FAIL|Status)", tx)) 2 else 1) }
}


# R CMD check knnreg_0.0.1.tar.gz ---------------------------------------------

.libPaths(c(lib, .libPaths())); library(knnreg)

fit <- knnreg(mtcars[, c("wt", "qsec")], mtcars$mpg, k = 5)
predict(fit, data.frame(wt = 3.5, qsec = 17))          # one new car
list.files(system.file(package = "knnreg"))


# Checking the Activity -------------------------------------------------------

#' Bootstrap SE of the median
#' @param x A numeric vector.
#' @param B Number of replicates.
#' @return The standard error.
#' @examples se_median(faithful$waiting)
#' @export
se_median <- function(x, B = 1000) {
  stopifnot(is.numeric(x), length(x) > 1)
  sd(replicate(B, median(
    sample(x, replace = TRUE))))
}

set.seed(4750); right <- se_median; body.txt <- paste(deparse(body(se_median)), collapse = "\n")
wrong <- function(x, B = 1000) { stopifnot(is.numeric(x), length(x) > 1); sd(replicate(B, median(sample(x, replace = TRUE)))) / sqrt(B) }
ok <- function(e) if (tryCatch({ force(e); TRUE }, error = function(err) FALSE)) "pass" else "FAIL"
one <- function(se_median) { x <- c(5, 8, 10, 14, 20, 45)
  c("constant data give 0" = ok(testthat::expect_equal(se_median(rep(3, 9)), 0)),
    "known value" = ok(testthat::expect_equal(se_median(x, B = 5000), 6.13, tolerance = 0.1)),
    "text is an error" = ok(testthat::expect_error(se_median("a")))) }
print(rbind("correct function" = one(right), "sabotaged function" = one(wrong)), quote = FALSE)


# Into the Package: CompStat 0.0.19 -------------------------------------------

# (not run on the slide)
# # remotes::install_github("mmadoliat/CompStat@main")
# library(CompStat)
# ?iron
# boot_se(law, function(d) cor(d[, 1], d[, 2]))$se      # no more typing of data
# boot_se(patch, function(d) mean(d$y) / mean(d$z))[c("estimate", "bias", "se")]

