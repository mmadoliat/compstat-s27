# MATH 4750 / MSSC 5750 Computational Statistics: Introduction to<br>Statistical Computing
# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/01-intro.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
library(patchwork)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 1: Introduction to Statistical Computing ----------------------------

navy <- "#003366"; gold <- "#FFCC00"; sky <- "#A7D5E8"; orange <- "#e36414"; pink <- "#F26BAA"
theme_set(theme_bw(base_size = 22))
# exact P(longest run >= m) in n fair flips: count the sequences whose runs are all shorter than m
p_run_exact <- function(n, m) {
  a <- c(1, numeric(n))
  for (i in 1:n) a[i + 1] <- sum(a[max(1, i - m + 2):i])
  1 - 2 * a[n + 1] / 2^n
}
p100 <- p_run_exact(100, 6)
draw_flips <- function(x, per_row = 25, show = length(x), labels = TRUE) {
  n <- length(x); row <- (seq_len(n) - 1) %/% per_row; col <- (seq_len(n) - 1) %% per_row
  par(mar = c(0, 0, 0, 0))
  plot(NULL, xlim = c(0, per_row), ylim = c(max(row) + 1.05, -0.05), axes = FALSE, xlab = "", ylab = "", xaxs = "i")
  known <- seq_len(n) <= show
  rect(col + .06, row + .08, col + .94, row + .92, border = NA,
       col = ifelse(!known, "grey90", ifelse(x == 1, gold, navy)))
  text(col + .5, row + .5, ifelse(known, ifelse(x == 1, "H", "T"), "?"), cex = 1.5, font = 2,
       col = ifelse(!known, "grey60", ifelse(x == 1, "black", "white")))
}


# Six in a Row? ---------------------------------------------------------------

set.seed(4752)
draw_flips(rbinom(100, 1, 0.5), show = 25)


# Let the Computer Flip the Coins ---------------------------------------------

set.seed(4750)
hit <- replicate(10000, {
  x <- sample(0:1, size = 100, replace = TRUE)       # 100 flips, 1 = heads, 0 = tails
  max(rle(x)$lengths) >= 6                           # TRUE if six or more in a row
})
mean(hit)                                            # proportion of TRUE


# A Map of the Semester -------------------------------------------------------

grp <- c(1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 4, 5, 5, 5, 4, 6, 6, 6, 6, 6, 7, 7, 7, 7)
gc <- c(navy, orange, pink, gold, "#6a4c93", "#0b76b3", "grey30")
top <- data.frame(x = c(3, 8, 13, 22.6, 27.4), g = c(1, 2, 3, 6, 7),
  h = c("Estimate", "Generate and group", "Simulate", "Compute", "Program and learn"),
  s = c("R, probability review,\nMOM, MLE, Bayes,\nregression, lasso", "random variables,\nclustering,\nvisualization",
        "Monte Carlo integration,\nvariance reduction,\nconfidence levels, tests", "density estimation,\nroots, optimization,\nEM algorithm",
        "fast R code,\nneural networks"))
par(mar = c(0, 0, 0, 0)); plot(NULL, xlim = c(.4, 29.6), ylim = c(-2.7, 4), axes = FALSE, xlab = "", ylab = "")
rect(1:29 - .46, 0, 1:29 + .46, 1, col = gc[grp], border = NA)
text(1:29, .5, 1:29, col = ifelse(grp == 4 | grp == 3, "black", "white"), cex = 1.5, font = 2)
text(top$x, 3.7, top$h, cex = 1.75, font = 2, col = gc[top$g]); text(top$x, 3.25, top$s, cex = 1.4, adj = c(.5, 1))
segments(c(16, 20), 0, c(16, 20), -.6, lwd = 2); segments(16, -.6, 20, -.6, lwd = 2)
text(13.4, -1.05, "Resample", cex = 1.75, font = 2, adj = c(.5, 1)); text(13.4, -1.75, "bootstrap, jackknife", cex = 1.4, adj = c(.5, 1)); segments(16, -.6, 14.2, -.95, lwd = 2)
segments(18, 0, 18, -.5, lwd = 2, col = gc[5]); segments(18, -.7, 19.6, -.95, lwd = 2, col = gc[5])
text(20.8, -1.05, "Build software", cex = 1.75, font = 2, adj = c(.5, 1), col = gc[5]); text(20.8, -1.75, "Shiny apps, object-oriented R,\nR packages", cex = 1.4, adj = c(.5, 1))


# A Week in This Class --------------------------------------------------------

grade <- c("Participation" = 10, "Group project" = 30, "Homework" = 30, "Quizzes" = 30)
stopifnot(sum(grade) == 100)
par(mar = c(1, 10.5, 3, 1))
b <- barplot(grade, horiz = TRUE, las = 1, border = NA, xlim = c(0, 36), axes = FALSE, col = c("grey75", gold, sky, navy),
             cex.names = 1.7, main = "Percent of the grade (no exams)", cex.main = 1.6)
text(grade, b, paste0(grade, "%"), cex = 1.7, font = 2, pos = 4)


# Your Toolbox ----------------------------------------------------------------

# (not run on the slide)
# install.packages("remotes")
# remotes::install_github(
#   "mmadoliat/CompStat@main")


# Ingredient 1: A Vector of Flips ---------------------------------------------

set.seed(4750)
x <- sample(0:1, size = 20, replace = TRUE)      # 20 flips, 1 = heads, 0 = tails
x
x == 1                                           # compares every element at once
c(heads = sum(x == 1), proportion = mean(x == 1))
which(x == 1)                                    # positions of the heads


# Ingredient 2: Runs (Example 1.6) --------------------------------------------

r <- rle(x); e <- cumsum(r$lengths); par(mar = c(0, 0, 0, 0))
plot(NULL, xlim = c(0, 20), ylim = c(0, 1.75), axes = FALSE, xlab = "", ylab = "", xaxs = "i")
rect(0:19 + .05, 0, 1:20 - .05, .9, border = NA, col = ifelse(x == 1, gold, navy))
text(1:20 - .5, .45, x, cex = 1.7, font = 2, col = ifelse(x == 1, "black", "white"))
segments(e - r$lengths + .12, 1.08, e - .12, 1.08, lwd = 4, col = orange); text(e - r$lengths / 2, 1.45, r$lengths, cex = 1.7, font = 2, col = orange)

r <- rle(x)
str(r)                       # what is inside?
max(r$lengths)               # the longest run


# Ingredient 3: Functions (Example 1.1) ---------------------------------------

sumdice <- function(n, sides = 6) {              # sides has a default value
  if (sides < 1) return(0)
  k <- sample(1:sides, size = n, replace = TRUE)
  return(sum(k))
}
set.seed(4750)
c(sumdice(2), sumdice(n = 5, sides = 4), sumdice(100) / 100)

longest_run <- function(n = 100, p = 0.5) {
  x <- rbinom(n, size = 1, prob = p)             # n flips with P(heads) = p
  max(rle(x)$lengths)                            # the last value is returned
}
c(longest_run(), longest_run(), longest_run(n = 1000))


# Repeat It: Loop, replicate(), or Vector -------------------------------------

R <- 10000
L <- numeric(R)          # storage first
set.seed(4750)
for (i in 1:R) {
  L[i] <- longest_run(100)
}
mean(L >= 6)

set.seed(4750)
L2 <- replicate(R, longest_run(100))
mean(L2 >= 6)
identical(L, as.numeric(L2))

n <- 200000
system.time({ s <- 0; for (i in 1:n) s <- s + sample(1:6, 1); s / n })      # loop
system.time(mean(sample(1:6, n, replace = TRUE)))                           # vectorized


# Look at It: Base R and ggplot2 (Example 1.11) -------------------------------

barplot(table(L) / R, col = "#FFCC00",
  xlab = "longest run", cex.lab = 1.5,
  cex.axis = 1.3, cex.names = 1.3)

df <- data.frame(L = factor(L))
ggplot(df, aes(L)) + xlab("longest run") +
  geom_bar(fill = "#A7D5E8") 


# Checking the Activity: 50 Real Flips ----------------------------------------

set.seed(4751)
real <- replicate(10000, longest_run(50))
runs <- replicate(10000,
  length(rle(rbinom(50, 1, .5))$lengths))
c(P.at.most.3 = mean(real <= 3),
  P.at.least.5 = mean(real >= 5))
c(mean = mean(runs), sd = sd(runs))

par(mar = c(5, 5, 3, 1)); tb <- table(factor(pmin(real, 12), levels = 2:12)) / length(real)
barplot(tb, col = ifelse(2:12 <= 3, orange, gold), names.arg = c(2:11, "12+"), xlab = "longest run in 50 flips", ylab = "proportion",
        main = "10,000 real rows (orange: 3 or less)", cex.lab = 1.5, cex.axis = 1.3, cex.names = 1.3, cex.main = 1.5)


# How Many Repetitions Are Enough? --------------------------------------------

set.seed(4751); R.max <- 10000
hits <- replicate(6, replicate(R.max, longest_run(100) >= 6))
prop <- apply(hits, 2, cumsum) / seq_len(R.max)
at <- exp(seq(log(2), log(R.max), length.out = 200)); se <- sqrt(p100 * (1 - p100) / at)
for (r in c(5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000)) {
  par(mar = c(5, 5, 3.5, 1))
  plot(NULL, xlim = c(1, R.max), ylim = c(0.35, 1.02), log = "x", xaxt = "n", xlab = "number of trials R (log scale)", ylab = "proportion of TRUE",
       cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.6,
       main = sprintf("After %s trials the six answers are between %.3f and %.3f", format(r, big.mark = ","), min(prop[r, ]), max(prop[r, ])))
  axis(1, 10^(0:4), c("1", "10", "100", "1,000", "10,000"), cex.axis = 1.4)
  polygon(c(at, rev(at)), c(p100 - 2 * se, rev(pmin(p100 + 2 * se, 1))), col = "grey92", border = NA)
  abline(h = p100, lwd = 3, lty = 2, col = "grey40")
  matlines(seq_len(r), prop[seq_len(r), , drop = FALSE], lty = 1, lwd = 3, col = c(navy, orange, pink, "#0b76b3", "#6a4c93", gold))
  points(rep(r, 6), prop[r, ], pch = 21, cex = 1.8, bg = c(navy, orange, pink, "#0b76b3", "#6a4c93", gold))
}


# The Standard Error of a Simulated Probability -------------------------------

set.seed(4750)
mc_prob <- function(trial, R = 10000) {        # trial() returns TRUE or FALSE
  p_hat <- mean(replicate(R, trial()))
  c(estimate = p_hat, se = sqrt(p_hat * (1 - p_hat) / R))
}
rbind(run.of.six = mc_prob(function() longest_run(100) >= 6),
      what = mc_prob(function() any(duplicated(sample(1:365, 25, replace = TRUE)))))


# Example 1.2: A Data Frame ---------------------------------------------------

head(iris, 2)                        # 150 flowers (rows), 5 variables (columns)
mean(iris$Sepal.Width)               # one column; also iris[[2]] or iris[, 2]
iris[iris$Petal.Length > 6.6, c("Petal.Length", "Species")]
aggregate(iris[, 1:4], by = list(Species = iris$Species), FUN = mean)


# Examples 1.9 and 1.13: Compare Groups ---------------------------------------

boxplot(Sepal.Length ~ Species, iris,
  ylab = "Sepal Length", boxwex = .4,
  cex.lab = 1.5, cex.axis = 1.4)

ggplot(iris, aes(Species, Sepal.Length)) +
  geom_violin(fill = "#A7D5E8") +
  geom_boxplot(width = 0.1)


# Into the Package: CompStat 0.0.1 --------------------------------------------

# (not run on the slide)
# # remotes::install_github("mmadoliat/CompStat@main")
# library(CompStat)
# ?mc_prob
# set.seed(4750)
# out <- mc_prob(function() any(sample(1:6, 4, replace = TRUE) == 6))
# out$estimate
# plot(cumsum(out$trials) / seq_along(out$trials), type = "l")


# Reference: Numbers and Vectors ----------------------------------------------

c(7 %/% 2, 7 %% 2, exp(1), log(100, base = 10), choose(10, 3), factorial(5))
seq(0, 1, by = 0.25); rep(c("a", "b"), times = 3)
v <- c(height = 1.80, weight = 82, age = 23)     # names are allowed
v[-1]                                            # everything except the first
(1:6) + c(10, 20)                                # the shorter vector is recycled
c(sqrt(2)^2 == 2, isTRUE(all.equal(sqrt(2)^2, 2)))


# Reference: Matrices and Arrays (Examples 1.3 - 1.5) -------------------------

A <- matrix(1:8, nrow = 2, ncol = 4)
A               # filled by column
dim(A)
A[2, ]          # row 2
A %*% t(A)      # matrix product

x <- array(1:24, c(3, 4, 2))
x[2, 3, 2]
dim(iris3)   # flower, variable, species
apply(iris3, c(2, 3), mean)


# Reference: Lists and Names (Examples 1.7 - 1.8) -----------------------------

set.seed(4750)
w <- wilcox.test(rnorm(10), rnorm(10, mean = 2))      # a test returns a list
names(w)
w$p.value                                             # one component by name ...
w[["statistic"]]                                      # ... or with double brackets
a <- matrix(round(runif(4), 2), 2, 2)
dimnames(a) <- list(c("first", "second"), c("x", "y"))      # row names, column names
a["second", "y"]


# Reference: Decisions, Loops, and the apply Family ---------------------------

for (v in c(-2, 0, 3)) {
  if (v < 0) {
    cat(v, "is negative\n")
  } else if (v == 0) {
    cat(v, "is zero\n")
  } else {
    cat(v, "is positive\n")
  }
}

m <- matrix(1:6, nrow = 2)
apply(m, 1, max)              # rows
apply(m, 2, sum)              # columns
sapply(1:5, function(k) k^2)  # a vector
sapply(iris[, 1:3], median)   # a list
tapply(iris$Sepal.Width, iris$Species, sd)


# Reference: More Graphics (Examples 1.10, 1.12, 1.14) ------------------------

ggplot(iris, aes(Sepal.Length,
    Sepal.Width, color = Species,
    shape = Species)) +
  geom_point(size = 2.5)

ggplot(mpg, aes(displ, hwy)) +
  geom_point() +
  facet_wrap(~ class)     # one panel per class


# Reference: Data Files (Examples 1.15 - 1.17) --------------------------------

dates <- c("3/27/1995", "4/3/1995", "4/10/1995", "4/18/1995")
prices <- c(11.1, 7.9, 1.9, 7.3)
d <- data.frame(dates = dates, prices = prices)
filename <- file.path(tempdir(), "temp.csv")      # or a file in your project
write.table(d, file = filename, sep = ",", row.names = FALSE)
d2 <- read.csv(filename)
d2$dates <- as.Date(d2$dates, format = "%m/%d/%Y")     # text to dates
str(d2)

