# MATH 4750 / MSSC 5750 Computational Statistics: Probability Review
# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/00-review.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Probability Review ----------------------------------------------------------

navy <- "#003366"; gold <- "#FFCC00"; sky <- "#A7D5E8"; orange <- "#e36414"; pink <- "#F26BAA"; grey <- "#E0E0E0"


# Two Branches of Statistics --------------------------------------------------

par(mar = c(0, 0, 0, 0)); plot(NULL, xlim = c(0, 11), ylim = c(0, 6), axes = FALSE, xlab = "", ylab = "", asp = 1)
symbols(3, 3, circles = 2.8, inches = FALSE, add = TRUE, bg = sky, fg = navy, lwd = 2); symbols(9.2, 3, circles = 1.6, inches = FALSE, add = TRUE, bg = gold, fg = navy, lwd = 2)
arrows(6, 3.6, 7.4, 3.6, lwd = 4, length = 0.15, col = navy); text(6.7, 4.05, "sampling", cex = 1.6, col = navy); arrows(7.4, 2.4, 6, 2.4, lwd = 4, length = 0.15, col = orange); text(6.7, 1.9, "inference", cex = 1.6, col = orange)
text(3, 3.2, "Population\nparameters\n\u03bc, \u03c3, p", cex = 2); text(9.2, 3.1, "Sample\nstatistics", cex = 1.8)


# Parameters and Statistics ---------------------------------------------------

set.seed(4750)
population <- rgamma(1e5, shape = 2, rate = 0.5)       # a "population"
c(mu = mean(population), sigma = sd(population))
replicate(5, mean(sample(population, 30)))             # five samples, five means


# Counting --------------------------------------------------------------------

factorial(11) / (factorial(4) * factorial(4) * factorial(2))    # 4 I, 4 S, 2 P, 1 M


# Sample Spaces and Events ----------------------------------------------------

S <- expand.grid(red = 1:6, green = 1:6)
nrow(S)
A <- S$red + S$green == 7      # sum is 7
B <- S$red == 6                # red is 6
c(A = mean(A), B = mean(B),
  both = mean(A & B),
  either = mean(A | B))

par(mar = c(5, 5, 3, 1)); plot(S, pch = 21, bg = ifelse(A, gold, "grey88"), col = navy, cex = 5, lwd = 2, asp = 1, main = "Gold: the sum is 7", cex.main = 1.8, cex.lab = 1.7, cex.axis = 1.5, xlim = c(.6, 6.4), ylim = c(.6, 6.4))
rect(5.55, .55, 6.45, 6.45, border = orange, lwd = 5); text(5.15, 6.4, "B", cex = 2, col = orange, font = 2)


# Basic Rules -----------------------------------------------------------------

c(left = mean(A | B), right = mean(A) + mean(B) - mean(A & B))


# Conditional Probability and Bayes' Rule -------------------------------------

prior <- 0.02; sens <- 0.95; false.pos <- 0.10
prior * sens / (prior * sens + (1 - prior) * false.pos)


# Why Is the Answer So Small? -------------------------------------------------

g <- expand.grid(y = 1:20, x = 1:50); sick <- seq_len(1000) <= 20
set.seed(4750); pos <- logical(1000); pos[1:19] <- TRUE; pos[20 + sample(980, 98)] <- TRUE; ord <- order(!pos, !sick)
draw <- function(main, bg, col = "grey60", cex = 1.75, xy = g, lab = NULL) { par(mar = c(1, 1, 3.6, 1)); plot(xy$x, 21 - xy$y, pch = 21, bg = bg, col = col, cex = cex, axes = FALSE, xlab = "", ylab = "", main = main, cex.main = 1.8, xlim = c(0, 51), ylim = c(0, 21)) }
draw("1000 people", "white")
draw("2% are sick: 20 people (orange)", ifelse(sick, orange, "white"))
draw("The test finds 95% of the sick: 19 are positive (blue ring), 1 is missed", ifelse(sick, orange, "white"), ifelse(sick & pos, "blue", "grey60"), ifelse(sick & pos, 2.3, 1.75))
draw("But 10% of the 980 healthy people are positive too: 98 false alarms", ifelse(sick, orange, "white"), ifelse(pos, "blue", "grey60"), ifelse(pos, 2.3, 1.75))
draw("Your test is positive: you are one of the people with a blue ring", ifelse(!pos, "grey96", ifelse(sick, orange, "white")), ifelse(pos, "blue", "grey92"), ifelse(pos, 2.3, 1.75))
h <- g[seq_along(ord), ]; h$x[118:1000] <- h$x[118:1000] + 1; draw(sprintf("117 positive people, 19 of them are sick: 19 / 117 = %.3f", 19 / 117), ifelse(pos, ifelse(sick, orange, "white"), "grey96")[ord], ifelse(pos, "blue", "grey92")[ord], ifelse(pos, 2.3, 1.75)[ord], h)


# Discrete Random Variables ---------------------------------------------------

par(mfrow = c(1, 2), mar = c(4.5, 5, 3, 1)); x <- 0:10
plot(x, dbinom(x, 10, 0.3), type = "h", lwd = 9, col = navy, lend = 1, ylab = "f(x)", main = "pmf of Binomial(10, 0.3)", cex.main = 1.8, cex.lab = 1.6, cex.axis = 1.5)
plot(stepfun(x, c(0, pbinom(x, 10, 0.3))), verticals = FALSE, pch = 19, lwd = 4, col = navy, main = "cdf", ylab = "F(x)", xlab = "x", cex.main = 1.8, cex.lab = 1.6, cex.axis = 1.5)

c(dbinom(3, 10, 0.3), pbinom(3, 10, 0.3), sum(dbinom(0:3, 10, 0.3)))


# Continuous Random Variables -------------------------------------------------

integrate(dgamma, 1, 3, shape = 2)$value
# the same with the cdf:
pgamma(3, 2) - pgamma(1, 2)

par(mar = c(5, 5, 3, 1)); xx <- seq(0, 8, length.out = 400); plot(xx, dgamma(xx, 2, 1), type = "n", xlab = "x", ylab = "f(x)", main = "Gamma(2, 1): the area is P(1 < X < 3)", cex.main = 1.7, cex.lab = 1.7, cex.axis = 1.5)
z <- seq(1, 3, length.out = 100); polygon(c(1, z, 3), c(0, dgamma(z, 2, 1), 0), col = gold, border = NA); lines(xx, dgamma(xx, 2, 1), lwd = 6, col = navy); text(2, .1, sprintf("%.3f", diff(pgamma(c(1, 3), 2, 1))), cex = 2.2, font = 2)


# Joint, Marginal, and Conditional Distributions ------------------------------

X <- S$red; Y <- pmax(S$red, S$green)
joint <- table(X, Y); joint    # out of 36

round(rbind(marginal.X = rowSums(joint) / 36, given.Y.is.6 = joint[, 6] / 11), 3)


# Expected Value and Variance -------------------------------------------------

x <- 0:10; f <- dbinom(x, 10, 0.3)
EX <- sum(x * f); EX2 <- sum(x^2 * f)
c(EX = EX, VarX = EX2 - EX^2, theory = 10 * 0.3 * 0.7)
integrate(function(x) x^2 * dexp(x, 2), 0, Inf)$value - 0.5^2     # Var of Exp(rate 2)


# Chebyshev's Theorem and the MGF ---------------------------------------------

set.seed(4750); x <- rexp(1e5, 1)                 # mu = sigma = 1
k <- c(1.5, 2, 3)
P <- rbind(observed = sapply(k, function(k) mean(abs(x - 1) < k)), bound = 1 - 1 / k^2)
colnames(P) <- paste("k =", k); round(P, 3)


# Covariance and Linear Combinations ------------------------------------------

set.seed(2027)
x <- rnorm(1e5)
cor(x, x^2)                                       # x^2 depends on x, but no correlation
z <- 0.6 * x + rnorm(1e5, sd = 0.8)               # Var(z) = 1, Cov(x, z) = 0.6
c(simulated = var(2 * x - 3 * z), theory = 4 + 9 - 12 * 0.6)


# Conditional Expectation -----------------------------------------------------

set.seed(4750)
N <- rpois(1e5, 10); X <- rbinom(1e5, size = N, prob = 0.3)
c(mean = mean(X), var = var(X))


# Seeing the Families ---------------------------------------------------------

par(mfrow = c(1, 3), mar = c(5, 5, 3, 1)); pal <- c(navy, orange, gold, pink)
sh <- function(x, D, main, leg, pos, ...) { matplot(x, D, type = "l", lty = 1, lwd = 5, col = pal, xlab = "x", ylab = "density", main = main, cex.main = 2, cex.lab = 1.8, cex.axis = 1.5, ...); legend(pos, leg, col = pal[seq_along(leg)], lwd = 5, bty = "n", cex = 1.7) }
x <- seq(-5, 5, length.out = 400); sh(x, cbind(dnorm(x), dt(x, 3), dcauchy(x)), "same center, different tails", c("N(0, 1)", "t, 3 df", "Cauchy"), "topright")
x <- seq(0, 10, length.out = 400); sh(x, sapply(1:4, function(r) dgamma(x, r, 1)), "Gamma(r, 1)", paste("r =", 1:4), "topright")
x <- seq(.005, .995, length.out = 400); sh(x, cbind(dbeta(x, 2, 5), dbeta(x, 5, 2), dbeta(x, .5, .5)), "Beta(a, b)", c("(2, 5)", "(5, 2)", "(0.5, 0.5)"), "top", ylim = c(0, 3.6))

2 * c(normal = pnorm(-5), t3 = pt(-5, 3), cauchy = pcauchy(-5))      # P(|X| > 5)


# From the cdf ----------------------------------------------------------------

# (not run on the slide)
# n <- 5; y <- replicate(1e4, max(runif(n)))
# hist(y, prob = TRUE, breaks = 40); curve(n * x^(n - 1), add = TRUE)

set.seed(4750); n <- 5; y <- replicate(1e4, max(runif(n))); par(mar = c(4.5, 5, 2.5, 1))
hist(y, prob = TRUE, breaks = 40, ylim = c(0, 5), col = gold, border = "white", main = "maximum of 5 uniforms", cex.main = 1.7, cex.lab = 1.6, cex.axis = 1.4); curve(n * x^(n - 1), add = TRUE, lwd = 5, col = navy)


# Change of Variables ---------------------------------------------------------

set.seed(4750); y <- -log(runif(1e5)); c(mean = mean(y), var = var(y))


# With the MGF ----------------------------------------------------------------

set.seed(4750); r <- 4; lambda <- 2; s <- colSums(matrix(rexp(r * 1e4, lambda), nrow = r)); par(mar = c(4.5, 5, 2.5, 1))
hist(s, prob = TRUE, breaks = 50, col = sky, border = "white", main = "sum of 4 Exponential(2) values and the Gamma(4, 2) density", xlab = "s", cex.main = 1.7, cex.lab = 1.6, cex.axis = 1.4); curve(dgamma(x, shape = r, rate = lambda), add = TRUE, lwd = 5, col = orange)

