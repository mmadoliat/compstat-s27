# MATH 4750 / MSSC 5750 Computational Statistics: Programming Topics
# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/26-programming.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 26: Programming Topics ----------------------------------------------

library(microbenchmark)
navy <- "#003366"; gold <- "#FFCC00"; sky <- "#A7D5E8"; orange <- "#e36414"; pink <- "#F26BAA"
rel <- function(mb) { s <- summary(mb, unit = "relative")[, c("expr", "lq", "median", "uq")]; s[, -1] <- signif(s[, -1], 3); s }


# Three Ways to Fill a Vector -------------------------------------------------

grow <- function(n) {
  v <- c()
  for (i in 1:n) v <- c(v, i^2)         # append one value
  v
}
prealloc <- function(n) {
  v <- numeric(n)                       # reserve the space first
  for (i in 1:n) v[i] <- i^2
  v
}
vectorized <- function(n) (1:n)^2       # no loop in R


# First Correct, Then Fast ----------------------------------------------------

c(all.equal(grow(1000), vectorized(1000)), all.equal(prealloc(1000), vectorized(1000)))
system.time(for (r in 1:20) grow(5000))


# Example 15.1: Benchmarking a Sequence ---------------------------------------

str(data.frame(s1 = 1:10, s2 = seq(1, 10, 1),
               s3 = seq.int(1, 10, 1)))

n <- 1000; mb <- microbenchmark(
  seq(1, n, 1), seq.int(1, n, 1), 1:n)
summary(mb, unit = "relative")[,
  c("expr", "lq", "median", "uq")]

print(autoplot(mb) + theme_bw(base_size = 22) + labs(title = NULL))


# Example 15.2: A Vector of Ones ----------------------------------------------

n <- 100
mb2 <- microbenchmark(
  numeric = numeric(n) + 1,
  rep     = rep(1, n),
  seq     = seq(from = 1, to = 1, length = n),
  ones    = matrix(1, nrow = n, ncol = 1),
  as.ones = as.matrix(rep(1, n)), times = 500)
summary(mb2, unit = "relative")[, c("expr", "lq", "median", "uq")]


# Example 15.3: Two Multivariate Normal Generators ----------------------------

library(MASS); library(mvtnorm)
n <- 100; d <- 30; N <- 500                      # sample size, dimension, iterations
set.seed(4750)
mu <- numeric(d); S <- cov(matrix(rnorm(n * d), n, d))
secs <- c(
  cov     = system.time(for (i in 1:N) cov(matrix(rnorm(n * d), n, d)))[["user.self"]],
  mvrnorm = system.time(for (i in 1:N) mvrnorm(n, mu, S))[["user.self"]],
  rmvnorm = system.time(for (i in 1:N) rmvnorm(n, mu, S))[["user.self"]])
rbind(seconds = secs, relative = secs / min(secs))


# What Happens in Memory ------------------------------------------------------

n <- 8
box <- function(x, y, lab, bg, bor = navy, tc = "black") { rect(x - .46, y - .4, x + .46, y + .4, col = bg, border = bor, lwd = 2); text(x, y, lab, cex = 1.35, col = tc) }
par(mfrow = c(1, 2))
for (i in 0:n) {
  par(mar = c(1, 1, 5, 1))
  plot(NULL, xlim = c(.4, n + .6), ylim = c(-n - .6, -.2), axes = FALSE, xlab = "", ylab = "", cex.main = 1.45,
       main = if (i == 0) "v <- c(v, i^2)\nno space reserved" else sprintf("v <- c(v, i^2), step %d: new block, copy %d, add 1\nwritten so far: %d", i, i - 1, i * (i + 1) / 2))
  for (r in seq_len(i)) for (k in 1:r) { now <- r == i; box(k, -r, k^2, if (!now) "white" else if (k == r) orange else sky, if (now) navy else "grey80", if (now) "black" else "grey75") }
  plot(NULL, xlim = c(.4, n + .6), ylim = c(-n - .6, -.2), axes = FALSE, xlab = "", ylab = "", cex.main = 1.45,
       main = if (i == 0) "v <- numeric(n)\none block of 8 is reserved" else sprintf("v[i] <- i^2, step %d: write 1 value\nwritten so far: %d", i, i))
  for (k in 1:n) box(k, -1, if (k <= i) k^2 else "", if (k == i) orange else if (k < i) gold else "white")
}
nn <- 2^(3:15); par(mar = c(5, 6, 5, 1))
plot(nn, nn * (nn + 1) / 2, log = "xy", type = "o", pch = 19, lwd = 4, cex = 1.6, col = orange, ylim = c(8, 1e9), xlab = "n", ylab = "values written", cex.lab = 1.5, cex.axis = 1.3, cex.main = 1.45, main = "Growing: n(n + 1)/2 values\npreallocated: n values")
lines(nn, nn, type = "o", pch = 19, lwd = 4, cex = 1.6, col = navy); legend("topleft", c("growing", "preallocated"), col = c(orange, navy), lwd = 4, pch = 19, cex = 1.4, bty = "n")
plot(nn, (nn + 1) / 2, log = "xy", type = "o", pch = 19, lwd = 4, cex = 1.6, col = pink, xlab = "n", ylab = "ratio", cex.lab = 1.5, cex.axis = 1.3, cex.main = 1.45, main = sprintf("Ratio (n + 1)/2\nfor n = 20,000: about %s", format(10000, big.mark = ",")))


# Growing Is Quadratic --------------------------------------------------------

sizes <- c(5000, 10000, 20000)
f <- list(grow = grow, prealloc = prealloc, vectorized = vectorized)
ms <- function(f, n) median(microbenchmark(f(n), times = 5)$time) / 1e6   # milliseconds
tab <- t(sapply(sizes, function(n) c(n = n, sapply(f, ms, n = n))))
signif(tab, 3)

MB <- function(f, n) as.numeric(bench::bench_memory(f(n))$mem_alloc) / 1e6    # megabytes
sapply(f, MB, n = 20000)


# Vectorize: One Call Instead of Many -----------------------------------------

m <- 20000; n <- 10                       # 20,000 means of 10 normal values
loop <- function() {
  out <- numeric(m)
  for (j in 1:m) out[j] <- mean(rnorm(n))
  out
}
at.once <- function() rowMeans(matrix(rnorm(m * n), nrow = m, byrow = TRUE))
set.seed(4750); a <- loop();  set.seed(4750); b <- at.once()
all.equal(a, b)                           # the same random numbers

summary(microbenchmark(loop(), at.once()), unit = "relative")[, c("expr", "median")]


# Example 15.4: Profiling With Rprof() ----------------------------------------

set.seed(4750); x <- rnorm(2000); y <- rnorm(2000)
prof <- tempfile()                                     # a file for the result
Rprof(prof, interval = 0.01)                           # start: look every 0.01 seconds
for (i in 1:5) dcor.xy <- energy::dcor(x, y)           # distance correlation
Rprof(NULL)                                            # stop
head(summaryRprof(prof)$by.self, 3)


# Checking the Activity: Amdahl's Law -----------------------------------------

amdahl <- function(p, s)
  1 / (1 - p + p / s)
p <- c(A = 36, B = 15, C = 6) / 60
s <- c(12, 5, 6)
speedup <- amdahl(p, s)
round(rbind(share = p, speedup,
  limit = amdahl(p, Inf),
  new.time = 60 / speedup), 2)

par(mfrow = c(1, 1), mar = c(5, 5, 1, 1))
ss <- 2^seq(0, 10, .1); P <- c(.95, .9, .6, .25); cl4 <- c(navy, pink, orange, gold)
plot(NULL, xlim = c(1, 1024), ylim = c(1, 20), log = "x", xlab = "s: how much faster the part is (or number of cores)", ylab = "speedup of the program", cex.lab = 1.4, cex.axis = 1.3)
for (k in 1:4) { lines(ss, amdahl(P[k], ss), lwd = 5, col = cl4[k]); abline(h = 1 / (1 - P[k]), lty = 3, col = cl4[k], lwd = 2) }
legend("topleft", paste0("p = ", P), col = cl4, lwd = 5, cex = 1.4, bg = "white")


# Example 15.6: Object Size ---------------------------------------------------

x <- matrix(rnorm(5000), 1000, 5)
DF <- as.data.frame(x)
c(matrix     = object.size(x),
  data.frame = object.size(DF))
listTwo <- list(x, x)
object.size(listTwo)
lobstr::obj_size(listTwo)

object.size(numeric(1e6))
object.size(1:1e6)
lobstr::obj_size(1:1e6)


# Examples 15.7 - 15.8: Are Two Objects Equal? --------------------------------

c(matrix = names(attributes(x)), data.frame = names(attributes(DF)))
x <- 1 - 10e-4
y <- x + 2
data.frame("==" = x == (y - 2), all.equal = all.equal(x, y - 2),
           difference = x - (y - 2), check.names = FALSE)
all.equal(1, 1.1)                                    # not FALSE, but a sentence!


# Finding Source Code (Examples 15.9 - 15.14) ---------------------------------

body(density)                          # Example 15.11: density is a generic function

methods(t.test)                        # Example 15.12: the functions behind it
args(boot:::perc.ci)                   # Example 15.13: a hidden function, three colons


# Compiled Code (Examples 15.15 - 15.16) --------------------------------------

sum
cumsum
tail(as.list(body(dist)), 1)[[1]]                # last line of the function dist()


# Example 15.18: A C++ Function in Your R Script ------------------------------

library(Rcpp)
cppFunction('double vecnorm(NumericVector v) {
  int d = v.size();                         // every variable has a type
  double s = 0.0;
  for (int i = 0; i < d; i++)               // the first element is v[0]
    s += v[i] * v[i];
  return sqrt(s);
}')
x <- matrix(1:20, nrow = 5, ncol = 4)
rbind(Cpp = apply(x, 2, vecnorm), R = sqrt(colSums(x^2)))


# When Does C++ Help? ---------------------------------------------------------

library(Rcpp)

wait.R <- function(z) {
  w <- numeric(length(z) + 1)
  for (i in seq_along(z))
    w[i + 1] <- max(0, w[i] + z[i])
  w
}

cppFunction('
NumericVector waitC(NumericVector z) {
  NumericVector w(z.size() + 1);
  for (int i = 0; i < z.size(); i++)
    w[i + 1] = std::max(0.0, w[i] + z[i]);
  return w;
}')

set.seed(4750); z <- rexp(1e5, 1 / 4) - rexp(1e5, 1 / 5)     # means: 4 and 5 minutes
all.equal(wait.R(z), waitC(z))
summary(microbenchmark(wait.R(z), waitC(z)), unit = "relative")[, c("expr", "median")]


# Example 15.20: Batting Averages in 1999 -------------------------------------

library(Lahman)
S <- subset(Batting, Batting$yearID == 1999, select = c("playerID", "AB", "H"))
AB <- as.vector(by(S$AB, S$playerID, FUN = sum))      # at bats: a player can have
H <- as.vector(by(S$H, S$playerID, FUN = sum))        # several teams in one year
S <- data.frame(playerID = unique(S$playerID), AB = AB, H = H, AVG = round(H / AB, 3))
S400 <- S[S$AB >= 400, ]                              # at least 400 at bats
o <- order(S400$AVG, decreasing = TRUE)
top <- S400[o, ][1:5, ]
merge(top, People[, c("playerID", "nameFirst", "nameLast")], sort = FALSE)


# Example 15.21: The Same Table, Much Faster ----------------------------------

use_by <- function(yr) {
  S <- Batting[Batting$yearID == yr, c("playerID", "AB", "H")]
  data.frame(playerID = unique(S$playerID), AB = as.vector(by(S$AB, S$playerID, sum)),
             H = as.vector(by(S$H, S$playerID, sum)))
}
use_rowsum <- function(yr) {
  S <- Batting[Batting$yearID == yr, c("playerID", "AB", "H")]
  tot <- rowsum(S[, c("AB", "H")], S$playerID)        # sums by group, compiled code
  data.frame(playerID = rownames(tot), AB = tot$AB, H = tot$H)
}
all.equal(use_by(1999), use_rowsum(1999))
mb <- microbenchmark(use_by(1999), use_rowsum(1999), times = 20)
summary(mb, unit = "relative")[, c("expr", "median")]


# Simulations on Several Cores ------------------------------------------------

library(parallel)                                     # comes with R
boot.median <- function(b, dat) median(sample(dat, replace = TRUE))
set.seed(4750); x <- rexp(200)
cl <- makeCluster(2)                                  # start two more R processes
clusterSetRNGStream(cl, iseed = 4750)                 # random numbers for the workers
r1 <- parSapply(cl, 1:5000, boot.median, dat = x)     # like sapply(), but on the cluster
clusterSetRNGStream(cl, iseed = 4750)
r2 <- parSapply(cl, 1:5000, boot.median, dat = x)
stopCluster(cl)                                       # do not forget this
data.frame(se.boot = sd(r1), same.again = identical(r1, r2))


# Why Four Cores Are Not Four Times Faster ------------------------------------

set.seed(4752); d <- round(runif(12, .6, 1.8), 2); start4 <- 1
end1 <- cumsum(d); one <- data.frame(core = 1, from = end1 - d, to = end1)
free <- rep(start4, 4); four <- NULL
for (k in 1:12) { j <- which.min(free); four <- rbind(four, data.frame(core = j, from = free[j], to = free[j] + d[k])); free[j] <- free[j] + d[k] }
T1 <- max(one$to); T4 <- max(four$to); times <- sort(unique(c(0, 1, 2, 3, 4, round(T4, 2), 7, 9, 11, 13, round(T1, 2)))); times <- times[times <= T1 + .01]
ypos <- c(5.4, 3.4, 2.5, 1.6, .7)
bar <- function(z, y, t, k) if (t > z$from) { to <- min(t, z$to); rect(z$from, y - .36, to, y + .36, col = if (t >= z$to - 1e-8) c(sky, gold)[k %% 2 + 1] else "white", border = navy, lwd = 3); if (to - z$from > .35) text((z$from + to) / 2, y, k, cex = 1.4) }
par(mfrow = c(1, 1), mar = c(5, 8, 3.5, 1))
for (t in times) {
  n1 <- sum(one$to <= t + 1e-8); n4 <- sum(four$to <= t + 1e-8)
  plot(NULL, xlim = c(0, T1), ylim = c(.2, 6), yaxt = "n", xlab = "seconds", ylab = "", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.5,
       main = if (t == 0) "Twelve tasks: one core (top) or four cores (bottom)" else if (t >= T1 - .02) sprintf("One core: %.1f s. Four cores: %.1f s. Speedup %.1f, not 4", T1, T4, T1 / T4) else sprintf("After %.1f s, finished tasks: one core %d, four cores %d (of 12)", t, n1, n4))
  axis(2, ypos, c("one core", paste("core", 1:4)), las = 1, cex.axis = 1.4, tick = FALSE)
  if (t > 0) for (c4 in 1:4) { rect(0, ypos[c4 + 1] - .36, min(t, start4), ypos[c4 + 1] + .36, col = "grey80", border = "grey60"); text(start4 / 2, ypos[c4 + 1], "start", cex = 1.2) }
  for (k in 1:12) { bar(one[k, ], ypos[1], t, k); bar(four[k, ], ypos[four$core[k] + 1], t, k) }
  abline(v = t, lwd = 3, lty = 2, col = orange)
}


# The Same Numbers With 1 or 2 Cores ------------------------------------------

sim.rep <- function(R, fun, seed, cores = 1) {
  force(fun); RNGkind("L'Ecuyer-CMRG"); set.seed(seed)     # many separate streams
  s <- vector("list", R); s[[1]] <- .Random.seed
  for (i in seq_len(R - 1)) s[[i + 1]] <- nextRNGStream(s[[i]])
  one <- function(si) { assign(".Random.seed", si, envir = globalenv()); fun() }
  if (cores == 1) return(sapply(s, one))
  cl <- makeCluster(cores); on.exit(stopCluster(cl))
  parSapply(cl, s, one)
}

f <- function() median(rexp(200))                          # one replicate
a <- sim.rep(1000, f, seed = 4750, cores = 1)
b <- sim.rep(1000, f, seed = 4750, cores = 2)
data.frame(identical = identical(a, b), mean = mean(a), se = sd(a))

RNGkind("Mersenne-Twister", "Inversion", "Rejection")


# Into the Package: CompStat 0.0.26 -------------------------------------------

# (not run on the slide)
# # remotes::install_github("mmadoliat/CompStat@main")
# library(CompStat)
# time_exprs(loop = for (i in 1:1000) i^2, vector = (1:1000)^2, times = 20)
# med <- sim_replicate(5000, function(x) median(sample(x, replace = TRUE)),
#                      seed = 4750, cores = 2, x = rivers)
# sd(med)                                             # bootstrap standard error

