# MATH 4750 / MSSC 5750, Lecture 28: a fully connected network for MNIST ---------
#
# This script trains the network of the slides with keras3 and saves the results
# that the slides show (slides/data/mnist-fcn.rds). You need keras3 with a
# TensorFlow backend once:
#   install.packages("keras3"); keras3::install_keras(backend = "tensorflow")
# Then run the script from the folder slides/ :  source("R/keras-mnist-fcn.R")
# It takes a few minutes on a laptop without a GPU.

library(keras3)
set_random_seed(4750)                       # R, Python and TensorFlow seeds together

# Step 1: data ---------------------------------------------------------------------
# dataset_mnist() downloads the data the first time (11 MB) and then uses a copy on
# your disk. If you already have the data in an .rds file, give its path in the
# environment variable MNIST_RDS.
local_file <- Sys.getenv("MNIST_RDS")
mnist <- if (file.exists(local_file)) readRDS(local_file) else dataset_mnist()
digits_train <- mnist$train$x; labels_train <- as.integer(mnist$train$y)
digits_test  <- mnist$test$x;  labels_test  <- as.integer(mnist$test$y)

x_train <- array_reshape(digits_train, c(nrow(digits_train), 784)) / 255
x_test  <- array_reshape(digits_test,  c(nrow(digits_test),  784)) / 255
y_train <- to_categorical(labels_train, 10)
y_test  <- to_categorical(labels_test, 10)

# Step 2: model --------------------------------------------------------------------
fcn <- function(dropout = TRUE) {
  rate <- if (dropout) c(0.4, 0.3) else c(0, 0)
  keras_model_sequential(input_shape = c(784)) |>
    layer_dense(units = 256, activation = "relu") |>
    layer_dropout(rate = rate[1]) |>
    layer_dense(units = 128, activation = "relu") |>
    layer_dropout(rate = rate[2]) |>
    layer_dense(units = 10, activation = "softmax")
}
model <- fcn()
summary(model)

# Step 3: compile ------------------------------------------------------------------
compile_fcn <- function(model) {
  model |> compile(
    loss = "categorical_crossentropy",
    optimizer = optimizer_rmsprop(),
    metrics = c("accuracy")
  )
}
compile_fcn(model)

# For the animation: remember the predicted probabilities of a few test digits, and
# the accuracy on the validation part, after some of the first batches.
watch <- c(1, 2, 3, 5, 9, 63)               # rows of the test set
x_watch <- x_test[watch, ]
valid <- 48001:60000                        # the last 20% (validation_split = 0.2)
snapshots <- list()
take_snapshot <- function(batch) {
  p_valid <- as.array(model(x_train[valid, ], training = FALSE))
  snapshots[[length(snapshots) + 1]] <<- list(
    batch = batch,
    prob = as.array(model(x_watch, training = FALSE)),
    val_loss = -mean(log(pmax(p_valid[cbind(seq_along(valid), labels_train[valid] + 1)], 1e-7))),
    val_acc = mean(max.col(p_valid) - 1 == labels_train[valid]))
}
take_snapshot(0)
seen <- 0
snapshot_at <- c(1, 2, 4, 8, 16, 32, 64, 128, 375 * (1:10))
recorder <- callback_lambda(on_train_batch_end = function(batch, logs) {
  seen <<- seen + 1
  if (seen %in% snapshot_at) take_snapshot(seen)
})

# Step 4: fit ----------------------------------------------------------------------
history <- model |> fit(
  x_train, y_train,
  batch_size = 128,
  epochs = 10,
  validation_split = 0.2,
  callbacks = list(recorder),
  verbose = 2
)

# Evaluation and prediction --------------------------------------------------------
score <- model |> evaluate(x_test, y_test, verbose = 0)
prob <- model |> predict(x_test, verbose = 0)
pred <- max.col(prob) - 1L
print(score)

# The same network without dropout, to see the overfitting -------------------------
set_random_seed(4750)
model_nodrop <- fcn(dropout = FALSE)
compile_fcn(model_nodrop)
history_nodrop <- model_nodrop |> fit(x_train, y_train, batch_size = 128, epochs = 10,
                                      validation_split = 0.2, verbose = 2)
score_nodrop <- model_nodrop |> evaluate(x_test, y_test, verbose = 0)
print(score_nodrop)

# A small sample of the data for nnet() (14 x 14 pixels, runs without keras) --------
shrink <- function(x) {                     # average over 2 x 2 blocks
  a <- seq(1, 27, 2)
  (x[, a, a] + x[, a + 1, a] + x[, a, a + 1] + x[, a + 1, a + 1]) / 4
}
set.seed(4750)
i_train <- sample(60000, 1500); i_test <- sample(10000, 1000)
small <- list(
  x_train = matrix(as.integer(round(shrink(digits_train[i_train, , ]))), 1500), y_train = labels_train[i_train],
  x_test  = matrix(as.integer(round(shrink(digits_test[i_test, , ]))), 1000),   y_test  = labels_test[i_test])

# Save what the slides need --------------------------------------------------------
as_history <- function(h) data.frame(epoch = seq_along(h$metrics$loss), lapply(h$metrics, unlist))
wrong <- which(pred != labels_test)
wrong <- wrong[order(-prob[cbind(wrong, pred[wrong] + 1)])]      # most confident mistakes first
first <- sapply(0:9, function(d) which(labels_train == d)[1:4])
results <- list(
  script = "R/keras-mnist-fcn.R",
  history = as_history(history), history_nodrop = as_history(history_nodrop),
  test = unlist(score), test_nodrop = unlist(score_nodrop),
  n_param = count_params(model),
  snapshots = lapply(snapshots, function(s) within(s, prob <- round(prob, 5))),
  watch = watch, watch_digits = digits_test[watch, , ], watch_labels = labels_test[watch],
  labels_test = labels_test, pred = pred,
  prob_first = round(prob[1:9, ], 5),
  sample_digits = digits_train[as.vector(t(first)), , ], sample_labels = rep(0:9, times = 4),
  first_digits = digits_train[1:4, , ], first_labels = labels_train[1:6],
  wrong = list(row = wrong[1:12], digits = digits_test[wrong[1:12], , ], truth = labels_test[wrong[1:12]],
               pred = pred[wrong[1:12]], prob = round(prob[cbind(wrong[1:12], pred[wrong[1:12]] + 1)], 4)),
  small = small,
  versions = c(keras3 = as.character(packageVersion("keras3")), tensorflow = as.character(tensorflow::tf_version())))
saveRDS(results, "data/mnist-fcn.rds", compress = "xz")
cat("saved data/mnist-fcn.rds,", round(file.size("data/mnist-fcn.rds") / 1024), "KB\n")
