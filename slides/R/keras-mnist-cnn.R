# MATH 4750 / MSSC 5750, Lecture 29: a convolutional network for MNIST ------------
#
# This script trains the network of the slides with keras3 and saves the results
# that the slides show (slides/data/mnist-cnn.rds). See R/keras-mnist-fcn.R for the
# installation. Run it from the folder slides/ :  source("R/keras-mnist-cnn.R")
# It takes 10 to 20 minutes on a laptop without a GPU (three networks are trained).
# The model follows https://keras3.posit.co/articles/examples/vision/mnist_convnet.html

library(keras3)
set_random_seed(4750)

# Step 1: data. The images stay 28 x 28, with one channel (gray level) -------------
local_file <- Sys.getenv("MNIST_RDS")       # optional: path of a local copy (.rds)
mnist <- if (file.exists(local_file)) readRDS(local_file) else dataset_mnist()
digits_test <- mnist$test$x; labels_test <- as.integer(mnist$test$y)
x_train <- array_reshape(mnist$train$x, c(60000, 28, 28, 1)) / 255
x_test  <- array_reshape(digits_test,   c(10000, 28, 28, 1)) / 255
y_train <- to_categorical(as.integer(mnist$train$y), 10)
y_test  <- to_categorical(labels_test, 10)

# Steps 2 and 3: model and compile --------------------------------------------------
new_cnn <- function() {
  model <- keras_model_sequential(input_shape = c(28, 28, 1)) |>
    layer_conv_2d(filters = 32, kernel_size = c(3, 3), activation = "relu") |>
    layer_max_pooling_2d(pool_size = c(2, 2)) |>
    layer_conv_2d(filters = 64, kernel_size = c(3, 3), activation = "relu") |>
    layer_max_pooling_2d(pool_size = c(2, 2)) |>
    layer_flatten() |>
    layer_dropout(rate = 0.5) |>
    layer_dense(units = 10, activation = "softmax")
  model |> compile(loss = "categorical_crossentropy", optimizer = "adam", metrics = c("accuracy"))
  model
}
cnn <- new_cnn()
summary(cnn)

# Step 4: fit ----------------------------------------------------------------------
history <- cnn |> fit(x_train, y_train, batch_size = 128, epochs = 10,
                      validation_split = 0.2, verbose = 2)

score <- cnn |> evaluate(x_test, y_test, verbose = 0)
prob <- cnn |> predict(x_test, verbose = 0)
pred <- max.col(prob) - 1L
print(score)

# Look inside: what do the filters see in one digit? --------------------------------
one <- 1                                    # row of the test set (a seven)
x_one <- x_test[one, , , , drop = FALSE]
layer_output <- function(k) {
  part <- keras_model(cnn$inputs, cnn$layers[[k]]$output)
  as.array(part(x_one, training = FALSE))[1, , , ]
}
weights <- lapply(get_weights(cnn), function(w) signif(as.array(w), 6))
activation1 <- layer_output(1)              # 26 x 26 x 32, first convolutional layer
activation2 <- layer_output(3)              # 11 x 11 x 64, second convolutional layer

# Does the order of the pixels matter? Shuffle the 784 pixels, in the same way for
# every image, and train the CNN and the fully connected network again --------------
set.seed(4750)
order_pixels <- sample(784)
shuffle <- function(x) array_reshape(array_reshape(x, c(nrow(x), 784))[, order_pixels], c(nrow(x), 28, 28, 1))
set_random_seed(4750)
cnn_shuffled <- new_cnn()
history_shuffled <- cnn_shuffled |> fit(shuffle(x_train), y_train, batch_size = 128, epochs = 10,
                                        validation_split = 0.2, verbose = 2)
score_shuffled <- cnn_shuffled |> evaluate(shuffle(x_test), y_test, verbose = 0)
print(score_shuffled)

set_random_seed(4750)
fcn <- keras_model_sequential(input_shape = c(784)) |>
  layer_dense(units = 256, activation = "relu") |> layer_dropout(rate = 0.4) |>
  layer_dense(units = 128, activation = "relu") |> layer_dropout(rate = 0.3) |>
  layer_dense(units = 10, activation = "softmax")
fcn |> compile(loss = "categorical_crossentropy", optimizer = optimizer_rmsprop(), metrics = c("accuracy"))
flat <- function(x) array_reshape(shuffle(x), c(nrow(x), 784))
fcn |> fit(flat(x_train), y_train, batch_size = 128, epochs = 10, validation_split = 0.2, verbose = 2)
score_fcn_shuffled <- fcn |> evaluate(flat(x_test), y_test, verbose = 0)
print(score_fcn_shuffled)

# Save what the slides need ---------------------------------------------------------
as_history <- function(h) data.frame(epoch = seq_along(h$metrics$loss), lapply(h$metrics, unlist))
wrong <- which(pred != labels_test)
wrong <- wrong[order(-prob[cbind(wrong, pred[wrong] + 1)])]
top <- wrong[1:12]
results <- list(
  script = "R/keras-mnist-cnn.R",
  history = as_history(history), test = unlist(score), n_param = count_params(cnn),
  labels_test = labels_test, pred = pred,
  digit = digits_test[one, , ], digit_label = labels_test[one], digit_prob = round(prob[one, ], 6),
  weights = weights,
  activation1 = signif(activation1[, , 1:8], 4), activation2 = signif(activation2[, , 1:16], 3),
  shuffled = list(order_pixels = order_pixels, history = as_history(history_shuffled),
                  test = unlist(score_shuffled), test_fcn = unlist(score_fcn_shuffled)),
  wrong = list(row = top, digits = digits_test[top, , ], truth = labels_test[top], pred = pred[top],
               prob = round(prob[cbind(top, pred[top] + 1)], 4)),
  versions = c(keras3 = as.character(packageVersion("keras3")), tensorflow = as.character(tensorflow::tf_version())))
saveRDS(results, "data/mnist-cnn.rds", compress = "xz")
cat("saved data/mnist-cnn.rds,", round(file.size("data/mnist-cnn.rds") / 1024), "KB\n")
