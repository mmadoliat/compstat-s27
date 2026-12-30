"""MATH 4750 / MSSC 5750, Lecture 29: convolutional networks (Python supplement).

Convolution, output size, max pooling and parameter counts with numpy, checked
against scipy and against the group activity. With  --keras  a small convolutional
and a dense network are compared on 8 x 8 digit images (no download).
Run with:  python 29-cnn.py            (add  --keras  for the Keras part)
"""
import sys

import numpy as np
from scipy.signal import correlate2d


def conv_size(n, f, padding=0, stride=1):
    """Number of positions of a filter of size f along an image of size n."""
    return (n - f + 2 * padding) // stride + 1


def conv2d(X, K, padding=0, stride=1):
    """Slide the square filter K over the image X (no flip)."""
    f, X = K.shape[0], np.pad(X, padding)
    n, m = [(d - f) // stride + 1 for d in X.shape]
    return np.array([[np.sum(X[i*stride:i*stride+f, j*stride:j*stride+f] * K)
                      for j in range(m)] for i in range(n)])


def max_pool(X, size=2):
    """Largest value of every complete block."""
    n, m = X.shape[0] // size, X.shape[1] // size
    return X[:n*size, :m*size].reshape(n, size, m, size).max(axis=(1, 3))


def conv_params(f, channels, filters):
    """Weights and biases of a convolutional layer."""
    return (f * f * channels + 1) * filters


if __name__ == "__main__":
    # the group activity
    X = np.array([[0, 3, 3, 0, 0], [0, 3, 3, 0, 0], [0, 0, 3, 3, 0], [0, 0, 3, 3, 0], [0, 0, 0, 3, 3]])
    K = np.array([[-1, 1], [-1, 1]])
    A = conv2d(X, K)
    print("feature map:\n", A)
    print("ReLU and max pooling:\n", max_pool(np.maximum(A, 0)))
    assert np.array_equal(max_pool(np.maximum(A, 0)), [[6, 0], [6, 3]])

    # agreement with scipy, output sizes
    rng = np.random.default_rng(4750)
    X, K = rng.normal(size=(28, 28)), rng.normal(size=(3, 3))
    assert np.allclose(conv2d(X, K), correlate2d(X, K, mode="valid"))
    assert conv2d(X, K, padding=1, stride=2).shape == (conv_size(28, 3, 1, 2),) * 2
    print("sizes for N = 7, F = 3, stride 1, 2, 3:", [conv_size(7, 3, 0, s) for s in (1, 2, 3)])

    # sizes and parameters of the MNIST network
    a = conv_size(28, 3); b = a // 2; c = conv_size(b, 3); d = c // 2
    n = [conv_params(3, 1, 32), conv_params(3, 32, 64), (d * d * 64 + 1) * 10]
    print("sizes:", a, b, c, d, " parameters:", n, sum(n))
    assert sum(n) == 34826

    if "--keras" in sys.argv:
        import keras
        from keras import layers
        from sklearn.datasets import load_digits
        from sklearn.model_selection import train_test_split
        keras.utils.set_random_seed(4750)
        X, y = load_digits(return_X_y=True)
        X = X.reshape(-1, 8, 8, 1) / 16
        X_train, X_test, y_train, y_test = train_test_split(X, y, test_size=0.3, random_state=4750)
        models = {
            "convolutional": keras.Sequential([
                keras.Input(shape=(8, 8, 1)),
                layers.Conv2D(16, 3, activation="relu"), layers.MaxPooling2D(2),
                layers.Flatten(), layers.Dense(10, activation="softmax")]),
            "dense": keras.Sequential([
                keras.Input(shape=(8, 8, 1)), layers.Flatten(),
                layers.Dense(64, activation="relu"), layers.Dense(10, activation="softmax")]),
        }
        for name, model in models.items():
            model.compile(loss="sparse_categorical_crossentropy", optimizer="adam", metrics=["accuracy"])
            model.fit(X_train, y_train, batch_size=32, epochs=30, verbose=0)
            loss, acc = model.evaluate(X_test, y_test, verbose=0)
            print(f"{name:>13}: {model.count_params():5d} parameters, test accuracy {acc:.3f}")
        print("With only 8 x 8 pixels there is little spatial structure, so the dense network keeps up.")
