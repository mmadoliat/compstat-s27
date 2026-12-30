"""MATH 4750 / MSSC 5750, Lecture 28: fully connected networks (Python supplement).

One-hot encoding, softmax, cross-entropy and the confusion matrix with numpy, a
small network for 8 x 8 digit images with scikit-learn (no download), and the
Keras model of the slides on the same small data if keras is installed.
Run with:  python 28-fcn.py            (add  --keras  for the Keras part)
"""
import sys

import numpy as np
from sklearn.datasets import load_digits
from sklearn.model_selection import train_test_split
from sklearn.neural_network import MLPClassifier


def one_hot(y, k):
    """Labels 0, ..., k-1 to a 0/1 matrix with k columns."""
    return np.eye(k)[y]


def softmax(Z):
    """Scores to probabilities, one row per observation, without overflow."""
    E = np.exp(Z - Z.max(axis=1, keepdims=True))
    return E / E.sum(axis=1, keepdims=True)


def cross_entropy(P, Y):
    """Average of -log(probability of the true class); Y is one-hot."""
    return -np.mean(np.log(np.sum(P * Y, axis=1)))


def confusion(truth, pred, k):
    """Counts: rows = truth, columns = prediction."""
    M = np.zeros((k, k), dtype=int)
    np.add.at(M, (truth, pred), 1)
    return M


def dense_params(sizes):
    """Number of weights and biases of a fully connected network."""
    return sum((a + 1) * b for a, b in zip(sizes[:-1], sizes[1:]))


def build_fcn(n_inputs=784):
    """The Keras model of the slides."""
    import keras
    from keras import layers
    model = keras.Sequential([
        keras.Input(shape=(n_inputs,)),
        layers.Dense(256, activation="relu"), layers.Dropout(0.4),
        layers.Dense(128, activation="relu"), layers.Dropout(0.3),
        layers.Dense(10, activation="softmax")])
    model.compile(loss="categorical_crossentropy", optimizer="rmsprop", metrics=["accuracy"])
    return model


if __name__ == "__main__":
    # softmax and cross-entropy by hand
    P = softmax(np.array([[2.0, 1, 0], [1002, 1001, 1000], [4, 2, 0]]))
    print(P.round(3))
    assert np.allclose(P[0], P[1])
    P2, Y2 = np.array([[.7, .2, .1], [.1, .3, .6]]), one_hot(np.array([0, 1]), 3)
    assert np.isclose(cross_entropy(P2, Y2), -(np.log(.7) + np.log(.3)) / 2)

    # number of parameters: the MNIST model and the group activity
    print("MNIST model:", dense_params([784, 256, 128, 10]))
    print("activity   :", [dense_params(s) for s in ([12, 32, 1], [5000, 32, 20], [2000, 32, 4])])
    assert dense_params([784, 256, 128, 10]) == 235146

    # 1797 images of digits, 8 x 8 pixels with gray levels 0 to 16
    X, y = load_digits(return_X_y=True)
    X_train, X_test, y_train, y_test = train_test_split(X / 16, y, test_size=0.3, random_state=4750)
    net = MLPClassifier(hidden_layer_sizes=(64, 32), alpha=1e-3, max_iter=400, random_state=4750)
    net.fit(X_train, y_train)
    prob = net.predict_proba(X_test)
    M = confusion(y_test, prob.argmax(axis=1), 10)
    accuracy = np.trace(M) / M.sum()
    se = np.sqrt(accuracy * (1 - accuracy) / M.sum())
    print(f"scikit-learn: test accuracy {accuracy:.3f} +/- {1.96 * se:.3f}, "
          f"cross-entropy {cross_entropy(prob, one_hot(y_test, 10)):.3f}")
    print(M)
    assert accuracy > 0.9

    if "--keras" in sys.argv:
        import keras
        keras.utils.set_random_seed(4750)
        assert build_fcn(784).count_params() == 235146
        model = build_fcn(64)
        history = model.fit(X_train, one_hot(y_train, 10), batch_size=32, epochs=20,
                            validation_split=0.2, verbose=0)
        loss, acc = model.evaluate(X_test, one_hot(y_test, 10), verbose=0)
        print(f"keras: test accuracy {acc:.3f}, loss {loss:.3f}, "
              f"last validation loss {history.history['val_loss'][-1]:.3f}")
        assert acc > 0.9
