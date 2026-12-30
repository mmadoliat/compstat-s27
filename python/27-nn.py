"""MATH 4750 / MSSC 5750, Lecture 27: a neural network from scratch (Python supplement).

One hidden layer, squared error, backpropagation and gradient descent with numpy:
a gradient check, the group activity, a linear network that reproduces least
squares, and a curve that no straight line can fit.
Run with:  python 27-nn.py
"""
import numpy as np

ACTIVATIONS = {                       # function, and its derivative as a function of z
    "tanh": (np.tanh, lambda z: 1 - z**2),
    "identity": (lambda a: a, lambda z: np.ones_like(z)),
}


def nn_grad(w, X, y, activation="tanh"):
    """Loss and gradient (backpropagation) for all weights."""
    act, slope = ACTIVATIONS[activation]
    Z = act(X @ w["W1"].T + w["b1"])               # forward pass, rows = observations
    yhat = Z @ w["W2"] + w["b2"]
    g = 2 * (yhat - y) / len(y)                    # backward pass
    D = np.outer(g, w["W2"]) * slope(Z)
    grad = {"W1": D.T @ X, "b1": D.sum(axis=0), "W2": Z.T @ g, "b2": g.sum()}
    return np.mean((yhat - y) ** 2), grad


def nn_fit(X, y, hidden=10, step=0.1, epochs=1000, seed=4750, activation="tanh"):
    """Gradient descent from a random start. Returns the weights and the loss per epoch."""
    rng = np.random.default_rng(seed)
    w = {"W1": rng.normal(size=(hidden, X.shape[1])), "b1": rng.normal(size=hidden),
         "W2": rng.normal(size=hidden) / np.sqrt(hidden), "b2": 0.0}
    loss = np.empty(epochs)
    for e in range(epochs):
        loss[e], grad = nn_grad(w, X, y, activation)
        w = {k: w[k] - step * grad[k] for k in w}
    return w, loss


def nn_predict(w, X, activation="tanh"):
    """Forward pass for new data."""
    act, _ = ACTIVATIONS[activation]
    return act(X @ w["W1"].T + w["b1"]) @ w["W2"] + w["b2"]


if __name__ == "__main__":
    rng = np.random.default_rng(4750)

    # the group activity: a 2-2-1 network with ReLU computes 1 + 2 |x1 - x2|
    W1, W2 = np.array([[1, -1], [-1, 1]]), np.array([2, 2])
    inputs = np.array([[3, 1], [1, 4], [2, 2]])
    relu_out = np.maximum(inputs @ W1.T, 0) @ W2 + 1
    print("ReLU network    :", relu_out)
    print("identity network:", inputs @ W1.T @ W2 + 1)
    assert np.array_equal(relu_out, 1 + 2 * np.abs(inputs[:, 0] - inputs[:, 1]))

    # gradient check with a central difference
    X, y = rng.normal(size=(20, 3)), rng.normal(size=20)
    w = {"W1": rng.normal(size=(4, 3)), "b1": rng.normal(size=4), "W2": rng.normal(size=4), "b2": 0.0}
    h, up, down = 1e-5, dict(w), dict(w)
    up["W1"], down["W1"] = w["W1"].copy(), w["W1"].copy()
    up["W1"][1, 2] += h
    down["W1"][1, 2] -= h
    numerical = (nn_grad(up, X, y)[0] - nn_grad(down, X, y)[0]) / (2 * h)
    backprop = nn_grad(w, X, y)[1]["W1"][1, 2]
    print(f"gradient: backprop {backprop:.6f}, numerical {numerical:.6f}")
    assert np.isclose(backprop, numerical)

    # a linear network is linear regression: W2 W1 = least squares coefficients
    X = rng.normal(size=(200, 3))
    y = 1 + X @ np.array([2.0, -1.0, 0.5]) + rng.normal(size=200)
    w, _ = nn_fit(X, y, hidden=6, step=0.03, epochs=3000, activation="identity")
    ols, *_ = np.linalg.lstsq(np.column_stack([np.ones(200), X]), y, rcond=None)
    network = np.concatenate([[w["W2"] @ w["b1"] + w["b2"]], w["W2"] @ w["W1"]])
    print("least squares :", ols.round(4))
    print("linear network:", network.round(4))
    assert np.allclose(ols, network, atol=1e-4)

    # a nonlinear curve
    x = np.sort(rng.uniform(-3, 3, size=200))
    y = np.sin(2 * x) + 0.3 * x + rng.normal(0, 0.2, size=200)
    w, loss = nn_fit(x[:, None], y, hidden=10, epochs=4000)
    line = np.polyval(np.polyfit(x, y, 1), x)
    print(f"training error: line {np.mean((y - line) ** 2):.3f}, network {loss[-1]:.3f}, noise variance 0.040")
    assert loss[-1] < 0.1
    assert np.isclose(np.mean((nn_predict(w, x[:, None]) - y) ** 2), loss[-1], rtol=0.05)
