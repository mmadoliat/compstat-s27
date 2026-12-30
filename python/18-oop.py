"""MATH 4750 / MSSC 5750, Lecture 18: classes in Python (supplement).

The k-nearest-neighbor regression of the lecture as a Python class, a subclass
with distance weights, special methods, and copy versus reference.
Run with:  python 18-oop.py
"""
import copy

import numpy as np


class KNNReg:
    """k-nearest-neighbor regression with scaled predictors."""

    def __init__(self, x, y, k=5):                  # constructor and validator
        self.x = np.asarray(x, dtype=float)
        self.y = np.asarray(y, dtype=float)
        if len(self.x) != len(self.y):
            raise ValueError("x and y must have the same number of observations")
        if not 1 <= k <= len(self.y):
            raise ValueError("k must be between 1 and n")
        self.k = k
        self.center = self.x.mean(axis=0)
        self.scale = self.x.std(axis=0, ddof=1)

    def __repr__(self):                             # like print.knnreg
        return f"k-NN regression with k = {self.k} on n = {len(self)} observations"

    def __len__(self):                              # found by len(fit)
        return len(self.y)

    def _weights(self, d):                          # a subclass can replace this
        return np.ones_like(d)

    def predict(self, new=None):                    # like predict.knnreg
        new = self.x if new is None else np.atleast_2d(np.asarray(new, dtype=float))
        train = (self.x - self.center) / self.scale
        out = []
        for x0 in (new - self.center) / self.scale:
            d = np.sqrt(((train - x0) ** 2).sum(axis=1))
            nearest = np.argsort(d, kind="stable")[: self.k]
            out.append(np.average(self.y[nearest], weights=self._weights(d[nearest])))
        return np.array(out)

    def rmse(self):
        return float(np.sqrt(np.mean((self.y - self.predict()) ** 2)))


class WKNNReg(KNNReg):
    """Closer neighbors get larger weights. Everything else is inherited."""

    def __repr__(self):
        return "distance-weighted " + super().__repr__()        # like NextMethod()

    def _weights(self, d):
        return 1 / (d + 0.01)


class Accumulator:
    """A counter that changes in place, like the R6 example."""

    def __init__(self):
        self.sum = 0

    def add(self, x=1):
        self.sum += x
        return self                                 # allows chaining


if __name__ == "__main__":
    # weight (1000 lbs), quarter-mile time, miles per gallon of 12 cars (mtcars)
    cars = np.array([
        [2.620, 16.46, 21.0], [2.875, 17.02, 21.0], [2.320, 18.61, 22.8],
        [3.215, 19.44, 21.4], [3.440, 17.02, 18.7], [3.460, 20.22, 18.1],
        [3.570, 15.84, 14.3], [3.190, 20.00, 24.4], [3.150, 22.90, 22.8],
        [3.440, 18.30, 19.2], [4.070, 17.40, 16.4], [2.200, 19.47, 32.4]])
    x, y = cars[:, :2], cars[:, 2]

    fit, wfit = KNNReg(x, y, k=3), WKNNReg(x, y, k=3)
    print(fit)
    print(wfit)
    print("predictions:", fit.predict([[2.5, 19]]).round(2), wfit.predict([[2.5, 19]]).round(2))
    print("training RMSE:", round(fit.rmse(), 3), round(wfit.rmse(), 3))
    assert isinstance(wfit, KNNReg) and len(fit) == 12
    assert np.allclose(KNNReg(x, y, k=12).predict([[3, 18]]), y.mean())     # k = n: the mean
    assert np.allclose(KNNReg(x, y, k=1).predict(), y)                      # k = 1: the data
    try:
        KNNReg(x, y, k=100)
    except ValueError as error:
        print("error:", error)

    # two names for one object, and a real copy
    a = Accumulator().add(4).add(10).add(10)
    b = a
    c = copy.copy(a)
    b.add(100)
    print("a:", a.sum, " b:", b.sum, " c:", c.sum)
    assert a is b and a.sum == 124 and c.sum == 24
