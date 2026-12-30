"""MATH 4750 / MSSC 5750, Lecture 21: density estimation (Python supplement).

Bin-width rules for histograms, kernel density estimation from scratch,
likelihood cross-validation for the bandwidth, and the reflection method at a
boundary.
Run with:  python 21-density.py
"""
import numpy as np
from scipy.stats import gaussian_kde, iqr


def bin_width(x, rule="scott"):
    """Bin width by the rule of Sturges, Scott or Freedman-Diaconis."""
    n = len(x)
    if rule == "sturges":
        return np.ptp(x) / np.ceil(1 + np.log2(n))
    if rule == "scott":
        return 3.49 * x.std(ddof=1) * n ** (-1 / 3)
    return 2 * iqr(x) * n ** (-1 / 3)


KERNELS = {
    "gaussian": lambda t: np.exp(-(t**2) / 2) / np.sqrt(2 * np.pi),
    "epanechnikov": lambda t: np.where(np.abs(t) < 1, 0.75 * (1 - t**2), 0.0),
    "rectangular": lambda t: np.where(np.abs(t) < 1, 0.5, 0.0),
    "triangular": lambda t: np.maximum(0.0, 1 - np.abs(t)),
}


def kde(x, at, h, kernel="gaussian"):
    """Kernel density estimate at the points in `at`: one bump per observation."""
    t = (np.asarray(at, float)[:, None] - np.asarray(x, float)[None, :]) / h
    return KERNELS[kernel](t).mean(axis=1) / h


def lcv(x, h):
    """Leave-one-out log-likelihood of a Gaussian kernel density estimate."""
    n = len(x)
    D = KERNELS["gaussian"]((x[:, None] - x[None, :]) / h) / h
    np.fill_diagonal(D, 0.0)                        # an observation must not predict itself
    return np.log(D.sum(axis=1) / (n - 1)).sum()


def kde_reflect(x, at, h):
    """Density on [0, infinity): add the mirror points, then double the estimate."""
    both = np.concatenate([x, -x])
    return np.where(np.asarray(at) >= 0, 2 * kde(both, at, h), 0.0)


if __name__ == "__main__":
    # the class activity: five bus delays, triangular kernel
    delays = np.array([2, 3, 5, 6, 10])
    assert np.allclose(kde(delays, [4, 6, 8], 2, "triangular"), [0.10, 0.15, 0.0])
    assert np.allclose(kde(delays, [4, 6, 8], 4, "triangular"), [0.125, 0.10, 0.0625])

    # two groups, similar to the waiting times of Old Faithful
    rng = np.random.default_rng(4750)
    x = np.concatenate([rng.normal(54, 6, 100), rng.normal(80, 8, 200)])
    for rule in ("sturges", "scott", "fd"):
        print(f"{rule:>8}: bin width {bin_width(x, rule):.2f}")

    at = np.array([50.0, 65.0, 80.0])
    ours = kde(x, at, h=4.0)
    scipy = gaussian_kde(x, bw_method=4.0 / x.std(ddof=1))(at)
    assert np.allclose(ours, scipy)
    print("fhat(50, 65, 80) =", ours.round(4))

    grid = np.arange(1.5, 8.01, 0.25)
    score = [lcv(x, h) for h in grid]
    print("bandwidth by cross-validation:", grid[int(np.argmax(score))])

    # boundary: exponential data, f(0) = 1
    e = rng.exponential(size=1000)
    print("at 0: ordinary", kde(e, [0.0], 0.19).round(3), "reflected", kde_reflect(e, [0.0], 0.19).round(3))
