"""MATH 4750 / MSSC 5750, Lecture 22: computer arithmetic (Python supplement).

Floating-point comparison, log-sum-exp, two formulas for the sample variance
and Welford's online algorithm, a Taylor series that fails, and numerical
derivatives with different steps.
Run with:  python 22-numerical.py
"""
import math

import numpy as np
from scipy.special import gammaln, logsumexp


def log_sum_exp(a):
    """log(sum(exp(a))) without overflow or underflow."""
    a = np.asarray(a, float)
    m = a.max()
    return m + np.log(np.exp(a - m).sum())


def var_shortcut(x):
    """(sum x^2 - n xbar^2) / (n - 1): correct algebra, bad arithmetic."""
    n = len(x)
    s1 = s2 = 0.0
    for v in x:
        s1 += v
        s2 += v * v
    return (s2 - s1**2 / n) / (n - 1)


def var_online(x):
    """Welford's algorithm: one pass, stores only the mean and a sum of squares."""
    m = S = 0.0
    for k, v in enumerate(x, start=1):
        d = v - m
        m += d / k
        S += d * (v - m)
    return S / (len(x) - 1)


def exp_series(x, terms=120):
    """Taylor series of exp(x) around 0."""
    term = s = 1.0
    for k in range(1, terms + 1):
        term *= x / k
        s += term
    return s


def num_deriv(f, x, h=None, method="central"):
    """Forward or central difference with a balanced default step."""
    eps = np.finfo(float).eps
    if h is None:
        h = max(1.0, abs(x)) * (eps ** (1 / 3) if method == "central" else eps**0.5)
    h = (x + h) - x                                  # exactly representable step
    if method == "central":
        return (f(x + h) - f(x - h)) / (2 * h)
    return (f(x + h) - f(x)) / h


if __name__ == "__main__":
    print("0.3 - 0.2 == 0.1:", 0.3 - 0.2 == 0.1, "| isclose:", bool(np.isclose(0.3 - 0.2, 0.1)))
    assert (1 + 0.1 - 1) != 0.1 and (1 - 1 + 0.1) == 0.1

    # ratio of two large numbers (Example 13.2)
    n = 400
    print("ratio of gammas:", round(math.exp(gammaln((n - 1) / 2) - gammaln((n - 2) / 2)) / math.sqrt(math.pi), 6))

    a = np.array([-1000.0, -1001.0, -1003.0])
    assert np.isclose(log_sum_exp(a), logsumexp(a))
    print("posterior:", np.exp(a - log_sum_exp(a)).round(4))

    rng = np.random.default_rng(4750)
    z = rng.normal(size=1000)
    for shift in (0.0, 1e6, 1e8, 1e10):
        print(f"shift {shift:8.0e}: shortcut {var_shortcut(z + shift):12.4f}  online {var_online(z + shift):.4f}")
    assert np.isclose(var_online(1e9 + np.array([4.0, 7.0, 13.0, 16.0])), 30)

    print("exp(-20): series", exp_series(-20), "| 1/series(20)", 1 / exp_series(20), "| exact", math.exp(-20))

    for k in (2, 5, 8, 11, 14):
        h = 10.0**-k
        print(f"h = 1e-{k:<2}: forward error {abs(num_deriv(math.exp, 1.0, h, 'forward') - math.e):.1e}"
              f"  central error {abs(num_deriv(math.exp, 1.0, h) - math.e):.1e}")
    assert abs(num_deriv(math.exp, 1.0) - math.e) < 1e-9
