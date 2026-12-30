"""MATH 4750 / MSSC 5750, Lecture 23: roots, integrals and MLE (Python supplement).

Bisection and Newton from scratch, Brent's method, the trapezoid and Simpson
rules, adaptive quadrature, the density of a sample correlation, and the
maximum likelihood estimate of a gamma distribution as the root of the score.
Run with:  python 23-root-integration.py
"""
import math

import numpy as np
from scipy import integrate, optimize, stats
from scipy.special import digamma


def bisection(f, a, b, tol=1e-8):
    """Halve [a, b] until it is not longer than tol. Returns the root and the number of steps."""
    fa = f(a)
    if fa * f(b) > 0:
        raise ValueError("f(a) and f(b) must have opposite signs")
    steps = 0
    while b - a > tol:
        m = (a + b) / 2
        fm = f(m)
        steps += 1
        if fa * fm <= 0:
            b = m
        else:
            a, fa = m, fm
    return (a + b) / 2, steps


def newton(f, df, x, tol=1e-12, max_iter=50):
    """Newton's method. Fast near the root, no guarantee far away."""
    for k in range(1, max_iter + 1):
        step = f(x) / df(x)
        x -= step
        if abs(step) < tol:
            return x, k
    raise RuntimeError("no convergence")


def trapezoid(f, a, b, n):
    y = f(np.linspace(a, b, n + 1))
    return (b - a) / n * (y.sum() - (y[0] + y[-1]) / 2)


def simpson(f, a, b, n):
    if n % 2:
        raise ValueError("n must be even")
    y = f(np.linspace(a, b, n + 1))
    return (b - a) / (3 * n) * (y[0] + 4 * y[1:-1:2].sum() + 2 * y[2:-1:2].sum() + y[-1])


def power(d, n=20, alpha=0.05):
    """Power of a two-sample t test for a true difference of d standard deviations."""
    df, ncp = 2 * n - 2, d * math.sqrt(n / 2)
    q = stats.t.ppf(1 - alpha / 2, df)
    return 1 - stats.nct.cdf(q, df, ncp) + stats.nct.cdf(-q, df, ncp)


def dcorr(r, n, rho):
    """Density of the sample correlation of n bivariate normal pairs."""
    val, _ = integrate.quad(lambda w: (math.cosh(w) - rho * r) ** (1 - n), 0, 50)
    return (n - 2) * (1 - rho**2) ** ((n - 1) / 2) * (1 - r**2) ** ((n - 4) / 2) / math.pi * val


if __name__ == "__main__":
    # Example 13.6
    a, n = 0.5, 20
    f = lambda y: a**2 + y**2 + 2 * a * y / (n - 1) - (n - 2)
    exact = -a / (n - 1) + math.sqrt(n - 2 - a**2 + (a / (n - 1)) ** 2)
    root, steps = bisection(f, 0, 5 * n)
    root_n, steps_n = newton(f, lambda y: 2 * y + 2 * a / (n - 1), 100.0)
    print(f"exact {exact:.6f} | bisection {root:.6f} ({steps} steps) | Newton {root_n:.6f} ({steps_n} steps)")
    assert abs(root - exact) < 1e-8 and abs(root_n - exact) < 1e-10

    # the class activity: the median waiting time for the second customer
    med, steps = bisection(lambda x: 1 - (1 + x) * math.exp(-x) - 0.5, 0, 4, tol=1e-6)
    assert steps == 22 and abs(med - stats.gamma.ppf(0.5, 2)) < 1e-6

    print("difference with power 0.80:", round(optimize.brentq(lambda d: power(d) - 0.8, 0, 2), 4))

    p = stats.norm.cdf(2) - 0.5
    for m in (4, 8, 16, 32):
        print(f"n = {m:2}: trapezoid error {trapezoid(stats.norm.pdf, 0, 2, m) - p: .2e}"
              f"   Simpson error {simpson(stats.norm.pdf, 0, 2, m) - p: .2e}")
    print("quad on (0, inf):", integrate.quad(stats.norm.pdf, 0, np.inf)[0],
          "| on (0, 20000):", integrate.quad(stats.norm.pdf, 0, 20000)[0])
    print("total probability of dcorr:", round(integrate.quad(dcorr, -1, 1, args=(10, 0.5))[0], 6))

    # gamma MLE: hours between failures of an air conditioner
    x = np.array([3, 5, 7, 18, 43, 85, 91, 98, 100, 130, 230, 487])
    c = math.log(x.mean()) - np.log(x).mean()
    r = optimize.brentq(lambda r: math.log(r) - digamma(r) - c, 0.01, 100)
    shape, _, scale = stats.gamma.fit(x, floc=0)
    print(f"gamma MLE: r = {r:.4f}, lambda = {r / x.mean():.5f}")
    assert np.isclose(r, shape, rtol=1e-4)
