"""MATH 4750 / MSSC 5750, Lecture 24: optimization (Python supplement).

Golden-section search, Newton's method and gradient descent from scratch,
maximum likelihood for the gamma distribution with scipy.optimize (including
standard errors), a likelihood with two peaks, and the linear program of
Example 14.6.
Run with:  python 24-optimization.py
"""
import numpy as np
from scipy import optimize, special, stats


def golden_section(f, a, b, tol=1e-6):
    """Minimum of a function with one valley on [a, b]; one new value per step."""
    phi = (np.sqrt(5) - 1) / 2
    x1, x2 = b - phi * (b - a), a + phi * (b - a)
    f1, f2, k = f(x1), f(x2), 0
    while b - a > tol:
        if f1 < f2:
            b, x2, f2 = x2, x1, f1
            x1 = b - phi * (b - a)
            f1 = f(x1)
        else:
            a, x1, f1 = x1, x2, f2
            x2 = a + phi * (b - a)
            f2 = f(x2)
        k += 1
    return (a + b) / 2, k


def newton_opt(gr, hess, x0, tol=1e-10, max_iter=100):
    """Newton steps x - H^{-1} g until the step is small. Returns all iterates."""
    trace = [np.atleast_1d(np.asarray(x0, dtype=float))]
    for _ in range(max_iter):
        x = trace[-1]
        step = np.linalg.solve(np.atleast_2d(hess(x)), np.atleast_1d(gr(x)))
        trace.append(x - step)
        if np.max(np.abs(step)) < tol:
            break
    return np.array(trace)


def grad_descent(gr, x0, step=0.1, tol=1e-6, max_iter=10_000):
    """Gradient descent with a fixed step size. Returns all iterates."""
    trace = [np.asarray(x0, dtype=float)]
    while len(trace) <= max_iter and np.max(np.abs(gr(trace[-1]))) > tol:
        trace.append(trace[-1] - step * gr(trace[-1]))
    return np.array(trace)


if __name__ == "__main__":
    # Example 14.1: a maximum, so we minimize -f
    def f(x):
        return np.log(x + np.log(x)) / np.log(1 + x)

    par, steps = golden_section(lambda x: -f(x), 4, 8)
    ref = optimize.minimize_scalar(lambda x: -f(x), bounds=(4, 8), method="bounded")
    print(f"Example 14.1: golden section {par:.5f} ({steps} steps), scipy {ref.x:.5f}")
    assert abs(par - 5.792299) < 1e-4 and steps == 32

    # Group activity: Newton for the exponential rate, mean waiting time 4
    path = newton_opt(lambda l: -(1 / l - 4), lambda l: 1 / l**2, 0.1)[:, 0]
    print("Newton from 0.1:", np.round(path[:5], 4))
    err = path[:4] - 0.25
    assert np.allclose(err[1:], -4 * err[:-1] ** 2)

    # Examples 14.2 and 14.3: gamma maximum likelihood
    rng = np.random.default_rng(4750)
    x = rng.gamma(shape=5, scale=1 / 2, size=200)
    m, ml = x.mean(), np.log(x).mean()

    def gr(t):
        return np.array([special.digamma(t[0]) - np.log(t[1]) - ml, m - t[0] / t[1]])

    def hess(t):
        return np.array([[special.polygamma(1, t[0]), -1 / t[1]], [-1 / t[1], t[0] / t[1] ** 2]])

    def nll(eta):                                        # eta = (log r, log lambda)
        return -np.sum(stats.gamma.logpdf(x, a=np.exp(eta[0]), scale=np.exp(-eta[1])))

    lam = optimize.brentq(lambda l: special.digamma(l * m) - ml - np.log(l), 1e-3, 1e3)
    fit = optimize.minimize(nll, x0=[0, 0], method="BFGS")
    theta = np.exp(fit.x)
    se = np.sqrt(np.diag(np.linalg.inv(len(x) * hess(theta))))
    newton_path = newton_opt(gr, hess, [2, 0.5])
    gd_path = grad_descent(gr, [2, 0.5], step=0.5)
    print("gamma MLE: root", np.round([lam * m, lam], 4), "BFGS", np.round(theta, 4), "se", np.round(se, 4))
    print(f"Newton needs {len(newton_path) - 1} steps, gradient descent {len(gd_path) - 1}")
    assert np.allclose(theta, [lam * m, lam], atol=1e-3)
    assert np.allclose(newton_path[-1], [lam * m, lam], atol=1e-6)

    # Ana and Ben: the start decides
    x = np.array([2.1, 2.9, 3.4, 9.6, 10.1])

    def nll_cauchy(theta):
        return np.sum(np.log(1 + (x - theta) ** 2))

    for start in (x.mean(), x.max()):
        fit = optimize.minimize(nll_cauchy, x0=start, method="BFGS")
        print(f"start {start:5.2f}: theta = {fit.x[0]:.3f}, value = {fit.fun:.3f}, {fit.success}")
    fits = [optimize.minimize(nll_cauchy, x0=s, method="BFGS") for s in range(-2, 15, 2)]
    best = min(fits, key=lambda o: o.fun)
    print(f"best of {len(fits)} starts: {best.x[0]:.3f}")
    assert abs(best.x[0] - 3.0216) < 1e-3

    # Example 14.6: linprog minimizes, so the signs of the objective change
    lp = optimize.linprog(c=[-2, -2, -3], A_ub=[[-2, 1, 1], [4, -1, 3]], b_ub=[1, 3])
    print("Example 14.6:", lp.x, "value", -lp.fun)
    assert np.allclose(lp.x, [2, 5, 0]) and np.isclose(-lp.fun, 14)
