"""MATH 4750 / MSSC 5750, Lecture 20: the jackknife (Python supplement).

Jackknife bias and standard error (Rizzo, Examples 8.6 to 8.8), the group
activity, the jackknife-after-bootstrap (9.1, 9.2), and the two ways to
bootstrap a regression (9.5, 9.7).
Run with:  python 20-jackknife.py
"""
import numpy as np


def jackknife(x, statistic):
    """Jackknife bias, standard error and replicates; rows of x are the observations."""
    n, theta = len(x), statistic(x)
    rep = np.array([statistic(np.delete(x, i, axis=0)) for i in range(n)])
    bias = (n - 1) * (rep.mean() - theta)
    se = np.sqrt((n - 1) / n * np.sum((rep - rep.mean()) ** 2))
    return theta, bias, se, rep


def jack_after_boot(x, statistic, B, rng):
    """Bootstrap standard error and its jackknife-after-bootstrap standard error."""
    n = len(x)
    index = rng.integers(0, n, size=(B, n))
    rep = np.array([statistic(x[i]) for i in index])
    se_i = np.array([rep[~np.any(index == i, axis=1)].std(ddof=1) for i in range(n)])
    return rep.std(ddof=1), np.sqrt((n - 1) * np.mean((se_i - se_i.mean()) ** 2)), se_i


def ols(X, y):
    """Least squares coefficients."""
    return np.linalg.lstsq(X, y, rcond=None)[0]


def boot_lm(X, y, method, B, rng):
    """Bootstrap standard errors of a regression: method 'cases' or 'residuals'."""
    n, beta = len(y), ols(X, y)
    hat = np.einsum("ij,ji->i", X, np.linalg.pinv(X))           # leverages
    r = (y - X @ beta) / np.sqrt(1 - hat)                       # modified residuals
    r -= r.mean()
    rep = np.empty((B, X.shape[1]))
    for b in range(B):
        i = rng.integers(0, n, size=n)
        rep[b] = ols(X[i], y[i]) if method == "cases" else ols(X, X @ beta + r[i])
    return rep.std(axis=0, ddof=1)


if __name__ == "__main__":
    rng = np.random.default_rng(4750)

    # Examples 8.6 and 8.7: patch data, ratio of means
    y = np.array([-1200, 2601, -2705, 1982, -1290, 351, -638, -2719])
    z = np.array([8406, 2342, 8187, 8459, 4795, 3516, 4796, 10238])
    patch = np.column_stack([y, z])

    def ratio(d):
        return d[:, 0].mean() / d[:, 1].mean()

    theta, bias, se, rep = jackknife(patch, ratio)
    print(f"patch ratio {theta:.4f}, bias {bias:.6f}, se {se:.6f}")
    assert np.isclose(bias, 0.008002488) and np.isclose(se, 0.1055278)
    print("influence values:", np.round(7 * (theta - rep), 3))

    # group activity: the correction of the plug-in variance is exact
    x = np.array([2, 6, 6, 10, 26])
    theta, bias, se, rep = jackknife(x, np.var)                 # np.var divides by n
    print("\nactivity: replicates", rep, "corrected", theta - bias, "se", round(se, 2))
    assert np.isclose(theta - bias, np.var(x, ddof=1))

    # Example 8.8: failure for the median
    x = np.array([29, 79, 41, 86, 91, 5, 50, 83, 51, 42])
    boot = np.median(x[rng.integers(0, 10, size=(5000, 10))], axis=1)
    print("\nmedian: jackknife se", jackknife(x, np.median)[2], " bootstrap se", round(boot.std(ddof=1), 2))

    # Examples 9.1 and 9.2: how accurate is the bootstrap standard error?
    se_boot, se_se, se_i = jack_after_boot(patch, ratio, 5000, rng)
    print(f"\nbootstrap se {se_boot:.3f}, its standard error {se_se:.3f}")
    print("without person i:", np.round(se_i, 3))

    # Examples 9.5 and 9.7 with simulated data whose variance grows with x
    x = np.linspace(0, 1, 60)
    X = np.column_stack([np.ones(60), x])
    y = 1 + 2 * x + x**3 * rng.normal(0, 3, size=60)
    print("\nse of (intercept, slope), variance not constant:")
    for method in ("cases", "residuals"):
        print(f"  {method:>9}:", np.round(boot_lm(X, y, method, 2000, rng), 3))
