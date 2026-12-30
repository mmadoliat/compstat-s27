"""MATH 4750 / MSSC 5750, Lecture 16: the bootstrap (Python supplement).

Bootstrap standard error, bias and confidence intervals (normal, basic,
percentile, BCa) for the correlation in the law school data, and
leave-one-out cross-validation for four regression models.
Run with:  python 16-bootstrap.py
"""
import numpy as np
from scipy.stats import norm

lsat = np.array([576, 635, 558, 578, 666, 580, 555, 661, 651, 605, 653, 575, 545, 572, 594])
gpa = np.array([3.39, 3.30, 2.81, 3.03, 3.44, 3.07, 3.00, 3.43, 3.36, 3.13, 3.12, 2.74, 2.76, 2.88, 2.96])


def corr(d):
    """Correlation of the two columns of d."""
    return np.corrcoef(d[:, 0], d[:, 1])[0, 1]


def boot_replicates(x, statistic, B=2000, rng=None):
    """Resample the rows of x with replacement and recompute the statistic."""
    rng = np.random.default_rng() if rng is None else rng
    n = len(x)
    return np.array([statistic(x[rng.integers(0, n, size=n)]) for _ in range(B)])


def boot_ci(x, statistic, replicates, level=0.95):
    """Normal, basic, percentile and BCa intervals from the same replicates."""
    theta, a = statistic(x), (1 - level) / 2
    lo, hi = np.quantile(replicates, [a, 1 - a])
    z = norm.ppf([a, 1 - a])
    z0 = norm.ppf(np.mean(replicates < theta))                     # bias correction
    jack = np.array([statistic(np.delete(x, i, axis=0)) for i in range(len(x))])
    d = jack.mean() - jack
    acc = np.sum(d**3) / (6 * np.sum(d**2) ** 1.5)                 # acceleration
    adj = norm.cdf(z0 + (z0 + z) / (1 - acc * (z0 + z)))
    return {
        "normal": theta + z * replicates.std(ddof=1),
        "basic": np.array([2 * theta - hi, 2 * theta - lo]),
        "percentile": np.array([lo, hi]),
        "bca": np.quantile(replicates, adj),
    }


def loocv(X, y, back=lambda v: v, y_original=None):
    """Leave-one-out mean squared prediction error of least squares."""
    y_original = y if y_original is None else y_original
    errors = []
    for k in range(len(y)):
        keep = np.arange(len(y)) != k
        beta, *_ = np.linalg.lstsq(X[keep], y[keep], rcond=None)
        errors.append(y_original[k] - back(X[k] @ beta))
    return float(np.mean(np.square(errors)))


if __name__ == "__main__":
    law = np.column_stack([lsat, gpa])
    rng = np.random.default_rng(4750)
    r_star = boot_replicates(law, corr, B=2000, rng=rng)
    print(f"r = {corr(law):.4f}, se = {r_star.std(ddof=1):.4f}, bias = {r_star.mean() - corr(law):.4f}")
    for name, ci in boot_ci(law, corr, r_star).items():
        print(f"{name:>10}: ({ci[0]:.3f}, {ci[1]:.3f})")

    # exact check: with n = 6 all 6^6 bootstrap samples can be listed
    minutes = np.array([5, 8, 10, 14, 20, 45])
    grid = np.stack(np.meshgrid(*[minutes] * 6), axis=-1).reshape(-1, 6)
    assert len(grid) == 6**6
    assert np.isclose(grid.mean(axis=1).std(), minutes.std() / np.sqrt(6))
    print("exact se of the median:", round(np.median(grid, axis=1).std(ddof=1), 3))

    # leave-one-out cross-validation (simulated data in the shape of the iron example)
    x = rng.uniform(10, 32, size=53)
    y = 20 - 1.1 * x + 0.05 * x**2 + rng.normal(0, 1.5, size=53)
    one = np.ones_like(x)
    print("LOOCV linear   :", round(loocv(np.column_stack([one, x]), y), 2))
    print("LOOCV quadratic:", round(loocv(np.column_stack([one, x, x**2]), y), 2))
