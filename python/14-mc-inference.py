"""MATH 4750 / MSSC 5750, Lecture 14: Monte Carlo methods in inference (Python supplement).

Monte Carlo estimates with standard errors (Rizzo, Example 7.1), the MSE of
trimmed means for normal and contaminated data (7.2, 7.3), and the empirical
confidence level of an interval for a variance (7.4 to 7.6).
Run with:  python 14-mc-inference.py
"""
import numpy as np
from scipy.stats import binom, chi2


def mc_mean(g):
    """Monte Carlo estimate and standard error from the replicates g."""
    g = np.asarray(g, dtype=float)
    return g.mean(), g.std(ddof=1) / np.sqrt(len(g))


def mc_mse(estimates, theta):
    """Estimated MSE, its standard error, and the bias."""
    error = np.asarray(estimates) - theta
    mse, se = mc_mean(error**2)              # the MSE is a mean of squared errors
    return mse, se, error.mean()


def contaminated(m, n, p, rng):
    """m samples of size n from p N(0, 1) + (1 - p) N(0, 100), one per row."""
    sigma = rng.choice([1.0, 10.0], size=(m, n), p=[p, 1 - p])
    return rng.normal(0, sigma)


def trimmed_mean(x, k):
    """Level-k trimmed mean of every row of x."""
    n = x.shape[1]
    return np.sort(x, axis=1)[:, k:n - k].mean(axis=1)


def variance_ucl(x, alpha=0.05):
    """Upper confidence limit for the variance (normal theory), for every row."""
    n = x.shape[1]
    return (n - 1) * x.var(axis=1, ddof=1) / chi2.ppf(alpha, n - 1)


if __name__ == "__main__":
    rng = np.random.default_rng(4750)

    # Example 7.1: E|X1 - X2| for two standard normal variables
    x = rng.normal(size=(10_000, 2))
    est, se = mc_mean(np.abs(x[:, 0] - x[:, 1]))
    exact = 2 / np.sqrt(np.pi)
    print(f"E|X1 - X2|: {est:.4f} (se {se:.4f}), exact {exact:.4f}")
    assert abs(est - exact) < 4 * se

    # Examples 7.2 and 7.3: n * MSE of trimmed means
    n, m = 20, 10_000
    print("\n k   normal   p=0.95   p=0.90   (n x MSE)")
    data = {p: contaminated(m, n, p, rng) for p in (1.0, 0.95, 0.90)}
    for k in range(10):
        row = [n * mc_mse(trimmed_mean(data[p], k), 0)[0] for p in data]
        print(f"{k:2d} " + " ".join(f"{v:8.3f}" for v in row))
    assert np.allclose(trimmed_mean(data[1.0], 9), np.median(data[1.0], axis=1))

    # Examples 7.5 and 7.6: is it really a 95% interval? (true variance 4)
    print()
    samples = {"normal": rng.normal(0, 2, size=(m, n)), "chi-square(2)": rng.chisquare(2, size=(m, n))}
    for name, x in samples.items():
        level, _ = mc_mean(variance_ucl(x) > 4)
        print(f"{name:>14}: empirical level {level:.3f} (se {np.sqrt(level * (1 - level) / m):.4f})")

    # group activity: exact level of the "95%" interval for P(six), 10 rolls
    y = np.arange(11)
    p_hat = y / 10
    hit = np.abs(p_hat - 1 / 6) <= 1.96 * np.sqrt(p_hat * (1 - p_hat) / 10)
    level = binom.pmf(y[hit], 10, 1 / 6).sum()
    print("\ndice: y with a hit:", y[hit], " true level:", round(level, 3))
    assert list(y[hit]) == [1, 2, 3, 4]
