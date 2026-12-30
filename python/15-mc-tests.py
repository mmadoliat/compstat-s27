"""MATH 4750 / MSSC 5750, Lecture 15: Monte Carlo methods for tests (Python supplement).

Empirical Type I error rate and power of the t test (Rizzo, Examples 7.7 and
7.9), the skewness test of normality (7.8, 7.10), the Count Five test
(7.12 to 7.16), and the sample size of the taste test from the group activity.
Run with:  python 15-mc-tests.py
"""
import numpy as np
from scipy import stats


def rejection_rate(reject):
    """Proportion of rejections and its standard error."""
    p = np.mean(reject)
    return p, np.sqrt(p * (1 - p) / len(reject))


def skewness(x):
    """Sample skewness of every row of x."""
    d = x - x.mean(axis=1, keepdims=True)
    return np.mean(d**3, axis=1) / np.mean(d**2, axis=1) ** 1.5


def skewness_cv(n, alpha, exact_variance=True):
    """Critical value for |skewness| from the normal approximation."""
    v = 6 * (n - 2) / ((n + 1) * (n + 3)) if exact_variance else 6 / n
    return stats.norm.ppf(1 - alpha / 2, scale=np.sqrt(v))


def count_five(x, y):
    """Count Five test for every row: True if equal variances are rejected."""
    x = x - x.mean(axis=1, keepdims=True)
    y = y - y.mean(axis=1, keepdims=True)

    def outside(a, b):
        return np.sum((a > b.max(axis=1, keepdims=True)) | (a < b.min(axis=1, keepdims=True)), axis=1)

    return np.maximum(outside(x, y), outside(y, x)) > 5


def taste_test(n, p, alpha=0.05):
    """Cutoff and power of the binomial test of p = 0.5 against p > 0.5."""
    k = np.arange(n + 2)
    cutoff = k[stats.binom.sf(k - 1, n, 0.5) <= alpha].min()     # sf(k - 1) = P(X >= k)
    return cutoff, stats.binom.sf(cutoff - 1, n, p)


if __name__ == "__main__":
    rng = np.random.default_rng(4750)
    n, m, mu0, sigma = 20, 10_000, 500, 100

    # Examples 7.7 and 7.9: t test, Type I error rate (mu = 500) and power
    print("t test of mu = 500 against mu > 500")
    for mu in [500, 520, 540, 560, 580]:
        x = rng.normal(mu, sigma, size=(m, n))
        p = stats.ttest_1samp(x, mu0, axis=1, alternative="greater").pvalue
        power, se = rejection_rate(p <= 0.05)
        exact = stats.nct.sf(stats.t.ppf(0.95, n - 1), n - 1, (mu - mu0) * np.sqrt(n) / sigma)
        print(f"  mu = {mu}: {power:.3f} (se {se:.3f}), exact {exact:.3f}")
        assert abs(power - exact) < 4 * np.sqrt(exact * (1 - exact) / m)

    # Example 7.8: Type I error rate of the skewness test
    print("\nskewness test, nominal level 0.05 (variance 6/n, exact variance)")
    for size in [10, 20, 30, 50, 100, 500]:
        s = np.abs(skewness(rng.normal(size=(m, size))))
        rates = [np.mean(s >= skewness_cv(size, 0.05, exact)) for exact in (False, True)]
        print(f"  n = {size:3d}: {rates[0]:.3f}  {rates[1]:.3f}")

    # Example 7.10: power against the contaminated normal
    print("\nskewness test against contaminated normal data, level 0.10, n = 30")
    for eps in [0, 0.05, 0.15, 0.5, 1]:
        scale = rng.choice([1.0, 10.0], size=(m, 30), p=[1 - eps, eps])
        s = np.abs(skewness(rng.normal(0, scale)))
        print(f"  eps = {eps:4.2f}: {np.mean(s >= skewness_cv(30, 0.10)):.3f}")

    # Examples 7.14 to 7.16: Count Five
    print("\nCount Five")
    for n1, n2, s2 in [(20, 20, 1), (20, 30, 1), (20, 50, 1), (20, 20, 1.5)]:
        rate, se = rejection_rate(count_five(rng.normal(size=(m, n1)), rng.normal(0, s2, size=(m, n2))))
        print(f"  n = {n1}, {n2}, sd ratio {s2}: {rate:.3f} (se {se:.3f})")

    # group activity: smallest study with power 0.80 at p = 0.75
    size = next(k for k in range(10, 100) if taste_test(k, 0.75)[1] >= 0.8)
    cutoff, power = taste_test(size, 0.75)
    print(f"\ntaste test: n = {size}, reject if {cutoff} or more are correct, power {power:.3f}")
    assert (size, cutoff) == (23, 16)
