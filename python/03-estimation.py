"""MATH 4750 / MSSC 5750, Lecture 3: point estimation (Python supplement).

Method of moments and maximum likelihood for the gamma distribution, a
comparison of the two by simulation, the binomial Bayes estimator, and the
taxi game (moments, maximum likelihood, and Bayes for the largest number).
Run with:  python 03-estimation.py
"""
import numpy as np
from scipy import optimize, stats

rng = np.random.default_rng(4750)


def gamma_mom(x):
    """Method of moments: match the mean and the variance (divisor n)."""
    return np.array([x.mean() ** 2 / x.var(), x.mean() / x.var()])


def gamma_mle(x):
    """Minimize the negative log-likelihood, starting at the moment estimates."""
    def nll(theta):
        return -stats.gamma.logpdf(x, a=theta[0], scale=1 / theta[1]).sum()

    return optimize.minimize(nll, gamma_mom(x), method="L-BFGS-B", bounds=[(1e-6, None)] * 2).x


def binom_bayes(y, n, alpha=1, beta=1, level=0.95):
    """Posterior mean, variance and credible interval for a proportion."""
    post = stats.beta(alpha + y, beta + n - y)
    return post.mean(), post.var(), post.interval(level)


def taxi_estimates(x, lo=20, hi=200):
    """Moments, maximum likelihood, and Bayes (uniform prior on lo, ..., hi)."""
    n, largest = len(x), max(x)
    N = np.arange(max(lo, largest), hi + 1, dtype=float)
    return np.array([2 * np.mean(x) - 1, largest, np.sum(N * N**-n) / np.sum(N**-n)])


if __name__ == "__main__":
    x = rng.gamma(shape=3, scale=1 / 2, size=200)          # numpy uses the scale 1 / rate
    mle = gamma_mle(x)
    print("MOM", gamma_mom(x).round(3), " MLE", mle.round(3), " (truth 3, 2)")
    assert np.isclose(mle[0] / mle[1], x.mean(), rtol=1e-3)  # one likelihood equation

    est = np.array([[gamma_mom(s)[0], gamma_mle(s)[0]] for s in rng.gamma(3, 1 / 2, size=(500, 50))])
    print("shape, n = 50: bias", (est.mean(axis=0) - 3).round(3), " mse", np.mean((est - 3) ** 2, axis=0).round(3))

    # products of densities underflow, sums of logarithms do not
    y = rng.normal(5, 1, size=1000)
    print("likelihood", np.prod(stats.norm.pdf(y, 5)), " log-likelihood", stats.norm.logpdf(y, 5).sum().round(1))

    mean, var, interval = binom_bayes(7, 10, 2, 2)
    print(f"posterior mean {mean:.4f}, var {var:.5f}, interval ({interval[0]:.3f}, {interval[1]:.3f})")
    p = np.arange(0.0005, 1, 0.001)                        # the same with a grid, no formula
    post = stats.binom.pmf(7, 10, p) * stats.beta.pdf(p, 2, 2)
    assert np.isclose(np.sum(p * post) / post.sum(), mean, atol=1e-4)

    print("five taxis:", taxi_estimates([14, 57, 92, 23, 71]).round(1))
    N_true = rng.integers(20, 201, size=20_000)
    err = np.array([taxi_estimates(rng.integers(1, N + 1, size=4)) - N for N in N_true])
    print("taxi game, MOM / MLE / Bayes: bias", err.mean(axis=0).round(1), " rmse", np.sqrt(np.mean(err**2, axis=0)).round(1))
    assert np.all(err[:, 1] <= 0)                          # the MLE is never too large
