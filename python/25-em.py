"""MATH 4750 / MSSC 5750, Lecture 25: the EM algorithm (Python supplement).

The two-way table with an empty cell, the genetic linkage model, the two coins
of the group activity, and a normal mixture for the Old Faithful waiting times,
including the choice of the number of components with BIC.
Run with:  python 25-em.py      (in the folder python/ of the course repository)
"""
from pathlib import Path

import numpy as np
from scipy.special import logsumexp
from scipy.stats import binom, norm


def em_step(y, prob, mu, sigma):
    """One E step and one M step for a normal mixture; loglik belongs to the input."""
    L = np.log(prob) + norm.logpdf(y[:, None], mu, sigma)      # n x J matrix
    log_f = logsumexp(L, axis=1, keepdims=True)
    p_hat = np.exp(L - log_f)                                  # E step
    n_j = p_hat.sum(axis=0)                                    # M step
    mu = (p_hat * y[:, None]).sum(axis=0) / n_j
    sigma = np.sqrt((p_hat * (y[:, None] - mu) ** 2).sum(axis=0) / n_j)
    return n_j / len(y), mu, sigma, log_f.sum()


def em_normal_mix(y, k, sd_min=1.0, tol=1e-8, max_iter=2000):
    """EM from quantiles as starting means, with a lower limit for sigma."""
    prob = np.full(k, 1 / k)
    mu = np.quantile(y, (np.arange(k) + 0.5) / k)
    sigma = np.full(k, y.std(ddof=1) / k)
    trace = []
    for _ in range(max_iter):
        prob, mu, sigma, loglik = em_step(y, prob, mu, sigma)
        sigma = np.maximum(sigma, sd_min)
        trace.append(loglik)
        if len(trace) > 1 and trace[-1] - trace[-2] < tol:
            break
    bic = (3 * k - 1) * np.log(len(y)) - 2 * trace[-1]
    return prob, mu, sigma, np.array(trace), bic


def em_linkage(y, theta, steps):
    """Genetic linkage model: returns all iterates."""
    path = [theta]
    for _ in range(steps):
        x2 = y[0] * (theta / 4) / (1 / 2 + theta / 4)          # E step
        theta = (x2 + y[3]) / (x2 + y[1] + y[2] + y[3])        # M step
        path.append(theta)
    return np.array(path)


if __name__ == "__main__":
    # Example 12.1: fill in, estimate, repeat
    Y = np.array([[10, 15, 17], [22, 23, np.nan]])
    Y[1, 2] = np.nanmean(Y)
    for _ in range(60):
        m = Y.mean()
        alpha, beta = Y.mean(axis=1) - m, Y.mean(axis=0) - m
        Y[1, 2] = m + alpha[1] + beta[2]
    print("Example 12.1: missing cell", round(Y[1, 2], 4), " mu", round(m, 4))
    assert np.isclose(Y[1, 2], 27)

    # Example 12.2: genetic linkage
    path = em_linkage([125, 18, 20, 34], 4 * 34 / 197, 20)
    print("Example 12.2:", np.round(path[:5], 5), "...", round(path[-1], 5))
    assert np.isclose(path[-1], 0.6268215)

    # group activity: two coins, five tosses per round
    h = np.array([5, 4, 3, 2, 1, 1])
    a, b = 2 / 3, 1 / 3
    for k in range(50):
        fa, fb = binom.pmf(h, 5, a), binom.pmf(h, 5, b)
        p = fa / (fa + fb)                                     # E step
        a, b = (p * h).sum() / (5 * p.sum()), ((1 - p) * h).sum() / (5 * (1 - p).sum())
        if k == 0:
            print("coins: P(A) =", np.round(p, 3), " first M step", round(a, 3), round(b, 3))
            assert np.isclose(a, 0.7331, atol=1e-4) and np.isclose(b, 0.3225, atol=1e-4)
    print("coins: final", round(a, 4), round(b, 4))

    # Example 12.3: Old Faithful waiting times
    data = Path(__file__).resolve().parent.parent / "slides" / "data" / "geyser.csv"
    header = data.open().readline().replace('"', "").strip().split(",")
    waiting = np.loadtxt(data, delimiter=",", skiprows=1)[:, header.index("waiting")]
    prob, mu, sigma = np.array([0.3, 0.7]), np.array([55.0, 80.0]), np.array([4.0, 7.0])
    trace = []
    for _ in range(40):
        prob, mu, sigma, loglik = em_step(waiting, prob, mu, sigma)
        trace.append(loglik)
    print("Example 12.3: prob", np.round(prob, 3), "mean", np.round(mu, 3), "sd", np.round(sigma, 3))
    assert np.all(np.diff(trace) > -1e-8)                      # never goes down
    assert np.allclose(np.r_[mu, sigma], [54.203, 80.360, 4.952, 7.508], atol=2e-3)

    bic = {k: round(float(em_normal_mix(waiting, k)[-1]), 1) for k in range(1, 6)}
    print("BIC by number of components:", bic, " best:", min(bic, key=bic.get))
    assert min(bic, key=bic.get) == 2
