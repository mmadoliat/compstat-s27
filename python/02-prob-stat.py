"""MATH 4750 / MSSC 5750, Lecture 2: probability and statistics review (Python supplement).

Conditional mean and variance for the dice and coins game, the Poisson-gamma
mixture, bias / se / MSE of two variance estimators, Bayes' theorem by
simulation, and a finite Markov chain with its stationary distribution.
Run with:  python 02-prob-stat.py
"""
import numpy as np
from scipy import stats

rng = np.random.default_rng(4750)


def mc_summary(estimates, truth):
    """Mean, bias, standard error and MSE of simulated estimates."""
    e = np.asarray(estimates)
    return {"mean": e.mean(), "bias": e.mean() - truth, "se": e.std(ddof=1),
            "mse": np.mean((e - truth) ** 2)}


def markov_chain(n, P, init=0):
    """States 0, ..., k-1 of a chain of length n with transition matrix P."""
    x = np.empty(n, dtype=int)
    x[0] = init
    for t in range(1, n):
        x[t] = rng.choice(len(P), p=P[x[t - 1]])
    return x


def stationary(P):
    """Solve pi = pi P together with sum(pi) = 1."""
    k = len(P)
    A = np.vstack([P.T - np.eye(k), np.ones(k)])
    b = np.append(np.zeros(k), 1.0)
    return np.linalg.lstsq(A, b, rcond=None)[0]


if __name__ == "__main__":
    # two dice, then as many coins as the dice show
    m = 100_000
    N = rng.integers(1, 7, size=m) + rng.integers(1, 7, size=m)
    X = rng.binomial(N, 0.5)
    groups = [X[N == n] for n in range(2, 13)]
    w = np.array([len(g) for g in groups]) / m
    within = np.sum(w * [g.var() for g in groups])
    between = np.sum(w * (np.array([g.mean() for g in groups]) - X.mean()) ** 2)
    print(f"mean {X.mean():.3f} (3.5), var {X.var():.3f} (3.208), "
          f"within {within:.3f} (1.75), between {between:.3f} (1.458)")
    assert np.isclose(within + between, X.var())       # exact for the simulated values

    # one die: exact distribution by the law of total probability
    p_x = np.mean([stats.binom.pmf(np.arange(7), n, 0.5) for n in range(1, 7)], axis=0)
    mean = np.sum(np.arange(7) * p_x)
    print("one die: mean", mean, " var", round(np.sum((np.arange(7) - mean) ** 2 * p_x), 3))

    # a Poisson variable with a gamma rate is negative binomial
    r, beta = 4, 2
    x = rng.poisson(rng.gamma(shape=r, scale=1 / beta, size=m))
    exact = stats.nbinom.pmf(np.arange(4), r, beta / (1 + beta))
    print("mixture  ", np.round([np.mean(x == k) for k in range(4)], 3))
    print("NegBin   ", np.round(exact, 3))

    # divisor n - 1 against divisor n
    s2 = rng.normal(0, 2, size=(50_000, 10)).var(axis=1, ddof=1)
    for name, est in {"S2": s2, "MLE": 0.9 * s2}.items():
        print(name, {k: round(float(v), 3) for k, v in mc_summary(est, 4).items()})

    # Bayes' theorem: conditioning = keeping a subset
    phishing = rng.random(1_000_000) < 0.01
    flagged = rng.random(1_000_000) < np.where(phishing, 0.95, 0.04)
    print("P(phishing | flagged):", round(phishing[flagged].mean(), 3), " exact", round(0.0095 / 0.0491, 3))

    # Example 2.7: DNA mutations
    P = np.full((4, 4), 0.1) + 0.6 * np.eye(4)
    print("first row of P^16:", np.round(np.linalg.matrix_power(P, 16)[0], 4))
    chain = markov_chain(20_000, P)
    print("time in each state:", np.bincount(chain) / len(chain), " stationary:", np.round(stationary(P), 4))
    assert np.allclose(stationary(np.array([[0.8, 0.2], [0.4, 0.6]])), [2 / 3, 1 / 3])
