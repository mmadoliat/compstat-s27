"""MATH 4750 / MSSC 5750, Lecture 6: generating random variables (Python supplement).

Pseudo-random numbers, the inverse transform method (continuous and discrete)
and the acceptance-rejection method. Every generator is checked against the
theory.
Run with:  python 06-rv-gen.py
"""
import numpy as np
from scipy import stats


def lcg(n, seed, a, c, m):
    """Linear congruential generator: x[k+1] = (a x[k] + c) mod m."""
    x = [seed]
    for _ in range(n - 1):
        x.append((a * x[-1] + c) % m)
    return np.array(x)


def r_inverse(n, qf, rng):
    """Inverse transform method: send uniform numbers through the quantile function."""
    return qf(rng.uniform(size=n))


def r_discrete(n, x, p, rng):
    """Deliver x[i] when F(x[i-1]) < u <= F(x[i])."""
    cdf = np.cumsum(p)
    cdf[-1] = 1.0                                   # protect against rounding
    return np.asarray(x)[np.searchsorted(cdf, rng.uniform(size=n), side="left")]


def r_logarithmic(n, theta, rng):
    """Example 3.6: store the cdf, then search it for every uniform number."""
    k = np.arange(1, int(np.ceil(-16 / np.log10(theta))) + 1)
    a = -1 / np.log(1 - theta)
    pmf = np.exp(np.log(a) + k * np.log(theta) - np.log(k))
    return np.searchsorted(np.cumsum(pmf), rng.uniform(size=n), side="left") + 1


def accept_reject(n, target, r_prop, d_prop, c, rng):
    """Propose from g, accept with probability f(y) / (c g(y))."""
    x, tried = np.empty(0), 0
    while len(x) < n:
        y = r_prop(int(np.ceil(1.2 * c * (n - len(x)))) + 10)
        ratio = target(y) / (c * d_prop(y))
        if np.any(ratio > 1 + 1e-8):
            raise ValueError("c is too small")
        keep = np.flatnonzero(rng.uniform(size=len(y)) < ratio)[: n - len(x)]
        tried += keep[-1] + 1 if len(x) + len(keep) == n else len(y)
        x = np.concatenate([x, y[keep]])
    return x, tried


if __name__ == "__main__":
    rng = np.random.default_rng(4750)

    # a generator that you can run by hand: period 16
    x = lcg(17, seed=7, a=5, c=3, m=16)
    print("LCG:", x)
    assert x[0] == x[16] and len(set(x[:16])) == 16

    # Example 3.2: f(x) = 3 x^2 on (0, 1), so F^{-1}(u) = u^(1/3)
    x = r_inverse(10_000, lambda u: u ** (1 / 3), rng)
    print("Example 3.2: mean", x.mean().round(3), "theory", 3 / 4)
    assert stats.kstest(x, lambda q: q**3).pvalue > 0.001

    # Example 3.3: exponential with mean 5
    x = r_inverse(10_000, lambda u: -5 * np.log(1 - u), rng)
    q = [0.1, 0.5, 0.9]
    print("Example 3.3: quantiles", np.quantile(x, q).round(2), "theory", stats.expon.ppf(q, scale=5).round(2))

    # Example 3.5: geometric, number of failures before the first success
    p, n = 0.25, 10_000
    k = np.floor(np.log(1 - rng.uniform(size=n)) / np.log(1 - p)).astype(int)
    print("Example 3.5:", (np.bincount(k)[:5] / n).round(3), "theory", (p * (1 - p) ** np.arange(5)).round(3))

    # Example 3.6: logarithmic distribution with theta = 0.5
    x, j = r_logarithmic(n, 0.5, rng), np.arange(1, 6)
    print("Example 3.6:", (np.bincount(x)[1:6] / n).round(3), "theory", (0.5**j / j / np.log(2)).round(3))

    # Example 3.7: Beta(2, 2) by acceptance-rejection, two choices of c
    def beta22(x):
        return 6 * x * (1 - x)

    for c in (6, 1.5):
        x, tried = accept_reject(n, beta22, lambda m: rng.uniform(size=m), np.ones_like, c, rng)
        print(f"Example 3.7: c = {c}: {tried} tries for {n} values, rate {n / tried:.3f}, 1/c = {1 / c:.3f}")
        assert stats.kstest(x, stats.beta(2, 2).cdf).pvalue > 0.001

    # the group activity: party sizes, both methods
    f = np.array([0.10, 0.25, 0.20, 0.25, 0.15, 0.05])
    inv = r_discrete(n, np.arange(1, 7), f, rng)
    acc, tried = accept_reject(n, lambda y: f[y - 1], lambda m: rng.integers(1, 7, size=m),
                               lambda y: np.full(len(y), 1 / 6), 1.5, rng)
    print("activity: f        ", f)
    print("activity: inverse  ", np.bincount(inv, minlength=7)[1:] / n)
    print("activity: acc.-rej.", np.bincount(acc.astype(int), minlength=7)[1:] / n, "tries per value:", tried / n)
