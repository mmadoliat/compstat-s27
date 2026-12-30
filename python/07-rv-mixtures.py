"""MATH 4750 / MSSC 5750, Lecture 7: transformations, mixtures and
multivariate generators (Python supplement).

Box-Muller, Beta from two gammas, sums against mixtures, multivariate normal
vectors with three factorizations of the covariance matrix, multivariate
normal mixtures, and uniform points on a sphere.
Run with:  python 07-rv-mixtures.py
"""
import numpy as np
from scipy import stats


def box_muller(n, rng):
    """Two independent standard normal samples from two uniform samples."""
    u, v = 1 - rng.uniform(size=n), rng.uniform(size=n)
    r = np.sqrt(-2 * np.log(u))
    return r * np.cos(2 * np.pi * v), r * np.sin(2 * np.pi * v)


def r_logarithmic(n, theta, rng):
    """Example 3.9: no loop and no stored cdf."""
    u, v = rng.uniform(size=n), 1 - rng.uniform(size=n)
    return np.floor(1 + np.log(v) / np.log1p(-((1 - theta) ** u))).astype(int)


def r_norm_mix(n, p, mean, sd, rng):
    """Choose a component for every draw, then draw once from that component."""
    k = rng.choice(len(p), size=n, p=p)
    return rng.normal(np.asarray(mean)[k], np.asarray(sd)[k])


def r_mvn(n, mu, Sigma, rng, method="chol"):
    """Rows of Z Q + mu are N(mu, Sigma) when Q^T Q = Sigma."""
    if method == "eigen":
        lam, V = np.linalg.eigh(Sigma)
        Q = V @ np.diag(np.sqrt(np.maximum(lam, 0))) @ V.T
    elif method == "svd":
        U, d, Vt = np.linalg.svd(Sigma)
        Q = U @ np.diag(np.sqrt(d)) @ Vt
    else:
        Q = np.linalg.cholesky(Sigma).T            # numpy returns the LOWER factor
    return rng.standard_normal((n, len(mu))) @ Q + np.asarray(mu)


def loc_mix(n, p, mu1, mu2, Sigma, rng):
    """Example 3.20: every row chooses its own component."""
    first = rng.uniform(size=n) < p
    means = np.where(first[:, None], mu1, mu2)
    return means + r_mvn(n, np.zeros(len(mu1)), Sigma, rng)


def r_sphere(n, d, rng):
    """Normal vectors divided by their lengths."""
    Z = rng.standard_normal((n, d))
    return Z / np.linalg.norm(Z, axis=1, keepdims=True)


if __name__ == "__main__":
    rng = np.random.default_rng(4750)
    n = 20_000

    z1, z2 = box_muller(n, rng)
    print("Box-Muller: mean, sd, correlation:", np.round([z1.mean(), z1.std(), np.corrcoef(z1, z2)[0, 1]], 3))
    assert stats.kstest(z1, "norm").pvalue > 0.001

    u, v = rng.gamma(3, size=n), rng.gamma(2, size=n)             # Example 3.8
    assert stats.kstest(u / (u + v), stats.beta(3, 2).cdf).pvalue > 0.001

    x, k = r_logarithmic(n, 0.5, rng), np.arange(1, 6)            # Example 3.9
    print("Example 3.9:", (np.bincount(x)[1:6] / n).round(3), "theory", (0.5**k / k / np.log(2)).round(3))

    # two riders, two buses: sum, average and mixture
    x1, x2 = rng.normal(20, 2, n), rng.normal(35, 3, n)
    mix = r_norm_mix(n, [0.5, 0.5], [20, 35], [2, 3], rng)
    for name, w in {"sum": x1 + x2, "average": (x1 + x2) / 2, "mixture": mix}.items():
        print(f"{name:>8}: mean {w.mean():6.2f}, sd {w.std():5.2f}")
    within, between = np.mean([2**2, 3**2]), np.mean((np.array([20, 35]) - 27.5) ** 2)
    print("mixture sd by hand:", round(np.sqrt(within + between), 2))
    assert abs(mix.std() - np.sqrt(within + between)) < 0.15

    # Example 3.13: five gamma components (numpy uses the scale = 1 / rate)
    p, lam = np.array([0.1, 0.2, 0.2, 0.3, 0.2]), np.array([1, 1.5, 2, 2.5, 3])
    x = rng.gamma(3, 1 / lam[rng.choice(5, size=n, p=p)])
    print("Example 3.13: mean", x.mean().round(3), "theory", round(float(np.sum(p * 3 / lam)), 3))

    # Example 3.15: Poisson-gamma mixture is negative binomial
    x = rng.poisson(rng.gamma(4, 1 / 3, size=n))
    print("Example 3.15:", (np.bincount(x)[:5] / n).round(3), "theory", stats.nbinom(4, 3 / 4).pmf(range(5)).round(3))

    # Examples 3.16 to 3.18: three factorizations, the same distribution
    mu, Sigma = np.array([10, 20]), np.array([[4.0, 2.0], [2.0, 5.0]])
    for method in ("eigen", "svd", "chol"):
        X = r_mvn(n, mu, Sigma, rng, method)
        print(f"{method:>5}: mean {X.mean(axis=0).round(2)}, cov {np.cov(X, rowvar=False).round(2).tolist()}")
        assert np.abs(np.cov(X, rowvar=False) - Sigma).max() < 0.3

    X = loc_mix(n, 0.5, np.zeros(4), np.arange(2, 6), np.eye(4), rng)          # Example 3.20
    print("Example 3.20: mean", X.mean(axis=0).round(2), "theory", [1.0, 1.5, 2.0, 2.5])

    U = r_sphere(n, 3, rng)                                                    # Example 3.21
    assert np.allclose(np.sum(U**2, axis=1), 1)
    print("sphere: mean of the coordinates", U.mean(axis=0).round(3))
