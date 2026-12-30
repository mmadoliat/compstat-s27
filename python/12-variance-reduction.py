"""MATH 4750 / MSSC 5750, Lecture 12: variance reduction (Python supplement).

Antithetic variables (Example 6.6), control variates (Examples 6.7 to 6.10,
by hand and by least squares), and the three estimates of the group activity.
Run with:  python 12-variance-reduction.py
"""
import numpy as np
from scipy.integrate import quad
from scipy.stats import norm


def mc_antithetic(g, a, b, m=10_000, rng=None):
    """Average g over m/2 antithetic pairs x, a + b - x; se from the pair means."""
    rng = np.random.default_rng() if rng is None else rng
    x = rng.uniform(a, b, size=m // 2)
    y = (b - a) * (g(x) + g(a + b - x)) / 2
    return {"estimate": y.mean(), "se": y.std(ddof=1) / np.sqrt(len(y))}


def mc_control(g, controls, means, a, b, m=10_000, rng=None):
    """Control-variate estimate: least squares prediction at the known means."""
    rng = np.random.default_rng() if rng is None else rng
    x = rng.uniform(a, b, size=m)
    y = (b - a) * g(x)
    F = np.column_stack([np.ones(m)] + [f(x) for f in controls])
    beta, *_ = np.linalg.lstsq(F, y, rcond=None)
    mse = np.sum((y - F @ beta) ** 2) / (m - F.shape[1])
    return {"estimate": beta @ np.r_[1, means], "se": np.sqrt(mse / m), "c_star": -beta[1:],
            "reduction": 100 * (1 - mse / y.var(ddof=1))}


def phi(x, u):
    """Normal cdf for x > 0 from uniform numbers (one estimate per row of u)."""
    return 0.5 + np.mean(x * np.exp(-((u * x) ** 2) / 2), axis=-1) / np.sqrt(2 * np.pi)


if __name__ == "__main__":
    rng = np.random.default_rng(4750)

    # Example 6.6: antithetic estimate of Phi(1.95), 1000 repetitions with R = 1000
    simple = phi(1.95, rng.uniform(size=(1000, 1000)))
    u = rng.uniform(size=(1000, 500))
    anti = phi(1.95, np.hstack([u, 1 - u]))
    reduction = 100 * (1 - anti.var(ddof=1) / simple.var(ddof=1))
    print(f"Phi(1.95) = {norm.cdf(1.95):.4f}; sd simple {simple.std():.5f}, antithetic {anti.std():.5f}, reduction {reduction:.1f}%")
    assert reduction > 99

    # Example 6.7: E[exp(U)] with control variate U and the exact c*
    c_star = -12 + 6 * (np.e - 1)
    u = rng.uniform(size=10_000)
    t1, t2 = np.exp(u), np.exp(u) + c_star * (u - 0.5)
    print(f"E[exp(U)]: simple {t1.mean():.4f}, controlled {t2.mean():.4f}, exact {np.e - 1:.4f}, "
          f"reduction {100 * (1 - t2.var() / t1.var()):.1f}%")

    # Examples 6.8 to 6.10: one and two control variates by regression
    g = lambda x: np.exp(-x) / (1 + x**2)
    f1 = lambda x: np.exp(-0.5) / (1 + x**2)
    f2 = lambda x: np.exp(-x) / (1 - np.exp(-1))
    mu1, mu2 = np.exp(-0.5) * np.pi / 4, 1.0
    truth = quad(g, 0, 1)[0]
    for name, fs, mus in [("one", [f1], [mu1]), ("two", [f1, f2], [mu1, mu2])]:
        fit = mc_control(g, fs, mus, 0, 1, rng=rng)
        print(f"{name} control variate(s): {fit['estimate']:.5f} (se {fit['se']:.6f}), reduction {fit['reduction']:.1f}%")
        assert abs(fit["estimate"] - truth) < 5 * fit["se"]
    print(f"exact: {truth:.5f}")

    # the opening example: 1000 evaluations of the damage function, in pairs
    damage = lambda s: 8 * s**3
    fit = mc_antithetic(damage, 0, 1, m=1000, rng=rng)
    print(f"damage, antithetic: {fit['estimate']:.3f} (se {fit['se']:.3f}), exact 2")

    # group activity: estimates S, A, C of the integral of u^2 from four numbers
    u = rng.uniform(size=(100_000, 4))
    v = np.column_stack([u[:, :2], 1 - u[:, :2]])
    S, A = np.mean(u**2, axis=1), np.mean(v**2, axis=1)
    C = S - (u.mean(axis=1) - 0.5)
    for name, est, theory in [("S", S, 0), ("A", A, 87.5), ("C", C, 93.75)]:
        r = 100 * (1 - est.var() / S.var())
        print(f"{name}: mean {est.mean():.4f}, sd {est.std():.4f}, reduction {r:.1f}% (theory {theory}%)")
        assert abs(r - theory) < 1
