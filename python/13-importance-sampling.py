"""MATH 4750 / MSSC 5750, Lecture 13: importance and stratified sampling (Python supplement).

A rare event, the five importance functions of Example 6.11, an importance
function with infinite variance, stratified sampling (Examples 6.12 and 6.13)
and stratified importance sampling (Example 6.14).
Run with:  python 13-importance-sampling.py
"""
import numpy as np
from scipy import stats
from scipy.integrate import quad

E1 = 1 - np.exp(-1)


def g(x):
    """Integrand of Example 6.11: exp(-x)/(1+x^2) on (0,1), zero elsewhere."""
    x = np.asarray(x, dtype=float)
    out = np.zeros_like(x)
    ok = (x > 0) & (x < 1)                         # evaluate only inside: no overflow
    out[ok] = np.exp(-x[ok]) / (1 + x[ok] ** 2)
    return out


def mc_importance(g, x, density):
    """Average of g/f for draws x from the importance function f."""
    y = g(x) / density(x)
    return {"estimate": y.mean(), "se": y.std(ddof=1) / np.sqrt(len(y)), "zeros": np.mean(y == 0)}


def mc_stratified(g, a, b, m=10_000, k=10, rng=None):
    """k strata of equal length with m/k uniform points in each."""
    rng = np.random.default_rng() if rng is None else rng
    r = m // k
    x = a + (b - a) * (np.arange(k) + rng.uniform(size=(r, k))) / k   # one column per stratum
    y = (b - a) * g(x)
    return {"estimate": y.mean(), "se": np.sqrt(np.sum(y.var(axis=0, ddof=1)) / r) / k}


def stratified_importance(g, k, m, rng):
    """Example 6.14: strata with probability 1/k under f3(x) = exp(-x)/(1-exp(-1))."""
    r = m // k
    u = (np.arange(k) + rng.uniform(size=(r, k))) / k
    x = -np.log(1 - u * E1)                         # inverse transform for f3
    y = g(x) / (k * np.exp(-x) / E1)
    return {"estimate": y.mean(axis=0).sum(), "se": np.sqrt(np.sum(y.var(axis=0, ddof=1)) / r)}


if __name__ == "__main__":
    rng, m = np.random.default_rng(4750), 10_000

    # rare event P(Z > 4)
    tail = lambda x: stats.norm.pdf(x) * (x > 4)
    print("P(Z > 4), exact      :", stats.norm.sf(4))
    print("naive hits in 10,000 :", np.sum(rng.normal(size=m) > 4))
    a = mc_importance(tail, rng.normal(4, 1, size=m), lambda x: stats.norm.pdf(x, 4, 1))
    b = mc_importance(tail, 4 + rng.exponential(1 / 4, size=m), lambda x: stats.expon.pdf(x - 4, scale=1 / 4))
    print(f"draws from N(4,1)    : {a['estimate']:.3e} (se {a['se']:.1e})")
    print(f"draws from 4 + Exp(4): {b['estimate']:.3e} (se {b['se']:.1e})")
    assert b["se"] < a["se"] / 10

    # Example 6.11: five importance functions
    truth = quad(lambda x: np.exp(-x) / (1 + x**2), 0, 1)[0]
    candidates = {
        "f0 uniform": (rng.uniform(size=m), lambda x: np.ones_like(x)),
        "f1 exponential": (rng.exponential(size=m), lambda x: np.exp(-x)),
        "f2 Cauchy": (rng.standard_cauchy(size=m), stats.cauchy.pdf),
        "f3": (-np.log(1 - rng.uniform(size=m) * E1), lambda x: np.exp(-x) / E1),
        "f4": (np.tan(np.pi * rng.uniform(size=m) / 4), lambda x: 4 / ((1 + x**2) * np.pi)),
    }
    print(f"\nExample 6.11, exact value {truth:.5f}")
    for name, (x, f) in candidates.items():
        fit = mc_importance(g, x, f)
        print(f"{name:>15}: {fit['estimate']:.4f} (se {fit['se']:.5f}), zeros {fit['zeros']:.2f}")
        assert abs(fit["estimate"] - truth) < 5 * fit["se"]

    # infinite variance: integral of exp(-x) on (0, Inf) with f = rate * exp(-rate x)
    print("\nCoverage of 95% intervals with an exponential importance function")
    for rate in (0.5, 1.5, 3.0):
        x = rng.exponential(1 / rate, size=(2000, 1000))
        y = np.exp(-x) / (rate * np.exp(-rate * x))
        ok = np.abs(y.mean(axis=1) - 1) < 1.96 * y.std(axis=1, ddof=1) / np.sqrt(1000)
        print(f"rate {rate}: {ok.mean():.3f}")

    # Examples 6.12 to 6.14
    print("\nStandard errors with m = 10,000")
    for k in (1, 2, 5, 10, 50):
        print(f"stratified, k = {k:2d}: {mc_stratified(g, 0, 1, m, k, rng)['se']:.6f}")
    si = stratified_importance(g, 5, m, rng)
    print(f"stratified importance sampling, k = 5: {si['estimate']:.5f} (se {si['se']:.6f})")
    assert abs(si["estimate"] - truth) < 5 * si["se"]
