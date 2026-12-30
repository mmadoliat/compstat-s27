"""MATH 4750 / MSSC 5750, Lecture 11: Monte Carlo integration (Python supplement).

Mean-value and hit-or-miss estimates of an integral with standard errors
(Examples 6.1 to 6.5), the festival problem, the area of the lake from the
group activity, and the volume of a ball in d dimensions.
Run with:  python 11-mc-integration.py
"""
import numpy as np
from scipy.integrate import quad
from scipy.special import gamma
from scipy.stats import norm


def mc_integrate(g, a, b, m=10_000, level=0.95, rng=None):
    """Mean-value estimate of the integral of g over (a, b)."""
    rng = np.random.default_rng() if rng is None else rng
    y = (b - a) * g(rng.uniform(a, b, size=m))        # each point gives one estimate
    estimate, se = y.mean(), y.std(ddof=1) / np.sqrt(m)
    z = norm.ppf((1 + level) / 2)
    return {"estimate": estimate, "se": se, "ci": (estimate - z * se, estimate + z * se)}


def hit_or_miss(inside, box_area, points):
    """Area of a region: box area times the proportion of points inside."""
    p = np.mean(inside(*points))
    return {"estimate": box_area * p, "se": box_area * np.sqrt(p * (1 - p) / len(points[0]))}


def in_lake(x, y):
    """The lake of the group activity, on a map with coordinates 0 to 100."""
    angle = np.arctan2(y - 52, x - 50)
    return np.hypot(x - 50, y - 52) <= 36 + 6 * np.cos(2 * angle) + 4 * np.sin(3 * angle)


def phi_uniform(x, u):
    """Example 6.3: normal cdf for x > 0 from Uniform(0,1) numbers."""
    return 0.5 + np.mean(x * np.exp(-((u * x) ** 2) / 2)) / np.sqrt(2 * np.pi)


if __name__ == "__main__":
    rng = np.random.default_rng(4750)

    # the festival: a four-dimensional integral
    m = 100_000
    d = np.hypot(rng.uniform(size=m) - rng.uniform(size=m), rng.uniform(size=m) - rng.uniform(size=m))
    exact = (2 + np.sqrt(2) + 5 * np.log(1 + np.sqrt(2))) / 15
    print(f"festival: {d.mean():.4f}, exact {exact:.4f}")
    assert abs(d.mean() - exact) < 5 * d.std() / np.sqrt(m)

    # Examples 6.1 and 6.2
    for a, b in [(0, 1), (2, 4)]:
        fit = mc_integrate(lambda x: np.exp(-x), a, b, rng=rng)
        truth = np.exp(-a) - np.exp(-b)
        print(f"integral of exp(-x) on ({a},{b}): {fit['estimate']:.4f} (se {fit['se']:.4f}), exact {truth:.4f}")
        assert abs(fit["estimate"] - truth) < 5 * fit["se"]

    # Examples 6.3 and 6.4: two estimates of the normal cdf
    u, z = rng.uniform(size=10_000), rng.normal(size=10_000)
    for x in (0.1, 0.9, 1.7, 2.5):
        print(f"Phi({x}): uniform {phi_uniform(x, u):.4f}, counting {np.mean(z < x):.4f}, exact {norm.cdf(x):.4f}")

    # Example 6.5: error bounds for Phi(2)
    g = z < 2
    v = np.mean((g - g.mean()) ** 2) / len(z)
    print(f"Phi(2) in ({g.mean() - 1.96 * np.sqrt(v):.4f}, {g.mean() + 1.96 * np.sqrt(v):.4f})")

    # length of one arch of the sine curve
    arc = lambda x: np.sqrt(1 + np.cos(x) ** 2)
    print("arc length:", round(mc_integrate(arc, 0, np.pi, rng=rng)["estimate"], 3), " quad:", round(quad(arc, 0, np.pi)[0], 3))

    # the lake: hit-or-miss on a box of 100 hectares
    lake = hit_or_miss(in_lake, 100, rng.uniform(0, 100, size=(2, 180)))
    area = np.pi * (36**2 + (6**2 + 4**2) / 2) / 100
    print(f"lake: {lake['estimate']:.1f} hectares (se {lake['se']:.1f}), exact {area:.1f}")

    # volume of the unit ball in d dimensions
    for dim in (2, 4, 6, 10):
        p = np.mean(np.sum(rng.uniform(-1, 1, size=(100_000, dim)) ** 2, axis=1) <= 1)
        print(f"ball, d = {dim:2d}: {2**dim * p:.3f}, exact {np.pi ** (dim / 2) / gamma(dim / 2 + 1):.3f}")
