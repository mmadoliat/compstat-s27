"""MATH 4750 / MSSC 5750, Lecture 4: linear regression (Python supplement).

Least squares from the formula and by QR, the table of coefficients of lm(),
the sampling distribution of a slope by simulation, prediction and confidence
intervals, variance inflation factors, and KNN regression as a competitor.
Run with:  python 04-regression.py
"""
import numpy as np
from scipy import stats


def ols(X, y):
    """Least squares by QR. X already has the column of ones."""
    n, p = X.shape
    Q, R = np.linalg.qr(X)
    beta = np.linalg.solve(R, Q.T @ y)
    rss = np.sum((y - X @ beta) ** 2)
    sigma = np.sqrt(rss / (n - p))
    Rinv = np.linalg.inv(R)                                  # (X'X)^-1 = R^-1 R^-T
    se = sigma * np.sqrt(np.sum(Rinv**2, axis=1))
    t = beta / se
    table = np.column_stack([beta, se, t, 2 * stats.t.sf(np.abs(t), n - p)])
    return {"table": table, "beta": beta, "sigma": sigma, "Rinv": Rinv,
            "r2": 1 - rss / np.sum((y - y.mean()) ** 2)}


def intervals(fit, x0, n, level=0.95):
    """Confidence interval for the mean response and prediction interval at x0."""
    df = n - len(fit["beta"])
    center = x0 @ fit["beta"]
    h = np.sum((x0 @ fit["Rinv"]) ** 2)                       # leverage of x0
    q = stats.t.ppf((1 + level) / 2, df) * fit["sigma"]
    return (center - q * np.sqrt(h), center + q * np.sqrt(h)), \
           (center - q * np.sqrt(1 + h), center + q * np.sqrt(1 + h))


def vif(X):
    """Variance inflation factors of the columns of X (without the ones)."""
    out = []
    for j in range(X.shape[1]):
        others = np.column_stack([np.ones(len(X)), np.delete(X, j, axis=1)])
        out.append(1 / (1 - ols(others, X[:, j])["r2"]))
    return np.array(out)


def knn_reg(X_train, y_train, X_new, k):
    """Average response of the k nearest training points."""
    d2 = ((X_new[:, None, :] - X_train[None, :, :]) ** 2).sum(axis=2)
    nearest = np.argsort(d2, axis=1, kind="stable")[:, :k]
    return y_train[nearest].mean(axis=1)


if __name__ == "__main__":
    # the group activity: slope 1.7, intercept 2.6, RSS 5.1
    hours, score = np.arange(5.0), np.array([3.0, 5, 4, 8, 10])
    line = ols(np.column_stack([np.ones(5), hours]), score)
    assert np.allclose(line["beta"], [2.6, 1.7])
    assert np.isclose(np.sum((score - 2.6 - 1.7 * hours) ** 2), 5.1)

    # two predictors: three ways to the same coefficients
    rng = np.random.default_rng(4750)
    n = 200
    X = np.column_stack([np.ones(n), rng.uniform(0, 300, n), rng.uniform(0, 50, n)])
    y = X @ np.array([3.0, 0.045, 0.19]) + rng.normal(0, 1.7, n)
    fit = ols(X, y)
    assert np.allclose(fit["beta"], np.linalg.lstsq(X, y, rcond=None)[0])
    assert np.allclose(fit["beta"], np.linalg.solve(X.T @ X, X.T @ y))
    print("estimate, se, t, p-value\n", np.round(fit["table"], 4))
    print("RSE =", round(fit["sigma"], 3), " R2 =", round(fit["r2"], 3))

    ci, pi = intervals(fit, np.array([1.0, 100, 20]), n)
    print("confidence interval:", np.round(ci, 2), " prediction interval:", np.round(pi, 2))
    assert pi[0] < ci[0] < ci[1] < pi[1]

    # why not X'X: a polynomial of degree 6, all true coefficients are 1
    P = np.vander(np.arange(1.0, 21), 7, increasing=True)
    print("condition numbers of X and X'X: %.1e, %.1e" % (np.linalg.cond(P), np.linalg.cond(P.T @ P)))
    print("largest error with QR:", np.abs(ols(P, P @ np.ones(7))["beta"] - 1).max())

    # sampling distribution of the slope
    x = rng.uniform(-2, 2, 100)
    Z = np.column_stack([np.ones(100), x])
    slopes = np.array([np.linalg.lstsq(Z, 2 + 3 * x + rng.normal(0, 2, 100), rcond=None)[0][1]
                       for _ in range(2000)])
    theory = 2 / np.sqrt(np.sum((x - x.mean()) ** 2))
    print("sd of 2000 slopes: %.4f, formula: %.4f" % (slopes.std(ddof=1), theory))
    assert abs(slopes.std(ddof=1) / theory - 1) < 0.1

    # collinear predictors have large variance inflation factors
    a = rng.normal(size=100)
    V = vif(np.column_stack([a, a + rng.normal(0, 0.3, 100), rng.normal(size=100)]))
    print("VIF:", np.round(V, 1))

    # KNN: training error 0 for k = 1, but not the smallest test error
    def truth(x):
        return np.sin(1.6 * x) + 0.3 * x

    xtr, xte = rng.uniform(0, 6, (100, 1)), rng.uniform(0, 6, (1000, 1))
    ytr = truth(xtr[:, 0]) + rng.normal(0, 0.45, 100)
    yte = truth(xte[:, 0]) + rng.normal(0, 0.45, 1000)
    print("  k  training  test")
    test = {}
    for k in (1, 5, 12, 35, 100):
        test[k] = np.mean((yte - knn_reg(xtr, ytr, xte, k)) ** 2)
        print(f"{k:3d}  {np.mean((ytr - knn_reg(xtr, ytr, xtr, k))**2):8.3f}  {test[k]:.3f}")
    assert test[12] < test[1] and test[12] < test[100]
