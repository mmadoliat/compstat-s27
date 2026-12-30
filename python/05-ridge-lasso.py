"""MATH 4750 / MSSC 5750, Lecture 5: ridge regression and the lasso (Python supplement).

Ridge regression from its formula, the lasso by coordinate descent, coefficient
paths, and the choice of lambda by cross-validation. The criterion is always
RSS + lambda * penalty for standardized predictors, as on the slides.
Run with:  python 05-ridge-lasso.py
"""
import numpy as np


def soft(z, g):
    """Soft-thresholding: move z towards zero by g and stop at zero."""
    return np.sign(z) * np.maximum(np.abs(z) - g, 0)


def ridge(X, y, lam):
    """Minimizes RSS + lam * sum(beta^2). X standardized, y centered."""
    return np.linalg.solve(X.T @ X + lam * np.eye(X.shape[1]), X.T @ y)


def lasso_cd(X, y, lam, tol=1e-8):
    """Minimizes RSS + lam * sum(|beta|) by coordinate descent."""
    beta, xx, r = np.zeros(X.shape[1]), np.sum(X**2, axis=0), y.copy()
    while True:
        old = beta.copy()
        for j in range(X.shape[1]):
            z = X[:, j] @ r + xx[j] * beta[j]            # predictor j taken out
            beta[j] = soft(z, lam / 2) / xx[j]
            r -= X[:, j] * (beta[j] - old[j])            # new residuals
        if np.max(np.abs(beta - old)) < tol:
            return beta


def cv_error(X, y, lambdas, fit, K=8, rng=None):
    """K-fold cross-validation. Standardization uses the training folds only."""
    rng = np.random.default_rng() if rng is None else rng
    fold = rng.permutation(np.arange(len(y)) % K)
    E = np.empty((len(lambdas), K))
    for k in range(K):
        tr = fold != k
        m, s, my = X[tr].mean(axis=0), X[tr].std(axis=0), y[tr].mean()
        Z, Z_new = (X[tr] - m) / s, (X[~tr] - m) / s
        for i, lam in enumerate(lambdas):
            E[i, k] = np.mean((y[~tr] - my - Z_new @ fit(Z, y[tr] - my, lam)) ** 2)
    return E.mean(axis=1), E.std(axis=1, ddof=1) / np.sqrt(K)


if __name__ == "__main__":
    # the group activity: z = (24, -15, 9, -4), sum of squares 10
    z = np.array([24.0, -15, 9, -4])
    print("lambda   lasso                     ridge")
    for lam in (0, 10, 20, 40):
        print(f"{lam:5d}   {np.round(soft(z, lam / 2) / 10, 2)}   {np.round(z / (10 + lam), 2)}")
    assert np.allclose(soft(z, 10) / 10, [1.4, -0.5, 0, 0])

    # simulated data: 10 correlated predictors, 3 of them matter
    rng = np.random.default_rng(4750)
    n, p = 60, 10
    common = rng.normal(size=(n, 1))
    X = common + 0.6 * rng.normal(size=(n, p))
    beta = np.array([3, 0, 0, -2, 0, 0, 0, 1.5, 0, 0])
    y = X @ beta + rng.normal(0, 1.5, n)
    Xs, yc = (X - X.mean(axis=0)) / X.std(axis=0), y - y.mean()

    # lambda = 0 is least squares; ridge solves (X'X + lambda I) b = X'y
    ls = np.linalg.lstsq(Xs, yc, rcond=None)[0]
    assert np.allclose(ridge(Xs, yc, 0), ls)
    assert np.allclose(lasso_cd(Xs, yc, 0), ls, atol=1e-5)

    # ridge is least squares with p additional rows
    X_star = np.vstack([Xs, np.sqrt(7) * np.eye(p)])
    y_star = np.concatenate([yc, np.zeros(p)])
    assert np.allclose(np.linalg.lstsq(X_star, y_star, rcond=None)[0], ridge(Xs, yc, 7))

    # the first predictor enters at 2 * max |x_j'y|
    lam_max = 2 * np.max(np.abs(Xs.T @ yc))
    assert np.all(lasso_cd(Xs, yc, lam_max * 1.0001) == 0)
    assert np.sum(lasso_cd(Xs, yc, lam_max * 0.99) != 0) == 1
    print("\nnonzero lasso coefficients along the path:")
    for lam in lam_max * np.array([0.8, 0.4, 0.1, 0.01]):
        print(f"  lambda = {lam:7.1f}: {np.flatnonzero(lasso_cd(Xs, yc, lam)) + 1}")

    # scikit-learn minimizes RSS / (2n) + alpha * sum(|beta|) for the lasso,
    # and RSS + alpha * sum(beta^2) for ridge
    from sklearn.linear_model import Lasso, Ridge
    lam = 60.0
    sk = Lasso(alpha=lam / (2 * n), tol=1e-10, max_iter=100_000).fit(Xs, yc)
    assert np.allclose(sk.coef_, lasso_cd(Xs, yc, lam), atol=1e-5)
    assert np.allclose(Ridge(alpha=lam).fit(Xs, yc).coef_, ridge(Xs, yc, lam))

    # cross-validation
    lambdas = np.concatenate([[0], np.logspace(-1, 3, 25)])
    for name, fit in (("ridge", ridge), ("lasso", lambda A, b, l: lasso_cd(A, b, l, tol=1e-5))):
        cv, se = cv_error(X, y, lambdas, fit, K=10, rng=np.random.default_rng(4750))
        i = np.argmin(cv)
        one_se = lambdas[cv <= cv[i] + se[i]].max()
        print(f"{name}: CV error {cv[0]:.2f} (least squares) -> {cv[i]:.2f} at lambda = {lambdas[i]:.1f}; 1-se rule: {one_se:.1f}")
        assert cv[i] <= cv[0]
