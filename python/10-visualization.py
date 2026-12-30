"""MATH 4750 / MSSC 5750, Lecture 10: visualization of multivariate data
(Python supplement).

Andrews curves, the hidden planes of RANDU, and principal components from the
eigendecomposition and from the singular value decomposition. With the option
--plots the script also saves a scatterplot matrix, parallel coordinates,
a contour plot, a hexagon plot and a biplot as PNG files.
Run with:  python 10-visualization.py  [--plots]
"""
import sys

import numpy as np
from sklearn.cluster import KMeans
from sklearn.datasets import load_iris


def standardize(X):
    """Center and divide by the standard deviation (n - 1, as in R)."""
    return (X - X.mean(axis=0)) / X.std(axis=0, ddof=1)


def andrews_curve(X, t):
    """One row per observation: x1/sqrt(2) + x2 sin t + x3 cos t + x4 sin 2t + ..."""
    X = np.atleast_2d(X)
    basis = [np.full_like(t, 1 / np.sqrt(2))]
    for j in range(2, X.shape[1] + 1):
        k = j // 2
        basis.append(np.sin(k * t) if j % 2 == 0 else np.cos(k * t))
    return X @ np.vstack(basis)


def pca_svd(X, scale=True):
    """Standard deviations, loadings, scores and shares of the variance."""
    Z = standardize(X) if scale else X - X.mean(axis=0)
    U, d, Vt = np.linalg.svd(Z, full_matrices=False)
    return {"sdev": d / np.sqrt(len(X) - 1), "loadings": Vt.T, "scores": U * d, "share": d**2 / np.sum(d**2)}


def randu(n, seed=1):
    """The generator x[k+1] = 65539 x[k] mod 2^31, divided by 2^31."""
    x, out = seed, np.empty(n)
    for k in range(n):
        x = (65539 * x) % 2**31
        out[k] = x / 2**31
    return out


if __name__ == "__main__":
    iris = load_iris()
    X, species = iris.data, iris.target
    Z = standardize(X)

    # Andrews curves keep distances: integral of (f_i - f_j)^2 = pi * distance^2
    t = np.linspace(-np.pi, np.pi, 2001)
    f = andrews_curve(Z[:2], t)
    integral = np.sum((f[0] - f[1])[:-1] ** 2) * (t[1] - t[0])
    print("Andrews:", round(integral, 4), "=", round(np.pi * np.sum((Z[0] - Z[1]) ** 2), 4))
    assert np.isclose(integral, np.pi * np.sum((Z[0] - Z[1]) ** 2))

    # RANDU: every triple of successive numbers lies on one of 15 planes
    triples = randu(3000).reshape(-1, 3)
    w = triples @ np.array([9, -6, 1])
    assert np.allclose(w, np.round(w))
    print("RANDU: 9x - 6y + z takes the values", np.unique(np.round(w)).astype(int))
    print("RANDU: PCA shares", pca_svd(triples, scale=False)["share"].round(2), "(PCA does not see the planes)")

    # principal components in two ways
    p = pca_svd(X)
    lam = np.linalg.eigvalsh(np.corrcoef(X, rowvar=False))[::-1]
    assert np.allclose(lam, p["sdev"] ** 2)
    print("iris: shares", p["share"].round(3), "first two:", p["share"][:2].sum().round(3))
    assert np.allclose(Z @ p["loadings"], p["scores"])

    # do the clusters agree with the species?
    km = KMeans(3, n_init=20, random_state=4750).fit(Z)
    print("K-means against species:\n", np.array([[np.sum((km.labels_ == k) & (species == s)) for s in range(3)] for k in range(3)]))

    if "--plots" in sys.argv:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import pandas as pd
        from pandas.plotting import parallel_coordinates, scatter_matrix

        d = pd.DataFrame(Z, columns=iris.feature_names)
        scatter_matrix(d, c=species, diagonal="kde", figsize=(8, 8))
        plt.savefig("scatter-matrix.png")
        plt.figure(figsize=(8, 5))
        parallel_coordinates(d.assign(species=iris.target_names[species]), "species", color=["#003366", "#e36414", "#FFCC00"])
        plt.savefig("parallel.png")
        g = np.linspace(-3, 3, 50)
        xx, yy = np.meshgrid(g, g)
        fig, ax = plt.subplots(1, 2, figsize=(11, 5))
        ax[0].contour(xx, yy, np.exp(-(xx**2 + yy**2) / 2) / (2 * np.pi))
        q = np.random.default_rng(4750).standard_normal((2000, 2))
        ax[1].hexbin(q[:, 0], q[:, 1], gridsize=25, cmap="Blues")
        plt.savefig("contour-hexbin.png")
        plt.figure(figsize=(7, 6))
        plt.scatter(p["scores"][:, 0], p["scores"][:, 1], c=species)
        for name, v in zip(iris.feature_names, 3 * p["loadings"][:, :2]):
            plt.arrow(0, 0, v[0], v[1], color="#e36414", head_width=0.1)
            plt.annotate(name, 1.1 * v)
        plt.savefig("biplot.png")
        print("saved: scatter-matrix.png, parallel.png, contour-hexbin.png, biplot.png")
