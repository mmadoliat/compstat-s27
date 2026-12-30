"""MATH 4750 / MSSC 5750, Lecture 8: K-means clustering (Python supplement).

Within-cluster variation in two ways, the number of possible clusterings, Lloyd's
algorithm from scratch with several starts, and scikit-learn for comparison.
Run with:  python 08-kmeans.py
"""
from itertools import combinations, product
from math import comb, factorial

import numpy as np


def scatter(X, cluster):
    """Within-cluster scatter from all pairs of points (squared distances)."""
    D = ((X[:, None, :] - X[None, :, :]) ** 2).sum(axis=2)
    return sum(D[np.ix_(cluster == k, cluster == k)].sum() / np.sum(cluster == k)
               for k in np.unique(cluster)) / 2


def wcss(X, cluster):
    """Within-cluster variation from the cluster averages."""
    return sum(((X[cluster == k] - X[cluster == k].mean(axis=0)) ** 2).sum()
               for k in np.unique(cluster))


def n_clusterings(n, K):
    """Number of ways to split n points into K nonempty groups."""
    return sum((-1) ** (K - k) * comb(K, k) * k**n for k in range(1, K + 1)) // factorial(K)


def kmeans_lloyd(X, centers):
    """Lloyd's algorithm from given centers. Returns labels, centers and the criterion."""
    cluster = np.full(len(X), -1)
    centers = np.asarray(centers, dtype=float)
    trace = []
    while True:
        D = ((X[:, None, :] - centers[None, :, :]) ** 2).sum(axis=2)     # n x K
        new = D.argmin(axis=1)                                           # 1. label
        if np.array_equal(new, cluster):
            return cluster, centers, trace
        cluster = new
        centers = np.array([X[cluster == k].mean(axis=0) if np.any(cluster == k) else centers[k]
                            for k in range(len(centers))])               # 2. move
        trace.append(float(((X - centers[cluster]) ** 2).sum()))


def kmeans_best(X, K, n_start=20, rng=None):
    """The best of several random starts."""
    rng = np.random.default_rng() if rng is None else rng
    runs = [kmeans_lloyd(X, X[rng.choice(len(X), K, replace=False)]) for _ in range(n_start)]
    return min(runs, key=lambda r: r[2][-1])


if __name__ == "__main__":
    # five points, two clusterings (slide "Five Points, Two Clusterings")
    five = np.array([[0.7, 0], [1, 0.4], [0, 0.7], [0.3, 0.6], [0.4, 1]])
    orange, blue = np.array([1, 1, 2, 1, 2]), np.array([1, 1, 2, 2, 2])
    print("W(orange) = %.4f, W(blue) = %.4f" % (scatter(five, orange), scatter(five, blue)))
    assert np.isclose(scatter(five, blue), wcss(five, blue))
    print("A(10, 4) =", n_clusterings(10, 4), "  A(25, 4) = %.2e" % n_clusterings(25, 4))
    assert n_clusterings(10, 4) == 34105

    # the group activity: two correct runs, two different answers
    six = np.array([[5, 6], [6, 6], [7, 6], [3, 2], [7, 2], [8, 2]])
    print("player I :", kmeans_lloyd(six, six[[1, 3]])[2])
    print("player II:", kmeans_lloyd(six, six[[0, 1]])[2])
    labels = [np.array((1,) + rest) for rest in product((1, 2), repeat=5) if 2 in rest]
    best = min(wcss(six, cl) for cl in labels)
    ends = [kmeans_lloyd(six, six[list(i)])[2][-1] for i in combinations(range(6), 2)]
    print(f"best of all {len(labels)} clusterings: {best:.0f}; found by {np.isclose(ends, best).sum()} of 15 starts")
    assert np.isclose(best, 16)

    # four groups, many starts
    rng = np.random.default_rng(4750)
    group = np.repeat(np.arange(4), [55, 50, 55, 90])
    means = np.array([[0, 0], [1, 0], [0.2, 0.62], [1, 1]])
    sds = np.array([0.17, 0.19, 0.21, 0.20])
    X = means[group] + rng.normal(size=(250, 2)) * sds[group, None]
    W = np.array([kmeans_lloyd(X, X[rng.choice(250, 4, replace=False)])[2][-1] for _ in range(300)])
    print("share of the starts that end in a local minimum: %.2f" % np.mean(W > W.min() + 0.1))
    ours = kmeans_best(X, 4, rng=rng)
    assert all(np.diff(ours[2]) <= 1e-10)                      # W never increases

    from sklearn.cluster import KMeans
    sk = KMeans(n_clusters=4, n_init=20, random_state=4750).fit(X)
    print("ours: %.3f, scikit-learn: %.3f" % (ours[2][-1], sk.inertia_))
    assert np.isclose(ours[2][-1], sk.inertia_, rtol=1e-3)
