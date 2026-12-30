"""MATH 4750 / MSSC 5750, Lecture 9: hierarchical clustering (Python supplement).

Agglomerative clustering from scratch with single, complete and average linkage,
the same with scipy, cutting a tree, an inversion with centroid linkage, and the
CH index for the number of clusters.
Run with:  python 09-hclust.py
"""
from itertools import combinations

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import pdist, squareform


def hclust_simple(D, link):
    """link: np.min (single), np.max (complete) or np.mean (average)."""
    groups, merges = [[i] for i in range(len(D))], []
    while len(groups) > 1:
        pairs = list(combinations(range(len(groups)), 2))
        d = [link(D[np.ix_(groups[a], groups[b])]) for a, b in pairs]
        a, b = pairs[int(np.argmin(d))]                      # closest pair
        new = groups[a] + groups[b]                          # merge it
        merges.append((float(min(d)), new))
        groups = [g for k, g in enumerate(groups) if k not in (a, b)] + [new]
    return merges


def ch_index(X, cluster):
    """Calinski-Harabasz index."""
    n, labels = len(X), np.unique(cluster)
    K = len(labels)
    W = sum(((X[cluster == k] - X[cluster == k].mean(axis=0)) ** 2).sum() for k in labels)
    B = ((X - X.mean(axis=0)) ** 2).sum() - W
    return (B / (K - 1)) / (W / (n - K))


if __name__ == "__main__":
    # the group activity: five points on a line
    names = np.array(list("ABCDE"))
    D = squareform(pdist(np.array([[9.0], [22], [0], [15], [4]])))
    for name, link in (("single", np.min), ("complete", np.max), ("average", np.mean)):
        merges = hclust_simple(D, link)
        print(f"{name:9s}", [(h, "".join(names[g])) for h, g in merges])
        Z = linkage(squareform(D), method=name)              # scipy wants the condensed form
        assert np.allclose(Z[:, 2], [h for h, _ in merges])
        print("          two clusters:", dict(zip(names.tolist(), fcluster(Z, 2, criterion="maxclust").tolist())))

    # Denver: west or east? (distances in miles, as in R's UScitiesD)
    cities = ["Atlanta", "Chicago", "Denver", "Houston", "LosAngeles", "Miami", "NewYork",
              "SanFrancisco", "Seattle", "Washington"]
    lower = [587, 1212, 701, 1936, 604, 748, 2139, 2182, 543, 920, 940, 1745, 1188, 713, 1858, 1737, 597,
             879, 831, 1726, 1631, 949, 1021, 1494, 1374, 968, 1420, 1645, 1891, 1220, 2339, 2451, 347,
             959, 2300, 1092, 2594, 2734, 923, 2571, 2408, 205, 678, 2442, 2329]
    for name in ("single", "complete", "average"):
        g = dict(zip(cities, fcluster(linkage(lower, name), 2, criterion="maxclust")))
        print(f"{name:9s} Denver is with", "Los Angeles" if g["Denver"] == g["LosAngeles"] else "Chicago")

    # centroid linkage: the second merge is lower than the first (an inversion)
    T3 = np.array([[0, 0], [1, 0], [0.5, 0.95]])
    print("centroid heights:", linkage(T3, "centroid")[:, 2])

    # number of clusters: cut an average linkage tree at K = 2, ..., 8
    rng = np.random.default_rng(4750)
    group = np.repeat(np.arange(4), [55, 50, 55, 90])
    X = np.array([[0, 0], [1, 0], [0.2, 0.62], [1, 1]])[group] + rng.normal(0, 0.15, (250, 2))
    Z = linkage(X, "average")
    ch = {k: ch_index(X, fcluster(Z, k, criterion="maxclust")) for k in range(2, 9)}
    print("CH index:", {k: round(v) for k, v in ch.items()})
    assert max(ch, key=ch.get) == 4
    from sklearn.metrics import calinski_harabasz_score
    assert np.isclose(ch[4], calinski_harabasz_score(X, fcluster(Z, 4, criterion="maxclust")))
