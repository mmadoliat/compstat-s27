"""MATH 4750 / MSSC 5750, Lecture 1: simulation with Python (supplement).

The coin question of the lecture (a run of six or more equal results in 100
flips), the group activity (50 real flips), the birthday problem, the standard
error of a simulated probability, and a small data frame example.
Run with:  python 01-intro.py
"""
import numpy as np
import pandas as pd

rng = np.random.default_rng(4750)


def run_lengths(x):
    """Lengths of the blocks of equal values, like rle(x)$lengths in R."""
    change = np.flatnonzero(np.diff(x)) + 1            # positions where a new run starts
    return np.diff(np.concatenate(([0], change, [len(x)])))


def longest_run(x):
    """Length of the longest block of equal values in x."""
    return run_lengths(x).max()


def mc_prob(trial, R=10_000):
    """Proportion of True in R calls of trial(), with its standard error."""
    hits = np.array([trial() for _ in range(R)])
    p_hat = hits.mean()
    return p_hat, np.sqrt(p_hat * (1 - p_hat) / R)


def p_run_exact(n, m):
    """Exact P(longest run >= m) in n fair flips.

    Counts the sequences whose runs are all shorter than m.
    """
    a = [1] + [0] * n
    for i in range(1, n + 1):
        a[i] = sum(a[max(0, i - m + 1):i])
    return 1 - 2 * a[n] / 2**n


def sumdice(n, sides=6):
    """Example 1.1: roll n dice and return the sum."""
    return rng.integers(1, sides + 1, size=n).sum()    # the upper limit is excluded


if __name__ == "__main__":
    x = np.array([1, 1, 0, 1, 1, 1, 0, 0])
    assert run_lengths(x).tolist() == [2, 1, 3, 2]
    assert x[:4].sum() == 3                            # Python counts from 0

    p_hat, se = mc_prob(lambda: longest_run(rng.integers(0, 2, size=100)) >= 6)
    exact = p_run_exact(100, 6)
    print(f"run of six in 100 flips: {p_hat:.3f} (se {se:.4f}), exact {exact:.3f}")
    assert abs(p_hat - exact) < 5 * se

    real = np.array([longest_run(rng.integers(0, 2, size=50)) for _ in range(10_000)])
    print("50 real flips: P(longest <= 3) =", np.mean(real <= 3), " P(longest >= 5) =", np.mean(real >= 5))

    p_hat, se = mc_prob(lambda: len(np.unique(rng.integers(0, 365, size=25))) < 25)
    exact = 1 - np.prod(1 - np.arange(25) / 365)
    print(f"shared birthday, 25 people: {p_hat:.3f} (se {se:.4f}), exact {exact:.3f}")
    assert abs(p_hat - exact) < 5 * se

    print("mean of 100 dice:", sumdice(100) / 100)

    # a small data frame: select rows by a condition, summarize by group
    flowers = pd.DataFrame({
        "species": ["setosa", "setosa", "virginica", "virginica"],
        "petal_length": [1.4, 1.3, 6.0, 6.9],
    })
    print(flowers[flowers["petal_length"] > 6.5])
    print(flowers.groupby("species")["petal_length"].mean())
