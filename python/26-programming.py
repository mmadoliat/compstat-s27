"""MATH 4750 / MSSC 5750, Lecture 26: programming topics (Python supplement).

Growing an array versus preallocation and vectorization, a small benchmark,
profiling with cProfile, Amdahl's law, comparing floating point numbers, the
coffee shop recursion, and a simulation on several cores that gives the same
numbers for every number of cores.
Run with:  python 26-programming.py
"""
import cProfile
import io
import math
import pstats
import timeit
from concurrent.futures import ProcessPoolExecutor

import numpy as np


def grow(n):
    """np.append copies the whole array in every step: n(n+1)/2 values."""
    v = np.array([])
    for i in range(1, n + 1):
        v = np.append(v, i**2)
    return v


def prealloc(n):
    v = np.empty(n)
    for i in range(n):
        v[i] = (i + 1) ** 2
    return v


def vectorized(n):
    return np.arange(1, n + 1, dtype=float) ** 2


def time_exprs(functions, times=5):
    """Median seconds per call and time relative to the fastest."""
    med = {}
    for name, f in functions.items():
        number, _ = timeit.Timer(f).autorange()                # enough calls for the clock
        med[name] = np.median(timeit.repeat(f, number=number, repeat=times)) / number
    best = min(med.values())
    return {name: (t, t / best) for name, t in med.items()}


def amdahl(p, s):
    """Speedup of a program if a share p of its time becomes s times faster."""
    return 1 / (1 - p + p / s)


def waiting_times(z):
    """w[i+1] = max(0, w[i] + z[i]) with a loop."""
    w = np.zeros(len(z) + 1)
    for i, zi in enumerate(z):
        w[i + 1] = max(0.0, w[i] + zi)
    return w


def one_replicate(seed):
    """One replicate with its own random stream."""
    rng = np.random.default_rng(seed)
    return np.median(rng.exponential(size=200))


if __name__ == "__main__":
    # first correct, then fast
    assert np.array_equal(grow(500), vectorized(500))
    assert np.array_equal(prealloc(500), vectorized(500))
    n = 5000
    result = time_exprs({"grow": lambda: grow(n), "prealloc": lambda: prealloc(n), "vectorized": lambda: vectorized(n)})
    for name, (seconds, ratio) in result.items():
        print(f"{name:>10}: {seconds * 1000:9.4f} ms, relative {ratio:8.1f}")

    # where does the time go?
    profiler = cProfile.Profile()
    profiler.runcall(grow, 3000)
    text = io.StringIO()
    pstats.Stats(profiler, stream=text).sort_stats("tottime").print_stats(3)
    print("\n".join(text.getvalue().splitlines()[-7:]).strip())

    # group activity: 60 seconds, ideas A, B, C
    for idea, t, s in (("A", 36, 12), ("B", 15, 5), ("C", 6, 6)):
        print(f"idea {idea}: speedup {amdahl(t / 60, s):.2f}, limit {amdahl(t / 60, math.inf):.2f}, new time {60 / amdahl(t / 60, s):.0f} s")
    assert np.isclose(amdahl(15 / 27, 5), 1.8)

    # comparing decimal numbers
    print("0.1 + 0.2 == 0.3:", 0.1 + 0.2 == 0.3, "  isclose:", math.isclose(0.1 + 0.2, 0.3))

    # coffee shop: the loop and the vectorized formula agree
    rng = np.random.default_rng(4750)
    z = rng.exponential(4, 100_000) - rng.exponential(5, 100_000)
    S = np.concatenate([[0.0], np.cumsum(z)])
    w = waiting_times(z)
    assert np.allclose(w, S - np.minimum.accumulate(S))
    print("mean waiting time:", round(w.mean(), 1), "minutes (theory: 16)")

    # several cores: one random stream per replicate
    seeds = np.random.SeedSequence(4750).spawn(1000)
    serial = [one_replicate(s) for s in seeds]
    with ProcessPoolExecutor(max_workers=2) as pool:
        parallel = list(pool.map(one_replicate, seeds, chunksize=100))
    print("same numbers on 1 and 2 cores:", serial == parallel, " mean", round(np.mean(serial), 4))
    assert serial == parallel
