"""MATH 4750 / MSSC 5750, Lecture 19: a minimal Python package (supplement).

Writes the files of a small package `knnreg` into a temporary folder, runs its
tests, and imports it. Only numpy is needed; pytest is used if it is installed.
Run with:  python 19-rpkg.py
"""
import importlib.util
import os
import subprocess
import sys
import tempfile
from pathlib import Path

FILES = {
    # like DESCRIPTION
    "pyproject.toml": '''\
[build-system]
requires = ["setuptools>=61"]
build-backend = "setuptools.build_meta"

[project]
name = "knnreg"
version = "0.0.1"
description = "k-nearest-neighbor regression"
dependencies = ["numpy"]

[project.optional-dependencies]
test = ["pytest"]
''',
    # like NAMESPACE: what users can see
    "src/knnreg/__init__.py": '''\
"""k-nearest-neighbor regression."""
from .model import KNNReg

__all__ = ["KNNReg"]
''',
    # like R/knnreg.R; the docstring is the help page
    "src/knnreg/model.py": '''\
import numpy as np


class KNNReg:
    """k-nearest-neighbor regression.

    Parameters
    ----------
    x : matrix of predictors, one row per observation
    y : numeric response
    k : number of neighbors
    """

    def __init__(self, x, y, k=5):
        self.x, self.y, self.k = np.asarray(x, float), np.asarray(y, float), k
        if not 1 <= k <= len(self.y):
            raise ValueError("k must be between 1 and n")
        self.center, self.scale = self.x.mean(axis=0), self.x.std(axis=0, ddof=1)

    def predict(self, new):
        """Mean response of the k nearest training points for every row of new."""
        train = (self.x - self.center) / self.scale
        new = (np.atleast_2d(np.asarray(new, float)) - self.center) / self.scale
        d = ((new[:, None, :] - train[None, :, :]) ** 2).sum(axis=2)
        nearest = np.argsort(d, axis=1, kind="stable")[:, : self.k]
        return self.y[nearest].mean(axis=1)
''',
    # like tests/testthat/test-knnreg.R
    "tests/test_model.py": '''\
import numpy as np

from knnreg import KNNReg

X = np.array([[1.0, 5.0], [2.0, 3.0], [4.0, 4.0], [7.0, 1.0]])
y = np.array([10.0, 12.0, 9.0, 20.0])


def test_k_equal_n_predicts_the_mean():
    assert np.isclose(KNNReg(X, y, k=4).predict([[3, 3]])[0], y.mean())


def test_k_equal_1_returns_the_training_value():
    assert np.isclose(KNNReg(X, y, k=1).predict(X[3])[0], y[3])


def test_bad_k_is_an_error():
    try:
        KNNReg(X, y, k=9)
    except ValueError:
        return
    raise AssertionError("no error for k > n")
''',
}


def write_package(root):
    """Create the folder structure and the files."""
    for name, text in FILES.items():
        path = root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)


def run_tests(root):
    """Run the tests with pytest, or call the test functions directly."""
    env = dict(os.environ, PYTHONPATH=str(root / "src"))
    if importlib.util.find_spec("pytest"):
        command = [sys.executable, "-m", "pytest", "-q", str(root / "tests")]
    else:
        code = ("import runpy; ns = runpy.run_path(r'%s'); "
                "tests = [f for n, f in ns.items() if n.startswith('test_')]; "
                "[f() for f in tests]; print(len(tests), 'tests passed')")
        command = [sys.executable, "-c", code % (root / "tests" / "test_model.py")]
    return subprocess.run(command, env=env, capture_output=True, text=True)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as folder:
        root = Path(folder) / "knnreg"
        write_package(root)
        print("files:", *sorted(str(p.relative_to(root)) for p in root.rglob("*") if p.is_file()), sep="\n  ")
        result = run_tests(root)
        print(result.stdout.strip() or result.stderr.strip())
        assert result.returncode == 0

        # the same mistake as in the lecture: scale the new data with their own mean
        model = root / "src" / "knnreg" / "model.py"
        good = model.read_text()
        bad = good.replace("new = (np.atleast_2d(np.asarray(new, float)) - self.center)",
                           "new = np.atleast_2d(np.asarray(new, float)); new = (new - new.mean(axis=0))")
        assert bad != good
        model.write_text(bad)
        print("with the mistake, the tests", "pass" if run_tests(root).returncode == 0 else "FAIL (as they should)")
    print("To install a real package folder:  pip install -e .")
