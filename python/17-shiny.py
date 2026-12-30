"""MATH 4750 / MSSC 5750, Lecture 17: interactive apps (Python supplement).

The Old Faithful explorer in Shiny for Python: choose the variable and the
bandwidth, see the density estimate and the summary of the same data.
Install:   pip install shiny matplotlib
Check the computations:   python 17-shiny.py
Start the app:            shiny run 17-shiny.py
"""
import csv
import io
from pathlib import Path
from urllib.request import urlopen

import numpy as np

RAW = "https://raw.githubusercontent.com/mmadoliat/compstat-s27/main/slides/data/faithful.csv"


# 1. Computations: plain functions, tested without Shiny -----------------------

def read_faithful():
    """Eruption and waiting times (minutes), from the course folder or GitHub."""
    local = Path(__file__).resolve().parent.parent / "slides" / "data" / "faithful.csv"
    text = local.read_text() if local.exists() else urlopen(RAW).read().decode()
    rows = list(csv.DictReader(io.StringIO(text)))
    return {name: np.array([float(r[name]) for r in rows]) for name in ("eruptions", "waiting")}


def bandwidth(x):
    """The default bandwidth of density() in R (bw.nrd0)."""
    iqr = np.subtract(*np.quantile(x, [0.75, 0.25]))
    return 0.9 * min(x.std(ddof=1), iqr / 1.34) * len(x) ** (-0.2)


def kde(x, at, adjust=1.0):
    """Gaussian kernel density estimate of the data x at the points `at`."""
    h = adjust * bandwidth(x)
    z = (np.asarray(at)[:, None] - x[None, :]) / h
    return np.exp(-0.5 * z**2).sum(axis=1) / (len(x) * h * np.sqrt(2 * np.pi))


def humps(x, adjust):
    """Number of local maxima of the density estimate."""
    at = np.linspace(x.min() - 3 * x.std(), x.max() + 3 * x.std(), 1000)
    return int(np.sum(np.diff(np.sign(np.diff(kde(x, at, adjust)))) == -2))


def summary_text(x):
    return f"n = {len(x)}, mean = {x.mean():.2f}, sd = {x.std(ddof=1):.2f}"


def draw_density(x, adjust):
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots()
    ax.hist(x, bins=20, density=True, color="#A7D5E8", edgecolor="white")
    at = np.linspace(x.min(), x.max(), 300)
    ax.plot(at, kde(x, at, adjust), color="#003366", linewidth=3)
    ax.set_xlabel("minutes")
    return fig


DATA = read_faithful()

# 2. The app: user interface and server ----------------------------------------

try:
    from shiny import App, reactive, render, ui
except ImportError:
    print("The app needs the package shiny:  pip install shiny")
else:
    app_ui = ui.page_sidebar(
        ui.sidebar(
            ui.input_select("variable", "Variable", ["eruptions", "waiting"]),
            ui.input_slider("bw", "Bandwidth adjustment", 0.2, 4, 1, step=0.2)),
        ui.output_text("summary"),
        ui.output_plot("density_plot"),
        title="Old Faithful explorer")

    def server(input, output, session):
        @reactive.calc
        def x():                          # shared, cached, lazy
            return DATA[input.variable()]

        @render.text
        def summary():
            return summary_text(x())

        @render.plot
        def density_plot():
            return draw_density(x(), input.bw())

    app = App(app_ui, server)


if __name__ == "__main__":
    print("eruptions:", summary_text(DATA["eruptions"]))
    print("waiting  :", summary_text(DATA["waiting"]))
    assert len(DATA["waiting"]) == 272
    assert abs(bandwidth(DATA["eruptions"]) - 0.334777) < 1e-5     # as in R
    grid = np.linspace(-5, 12, 5000)
    area = kde(DATA["eruptions"], grid).sum() * (grid[1] - grid[0])
    assert abs(area - 1) < 1e-3
    for adjust in (0.4, 1, 2, 2.6):
        print(f"adjustment {adjust}: {humps(DATA['eruptions'], adjust)} hump(s)")
    assert humps(DATA["eruptions"], 2) == 2 and humps(DATA["eruptions"], 2.6) == 1
