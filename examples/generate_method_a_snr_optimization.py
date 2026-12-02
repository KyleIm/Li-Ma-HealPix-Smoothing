"""Render the normalized Method A radius optimization curves."""

from math import expm1, log1p
from pathlib import Path

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
import numpy as np


OUTPUT = Path(__file__).resolve().parents[1] / "docs/figures/method_a_snr_optimization.png"
MAX_RADIUS = 5.0


def optimal_radius():
    """Find the nonzero root of x²/2 = log(1 + x²) by bisection."""
    lower, upper = 1.0, 2.0
    for _ in range(48):
        x = (lower + upper) / 2
        if x**2 / 2 < log1p(x**2):
            lower = x
        else:
            upper = x
    return (lower + upper) / 2


def main():
    optimum = optimal_radius()
    radius = np.linspace(0, MAX_RADIUS, 501)
    containment = -np.expm1(-radius**2 / 2)
    snr = np.divide(containment, radius, out=np.zeros_like(radius), where=radius > 0)
    peak_snr = -expm1(-optimum**2 / 2) / optimum

    figure = Figure(figsize=(7.2, 4.3), layout="constrained")
    FigureCanvasAgg(figure)
    ax = figure.subplots()
    ax.plot(radius, containment, color="#176A83", lw=2.3, label="Signal containment")
    ax.plot(radius, radius / MAX_RADIUS, color="#994135", lw=2.1, ls=":",
            label="Background noise (scaled)")
    ax.plot(radius, snr / peak_snr, color="#57468A", lw=2.3, label="SNR (scaled)")
    ax.axvline(optimum, color="#333333", lw=1.3, ls="--")
    ax.annotate(rf"$x_{{\mathrm{{opt}}}}={optimum:.4f}$", (optimum, 0.17),
                xytext=(8, 0), textcoords="offset points", va="center")
    ax.set(xlabel=r"Window radius, $x=\chi/\sigma$", ylabel="Containment or scaled value",
           xlim=(0, MAX_RADIUS), ylim=(0, 1.06))
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", alpha=0.2)
    ax.legend(loc="lower right", frameon=False)
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(OUTPUT, dpi=220, facecolor="white")


if __name__ == "__main__":
    main()
