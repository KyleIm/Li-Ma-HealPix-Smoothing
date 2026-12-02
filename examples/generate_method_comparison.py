"""Plot peak-normalized conceptual weights for the two search methods."""

from pathlib import Path

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
import numpy as np


OUTPUT = (
    Path(__file__).resolve().parents[1] / "docs" / "figures" / "method_a_vs_method_b.png"
)


def main():
    cutoff = 1.585
    theta = np.linspace(0, 4, 401)
    figure = Figure(figsize=(7.2, 4.1), layout="constrained")
    FigureCanvasAgg(figure)
    ax = figure.subplots()
    ax.step(
        [0, cutoff, theta[-1]], [1, 0, 0], where="post", color="#994135",
        linestyle="--", linewidth=2.2, label=r"Method A · Top hat ($\chi=1.585\sigma$)",
    )
    ax.plot(
        theta, np.exp(-0.5 * theta**2), color="#176A83", linewidth=2.4,
        label="Method B · Gaussian-style PSF",
    )
    ax.set(
        xlabel=r"Angular distance, $\theta/\sigma$",
        ylabel="Normalized weight",
        xlim=(0, theta[-1]),
        ylim=(-0.05, 1.07),
    )
    ax.spines[["right", "top"]].set_visible(False)
    ax.grid(axis="y", alpha=0.2)
    ax.legend(loc="upper right", frameon=False)
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(OUTPUT, dpi=200, facecolor="white")


if __name__ == "__main__":
    main()
