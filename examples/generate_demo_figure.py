"""Generate the README figure with a seeded isotropic on/off simulation."""

from pathlib import Path

import healpy as hp
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

from cr_smoother import (
    classic_lima_significance,
    psi_to_sigma,
    smooth_healpix_vmf,
    weighted_lima_significance,
)


NSIDE = 64
PSI_68 = 2.16
SOURCE_LON, SOURCE_LAT = 120.0, 0.0
BACKGROUND_EVENTS, SOURCE_EVENTS = 120_000, 160
CLASSIC_COLOR, WEIGHTED_COLOR, SOURCE_COLOR = "#A23C2E", "#126C8A", "#59468F"
OUTPUT = Path(__file__).resolve().parents[1] / "docs" / "demo_comparison.png"


def isotropic_directions(rng, size):
    lon = rng.uniform(0, 360, size)
    lat = np.rad2deg(np.arcsin(rng.uniform(-1, 1, size)))
    return lon, lat


def simulate(sigma):
    rng = np.random.default_rng(720)
    on_lon, on_lat = isotropic_directions(rng, rng.poisson(BACKGROUND_EVENTS))
    off_lon, off_lat = isotropic_directions(rng, rng.poisson(BACKGROUND_EVENTS))
    on_lon = np.r_[on_lon, np.full(SOURCE_EVENTS, SOURCE_LON)]
    on_lat = np.r_[on_lat, np.full(SOURCE_EVENTS, SOURCE_LAT)]
    on, on_var = smooth_healpix_vmf(on_lon, on_lat, sigma, nside=NSIDE, degrees=True)
    off, off_var = smooth_healpix_vmf(off_lon, off_lat, sigma, nside=NSIDE, degrees=True)
    classic = classic_lima_significance(on, off, alpha=1)
    weighted = weighted_lima_significance(on, on_var, off, off_var, alpha=1)
    return on, classic, weighted


def draw_profile(ax, sigma):
    theta = np.linspace(0, 4 * PSI_68, 500)
    ratio = theta / sigma
    rayleigh = ratio * np.exp((1 - ratio**2) / 2)
    vmf = np.exp(-2 * (np.sin(np.deg2rad(theta) / 2) / np.deg2rad(sigma)) ** 2)
    ax.plot(theta, rayleigh, color=CLASSIC_COLOR, ls="--", label="1D Rayleigh")
    ax.plot(theta, vmf, color=WEIGHTED_COLOR, label="2D vMF")
    ax.scatter([0, 0], [0, 1], color=[CLASSIC_COLOR, WEIGHTED_COLOR], zorder=4)
    ax.set(xlabel=r"Angular separation $\theta$ (deg)", ylabel="Relative weight",
           xlim=(-0.24, theta[-1]), ylim=(-0.04, 1.10))
    ax.legend(loc="upper right")


def draw_sky(ax, skymap):
    extent = 7.0
    offsets = np.linspace(-extent, extent, 281)
    x, y = np.meshgrid(offsets, offsets)
    pixels = hp.ang2pix(NSIDE, SOURCE_LON + x, SOURCE_LAT + y, lonlat=True)
    image = ax.imshow(skymap[pixels], origin="lower", cmap="cividis",
                      extent=(-extent, extent, -extent, extent), interpolation="nearest")
    ax.scatter(0, 0, marker="+", c="white", s=90, linewidths=1.2, label="Injected position")
    ax.set(xlabel="Longitude offset (deg)", ylabel="Latitude offset (deg)")
    ax.set_xticks([-6, -3, 0, 3, 6])
    ax.set_yticks([-6, -3, 0, 3, 6])
    bar = ax.figure.colorbar(image, ax=ax, location="bottom", shrink=0.92, pad=0.22,
                             aspect=28)
    bar.set_label("Smoothed counts per pixel")
    bar.locator = MaxNLocator(5)
    bar.update_ticks()


def draw_significance(ax, classic, weighted):
    source_vector = hp.ang2vec(SOURCE_LON, SOURCE_LAT, lonlat=True)
    background = np.ones(classic.size, dtype=bool)
    background[hp.query_disc(NSIDE, source_vector, np.deg2rad(10))] = False
    classic_bg, weighted_bg = classic[background], weighted[background]
    classic_std, weighted_std = np.std(classic_bg), np.std(weighted_bg)
    peak = np.max(weighted[hp.query_disc(NSIDE, source_vector, np.deg2rad(PSI_68))])
    if not (classic_std < 0.5 and 0.85 < weighted_std < 1.15 and peak > 5):
        raise RuntimeError(f"Unexpected demo statistics: {classic_std=:.3f}, {weighted_std=:.3f}, {peak=:.3f}")

    bins = np.linspace(-4.5, 4.5, 109)
    ax.hist(classic_bg, bins=bins, density=True, histtype="step", linewidth=1.7,
            color=CLASSIC_COLOR, label=f"Classic ($s={classic_std:.2f}$)")
    ax.hist(weighted_bg, bins=bins, density=True, histtype="step", linewidth=1.7,
            color=WEIGHTED_COLOR, label=f"Weighted ($s={weighted_std:.2f}$)")
    z = np.linspace(-4.5, 4.5, 500)
    ax.plot(z, np.exp(-z**2 / 2) / np.sqrt(2 * np.pi), color="#333333",
            ls="--", label=r"$\mathcal{N}(0,1)$")
    ax.axvline(peak, color=SOURCE_COLOR, lw=1, ls=":", ymax=0.43)
    ax.scatter(peak, 0, color=SOURCE_COLOR, marker="D", clip_on=False, zorder=5)
    ax.annotate(f"Source peak\n{peak:.1f}$\\sigma$", xy=(peak, 0.43),
                ha="right", va="bottom", color=SOURCE_COLOR)
    ax.set(xlabel="Li–Ma significance", ylabel="Background probability density",
           xlim=(-4.5, peak + 0.7), ylim=(0, None))
    ax.legend(loc="upper right")
    print(f"Background std: classic={classic_std:.3f}, weighted={weighted_std:.3f}; "
          f"weighted source peak={peak:.2f} sigma")


def main():
    sigma = psi_to_sigma(psi=PSI_68, degrees=True)
    skymap, classic, weighted = simulate(sigma)
    plt.rcParams.update({
        "font.size": 10, "axes.titlesize": 12, "axes.labelsize": 10,
        "axes.spines.top": False, "axes.spines.right": False,
        "legend.frameon": False, "legend.fontsize": 9, "lines.linewidth": 1.8,
    })
    fig, axes = plt.subplots(1, 3, figsize=(12.6, 3.65), layout="constrained",
                             gridspec_kw={"width_ratios": [1, 1.05, 1.4]})
    draw_profile(axes[0], sigma)
    draw_sky(axes[1], skymap)
    draw_significance(axes[2], classic, weighted)
    for ax, title in zip(axes, ("(a) PSF profile", "(b) Source region", "(c) Null calibration")):
        ax.set_title(title, loc="left", fontweight="semibold", pad=8)
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUTPUT, dpi=220, facecolor="white")
    plt.close(fig)
    print(f"Saved {OUTPUT.relative_to(OUTPUT.parents[1])}")


if __name__ == "__main__":
    main()
