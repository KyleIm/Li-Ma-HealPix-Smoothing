# Li Ma HEALPix Smoothing

Lightweight Python library for **event-by-event spherical Point Spread Function (PSF) smoothing** on equal-area **HEALPix** sky maps using only `numpy`, `healpy`, and (optionally) `CRPropa3` for Galactic magnetic field (JF12) backtracking.

![Demo Comparison](docs/demo_comparison.png)

Regenerate the figure with `python examples/generate_demo_figure.py` after installing the dev dependencies.

## Motivation & Mathematical Background

When cosmic-ray event statistics are limited, increasing HEALPix resolution (`nside`) leads to sparse integer counts, whereas coarse bins sacrifice angular resolution. Smoothing discrete arrival directions by each event's angular uncertainty ($\sigma_i$, combining detector resolution and magnetic-field deflection uncertainty) produces a continuous fractional-count sky map.

### Avoiding the $\theta = 0$ Ring-Jacobian Trap
In cosmic-ray point-source literature (e.g., Pierre Auger Collaboration EeV neutron searches, Sec. 3.2), the 1D radial probability density of angular separation $\theta$ is written as a Rayleigh distribution:

$$p_{1\mathrm{D}}(\theta) = \frac{\theta}{\sigma^2}\exp\left(-\frac{\theta^2}{2\sigma^2}\right)$$

where the prefactor $\theta$ comes from integrating over the ring circumference $2\pi\theta\,d\theta$. Evaluating $p_{1\mathrm{D}}(\theta)$ directly on equal-area HEALPix pixels double-counts the ring Jacobian and creates an artificial zero hole at $\theta = 0$.

Instead, HEALPix pixels have uniform solid angle $\Delta\Omega$, so pixel weights must be evaluated from the **2D per-steradian spherical density**—specifically the **von Mises–Fisher (vMF)** kernel on $S^2$:

$$f_{\mathrm{vMF}}(\theta; \kappa) = \frac{\kappa}{4\pi\sinh\kappa}\exp(\kappa\cos\theta), \qquad \kappa = \frac{1}{\sigma^2}$$

which attains its maximum strictly at $\theta = 0$ ($\cos\theta = 1$), handles arbitrary spherical angles without flat-sky distortion, and strictly conserves total event count ($\sum_j W_j = N$) when normalized over each event's `healpy.query_disc` footprint.

### Variance-Corrected Weighted Li–Ma Significance
Fractional PSF-smoothed pixel counts follow a compound Poisson distribution whose variance is $\sum_i w_{ij}^2 \ll \sum_i w_{ij}$. `weighted_lima_significance` tracks both $\sum_i w_{ij}$ and $\sum_i w_{ij}^2$ to scale effective on/off counts before evaluating Li & Ma (1983) Eq. 17, recovering approximately unit null variance for isotropic on/off samples smoothed with the same PSF while reducing identically to classic Li–Ma for unsmoothed integer maps.

## Installation

```bash
pip install -e .
# With dev test dependencies:
pip install -e ".[dev]"
```

On native Windows, install `healpy` from conda-forge before running the pip
command. PyPI provides binary wheels for Linux and macOS.

Install [CRPropa3](https://crpropa.github.io/CRPropa3/pages/Installation.html) separately for Galactic backtracking.

## Quick Start

```python
from cr_smoother import (
    psi_to_sigma,
    smooth_healpix_vmf,
    classic_lima_significance,
    weighted_lima_significance,
    backtrack_and_smooth,
)

# 1. Convert 68% containment radius (e.g. 2.16 deg) to Gaussian sigma
sigma = psi_to_sigma(2.16, containment=0.68, degrees=True)

# 2. Smooth signal and 20x time-shuffled background onto nside=128
sig_map, sig_var = smooth_healpix_vmf(sig_l_deg, sig_b_deg, sigma, nside=128, degrees=True)
bkg_map, bkg_var = smooth_healpix_vmf(bkg_l_deg, bkg_b_deg, sigma, nside=128, degrees=True)

# 3. Compare the two significance maps on the same fractional inputs
z_classic = classic_lima_significance(sig_map, bkg_map, alpha=1.0 / 20.0)
z_map = weighted_lima_significance(sig_map, sig_var, bkg_map, bkg_var, alpha=1.0 / 20.0)

# 4. Optional: Backtrack protons in JF12 via CRPropa3 + smooth in one step
bt_map, bt_var, bt_l, bt_b = backtrack_and_smooth(
    obs_l_deg, obs_b_deg, energy_eev, sigma=sigma, nside=128, degrees=True
)
```

Angles default to radians. Pass `degrees=True` to `psi_to_sigma`,
`smooth_healpix_vmf`, `backtrack_galactic`, or `backtrack_and_smooth` to use
degrees. Returned sigma and backtracked coordinates use the selected unit.

In the seeded isotropic test, classic Li–Ma gives a much narrower null
distribution than a standard normal. Weighted Li–Ma uses the sums of squared
PSF contributions and recovers a standard deviation near one. Both methods
agree for unsmoothed, unit-weight integer counts.

## References
- Li, T.-P., & Ma, Y.-Q. (1983), *ApJ*, 272, 317.
- Hall, P., Watson, G. S., & Cabrera, J. (1987), *Biometrika*, 74(4), 751–762.
- Braun, J., et al. (2008), *Astroparticle Physics*, 29(4), 299–305.
- Pierre Auger Collaboration (2012), *ApJ*, 760, 148 (*A Search for Point Sources of EeV Neutrons*).
- de Bony de Lavergne, M., et al. (2024), `arXiv:2401.16103` (*Adaptive Kernel Density Estimation for Improved Sky Map Computation*).
