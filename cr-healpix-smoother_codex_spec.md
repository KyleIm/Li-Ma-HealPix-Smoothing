# Codex Build & Publish Specification: `cr-healpix-smoother`

## Instructions for Codex
Create a clean, standalone Python library repository named `cr-healpix-smoother` containing all files specified below, run the test suite (`pytest`) to verify every mathematical and statistical check passes, and commit/push the library to GitHub.

---

## Repository Layout

```text
cr-healpix-smoother/
├── .gitignore
├── LICENSE
├── pyproject.toml
├── README.md
├── cr_smoother/
│   ├── __init__.py
│   ├── smoother.py
│   └── backtrack.py
└── tests/
    └── test_smoother.py
```

---

## 1. `.gitignore`

```gitignore
__pycache__/
*.py[cod]
*$py.class
*.egg-info/
dist/
build/
.pytest_cache/
.venv/
venv/
.DS_Store
```

---

## 2. `LICENSE`

```text
MIT License

Copyright (c) 2026 Kyle Im

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

---

## 3. `pyproject.toml`

```toml
[build-system]
requires = ["setuptools>=64"]
build-backend = "setuptools.build_meta"

[project]
name = "cr-healpix-smoother"
version = "0.1.0"
description = "Event-by-event spherical PSF (von Mises-Fisher) smoothing and CRPropa3 backtracking on HEALPix grids"
readme = "README.md"
requires-python = ">=3.9"
license = {text = "MIT"}
authors = [
    {name = "Kyle Im"}
]
dependencies = [
    "numpy>=1.22",
    "healpy>=1.16",
]

[project.optional-dependencies]
crpropa = ["crpropa"]
dev = ["pytest>=7.0"]
```

---

## 4. `README.md`

```markdown
# cr-healpix-smoother

Lightweight Python library for **event-by-event spherical Point Spread Function (PSF) smoothing** on equal-area **HEALPix** sky maps using only `numpy`, `healpy`, and (optionally) `CRPropa3` for Galactic magnetic field (JF12) backtracking.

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
Fractional PSF-smoothed pixel counts follow a compound Poisson distribution whose variance is $\sum_i w_{ij}^2 \ll \sum_i w_{ij}$. `weighted_lima_significance` tracks both $\sum_i w_{ij}$ and $\sum_i w_{ij}^2$ to scale effective on/off counts before evaluating Li & Ma (1983) Eq. 17, preserving a standard normal $\mathcal{N}(0, 1)$ null distribution against time-shuffled backgrounds while reducing identically to classic Li–Ma for unsmoothed integer maps.

## Installation

```bash
pip install -e .
# With dev test dependencies:
pip install -e ".[dev]"
```

## Quick Start

```python
import numpy as np
from cr_smoother import (
    psi_to_sigma,
    smooth_healpix_vmf,
    weighted_lima_significance,
    backtrack_and_smooth,
)

# 1. Convert 68% containment radius (e.g. 2.16 deg) to Gaussian sigma
sigma = psi_to_sigma(np.deg2rad(2.16), containment=0.68)

# 2. Smooth signal and 20x time-shuffled background onto nside=128
sig_map, sig_var = smooth_healpix_vmf(sig_l_rad, sig_b_rad, sigma, nside=128)
bkg_map, bkg_var = smooth_healpix_vmf(bkg_l_rad, bkg_b_rad, sigma, nside=128)

# 3. Compute variance-corrected Weighted Li-Ma significance map
z_map = weighted_lima_significance(sig_map, sig_var, bkg_map, bkg_var, alpha=1.0 / 20.0)

# 4. Optional: Backtrack protons in JF12 via CRPropa3 + smooth in one step
bt_map, bt_var, bt_l, bt_b = backtrack_and_smooth(
    obs_l_rad, obs_b_rad, energy_eev, sigma_rad=sigma, nside=128
)
```

## References
- Li, T.-P., & Ma, Y.-Q. (1983), *ApJ*, 272, 317.
- Hall, P., Watson, G. S., & Cabrera, J. (1987), *Biometrika*, 74(4), 751–762.
- Braun, J., et al. (2008), *Astroparticle Physics*, 29(4), 299–305.
- Pierre Auger Collaboration (2012), *ApJ*, 760, 148 (*A Search for Point Sources of EeV Neutrons*).
- de Bony de Lavergne, M., et al. (2024), `arXiv:2401.16103` (*Adaptive Kernel Density Estimation for Improved Sky Map Computation*).
```

---

## 5. `cr_smoother/__init__.py`

```python
from .smoother import (
    psi_to_sigma,
    smooth_healpix_vmf,
    weighted_lima_significance,
)
from .backtrack import (
    backtrack_galactic,
    backtrack_and_smooth,
)

__all__ = [
    "psi_to_sigma",
    "smooth_healpix_vmf",
    "weighted_lima_significance",
    "backtrack_galactic",
    "backtrack_and_smooth",
]
```

---

## 6. `cr_smoother/smoother.py`

```python
from __future__ import annotations
import numpy as np
import healpy as hp


def psi_to_sigma(psi_rad: float | np.ndarray, containment: float = 0.68) -> float | np.ndarray:
    """Convert angular containment radius (e.g. 68% PSF psi_68) to 2D Gaussian sigma.

    For containment=0.68, the conversion factor is sqrt(-2 * ln(0.32)) = 1.50959 (~1.51).
    """
    if not (0.0 < containment < 1.0):
        raise ValueError("containment must be strictly between 0 and 1.")
    factor = np.sqrt(-2.0 * np.log(1.0 - containment))
    if isinstance(psi_rad, np.ndarray):
        return np.asarray(psi_rad, dtype=np.float64) / factor
    return float(psi_rad / factor)


def smooth_healpix_vmf(
    lon_rad: np.ndarray,
    lat_rad: np.ndarray,
    sigma_rad: float | np.ndarray,
    nside: int = 128,
    weights: np.ndarray | None = None,
    truncate_sigma: float = 5.0,
    min_sigma_over_pix: float = 2.5,
    super_factor: int = 4,
) -> tuple[np.ndarray, np.ndarray]:
    """Smooth discrete cosmic-ray events onto a HEALPix map using a 2D spherical vMF PSF.

    Parameters
    ----------
    lon_rad, lat_rad : array-like of shape (N,)
        Longitude (Galactic l or Equatorial RA) and latitude (Galactic b or Dec) in radians.
        Latitude must lie in [-pi/2, pi/2].
    sigma_rad : float or array-like of shape (N,)
        Per-event or global angular resolution parameter sigma in radians.
    nside : int
        Target HEALPix nside (RING ordering).
    weights : array-like of shape (N,), optional
        Per-event weights (defaults to 1.0 per event).
    truncate_sigma : float
        Query disc truncation radius in multiples of sigma_rad (default 5.0).
    min_sigma_over_pix : float
        If pixel resolution exceeds sigma / min_sigma_over_pix, supersample on a finer NESTED grid.
    super_factor : int
        Power-of-two nside multiplier used when supersampling is active (default 4 -> 16 subpixels).

    Returns
    -------
    skymap : np.ndarray of shape (npix,)
        Fractional event count map in RING ordering. Total sum equals sum(weights).
    var_map : np.ndarray of shape (npix,)
        Sum of squared fractional contributions per pixel, required for exact Weighted Li-Ma.
    """
    if super_factor < 1 or (super_factor & (super_factor - 1)) != 0:
        raise ValueError("super_factor must be a positive power of 2 (e.g., 1, 2, 4, 8).")

    lon = np.mod(np.asarray(lon_rad, dtype=np.float64), 2.0 * np.pi)
    lat = np.asarray(lat_rad, dtype=np.float64)
    n_events = lon.size
    if lat.size != n_events:
        raise ValueError("lon_rad and lat_rad must have the same length.")
    if np.any((lat < -0.5 * np.pi - 1e-12) | (lat > 0.5 * np.pi + 1e-12)):
        raise ValueError("lat_rad must be within [-pi/2, pi/2].")

    sigmas = np.broadcast_to(np.asarray(sigma_rad, dtype=np.float64), (n_events,))
    if np.any(sigmas <= 0.0):
        raise ValueError("All sigma_rad values must be strictly positive.")

    ev_weights = (
        np.ones(n_events, dtype=np.float64)
        if weights is None
        else np.asarray(weights, dtype=np.float64)
    )
    if ev_weights.size != n_events:
        raise ValueError("weights must have the same length as lon_rad.")

    npix = hp.nside2npix(nside)
    skymap = np.zeros(npix, dtype=np.float64)
    var_map = np.zeros(npix, dtype=np.float64)

    theta = np.clip(0.5 * np.pi - lat, 0.0, np.pi)
    vecs = np.column_stack(hp.ang2vec(theta, lon))
    pix_resol = hp.nside2resol(nside)
    subpix_per_parent = super_factor * super_factor

    for i in range(n_events):
        s_i = float(sigmas[i])
        w_i = float(ev_weights[i])
        v_i = vecs[i]
        kappa = 1.0 / (s_i * s_i)
        radius = min(np.pi, max(truncate_sigma * s_i, 2.0 * pix_resol))

        if super_factor > 1 and pix_resol > (s_i / min_sigma_over_pix):
            nside_hi = nside * super_factor
            pix_hi = hp.query_disc(nside_hi, v_i, radius, inclusive=True, nest=True)
            pix_vecs = np.column_stack(hp.pix2vec(nside_hi, pix_hi, nest=True))
            cos_d = np.clip(pix_vecs @ v_i, -1.0, 1.0)
            raw = np.exp(kappa * (cos_d - 1.0))
            w_hi = raw / raw.sum()

            parent_nest = pix_hi // subpix_per_parent
            uniq_nest, inv = np.unique(parent_nest, return_inverse=True)
            p_ij = np.bincount(inv, weights=w_hi)
            pix_ring = hp.nest2ring(nside, uniq_nest)
        else:
            pix_ring = hp.query_disc(nside, v_i, radius, inclusive=True, nest=False)
            pix_vecs = np.column_stack(hp.pix2vec(nside, pix_ring, nest=False))
            cos_d = np.clip(pix_vecs @ v_i, -1.0, 1.0)
            raw = np.exp(kappa * (cos_d - 1.0))
            p_ij = raw / raw.sum()

        contrib = w_i * p_ij
        skymap[pix_ring] += contrib
        var_map[pix_ring] += contrib * contrib

    return skymap, var_map


def weighted_lima_significance(
    sig_map: np.ndarray,
    sig_var: np.ndarray,
    bkg_map_raw: np.ndarray,
    bkg_var_raw: np.ndarray,
    alpha: float,
    min_expected_bkg: float = 1e-6,
) -> np.ndarray:
    """Compute variance-corrected Weighted Li-Ma significance for fractional PSF maps.

    When sig_map and bkg_map_raw are unsmoothed integer counts (sig_var == sig_map
    and bkg_var_raw == bkg_map_raw), this reduces identically to Li & Ma (1983) Eq. 17.
    """
    if alpha <= 0.0:
        raise ValueError("Exposure ratio alpha (= 1 / n_shuffles) must be positive.")

    sig_map = np.asarray(sig_map, dtype=np.float64)
    sig_var = np.asarray(sig_var, dtype=np.float64)
    bkg_map_raw = np.asarray(bkg_map_raw, dtype=np.float64)
    bkg_var_raw = np.asarray(bkg_var_raw, dtype=np.float64)

    z_map = np.zeros_like(sig_map, dtype=np.float64)
    denom_var = sig_var + bkg_var_raw
    valid = (denom_var > 0.0) & ((alpha * bkg_map_raw) >= min_expected_bkg)

    s = sig_map[valid]
    b = bkg_map_raw[valid]
    scale = (s + b) / denom_var[valid]

    n_on = scale * s
    n_off = scale * b
    n_tot = n_on + n_off

    t1 = np.zeros_like(n_on)
    m_on = n_on > 0.0
    t1[m_on] = n_on[m_on] * np.log(((1.0 + alpha) / alpha) * (n_on[m_on] / n_tot[m_on]))

    t2 = np.zeros_like(n_off)
    m_off = n_off > 0.0
    t2[m_off] = n_off[m_off] * np.log((1.0 + alpha) * (n_off[m_off] / n_tot[m_off]))

    ts = 2.0 * np.maximum(t1 + t2, 0.0)
    sign = np.where(n_on >= alpha * n_off, 1.0, -1.0)
    z_map[valid] = sign * np.sqrt(ts)
    return z_map
```

---

## 7. `cr_smoother/backtrack.py`

```python
from __future__ import annotations
import numpy as np
from .smoother import smooth_healpix_vmf


def backtrack_galactic(
    lon_rad: np.ndarray,
    lat_rad: np.ndarray,
    energy_eev: float | np.ndarray,
    mass_a: int = 1,
    charge_z: int = 1,
    field=None,
    striated_seed: int | None = None,
    turbulent_seed: int | None = None,
    observer_pos_kpc: tuple[float, float, float] = (-8.5, 0.0, 0.0),
    gal_radius_kpc: float = 20.0,
    tol: float = 1e-4,
    min_step_pc: float = 0.1,
    max_step_pc: float = 100.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Backtrack cosmic rays through the Galactic magnetic field (JF12 default) via CRPropa3.

    Uses CandidateVector so CRPropa3 propagates all events in parallel across CPU threads.
    """
    try:
        import crpropa as cr
    except ImportError as exc:
        raise ImportError(
            "CRPropa3 (`crpropa`) is required for Galactic backtracking."
        ) from exc

    lon = np.asarray(lon_rad, dtype=np.float64)
    lat = np.asarray(lat_rad, dtype=np.float64)
    if lon.size != lat.size:
        raise ValueError("lon_rad and lat_rad must have the same length.")
    energies = np.broadcast_to(np.asarray(energy_eev, dtype=np.float64), lon.shape)

    if field is None:
        field = cr.JF12Field()
        if striated_seed is not None:
            field.randomStriated(int(striated_seed))
        if turbulent_seed is not None:
            field.randomTurbulent(int(turbulent_seed))

    # Opposite charge (-pid) for time-reversed Galactic backtracking
    pid = -cr.nucleusId(int(mass_a), int(charge_z))
    pos = cr.Vector3d(*observer_pos_kpc) * cr.kpc

    sim = cr.ModuleList()
    sim.add(cr.PropagationCK(field, tol, min_step_pc * cr.parsec, max_step_pc * cr.parsec))
    obs = cr.Observer()
    obs.add(cr.ObserverSurface(cr.Sphere(cr.Vector3d(0.0), gal_radius_kpc * cr.kpc)))
    sim.add(obs)

    cv = cr.CandidateVector()
    for l_i, b_i, e_i in zip(lon, lat, energies):
        direction = cr.Vector3d()
        direction.setRThetaPhi(1.0, 0.5 * np.pi - float(b_i), float(l_i))
        state = cr.ParticleState(pid, float(e_i) * cr.EeV, pos, direction)
        cv.push_back(cr.CandidateRefPtr(cr.Candidate(state)))

    sim.run(cv)

    bt_lon = np.empty(lon.size, dtype=np.float64)
    bt_lat = np.empty(lat.size, dtype=np.float64)
    for idx, cand in enumerate(cv):
        d_out = cand.current.getDirection()
        bt_lon[idx] = d_out.getPhi()
        bt_lat[idx] = 0.5 * np.pi - d_out.getTheta()

    return bt_lon, bt_lat


def backtrack_and_smooth(
    lon_rad: np.ndarray,
    lat_rad: np.ndarray,
    energy_eev: float | np.ndarray,
    sigma_rad: float | np.ndarray,
    nside: int = 128,
    weights: np.ndarray | None = None,
    **backtrack_kwargs,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """One-step pipeline: CRPropa3 Galactic backtracking followed by HEALPix vMF PSF smoothing."""
    bt_lon, bt_lat = backtrack_galactic(lon_rad, lat_rad, energy_eev, **backtrack_kwargs)
    skymap, var_map = smooth_healpix_vmf(
        bt_lon, bt_lat, sigma_rad=sigma_rad, nside=nside, weights=weights
    )
    return skymap, var_map, bt_lon, bt_lat
```

---

## 8. `tests/test_smoother.py`

```python
import numpy as np
import healpy as hp
from cr_smoother import psi_to_sigma, smooth_healpix_vmf, weighted_lima_significance


def test_total_count_conservation_and_center_peak():
    rng = np.random.default_rng(42)
    n_events = 250
    lon = rng.uniform(0.0, 2.0 * np.pi, size=n_events)
    lat = np.arcsin(rng.uniform(-1.0, 1.0, size=n_events))
    sigmas = np.deg2rad(rng.uniform(0.8, 3.0, size=n_events))

    skymap, var_map = smooth_healpix_vmf(lon, lat, sigmas, nside=64)
    assert np.isclose(skymap.sum(), n_events, rtol=1e-12)
    assert np.all(var_map <= skymap + 1e-15)

    # Single event check: pixel containing the true direction must hold the global maximum
    single_map, _ = smooth_healpix_vmf(
        np.array([1.2]), np.array([0.3]), np.deg2rad(2.0), nside=128
    )
    host_pix = hp.ang2pix(128, 0.5 * np.pi - 0.3, 1.2)
    assert int(np.argmax(single_map)) == int(host_pix)


def test_supersampling_branch_conserves_counts():
    # Coarse grid (nside=16, resol ~3.66 deg) with narrow PSF (sigma = 1.2 deg) triggers supersampling
    skymap, var_map = smooth_healpix_vmf(
        np.array([0.5, 2.1]),
        np.array([-0.2, 0.4]),
        np.deg2rad(1.2),
        nside=16,
        super_factor=4,
    )
    assert np.isclose(skymap.sum(), 2.0, rtol=1e-12)
    assert np.all(var_map > 0.0) == False  # only disc pixels are > 0
    assert var_map.sum() > 0.0


def test_68_percent_containment_matches_auger_psf():
    psi_68 = np.deg2rad(2.16)
    sigma = psi_to_sigma(psi_68, containment=0.68)
    nside = 256

    skymap, _ = smooth_healpix_vmf(np.array([0.0]), np.array([0.0]), sigma, nside=nside)
    vec0 = hp.ang2vec(0.5 * np.pi, 0.0)
    disc_pix = hp.query_disc(nside, vec0, psi_68, inclusive=False)
    contained_prob = skymap[disc_pix].sum()

    assert np.isclose(contained_prob, 0.68, atol=0.015)


def test_weighted_lima_null_distribution_and_integer_equivalence():
    rng = np.random.default_rng(7)
    n_sig = 3000
    n_shuffles = 20
    n_bkg = n_sig * n_shuffles
    sigma = np.deg2rad(2.16)
    nside = 32

    sig_lon = rng.uniform(0.0, 2.0 * np.pi, size=n_sig)
    sig_lat = np.arcsin(rng.uniform(-1.0, 1.0, size=n_sig))
    bkg_lon = rng.uniform(0.0, 2.0 * np.pi, size=n_bkg)
    bkg_lat = np.arcsin(rng.uniform(-1.0, 1.0, size=n_bkg))

    sig_map, sig_var = smooth_healpix_vmf(sig_lon, sig_lat, sigma, nside=nside)
    bkg_map, bkg_var = smooth_healpix_vmf(bkg_lon, bkg_lat, sigma, nside=nside)

    z = weighted_lima_significance(sig_map, sig_var, bkg_map, bkg_var, alpha=1.0 / n_shuffles)
    assert abs(np.mean(z)) < 0.08
    assert 0.85 < np.std(z) < 1.15

    # Exact equivalence to classic Li & Ma (1983) Eq. 17 when counts are unsmoothed integers
    n_on = np.array([15.0])
    n_off = np.array([200.0])
    alpha = 0.05
    z_int = weighted_lima_significance(n_on, n_on, n_off, n_off, alpha=alpha)[0]
    expected_ts = 2.0 * (
        15.0 * np.log((1.05 / 0.05) * (15.0 / 215.0))
        + 200.0 * np.log(1.05 * (200.0 / 215.0))
    )
    assert np.isclose(z_int, np.sqrt(expected_ts), rtol=1e-12)
```
