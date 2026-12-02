# UHECR Point-Source Search & HEALPix PSF Smoothing Framework

A self-contained methodology guide and modular Python toolkit for **astrophysical point-source searches on HEALPix sky maps**—bridging **neutral-particle searches** (such as Pierre Auger EeV neutron searches) and **Galactic-magnetic-field (GMF) backtracked charged-particle searches** (protons and nuclei via `CRPropa3` + JF12).

> **Goal of this repository:** Enable researchers to understand, reproduce, and extend an end-to-end cosmic-ray point-source analysis—from time-shuffled background simulation to PSF sky mapping, Li–Ma significance, blind-search reference distributions, and 95% CL flux upper limits—**without having to reverse-engineer terse legacy papers from scratch.**

---

## 1. Core Intuition: Dropping Particles to Build a Mountain (PSF)

Imagine a true astrophysical point source at a fixed sky coordinate firing cosmic rays toward Earth. Because any detector has a finite angular resolution $\sigma_{\mathrm{det}}$ (and charged particles additionally suffer magnetic-field uncertainty $\sigma_{\mathrm{GMF}}$), reconstructed arrival directions do not land on a single mathematical pinhead.

Instead, like **dropping grains of sand onto a target spot from above**, arrival directions scatter symmetrically in two orthogonal tangent-plane directions $(\Delta x, \Delta y) \sim \mathcal{N}(0, \sigma^2)$ and pile up into a **2D bell-shaped mountain**—the **Point Spread Function (PSF)**:

$$f_{2\mathrm{D}}(\theta) = \frac{1}{2\pi\sigma^2}\exp\!\left(-\frac{\theta^2}{2\sigma^2}\right)$$

Here $\theta = \sqrt{\Delta x^2 + \Delta y^2}$ is the angular distance from the true source. Notice the most basic physical fact: **the mountain is tallest right at the summit ($\theta = 0$).**

### Why Cosmic-Ray Papers Write $p(\theta) \propto \theta \exp(-\theta^2 / 2\sigma^2)$ — and Why It Confuses Everyone

In classic cosmic-ray point-source papers (e.g., *A Search for Point Sources of EeV Neutrons*, ApJ 760, 148, Sec. 3.2), the PSF is written not as $f_{2\mathrm{D}}(\theta)$, but as:

$$p_{1\mathrm{D}}(\theta) = \frac{\theta}{\sigma^2}\exp\!\left(-\frac{\theta^2}{2\sigma^2}\right)$$

If you plug $\theta = 0$ into $p_{1\mathrm{D}}(\theta)$, you get **zero**! Why would the probability be zero right on top of the source?

Because **$p_{1\mathrm{D}}(\theta)$ is not the height of the mountain—it is the amount of sand inside a thin circular ring of radius $\theta$ and width $d\theta$**:

$$p_{1\mathrm{D}}(\theta)\,d\theta = \underbrace{\left[\frac{1}{2\pi\sigma^2}\exp\!\left(-\frac{\theta^2}{2\sigma^2}\right)\right]}_{\text{Mountain height per unit area}} \times \underbrace{(2\pi\theta\,d\theta)}_{\text{Ring circumference }\times\text{ width}} = \frac{\theta}{\sigma^2}\exp\!\left(-\frac{\theta^2}{2\sigma^2}\right)d\theta$$

At the exact summit ($\theta = 0$), the mountain is highest, **but a circle of radius zero has zero circumference ($2\pi\theta = 0$)**, so the ring area vanishes.

Understanding this distinction unlocks **two valid ways** to search for point sources on a high-resolution sky grid:

1. **Method A — Circular Fence / Top-Hat Counting (Auger 2012 Approach):**
   Integrate $p_{1\mathrm{D}}(\theta)$ from $0$ out to a circular window radius $\chi$ to find the fraction of source events captured inside the circle:
   $$\eta(\chi) = \int_0^\chi p_{1\mathrm{D}}(\theta)\,d\theta = 1 - \exp\!\left(-\frac{\chi^2}{2\sigma^2}\right)$$
   * Setting $\eta(\psi) = 0.68$ defines the standard 68% angular containment radius **$\psi = 1.515\,\sigma$**.
   * Maximizing signal-to-background noise $\eta(\chi)/\chi$ yields the optimal Top-Hat search radius **$\chi_{\mathrm{opt}} = 1.585\,\sigma \approx 1.05\,\psi$**, which encloses **$\eta = 71.8\%$** of the mountain.
   * You place a dense grid of target centers on the sky (e.g., `nside = 128`) and count **integer events** falling inside radius $\chi_{\mathrm{opt}}$ around each target.

2. **Method B — Continuous 2D Mountain Smoothing on Equal-Area Pixels (This Framework's Extension):**
   Every HEALPix pixel at a given `nside` **already has the exact same solid-angle area $\Delta\Omega$**. Therefore, to spread each event smoothly across nearby pixels as fractional counts, you must evaluate the **2D mountain height per steradian**, not $p_{1\mathrm{D}}(\theta)$ (evaluating $p_{1\mathrm{D}}$ on pixels double-counts the ring factor $\theta$ and digs an artificial crater at $\theta = 0$).
   On the curved sphere $S^2$, the exact spherical generalization of the 2D Gaussian mountain is the **von Mises–Fisher (vMF)** distribution:
   $$f_{\mathrm{vMF}}(\theta; \kappa) = \frac{\kappa}{4\pi\sinh\kappa}\exp(\kappa\cos\theta), \qquad \kappa = \frac{1}{\sigma^2}$$
   which peaks strictly at $\theta = 0$, handles wide deflection uncertainties without flat-sky distortion, and sums to **exactly $1.0$ event** across each event's footprint ($\sum_j w_{ij} = 1$).

---

## 2. End-to-End Point-Source Search Pipeline (Step-by-Step Guide)

Whether you are searching for **neutral particles** (neutrons, photons, neutrinos) or **charged cosmic rays** (protons/nuclei deflected by the Galactic magnetic field), the complete analysis follows five modular stages:

```text
[Step 1] Event Cuts & Time-Shuffled Background  (Local θ, φ, UTC ──► Galactic l, b)
   │
   ▼
[Step 2] GMF Backtracking & Uncertainty (Optional: Charged Particles via CRPropa3 + JF12)
   │      (Neutral-particle searches skip directly from Step 1 to Step 3)
   ▼
[Step 3] Sky Mapping on HEALPix
   │      ├── Option 1: Non-overlapping Discrete Bins (e.g., Nside = 15)
   │      ├── Option 2: Dense Grid + Overlapping Top-Hat Circles (χ = 1.59σ, Nside = 128)
   │      └── Option 3: Dense Grid + Continuous 2D vMF PSF Smoothing (Nside = 128)
   ▼
[Step 4] Li–Ma Significance & Blind-Search Reference Distribution
   │      (Classic integer Li–Ma, Variance-corrected fractional Li–Ma, Mock Leave-One-Out & Injection)
   ▼
[Step 5] Zech 95% CL Signal & Flux Upper Limits  (s_UL / [η · ω(δ)] vs. Declination)
```

### Step 1: Event Selection & Time-Shuffled Background
Ground-based arrays (such as Pierre Auger in Argentina or Telescope Array in Utah) do not see the sky uniformly; exposure depends strongly on zenith-angle cuts (e.g., $\theta_{\mathrm{zen}} < 60^\circ$) and observatory latitude.
* To build a background expectation $b$ that captures the exact detector acceptance without assuming an analytical exposure formula, we generate $M$ **time-shuffled (scrambled) synthetic datasets** by randomly re-pairing observed arrival times ($\mathrm{UTC}$) with observed local directions $(\theta_{\mathrm{zen}}, \phi_{\mathrm{azi}})$ and converting each pair to Equatorial $(\mathrm{RA}, \mathrm{Dec})$ and Galactic $(l, b)$ coordinates.
* *Coordinate convention note:* Standard IAU horizontal coordinates measure azimuth clockwise from North, whereas Pierre Auger datasets measure azimuth counterclockwise from East ($\phi_{\mathrm{N}} = \pi/2 - \phi_{\mathrm{E}}$).

### Step 2: Galactic Magnetic Field Backtracking & Uncertainty *(Charged Particles Only)*
* **Neutral particles** travel in straight lines ($\sigma = \sigma_{\mathrm{det}}$) and skip this step.
* **Charged cosmic rays** (e.g., assumed protons, $Z=1$) are backtracked from Earth to the Galactic boundary ($r = 20\,\mathrm{kpc}$) by reversing particle charge ($q = -1$) in `CRPropa3` under the **Jansson–Farrar 2012 (JF12)** magnetic field model.
* Backtracking focuses even isotropic events toward the Galactic plane. Passing the **Step 1 time-shuffled datasets through the exact same JF12 backtracking** reproduces these magnetic focusing artifacts in the background map, cleanly canceling them out during significance testing.
* Because the 21 JF12 field parameters carry measurement uncertainties, Monte Carlo random-parameter backtracking determines the energy-dependent angular spread $\sigma_{\mathrm{GMF}}(E)$ (e.g., $\approx 2.16^\circ$ mean separation for $5\,\mathrm{EeV}$ protons).

### Step 3: Sky Mapping Strategies
Given observed directions (or backtracked directions) and angular scale $\sigma$:
* **Discrete Binning:** Partition the sphere into coarse non-overlapping HEALPix pixels matching $\sigma$ (e.g., `nside = 15` for $5\,\mathrm{EeV}$). Fast and uncorrelated, but loses sensitivity when a source sits near pixel borders.
* **Overlapping Top-Hat Windows:** Evaluate a dense grid (`nside = 128`) by counting integer events within $\chi = 1.59\,\sigma$ of each pixel center. Reproduces the Auger 2012 blind-search geometry.
* **2D vMF PSF Smoothing:** Distribute each event across pixels within $n_\sigma\,\sigma$ using exact spherical vMF weights $w_{ij}$, recording both the fractional signal sum $W_j = \sum_i w_{ij}$ and squared-weight variance $V_j = \sum_i w_{ij}^2$.

### Step 4: Li–Ma Significance & Blind-Search Expectations
For a target region with observed count $n$, average simulated background $b$ (obtained by averaging $M$ shuffled realizations, so $N_{\mathrm{off}} = b / \alpha$ with $\alpha = 1/M$), the Li & Ma (1983) likelihood-ratio significance is:

$$S = \mathrm{sign}(n - b)\,\sqrt{2\left[n\ln\!\left(\frac{(1+\alpha)n}{b + \alpha n}\right) + \frac{b}{\alpha}\ln\!\left(\frac{(1+\alpha)b}{b + \alpha n}\right)\right]}$$

* **Why naive PSF smoothing breaks standard Li–Ma (and how we fix it):**
  When discrete events are smoothed onto small pixels (`nside = 128`), $W_j = \sum_i w_{ij}$ is a sum of small fractions ($w_{ij} \ll 1$). Standard Li–Ma assumes Poisson variance $\mathrm{Var}(W_j) = W_j$, whereas the true compound-Poisson variance of weighted counts is $\mathrm{Var}(W_j) = \sum_i w_{ij}^2 \ll W_j$. Plugging $W_j$ directly into standard Li–Ma artificially shrinks significance values toward zero. Scaling effective counts by $N_{\mathrm{eff}} = W_j^2 / V_j$ restores the true $\mathcal{N}(0, 1)$ null distribution at any `nside` while reducing identically to classic Li–Ma when weights are integers ($w_{ij} \in \{0, 1\}$).
* **Reproducing Blind-Search Reference Curves (Leave-One-Out Mock Trials):**
  When using overlapping Top-Hat windows or PSF smoothing on a dense grid, neighboring pixels are spatially correlated. To construct an exact null expectation histogram alongside real data, each of the $M$ shuffled simulation sets can be treated in turn as a mock observation evaluated against the remaining $M - 1$ sets.

### Step 5: 95% CL Flux Upper Limits
When no statistically significant outlier is detected, an upper limit $s_{\mathrm{UL}}$ on the expected number of source events at confidence level $\mathrm{CL}$ (e.g., $0.95$) is obtained via **Zech's (1989) bounded Poisson formula**:

$$\frac{\sum_{k=0}^{n} e^{-(b + s_{\mathrm{UL}})}(b + s_{\mathrm{UL}})^k / k!}{\sum_{k=0}^{n} e^{-b} b^k / k!} = 1 - \mathrm{CL}$$

The directional **95% CL Flux Upper Limit** $[\mathrm{km^{-2}\,yr^{-1}}]$ at each sky target is then:

$$F_{\mathrm{UL}}(\alpha, \delta) = \frac{s_{\mathrm{UL}}(\alpha, \delta)}{\eta \cdot \omega(\delta)}$$

where $\eta$ is the PSF window containment efficiency ($\eta = 0.718$ for a $\chi = 1.59\,\sigma$ Top-Hat window; $\eta = 1$ for full-count binning) and $\omega(\delta)$ is the observatory's directional exposure at declination $\delta$.

---

## 3. Framework Roadmap & Modular Layout

We are actively consolidating standalone PhD analysis scripts into a clean, step-by-step Python package so each stage above can be used independently or snapped together in a few lines of code:

* **Currently implemented (`cr_smoother/`):**
  * `psi_to_sigma`: Convert containment angle $\psi_{68}$ (or arbitrary quantile) to Gaussian $\sigma$.
  * `smooth_healpix_vmf`: Event-by-event 2D spherical vMF PSF smoothing with NESTED sub-pixel supersampling and exact count conservation.
  * `classic_lima_significance` & `weighted_lima_significance`: Standard vs. variance-corrected compound-Poisson Li–Ma significance maps.
  * `backtrack_galactic` & `backtrack_and_smooth`: Multi-threaded `CRPropa3` JF12 Galactic backtracking wrapper.
* **Being migrated & unified next (from [`A-Search-for-proton-like-UHECR-Point-Sources`](https://github.com/KyleIm/A-Search-for-proton-like-UHECR-Point-Sources)):**
  * **Step 1 (`background`)**: Vectorized Local $\leftrightarrow$ Equatorial $\leftrightarrow$ Galactic coordinate transforms & fast Monte Carlo time-shuffling.
  * **Step 2 (`deflection`)**: Built-in JF12 21-parameter uncertainty lookup tables ($1\text{–}10\,\mathrm{EeV}$) and optional `CRPropa3` C++ random-field patch.
  * **Step 3 (`skymap`)**: Unified interface comparing Discrete HEALPix binning, Auger Top-Hat circular windows ($\chi = 1.59\,\sigma$), and 2D vMF PSF smoothing.
  * **Step 4 (`significance`)**: Leave-one-out mock blind-search distribution builder and KDE synthetic point-source injection benchmarks.
  * **Step 5 (`upper_limit` & `plots`)**: Zech (1989) 95% CL upper-limit solver, directional exposure $\omega(\delta)$, declination-band step profiles, and astronomical Mollweide / histogram plotting utilities.

---

## 4. Installation & Current Usage

```bash
pip install -e .
# With test dependencies:
pip install -e ".[dev]"
```

*(On native Windows, install `healpy` via `conda-forge` first; Linux and macOS wheels install directly via `pip`. Install [CRPropa3](https://crpropa.github.io/CRPropa3/pages/Installation.html) separately if using Step 2 Galactic backtracking.)*

```python
from cr_smoother import (
    psi_to_sigma,
    smooth_healpix_vmf,
    classic_lima_significance,
    weighted_lima_significance,
    backtrack_and_smooth,
)

# Convert 68% containment radius (psi) to 2D Gaussian sigma
sigma = psi_to_sigma(2.16, containment=0.68, degrees=True)

# Smooth observed events and 20x time-shuffled background onto nside=128
sig_map, sig_var = smooth_healpix_vmf(sig_l_deg, sig_b_deg, sigma, nside=128, degrees=True)
bkg_map, bkg_var = smooth_healpix_vmf(bkg_l_deg, bkg_b_deg, sigma, nside=128, degrees=True)

# Evaluate variance-corrected Li-Ma significance (alpha = 1 / 20 shuffles)
z_map = weighted_lima_significance(sig_map, sig_var, bkg_map, bkg_var, alpha=1.0 / 20.0)
```

---

## References

* Li, T.-P., & Ma, Y.-Q. (1983), *ApJ*, 272, 317 — Likelihood-ratio significance in gamma-ray astronomy.
* Zech, G. (1989), *NIM-A*, 277, 608 — Upper limits in experiments with background or measurement errors.
* Jansson, R., & Farrar, G. R. (2012), *ApJ*, 757, 14 — A New Model of the Galactic Magnetic Field (JF12).
* Pierre Auger Collaboration (2012), *ApJ*, 760, 148 — *A Search for Point Sources of EeV Neutrons*.
* Im, K. (2026), Ph.D. Dissertation, Case Western Reserve University — *A Search for Proton-Like Point Sources Using 6.5 Years of Auger Herald Dataset*.
