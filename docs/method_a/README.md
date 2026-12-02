# Method A — Optimized Top-Hat Counting

Place a circular window of angular radius $\chi$ around each test direction. Count every event inside the window once for that target, and apply the same window to the observed and background samples.

[Bonifazi (2009)](https://arxiv.org/abs/0901.3138) describes the Auger surface-detector reconstruction and its directional uncertainties. [Pierre Auger Collaboration (2012), *ApJ* 760, 148](https://arxiv.org/abs/1211.4901) describes the EeV neutron search. The intermediate derivations and numerical evaluations below are provided by this repository. Values taken from the papers are identified separately.

## 1. Estimate the PSF width from shower reconstruction

The surface detector fits the shower-front geometry to particle arrival times measured at the triggered stations. The timing uncertainty model enters the fit, and the directional variances come from the reconstruction. The fitted zenith angle $\theta_z$ is measured from the local vertical, and $\phi$ is the local azimuth. The variances $V[\theta_z]$ and $V[\phi]$ describe the statistical uncertainty of those fitted angles. Station timing precision and geometry affect the result. Bonifazi reports the resolution separately by zenith angle and station multiplicity. More triggered stations generally improve the fit, and energy affects the resolution in part through its relationship with multiplicity. [Bonifazi (2009), §3](https://arxiv.org/abs/0901.3138)

The unit-sphere metric for small directional displacements is

$$d\omega^2=d\theta_z^2+\sin^2\theta_z\,d\phi^2.$$

At the fitted direction, use orthogonal tangent-plane offsets $dx=d\theta_z$ and $dy=\sin\theta_z\,d\phi$. For centered errors the mean squared displacement is the sum of the two variances. An isotropic Gaussian has the same variance $\sigma^2$ on each axis, so matching the mean squared displacement gives

$$2\sigma^2=\mathbb{E}[dx^2+dy^2]=V[\theta_z]+\sin^2\theta_z\,V[\phi].$$

$$\sigma^2=\frac12\left(V[\theta_z]+\sin^2\theta_z\,V[\phi]\right).$$

This matches the total directional variance. A covariance or unequal axis variances can still make the underlying error ellipse anisotropic.

## 2. Derive the radial distribution

For an isotropic Gaussian in tangent-plane offsets $x,y$, the density per unit area is

$$f(x,y)=\frac{1}{2\pi\sigma^2}\exp\left(-\frac{x^2+y^2}{2\sigma^2}\right).$$

Set $x=r\cos\varphi$ and $y=r\sin\varphi$, with $dx\,dy=r\,dr\,d\varphi$. Integrating the probability in a ring over $0\leq\varphi<2\pi$ gives

$$p(r)=\int_0^{2\pi} f(r\cos\varphi,r\sin\varphi)\,r\,d\varphi
=\frac{r}{\sigma^2}\exp\left(-\frac{r^2}{2\sigma^2}\right).$$

The spatial density $f$ describes weight per unit area and peaks at the center. The Rayleigh density $p$ describes probability per unit radial distance, with the factor $r$ accounting for ring area. In the small-angle plane, $r$ approximates angular separation.

## 3. Derive the 68% containment radius

Integrating the Rayleigh density gives the fraction within radius $R$.

$$\eta(R)=\int_0^R p(r)\,dr=1-\exp\left(-\frac{R^2}{2\sigma^2}\right).$$

Define $\psi$ by $\eta(\psi)=0.68$. Then $e^{-\psi^2/(2\sigma^2)}=0.32$, giving

$$\psi=\sqrt{-2\ln(0.32)}\,\sigma\simeq1.5096\,\sigma.$$

Sections 1–3 give the common PSF foundation for Method A and [Method B](../method_b/README.md).

## 4. Optimize the counting radius

If $s_0$ is the expected total number of source events, the expected in-window signal is

$$s(\chi)=s_0\left(1-e^{-\chi^2/(2\sigma^2)}\right).$$

With angles in radians, a spherical cap has solid angle

$$\Omega(\chi)=\int_0^{2\pi}\int_0^\chi \sin\theta\,d\theta\,d\varphi
=2\pi(1-\cos\chi)\simeq\pi\chi^2.$$

For a locally uniform background with density $\rho_b$ in events per steradian, $b(\chi)=\rho_b\Omega(\chi)\simeq\rho_b\pi\chi^2$. In the background-dominated Poisson regime,

$$\mathrm{SNR}(\chi)\simeq\frac{s(\chi)}{\sqrt{b(\chi)}}.$$

Let $x=\chi/\sigma$ here. Constants independent of $x$ drop out of the maximization, leaving

$$g(x)=\frac{1-e^{-x^2/2}}{x},\qquad
g'(x)=\frac{x^2 e^{-x^2/2}-(1-e^{-x^2/2})}{x^2}
=\frac{(1+x^2)e^{-x^2/2}-1}{x^2}.$$

At a positive stationary point, $e^{x^2/2}=1+x^2$. The nonzero positive root is $x_{\mathrm{opt}}\simeq1.5852$, obtained by numerical bisection on $[1,2]$. The derivative changes from positive to negative there, and $g(x)$ tends to zero at both ends of the positive domain. Thus $\chi_{\mathrm{opt}}\simeq1.5852\,\sigma\simeq1.05\,\psi$. Auger §3.2 reports the rounded radius as $1.59\,\sigma$ and $1.05\,\psi$. [Pierre Auger Collaboration (2012), §3.2](https://arxiv.org/abs/1211.4901)

## 5. Signal containment and upper limits

Evaluate $1-e^{-x^2/2}$ with the actual radius:

| Radius or convention | Containment |
| --- | ---: |
| Numerical optimum, $x\simeq1.5852$ | 71.53% |
| Rounded radius, $x=1.59$ | 71.75% |
| Published Auger search efficiency | 71.8% |

The first two rows are direct Rayleigh evaluations. The last is the efficiency quoted by Auger. For an upper limit $s_{\mathrm{UL}}$ on the expected signal **inside** the window, the corresponding total source-event limit is $s_{\mathrm{UL}}/\eta$. Dividing this by the directional exposure $\omega(\delta)$ gives the flux limit for that target, using the exposure appropriate to the event selection. [Pierre Auger Collaboration (2012), §§3.5–3.6](https://arxiv.org/abs/1211.4901)

## 6. SNR optimization figure

![Top-hat signal containment, normalized background noise, and normalized SNR versus radius](../figures/method_a_snr_optimization.png)

The containment curve is the actual fraction $\eta$. Background noise is proportional to $x$ and displayed as $x/5$, its value normalized to the maximum in the plotted interval. The SNR is displayed as $g(x)/g(x_{\mathrm{opt}})$, using its own maximum. The dashed line marks $x_{\mathrm{opt}}\simeq1.5852$. Run `python examples/generate_method_a_snr_optimization.py` from the repository root to reproduce the figure with the dev dependencies installed.

## 7. Assumptions and limitations

1. The PSF is an isotropic Gaussian in the tangent plane, giving a Rayleigh radial distribution.
2. The background density is locally uniform over the window.
3. The search radius is small enough for $\Omega(\chi)\simeq\pi\chi^2$.
4. The counting regime is Poisson and background dominated, so $\sqrt{b}$ approximates the relevant noise scale.

The optimum depends on these assumptions. Galactic magnetic field backtracking can stretch the directional uncertainty anisotropically and produce nonuniform background densities. In such cases, use the backtracked signal and background distributions to evaluate candidate windows. The radius can vary by energy or target declination when the effective PSF, exposure, or background changes.

## 8. Count events at HEALPix targets

Let $\theta_{ij}$ be the angular separation of event $i$ from HEALPix target center $j$, and let $\chi_j$ be that target's radius.

$$
w_{ij}=
\begin{cases}
1,&\theta_{ij}\leq\chi_j,\\
0,&\theta_{ij}>\chi_j.
\end{cases}
$$

Each target has an integer count $n_j=\sum_i w_{ij}$. Neighboring windows can overlap, so an event can contribute to multiple targets and their counts can be correlated. Summing the counts over all targets therefore does not give a conserved physical event total. Auger used a HEALPix grid of target centers and finer pixels to approximate the circular windows. [Pierre Auger Collaboration (2012), §3.7](https://arxiv.org/abs/1211.4901)

| Quantity | Meaning or result |
| --- | --- |
| $\sigma$ | Effective Gaussian width per tangent-plane axis |
| $\psi$ | 68% containment radius, $1.5096\,\sigma$ |
| $\chi$ | Circular window radius |
| $x$ | Dimensionless window radius, $\chi/\sigma$ |
| $\chi_{\mathrm{opt}}$ | Small-angle SNR optimum, $1.5852\,\sigma\approx 1.05\,\psi$ |
| $\Omega(\chi)$ | Window solid angle, $2\pi(1-\cos\chi)\simeq\pi\chi^2$ |
| $s(\chi),\,b(\chi)$ | Expected in-window counts, $s_0\eta(\chi)$ and $\rho_b\Omega(\chi)$ |
| $\eta(\chi_{\mathrm{opt}})$ | Containment at the numerical optimum, 71.53% |
| $w_{ij},\,n_j$ | Binary event membership and the resulting target count |

## 9. Energy-Dependent Target Radii and Detector Angular Resolution

Auger §3.2 reports **median** target radii across the search region, with modest declination dependence as well as energy dependence. The representative detector widths below are inferred using the paper's rounded conversion $\sigma_{\mathrm{rep}}=\chi_{\mathrm{median}}/1.59$. [Auger (2012), §3.2](https://arxiv.org/abs/1211.4901)

| Energy selection (EeV) | Published median $\chi$ | Inferred $\sigma_{\mathrm{rep}}$ |
| --- | ---: | ---: |
| $1\le E<2$ | 1.36° | 0.855° |
| $2\le E<3$ | 1.02° | 0.642° |
| $E\ge3$ | 0.69° | 0.434° |
| $E\ge1$ | 1.23° | 0.774° |

Here $\sigma$ is the Gaussian standard deviation per tangent-plane axis, $\psi=1.5096\sigma$ is the 68% containment radius, and $\chi$ is the optimized top-hat radius. The inferred $\sigma_{\mathrm{rep}}$ summarizes an energy selection and does not measure an individual event's uncertainty.

A first approximation uses $\chi(\Delta E,\delta)\approx\chi_{\mathrm{median}}(\Delta E)$ at all declinations. The original analysis used $\chi=\chi(\Delta E,\delta)$, so this approximation does not reproduce its target-by-target windows. The same $\sigma_{\mathrm{rep}}$ can serve as a common detector-width input for comparing Method A and Method B.

## 10. Approximate Reconstruction of Declination-Dependent Target Radii

Figure 1 shows the simulated expected background count per target, $b$, averaged over target centers in 3° declination bands. Figure 2 shows the directional exposure $\mathcal E$ averaged in the same bands. Section 3.6 defines $\mathcal E=b/(\Omega I)$, where $\mathcal E$ is in $\mathrm{km^2\,yr}$, $\Omega$ is the target solid angle in steradians, and $I$ is the cosmic-ray intensity integrated over the selection in $\mathrm{km^{-2}\,sr^{-1}\,yr^{-1}}$. [Auger (2012), §§3.3, 3.6 and Figures 1–2](https://arxiv.org/abs/1211.4901)

Solving for $\Omega=b/(\mathcal E I)$ and using $\Omega=2\pi(1-\cos\chi)$ gives

$$\chi(\Delta E,\delta)=\arccos\left[1-\frac{b(\Delta E,\delta)}{2\pi\mathcal E(\Delta E,\delta)I(\Delta E)}\right]
\simeq\sqrt{\frac{b(\Delta E,\delta)}{\pi\mathcal E(\Delta E,\delta)I(\Delta E)}}.$$

These cap equations use radians. The tables report radii in degrees.

### Digitized Figure 1 and Figure 2 values

The original arXiv PDF embeds raster plots. The [digitized background and exposure table](auger_2012_digitized.csv) preserves their recovered values for all four selections in the 35 three-degree bands from −90° to +15°. Each plateau was sampled near its band midpoint, by color, using the native raster. From the top-left plot origins, the vertical calibrations are $\log_{10} b=3-4(y-99)/741$ and $\mathcal E=6000(847-y)/747$, where $y$ increases downwards in native pixels. A conservative line-reading uncertainty of ±2 pixels corresponds to approximately ±2.5% in $b$ and ±16 $\mathrm{km^2\,yr}$ in exposure. This excludes uncertainties in the published analysis. Empty fields indicate unresolvable red plateaus in Figure 2 where the ≥3 EeV and 2–3 EeV traces overlap or nearly overlap. No values were interpolated.

### Normalize to the published medians

The absolute route requires $I(\Delta E)=\int_{\Delta E}J(E)\,dE$. The spectrum proceedings cited by Auger describe the combined spectrum, but an absolute normalization matching the neutron analysis across all four selections was not verified. The table therefore uses the relative shape $q=\sqrt{b/\mathcal E}$ and $\chi_{\mathrm{est}}=C_{\Delta E}q$. [Salamida (2011), ICRC proceedings](https://galprop.stanford.edu/elibrary/icrc/2011/papers/HE1.3/icrc0893.pdf)

Assuming the published medians are over HEALPix target centers, each available band is weighted by $\sin\delta_{\mathrm{upper}}-\sin\delta_{\mathrm{lower}}$, proportional to its sky area. The scale is the published median divided by the weighted median of the available $q$ values. Missing bands are excluded for that selection only. The resulting scales in table order are 8.0368, 20.1511, 22.6116, and 7.1004 in degrees per unit of $q$. The reconstructed weighted medians are 1.36°, 1.02°, 0.69°, and 1.23° by construction. Their agreement is a normalization check. This scaling is a repository reconstruction.

### Repository-derived effective radii

Estimated $\chi$ values in degrees. A dash indicates unavailable input. The [complete reconstruction table](auger_2012_reconstructed.csv) includes $\sigma_{\mathrm{est}}=\chi_{\mathrm{est}}/1.59$ and $\psi_{\mathrm{est}}=1.5096\sigma_{\mathrm{est}}$.

| Declination band | 1–2 EeV | 2–3 EeV | ≥3 EeV | ≥1 EeV |
| --- | ---: | ---: | ---: | ---: |
| [-90°, -87°) | 0.957 | 0.653 | 0.409 | 0.848 |
| [-87°, -84°) | 0.991 | 0.683 | 0.427 | 0.880 |
| [-84°, -81°) | 1.043 | 0.717 | 0.457 | 0.925 |
| [-81°, -78°) | 1.085 | 0.760 | 0.487 | 0.968 |
| [-78°, -75°) | 1.129 | 0.796 | 0.515 | 1.002 |
| [-75°, -72°) | 1.165 | 0.834 | — | 1.044 |
| [-72°, -69°) | 1.209 | 0.871 | 0.569 | 1.083 |
| [-69°, -66°) | 1.248 | 0.903 | 0.591 | 1.117 |
| [-66°, -63°) | 1.278 | 0.939 | 0.615 | 1.152 |
| [-63°, -60°) | 1.309 | 0.970 | 0.635 | 1.180 |
| [-60°, -57°) | 1.345 | 0.997 | 0.661 | 1.209 |
| [-57°, -54°) | 1.371 | 1.020 | 0.679 | 1.230 |
| [-54°, -51°) | 1.393 | 1.038 | 0.696 | 1.253 |
| [-51°, -48°) | 1.414 | 1.059 | 0.708 | 1.279 |
| [-48°, -45°) | 1.429 | 1.079 | 0.725 | 1.293 |
| [-45°, -42°) | 1.442 | 1.089 | 0.734 | 1.304 |
| [-42°, -39°) | 1.447 | 1.106 | 0.746 | 1.320 |
| [-39°, -36°) | 1.457 | 1.106 | 0.746 | 1.321 |
| [-36°, -33°) | 1.459 | 1.118 | 0.747 | 1.327 |
| [-33°, -30°) | 1.461 | 1.111 | 0.749 | 1.317 |
| [-30°, -27°) | 1.453 | 1.108 | 0.740 | 1.314 |
| [-27°, -24°) | 1.445 | 1.094 | 0.725 | 1.291 |
| [-24°, -21°) | 1.420 | 1.069 | 0.700 | 1.280 |
| [-21°, -18°) | 1.397 | 1.049 | 0.695 | 1.273 |
| [-18°, -15°) | 1.386 | 1.043 | 0.690 | 1.254 |
| [-15°, -12°) | 1.360 | 1.024 | 0.678 | 1.236 |
| [-12°, -9°) | 1.341 | 1.000 | 0.658 | 1.201 |
| [-9°, -6°) | 1.298 | 0.965 | 0.644 | 1.168 |
| [-6°, -3°) | 1.270 | 0.930 | 0.612 | 1.150 |
| [-3°, 0°) | 1.245 | 0.912 | 0.581 | 1.116 |
| [0°, 3°) | 1.195 | 0.867 | — | 1.073 |
| [3°, 6°) | 1.150 | 0.821 | 0.546 | 1.031 |
| [6°, 9°) | 1.109 | 0.794 | — | 1.001 |
| [9°, 12°) | 1.067 | 0.755 | — | 0.953 |
| [12°, 15°) | 1.034 | 0.715 | 0.464 | 0.919 |

### Limitations

- The figures show band averages. The ratio of these averages need not recover the average or median target radius within a band.
- Auger approximated its windows with fine HEALPix pixels. These estimates describe effective circular radii and also inherit raster digitization uncertainty. [Auger (2012), §3.7](https://arxiv.org/abs/1211.4901)
- The estimates are for energy selections. They do not specify a continuous event-level energy dependence. The cumulative $E\ge1$ EeV selection overlaps the other three selections.

## 11. Future detector calibration

The underlying detector width $\sigma_{\mathrm{det}}(E,\theta_z)$ describes directional uncertainty as a function of event energy and local zenith angle. The effective width $\sigma_{\mathrm{eff}}(\Delta E,\delta)$ describes a selected population at a celestial target after accounting for the zenith-angle distribution, energy distribution, and detector response. These dependences need not be separable. A mixture of PSFs generally has a different containment curve from a single Gaussian formed by averaging their widths. More accurate calibration requires Auger angular-resolution calibration tables or event-by-event directional reconstruction uncertainties, followed by combining the resulting directional responses for each selected population. [Bonifazi (2009)](https://arxiv.org/abs/0901.3138) · [Auger surface-detector reconstruction (2020)](https://arxiv.org/abs/2007.09035)

[Back to the framework overview](../../README.md)
