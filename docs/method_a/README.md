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

[Back to the framework overview](../../README.md)
