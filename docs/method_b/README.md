# Method B — Continuous PSF Smoothing

Distribute each event over nearby HEALPix pixels using a kernel centered on its reconstructed direction. Its angular uncertainty sets the kernel width. An event contributes the largest weight near its center, and the weight falls off with angular separation.

## Density on equal-area pixels

The radial separation density includes a ring-area factor. On the sphere, an azimuthally symmetric density $f(\theta)$ per steradian gives radial probability $2\pi\sin\theta\,f(\theta)\,d\theta$. At small angles, $\sin\theta\approx\theta$, yielding the familiar Rayleigh factor. Each HEALPix pixel already represents the same solid angle at a given resolution, so its weight comes from integrating the per-steradian density over the pixel. Applying the radial density as a pixel weight would count the ring-area factor twice and produce a hole at the event center.

The von Mises–Fisher (vMF) kernel gives a rotationally symmetric density on the sphere:

$$f(\theta;\kappa)=\frac{\kappa}{4\pi\sinh\kappa}\exp(\kappa\cos\theta).$$

The implementation sets $\kappa=1/\sigma^2$ with $\sigma$ in radians. For narrow kernels the peak-normalized shape approaches $\exp[-\theta^2/(2\sigma^2)]$, the conceptual curve shown in the comparison figure. For mapping, the implementation normalizes each event's weights over its pixel footprint to conserve its total contribution. It records both the sum of contributions and the sum of squared contributions in each pixel.

[Back to the framework overview](../../README.md)
