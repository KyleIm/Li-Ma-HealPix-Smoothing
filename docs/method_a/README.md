# Method A — Top-Hat Counting

Place a circular window of angular radius $\chi$ around each test direction. An event at angular distance $\theta \leq \chi$ contributes one count. An event outside the window contributes zero. Apply the same window to observed and background events. Neighboring test windows can overlap and share events.

## Choosing the window radius

For a small-angle, circular Gaussian PSF, $\sigma$ is the standard deviation along either tangent-plane axis. The radial containment within $\chi$ is

$$\eta(\chi) = 1 - \exp\left(-\frac{\chi^2}{2\sigma^2}\right).$$

The 68% containment radius $\psi$ satisfies $\eta(\psi)=0.68$, so $\psi=\sigma\sqrt{-2\ln(0.32)}\approx 1.510\,\sigma$.

For a weak source and locally uniform, background-dominated counts, the background scales with the small-angle window area, $b\propto\chi^2$. The expected signal-to-noise ratio therefore scales as $\eta(\chi)/\chi$. Writing $x=\chi/\sigma$, the positive optimum obeys $e^{x^2/2}=1+x^2$. This gives $\chi\approx 1.585\,\sigma\approx 1.05\,\psi$, retaining about 72% of the source events under these assumptions.

[Back to the framework overview](../../README.md)
