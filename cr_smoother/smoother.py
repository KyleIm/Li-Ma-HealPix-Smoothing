from __future__ import annotations
import numpy as np
import healpy as hp


def psi_to_sigma(
    psi_rad: float | np.ndarray, containment: float = 0.68, *, degrees: bool = False
) -> float | np.ndarray:
    """Convert angular containment radius (e.g. 68% PSF psi_68) to 2D Gaussian sigma.

    Input and output use radians by default or degrees with degrees=True.
    The containment-to-sigma ratio is independent of the unit.

    For containment=0.68, the conversion factor is sqrt(-2 * ln(0.32)) = 1.50959 (~1.51).
    """
    if not (0.0 < containment < 1.0):
        raise ValueError("containment must be strictly between 0 and 1.")
    factor = np.sqrt(-2.0 * np.log1p(-containment))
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
    *,
    degrees: bool = False,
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

    degrees : bool
        Interpret longitude, latitude, and sigma in degrees when True.

    Returns
    -------
    skymap : np.ndarray of shape (npix,)
        Fractional event count map in RING ordering. Total sum equals sum(weights).
    var_map : np.ndarray of shape (npix,)
        Sum of squared fractional contributions per pixel, required for exact Weighted Li-Ma.
    """
    if super_factor < 1 or (super_factor & (super_factor - 1)) != 0:
        raise ValueError("super_factor must be a positive power of 2 (e.g., 1, 2, 4, 8).")

    lon = np.asarray(lon_rad, dtype=np.float64)
    lat = np.asarray(lat_rad, dtype=np.float64)
    if degrees:
        lon, lat = np.deg2rad(lon), np.deg2rad(lat)
        sigma_rad = np.deg2rad(sigma_rad)
    n_events = lon.size
    if lon.ndim != 1 or lat.shape != lon.shape:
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
    if ev_weights.shape != lon.shape:
        raise ValueError("weights must have the same length as lon_rad.")

    npix = hp.nside2npix(nside)
    skymap = np.zeros(npix, dtype=np.float64)
    var_map = np.zeros(npix, dtype=np.float64)

    theta = np.clip(0.5 * np.pi - lat, 0.0, np.pi)
    vecs = hp.ang2vec(theta, np.mod(lon, 2.0 * np.pi))
    pix_resol = hp.nside2resol(nside)
    can_supersample = super_factor > 1 and hp.isnsideok(nside, nest=True)
    subpix_per_parent = super_factor * super_factor

    for i in range(n_events):
        s_i = float(sigmas[i])
        w_i = float(ev_weights[i])
        v_i = vecs[i]
        radius = min(np.pi, max(truncate_sigma * s_i, 2.0 * pix_resol))

        if can_supersample and pix_resol > (s_i / min_sigma_over_pix):
            nside_hi = nside * super_factor
            pix_hi = hp.query_disc(nside_hi, v_i, radius, inclusive=True, nest=True)
            pix_vecs = np.column_stack(hp.pix2vec(nside_hi, pix_hi, nest=True))
            cos_d = np.clip(pix_vecs @ v_i, -1.0, 1.0)
            raw = np.exp(((cos_d - cos_d.max()) / s_i) / s_i)
            w_hi = raw / raw.sum()

            parent_nest = pix_hi // subpix_per_parent
            uniq_nest, inv = np.unique(parent_nest, return_inverse=True)
            p_ij = np.bincount(inv, weights=w_hi)
            pix_ring = hp.nest2ring(nside, uniq_nest)
        else:
            pix_ring = hp.query_disc(nside, v_i, radius, inclusive=True, nest=False)
            pix_vecs = np.column_stack(hp.pix2vec(nside, pix_ring, nest=False))
            cos_d = np.clip(pix_vecs @ v_i, -1.0, 1.0)
            raw = np.exp(((cos_d - cos_d.max()) / s_i) / s_i)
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
    if not np.isfinite(alpha) or alpha <= 0.0:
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
    z_map[valid] = _signed_lima(n_on, n_off, alpha)
    return z_map


def classic_lima_significance(
    sig_map: np.ndarray,
    bkg_map_raw: np.ndarray,
    alpha: float,
    min_expected_bkg: float = 1e-6,
) -> np.ndarray:
    """Evaluate signed Li & Ma Eq. 17 on unscaled on/off counts.

    Pixels below the expected-background threshold return zero.
    Fractional counts are accepted for comparison.
    """
    if not np.isfinite(alpha) or alpha <= 0.0:
        raise ValueError("Exposure ratio alpha must be finite and positive.")
    on = np.asarray(sig_map, dtype=np.float64)
    off = np.asarray(bkg_map_raw, dtype=np.float64)
    valid = alpha * off >= min_expected_bkg
    z_map = np.zeros_like(on)
    z_map[valid] = _signed_lima(on[valid], off[valid], alpha)
    return z_map


def _signed_lima(n_on: np.ndarray, n_off: np.ndarray, alpha: float) -> np.ndarray:
    n_tot = n_on + n_off
    t1 = np.zeros_like(n_on)
    m_on = n_on > 0.0
    t1[m_on] = n_on[m_on] * np.log(((1.0 + alpha) / alpha) * (n_on[m_on] / n_tot[m_on]))

    t2 = np.zeros_like(n_off)
    m_off = n_off > 0.0
    t2[m_off] = n_off[m_off] * np.log((1.0 + alpha) * (n_off[m_off] / n_tot[m_off]))

    ts = 2.0 * np.maximum(t1 + t2, 0.0)
    sign = np.sign(n_on - alpha * n_off)
    return sign * np.sqrt(ts)
