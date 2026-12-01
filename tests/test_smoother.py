import numpy as np
import healpy as hp
import pytest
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
    from cr_smoother import classic_lima_significance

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

    z_classic = classic_lima_significance(sig_map, bkg_map, alpha=1.0 / n_shuffles)
    assert np.std(z_classic) < 0.5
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
    np.testing.assert_allclose(classic_lima_significance(n_on, n_off, alpha), z_int)


def test_degrees_match_radians_for_containment_and_smoothing():
    lon = np.array([34.0, 82.0, -15.0, 125.0])
    lat = np.array([-12.0, 25.0, 4.0, 9.0])
    psi = np.array([2.16, 3.0, 4.0, 5.0])
    sigma_deg = psi_to_sigma(psi=psi, degrees=True)
    sigma = psi_to_sigma(np.deg2rad(psi))
    np.testing.assert_allclose(np.deg2rad(sigma_deg), sigma)
    rad_maps = smooth_healpix_vmf(np.deg2rad(lon), np.deg2rad(lat), sigma, nside=16)
    deg_maps = smooth_healpix_vmf(lon=lon, lat=lat, sigma=sigma_deg, nside=16, degrees=True)
    np.testing.assert_allclose(deg_maps, rad_maps, rtol=1e-12, atol=1e-15)


def test_backtracking_and_pipeline_degrees_match_radians():
    cr = pytest.importorskip("crpropa")
    from cr_smoother import backtrack_and_smooth, backtrack_galactic

    lon = np.array([25.0, 68.0])
    lat = np.array([-5.0, 12.0])
    field = cr.UniformMagneticField(cr.Vector3d(0.0))
    rad = backtrack_galactic(np.deg2rad(lon), np.deg2rad(lat), 10.0, field=field)
    deg = backtrack_galactic(lon=lon, lat=lat, energy_eev=10.0, field=field, degrees=True)
    np.testing.assert_allclose(np.deg2rad(deg), rad, atol=1e-12)
    pipeline_rad = backtrack_and_smooth(
        np.deg2rad(lon), np.deg2rad(lat), 10.0, np.deg2rad(3.0), nside=16, field=field
    )
    pipeline_deg = backtrack_and_smooth(
        lon=lon, lat=lat, energy_eev=10.0, sigma=3.0, nside=16, field=field, degrees=True
    )
    np.testing.assert_allclose(pipeline_deg[:2], pipeline_rad[:2], atol=1e-14)
    np.testing.assert_allclose(np.deg2rad(pipeline_deg[2:]), pipeline_rad[2:], atol=1e-12)
