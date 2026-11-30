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
    *,
    degrees: bool = False,
) -> tuple[np.ndarray, np.ndarray]:
    """Backtrack cosmic rays through the Galactic magnetic field (JF12 default) via CRPropa3.

    Input and output angles use radians by default or degrees with degrees=True.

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
    if degrees:
        lon, lat = np.deg2rad(lon), np.deg2rad(lat)
    if lon.ndim != 1 or lat.shape != lon.shape:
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

    if degrees:
        return np.rad2deg(bt_lon), np.rad2deg(bt_lat)
    return bt_lon, bt_lat


def backtrack_and_smooth(
    lon_rad: np.ndarray,
    lat_rad: np.ndarray,
    energy_eev: float | np.ndarray,
    sigma_rad: float | np.ndarray,
    nside: int = 128,
    weights: np.ndarray | None = None,
    *,
    degrees: bool = False,
    **backtrack_kwargs,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Backtrack and smooth with all input and output angles in the selected unit."""
    bt_lon, bt_lat = backtrack_galactic(
        lon_rad, lat_rad, energy_eev, degrees=degrees, **backtrack_kwargs
    )
    skymap, var_map = smooth_healpix_vmf(
        bt_lon, bt_lat, sigma_rad=sigma_rad, nside=nside, weights=weights, degrees=degrees
    )
    return skymap, var_map, bt_lon, bt_lat
