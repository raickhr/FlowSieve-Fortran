"""Regional 2-D comparisons: saved production potentials, open edges, no wrap."""
import numpy as np

from helmholtz_diagnostics import RADIUS, solver_faces

REGIONAL = {
    "roms": ("ROMS_test", "ROMS_test", "lon_rho", "lat_rho", "ubar_eastward", "vbar_northward"),
    "roms_sigma": ("ROMS_test", "ROMS_test", "lon_rho", "lat_rho", "u_eastward", "v_northward"),
    "mom6": ("MOM6_test", "MOM6_ocean_out_test", "xh", "yh", "SSU", "SSV"),
}


def wet_stencil(wet, periodic):
    """Wet center and all four neighbors used by A differences or C face fluxes."""
    valid = wet & np.roll(wet, 1, axis=1) & np.roll(wet, -1, axis=1)
    valid[1:] &= wet[:-1]
    valid[:-1] &= wet[1:]
    valid[[0, -1]] = False
    if not periodic:
        valid[:, [0, -1]] = False
    return valid


def open_interior(x, y, lon, lat, cutoff_km):
    """Full filter support inside the open domain, plus two derivative cells."""
    # A divergence of a recovered velocity reaches two centers away. Apply
    # the same clearance to C. Use great-circle distance to the meridians,
    # not a fixed number of longitude columns at every latitude.
    lat = np.deg2rad(lat)
    lon = np.deg2rad(lon)
    radius = 1000 * cutoff_km / RADIUS
    south, north = np.deg2rad(y[[2, -3]])
    west, east = np.deg2rad(x[[2, -3]])
    delta = np.minimum(lon - west, east - lon)
    return ((np.minimum(lat - south, north - lat) > radius)[:, None] &
            (np.cos(lat[:, None]) * np.sin(np.minimum(delta, np.pi/2)) > np.sin(radius)))


def interior_mask(x, y, wet, cutoff_km):
    valid = wet_stencil(wet, periodic=False)[1:-1, 1:-1]
    valid &= open_interior(x, y, x[1:-1], y[1:-1], cutoff_km)
    if not valid.any():
        raise ValueError(f"No interior wet stencils for {cutoff_km:g} km filter support")
    return valid


def check_recovery(fields, grid, x, y):
    """Sample complete stencils across the computational grid, including land."""
    j, i = np.ix_(np.arange(1, len(y)-1, max(1, len(y)//64)),
                  np.arange(1, len(x)-1, max(1, len(x)//64)))
    lat = np.deg2rad(y)
    dlon = np.deg2rad(np.ptp(x)/(len(x)-1))
    dx = RADIUS*dlon*np.cos(lat[j])
    phi = fields["phi_u_v"][0]
    psi = fields["psi_u_v"][0]
    parts = [fields[prefix+name][0] for prefix in ("curlFree_", "divFree_") for name in "uv"]
    if grid == "C":
        psi = solver_faces(psi, phi.shape, "psi", check_edges=True)
        parts = [solver_faces(a, phi.shape, name, check_edges=True) for a, name in zip(parts, "uvuv")]
    for field in (phi, psi, *parts):
        if np.ma.is_masked(field) or not np.isfinite(field.data).all():
            raise ValueError("Incomplete filtered field inside the computational grid")
    if grid == "C":
        expected = ((phi[j, i]-phi[j, i+1])/dx,
                    (phi[j, i]-phi[j+1, i])/(RADIUS*(lat[j+1]-lat[j])),
                    (psi[j, i]-psi[j-1, i])/(RADIUS*(lat[j+1]-lat[j-1])/2),
                    (psi[j, i-1]-psi[j, i])/(RADIUS*dlon*np.cos((lat[j+1]+lat[j])/2)))
    else:
        dy = RADIUS*np.ptp(lat)/(len(y)-1)
        expected = ((phi[j, i-1]-phi[j, i+1])/(2*dx),
                    (phi[j-1, i]-phi[j+1, i])/(2*dy),
                    (psi[j+1, i]-psi[j-1, i])/(2*dy),
                    (psi[j, i-1]-psi[j, i+1])/(2*dx))
    for a, b in zip(parts, expected):
        np.testing.assert_allclose(a[j, i], b, atol=2e-11, rtol=1e-10)
