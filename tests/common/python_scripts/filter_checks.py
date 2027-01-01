"""Shared Fortran filter fixtures, independent checks and commutation diagnostics."""
import subprocess
import tempfile

import numpy as np
from netCDF4 import Dataset
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from helmholtz_diagnostics import (RADIUS, centered_derivatives, face_derivatives,
                                    solver_faces, weighted_stats)
from diagnostic_plots import _percentile_limit
from filter_runtime import OUT, ROOT, Transition, launch, plot_dir, write_data


def run(case, x, y, scalars, lengths, kernel="tanh", grid="A", potentials=None, domain="global",
        transition=Transition(), wet=None):
    work = OUT / case
    work.mkdir(parents=True, exist_ok=True)
    fields = dict(scalars)
    if potentials is not None:
        velocity = np.zeros_like(potentials[0])
        if wet is not None:
            velocity[~wet] = np.nan
        fields.update(u=velocity, v=velocity)
        suffix = "_c" if grid == "C" else ""
        write_data(work / f"input_phi_psi{suffix}_time001.nc", x, y,
                   dict(phi_u_v=potentials[0], psi_u_v=potentials[1]))
    write_data(work / "input.nc", x, y, fields)
    names = ", ".join(repr(k) for k in scalars)
    namelist = f"""&paths InputPath='.', OutputPath='.' /
&grid grid_type='A', domain_type='{domain}', coordinate_units='degrees' /
&fieldCounts num_of_files_to_read=1, num_of_scalar2D_fields_to_read={len(scalars)},
 num_of_scalar3D_fields_to_read=0, num_of_vector2D_fields_to_read={int(potentials is not None)},
 num_of_vector3D_fields_to_read=0 /
&coordinates timevar_name='time', vertdim_name='level', vertical_axis_type='none' /
&operations do_land_fill=.true., do_helmholtz=.false., do_filtering=.true., verbose=.true. /
&solver output_grid='{grid}', ncoarse_levels=0, max_iterations=1000, abs_tol=1d-15, rel_tol=1d-12, div_tol=1d8 /
&runtime nfilter={len(lengths)}, num_iti_laplace_smooth=0, filter_kernel='{kernel}', {transition.namelist} /
&fileList list_filenames='input.nc' /
&scalar2DList list_scalar2D_fieldsNames={names} /
&vector2DList list_vector2DX_fieldsNames='u', list_vector2DY_fieldsNames='v' /
&filterLenList list_filterLength={','.join(map(str, lengths))} /
&fillList scalar2D_fill_method={max(1,len(scalars))}*'zero', vector2DX_fill_method='zero', vector2DY_fill_method='zero' /
"""
    fields = execute(work, namelist, lengths, kernel)
    if kernel == "tanh":
        with Dataset(work / "input_filt_time001.nc") as ds:
            assert ds.filter_transition == transition.mode
            np.testing.assert_allclose(ds.transition_km, transition.widths(x, y, domain), rtol=1e-11)
            if grid == "C" and transition.mode == "latitude":
                np.testing.assert_allclose(ds.corner_transition_km, transition.widths(x, y, domain, True), rtol=1e-11)
    return fields


def execute(work, namelist, lengths, kernel):
    (work / "flowsieve.in").write_text(namelist)
    output = work / "input_filt_time001.nc"
    output.unlink(missing_ok=True)
    launch(work, namelist, "flowsieve.in", log_name="run.out", ranks=1)
    with Dataset(output) as ds:
        np.testing.assert_allclose(ds["Lengthscale"][:], lengths)
        assert ds.filter_kernel == kernel
        return {name: v[0] for name, v in ds.variables.items() if v.ndim == 4}


def check_samples(field, filtered, x, y, area, length, transition, widths, points, *, atol=0., rtol=0.):
    """Send a lon-fastest float64 fixture to the independent Fortran checker."""
    checker = ROOT / "build/tests/reference/filter_reference"
    points = np.asarray(points, dtype=int)
    request = f"{len(x)} {len(y)} {len(points)} {length} {transition.mode == 'legacy'}\n"
    request += "".join(f"{i+1} {j+1}\n" for i, j in points)
    with tempfile.NamedTemporaryFile() as data:
        for values in (x, y, area, np.broadcast_to(widths, y.shape), field):
            np.asarray(values, dtype="=f8").tofile(data)
        data.flush()
        result = subprocess.run([checker, data.name], input=request, text=True, check=True, stdout=subprocess.PIPE)
    expected = np.fromstring(result.stdout, sep=" ")
    i, j = points.T
    np.testing.assert_allclose(filtered[j, i], expected, atol=atol, rtol=rtol)


def recover(phi, psi, lat, dx, grid):
    """Independent centered differences or face integrals, on unique longitudes."""
    c = np.cos(lat[:, None])
    dy = lat[1]-lat[0]
    if grid == "A":
        def zonal(f):
            return (np.roll(f, -1, 1)-np.roll(f, 1, 1))/(2*RADIUS*dx*c)

        def meridional(f):
            return (np.roll(f, -1, 0)-np.roll(f, 1, 0))/(2*RADIUS*dy)

        return -zonal(phi), -meridional(phi), meridional(psi), -zonal(psi)
    face_width = RADIUS*dx*np.cos((lat[:-1]+lat[1:])[:, None]/2)
    cu = (phi-np.roll(phi, -1, 1))/(RADIUS*dx*c)
    cv = -np.diff(phi, axis=0)/(RADIUS*dy)
    du = np.pad(np.diff(psi, axis=0)/(RADIUS*dy), ((1, 1), (0, 0)))
    dv = (np.roll(psi, 1, 1)-psi)/face_width
    return cu, cv, du, dv


def manufactured_velocity(grid, nx):
    x = np.arange(nx)*360/nx
    y = np.linspace(-90, 90, nx//2+1)
    lat = np.deg2rad(y)
    dx = 2*np.pi/nx
    # Both components are nonzero. High powers of cos(latitude) give a
    # smooth field vanishing at both poles without a coordinate singularity.
    phi = RADIUS*np.cos(lat[:, None])**4*np.cos(4*np.deg2rad(x))
    qlat = lat if grid == "A" else (lat[:-1]+lat[1:])/2
    qlon = np.deg2rad(x) + (dx/2 if grid == "C" else 0)
    psi = RADIUS*np.cos(qlat[:, None])**3*np.sin(3*qlon)
    cu, cv, du, dv = recover(phi, psi, lat, dx, grid)
    return x, y, phi, psi, cu+du, cv+dv


def comparison_rows(x, y, band, length, transition):
    """Use the same safe centers on A and C, including for wide filters."""
    # The second row from either pole is the last padded A diagnostic.
    # The same clearance protects the half-step V faces on C.
    rows = y[band:-band]
    clearance = np.minimum(rows-y[1], y[-2]-rows)*np.pi*RADIUS/180000
    cutoff = transition.cutoff(length, np.max(transition.widths(x, y)))
    keep = (abs(rows) <= 75) & (clearance > cutoff)
    if not keep.any():
        raise ValueError(f"No interior comparison rows for {length} km")
    return keep


def commutator(grid, nx, transition, length=1600):
    x, y, phi, psi, u, v = manufactured_velocity(grid, nx)
    lat, dx = np.deg2rad(y), 2*np.pi/nx
    derivative = centered_derivatives if grid == "A" else face_derivatives
    band = 2 if grid == "A" else 1
    div, _, area, _ = derivative(u, v, lat, dx, periodic=True)
    # Never compare a target whose filter footprint touches an undefined
    # polar diagnostic or whose reconstructed velocity needs a ghost value.
    keep = comparison_rows(x, y, band, length, transition)
    data = run(f"commute_{grid}_{nx}_{transition.mode}_{length}km", x, y,
               {"divergence": np.pad(div, ((band, band), (0, 0)))},
               [length], grid=grid, potentials=(phi, psi), transition=transition)

    def read(name, layout=None):
        field = data[name][0]
        if grid == "C" and layout:
            field = solver_faces(field, phi.shape, layout, periodic=True, check_edges=True)
        return np.ma.filled(field, np.nan)

    values = [read(prefix+v, v) for prefix in ("curlFree_", "divFree_") for v in ("u", "v")]
    fphi, fpsi = read("phi_u_v"), read("psi_u_v", "psi")
    # A wrong (or unfiltered) streamfunction could still give zero
    # divergence. Independently check a weighted sum on each native grid.
    if nx == 360:
        qlat = lat if grid == "A" else (lat[:-1]+lat[1:])/2
        qlon = np.deg2rad(x) + (dx/2 if grid == "C" else 0)
        for field, filtered, lon, latitude in ((phi, fphi, x, y),
                                                (psi, fpsi, np.rad2deg(qlon), np.rad2deg(qlat))):
            widths = transition.widths(x, y, corners=len(latitude)!=len(y))
            check_samples(field, filtered, lon, latitude, np.cos(np.deg2rad(latitude)), length,
                          transition, widths, [(359, 135)], rtol=2e-12)
    expected = recover(fphi, fpsi, lat, dx, grid)
    for actual, reference in zip(values, expected):
        np.testing.assert_allclose(actual[band:-band], reference[band:-band], atol=2e-12, rtol=1e-11)
    cu, cv, du, dv = values
    lhs = read("divergence")[band:-band]
    rhs = derivative(cu+du, cv+dv, lat, dx, periodic=True)[0]
    assert np.isfinite(lhs[keep]).all() and np.isfinite(rhs[keep]).all()
    rms, peak = weighted_stats((lhs-rhs)[keep], area[keep])
    scale = weighted_stats(lhs[keep], area[keep])[0]
    assert scale > 1e-7  # not a trivial zero-divergence example
    relative = rms/scale
    df = derivative(du, dv, lat, dx, periodic=True)[0]
    assert weighted_stats(df[keep], area[keep])[0] < 1e-11*scale
    print(f"{transition.mode} {grid} {nx}x{len(y)}: commutator RMS={rms:.4e}/s, max={peak:.4e}/s, relative={relative:.4e}")
    return relative, (lhs[keep], rhs[keep], y[band:-band][keep])


def plot_commutator(rows, title="Manufactured", filename="commutation.png", length=1600,
                    folder="Analytical/Production"):
    for grid, (lhs, rhs, y) in rows.items():
        fig, panels = plt.subplots(1, 3, figsize=(14, 4), layout="constrained", sharex=True, sharey=True)
        for ax, field, panel_title in zip(panels, (lhs, rhs, lhs-rhs),
                                    ("Filter(div u)", "div(Filter u)", "Difference")):
            limit = _percentile_limit(field)
            im = ax.pcolormesh(np.arange(field.shape[1])*360/field.shape[1], y, field,
                               cmap="RdBu_r", vmin=-limit, vmax=limit, shading="auto")
            fig.colorbar(im, ax=ax, orientation="horizontal", shrink=0.85)
            ax.set(title=f"{grid} · {panel_title}", xticks=[0, 90, 180, 270, 360])
        fig.suptitle(f"{title} · {length} km tanh filter · s⁻¹  (symmetric 3rd–97th percentile limits)")
        fig.supxlabel("Longitude (°E)")
        fig.supylabel("Latitude (°N)")
        fig.savefig(plot_dir(folder, grid) / filename, dpi=160)
        plt.close(fig)
