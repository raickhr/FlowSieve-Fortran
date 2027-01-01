"""Compare the two divergence paths using matching production inputs and saved solves."""
import argparse

import numpy as np
from netCDF4 import Dataset

from filter_runtime import OUT, ROOT, Transition
from regional import wet_stencil
from helmholtz_diagnostics import centered_derivatives, face_derivatives, solver_faces, weighted_stats
from filter_checks import comparison_rows, execute, plot_commutator, recover, run, check_samples


CASES = {
    "analytical": ("Analytical/Production", "analytical_test", "lon_rho", "lat_rho",
                   "ocean_time", "u_eastward", "v_northward"),
    "era5": ("ERA5_test", "ERA5_test", "longitude", "latitude", "valid_time", "u10", "v10"),
    "glorys": ("GLORYS_test", "GLORYS_test", "longitude", "latitude", "time", "uo", "vo"),
}


def axes(ds, xn, yn):
    x, y = (np.asarray(ds[k][:], dtype=float) for k in (xn, yn))
    return x[0] if x.ndim == 2 else x, y[:, 0] if y.ndim == 2 else y


def ocean_mask(case):
    """GLORYS keeps the observed ocean separate from its global solver domain."""
    if case != "glorys":
        return None
    folder, stem = CASES[case][:2]
    with Dataset(ROOT / "tests" / folder / "INPUT/AtoA" / (stem + ".nc")) as centers:
        return centers["ocean_mask"][:].filled(0).astype(bool)


def vector_pass(work, source, saved, grid, length, xn, yn, time, u, v, transition):
    # Only the production reader opens these links, in read-only mode. The
    # filtered output and its namelist stay separate from the previous run.
    work.mkdir(parents=True, exist_ok=True)
    for name, path in (("input.nc", source), ("input_phi_psi_time001.nc", saved)):
        link = work / name
        if not link.is_symlink():
            link.symlink_to(path.resolve(strict=True))
        if not link.samefile(path):
            raise ValueError(f"Stale input link: {link}")
    namelist = f"""&paths InputPath='.', OutputPath='.' /
&grid grid_type='{grid}', domain_type='global', coordinate_units='degrees',
 longitude_name='{xn}', latitude_name='{yn}' /
&fieldCounts num_of_files_to_read=1, num_of_scalar2D_fields_to_read=0,
 num_of_scalar3D_fields_to_read=0, num_of_vector2D_fields_to_read=1, num_of_vector3D_fields_to_read=0 /
&coordinates timevar_name='{time}', vertdim_name='level', vertical_axis_type='none' /
&operations do_land_fill=.true., do_helmholtz=.false., do_filtering=.true., verbose=.true. /
&solver output_grid='{grid}', ncoarse_levels=0, max_iterations=1000, abs_tol=1d-15, rel_tol=1d-12, div_tol=1d8 /
&runtime nfilter=1, num_iti_laplace_smooth=0, filter_kernel='tanh', {transition.namelist} /
&fileList list_filenames='input.nc' /
&vector2DList list_vector2DX_fieldsNames='{u}', list_vector2DY_fieldsNames='{v}',
 vector2DX_xcoord_names='{"lon_u" if grid == "C" else xn}', vector2DX_ycoord_names='{yn}',
 vector2DY_xcoord_names='{xn}', vector2DY_ycoord_names='{"lat_v" if grid == "C" else yn}' /
&filterLenList list_filterLength={length} /
&fillList vector2DX_fill_method='zero', vector2DY_fill_method='zero' /
"""
    data = execute(work, namelist, [length], "tanh")
    with Dataset(work / "input_filt_time001.nc") as ds:
        x, y = axes(ds, xn, yn)
        assert ds.filter_transition == transition.mode
        if transition.mode == "latitude":
            np.testing.assert_allclose(ds.transition_km, transition.widths(x, y), rtol=1e-11)
            if grid == "C":
                np.testing.assert_allclose(ds.corner_transition_km, transition.widths(x, y, corners=True), rtol=1e-11)
    return data, x, y


def check_average(field, filtered, x, y, edges, length, transition, widths):
    """Check a midlatitude sample across the seam by an independent direct sum."""
    j, i = np.argmin(abs(y-45)), len(x)-1
    area = np.diff(np.sin(np.deg2rad(edges)))
    check_samples(field, filtered, x, y, area, length, transition, widths, [(i, j)],
                  atol=2e-11*np.max(abs(field)))


def save_result(path, x, y, lhs, rhs, weights, source, saved, length, rms, relative, peak, transition):
    with Dataset(path, "w") as ds:
        ds.velocity_source = str(source.relative_to(ROOT))
        ds.potential_source = str(saved.relative_to(ROOT))
        ds.filter_kernel = "tanh"
        ds.input_land_fill = "zero"
        ds.filtered_domain = "full"
        ds.filter_transition = transition.mode
        ds.transition_factor = transition.factor
        if transition.mode == "fixed":
            ds.transition_km = transition.km
        ds.diameter_km = length
        ds.rms_per_second, ds.relative_rms, ds.max_abs_per_second = rms, relative, peak
        for name, values, units in (("latitude", y, "degrees_north"), ("longitude", x, "degrees_east")):
            ds.createDimension(name, len(values))
            var = ds.createVariable(name, "f8", (name,))
            var.units = units
            var[:] = values
        weight = ds.createVariable("comparison_area", "f8", ("latitude", "longitude"))
        weight.units = "m2"
        weight[:] = np.broadcast_to(weights, lhs.shape)
        for name, values in (("filter_div_u", lhs), ("div_filter_u", rhs), ("difference", lhs-rhs)):
            var = ds.createVariable(name, "f8", ("latitude", "longitude"))
            var.units = "s-1"
            var[:] = values


def compare(case, grid, length, transition, label):
    folder, stem, xn, yn, time, un, vn = CASES[case]
    base = ROOT / "tests" / folder
    mode = f"{grid}to{grid}"
    inputs = base / "INPUT"
    if case != "era5" or grid == "C":
        inputs /= mode
    source = inputs / f"{stem}.nc"
    saved = base / mode / "OUTPUT" / f"{stem}_phi_psi_time001.nc"
    tag = f"saved_{case}_{mode}_{label}_{length}km"
    operator = centered_derivatives if grid == "A" else face_derivatives
    band = 2 if grid == "A" else 1

    def read(values, layout, descending):
        field = np.ma.asarray(values, dtype=float).squeeze()
        if grid == "C" and layout:
            field = solver_faces(field, (len(y), len(x)), layout, periodic=True, check_edges=True)
        field = field.filled(np.nan)
        assert np.isfinite(field).all(), (case, grid, layout)
        return field[::-1] if descending else field

    with Dataset(source) as src, Dataset(saved) as previous:
        assert previous.input_grid == previous.output_grid == grid
        x, y = axes(src, xn, yn)
        sx, sy = axes(previous, xn, yn)
        np.testing.assert_allclose(sx, x, atol=1e-10, rtol=0)
        np.testing.assert_allclose(sy, y, atol=1e-10, rtol=0)
        descending = y[0] > y[-1]
        if descending:
            y = y[::-1]
        # Original velocity, not the sum of the fitted Helmholtz components.
        u, v = (read(src[k][:], layout, descending) for k, layout in ((un, "u"), (vn, "v")))
        phi = read(previous[f"phi_{un}_{vn}"][:], None, descending)
        psi = read(previous[f"psi_{un}_{vn}"][:], "psi", descending)
        for k, layout, original in ((un, "u", u), (vn, "v", v)):
            if grid == "C":
                np.testing.assert_array_equal(read(previous["input_"+k][:], layout, descending), original)
            else:
                # Centered output does not retain an input copy. Check the
                # match without using the fitted field for the scalar path.
                fitted = read(previous["curlFree_"+k][:]+previous["divFree_"+k][:], None, descending)
                if np.linalg.norm(original-fitted) > 1e-6*np.linalg.norm(original):
                    raise ValueError(f"{saved}: reconstruction does not match {source} ({k})")
                del fitted

    lat, dx = np.deg2rad(y), 2*np.pi/len(x)
    keep = comparison_rows(x, y, band, length, transition)
    widths = transition.widths(x, y)

    # Path 1: D(u) on the original grid, followed by a scalar-only MPI run.
    wet = ocean_mask(case)
    div, _, area, _ = operator(u, v, lat, dx, periodic=True)
    del u, v
    scalar = np.pad(div, ((band, band), (0, 0)))
    result = run(tag+"/scalar", x, y, {"divergence": scalar}, [length], transition=transition)
    lhs = read(result["divergence"][0], None, False)
    edges = np.r_[y[0], (y[:-1]+y[1:])/2, y[-1]]
    check_average(scalar, lhs, x, y, edges, length, transition, widths)
    del scalar, div, result

    # Path 2: reload phi, psi; filter on their native grids; reconstruct
    # velocity in Fortran; take the same conservative divergence in Python.
    fields, fx, fy = vector_pass(OUT / tag / "vector", source, saved, grid, length, xn, yn, time, un, vn, transition)
    reverse = fy[0] > fy[-1]
    np.testing.assert_allclose(fx, x, atol=1e-10, rtol=0)
    np.testing.assert_allclose(fy[::-1] if reverse else fy, y, atol=1e-10, rtol=0)
    fphi = read(fields[f"phi_{un}_{vn}"][0], None, reverse)
    fpsi = read(fields[f"psi_{un}_{vn}"][0], "psi", reverse)
    check_average(phi, fphi, x, y, edges, length, transition, widths)
    if grid == "C":
        check_average(psi, fpsi, x+180/len(x), edges[1:-1], y, length, transition,
                      transition.widths(x, y, corners=True))
    else:
        check_average(psi, fpsi, x, y, edges, length, transition, widths)
    del phi, psi
    parts = [read(fields[prefix+k][0], layout, reverse)
             for prefix in ("curlFree_", "divFree_") for k, layout in ((un, "u"), (vn, "v"))]
    for actual, expected in zip(parts, recover(fphi, fpsi, lat, dx, grid)):
        np.testing.assert_allclose(actual[band:-band], expected[band:-band], atol=2e-11, rtol=1e-10)
    cu, cv, du, dv = parts
    rhs = operator(cu+du, cv+dv, lat, dx, periodic=True)[0]
    lhs, rhs = lhs[band:-band][keep], rhs[keep]
    assert np.isfinite(lhs).all() and np.isfinite(rhs).all()
    weights = area[keep]
    if wet is not None:
        weights = weights*wet_stencil(wet, periodic=True)[band:-band][keep]
    rms, peak = weighted_stats(lhs-rhs, weights)
    scale = weighted_stats(lhs, weights)[0]
    assert scale > 0
    print(f"{case} {mode} {length} km ({label}, s={np.min(widths):.4g}–{np.max(widths):.4g} km): "
          f"RMS={rms:.5e}/s, max={peak:.5e}/s, relative={rms/scale:.4%}")
    latitude = y[band:-band][keep]
    save_result(OUT / tag / "divergence.nc", x, latitude, lhs, rhs, weights, source, saved, length,
                rms, rms/scale, peak, transition)
    # Only thin the plot, never the diagnostics or saved data.
    step = max(1, len(x)//1440)
    start = np.argmin(abs(x))

    def for_plot(values):
        shown = np.where(weights[::step] > 0, values[::step], np.nan)
        return np.roll(shown, -start, axis=1)[:, ::step].copy()

    return for_plot(lhs), for_plot(rhs), latitude[::step]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cases", nargs="+", choices=CASES, default=["analytical", "era5"])
    parser.add_argument("--length", type=int, default=1600, help="Tanh diameter in km")
    parser.add_argument("--transition", choices=["auto", "minimum", "latitude", "fixed", "legacy"], default="auto")
    parser.add_argument("--factor", type=float, default=1.)
    parser.add_argument("--km", type=float, default=10.)
    args = parser.parse_args()
    if args.length <= 0:
        parser.error("length must be positive")
    transition = Transition(args.transition, args.factor, args.km)
    label = args.transition
    if label == "fixed":
        label += f"_{args.km:g}km"
    elif label != "legacy" and args.factor != 1:
        label += f"_{args.factor:g}x"
    for name in args.cases:
        rows = {grid: compare(name, grid, args.length, transition, label) for grid in ("A", "C")}
        plot_commutator(rows, f"{name.upper()} · {label}", f"saved_{name}_{label}_{args.length}km.png",
                        args.length, CASES[name][0])
