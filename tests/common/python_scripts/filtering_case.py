"""Run a native-grid Fortran filter and a scalar-component control."""
import argparse
import os

import numpy as np
from netCDF4 import Dataset

from compare_methods import metrics, save_comparison, write_metrics
from saved_commutation import CASES, axes, ocean_mask
from filter_runtime import ROOT, Transition, diameter, launch
from helmholtz_diagnostics import RADIUS, centered_derivatives, face_derivatives, solver_faces
from filter_checks import comparison_rows
from component_filter import component_filter, corner_axes, corner_mask, velocity_masks
from regional import REGIONAL, check_recovery, interior_mask, open_interior, wet_stencil
from plot_methods import plot_grid


def curl_path(comparison):
    return comparison.with_name("curl_" + comparison.name.removeprefix("filtering_"))


def record(path, case, grid, length, width, lon, lat, area, score, ref, direct, helm, operator):
    weights = np.broadcast_to(area, helm.shape) * score
    row = metrics(case, grid, length, width, lat, weights, ref, direct, helm)
    row["operator"] = operator
    save_comparison(path, row, lon, lat, weights, ref, direct, helm)
    write_metrics(path.with_suffix(".csv"), [row])


def diagnose(case, grid, length, mode, comparison, reuse):
    output = mode / "OUTPUT"
    periodic = case in CASES
    if periodic:
        folder, stem, xn, yn, _, un, vn = CASES[case]
    else:
        folder, stem, xn, yn, un, vn = REGIONAL[case]
    base = ROOT / "tests" / folder
    native = {"era5": "A", "roms": "A", "roms_sigma": "A", "mom6": "C"}.get(case)
    source = base / "INPUT" / ("" if native == grid else f"{grid}to{grid}") / (stem+".nc")
    filtered = output / (stem+"_filt_time001.nc")
    transition = Transition()
    with Dataset(source) as src, Dataset(filtered) as ds:
        x, y = axes(src, xn, yn)
        fx, fy = axes(ds, xn, yn)
        np.testing.assert_allclose(fx, x, atol=1e-10, rtol=0)
        np.testing.assert_allclose(np.sort(fy), np.sort(y), atol=1e-10, rtol=0)
        np.testing.assert_array_equal(ds["Lengthscale"][:], [length])
        assert ds.filter_kernel == "tanh" and ds.filter_transition == "auto"
        descending = y[0] > y[-1]
        if descending:
            y = y[::-1]
        width = transition.widths(x, y, "global" if periodic else "regional")
        np.testing.assert_allclose(ds.transition_km, width, rtol=1e-11)
        shape = len(y), len(x)

        wet = ocean_mask(case)
        if not periodic:
            wet = ds["wet_mask"][:].filled(0).astype(bool)
            if fy[0] > fy[-1]:
                wet = wet[::-1]
        # Global fixtures are already extended. In particular, GLORYS C
        # contains interpolated coastal faces used by the actual solve.
        masks = dict(zip("uv", velocity_masks(None if periodic else wet, grid, periodic)))

        def read(data, layout, reverse, *, raw=False):
            a = np.ma.asarray(data, dtype=float).squeeze()
            if grid == "C":
                a = solver_faces(a, shape, layout, periodic=periodic)
            if reverse:
                a = a[::-1]
            if raw and masks[layout] is not None:
                a = np.ma.masked_where(~masks[layout], a, copy=False)
            values = a.filled(0. if raw and not periodic else np.nan)
            if not np.isfinite(values).all():
                raise ValueError(f"Nonfinite {layout} velocity on the computational grid")
            return values

        u, v = (read(src[name][:], layout, descending, raw=True) for name, layout in ((un, "u"), (vn, "v")))
        if case == "glorys" and grid == "C":
            with Dataset(output / (stem+"_phi_psi_time001.nc")) as saved:
                for name, layout, values in ((un, "u", u), (vn, "v", v)):
                    original = read(saved["input_"+name][:], layout, descending)
                    np.testing.assert_array_equal(values, original, err_msg="GLORYS C solve/input mismatch")
        band = 2 if periodic and grid == "A" else 1
        if periodic:
            keep = comparison_rows(x, y, band, length, transition)
            region = (keep, slice(None))
            lat, lon = y[band:-band][keep], x
            score = 1. if wet is None else wet_stencil(wet, periodic=True)[band:-band][keep]
        else:
            if getattr(ds, "filtered_domain", None) != "full":
                raise ValueError(f"{filtered}: rerun with full-domain potentials and filtered fields")
            region = (slice(None), slice(None))
            lat, lon = y[1:-1], x[1:-1]
            score = interior_mask(x, y, wet, transition.cutoff(length, width))
            # Compare the actual Fortran recovery to independent FD/FV formulas.
            names = {"phi_u_v": f"phi_{un}_{vn}", "psi_u_v": f"psi_{un}_{vn}"}
            for prefix in ("curlFree_", "divFree_"):
                names.update({prefix+"u": prefix+un, prefix+"v": prefix+vn})
            fields = {key: ds[name][0, 0].squeeze()[None] for key, name in names.items()}
            check_recovery(fields, grid, x, y)
            del fields

        def sum_parts(name, layout):
            a = ds["curlFree_"+name][0, 0] + ds["divFree_"+name][0, 0]
            return read(a, layout, fy[0] > fy[-1])

        op = centered_derivatives if grid == "A" else face_derivatives
        dx = 2*np.pi/len(x) if periodic else np.deg2rad(np.ptp(x)/(len(x)-1))
        radians = np.deg2rad(y)
        helm_div, helm_curl, _, _ = op(sum_parts(un, "u"), sum_parts(vn, "v"), radians, dx, periodic=periodic)

    div, curl, area, dual = op(u, v, radians, dx, periodic=periodic)
    # Pad only undefined exterior stencils. Do not erase derivatives at
    # dry centers or corners: their stencils can include wet velocities.
    pad = ((band, band), (0, 0) if periodic else (1, 1))
    centers = (slice(band, -band), slice(None) if periodic else slice(1, -1))
    fu, fv, ref_div, ref_curl = component_filter(
        mode, folder, grid, x, y, u, v, np.pad(div, pad), length, periodic,
        curl=np.pad(curl, pad) if grid == "A" else curl, sigma=case == "roms_sigma",
        reuse=reuse, append=True, wet=wet)
    del u, v, div, curl
    direct_div, direct_curl, _, _ = op(fu, fv, radians, dx, periodic=periodic)
    del fu, fv
    record(comparison, case, grid, length, width, lon, lat, area[region], score,
           ref_div[centers][region], direct_div[region], helm_div[region], "div")
    del ref_div, direct_div, helm_div

    if grid == "A":
        ref_curl = ref_curl[centers]
    else:
        # Circulation lives on the dual cells, not the divergence centers.
        lon, lat = corner_axes(x, y, periodic)
        cutoff = transition.cutoff(length, width)
        if periodic:
            clearance = np.deg2rad(np.minimum(lat-y[1], y[-2]-lat))*RADIUS/1000
            keep = (abs(lat) <= 75) & (clearance > cutoff)
            region = (keep, slice(None))
            lat = lat[keep]
            score = 1. if wet is None else corner_mask(wet, True)[region]
        else:
            score = corner_mask(wet, False) & open_interior(x, y, lon, lat, cutoff)
    record(curl_path(comparison), case, grid, length, width, lon, lat, dual[region], score,
           ref_curl[region], direct_curl[region], helm_curl[region], "curl")


def run_case(fields):
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--a-to-a", dest="grids", action="store_const", const="A")
    group.add_argument("--c-to-c", dest="grids", action="store_const", const="C")
    group.add_argument("--all", dest="grids", action="store_const", const="AC")
    parser.set_defaults(grids="AC")
    parser.add_argument("--length", type=int, default=os.getenv("LENGTH_KM"),
                        help="Override the diameter in filter_only.in (km)")
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--plots-only", action="store_true", help="Redraw saved comparisons")
    action.add_argument("--diagnostics-only", action="store_true", help="Reuse filtered potentials and scalar outputs")
    args = parser.parse_args()
    case = fields[0]
    base = ROOT / "tests" / (REGIONAL if case in REGIONAL else CASES)[case][0]
    for grid in args.grids:
        mode = base / f"{grid}to{grid}"
        output = mode / "OUTPUT"
        output.mkdir(exist_ok=True)
        namelist = (mode / "filter_only.in").read_text()
        try:
            length, namelist = diameter(namelist, args.length)
        except ValueError as error:
            parser.error(str(error))
        if not (args.plots_only or args.diagnostics_only):
            launch(mode, namelist, "filter_only.in")
        for field in fields:
            comparison = output / f"filtering_{field}_{length}km.nc"
            if not args.plots_only:
                diagnose(field, grid, length, mode, comparison, args.diagnostics_only)
            plot_grid(field, grid, length, comparison)
            curl_file = curl_path(comparison)
            if not args.plots_only or curl_file.exists():
                plot_grid(field, grid, length, curl_file, operator="curl")
            else:
                print(f"{field} {grid}: legacy divergence-only comparison; no saved curl map")
