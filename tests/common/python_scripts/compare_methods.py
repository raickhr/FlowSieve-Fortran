"""Compare scalar filtering of U and V against filtering Helmholtz potentials."""
import argparse
import csv

import numpy as np
from netCDF4 import Dataset

from saved_commutation import CASES, axes, compare, ocean_mask
from filter_runtime import OUT, ROOT, Transition
from helmholtz_diagnostics import centered_derivatives, face_derivatives, solver_faces, weighted_stats
from filter_checks import commutator, comparison_rows, manufactured_velocity
from component_filter import component_filter
from regional import wet_stencil

RESULTS = OUT / "methods"
SUITE = [("glorys", 1000), ("glorys", 100), ("era5", 1600), ("analytical", 1600), ("manufactured", 1600)]


def suite(length):
    if length is None:
        return SUITE
    if length <= 0:
        raise ValueError("Diameter must be positive")
    return [(case, length) for case in dict.fromkeys(case for case, _ in SUITE)]


def inputs(case, grid, length, reuse, wet=None):
    """Return unfiltered native velocities, reference divergence, Helmholtz result and areas."""
    if case == "manufactured":
        x, y, _, _, u, v = manufactured_velocity(grid, 360)
        _, (reference, helm, lat) = commutator(grid, 360, Transition(), length)
        op = centered_derivatives if grid == "A" else face_derivatives
        area = op(u, v, np.deg2rad(y), 2*np.pi/len(x), periodic=True)[2]
        band = 2 if grid == "A" else 1
        area = area[comparison_rows(x, y, band, length, Transition())]
        return x, y, u, v, lat, reference, helm, np.broadcast_to(area, reference.shape)

    tag = f"saved_{case}_{grid}to{grid}_auto_{length}km"
    path = OUT / tag / "divergence.nc"
    _, _, xn, yn, _, un, vn = CASES[case]
    if reuse and path.exists():
        # An older run may have used a different polar guard.
        with Dataset(path) as ds, Dataset(ROOT / ds.velocity_source) as src:
            x, y = axes(src, xn, yn)
            y = np.sort(y)
            band = 2 if grid == "A" else 1
            keep = comparison_rows(x, y, band, length, Transition())
            reuse = np.array_equal(y[band:-band][keep], ds["latitude"][:])
            if wet is not None and getattr(ds, "filtered_domain", None) != "full":
                reuse = False
    if not reuse or not path.exists():
        compare(case, grid, length, Transition(), "auto")
    with Dataset(path) as ds, Dataset(ROOT / ds.velocity_source) as src:
        assert ds.diameter_km == length and ds.filter_kernel == "tanh"
        assert ds.filter_transition == "auto" and ds.transition_factor == 1
        x, y = axes(src, xn, yn)
        np.testing.assert_allclose(x, ds["longitude"][:], atol=1e-10, rtol=0)
        descending = y[0] > y[-1]
        if descending:
            y = y[::-1]

        def read(name, layout):
            a = np.ma.asarray(src[name][:], dtype=float).squeeze()
            if grid == "C":
                a = solver_faces(a, (len(y), len(x)), layout, periodic=True, check_edges=True)
            a = a.filled(np.nan)
            assert np.isfinite(a).all()
            return a[::-1] if descending else a

        u, v = read(un, "u"), read(vn, "v")
        lat, reference, helm, area = (ds[k][:].filled(np.nan) for k in
                                     ("latitude", "filter_div_u", "div_filter_u", "comparison_area"))
        # Reject a stale cached reference if the original velocities changed.
        if reuse:
            op = centered_derivatives if grid == "A" else face_derivatives
            band = 2 if grid == "A" else 1
            if wet is not None:
                # Older cached areas excluded only the dry centers.
                area *= wet_stencil(wet, periodic=True)[np.searchsorted(y, lat)]
            div = op(u, v, np.deg2rad(y), 2*np.pi/len(x), periodic=True)[0]
            with Dataset(OUT / tag / "scalar/input.nc") as raw:
                np.testing.assert_array_equal(div, raw["divergence"][0, band:-band])
        return x, y, u, v, lat, reference, helm, area


def metrics(case, grid, length, width, lat, area, ref, direct, helm):
    """Score both methods against exactly the same cells and reference."""
    assert all(np.isfinite(a).all() for a in (ref, helm, direct, area))
    scale = weighted_stats(ref, area)[0]
    assert scale > 0
    scored_lat = lat[np.any(area > 0, axis=1)]
    row = dict(case=case, grid=grid, diameter_km=length, transition_km=width,
               south_deg=scored_lat[0], north_deg=scored_lat[-1], reference_rms=scale,
               scored_cells=int(np.count_nonzero(area > 0)))
    for method, field in (("components", direct), ("helmholtz", helm)):
        rms, peak = weighted_stats(ref-field, area)
        row[method+"_rms"] = rms
        row[method+"_max"] = peak
        row[method+"_percent"] = 100*rms/scale
    return row


def write_metrics(filename, rows):
    with (RESULTS / filename).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def measure(case, grid, length, reuse):
    wet = ocean_mask(case)
    x, y, u, v, lat, ref, helm, area = inputs(case, grid, length, reuse, wet)
    tag = f"methods/{case}_{length}km_{grid}"
    width = Transition().widths(x, y)
    op = centered_derivatives if grid == "A" else face_derivatives
    band = 2 if grid == "A" else 1
    radians, dx = np.deg2rad(y), 2*np.pi/len(x)
    div = op(u, v, radians, dx, periodic=True)[0]
    folder = CASES["analytical" if case == "manufactured" else case][0]
    fu, fv, scalar = component_filter(OUT / tag, folder, grid, x, y, u, v,
                                      np.pad(div, ((band, band), (0, 0))), length, True, wet=wet)
    direct = op(fu, fv, radians, dx, periodic=True)[0]
    keep = comparison_rows(x, y, band, length, Transition())
    np.testing.assert_array_equal(y[band:-band][keep], lat)
    np.testing.assert_allclose(scalar[band:-band][keep], ref, rtol=1e-11, atol=1e-18)
    direct = direct[keep]
    row = metrics(case, grid, length, width, lat, area, ref, direct, helm)
    save_comparison(OUT / tag / "comparison.nc", row, x, lat, area, ref, direct, helm)
    return row


def save_comparison(path, row, x, lat, area, ref, direct, helm):
    operator = row.get("operator", "div")
    with Dataset(path, "w") as ds:
        for name, values, units in (("longitude", x, "degrees_east"), ("latitude", lat, "degrees_north")):
            ds.createDimension(name, len(values))
            var = ds.createVariable(name, "f8", (name,))
            var.units = units
            var[:] = values
        for name, field in (("comparison_area", area), (f"filter_{operator}_u", ref),
                            (f"{operator}_filtered_components", direct), (f"{operator}_filtered_potentials", helm)):
            var = ds.createVariable(name, "f8", ("latitude", "longitude"))
            var.units = "m2" if name == "comparison_area" else "s-1"
            var[:] = field
        ds.setncatts(row)
        if "operator" not in row:
            ds.operator = operator
        ds.diagnostic_grid = "corners" if row["grid"] == "C" and operator == "curl" else "centers"
        ds.input_land_fill = "velocity extended before differentiation; derivatives retained"
        ds.filtered_domain = "full"
        ds.component_filter = "Fortran scalar fields"
        ds.potential_filter = "Fortran direct spherical quadrature"
    print(row["case"], operator, row["diameter_km"], row["grid"], "relative RMS (%): components", row["components_percent"],
          "Helmholtz", row["helmholtz_percent"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reuse", action="store_true", help="Reuse matching saved auto divergence comparisons")
    parser.add_argument("--length", type=int, help="Override the diameter in km for all cases")
    args = parser.parse_args()
    RESULTS.mkdir(parents=True, exist_ok=True)
    rows = [measure(case, grid, length, args.reuse) for case, length in suite(args.length) for grid in "AC"]
    write_metrics(f"metrics_{args.length}km.csv" if args.length else "metrics.csv", rows)
