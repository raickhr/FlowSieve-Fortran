"""End-to-end spherical filter regressions. Run make filtering-test from the root."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from netCDF4 import Dataset

from component_filter import component_filter, corner_mask, velocity_masks
from filter_checks import check_samples, commutator, execute, manufactured_velocity, plot_commutator, run
from filter_runtime import OUT, Transition, plot_dir
from helmholtz_diagnostics import RADIUS, centered_derivatives, face_derivatives, solver_faces, weighted_stats
from regional import check_recovery, interior_mask, wet_stencil


def distance(x, y, lon, lat):
    # Independent spherical law of cosines, rather than the Fortran haversine.
    a = np.deg2rad(y[:, None])
    b = np.deg2rad(lat)
    cosine = np.sin(a)*np.sin(b) + np.cos(a)*np.cos(b)*np.cos(np.deg2rad(x-lon))
    return RADIUS/1000 * np.arccos(np.clip(cosine, -1, 1))


def dots():
    y = np.arange(-90., 91.)
    lengths = [1200, 2400]
    sites = [(lon, lat) for lat in (90, 45, 0, -90) for lon in (0, 180)]
    plots = []
    for start in (0, -180):
        x = np.arange(start, start+360.)
        fields = {"constant": np.ones((len(y), len(x)))}
        for index, (lon, lat) in enumerate(sites):
            f = np.zeros_like(fields["constant"])
            f[int(lat+90), (lon-start) % 360] = 1
            fields[f"dot{index}"] = f
        data = run(f"dots_{start}", x, y, fields, lengths, "top_hat")
        np.testing.assert_allclose(data["constant"], 1, atol=2e-13, rtol=0)
        for index, (lon, lat) in enumerate(sites):
            r = distance(x, y, lon, lat)
            for l, ell in enumerate(lengths):
                field = data[f"dot{index}"][l].filled(np.nan)
                assert np.isfinite(field).all()
                np.testing.assert_array_equal(field > 0, r <= ell/2)
                np.testing.assert_array_equal(field[r > ell/2], 0)
                if start == -180:
                    np.testing.assert_allclose(field, np.roll(reference[f"dot{index}"][l], 180, 1),
                                               rtol=1e-12, atol=0)
            if start == 0 and (abs(lat) != 90 or lon == 0):
                plots.append(field)
            if abs(lat) == 90 and lon == 180:
                np.testing.assert_allclose(data[f"dot{index}"], data[f"dot{index-1}"], rtol=2e-13, atol=0)
        if start == 0:
            reference = data
    print("PASS: eight dots × two longitude conventions × two diameters; exact spherical support")
    sites = [(lon, lat) for lon, lat in sites if abs(lat) != 90 or lon == 0]
    plot_dots(np.arange(360.), y, sites, plots, lengths[-1])


def plot_dots(x, y, sites, plots, ell):
    # Azimuthal equidistant coordinates about each dot, including the poles.
    fig, axes = plt.subplots(2, 3, figsize=(11, 8), layout="constrained", sharex=True, sharey=True)
    for ax, (lon, lat), values in zip(axes.flat, sites, plots):
        a, b = np.deg2rad(y[:, None]), np.deg2rad(lat)
        dl = np.deg2rad(x-lon)
        bearing = np.arctan2(np.cos(a)*np.sin(dl),
                             np.cos(b)*np.sin(a)-np.sin(b)*np.cos(a)*np.cos(dl))
        r = distance(x, y, lon, lat)
        local = r < 0.68*ell
        ax.scatter((r*np.sin(bearing))[local], (r*np.cos(bearing))[local], s=9,
                   c=np.where(values[local] > 0, "#00767b", "#d8dfe4"), linewidths=0)
        ax.add_patch(plt.Circle((0, 0), ell/2, fill=False, color="#be492a", lw=1.4))
        ax.plot(0, 0, "+", color="black")
        label = "0°/360°" if lon == 0 else "±180°"
        ax.set(title=f"{lat}° latitude · {label}", aspect="equal", xticks=[-1200, 0, 1200], yticks=[-1200, 0, 1200])
    fig.suptitle(f"Scalar impulse · {ell} km diameter\nTeal: nonzero samples   |   Orange: exact spherical cutoff")
    fig.supxlabel("Local east (km)")
    fig.supylabel("Local north (km)")
    fig.savefig(plot_dir("Analytical/Production", "A") / "dots.png", dpi=160)
    plt.close(fig)


def reference_test(transition):
    """Compare each output against an independent full-grid sum, including clipped edges."""
    for domain in ("regional", "global"):
        for irregular in (False, True):
            if domain == "global":
                x, y = np.arange(-180., 180., 15), np.arange(-90., 91., 15)
            else:
                x, y = np.arange(12.), np.arange(40., 51.)
            if irregular:
                x[3] += 0.0001
            field = np.random.default_rng(42).normal(size=(len(y), len(x)))
            lengths = [550, 4100] if domain == "regional" else [4200, 20000]
            result = run(f"reference_{domain}_{irregular}", x, y, {"sample": field}, lengths, domain=domain,
                         transition=transition)
            widths = np.broadcast_to(transition.widths(x, y, domain), y.shape)
            edges = np.r_[y[0], (y[1:]+y[:-1])/2, y[-1]]
            area = np.diff(np.sin(np.deg2rad(edges))) if domain == "global" else np.cos(np.deg2rad(y))
            points = [(i, j) for j in range(len(y)) for i in range(len(x))]
            for l, ell in enumerate(lengths):
                check_samples(field, result["sample"][l], x, y, area, ell, transition, widths, points, atol=2e-12)
    print(f"PASS: {transition.mode}, regular and irregular direct sums, regional and global, two diameters")


def wide_regional_test():
    """Both direct implementations must include the flat interior exactly once."""
    x, y = np.arange(135.)/10, 25+np.arange(96.)/10
    field = np.random.default_rng(24).normal(size=(len(y), len(x)))
    transition = Transition()
    width = transition.widths(x, y, "regional")
    for length in (1050, 8000):  # a transition annulus, then an all-flat footprint
        actual = run(f"regional_core_{length}", x, y, {"sample": field}, [length],
                     domain="regional")["sample"][0]
        check_samples(field, actual, x, y, np.cos(np.deg2rad(y)), length, transition, width,
                      [(0, 0), (83, 32), (134, 95), (2, 48)], atol=1e-13)
    print("PASS: wide regional sums")


def diagnostic_mask_test():
    """Exercise scoring masks without calling the solver or the filter."""
    wet = np.ones((15, 19), dtype=bool)
    wet[7, 9] = False
    x, y = np.arange(19.), np.arange(-7., 8.)
    # 150 km spans between one and two degrees here, plus two cells.
    expected = np.zeros_like(wet)
    expected[4:-4, 4:-4] = True
    expected[7, 8:11] = False
    expected[6:9, 9] = False
    np.testing.assert_array_equal(interior_mask(x, y, wet, 150), expected[1:-1, 1:-1])
    with np.testing.assert_raises(ValueError):
        interior_mask(x, y, wet, 1500)
    assert wet_stencil(wet, periodic=True)[7, -1]
    assert not wet_stencil(wet, periodic=False)[7, -1]
    wet[7, 0] = False
    assert not wet_stencil(wet, periodic=True)[7, -1]
    print("PASS: open borders, wet divergence stencils and periodic seam")


def zero_land_test():
    """One island must contribute zero, not remove its neighboring ocean."""
    x, y = np.arange(19.), np.arange(15.) + 10
    wet = np.ones((len(y), len(x)), dtype=bool)
    wet[7, 9] = False
    field = wet.astype(float)
    field[7, 9] = np.nan
    expected = run("zero_land", x, y, {"sample": wet.astype(float)}, [450], domain="regional")["sample"][0]
    actual = run("nan_land", x, y, {"sample": field}, [450], domain="regional")["sample"][0]
    np.testing.assert_array_equal(actual, expected)
    assert 0 < actual[7, 8] < 1
    work = OUT / "nan_land"
    with Dataset(work / "input.nc", "r+") as ds:
        ds["sample"].missing_value = np.array([-9999., -8888.])
        ds["sample"][0, 7, 9] = -8888.
    sentinel = execute(work, (work / "flowsieve.in").read_text(), [450], "tanh")
    np.testing.assert_array_equal(sentinel["sample"][0], expected)
    for grid in "AC":
        # A potential supported only on the island must survive reload and
        # affect neighboring ocean. C streamfunctions live on corners.
        phi = (~wet).astype(float)
        psi = phi if grid == "A" else phi[:-1, :-1]
        saved = run("land_potential_" + grid, x, y, {"sample": field}, [450], grid=grid,
                    domain="regional", potentials=(phi, psi), wet=wet)
        check_recovery(saved, grid, x, y)
        for name in ("phi_u_v", "psi_u_v"):
            a = saved[name][0]
            if grid == "C" and name == "psi_u_v":
                a = solver_faces(a, wet.shape, "psi", check_edges=True)
            assert a[7, 9] > 0 and a[7, 8] > 0
        np.testing.assert_allclose(saved["phi_u_v"][0], 1-expected, atol=1e-14)
        wu, wv = velocity_masks(wet, grid, False)
        work = OUT / f"zero_coast_{grid}"
        # Synthetic derivative impulses live entirely on dry stencils.
        # They must survive staging AND the Fortran land-fill step.
        corners = wet if grid == "A" else corner_mask(wet, False)
        inputs = (wu.astype(float), wv.astype(float), (~wet).astype(float), (~corners).astype(float))
        values = component_filter(work, "ROMS_test", grid, x, y, *inputs[:3], 450, False,
                                  curl=inputs[3], wet=wet)
        for name, result, valid, raw in zip(("u", "v", "divergence", "curl"), values,
                                             (wu, wv, wet, corners), inputs):
            assert np.isfinite(result).all() and (result[valid] > 0).any()
            stem = "components" if grid == "A" else "components_" + name
            with Dataset(work / "OUTPUT" / (stem + ".nc")) as ds:
                np.testing.assert_array_equal(ds[name][0], raw)
            with Dataset(work / "OUTPUT" / (stem + "_filt_time001.nc")) as ds:
                np.testing.assert_array_equal(ds["wet_mask"][:], valid)
                np.testing.assert_array_equal(ds[name][0, 0].filled(np.nan), result)
        np.testing.assert_allclose(values[2], 1-expected, atol=1e-14)

    # Old decomposition files may have lost the land values on disk.
    # Reject them instead of silently replacing the solved potential by zero.
    work = OUT / "land_potential_A"
    with Dataset(work / "input_phi_psi_time001.nc", "r+") as ds:
        ds["phi_u_v"][0, 7, 9] = np.nan
    with np.testing.assert_raises(RuntimeError):
        execute(work, (work / "flowsieve.in").read_text(), [450], "tanh")
    assert "Regenerate the Helmholtz decomposition" in (work / "run.out").read_text()

    # The GLORYS scalar grids are periodic, including the face across the seam.
    x, y = np.arange(24.)*15, np.linspace(-90, 90, 13)
    wet = np.ones((len(y), len(x)), dtype=bool)
    wet[6, 0] = False
    wu, wv = velocity_masks(wet, "C", True)
    assert not wu[6, -1] and not wu[6, 0]
    corners = corner_mask(wet, True)
    assert not corners[5:7, [0, -1]].any() and (~corners).sum() == 4
    work = OUT / "zero_coast_global"
    component_filter(work, "GLORYS_test", "C", x, y, np.ones_like(wu), np.ones_like(wv),
                     np.ones_like(wet), 4800, True, wet=wet, curl=(~corners).astype(float))
    with Dataset(work / "OUTPUT/components_u_filt_time001.nc") as ds:
        np.testing.assert_array_equal(ds["wet_mask"][:], wu)
        u = ds["u"][0, 0].filled(np.nan)
        np.testing.assert_allclose(u, 1, atol=1e-14)
    with Dataset(work / "OUTPUT/components_curl_filt_time001.nc") as ds:
        assert ds["curl"][0, 0, 6, 1] > 0
    print("PASS: zero raw land input, retained potentials and full-domain filtered fields")


def rounded_axis_test():
    # GLORYS stores a 1/12 degree longitude axis in single precision.
    x = (np.arange(4320)-2160)/12
    y = np.linspace(-90, 90, 7)
    sample = {"sample": np.random.default_rng(42).normal(size=(len(y), len(x)))}
    exact = run("exact_axis", x, y, sample, [100], transition=Transition("fixed"))
    rounded = run("rounded_axis", x.astype("f4"), y, sample, [100], transition=Transition("fixed"))
    np.testing.assert_array_equal(rounded["sample"], exact["sample"])
    print("PASS: GLORYS single-precision longitude reuses the uniform tanh stencil")


def component_test():
    """Check the scalar-only namelists against Fortran all-cell sums on centers and faces."""
    rng = np.random.default_rng(47)
    transition = Transition()
    for periodic, irregular in ((True, False), (False, False), (False, True)):
        x = np.arange(24.) * (15 if periodic else 1)
        y = np.linspace(-90, 90, 13) if periodic else np.arange(30., 43.)
        if irregular:
            x[4] += 0.0001
        length = 4800 if periodic else 450
        width = transition.widths(x, y, "global" if periodic else "regional")
        mid = (y[:-1]+y[1:])/2
        area = (np.diff(np.sin(np.deg2rad(np.r_[y[0], mid, y[-1]]))) if periodic
                else np.cos(np.deg2rad(y)))
        for grid in "AC":
            ux, vy, va = x, y, area
            if grid == "C":
                ux = x+7.5 if periodic else (x[1:]+x[:-1])/2
                vy, va = mid, np.diff(np.sin(np.deg2rad(y)))
            u = rng.normal(size=(len(y), len(ux)))
            v = rng.normal(size=(len(vy), len(x)))
            div = rng.normal(size=(len(y), len(x)))
            work = OUT / f"components_{grid}_{periodic}_{irregular}"
            folder = "Analytical/Production" if periodic else "ROMS_test"
            curl = rng.normal(size=(len(vy), len(ux)))
            fu, fv, fd, fc = component_filter(work, folder, grid, x, y, u, v, div, length, periodic, curl=curl)
            for field, result, lon, lat, a in ((u, fu, ux, y, area), (v, fv, x, vy, va), (div, fd, x, y, area),
                                                 (curl, fc, ux, vy, va)):
                points = [(i, j) for j in range(len(lat)) for i in (0, 4, len(lon)-1)]
                check_samples(field, result, lon, lat, a, length, transition, width, points, atol=2e-11)
    print("PASS: Fortran scalar component quadrature on periodic, clipped and rounded A/C grids")


def curl_commutation_test():
    """Compare nontrivial manufactured curl with the native Fortran potential path."""
    nx, length = 360, 1500
    for grid in "AC":
        x, y, phi, psi, u, v = manufactured_velocity(grid, nx)
        op = centered_derivatives if grid == "A" else face_derivatives
        lat, dx = np.deg2rad(y), 2*np.pi/nx
        div, curl, _, dual = op(u, v, lat, dx, periodic=True)
        band = 2 if grid == "A" else 1
        pad = ((band, band), (0, 0))
        work = OUT / ("curl_" + grid)
        data = run(work.name, x, y, {}, [length], grid=grid, potentials=(phi, psi))

        def velocity(k):
            a = data["curlFree_"+k][0] + data["divFree_"+k][0]
            return solver_faces(a, phi.shape, k, periodic=True) if grid == "C" else a

        actual = op(velocity("u"), velocity("v"), lat, dx, periodic=True)[1]
        *_, ref = component_filter(work, "Analytical/Production", grid, x, y, u, v,
                                   np.pad(div, pad), length, True,
                                   curl=np.pad(curl, pad) if grid == "A" else curl)
        if grid == "A":
            ref = ref[band:-band]
            rows = y[band:-band]
        else:
            rows = (y[1:]+y[:-1])/2
        keep = abs(rows) <= 75
        scale = weighted_stats(ref[keep], dual[keep])[0]
        error = weighted_stats((ref-actual)[keep], dual[keep])[0]
        assert scale > 1e-7 and error/scale < 1e-3, (grid, scale, error)
        print(f"PASS: {grid} manufactured curl commutation, relative RMS {error/scale:.4%}")


if __name__ == "__main__":
    diagnostic_mask_test()
    zero_land_test()
    component_test()
    curl_commutation_test()
    wide_regional_test()
    dots()
    for transition in (Transition(), Transition("minimum"), Transition("latitude", factor=0.75),
                       Transition("fixed", km=35), Transition("legacy")):
        reference_test(transition)
    rounded_axis_test()
    rows = {}
    for grid in ("A", "C"):
        # Check both adaptive modes directly. Their kernel changes with
        # resolution, so they are not a fixed-kernel convergence study.
        for mode in ("latitude", "auto"):
            error, rows[grid] = commutator(grid, 360, Transition(mode))
            assert error < 0.001, (grid, mode, error)
        errors = []
        for nx in (360, 720, 1440):
            # Preserve the original fixed 10 km / 0.55 ell refinement regression.
            error, _ = commutator(grid, nx, Transition("legacy"))
            errors.append(error)
        # A sampled radial average is not a polynomial in the discrete
        # Laplacian. Check convergence, not an exact matrix identity.
        assert errors[-1] < 0.01 and errors[-1] < errors[0]/3, (grid, errors)
    plot_commutator(rows, "Manufactured · auto transition")
    print("PASS: divergence commutation under refinement. Figures: Analytical/Production/{AtoA,CtoC}/OUTPUT/plots")
