"""Stage native scalar grids and launch the production Fortran filter."""
import re

import numpy as np
from netCDF4 import Dataset

from filter_runtime import ROOT, Transition, diameter, launch, write_data


def velocity_masks(wet, grid, periodic):
    """An interior face is wet only when both neighboring centers are wet."""
    if wet is None or grid == "A":
        return wet, wet
    wu = wet & np.roll(wet, -1, axis=1) if periodic else wet[:, :-1] & wet[:, 1:]
    return wu, wet[:-1] & wet[1:]


def corner_axes(x, y, periodic):
    """Unique C corners, including the periodic seam but no exterior ghosts."""
    return (x+180/len(x) if periodic else (x[1:]+x[:-1])/2), (y[1:]+y[:-1])/2


def corner_mask(wet, periodic):
    """A dual cell uses all four adjacent centers."""
    if wet is None:
        return None
    wu, _ = velocity_masks(wet, "C", periodic)
    return wu[:-1] & wu[1:]


def component_filter(mode, folder, grid, x, y, u, v, divergence, length, periodic,
                     *, curl=None, sigma=False, reuse=False, append=False, wet=None):
    """Filter already extended velocities and derivatives. Masks are metadata only."""
    template = ROOT / "tests" / folder / f"{grid}to{grid}" / "filter_components.in"
    _, namelist = diameter(template.read_text(), length)
    output = mode / "OUTPUT"
    output.mkdir(parents=True, exist_ok=True)
    width = Transition().widths(x, y, "global" if periodic else "regional")
    wu, wv = velocity_masks(wet, grid, periodic)
    masks = dict(u=wu, v=wv, divergence=wet)
    if not re.search(r"(?im)^\s*do_land_fill\s*=\s*\.false\.", namelist):
        raise ValueError(f"{template}: do not re-fill staged fields on land")
    if grid == "A":
        fields = dict(u=u, v=v, divergence=divergence)
        if curl is not None:
            fields["curl"] = curl
        layouts = [(x, y, fields)]
    else:
        # The scalar reader accepts one coordinate pair per invocation.
        # Preserve physical faces without centering the components and use
        # the same width as the potential pass, even on shifted V latitudes.
        ux, vy = corner_axes(x, y, periodic)
        layouts = [(ux, y, dict(u=u)), (x, vy, dict(v=v)), (x, y, dict(divergence=divergence))]
        if curl is not None:
            layouts.append((ux, vy, dict(curl=curl)))
            masks["curl"] = corner_mask(wet, periodic)
        namelist = re.sub(r"""(?im)^(\s*filter_transition\s*=)\s*['"]auto['"]""",
                          rf"\1 'fixed', transition_km = {width:.17g}", namelist)

    filtered = {}
    for lon, lat, fields in layouts:
        name = next(iter(fields))
        mask = masks[name]
        for key, values in fields.items():
            if values.shape != (len(lat), len(lon)) or not np.isfinite(values).all():
                raise ValueError(f"Invalid {key} on the {grid} grid")
        stem = "components" if grid == "A" else "components_"+name
        if sigma:
            stem += "_sigma"
        source = output / (stem+".nc")
        if reuse:
            with Dataset(source) as staged:
                for key, values in fields.items():
                    np.testing.assert_array_equal(staged[key][0], values, err_msg=f"Stale input: {source}/{key}")
        else:
            config = re.sub(r"(?im)^(\s*list_filenames\s*=).*", rf"\1 '{stem}.nc'", namelist)
            names = ", ".join(repr(key) for key in fields)
            config = re.sub(r"(?im)^(\s*list_scalar2D_fieldsNames\s*=).*", rf"\1 {names}", config)
            config = re.sub(r"(?im)^(\s*num_of_scalar2D_fields_to_read\s*=).*", rf"\1 {len(fields)}", config)
            (output / (stem+".in")).write_text(config)
            write_data(source, lon, lat, fields, wet=mask)
            launch(mode, config, f"OUTPUT/{stem}.in", append=append)
            append = True
        with Dataset(output / (stem+"_filt_time001.nc")) as ds:
            if mask is not None:
                if getattr(ds, "filtered_domain", None) != "full":
                    raise ValueError(f"{stem}: rerun the scalar filter without masking its output")
                if "wet_mask" in ds.variables or not mask.all():
                    np.testing.assert_array_equal(ds["wet_mask"][:], mask)
            if ds.filter_kernel != "tanh" or ds.filter_transition != ("fixed" if grid == "C" else "auto"):
                raise ValueError(f"Unexpected filter settings: {stem}")
            np.testing.assert_array_equal(ds["Lengthscale"][:], [length])
            np.testing.assert_allclose(ds.transition_km, width, rtol=1e-11)
            np.testing.assert_allclose(ds["longitude"][:], lon, atol=1e-10, rtol=0)
            np.testing.assert_allclose(ds["latitude"][:], lat, atol=1e-10, rtol=0)
            for key in fields:
                a = ds[key][0, 0].filled(np.nan)
                if not np.isfinite(a).all():
                    raise ValueError(f"Nonfinite scalar output: {stem}/{key}")
                filtered[key] = a
    keys = ("u", "v", "divergence") + (("curl",) if curl is not None else ())
    return tuple(filtered[key] for key in keys)
