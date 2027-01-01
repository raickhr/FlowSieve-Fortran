"""Shared NetCDF fixtures and configuration for the Fortran filtering tests."""
import os
import re
import subprocess
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

from helmholtz_diagnostics import RADIUS

ROOT = Path(__file__).resolve().parents[3]
OUT = Path(os.getenv("FILTER_TEST_DIR", ROOT / "build/tests/filtering")).resolve()
EXE = Path(os.environ.get("FLOWSEIVE_EXE", ROOT / "build/FlowSieve_Fortran/FlowSieve_Fortran")).resolve()


def diameter(namelist, override=None):
    match = re.search(r"(?im)^\s*list_filterLength\s*=\s*(\d+)\s*(?:!.*)?$", namelist)
    if match is None:
        raise ValueError("Expected a single integer filter diameter in km")
    value = int(match[1]) if override is None else override
    if value <= 0:
        raise ValueError("Filter diameter must be positive")
    return value, namelist[:match.start(1)]+str(value)+namelist[match.end(1):]


def launch(mode, namelist, label, *, append=False, log_name="OUTPUT/run_filt_only_test.out", ranks=4):
    """Run just the filter and check the completion marker for this invocation."""
    log = mode / log_name
    command = [os.getenv("MPIEXEC_PATH", "mpirun"), "-n", os.getenv("MPI_NPROCS", str(ranks)), str(EXE)]
    active = re.sub(r"!.*", "", namelist)
    solves = re.findall(r"\bdo_helmholtz\s*=\s*([^,\s/]+)", active.lower())
    if solves != [".false."]:
        raise ValueError("The filter-only launcher must not overwrite a decomposition")
    with log.open("a+" if append else "w+") as stream:
        stream.seek(0, 2)
        # Record the launch without exposing installation or workspace paths.
        print(Path(command[0]).name, *command[1:3], EXE.name, "<", Path(label).name,
              file=stream, flush=True)
        start = stream.tell()
        result = subprocess.run(command, cwd=mode, input=namelist, text=True,
                                stdout=stream, stderr=subprocess.STDOUT,
                                timeout=int(os.getenv("FILTER_TIMEOUT_SECONDS", "1800")))
        stream.seek(start)
        if result.returncode or "Ending program" not in stream.read():
            raise RuntimeError(f"Filtering failed: see {log}")


def plot_dir(folder, grid):
    path = ROOT / "tests" / folder / f"{grid}to{grid}" / "OUTPUT/plots"
    path.mkdir(parents=True, exist_ok=True)
    return path


@dataclass(frozen=True)
class Transition:
    mode: str = "auto"
    factor: float = 1.
    km: float = 10.

    @property
    def namelist(self):
        return f"filter_transition='{self.mode}', transition_factor={self.factor}, transition_km={self.km}"

    def widths(self, x, y, domain="global", corners=False):
        """Independent reference in km, based on the input center axes."""
        k = np.pi*RADIUS/180000
        step = 360/len(x) if domain == "global" else (x[-1]-x[0])/(len(x)-1)
        dy = k*(y[-1]-y[0])/(len(y)-1)
        rows = (y[1:]+y[:-1])/2 if corners else y
        dx = k*step*np.cos(np.deg2rad(rows))
        if self.mode == "latitude":
            return self.factor*np.hypot(dx, dy)/np.sqrt(2)
        if self.mode == "minimum":
            return self.factor*min(dy, k*step*np.cos(np.deg2rad(y[abs(y)<90])).min())
        if self.mode == "auto":
            return self.factor*max(dy, k*step*np.cos(np.deg2rad(y)).min())
        return self.km if self.mode == "fixed" else 10.

    def cutoff(self, ell, width):
        return 0.55*ell if self.mode == "legacy" else ell/2+4*width


def write_data(path, x, y, fields, wet=None):
    with Dataset(path, "w") as ds:
        for name, values, units in (("time", [0], "hours since 2000-01-01"),
                                    ("longitude", x, "degrees_east"), ("latitude", y, "degrees_north")):
            ds.createDimension(name, len(values))
            v = ds.createVariable(name, "f8", (name,))
            v.units = units
            v[:] = values
        ds["time"].calendar = "gregorian"
        if wet is not None:
            ds.createVariable("wet_mask", "i1", ("latitude", "longitude"))[:] = wet
        for name, values in fields.items():
            lat = "latitude"
            if values.shape[0] == len(y)-1:  # compact corners
                lat = "corner_lat"
                ds.createDimension(lat, len(y)-1)
            lon = "longitude"
            if values.shape[1] == len(x)-1:
                lon = "corner_lon"
                ds.createDimension(lon, len(x)-1)
            v = ds.createVariable(name, "f8", ("time", lat, lon))
            v.units = "s-1" if name in ("divergence", "curl") else ("m/s" if name in ("u", "v") else "1")
            v.long_name = name
            v[0] = values
