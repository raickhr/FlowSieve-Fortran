"""Collect and independently check Slurm production results. No MPI or filtering."""
import argparse
import csv
from datetime import datetime, timezone
from io import BytesIO, StringIO
import json
import math
from pathlib import Path
import re
import sys
from zipfile import BadZipFile, ZipFile, ZIP_DEFLATED

from PIL import Image

PLATFORMS = {"stellar": "Stellar AMD", "gaea": "Gaea C6"}

CASES = {
    "Analytical/Production": ("analytical",),
    "ERA5_test": ("era5",),
    "ROMS_test": ("roms", "roms_sigma"),
    "MOM6_test": ("mom6",),
    "GLORYS_test": ("glorys",),
}
MAPS = ("velocity_reconstruction", "helmholtz_components", "decomposed_field_diagnostics")
NAMES = {"analytical": "Analytical", "era5": "ERA5", "roms": "ROMS barotropic",
         "roms_sigma": "ROMS sigma", "mom6": "MOM6", "glorys": "GLORYS"}


def modes():
    for folder, fields in CASES.items():
        cross = ["CtoA"] if folder == "MOM6_test" else ["AtoC"]
        if folder == "Analytical/Production":
            cross.append("CtoA")
        for mode in ["AtoA", *cross, "CtoC"]:
            yield folder, fields, mode


def redact_log(payload):
    """Remove personal path prefixes and email addresses from shared text."""
    payload = re.sub(rb"/(?:Users|(?:ncrc/)?home\d*)/[\w.-]+", b"$HOME", payload)
    payload = re.sub(rb"/scratch/gpfs/[\w.-]+", b"$SCRATCH", payload)
    return re.sub(rb"(?<![\w.+%-])[\w.+%-]+@[\w.-]+\.[A-Za-z]{2,}\b", b"[redacted]", payload)


def collect(run, status, nodes, ranks, launcher):
    """Whitelist current-run evidence only. Never copy NetCDF or earlier results."""
    start = (run / "start").stat().st_mtime_ns
    data = {"suite.out": (run / "suite.out").read_bytes()}
    platform = run.name.partition("-")[0]
    meta = dict(run=run.name, status=status, nodes=nodes, ranks=ranks, launcher=launcher,
                diameter_km=1500, diagnostics=["div", "curl"],
                started=datetime.fromtimestamp(start / 1e9, timezone.utc).isoformat())
    data["run.json"] = json.dumps(meta, indent=2).encode()
    build = Path(f"build/tests/{platform}-build.out")
    if build.is_file():
        data["build.out"] = build.read_bytes()
    for folder, fields, mode in modes():
        base = Path("tests") / folder / mode
        out = base / "OUTPUT"
        prefix = f"{fields[0]}/{mode}"
        for name in ("flowsieve.in", "filter_only.in", "filter_components.in"):
            if (base / name).is_file():
                data[f"{prefix}/{name}"] = (base / name).read_bytes()
        for pattern in ("run.out", "diangnostic.txt", "run_filt_only_test.out", "components*.in",
                        "filtering_*_1500km.csv", "curl_*_1500km.csv", "plots/*.jpg",
                        "plots/filtering_*_1500km.png", "plots/curl_*_1500km.png"):
            for path in out.glob(pattern):
                if path.stat().st_mtime_ns < start:
                    continue
                name = "diagnostics.out" if path.name == "diangnostic.txt" else path.name
                key = f"figures/{fields[0]}_{mode}_{name}" if path.parent.name == "plots" else f"{prefix}/{name}"
                data[key] = path.read_bytes()
    for name, payload in data.items():
        if name.endswith((".out", ".in")):
            data[name] = redact_log(payload)
    return data


def require(condition, message):
    if not condition:
        raise ValueError(message)


def number(value):
    x = float(value)
    require(math.isfinite(x), f"Nonfinite value: {value}")
    return x


def filter_row(text, field, grid, operator=None):
    rows = list(csv.DictReader(StringIO(text)))
    require(len(rows) == 1, "Expected one comparison row")
    row = rows[0]
    require((row["case"], row["grid"], row["diameter_km"]) == (field, grid, "1500"),
            "Incorrect case, grid or filter diameter")
    if operator is not None:
        require(row.get("operator") == operator, f"Expected {operator} commutation results")
    values = {k: number(v) for k, v in row.items() if k not in ("case", "grid", "operator")}
    scale = values["reference_rms"]
    if "scored_cells" in values:
        require(values["scored_cells"].is_integer() and values["scored_cells"] > 0, "Invalid scored cell count")
    require(scale > 0 and values["transition_km"] > 0, "Invalid reference RMS or transition")
    require(-90 <= values["south_deg"] <= values["north_deg"] <= 90, "Invalid latitude band")
    for method in ("components", "helmholtz"):
        rms = values[method + "_rms"]
        require(0 <= rms <= values[method + "_max"], f"Invalid {method} RMS or maximum")
        require(math.isclose(100 * rms / scale, values[method + "_percent"], rel_tol=1e-9),
                f"Inconsistent {method} relative RMS")
    return row


def check_log(log, count):
    require(len(re.findall(r"(?m)^\s*Ending program\s*$", log)) == count,
            f"Expected {count} completed Fortran launch(es)")
    require(not re.search(r"(?i)DIVERGED_|PETSC ERROR|MPI_ABORT|error stop|segmentation fault|"
                          r"\b(?:nan|inf|infinity)\b", log), "Solver failure or nonfinite output")


def solve_rows(log, table, fields, mode):
    check_log(log, 1)
    iterations = re.findall(r"Linear solve converged due to CONVERGED_\w+ iterations\s+(\d+)", log)
    residuals = re.findall(r"relative normal residual:\s*(\S+)", log)
    require(len(iterations) == len(residuals) == len(fields), "Missing PETSc convergence or residual")
    scheme = "finite volume" if mode.endswith("C") else "conservative FD"
    labels = ("u - reconstructed u", "v - reconstructed v",
              f"divFree_div ({scheme})", f"curlFree_curl ({scheme})")
    stats = {label: [] for label in labels}
    for line in table.splitlines():
        cells = [part.strip() for part in line.split("|")]
        if cells[0] in stats:
            rms, high, low, peak = map(number, cells[1:5])
            require(0 <= rms <= peak and peak == max(abs(high), abs(low)), "Invalid diagnostic range")
            stats[cells[0]].append((rms, peak))
    require(all(len(rows) == len(fields) for rows in stats.values()), "Incomplete diagnostics")
    rows = []
    for i, field in enumerate(fields):
        u, v, div, curl = (stats[key][i] for key in labels)
        residual = number(residuals[i])
        require(residual >= 0, "Negative normal residual")
        rows.append(dict(case=field, mode=mode, iterations=int(iterations[i]), residual=residual,
                         u_rms=u[0], v_rms=v[0], u_max=u[1], v_max=v[1], div_rms=div[0], curl_rms=curl[0]))
    return rows


def csv_bytes(rows):
    stream = StringIO()
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode()


def error_chart(rows, subtitle, operator="Divergence"):
    """Plot already-computed relative errors; do not read or filter any fields."""
    from matplotlib.figure import Figure

    fig = Figure(figsize=(11, 2.1 + .44 * len(rows)))
    ax = fig.add_axes([.24, .14, .49, .68])
    fig.text(.04, .925, f"{operator} error after filtering at 1,500 km", size=17, weight="bold")
    fig.text(.04, .865, subtitle, color="#45566c", size=10)
    colors = ("#ad4718", "#007367")
    for j, name in enumerate(("Components", "Helmholtz")):
        ax.text(1.25 + .24*j, 1.025, name, transform=ax.transAxes, ha="right",
                color=colors[j], weight="bold", size=10)
    for i, row in enumerate(rows):
        values = [float(row[key + "_percent"]) for key in ("components", "helmholtz")]
        ax.plot(values, [i, i], color="#ccd6df", lw=2, zorder=1)
        for j, value in enumerate(values):
            ax.scatter(value, i, color=colors[j], s=44, zorder=2)
            ax.text(1.25 + .24*j, i, f"{value:.4g}%", transform=ax.get_yaxis_transform(),
                    ha="right", va="center", color=colors[j])
    ax.set_yticks(range(len(rows)), [f"{NAMES[r['case']]}   ·   {r['grid']}" for r in rows])
    ax.set_ylim(len(rows)-.5, -.5)
    if all(float(r[k + "_percent"]) > 0 for r in rows for k in ("components", "helmholtz")):
        ax.set_xscale("log")
    ax.set_xlabel("Area-weighted relative RMS error (%)    ·    lower is better")
    ax.spines[:].set_visible(False)
    ax.grid(axis="x", alpha=.25)
    ax.tick_params(axis="y", length=0, pad=12)
    out = BytesIO()
    fig.savefig(out, format="png", dpi=150)
    return out.getvalue()


def report(data):
    """Build publishable files only from validated values and known image names."""
    meta = json.loads(data["run.json"])
    match = re.fullmatch(r"([a-z]+)-\d+\.[A-Za-z0-9]+", meta["run"])
    require(match and match[1] in PLATFORMS, "Invalid job identifier")
    platform = match[1]
    machine = PLATFORMS[platform]
    require(meta["status"] == 0 and data["suite.out"], "Suite failed; see suite.out")
    # Single-node reports from earlier runs did not store a node count.
    nodes, ranks = meta.get("nodes", 1), meta["ranks"]
    launcher = meta.get("launcher", "srun")
    require(type(nodes) is int and nodes > 0 and type(ranks) is int and ranks > 0
            and meta["diameter_km"] == 1500 and re.fullmatch(r"[\w.+-]+", launcher),
            "Unexpected run settings")
    if platform == "stellar":
        require(launcher == "srun", "Unexpected Stellar launcher")
    layout = f"{nodes} allocated node{'s' if nodes != 1 else ''} · {ranks} MPI ranks"
    # Older ZIPs have no diagnostics key and only contain divergence.
    with_curl = "diagnostics" in meta
    if with_curl:
        require(meta["diagnostics"] == ["div", "curl"], "Unexpected diagnostic set")
    files, solves, filters, curls = {}, [], [], []
    links = []
    for folder, fields, mode in modes():
        prefix = f"{fields[0]}/{mode}"

        def read(name):
            return data[f"{prefix}/{name}"].decode()

        def figure(name, label):
            target = f"figures/{fields[0]}_{mode}_{name}"
            image = data[target]
            with Image.open(BytesIO(image)) as im:
                require(im.format == ("JPEG" if name.endswith(".jpg") else "PNG"), "Wrong image format")
                im.load()
            files[target] = image
            return f"[{label}]({target})"

        try:
            solves.extend(solve_rows(read("run.out"), read("diagnostics.out"), fields, mode))
            native = mode in ("AtoA", "CtoC")
            if native:
                log = read("run_filt_only_test.out")
                count = 1 + len(fields) * (1 if mode == "AtoA" else (4 if with_curl else 3))
                check_log(log, count)
                require(len(re.findall(rf"(?m)^(?:\S*/)?{re.escape(launcher)} -n {ranks} .* < ", log)) == count,
                        f"Missing {ranks}-rank filtering commands")
            for field in fields:
                stem = {"roms": "barotropic_", "roms_sigma": "sigma_"}.get(field, "")
                images = [figure(stem + suffix + ".jpg", label)
                          for suffix, label in zip(MAPS, ("Velocity", "Split", "Div/curl"))]
                if native:
                    key = f"filtering_{field}_1500km"
                    filters.append(filter_row(read(key + ".csv"), field, mode[0], "div" if with_curl else None))
                    images.append(figure(key + ".png", "Divergence"))
                    if with_curl:
                        key = f"curl_{field}_1500km"
                        curls.append(filter_row(read(key + ".csv"), field, mode[0], "curl"))
                        require(all("scored_cells" in row for row in (filters[-1], curls[-1])),
                                "Missing cell counts")
                        require(filters[-1]["transition_km"] == curls[-1]["transition_km"],
                                "Curl/divergence transition mismatch")
                        if mode == "AtoA":
                            require(filters[-1]["scored_cells"] == curls[-1]["scored_cells"],
                                    "A-grid masks disagree")
                        images.append(figure(key + ".png", "Curl"))
                links.append(f"- {NAMES[field]} {mode}: " + " · ".join(images))
        except (KeyError, ValueError, TypeError, OSError) as exc:
            raise ValueError(f"{prefix}: {exc}") from exc

    files["helmholtz.csv"] = csv_bytes(solves)
    subtitle = f"{machine}  /  {meta['run']}  /  A and C grids"
    # Archived reports predate the stricter diagnostic mask. Do not label
    # those original scores as interior-only when reviewing a previous ZIP.
    interior = all("scored_cells" in row for row in filters)
    mask_note = (
        "Both methods and the reference use the same area weights on each grid. "
        "For center diagnostics ROMS, MOM6 and GLORYS require a wet center and four wet neighbors. "
        "ROMS and MOM6 also exclude the filter support (750 km + four transition widths) "
        "plus two grid cells at every open boundary. Global longitude wraps; "
        "global scores retain the ±75° polar guard. Analytical and ERA5 have no land mask. "
        "Gray areas on the maps are excluded from statistics, not missing filtered values."
        if interior else
        "Regional RMS includes coastal ocean and excludes land and the outermost grid ring."
    )
    lines = [f"# FlowSieve-Fortran · {machine} · {meta['run']}", "",
             "FlowSieve-Fortran is a modified Fortran implementation of the original "
             "[FlowSieve](https://github.com/husseinaluie/FlowSieve) code by Benjamin A. Storer and Hussein Aluie. "
             "The modifications include a PETSc-based Helmholtz solver and support for "
             "collocated A grids and staggered C grids.", "",
             f"Started {meta['started']} · {layout} · 1,500 km", "",
             f"16 Helmholtz launches (19 PETSc solves), {40 if with_curl else 34} Fortran filters "
             f"and {len(filters)+len(curls)} comparisons passed the run checks.",
             "", "## Filtering errors", "",
             "For each operator, the error is the area-weighted RMS of the filtered derivative minus "
             "the derivative of filtered velocity, relative to the RMS of the filtered derivative.",
             "", mask_note, ""]
    if with_curl:
        lines += ["Velocity is extended before differentiation, preserving GLORYS coastal face values. "
                  "Neither derivative is zeroed again over land. Potentials and filtered fields retain "
                  "land values. A-grid curl uses centers; C-grid curl uses dual-cell areas at corners "
                  "surrounded by four wet centers where a land mask is available.", ""]
    else:
        lines += ["Legacy run: raw velocities and divergence were zero-filled on land.", ""]
    for label, rows, table, chart in (("Divergence", filters, "filtering.csv", "errors.png"),
                                      ("Curl", curls, "curl.csv", "curl.png")):
        if not rows:
            continue
        files[table] = csv_bytes(rows)
        files[chart] = error_chart(rows, subtitle, label)
        lines += [f"### {label} commutation", "", f"![{label} relative RMS errors]({chart})", "",
                  "| Field | Grid | Components (%) | Helmholtz (%) |" + (" Scored cells |" if interior else ""),
                  "|---|---|---:|---:|" + ("---:|" if interior else "")]
        for r in rows:
            lines.append(f"| {NAMES[r['case']]} | {r['grid']} | {float(r['components_percent']):.5g} "
                         f"| {float(r['helmholtz_percent']):.5g} |" +
                         (f" {int(r['scored_cells']):,} |" if interior else ""))
        lines += ["", f"[Absolute RMS, maxima and scored latitude bands]({table})", ""]
    lines += ["## Helmholtz errors", "",
              "Reconstruction RMS in m/s. Divergence of the solenoidal field and curl of the potential "
              "field in s⁻¹ use conservative differences on A outputs and finite volume on C outputs.", "",
              "| Field | Mode | Iterations | Normal residual | U RMS | V RMS | Div RMS | Curl RMS |",
              "|---|---|---:|---:|---:|---:|---:|---:|"]
    for r in solves:
        values = " | ".join(f"{r[k]:.3e}" for k in ("residual", "u_rms", "v_rms", "div_rms", "curl_rms"))
        lines.append(f"| {NAMES[r['case']]} | {r['mode']} | {r['iterations']} | {values} |")
    lines += ["", "[Reconstruction errors and maxima](helmholtz.csv)", "", "## Figures", "", *links]
    files["README.md"] = ("\n".join(lines) + "\n").encode()
    return meta["run"], files


def pack(run, status, nodes, ranks, launcher="srun"):
    data = collect(run, status, nodes, ranks, launcher)
    archive = Path(str(run) + ".zip")
    error = None
    try:
        _, files = report(data)
        for name in ("README.md", "helmholtz.csv", "filtering.csv", "errors.png", "curl.csv", "curl.png"):
            data[name] = files[name]
        data["checks.out"] = b"PASS: 16 Helmholtz launches, 19 solves, 40 filters, 24 comparisons, 81 case figures.\n"
    except (ValueError, KeyError, OSError) as exc:
        error = str(exc)
        data["checks.out"] = f"FAIL: {exc}\n".encode()
    with ZipFile(archive, "w", compression=ZIP_DEFLATED) as target:
        for name, payload in data.items():
            target.writestr(name, payload)
    print(f"Copy {archive.resolve()}", flush=True)
    if error is not None:
        raise ValueError(error)


def review(archive, destination):
    with ZipFile(archive) as source:
        require("run.json" in source.namelist(), "Use the compact report ZIP printed by the job, not the full OUTPUT archive")
        data = {name: source.read(name) for name in source.namelist()}
    run, files = report(data)
    output = destination / run
    output.mkdir(parents=True, exist_ok=False)
    for name, payload in files.items():
        path = output / name
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(payload)
    print(f"PASS: {output / 'README.md'}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    build = commands.add_parser("pack")
    build.add_argument("run", type=Path)
    build.add_argument("status", type=int)
    build.add_argument("--nodes", type=int, required=True)
    build.add_argument("--ranks", type=int, required=True)
    build.add_argument("--launcher", default="srun")
    check = commands.add_parser("review")
    check.add_argument("archive", type=Path)
    check.add_argument("--output", type=Path, default=Path("reports"))
    args = parser.parse_args()
    try:
        if args.command == "pack":
            pack(args.run, args.status, args.nodes, args.ranks, args.launcher)
        else:
            review(args.archive, args.output)
    except (KeyError, ValueError, BadZipFile, OSError) as exc:
        sys.exit(f"FAIL: {exc}")
