"""Render the native-grid comparison without repeating the convolutions."""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from netCDF4 import Dataset

from compare_methods import CASES, RESULTS, SUITE, metrics, suite, write_metrics
from regional import REGIONAL
from diagnostic_plots import _percentile_limit
from filter_runtime import plot_dir

INK, BLUE, ORANGE = "#152e43", "#00776e", "#bb4c1a"
NAMES = {"glorys": "GLORYS", "era5": "ERA5", "analytical": "Analytical", "manufactured": "Manufactured"}


TITLES = {**NAMES, "mom6": "MOM6", "roms": "ROMS · barotropic", "roms_sigma": "ROMS · sigma"}


def plot_grid(case, grid, length, comparison=None, *, operator="div"):
    label_op = "Divergence" if operator == "div" else "Curl"
    stem = "filtering" if operator == "div" else "curl"
    folder = (REGIONAL if case in REGIONAL else CASES)["analytical" if case == "manufactured" else case][0]
    path = plot_dir(folder, grid) / f"{stem}_{case}_{length}km.png"
    with Dataset(comparison or RESULTS / f"{case}_{length}km_{grid}/comparison.nc") as ds:
        if (case in REGIONAL or case == "glorys") and getattr(ds, "filtered_domain", None) != "full":
            raise ValueError("Old land treatment: regenerate the comparison from full-domain fields")
        width = ds.transition_km
        x, y = ds["longitude"][:].data, ds["latitude"][:].data
        area, ref, direct, helm = (ds[k][:].data for k in
                                    ("comparison_area", f"filter_{operator}_u", f"{operator}_filtered_components",
                                     f"{operator}_filtered_potentials"))
        scores = ds.components_percent, ds.helmholtz_percent
    fig, axes = plt.subplots(2, 3, figsize=(16, 7.1))
    fig.subplots_adjust(left=.06, right=.95, top=.795, bottom=.13, wspace=.35, hspace=.44)
    fig.text(.06, .925, f"{label_op}   /   {TITLES[case]}   /   {grid} grid   /   {length:,} km", fontsize=20, weight="bold")
    fig.text(.06, .867, f"Tanh transition: {width:.2f} km   |   Error = filtered {label_op.lower()} − {label_op.lower()} of filtered velocity"
             "   |   Percentages: area-weighted relative RMS", fontsize=11)
    profile = axes[1, 0]
    total = area.sum(axis=1)
    for data, color, label in ((direct, ORANGE, "Components"), (helm, BLUE, "Helmholtz")):
        power = np.sum((ref-data)**2*area, axis=1)
        rms = np.sqrt(np.divide(power, total, out=np.full_like(power, np.nan), where=total>0))
        profile.semilogy(y, rms, color=color, lw=1.4, label=label)
    profile.set(title="RMS error by latitude (s⁻¹)", xlim=(y[0], y[-1]), xlabel="Latitude (°N)")
    profile.grid(alpha=.2)
    profile.legend(loc="best", frameon=False, fontsize=8, ncol=2)

    # Calculate signed percentiles on all scored cells, not a decimated map.
    wet = area > 0
    shared = min(_percentile_limit(a[wet]) for a in (ref, direct, helm))
    fields = (ref, direct, helm, ref-direct, ref-helm)
    titles = (f"Filtered {label_op.lower()}", f"{label_op} after component filtering",
              f"{label_op} after Helmholtz filtering", f"Component error   ·   {scores[0]:.4g}%",
              f"Helmholtz error   ·   {scores[1]:.4g}%")
    step = max(1, len(x)//1440)
    for i, (ax, a, title) in enumerate(zip([*axes[0], *axes[1, 1:]], fields, titles)):
        limit = shared if i < 3 else _percentile_limit(a[wet])
        ax.set_facecolor("#d5dce0")
        shown = np.ma.array(a[::step, ::step], mask=~wet[::step, ::step])
        im = ax.imshow(shown, origin="lower", aspect="auto", interpolation="nearest",
                       extent=(x[0], x[-1], y[0], y[-1]), cmap="RdBu_r", vmin=-limit, vmax=limit)
        ax.set_title(title, fontsize=10)
        cb = fig.colorbar(im, ax=ax, pad=.025, fraction=.035, extend="both")
        cb.formatter.set_powerlimits((0, 0))
        cb.update_ticks()
    axes[0, 0].set_ylabel("Latitude (°N)")
    fig.text(.06, .025, "Longitude (°E) and latitude (°N)   ·   Maps in s⁻¹   ·   Symmetric 3rd–97th percentile limits"
             "   ·   Gray: excluded from diagnostics", fontsize=10)
    fig.savefig(path, dpi=160)
    plt.close(fig)
    print(path, flush=True)
    return scores


def plot_case(case, length):
    return [plot_grid(case, grid, length) for grid in "AC"]


def summary(rows, suffix):
    fig, ax = plt.subplots(figsize=(11.5, 6.5))
    fig.subplots_adjust(left=.26, right=.77, top=.82, bottom=.15)
    fig.text(.035, .93, "Does filtering commute with divergence?", fontsize=20, weight="bold")
    fig.text(.035, .877, "Area-weighted RMS difference relative to filtered divergence   ·   wet cells only   ·   lower is better", fontsize=11)
    ticks, labels = [], []
    for i, ((name, length), values) in enumerate(rows):
        for j, (direct, helm) in enumerate(values):
            y = -(i*2.6+j)
            ticks.append(y)
            labels.append(f"{NAMES[name]}   {length:,} km     {'AC'[j]}")
            ax.plot([direct, helm], [y, y], lw=2.6, color="#cbd5dd", zorder=1)
            for k, (value, color) in enumerate(((direct, ORANGE), (helm, BLUE))):
                ax.scatter(value, y, color=color, s=57, zorder=2)
                ax.text(1.1+k*.17, y, f"{value:.4g}%", ha="right", va="center",
                        transform=ax.get_yaxis_transform(), color=color, weight="bold")
        if i < len(rows)-1:
            ax.axhline(-i*2.6-1.8, color="#e1e8ed", lw=.9)
    for x, label, color in ((1.1, "Components", ORANGE), (1.27, "Helmholtz", BLUE)):
        ax.text(x, 1.025, label, ha="right", transform=ax.transAxes, fontsize=10, color=color, weight="bold")
    ax.set_xscale("log")
    ax.set_yticks(ticks, labels)
    ax.set_xlabel("Relative RMS error (%)   ·   logarithmic scale", labelpad=8)
    ax.grid(axis="x", color="#dde6ec")
    ax.tick_params(axis="y", length=0, pad=12)
    ax.spines[:].set_visible(False)
    fig.savefig(RESULTS / f"summary{suffix}.png", dpi=160)
    plt.close(fig)


def matched_scores(case, grid, lengths):
    """Re-score different diameters on the intersection of valid latitudes."""
    paths = [RESULTS / f"{case}_{length}km_{grid}/comparison.nc" for length in lengths]
    south, north = -90., 90.
    for path in paths:
        with Dataset(path) as ds:
            south = max(south, ds["latitude"][0].item())
            north = min(north, ds["latitude"][-1].item())
    rows = []
    for length, path in zip(lengths, paths):
        with Dataset(path) as ds:
            assert ds.diameter_km == length and ds.case == case and ds.grid == grid
            y, x = ds["latitude"][:].data, ds["longitude"][:].data
            band = slice(np.searchsorted(y, south), np.searchsorted(y, north, side="right"))
            area = ds["comparison_area"][band].data
            if rows:
                np.testing.assert_array_equal(x, lon)
                np.testing.assert_array_equal(y[band], lat)
                np.testing.assert_array_equal(area, weights)
                np.testing.assert_allclose(ds.transition_km, rows[0]["transition_km"])
            lon, lat, weights = x, y[band], area
            rows.append(metrics(case, grid, length, ds.transition_km, lat, area,
                                ds["filter_div_u"][band].data, ds["div_filtered_components"][band].data,
                                ds["div_filtered_potentials"][band].data))
    return rows


def plot_lengths(length):
    """Overlay both grids; distinguish a growing percentage from a growing residual."""
    fig, axes = plt.subplots(2, len(NAMES), figsize=(13, 7.2), sharey="row", sharex="col")
    fig.subplots_adjust(left=.085, right=.98, top=.79, bottom=.15, hspace=.16, wspace=.13)
    fig.text(.04, .935, "Divergence error by filter diameter", fontsize=21, weight="bold")
    rows = []
    for col, case in enumerate(NAMES):
        lengths = sorted({d for name, d in SUITE if name == case} | {length})
        top, bottom = axes[:, col]
        for grid, style in (("A", "o-"), ("C", "x--")):
            scores = matched_scores(case, grid, lengths)
            rows.extend(scores)
            for ax, key, color, label in ((top, "components_percent", ORANGE, "Components"),
                                          (top, "helmholtz_percent", BLUE, "Helmholtz"),
                                          (bottom, "components_rms", ORANGE, "Component error"),
                                          (bottom, "reference_rms", INK, "Filtered divergence")):
                ax.semilogy(lengths, [s[key] for s in scores], style, color=color, ms=7,
                            mfc="white", mew=1.5, lw=1.7, label=f"{label} · {grid}")
        top.set_title(f"{NAMES[case]}   |   ±{scores[0]['north_deg']:.2f}°", weight="bold", pad=10)
        bottom.set_xticks(lengths, [f"{n:,}" for n in lengths])
        for ax in (top, bottom):
            ax.grid(axis="y", alpha=.25)
            ax.margins(x=.15, y=.12)
            ax.spines[["top", "right"]].set_visible(False)
    axes[0, 0].set_ylabel("Relative RMS error (%)")
    axes[1, 0].set_ylabel("Absolute RMS (s⁻¹)")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    extra, names = axes[1, 0].get_legend_handles_labels()
    fig.legend(handles + extra[1::2], labels + names[1::2], loc="upper left",
               bbox_to_anchor=(.03, .91), ncol=6, frameon=False)
    fig.text(.53, .08, "Filter diameter (km)", ha="center", weight="bold")
    fig.text(.04, .025, "Within each case, all diameters use identical cells and area weights. "
             "The lower row shows the numerator and denominator of the component percentage. Both vertical scales are logarithmic.", fontsize=9)
    fig.savefig(RESULTS / f"lengths_{length}km.png", dpi=160)
    plt.close(fig)
    write_metrics(f"lengths_{length}km.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--length", type=int)
    args = parser.parse_args()
    plt.rcParams.update({"text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": "#b7c4cd",
                         "xtick.color": INK, "ytick.color": INK, "axes.titlesize": 11, "font.size": 10})
    suffix = f"_{args.length}km" if args.length else ""
    summary([(pair, plot_case(*pair)) for pair in suite(args.length)], suffix)
    if args.length and all((RESULTS / f"{case}_{d}km_{grid}/comparison.nc").is_file()
                           for case, d in SUITE for grid in "AC"):
        plot_lengths(args.length)
