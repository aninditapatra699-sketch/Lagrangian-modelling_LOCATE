"""
Figures for the Balearic plastic demo.

Equivalent to LOCATE's `plot_trajectories` / `plot_concentration_heatmap`
options, kept in a separate script so plotting can be re-run without
re-running the simulation.

    python plots.py
"""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

import config
from synthetic_fieldset import ISLANDS, build_fieldset


def _draw_islands(ax):
    theta = np.linspace(0, 2 * np.pi, 200)
    for clon, clat, rlon, rlat in ISLANDS:
        ax.fill(
            clon + rlon * np.cos(theta),
            clat + rlat * np.sin(theta),
            color="0.82",
            edgecolor="0.45",
            lw=0.8,
            zorder=3,
        )


def plot_trajectories(ds, sources):
    fig, ax = plt.subplots(figsize=(9, 6))

    fs = build_fieldset(nt=2)
    lon, lat = fs.U.grid.lon, fs.U.grid.lat
    spd = np.hypot(fs.U.data[0], fs.V.data[0])
    pc = ax.pcolormesh(lon, lat, spd, cmap="Blues", vmin=0, vmax=0.6, shading="auto")
    plt.colorbar(pc, ax=ax, label="current speed (m s$^{-1}$)", pad=0.02)

    colors = plt.cm.tab10(np.linspace(0, 1, 10))
    sid = ds.source_id.values[:, 0]
    for k, row in sources.iterrows():
        m = sid == row.source_id
        ax.plot(
            ds.lon.values[m].T,
            ds.lat.values[m].T,
            lw=0.35,
            alpha=0.35,
            color=colors[k],
            zorder=2,
        )
        ax.plot([], [], color=colors[k], lw=2, label=row["name"])
        ax.plot(row.lon, row.lat, "*", ms=14, mec="k", mfc=colors[k], zorder=5)

    beached = np.nanmax(ds.beached.values, axis=1) == 1
    last = np.full(beached.sum(), np.nan), np.full(beached.sum(), np.nan)
    if beached.any():
        blon = ds.lon.values[beached]
        blat = ds.lat.values[beached]
        idx = (~np.isnan(blon)).sum(axis=1) - 1
        last = (blon[np.arange(len(idx)), idx], blat[np.arange(len(idx)), idx])
        ax.scatter(*last, s=9, c="crimson", zorder=4, label="beached")

    _draw_islands(ax)
    ax.set_xlim(config.LON_MIN, config.LON_MAX)
    ax.set_ylim(config.LAT_MIN, config.LAT_MAX)
    ax.set_xlabel("longitude (°E)")
    ax.set_ylabel("latitude (°N)")
    ax.set_title("Floating-litter trajectories, Ibiza Channel — LOCATE kernel chain")
    ax.legend(loc="lower right", fontsize=8, framealpha=0.9)
    fig.tight_layout()
    out = config.FIGDIR / "trajectories.png"
    fig.savefig(out, dpi=150)
    print("wrote", out)


def plot_concentration(ds):
    fig, ax = plt.subplots(figsize=(9, 6))
    # with staggered (repeatdt) releases the last obs column is mostly NaN,
    # so take each trajectory's last valid position instead
    lonv, latv = ds.lon.values, ds.lat.values
    idx = (~np.isnan(lonv)).sum(axis=1) - 1
    ok = idx >= 0
    lon = lonv[np.arange(len(idx)), np.maximum(idx, 0)]
    lat = latv[np.arange(len(idx)), np.maximum(idx, 0)]
    h, xe, ye = np.histogram2d(
        lon[ok],
        lat[ok],
        bins=[
            np.arange(config.LON_MIN, config.LON_MAX, 0.05),
            np.arange(config.LAT_MIN, config.LAT_MAX, 0.05),
        ],
    )
    pc = ax.pcolormesh(xe, ye, np.ma.masked_equal(h, 0).T, cmap="magma_r", shading="auto")
    plt.colorbar(pc, ax=ax, label="particles per cell", pad=0.02)
    _draw_islands(ax)
    ax.set_xlim(config.LON_MIN, config.LON_MAX)
    ax.set_ylim(config.LAT_MIN, config.LAT_MAX)
    ax.set_xlabel("longitude (°E)")
    ax.set_ylabel("latitude (°N)")
    ax.set_title("End-of-run particle concentration")
    fig.tight_layout()
    out = config.FIGDIR / "concentration.png"
    fig.savefig(out, dpi=150)
    print("wrote", out)


def beaching_table(ds, sources):
    sid = ds.source_id.values[:, 0]
    beached = np.nanmax(ds.beached.values, axis=1) == 1
    dist = np.nanmax(ds.distance.values, axis=1)
    rows = []
    for _, row in sources.iterrows():
        m = sid == row.source_id
        rows.append(
            {
                "source": row["name"],
                "particles": int(m.sum()),
                "beached_%": round(100 * float(beached[m].mean()), 1),
                "median_distance_km": round(float(np.nanmedian(dist[m])), 1),
            }
        )
    tab = pd.DataFrame(rows)
    out = config.OUTDIR / "beaching_summary.csv"
    tab.to_csv(out, index=False)
    print("\n", tab.to_string(index=False), sep="")
    print("wrote", out)
    return tab


if __name__ == "__main__":
    config.FIGDIR.mkdir(exist_ok=True)
    ds = xr.open_zarr(config.ZARR_OUT).load()
    sources = pd.read_csv(config.RELEASE_CSV)
    plot_trajectories(ds, sources)
    plot_concentration(ds)
    beaching_table(ds, sources)
