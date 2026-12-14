#!/usr/bin/env python3
"""Map of archived broadband stations (data/india_stations.csv) and M>=5 seismicity
(USGS, data/events_usgs_M5_1990.csv) for the Indian plate audit.

Panels:
  (a) 5-36N, 66-98E: stations coloured by years of data, filled = open access,
      hollow = access unknown; events sized by magnitude, coloured by depth;
      the South India box (8-18N, 73-84E) and the Sri Lanka model box are outlined.
  (b) zoom on Sri Lanka: 1A array + GE.HALK, GE.MALK, II.PALK, SPECFEM domain.
  (c) number of stations operating per year, open vs unknown access.
Run:  python3 scripts/map_stations_events.py   ->  figures/map_stations_events.png
"""
import csv
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import cartopy.crs as ccrs
import cartopy.feature as cf

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
STA = os.path.join(ROOT, "data", "india_stations.csv")
EVT = os.path.join(ROOT, "data", "events_usgs_M5_1990.csv")
OUT = os.path.join(ROOT, "figures", "map_stations_events.png")
SOUTH = (73, 84, 8, 18)                  # lon0, lon1, lat0, lat1
SL_BOX = (79.2, 82.4, 5.5, 9.5)           # srilanka_anat/config.py DL_BOX
EXTRA_SL = {"GE.HALK": (6.0885, 80.6805), "GE.MALK": (8.39682, 80.54254), "II.PALK": (7.2728, 80.7022)}


def year(s):
    try:
        return int(s[:4]) + (int(s[5:7]) - 1) / 12
    except Exception:
        return np.nan


def load():
    rows = [r for r in csv.DictReader(open(STA)) if r["lat"] not in ("", "lat")]
    for r in rows:
        r["y0"] = year(r["start"])
        r["y1"] = year(r["end"]) if r["end"] else 2026.95
        if np.isnan(r["y1"]):
            r["y1"] = 2026.95
        r["lat"], r["lon"] = float(r["lat"]), float(r["lon"])
    ev = list(csv.DictReader(open(EVT)))
    return rows, ev


def box(ax, b, **kw):
    ax.plot([b[0], b[1], b[1], b[0], b[0]], [b[2], b[2], b[3], b[3], b[2]],
            transform=ccrs.PlateCarree(), **kw)


def base(ax, extent, res="50m"):
    ax.set_extent(extent, ccrs.PlateCarree())
    ax.add_feature(cf.LAND.with_scale(res), facecolor="0.94")
    ax.add_feature(cf.OCEAN.with_scale(res), facecolor="#e8f0f7")
    ax.add_feature(cf.COASTLINE.with_scale(res), lw=0.5)
    ax.add_feature(cf.BORDERS.with_scale(res), lw=0.3, edgecolor="0.5")
    gl = ax.gridlines(draw_labels=True, lw=0.2, color="0.6")
    gl.top_labels = gl.right_labels = False


def main():
    rows, ev = load()
    elat = np.array([float(e["lat"]) for e in ev])
    elon = np.array([float(e["lon"]) for e in ev])
    emag = np.array([float(e["mag"]) for e in ev])
    edep = np.array([float(e["depth_km"]) for e in ev])
    yrs = np.array([r["y1"] - r["y0"] for r in rows])
    opn = np.array([r["access"] == "open" for r in rows])
    lat = np.array([r["lat"] for r in rows])
    lon = np.array([r["lon"] for r in rows])

    fig = plt.figure(figsize=(16, 10))
    pc = ccrs.PlateCarree()
    ax = fig.add_axes([0.03, 0.06, 0.55, 0.88], projection=pc)
    base(ax, [66, 98, 5, 36])
    sc_e = ax.scatter(elon, elat, s=4 + 14 * (emag - 5) ** 2, c=edep, cmap="Greys_r", vmin=0, vmax=200,
                      alpha=0.45, lw=0, transform=pc, zorder=2)
    norm = matplotlib.colors.Normalize(0, 15)
    cmap = plt.cm.viridis
    ax.scatter(lon[~opn], lat[~opn], s=14, facecolor="none", edgecolor=cmap(norm(yrs[~opn])),
               marker="^", lw=0.8, transform=pc, zorder=3)
    sc_s = ax.scatter(lon[opn], lat[opn], s=22, c=yrs[opn], cmap=cmap, norm=norm, marker="^",
                      edgecolor="k", lw=0.4, transform=pc, zorder=4)
    box(ax, SOUTH, color="r", lw=1.2, zorder=5)
    box(ax, SL_BOX, color="b", lw=1.0, zorder=5)
    ax.text(SOUTH[0] + 0.2, SOUTH[3] - 0.6, "South India\n(8-18N, 73-84E)", color="r", fontsize=8, transform=pc)
    ax.set_title(f"(a) Archived broadband stations ({len(rows)}; {opn.sum()} open = filled, "
                 f"{(~opn).sum()} access unknown = hollow)\nand USGS M>=5 events 1990-2026 ({len(ev)}; grey, size = M, shade = depth)",
                 fontsize=10)
    cb = fig.colorbar(sc_s, ax=ax, shrink=0.5, pad=0.06, label="years of data at station")
    for m in (5, 6, 7):
        ax.scatter([], [], s=4 + 14 * (m - 5) ** 2, c="0.5", label=f"M{m}")
    ax.legend(loc="lower left", fontsize=8, title="events", framealpha=0.9)

    # (b) Sri Lanka zoom
    bx = fig.add_axes([0.62, 0.42, 0.34, 0.52], projection=pc)
    base(bx, [78.8, 82.8, 5.3, 9.9], res="10m")
    m = (lat > 5) & (lat < 10) & (lon > 78.5) & (lon < 83)
    bx.scatter(lon[m & opn], lat[m & opn], s=40, c=yrs[m & opn], cmap=cmap, norm=norm, marker="^",
               edgecolor="k", lw=0.5, transform=pc, zorder=4)
    for r in np.array(rows, dtype=object)[m]:
        if r["net"] in ("GE", "II"):
            r = dict(r, sta=f"{r['net']}.{r['sta']}")
        bx.text(r["lon"] + 0.04, r["lat"] + 0.03, r["sta"], fontsize=6, transform=pc)
    for k, (la, lo) in EXTRA_SL.items():
        bx.scatter(lo, la, s=70, marker="s", facecolor="orange", edgecolor="k", transform=pc, zorder=5)
    em = (elat > 5) & (elat < 10) & (elon > 78.5) & (elon < 83)
    bx.scatter(elon[em], elat[em], s=4 + 14 * (emag[em] - 5) ** 2, c="0.3", transform=pc, zorder=3)
    box(bx, SL_BOX, color="b", lw=1.2)
    bx.set_title(f"(b) Sri Lanka: 1A array (2016-17), GE/II permanent stations (orange),\n"
                 f"SPECFEM domain (blue); M>=5 events inside: {em.sum()}", fontsize=9)

    # (c) stations operating per year
    cx = fig.add_axes([0.66, 0.07, 0.30, 0.26])
    years = np.arange(1985, 2027)
    y0 = np.array([r["y0"] for r in rows])
    y1 = np.array([r["y1"] for r in rows])
    for sel, lab, col in ((opn, "open", "C0"), (~opn, "access unknown", "0.6")):
        n = [np.sum(sel & (y0 <= y + 1) & (y1 >= y)) for y in years]
        cx.step(years, n, where="post", color=col, label=lab)
    s_in = (lat >= SOUTH[2]) & (lat <= SOUTH[3]) & (lon >= SOUTH[0]) & (lon <= SOUTH[1])
    n = [np.sum(s_in & (y0 <= y + 1) & (y1 >= y)) for y in years]
    cx.step(years, n, where="post", color="r", label="in South India box")
    cx.set_xlabel("year")
    cx.set_ylabel("stations operating")
    cx.set_title("(c) Station-years by access", fontsize=9)
    cx.legend(fontsize=7)
    cx.grid(lw=0.3)

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    fig.savefig(OUT, dpi=130)
    print("->", OUT)


if __name__ == "__main__":
    main()
