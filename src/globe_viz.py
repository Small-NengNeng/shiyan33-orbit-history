"""全球图可视化：TLE 突变代表点 + 九组敏感性候选 + 附近一圈地固轨迹。

依赖：../sy33.csv、../data/events.csv、../data/sensitivity.csv、../data/pairs.csv
输出：../output/globe.html、../output/globe.png

位置与轨迹：ITRS / km。等效沿轨 Δv 来自 screen.py（半长轴差换算）。
"""
from __future__ import annotations

import csv
import hashlib
from pathlib import Path

import cartopy.crs as crs
import matplotlib.pyplot as plt
import numpy as np
import plotly.graph_objects as go
import pyogrio
from astropy import units as u
from astropy.coordinates import CartesianRepresentation, EarthLocation, ITRS, TEME
from astropy.time import Time
from astropy.utils import iers
from cartopy.io.shapereader import Reader, natural_earth
from scipy.optimize import minimize_scalar
from sgp4.api import Satrec
from sgp4.conveniences import sat_epoch_datetime
from shapely import contains_xy, unary_union

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
OUT = ROOT / "output"
CATALOG = ROOT / "sy33.csv"
SHA_FILE = ROOT / "source.sha256"


def read_csv(path: Path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def surface(lon, lat):
    l, p = np.radians(lon), np.radians(lat)
    a, e2 = 6378.137, 0.00669437999014
    n = a / np.sqrt(1 - e2 * np.sin(p) ** 2)
    return (
        n * np.cos(p) * np.cos(l),
        n * np.cos(p) * np.sin(l),
        n * (1 - e2) * np.sin(p),
    )


def main():
    expected = SHA_FILE.read_text(encoding="utf-8").split()[0].strip().lower()
    assert hashlib.sha256(CATALOG.read_bytes()).hexdigest() == expected

    rows = sorted(read_csv(CATALOG), key=lambda r: r["EPOCH"])
    events = read_csv(DATA / "events.csv")
    sensitivity = read_csv(DATA / "sensitivity.csv")
    pairs = read_csv(DATA / "pairs.csv")

    sats = [Satrec.twoline2rv(r["TLE_LINE1"], r["TLE_LINE2"]) for r in rows]
    epochs = [sat_epoch_datetime(s) for s in sats]
    base = epochs[0]
    sec = np.array([(t - base).total_seconds() for t in epochs])

    def states(idx, ts):
        s = sats[idx]
        times = np.atleast_1d(ts)
        err, r, v = s.sgp4_array(
            np.full(times.shape, s.jdsatepoch),
            s.jdsatepochF + (times - sec[idx]) / 86400,
        )
        assert not np.any(err)
        return r, v

    iers.conf.auto_download = False
    iers.conf.iers_degraded_accuracy = "error"
    tab = iers.IERS_A.open(iers.IERS_A_FILE)
    iers.earth_orientation_table.set(tab)

    def fixed(i, t):
        ts = np.atleast_1d(t)
        tm = Time(base) + ts * u.s
        r, _ = states(i, ts)
        xyz = (
            TEME(CartesianRepresentation(r.T * u.km), obstime=tm)
            .transform_to(ITRS(obstime=tm))
            .cartesian.xyz.to_value(u.km)
            .T
        )
        lon, lat, h = EarthLocation.from_geocentric(*xyz.T, unit=u.km).to_geodetic()
        return xyz, lon.deg, lat.deg, h.to_value(u.km)

    # 重建与 screen 相同的事件窗口索引，用于画弧与九组云。
    groups = []
    for item in pairs:
        j = int(item["index"])
        if float(item["km"]) < 5:
            continue
        if groups and j == groups[-1][-1] + 1:
            groups[-1].append(j)
        else:
            groups.append([j])
    assert len(groups) == len(events)

    def closest(i, j, left, right):
        t = np.linspace(left, right, max(3, int(np.ceil((right - left) / 60)) + 1))
        d = np.linalg.norm(states(i, t)[0] - states(j, t)[0], axis=1)
        best = min((d[0], t[0]), (d[-1], t[-1]))

        def obj(x):
            return np.linalg.norm(states(i, x)[0] - states(j, x)[0])

        for k in np.flatnonzero((d[1:-1] <= d[:-2]) & (d[1:-1] <= d[2:])) + 1:
            m = minimize_scalar(obj, bounds=t[[k - 1, k + 1]], method="bounded")
            best = min(best, (m.fun, m.x))
        return best

    traces = []
    for n, group in enumerate(groups, 1):
        i, j = group[0] - 1, group[-1]
        left, right = sec[i], sec[j]
        e = next(ev for ev in events if int(ev["event"]) == n)
        # 代表时刻取 events.csv；九组云按敏感性窗口重算位置。
        t_rep = (Time(e["closest_utc"]) - Time(base)).sec
        xyzs = []
        for p in range(i - 2, i + 1):
            for q in range(j, j + 3):
                _, t = closest(p, q, left, right)
                xyz, _, _, _ = fixed(p, t)
                xyzs.append(xyz[0])
        period = 86400 / float(rows[i]["MEAN_MOTION"])
        arcs = fixed(i, np.linspace(t_rep - period / 2, t_rep + period / 2, 301))
        x, _, _, _ = fixed(i, t_rep)
        traces.append((x[0], np.array(xyzs), arcs))

    coast = Path(natural_earth(resolution="110m", category="physical", name="coastline"))
    lines = list(Reader(str(coast)).geometries())
    L, P = np.meshgrid(np.arange(-180, 181, 3), np.arange(-90, 91, 3))
    X, Y, Z = surface(L, P)
    fig = go.Figure(
        go.Surface(
            x=X,
            y=Y,
            z=Z,
            surfacecolor=np.zeros_like(X),
            colorscale=[[0, "#326481"], [1, "#326481"]],
            showscale=False,
            hoverinfo="skip",
            showlegend=False,
        )
    )
    countries = (
        Path(pyogrio.__file__).parent
        / "tests/fixtures/naturalearth_lowres/naturalearth_lowres.shp"
    )
    china = unary_union(
        [rec.geometry for rec in Reader(str(countries)).records() if rec.attributes["iso_a3"] in ("CHN", "TWN")]
    )
    west, south, east, north = china.bounds
    clon, clat = np.meshgrid(np.arange(west - 0.25, east + 0.5, 0.20), np.arange(south - 0.25, north + 0.5, 0.20))
    inside = contains_xy(china, clon, clat)
    gx, gy, gz = [np.where(inside, x * 1.0005, np.nan) for x in surface(clon, clat)]
    fig.add_surface(
        x=gx,
        y=gy,
        z=gz,
        surfacecolor=np.zeros_like(gx),
        colorscale=[[0, "#ebbc65"], [1, "#ebbc65"]],
        showscale=False,
        showlegend=True,
        name="中国 · Natural Earth",
        hoverinfo="skip",
        connectgaps=False,
    )
    for polygon in getattr(china, "geoms", [china]):
        edge = np.array(polygon.exterior.coords)
        bx, by, bz = [x * 1.0008 for x in surface(*edge.T)]
        fig.add_scatter3d(
            x=bx, y=by, z=bz, mode="lines", line=dict(color="#f4cc77", width=2), hoverinfo="skip", showlegend=False
        )
    fig.update_layout(scene_camera_eye=dict(x=-0.54, y=1.45, z=1.05))
    coords = []
    for geom in lines:
        for line in getattr(geom, "geoms", [geom]):
            c = np.array(line.coords)
            coords.extend(np.column_stack(surface(*c[:, :2].T)) * 1.0006)
            coords.append([None, None, None])
    cx, cy, cz = np.array(coords, dtype=object).T
    fig.add_scatter3d(
        x=cx, y=cy, z=cz, mode="lines", line=dict(color="#c4e4ef", width=2), hoverinfo="skip", showlegend=False
    )

    colors = ["#ffb43d", "#45dba6", "#fb7185", "#bc9cff"]
    OUT.mkdir(parents=True, exist_ok=True)
    fig2 = plt.figure(figsize=(12, 9), facecolor="white")
    for k, (e, (x, cloud, (arc, lons, lats, alts)), col) in enumerate(zip(events, traces, colors)):
        e_num = int(e["event"])
        label = "E%d · %s UTC" % (e_num, e["closest_utc"][5:16])
        fig.add_scatter3d(
            x=arc[:, 0],
            y=arc[:, 1],
            z=arc[:, 2],
            line=dict(color=col, width=3),
            mode="lines",
            name=label + " 附近一圈",
            legendgroup=label,
        )
        fig.add_scatter3d(
            x=cloud[:, 0],
            y=cloud[:, 1],
            z=cloud[:, 2],
            mode="markers",
            marker=dict(size=3, color=col, symbol="diamond"),
            name="9组解 " + label,
            legendgroup=label,
        )
        fig.add_scatter3d(
            x=[x[0]],
            y=[x[1]],
            z=[x[2]],
            mode="markers+text",
            text=["E%d" % e_num],
            textposition="top center",
            marker=dict(size=7, color=col),
            name="代表解 " + label,
            legendgroup=label,
            hovertext=[
                "%s UTC<br>%.2f°N, %.2f°E, %.1f km<br>等效 ΔvT %+.3f m/s"
                % (
                    e["closest_utc"],
                    float(e["lat_deg"]),
                    float(e["lon_deg"]),
                    float(e["height_km"]),
                    float(e["delta_v_T_m_s"]),
                )
            ],
        )
        ax = fig2.add_subplot(2, 2, k + 1, projection=crs.Orthographic(float(e["lon_deg"]), float(e["lat_deg"])))
        ax.set_global()
        ax.set_facecolor("#deebf0")
        ax.add_geometries(lines, crs.PlateCarree(), facecolor="none", edgecolor="#5d7883", linewidth=0.6)
        ax.add_geometries([china], crs.PlateCarree(), facecolor="#f3d492", edgecolor="#ab8439", linewidth=0.65, zorder=1.6)
        ax.gridlines(lw=0.4, alpha=0.4)
        ax.plot(lons, lats, transform=crs.Geodetic(), color="#345479", lw=1.2)
        s = [p for p in sensitivity if int(p["event"]) == e_num]
        ax.scatter(
            [float(p["lon_deg"]) for p in s],
            [float(p["lat_deg"]) for p in s],
            s=16,
            color="#ee9034",
            transform=crs.PlateCarree(),
            zorder=4,
        )
        ax.scatter(
            float(e["lon_deg"]),
            float(e["lat_deg"]),
            color="#b02a46",
            marker="*",
            s=150,
            transform=crs.PlateCarree(),
            zorder=6,
        )
        ax.set_title(
            "E%d   %s UTC\nEquivalent along-track Δv  %+.3f m/s"
            % (e_num, e["closest_utc"][:16], float(e["delta_v_T_m_s"])),
            fontsize=11,
        )
    fig2.suptitle(
        "SHIYAN-33  |  Catalogue discontinuities, Oct–Dec 2026\nChina highlighted in gold · Natural Earth",
        fontsize=15,
    )
    fig2.text(
        0.5,
        0.025,
        "Earth-fixed subpoints. Star: closest approach of bounding TLEs. Dots: alternative TLE pairs. Line: one revolution.\n"
        "Positions and velocity increments are model estimates; individual burn locations are unresolved.",
        ha="center",
        fontsize=9,
    )
    fig2.subplots_adjust(top=0.88, bottom=0.095, hspace=0.34)
    fig2.savefig(OUT / "globe.png", dpi=160)
    plt.close(fig2)

    fig.update_layout(
        title="SHIYAN-33 · catalogue discontinuities | ITRS / km",
        scene=dict(aspectmode="data", xaxis_visible=False, yaxis_visible=False, zaxis_visible=False),
        margin=dict(l=0, r=0, t=45, b=0),
        height=720,
    )
    plot_html = fig.to_html(include_plotlyjs=True, full_html=False)
    rows_html = "".join(
        "<tr><td>E%d</td><td>%s</td><td>%.2f° / %.2f°</td><td>%.1f</td><td>%+.3f</td><td>%.1f</td></tr>"
        % (
            int(e["event"]),
            e["closest_utc"],
            float(e["lat_deg"]),
            float(e["lon_deg"]),
            float(e["height_km"]),
            float(e["delta_v_T_m_s"]),
            float(e["spread_min"]),
        )
        for e in events
    )
    pages = {
        "globe.html": dict(
            lang="zh-CN",
            other="globe.en.html",
            switch='<nav class="lang"><strong>中文</strong> · <a href="globe.en.html">English</a></nav>',
            title="SHIYAN-33 · 历史轨道变化",
            h2="SHIYAN-33 历史轨道变化 · 2026-10-05 至 12-04",
            intro="拖动旋转、滚轮缩放。大点是相邻区段前后 TLE 最接近时的位置，小菱形是换用前后三组根数得到的九个候选。曲线是各事件附近一圈的地固轨迹，各事件发生在不同时刻。",
            thead="<tr><th>区段</th><th>代表解 UTC</th><th>地理纬度 / 经度</th><th>高度 km</th><th>等效沿轨 Δv (m/s)</th><th>九组时间跨度 (min)</th></tr>",
            foot="按共同历元三维位置差 ≥5 km 筛选，相邻越限更新合并。两段轨道位置最接近只提供条件估计。等效顺行速度增量假设一次近圆、纯切向冲量，由传播到共同候选时刻的平均半长轴差换算。位置散布和等效速度范围反映换根数的敏感性。",
            cite='轨道目录信源：<a href="https://www.space-track.org/" rel="noopener">Space-Track.org</a>（NORAD 68405 / SHIYAN-33 GP·TLE）。',
        ),
        "globe.en.html": dict(
            lang="en",
            other="globe.html",
            switch='<nav class="lang"><a href="globe.html">中文</a> · <strong>English</strong></nav>',
            title="SHIYAN-33 · historical orbit changes",
            h2="SHIYAN-33 historical orbit changes · 2026-10-05 to 12-04",
            intro="Drag to rotate, scroll to zoom. Large markers are closest approaches of bounding TLEs; diamonds are nine sensitivity pairs. Curves are one Earth-fixed revolution near each event (different epochs).",
            thead="<tr><th>Event</th><th>Representative UTC</th><th>Lat / Lon</th><th>Height km</th><th>Equiv. along-track Δv (m/s)</th><th>Nine-pair span (min)</th></tr>",
            foot="Events are merged adjacent updates with shared-epoch 3-D position difference ≥5 km. Closest approach only conditions the estimate. Equivalent prograde Δv assumes one near-circular tangential impulse from mean semi-major-axis difference at the candidate epoch. Scatter reflects TLE-pair sensitivity.",
            cite='Orbit catalogue source: <a href="https://www.space-track.org/" rel="noopener">Space-Track.org</a> (NORAD 68405 / SHIYAN-33 GP·TLE).',
        ),
    }
    style = (
        "body{font:16px system-ui;margin:24px;color:#213647}"
        "th,td{padding:8px;text-align:left;border-bottom:1px solid #ddd}p{max-width:1000px}"
        ".lang{margin:0 0 12px;font-size:14px}.lang a{color:#1a5f8f}"
        ".cite{margin-top:16px;font-size:13px;color:#5a6b78}"
    )
    for name, t in pages.items():
        (OUT / name).write_text(
            f"<!doctype html><html lang=\"{t['lang']}\"><meta charset=utf-8>"
            f"<title>{t['title']}</title><style>{style}</style>"
            f"{t['switch']}<h2>{t['h2']}</h2><p>{t['intro']}</p>"
            f"{plot_html}<table>{t['thead']}{rows_html}</table><p>{t['foot']}</p>"
            f"<p class=\"cite\">{t['cite']}</p></html>",
            encoding="utf-8",
        )
        print("wrote", OUT / name)
    print("wrote", OUT / "globe.png")


if __name__ == "__main__":
    main()
