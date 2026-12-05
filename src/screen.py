"""初筛与事件筛选：相邻 TLE 共同历元位置差 → pairs / events / sensitivity。

输入：../sy33.csv
输出：../data/pairs.csv, events.csv, sensitivity.csv

坐标系：SGP4 状态在 TEME 下比较；事件代表位置另见 globe_viz（ITRS）。
"""
from __future__ import annotations

import csv
import hashlib
from datetime import timedelta
from pathlib import Path

import numpy as np
from astropy.time import Time
from astropy.utils import iers
from scipy.optimize import minimize_scalar
from sgp4.api import Satrec
from sgp4.conveniences import sat_epoch_datetime

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
CATALOG = ROOT / "sy33.csv"
SHA_FILE = ROOT / "source.sha256"
THRESH_KM = 5.0


def read_csv(path: Path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write_csv(path: Path, items):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(items[0].keys()))
        w.writeheader()
        w.writerows(items)


def main():
    expected = SHA_FILE.read_text(encoding="utf-8").split()[0].strip().lower()
    digest = hashlib.sha256(CATALOG.read_bytes()).hexdigest()
    assert digest == expected, f"sy33.csv sha256 mismatch: {digest}"

    rows = sorted(read_csv(CATALOG), key=lambda r: r["EPOCH"])
    assert len({r["EPOCH"] for r in rows}) == len(rows)
    assert all(r["NORAD_CAT_ID"] == "68405" and r["OBJECT_ID"] == "2026-064A" for r in rows)
    assert all(r["REF_FRAME"] == "TEME" for r in rows)

    sats = [Satrec.twoline2rv(r["TLE_LINE1"], r["TLE_LINE2"]) for r in rows]
    epochs = [sat_epoch_datetime(s) for s in sats]
    base = epochs[0]
    sec = np.array([(t - base).total_seconds() for t in epochs])

    def stamp(t):
        return (base + timedelta(seconds=float(t))).strftime("%Y-%m-%d %H:%M:%S")

    def states(idx, ts):
        s = sats[idx]
        times = np.atleast_1d(ts)
        err, r, v = s.sgp4_array(
            np.full(times.shape, s.jdsatepoch),
            s.jdsatepochF + (times - sec[idx]) / 86400,
        )
        assert not np.any(err)
        return r, v

    def mean_a(idx, t):
        s = sats[idx]
        err, _, _ = s.sgp4(s.jdsatepoch, s.jdsatepochF + (t - sec[idx]) / 86400)
        assert not err
        return s.am * s.radiusearthkm

    # --- 初筛：相邻目录更新在共同历元的三维位置差 ---
    diff = []
    for j in range(1, len(rows)):
        t = sec[j]
        dist = float(np.linalg.norm(states(j - 1, t)[0] - states(j, t)[0]))
        da = 1000 * (mean_a(j, t) - mean_a(j - 1, t))
        diff.append(
            dict(
                index=j,
                old_epoch=stamp(sec[j - 1]),
                new_epoch=stamp(t),
                km=dist,
                da_m=da,
                old_gp=rows[j - 1]["GP_ID"],
                new_gp=rows[j]["GP_ID"],
            )
        )
    write_csv(DATA / "pairs.csv", diff)

    # 探索性筛选，非统计机动检测器：位置差 ≥ 阈值，相邻越限合并为事件。
    groups = []
    for item in diff:
        j = item["index"]
        if item["km"] < THRESH_KM:
            continue
        if groups and j == groups[-1][-1] + 1:
            groups[-1].append(j)
        else:
            groups.append([j])

    # IERS 仅用于后续 globe/deltav；此处事件时刻仍可用 SGP4 TEME。
    # 为与原 pipeline 一致，在筛选阶段就准备 IERS 覆盖期检查。
    iers.conf.auto_download = False
    iers.conf.iers_degraded_accuracy = "error"
    tab = iers.IERS_A.open(iers.IERS_A_FILE)
    iers.earth_orientation_table.set(tab)
    leaps = iers.LeapSeconds.open(iers.IERS_LEAP_SECOND_FILE)
    assert (
        tab["MJD"][0].value
        <= Time(epochs[0]).mjd
        <= Time(epochs[-1]).mjd
        <= min(tab["MJD"][-1].value, leaps.expires.mjd)
    )

    from astropy import units as u
    from astropy.coordinates import CartesianRepresentation, EarthLocation, ITRS, TEME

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

    events, sensitivity = [], []
    for n, group in enumerate(groups, 1):
        i, j = group[0] - 1, group[-1]
        left, right = sec[i], sec[j]
        times, dvs = [], []
        representative = None
        for p in range(i - 2, i + 1):
            for q in range(j, j + 3):
                residual, t = closest(p, q, left, right)
                a, b = mean_a(p, t), mean_a(q, t)
                dv = 1000 * np.sqrt(sats[p].mu / a) * (b - a) / (2 * a)
                xyz, lon, lat, h = fixed(p, t)
                times.append(t)
                dvs.append(dv)
                sensitivity.append(
                    dict(
                        event=n,
                        early_GP=rows[p]["GP_ID"],
                        late_GP=rows[q]["GP_ID"],
                        time_utc=stamp(t),
                        lon_deg=lon[0],
                        lat_deg=lat[0],
                        height_km=h[0],
                        miss_km=residual,
                        dv_T_equiv_m_s=dv,
                        at_window_edge=min(t - left, right - t) < 1,
                    )
                )
                if p == i and q == j:
                    representative = (t, lon[0], lat[0], h[0], dv, residual, b - a)
        t, lon, lat, h, dv, res, da = representative
        events.append(
            dict(
                event=n,
                first_epoch=stamp(left),
                last_epoch=stamp(right),
                closest_utc=stamp(t),
                lat_deg=lat,
                lon_deg=lon,
                height_km=h,
                residual_km=res,
                delta_a_m=da * 1000,
                delta_v_T_m_s=dv,
                time_min=stamp(min(times)),
                time_max=stamp(max(times)),
                spread_min=(max(times) - min(times)) / 60,
                edge_count=sum(r["at_window_edge"] for r in sensitivity if r["event"] == n),
                dv_min=min(dvs),
                dv_max=max(dvs),
                peak_km=max(diff[k - 1]["km"] for k in group),
            )
        )

    write_csv(DATA / "events.csv", events)
    write_csv(DATA / "sensitivity.csv", sensitivity)
    print("pairs", len(diff), "events", len(events))
    print("median/p95/p99 km", np.percentile([r["km"] for r in diff], [50, 95, 99]))
    for e in events:
        print(
            f"E{e['event']} {e['closest_utc']} UTC  "
            f"equiv ΔvT={e['delta_v_T_m_s']:+.3f} m/s  peak={e['peak_km']:.1f} km"
        )


if __name__ == "__main__":
    main()
