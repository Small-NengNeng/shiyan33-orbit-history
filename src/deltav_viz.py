"""四宫格：各突变事件独立时间轴 + 可选 Δv，代表解为关键帧。

输入：../sy33.csv、../data/events.csv、../data/sensitivity.csv
输出：../output/deltav.html、../data/deltav_components.csv

每格：±5 min 地固轨迹（1 s）、下拉选九组解（代表解=关键帧）、
开关显示 TEME→ITRS 纯旋转后的速度差箭头与 RTN。
"""
from __future__ import annotations

import csv
import hashlib
import json
from datetime import timedelta
from pathlib import Path

import numpy as np
import pyogrio
from astropy import units as u
from astropy.coordinates import CartesianRepresentation, EarthLocation, ITRS, TEME
from astropy.time import Time
from astropy.utils import iers
from cartopy.io.shapereader import Reader, natural_earth
from plotly.offline import get_plotlyjs
from sgp4.api import Satrec
from shapely import contains_xy, unary_union

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
OUT = ROOT / "output"
CATALOG = ROOT / "sy33.csv"
SHA_FILE = ROOT / "source.sha256"
HALF = 300  # seconds around keyframe
ARROW_LEN = 450.0
AXIS_LEN = 280.0


def read_csv(path: Path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write_csv(path: Path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def unit(v: np.ndarray) -> np.ndarray:
    n = np.linalg.norm(v)
    if n == 0:
        raise ValueError("zero vector")
    return v / n


def rtn_basis(r_km, v_kms):
    r_hat = unit(r_km)
    n_hat = unit(np.cross(r_km, v_kms))
    t_hat = unit(np.cross(n_hat, r_hat))
    return r_hat, t_hat, n_hat


def vnc_basis(r_km, v_kms):
    v_hat = unit(v_kms)
    n_hat = unit(np.cross(r_km, v_kms))
    c_hat = unit(np.cross(v_hat, n_hat))
    return v_hat, n_hat, c_hat


def rotate_teme_dir_to_itrs(r_teme_km, vec_teme, t: Time) -> np.ndarray:
    eps = 1.0
    p0 = (
        TEME(CartesianRepresentation(r_teme_km * u.km), obstime=t)
        .transform_to(ITRS(obstime=t))
        .cartesian.xyz.to_value(u.km)
    )
    p1 = (
        TEME(CartesianRepresentation((r_teme_km + eps * vec_teme) * u.km), obstime=t)
        .transform_to(ITRS(obstime=t))
        .cartesian.xyz.to_value(u.km)
    )
    return (p1 - p0) / eps


def state_teme(tle1, tle2, t: Time):
    sat = Satrec.twoline2rv(tle1, tle2)
    err, pos, vel = sat.sgp4(t.jd1, t.jd2)
    if err:
        raise RuntimeError(err)
    return np.asarray(pos, float), np.asarray(vel, float)


def path_itrs(tle1, tle2, times: Time) -> np.ndarray:
    sat = Satrec.twoline2rv(tle1, tle2)
    err, pos, _ = sat.sgp4_array(times.jd1, times.jd2)
    if np.any(err):
        raise RuntimeError(int(err.max()))
    return (
        TEME(CartesianRepresentation(pos.T * u.km), obstime=times)
        .transform_to(ITRS(obstime=times))
        .cartesian.xyz.to_value(u.km)
        .T
    )


def surface(lon, lat):
    l, p = np.radians(lon), np.radians(lat)
    a, e2 = 6378.137, 0.00669437999014
    n = a / np.sqrt(1 - e2 * np.sin(p) ** 2)
    return n * np.cos(p) * np.cos(l), n * np.cos(p) * np.sin(l), n * (1 - e2) * np.sin(p)


def grid(lon, lat, mask=None, scale=1.0):
    coords = surface(lon, lat)
    if mask is None:
        return [np.asarray(v * scale).round(3).tolist() for v in coords]
    return [np.where(mask, (v * scale).round(3).astype(object), None).tolist() for v in coords]


def arrow_mesh(origin, direction, length_km, color):
    d = unit(direction)
    tip = origin + length_km * d
    helper = np.array([0.0, 0.0, 1.0]) if abs(d[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    side = unit(np.cross(d, helper))
    up = np.cross(d, side)
    n = 10
    shaft_end = origin + 0.72 * length_km * d
    verts = [origin.tolist(), tip.tolist(), shaft_end.tolist()]
    i_idx, j_idx, k_idx = [], [], []
    for m in range(n):
        ang = 2 * np.pi * m / n
        ring = shaft_end + 0.18 * length_km * (np.cos(ang) * side + np.sin(ang) * up)
        verts.append(ring.tolist())
        i_idx.append(1)
        j_idx.append(3 + m)
        k_idx.append(3 + (m + 1) % n)
    return {
        "type": "mesh3d",
        "x": [v[0] for v in verts],
        "y": [v[1] for v in verts],
        "z": [v[2] for v in verts],
        "i": i_idx,
        "j": j_idx,
        "k": k_idx,
        "color": color,
        "opacity": 0.95,
        "flatshading": True,
        "lighting": {"ambient": 1, "diffuse": 0, "specular": 0},
        "hoverinfo": "skip",
        "showlegend": False,
    }


def main():
    expected = SHA_FILE.read_text(encoding="utf-8").split()[0].strip().lower()
    assert hashlib.sha256(CATALOG.read_bytes()).hexdigest() == expected

    catalog = {r["GP_ID"]: r for r in read_csv(CATALOG)}
    events = {r["event"]: r for r in read_csv(DATA / "events.csv")}
    sensitivity = read_csv(DATA / "sensitivity.csv")

    iers.conf.auto_download = False
    iers.conf.iers_degraded_accuracy = "error"
    tab = iers.IERS_A.open(iers.IERS_A_FILE)
    iers.earth_orientation_table.set(tab)

    rows_out = []
    scene_events = {}

    for eid in sorted(events, key=int):
        e = events[eid]
        pairs = [r for r in sensitivity if r["event"] == eid]
        assert len(pairs) == 9
        items = []
        for idx, pair in enumerate(pairs, 1):
            early, late = catalog[pair["early_GP"]], catalog[pair["late_GP"]]
            # 该组自身最接近时刻为关键帧中心；代表解与 events.csv 对齐
            center = Time(pair["time_utc"], scale="utc")
            is_rep = (
                abs(float(pair["lon_deg"]) - float(e["lon_deg"])) < 1e-9
                and pair["time_utc"] == e["closest_utc"]
            )
            times = center + np.arange(-HALF, HALF + 1) * u.s
            path0 = path_itrs(early["TLE_LINE1"], early["TLE_LINE2"], times)
            path1 = path_itrs(late["TLE_LINE1"], late["TLE_LINE2"], times)
            assert np.isfinite(path0).all() and np.isfinite(path1).all()

            r0, v0 = state_teme(early["TLE_LINE1"], early["TLE_LINE2"], center)
            r1, v1 = state_teme(late["TLE_LINE1"], late["TLE_LINE2"], center)
            dv = (v1 - v0) * 1000.0
            mag = float(np.linalg.norm(dv))
            miss = float(np.linalg.norm(r1 - r0) * 1000)
            r_hat, t_hat, n_hat = rtn_basis(r0, v0)
            v_hat, n2, c_hat = vnc_basis(r0, v0)
            rtn = dict(R=float(dv @ r_hat), T=float(dv @ t_hat), N=float(dv @ n_hat))
            vnc = dict(V=float(dv @ v_hat), N=float(dv @ n2), C=float(dv @ c_hat))

            origin = path0[HALF]
            # 复核：path 中心与 TEME→ITRS 位置一致
            xyz_check = (
                TEME(CartesianRepresentation(r0 * u.km), obstime=center)
                .transform_to(ITRS(obstime=center))
                .cartesian.xyz.to_value(u.km)
            )
            assert np.allclose(origin, xyz_check, atol=0.05)

            dv_itrs = rotate_teme_dir_to_itrs(r0, dv / 1000.0, center)
            r_i = unit(rotate_teme_dir_to_itrs(r0, r_hat, center))
            t_i = unit(rotate_teme_dir_to_itrs(r0, t_hat, center))
            n_i = unit(rotate_teme_dir_to_itrs(r0, n_hat, center))
            d_i = unit(dv_itrs)
            tip = origin + ARROW_LEN * d_i
            tip_R = origin + ARROW_LEN * (rtn["R"] / mag) * r_i
            tip_T = origin + ARROW_LEN * (rtn["T"] / mag) * t_i
            tip_N = origin + ARROW_LEN * (rtn["N"] / mag) * n_i
            ang = {
                "R": float(np.degrees(np.arccos(np.clip(d_i @ r_i, -1, 1)))),
                "T": float(np.degrees(np.arccos(np.clip(d_i @ t_i, -1, 1)))),
                "N": float(np.degrees(np.arccos(np.clip(d_i @ n_i, -1, 1)))),
            }
            lonlat = EarthLocation.from_geocentric(*origin, unit=u.km).to_geodetic()
            beijing = (center.utc.datetime + timedelta(hours=8)).strftime("%Y-%m-%d %H:%M:%S")

            if is_rep:
                rows_out.append(
                    dict(
                        event=eid,
                        early_GP=pair["early_GP"],
                        late_GP=pair["late_GP"],
                        time_utc=pair["time_utc"],
                        beijing_time=beijing,
                        miss_m=miss,
                        dv_mag_m_s=mag,
                        dv_R_m_s=rtn["R"],
                        dv_T_m_s=rtn["T"],
                        dv_N_m_s=rtn["N"],
                        dv_V_m_s=vnc["V"],
                        dv_VNC_N_m_s=vnc["N"],
                        dv_C_m_s=vnc["C"],
                        equiv_along_track_m_s=float(e["delta_v_T_m_s"]),
                        ang_R_deg=ang["R"],
                        ang_T_deg=ang["T"],
                        ang_N_deg=ang["N"],
                        lat_deg=float(lonlat.lat.deg),
                        lon_deg=float(lonlat.lon.deg),
                        height_km=float(lonlat.height.to_value(u.km)),
                    )
                )

            items.append(
                dict(
                    pair=idx,
                    representative=bool(is_rep),
                    ids=[pair["early_GP"], pair["late_GP"]],
                    time_utc=pair["time_utc"],
                    beijing=beijing,
                    keyframe=HALF,
                    paths=[path0.round(4).tolist(), path1.round(4).tolist()],
                    origin=origin.round(4).tolist(),
                    tip=tip.round(4).tolist(),
                    axes=dict(
                        R0=origin.round(4).tolist(),
                        R=(origin + AXIS_LEN * r_i).round(4).tolist(),
                        T=(origin + AXIS_LEN * t_i).round(4).tolist(),
                        N=(origin + AXIS_LEN * n_i).round(4).tolist(),
                    ),
                    proj=dict(
                        R=tip_R.round(4).tolist(),
                        T=tip_T.round(4).tolist(),
                        N=tip_N.round(4).tolist(),
                    ),
                    arrow_mesh=arrow_mesh(origin, d_i, ARROW_LEN, "#ff7a45"),
                    numbers=dict(
                        miss_m=round(miss, 2),
                        dv_mag=round(mag, 4),
                        RTN={k: round(v, 4) for k, v in rtn.items()},
                        VNC={k: round(v, 4) for k, v in vnc.items()},
                        angles_deg={k: round(v, 2) for k, v in ang.items()},
                        equiv_T=round(float(pair["dv_T_equiv_m_s"]), 4),
                        lat=round(float(lonlat.lat.deg), 3),
                        lon=round(float(lonlat.lon.deg), 3),
                        h_km=round(float(lonlat.height.to_value(u.km)), 2),
                    ),
                )
            )

        if not any(it["representative"] for it in items):
            # 回退：与 events 代表时刻相同且残差最小
            cands = [i for i, p in enumerate(pairs) if p["time_utc"] == e["closest_utc"]]
            best = min(cands, key=lambda i: float(pairs[i]["miss_km"]))
            items[best]["representative"] = True
        assert sum(it["representative"] for it in items) == 1

        day = e["closest_utc"][5:10]
        scene_events[eid] = dict(
            label=f"E{eid} · {day}",
            closest_utc=e["closest_utc"],
            first_epoch=e["first_epoch"],
            last_epoch=e["last_epoch"],
            equiv_along_track_m_s=float(e["delta_v_T_m_s"]),
            pairs=items,
        )

    write_csv(DATA / "deltav_components.csv", rows_out)

    earth = grid(*np.meshgrid(np.arange(-180, 181, 4), np.arange(-90, 91, 3)))
    countries = Path(pyogrio.__file__).parent / "tests/fixtures/naturalearth_lowres/naturalearth_lowres.shp"
    china = unary_union(
        [r.geometry for r in Reader(str(countries)).records() if r.attributes["iso_a3"] in ("CHN", "TWN")]
    )
    west, south, east, north = china.bounds
    clon, clat = np.meshgrid(
        np.arange(min(73, west) - 0.25, max(136, east) + 0.5, 0.35),
        np.arange(min(17, south) - 0.25, max(55, north) + 0.5, 0.35),
    )
    china_grid = grid(clon, clat, contains_xy(china, clon, clat), scale=1.0006)
    coast = Path(natural_earth(resolution="110m", category="physical", name="coastline"))
    edges = [[], [], []]
    for obj in Reader(str(coast)).geometries():
        for line in getattr(obj, "geoms", [obj]):
            for axis, values in zip(edges, surface(*np.asarray(line.coords).T)):
                axis.extend((np.asarray(values) * 1.0006).round(3).tolist() + [None])

    payload = dict(
        half=HALF,
        earth=earth,
        china=china_grid,
        coast=edges,
        events=scene_events,
    )
    OUT.mkdir(parents=True, exist_ok=True)
    scene_json = json.dumps(payload, separators=(",", ":"), ensure_ascii=False, allow_nan=False)
    plotly_js = get_plotlyjs()
    locales = {
        "deltav.html": dict(
            lang="zh-CN",
            nav='<nav class="lang"><strong>中文</strong> · <a href="deltav.en.html">English</a></nav>',
            title="SHIYAN-33 · 四宫格 Δv",
            h1="SHIYAN-33 · 四宫格突变 Δv",
            sub="每个宫格对应一次目录不连续事件。时间轴以<strong>代表解 / 关键帧</strong>（相对 0 秒）为中心，±5 分钟查看卫星地固位置。可开关速度差箭头与 RTN；下拉可切换九组敏感性解。",
            sync="同步四格相对时间",
            note="Δv = SGP4(后)−SGP4(前)，TEME；箭头经纯旋转画在 ITRS。关键帧=该组前后根数最接近时刻（代表解与 events 一致）。轨迹采样 1 秒。轨道目录信源：<a href=\"https://www.space-track.org/\" rel=\"noopener\">Space-Track.org</a>（NORAD 68405 / SHIYAN-33 GP·TLE）。",
            ui=dict(
                keyframeTitle="关键帧",
                sol="解",
                early="前根数",
                late="后根数",
                earth="地球",
                near="近景",
                dv="速度差",
                rtn="RTN",
                play="播放",
                pause="暂停",
                zero="关键帧 0s",
                rep="代表解 · 关键帧",
                solN="解",
                beijing="北京",
                equiv="等效ΔvT",
                residual="残差",
                position="位置",
                infoPrefix="北京时间 ",
                infoRel="  ·  相对关键帧 ",
                infoAt="  ← 关键帧",
                kfMark="关键帧",
            ),
        ),
        "deltav.en.html": dict(
            lang="en",
            nav='<nav class="lang"><a href="deltav.html">中文</a> · <strong>English</strong></nav>',
            title="SHIYAN-33 · four-panel Δv",
            h1="SHIYAN-33 · four-panel discontinuity Δv",
            sub="Each panel is one catalogue discontinuity. The timeline is centered on the <strong>representative / keyframe</strong> (relative 0 s), ±5 minutes of Earth-fixed motion. Toggle the Δv arrow and RTN; the dropdown switches the nine sensitivity pairs.",
            sync="Sync relative time across panels",
            note="Δv = SGP4(late)−SGP4(early) in TEME; the arrow is drawn in ITRS via pure rotation. Keyframe = closest approach of that pair (representative matches events.csv). Track step = 1 s. Orbit catalogue source: <a href=\"https://www.space-track.org/\" rel=\"noopener\">Space-Track.org</a> (NORAD 68405 / SHIYAN-33 GP·TLE).",
            ui=dict(
                keyframeTitle="keyframe",
                sol="Solution",
                early="Early TLE",
                late="Late TLE",
                earth="Earth",
                near="Near",
                dv="Δv",
                rtn="RTN",
                play="Play",
                pause="Pause",
                zero="Keyframe 0s",
                rep="Representative · keyframe",
                solN="Pair",
                beijing="Beijing",
                equiv="Equiv. ΔvT",
                residual="Residual",
                position="Position",
                infoPrefix="Beijing ",
                infoRel="  ·  relative keyframe ",
                infoAt="  ← keyframe",
                kfMark="KF",
            ),
        ),
    }
    for name, loc in locales.items():
        html = (
            TEMPLATE.replace("LANG_ATTR", loc["lang"])
            .replace("LANG_NAV", loc["nav"])
            .replace("PAGE_TITLE", loc["title"])
            .replace("PAGE_H1", loc["h1"])
            .replace("PAGE_SUB", loc["sub"])
            .replace("SYNC_LABEL", loc["sync"])
            .replace("PAGE_NOTE", loc["note"])
            .replace("UI_JSON", json.dumps(loc["ui"], ensure_ascii=False, separators=(",", ":")))
            .replace("PLOTLY_BUNDLE", plotly_js)
            .replace("SCENE_DATA", scene_json)
        )
        dest = OUT / name
        dest.write_text(html, encoding="utf-8")
        print("wrote", dest, "bytes", dest.stat().st_size)
    for r in rows_out:
        print(f"E{r['event']} |Δv|={r['dv_mag_m_s']:.3f} RTN=({r['dv_R_m_s']:+.3f},{r['dv_T_m_s']:+.3f},{r['dv_N_m_s']:+.3f})")


TEMPLATE = r"""<!doctype html>
<html lang="LANG_ATTR">
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>PAGE_TITLE</title>
<style>
*{box-sizing:border-box}
body{margin:0;background:#102337;color:#eef6fa;font:14px/1.45 system-ui,sans-serif}
main{max-width:1680px;margin:auto;padding:14px}
h1{font-size:20px;margin:0 0 4px}
.sub{color:#b7cdd8;margin:0 0 12px;max-width:1100px}
#panels{display:grid;grid-template-columns:1fr 1fr;gap:12px}
@media(max-width:980px){#panels{grid-template-columns:1fr}}
section{background:#19324b;border-radius:8px;padding:10px;min-width:0}
h2{font-size:16px;margin:0 0 6px;color:#d7ebf3}
.map{height:clamp(280px,38vh,520px)}
.tools,.bar{display:flex;flex-wrap:wrap;gap:6px;align-items:center;margin:6px 0}
.bar input[type=range]{flex:1;min-width:120px}
select,button{font:inherit;color:#173146;background:#eaf4f7;border:0;border-radius:5px;padding:4px 8px;cursor:pointer}
button[aria-pressed=true]{background:#8de2db}
button:focus-visible,select:focus-visible,input:focus-visible{outline:2px solid #dfb351}
label.check{display:inline-flex;align-items:center;gap:4px;color:#c6d9df;font-size:13px}
.info{font-variant-numeric:tabular-nums;color:#b9eae7;font-size:13px}
.nums{margin-top:6px;display:grid;grid-template-columns:1fr 1fr;gap:2px 10px;font-variant-numeric:tabular-nums;font-size:12px;color:#c5d8e2}
.nums b{color:#9fb8c6;font-weight:500}
.note{margin-top:12px;color:#9db4c1;font-size:12px}
.top{display:flex;flex-wrap:wrap;gap:12px;align-items:center;margin-bottom:8px}
.lang{margin:0 0 10px;font-size:14px;color:#c6d9df}.lang a{color:#8de2db}
</style>
<script>PLOTLY_BUNDLE</script>
<main>
  LANG_NAV
  <h1>PAGE_H1</h1>
  <p class="sub">PAGE_SUB</p>
  <div class="top">
    <label class="check"><input id="sync" type="checkbox"> SYNC_LABEL</label>
  </div>
  <div id="panels"></div>
  <p class="note">PAGE_NOTE</p>
</main>
<script>
const D = SCENE_DATA;
const UI = UI_JSON;
const HALF = D.half;
const plots = [];
const linked = document.getElementById('sync');

function tr(type, coords, style){
  return {type, x:coords[0], y:coords[1], z:coords[2], showscale:false, showlegend:false, hoverinfo:'skip', ...style};
}
function cols(pts){ return [0,1,2].map(k => pts.map(p => p[k])); }
function hull(x, color){ return tr('surface', x, {colorscale:[[0,color],[1,color]], connectgaps:false}); }
function unit(p){ const n=Math.hypot(...p); return p.map(x=>x/n); }
function line(a,b,color,width=5){ return tr('scatter3d', cols([a,b]), {mode:'lines', line:{color,width}}); }
function dash(a,b,color,width=4){ return tr('scatter3d', cols([a,b]), {mode:'lines', line:{color,width,dash:'dash'}}); }
function fmt(x,n=3){ return Number(x).toFixed(n); }
function clock(beijing, idx){
  const base = Date.parse(beijing.replace(' ','T')+'+08:00');
  return new Date(base + (idx-HALF)*1000).toISOString().slice(11,19);
}

for (const eid of Object.keys(D.events).sort((a,b)=>+a-+b)){
  const ev = D.events[eid];
  const section = document.createElement('section');
  document.getElementById('panels').append(section);
  section.innerHTML = `
    <h2>${ev.label} · ${UI.keyframeTitle} ${ev.closest_utc.slice(11,16)} UTC</h2>
    <div class="tools">
      <label>${UI.sol} <select class="pair"></select></label>
      <select class="version" aria-label="TLE"><option value="0">${UI.early}</option><option value="1">${UI.late}</option></select>
      <button type="button" class="earth" aria-pressed="true">${UI.earth}</button>
      <button type="button" class="near" aria-pressed="false">${UI.near}</button>
      <label class="check"><input class="dv" type="checkbox" checked> ${UI.dv}</label>
      <label class="check"><input class="axes" type="checkbox" checked> ${UI.rtn}</label>
    </div>
    <div class="map"></div>
    <div class="bar">
      <button type="button" class="play">${UI.play}</button>
      <input class="slider" type="range" min="0" max="${2*HALF}" value="${HALF}" aria-label="timeline">
      <button type="button" class="zero">${UI.zero}</button>
    </div>
    <div class="info"></div>
    <div class="nums"></div>`;

  const el = s => section.querySelector(s);
  const pair = el('.pair'), version = el('.version'), graph = el('.map'), slide = el('.slider');
  const dvBox = el('.dv'), axesBox = el('.axes');
  ev.pairs.forEach((p,i)=>{
    const tag = p.representative ? UI.rep : (UI.solN+' '+p.pair);
    pair.add(new Option(tag+' · '+p.beijing.slice(11), i, p.representative, p.representative));
  });

  let near=false, seq=0, resetCam=true, playing=false, busy=false, pending=false;
  const rec = () => ev.pairs[+pair.value];
  const path = () => rec().paths[+version.value];

  function nums(){
    const p = rec(), n = p.numbers;
    el('.nums').innerHTML = `
      <b>${UI.beijing}</b><span>${p.beijing}</span>
      <b>GP</b><span>${p.ids[0]} / ${p.ids[1]}</span>
      <b>|Δv|</b><span>${fmt(n.dv_mag,4)} m/s</span>
      <b>${UI.equiv}</b><span>${fmt(n.equiv_T,4)} m/s</span>
      <b>RTN</b><span>${fmt(n.RTN.R)} / ${fmt(n.RTN.T)} / ${fmt(n.RTN.N)}</span>
      <b>∠R/T/N</b><span>${fmt(n.angles_deg.R,1)}° / ${fmt(n.angles_deg.T,1)}° / ${fmt(n.angles_deg.N,1)}°</span>
      <b>${UI.residual}</b><span>${fmt(n.miss_m,1)} m</span>
      <b>${UI.position}</b><span>${fmt(n.lat,2)}°, ${fmt(n.lon,2)}°</span>`;
  }

  async function draw(){
    pending = true;
    if (busy) return;
    busy = true;
    try{
      while(pending){
        pending = false;
        const p = rec(), route = path(), s = +slide.value, pt = route[s];
        const u = unit(pt), center = near ? pt : [0,0,0], rad = near ? 1200 : 7200;
        const cam = graph._fullLayout?.scene?._scene?.getCamera?.() || graph.layout?.scene?.camera;
        const eye = near ? [1.55*u[0],1.55*u[1],1.55*u[2]] : unit(route[HALF]).map(x=>x*1.75);
        const axis = i => ({visible:false, range:[center[i]-rad, center[i]+rad], autorange:false});
        const scene = {
          aspectmode:'cube', dragmode:'orbit',
          xaxis:axis(0), yaxis:axis(1), zaxis:axis(2),
          camera: (!resetCam && cam) ? cam : {eye:{x:eye[0],y:eye[1],z:eye[2]}, up:{x:0,y:0,z:1}}
        };
        const kf = route[HALF];
        const traces = [
          hull(D.earth,'#34667d'),
          hull(D.china,'#e3b857'),
          tr('scatter3d', D.coast, {mode:'lines', line:{width:1, color:'#c6dfeb'}}),
          tr('scatter3d', cols(route), {mode:'lines', line:{color:'#e9f5fe', width:3}}),
          tr('scatter3d', cols([kf]), {mode:'markers+text', marker:{size:7, color:'#ffaa49', symbol:'diamond'},
            text:[UI.kfMark], textposition:'top center', textfont:{color:'#ffe6b0', size:11}}),
          tr('scatter3d', cols([pt]), {mode:'markers', marker:{size:6, color:'#51ecd2'}}),
        ];
        if (dvBox.checked){
          traces.push(line(p.origin, p.tip, '#ff7a45', 6));
          traces.push(p.arrow_mesh);
          if (axesBox.checked){
            const ax = p.axes;
            traces.push(line(ax.R0, ax.R, '#66d9ef', 3));
            traces.push(line(ax.R0, ax.T, '#a6e22e', 3));
            traces.push(line(ax.R0, ax.N, '#f92672', 3));
            traces.push(tr('scatter3d', cols([ax.R,ax.T,ax.N]), {mode:'text', text:['R','T','N'], textfont:{color:'#dfefff',size:11}, textposition:'middle center'}));
            const pr = p.proj;
            traces.push(dash(p.origin, pr.R, '#66d9ef', 3));
            traces.push(dash(p.origin, pr.T, '#a6e22e', 3));
            traces.push(dash(p.origin, pr.N, '#f92672', 3));
          }
        }
        resetCam = false;
        await Plotly.react(graph, traces, {
          margin:{t:2,b:2,l:0,r:0}, paper_bgcolor:'#142a40', scene, uirevision:String(seq)
        }, {responsive:true, scrollZoom:true, displaylogo:false});
        el('.earth').setAttribute('aria-pressed', !near);
        el('.near').setAttribute('aria-pressed', near);
        const rel = s - HALF;
        el('.info').textContent = UI.infoPrefix+clock(p.beijing,s)+UI.infoRel+(rel>=0?'+':'')+rel+' s'
          + (s===HALF ? UI.infoAt : '');
        nums();
      }
    } finally { busy = false; }
  }

  const set = (n) => { slide.value = n; return draw(); };
  async function move(n){
    if (linked.checked) await Promise.all(plots.map(o => o.set(n)));
    else await set(n);
  }
  const stop = () => { playing=false; el('.play').textContent=UI.play; };

  slide.oninput = () => { plots.forEach(o=>o.stop()); move(+slide.value); };
  el('.zero').onclick = () => { plots.forEach(o=>o.stop()); move(HALF); };
  el('.play').onclick = async () => {
    if (playing){ stop(); return; }
    if (linked.checked) plots.forEach(o=>o.stop());
    playing = true; el('.play').textContent=UI.pause;
    if (+slide.value === 2*HALF) await move(0);
    while (playing && +slide.value < 2*HALF){
      await move(Math.min(2*HALF, +slide.value+5));
      await new Promise(r=>setTimeout(r,80));
    }
    stop();
  };
  function zoom(v){ near=v; seq++; resetCam=true; draw(); }
  el('.earth').onclick = () => zoom(false);
  el('.near').onclick = () => zoom(true);
  pair.onchange = () => { stop(); seq++; resetCam=true; slide.value=HALF; draw(); };
  version.onchange = () => draw();
  dvBox.onchange = () => draw();
  axesBox.onchange = () => draw();

  plots.push({set, stop});
  draw();
}
</script>
</html>
"""


if __name__ == "__main__":
    main()
