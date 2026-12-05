# SHIYAN-33 orbit discontinuity visualization — User guide

**Language / 语言：** [中文](README.md) · **English**

This package contains screening products for the SHIYAN-33 (NORAD 68405) historical TLE/GP catalogue and two offline interactive pages:

1. **Globe** [`../output/globe.en.html`](../output/globe.en.html) — Earth-fixed arcs and representative points for four discontinuities  
2. **Four-panel Δv** [`../output/deltav.en.html`](../output/deltav.en.html) — per-event timeline, Δv arrow, and RTN  

Chinese pages: [`globe.html`](../output/globe.html), [`deltav.html`](../output/deltav.html). Chinese manual: [`README.md`](README.md).

---

## 1. Package layout

```
cursor/
├── README.md                # Language switch hub (GitHub landing)
├── sy33.csv                 # Space-Track GP/TLE catalogue (input)
├── source.sha256            # SHA-256 of sy33.csv
├── data/                    # Screening intermediates (CSV)
│   ├── pairs.csv
│   ├── events.csv
│   ├── sensitivity.csv
│   └── deltav_components.csv
├── src/                     # Pipeline scripts
│   ├── screen.py
│   ├── globe_viz.py         # → globe.html / globe.en.html / globe.png
│   ├── deltav_viz.py        # → deltav.html / deltav.en.html
│   ├── run_all.py
│   └── requirements.txt
├── output/
│   ├── globe.html / globe.en.html
│   ├── globe.png
│   └── deltav.html / deltav.en.html
└── docs/
    ├── README.md / README.en.md
    ├── figure/              # SHIYAN-33 satellite photos
    └── images/              # UI screenshots
```

All scripts use paths relative to the package root.

---

## 2. Data sources and citation

### 2.1 Orbit catalogue (GP / TLE)

`sy33.csv` is a Space-Track export of SHIYAN-33 (NORAD 68405 / 2026-064A) GP/TLE element sets used by the screening and visualization pipeline.

| Item | Detail |
|------|--------|
| Source | [Space-Track.org](https://www.space-track.org/) |
| Product | OMM / TLE (`REF_FRAME=TEME`, SGP4) |
| Local file | `sy33.csv` (checksum in `source.sha256`) |
| Suggested citation | Space-Track, *General Perturbation element sets for NORAD Catalog Number 68405 (SHIYAN-33)*, retrieved from https://www.space-track.org/ |

Use and redistribution must follow the Space-Track user agreement and data terms. This repository is for research reproduction and offline visualization examples only.

### 2.2 Satellite optical imagery

In-orbit optical images (labeled in-figure as SHIYAN-33 satellite imagery).

**Credit:** [https://x.com/Reuters](https://x.com/Reuters) (Reuters; Vantor watermark also appears in-frame)

![SHIYAN-33 satellite image · view A](figure/sy33-satellite-01.jpg)

*Fig. 1 · SHIYAN-33 satellite image (view A). Source: [Reuters @ X](https://x.com/Reuters)*

![SHIYAN-33 satellite image · view B](figure/sy33-satellite-02.jpg)

*Fig. 2 · SHIYAN-33 satellite image (view B). Source: [Reuters @ X](https://x.com/Reuters)*

![SHIYAN-33 satellite image · view A (archive)](figure/sy33-satellite-03.jpg)

*Fig. 3 · Same frame as Fig. 1 (archive). Source: [Reuters @ X](https://x.com/Reuters)*

---

## 3. View the visualizations (fastest)

HTML embeds Plotly — no network and no server required:

1. Open in Chrome / Edge / Firefox:  
   - [`../output/globe.en.html`](../output/globe.en.html)  
   - [`../output/deltav.en.html`](../output/deltav.en.html)  
2. Drag to rotate, scroll to zoom.  
3. Use the **中文 | English** links at the top of each page to switch language.

```powershell
# From the cursor/ package root
Start-Process .\output\globe.en.html
Start-Process .\output\deltav.en.html
```

---

## 4. UI notes and screenshots

### 4.1 Globe `globe.en.html`

![3D globe with four event markers](images/globe-3d.png)

- Colored curves: one Earth-fixed revolution near each event (E1–E4)  
- Large markers: representative solutions; diamonds: nine sensitivity candidates  
- Table: epoch, lat/lon/height, equivalent along-track Δv  

Orthographic summary (`globe.png`):

![Four-event orthographic panels](images/globe-orthographic.png)

### 4.2 Four-panel Δv `deltav.en.html`

![Four-panel Δv UI](images/deltav-grid.png)

| Control | Role |
|---------|------|
| **Solution** dropdown | Nine sensitivity pairs; default “Representative · keyframe” |
| Early / late TLE | Which ephemeris draws the track |
| Earth / Near | Global vs satellite close-up |
| **Δv** | Toggle orange Δv arrow |
| **RTN** | Toggle R/T/N axes and projections (needs Δv on) |
| Timeline | ±5 min about the keyframe; “Keyframe 0s” resets |
| Play | Auto-advance along the timeline |
| Sync relative time | Link all four panels’ sliders |

---

## 5. Rebuild from scratch

```bash
cd src
pip install -r requirements.txt
python run_all.py
```

Or step by step:

```bash
python screen.py
python globe_viz.py    # Chinese + English HTML
python deltav_viz.py   # Chinese + English HTML
```

Replace `sy33.csv`, update `source.sha256`, then re-run if you change the catalogue.

---

## 6. Coordinates (short)

| Item | Value |
|------|--------|
| Object | SHIYAN-33 / NORAD 68405 / 2026-064A |
| Input | `sy33.csv` (TEME / SGP4; source [Space-Track](https://www.space-track.org/)) |
| Screen | Adjacent GP TEME position difference ≥ 5 km at shared epoch |
| Equivalent along-track Δv | Near-circular tangential estimate from Δa |
| Vector Δv | `v(late)−v(early)` in TEME; RTN: `R=r̂`, `N=ĥ`, `T=N×R` |
| Globe plot | ITRS; free-vector directions use pure TEME→ITRS rotation (no ω×r) |
| Display time | Beijing = UTC+8 on Chinese pages; English pages also show Beijing time |

Catalogue discontinuities are not calibrated thruster burns; position residuals are usually nonzero.
