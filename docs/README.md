# SHIYAN-33 轨道不连续可视化 — 使用说明书

**语言 / Language：** **中文** · [English](README.en.md)

本目录提供 SHIYAN-33（NORAD 68405）历史 TLE/GP 目录的筛选结果，以及两套可离线打开的交互页面：

1. **全球图** [`../output/globe.html`](../output/globe.html)（[English](../output/globe.en.html)）— 四次不连续事件的地固轨道与代表点  
2. **四宫格 Δv** [`../output/deltav.html`](../output/deltav.html)（[English](../output/deltav.en.html)）— 每事件独立时间轴、速度差箭头与 RTN  

GitHub 仓库首页语言入口见 [`../README.md`](../README.md)。

---

## 1. 文件夹内容

```
cursor/
├── README.md                # GitHub 语言切换入口
├── sy33.csv                 # Space-Track GP/TLE 目录（输入数据）
├── source.sha256            # sy33.csv 校验和
├── data/                    # 筛选中间结果（CSV）
│   ├── pairs.csv            # 相邻更新共同历元位置差
│   ├── events.csv           # 合并后的不连续事件（代表解）
│   ├── sensitivity.csv      # 每事件九组前后根数敏感性
│   └── deltav_components.csv# 代表点 TEME Δv 与 RTN/VNC
├── src/                     # 计算与出图脚本
│   ├── screen.py            # 初筛 + 事件筛选
│   ├── globe_viz.py         # 生成 globe.html / globe.en.html / globe.png
│   ├── deltav_viz.py        # 生成 deltav.html / deltav.en.html
│   ├── run_all.py           # 依次运行上述三步
│   └── requirements.txt
├── output/                  # 可视化成品（浏览器直接打开）
│   ├── globe.html / globe.en.html
│   ├── globe.png
│   └── deltav.html / deltav.en.html
└── docs/
    ├── README.md / README.en.md
    ├── figure/              # SHIYAN-33 卫星图像
    └── images/              # 界面截图
```

路径均为相对本包根目录；脚本不依赖本机绝对路径。

---

## 2. 数据信源与引用

### 2.1 轨道目录（GP / TLE）

本包计算所用的 `sy33.csv` 来自 **Space-Track** 公开目录服务导出的 SHIYAN-33（NORAD 68405 / 2026-064A）GP/TLE 时间序列。

| 项 | 内容 |
|---|---|
| 信源 | [Space-Track.org](https://www.space-track.org/) |
| 数据类型 | OMM / TLE（`REF_FRAME=TEME`，SGP4） |
| 本地文件 | `sy33.csv`（校验见 `source.sha256`） |
| 引用格式（建议） | Space-Track, *General Perturbation element sets for NORAD Catalog Number 68405 (SHIYAN-33)*, retrieved from https://www.space-track.org/ |

使用与再分发请遵守 Space-Track 用户协议与数据使用条款；本仓库仅作科研复现与可视化示例。

### 2.2 卫星光学影像

目标星在轨光学影像（图内已标注「SHIYAN-33 卫星图像」）。

**引用：** [https://x.com/Reuters](https://x.com/Reuters)（路透社 / Reuters；图中另有 Vantor 水印）

![SHIYAN-33 卫星图像 · 视角 A](figure/sy33-satellite-01.jpg)

*图 1 · SHIYAN-33 卫星图像（视角 A）。来源：[Reuters @ X](https://x.com/Reuters)*

![SHIYAN-33 卫星图像 · 视角 B](figure/sy33-satellite-02.jpg)

*图 2 · SHIYAN-33 卫星图像（视角 B）。来源：[Reuters @ X](https://x.com/Reuters)*

![SHIYAN-33 卫星图像 · 视角 A（归档）](figure/sy33-satellite-03.jpg)

*图 3 · SHIYAN-33 卫星图像（与图 1 同帧归档）。来源：[Reuters @ X](https://x.com/Reuters)*

---

## 3. 如何查看可视化（最快）

已生成的 HTML **内嵌 Plotly**，无需联网、无需起服务：

1. 用 Chrome / Edge / Firefox 打开：  
   - [`../output/globe.html`](../output/globe.html) · [English](../output/globe.en.html)  
   - [`../output/deltav.html`](../output/deltav.html) · [English](../output/deltav.en.html)  
2. 鼠标拖动旋转，滚轮缩放；页面顶部可切换 **中文 | English**。  
3. 若双击打开异常，可在资源管理器中把文件拖进浏览器窗口，或用「用浏览器打开」。

> Windows 示例（PowerShell，在 `cursor` 根目录）：  
> `Start-Process .\output\globe.html`  
> `Start-Process .\output\deltav.html`

---

## 4. 界面说明与截图

### 4.1 全球图 `globe.html`

![全球 3D 轨道与四次事件代表点](images/globe-3d.png)

- 彩色曲线：各事件附近一圈地固轨迹（E1–E4）  
- 大点：代表解位置；小菱形：九组敏感性候选  
- 下方表格：代表时刻、经纬高、等效沿轨 Δv  

正交投影汇总（同一次计算写出的 `globe.png`）：

![四事件正交投影](images/globe-orthographic.png)

- 红星：边界 TLE 最接近位置  
- 橙点：九组候选  
- 蓝线：一圈星下点轨迹  

### 4.2 四宫格 Δv `deltav.html`

![四宫格：独立时间轴与速度差](images/deltav-grid.png)

每个宫格对应一次事件，常用操作：

| 控件 | 作用 |
|------|------|
| **解** 下拉 | 切换九组敏感性；默认「代表解 · 关键帧」 |
| 前根数 / 后根数 | 选择当前显示的传播轨迹 |
| 地球 / 近景 | 全景或卫星附近视场 |
| **速度差** | 开/关橙色 Δv 箭头 |
| **RTN** | 开/关 R/T/N 轴与投影（需速度差开启） |
| 时间轴 | 相对关键帧 ±5 分钟查看卫星位置；「关键帧 0s」回到代表时刻 |
| 播放 | 沿时间轴自动推进 |
| 同步四格相对时间 | 顶部勾选后，拖动任一格滑条时四格一起走 |

数值区给出 `|Δv|`、等效沿轨 ΔvT、RTN 分量与夹角、位置残差等。

---

## 5. 从零复现 / 重新出图

### 5.1 环境

- Python 3.10+  
- 安装依赖（建议虚拟环境）：

```bash
cd src
pip install -r requirements.txt
```

说明：

- 使用环境内 Astropy IERS 表（脚本关闭自动联网下载）。  
- 海岸线通过 cartopy `natural_earth`；金色填色使用 Natural Earth 的中国大陆与台湾（`CHN`+`TWN`）几何。若本机首次缺少 110m coastline，cartopy 可能提示准备数据。

### 5.2 一键生成

在 `src` 目录：

```bash
python run_all.py
```

或分步：

```bash
python screen.py       # → data/pairs.csv, events.csv, sensitivity.csv
python globe_viz.py    # → output/globe.html, globe.en.html, globe.png
python deltav_viz.py   # → output/deltav.html, deltav.en.html, data/deltav_components.csv
```

生成后再次用浏览器打开 `output/` 下 HTML 即可。

### 5.3 更换目录数据

1. 用新的 Space-Track GP/TLE CSV 覆盖根目录 `sy33.csv`（需含 `TLE_LINE1/2`、`EPOCH`、`GP_ID`、`NORAD_CAT_ID` 等字段，目标为 68405）。  
2. 更新 `source.sha256` 第一列为新文件的 SHA-256。  
3. 再执行 `python run_all.py`。

---

## 6. 计算与坐标（简要）

| 项目 | 说明 |
|------|------|
| 目标 | SHIYAN-33 / NORAD 68405 / 2026-064A |
| 输入 | `sy33.csv`（TEME / SGP4；信源 [Space-Track](https://www.space-track.org/)） |
| 初筛 | 相邻 GP 在共同历元 TEME 位置差 ≥ 5 km，相邻越限合并为事件 |
| 等效沿轨 Δv | 由半长轴差换算的近圆纯切向估计（见 `events.csv`） |
| 矢量 Δv | `v(后 TLE)−v(前 TLE)`，TEME；RTN：`R=r̂`，`N=ĥ`，`T=N×R` |
| 地球绘图 | 位置与箭头方向变换到 ITRS（箭头为纯旋转，不含 ω×r） |
| 时间显示 | 页面北京时间 = UTC+8 |

目录不连续估计 ≠ 已标定推力机动；位置残差通常非零。

---
