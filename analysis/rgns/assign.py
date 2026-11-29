"""雨量分配：最近站（SWAT+ Editor 規則）與 IDW。

站點（weather station，本研究 442 個 TReAD 格點）的座標取自它的氣溫檔表頭；
沒有氣溫檔時依序改用日射、濕度、風速檔，再不行則用 weather-wgn.cli。
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from . import swat_io as io

EARTH_R = 6371.0
_NAME_RE = __import__("re").compile(r"^s(\d{5})n(\d{6})e$")


def haversine(lat1, lon1, lat2, lon2):
    p1, p2 = np.radians(lat1), np.radians(lat2)
    dphi = p2 - p1
    dlmb = np.radians(lon2) - np.radians(lon1)
    a = np.sin(dphi / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dlmb / 2) ** 2
    return 2 * EARTH_R * np.arcsin(np.sqrt(a))


def planar(lat1, lon1, lat2, lon2):
    """經緯度直接當平面座標的距離（部分 GIS 工具的做法），用來比對 Editor 規則。"""
    return np.hypot(np.asarray(lat2) - lat1, np.asarray(lon2) - lon1)


def weather_station_coords(txtinout: Path) -> pd.DataFrame:
    txtinout = Path(txtinout)
    _, wst = io.read_weather_sta(txtinout / "weather-sta.cli")
    # 精確座標：環境變數 RGNS_STATIONS_CSV 指向學生的 stations.csv（name,lat,lon），
    # 否則用 TxtInOut 內的 stations.csv（若有）。站名座標只到 0.001°，會有並列，僅作後備。
    import os
    proj_csv = Path(__file__).resolve().parents[2] / "RawData" / "RawData(claude整理)" / "model" / "03_程式" / "stations.csv"
    cands = [os.environ.get("RGNS_STATIONS_CSV"), txtinout / "stations.csv", proj_csv]
    sc = next((Path(c) for c in cands if c and Path(c).exists()), None)
    exact = pd.read_csv(sc).set_index("name") if sc else None
    wgn = None
    rows = []
    for _, r in wst.iterrows():
        # 站名為 Editor 依座標命名（例 s22752n121151e＝22.752°N、121.151°E）時直接用站名座標。
        # 不可先讀氣溫檔表頭：本模型 442 站共用同一個台東氣溫檔，表頭座標全相同（2026-11-21 修正）。
        # 海拔只寫進 IDW 雨量檔表頭（PLAPS＝0 時不影響結果）；取日射檔表頭，沒有則 0（同學生 run_interp.py）
        elev = io.read_climate_header(txtinout / r["slr"])[2] if r.get("slr", "sim") not in ("sim", "null") \
            and (txtinout / r["slr"]).exists() else 0.0
        if exact is not None and r["name"] in exact.index:
            e = exact.loc[r["name"]]
            rows.append((r["name"], float(e.lat), float(e.lon), elev, "stations_csv"))
            continue
        m = _NAME_RE.match(str(r["name"]))
        if m:
            rows.append((r["name"], int(m[1]) / 1000, int(m[2]) / 1000, elev, "name"))
            continue
        for col in ("tmp", "slr", "hmd", "wnd"):
            f = r.get(col, "sim")
            if f not in ("sim", "null") and (txtinout / f).exists():
                lat, lon, elev = io.read_climate_header(txtinout / f)
                rows.append((r["name"], lat, lon, elev, col))
                break
        else:
            if wgn is None:
                wgn = _read_wgn(txtinout / "weather-wgn.cli")
            g = wgn.loc[r["wgn"]]
            rows.append((r["name"], g.lat, g.lon, g.elev, "wgn"))
    return pd.DataFrame(rows, columns=["wst", "lat", "lon", "elev", "coord_src"]).set_index("wst")


def _read_wgn(path: Path) -> pd.DataFrame:
    lines = Path(path).read_text().splitlines()
    recs = {}
    for i, ln in enumerate(lines):
        tok = ln.split()
        if len(tok) >= 4 and i + 1 < len(lines) and lines[i + 1].split()[:1] == ["tmp_max_ave"]:
            recs[tok[0]] = dict(lat=float(tok[1]), lon=float(tok[2]), elev=float(tok[3]))
    return pd.DataFrame.from_dict(recs, orient="index")


def gauge_coords(txtinout: Path, gauge_files: list[str]) -> pd.DataFrame:
    rows = [(g, *io.read_climate_header(Path(txtinout) / g)) for g in gauge_files]
    return pd.DataFrame(rows, columns=["gauge", "lat", "lon", "elev"]).set_index("gauge")


def nearest(wst: pd.DataFrame, gauges: pd.DataFrame, retained: list[str],
            metric: str = "planar") -> pd.Series:
    """每個站點指向保留站中最近的一站（回傳雨量檔名）。預設 planar＝經緯度歐氏距離，與 SWAT+ Editor 及學生 run_combos.py 相同（9 站全開 0 個不符）。"""
    dist = haversine if metric == "haversine" else planar
    g = gauges.loc[retained]
    d = np.stack([dist(wst.lat.to_numpy(), wst.lon.to_numpy(), la, lo)
                  for la, lo in zip(g.lat, g.lon)], axis=1)
    return pd.Series(g.index.to_numpy()[d.argmin(axis=1)], index=wst.index, name="pcp")


def idw_weights(wst: pd.DataFrame, gauges: pd.DataFrame, retained: list[str],
                power: float = 2.0) -> pd.DataFrame:
    g = gauges.loc[retained]
    d = np.stack([haversine(wst.lat.to_numpy(), wst.lon.to_numpy(), la, lo)
                  for la, lo in zip(g.lat, g.lon)], axis=1)
    d = np.maximum(d, 1e-6)  # 站點與雨量站重合時權重趨近 1
    w = d ** -power
    return pd.DataFrame(w, index=wst.index, columns=g.index)


def idw_series(weights: pd.DataFrame, rain: pd.DataFrame) -> pd.DataFrame:
    """依 IDW 權重算每個站點的日雨量。

    rain：日期 × 雨量站，缺測為 NaN。當天缺測的站不參與，權重在可用站之間重新正規化；
    全部缺測的日子輸出 NaN（寫檔時變成 -99，由 SWAT+ 以天氣產生器補值，和原模型相同）。
    回傳：日期 × 站點。
    """
    R = rain[weights.columns].to_numpy(float)          # T × G
    avail = ~np.isnan(R)
    W = weights.to_numpy(float)                          # S × G
    num = np.nan_to_num(R) @ W.T                         # T × S
    den = avail.astype(float) @ W.T
    with np.errstate(invalid="ignore", divide="ignore"):
        out = np.where(den > 0, num / den, np.nan)
    return pd.DataFrame(out, index=rain.index, columns=weights.index)


def check_editor_rule(txtinout: Path, gauge_files: list[str]) -> dict:
    """用 9 站全開的設定檢查：最近站規則能否完全重現學生的 weather-sta.cli。"""
    _, sta = io.read_weather_sta(Path(txtinout) / "weather-sta.cli")
    actual = sta.set_index("name")["pcp"]
    wst = weather_station_coords(txtinout)
    gauges = gauge_coords(txtinout, gauge_files)
    res = {}
    for m in ("haversine", "planar"):
        pred = nearest(wst, gauges, gauge_files, metric=m)
        res[m] = int((pred.reindex(actual.index) != actual).sum())
    return res  # 每種距離算法不相符的站點數，0 代表完全重現
