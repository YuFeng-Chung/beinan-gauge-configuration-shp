"""SWAT+ 文字檔讀寫（weather-sta.cli、pcp.cli、.pcp、parameters.bsn、print.prt、每日輸出）。

格式依 SWAT+ rev 61.0.2 原始碼與官方範例確認。SWAT+ 以自由格式讀檔，
寫回時欄寬不必和原檔相同，但欄位順序必須相同。
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

MISSING = -99.0


# ---------------------------------------------------------------- weather-sta.cli
def read_weather_sta(path: Path) -> tuple[str, pd.DataFrame]:
    lines = Path(path).read_text().splitlines()
    title, header = lines[0], lines[1].split()
    rows = [ln.split() for ln in lines[2:] if ln.strip()]
    return title, pd.DataFrame(rows, columns=header)


def write_weather_sta(path: Path, title: str, df: pd.DataFrame) -> None:
    widths = {c: max(len(c), df[c].astype(str).str.len().max()) + 2 for c in df.columns}
    out = [title, "".join(c.ljust(widths[c]) for c in df.columns)]
    for _, r in df.iterrows():
        out.append("".join(str(r[c]).ljust(widths[c]) for c in df.columns))
    Path(path).write_text("\n".join(out) + "\n")


# ---------------------------------------------------------------- pcp.cli
def read_cli_list(path: Path) -> tuple[str, list[str]]:
    lines = Path(path).read_text().splitlines()
    return lines[0], [ln.split()[0] for ln in lines[2:] if ln.strip()]


def write_cli_list(path: Path, title: str, files: list[str]) -> None:
    Path(path).write_text("\n".join([title, "FILENAME", *files]) + "\n")


# ---------------------------------------------------------------- 氣象資料檔（.pcp/.tmp/...）
@dataclass
class ClimateFile:
    title: str
    nbyr: int
    tstep: int
    lat: float
    lon: float
    elev: float
    data: pd.DataFrame  # 欄位：year, jday, 以及一或多個數值欄

    @property
    def series(self) -> pd.Series:
        """第一個數值欄，以日期為索引（雨量檔即日雨量）。"""
        d = self.data
        idx = pd.to_datetime(d["year"].astype(str), format="%Y") + pd.to_timedelta(d["jday"] - 1, unit="D")
        return pd.Series(d.iloc[:, 2].to_numpy(float), index=idx)


def read_climate_header(path: Path) -> tuple[float, float, float]:
    """只讀表頭的 lat, lon, elev（讀 442 個站點座標時用）。"""
    with open(path) as f:
        f.readline(); f.readline()
        v = f.readline().split()
    return float(v[2]), float(v[3]), float(v[4])


def read_climate(path: Path) -> ClimateFile:
    lines = Path(path).read_text().splitlines()
    nbyr, tstep, lat, lon, elev = lines[2].split()[:5]
    rows = [ln.split() for ln in lines[3:] if ln.strip()]
    ncol = len(rows[0])
    cols = ["year", "jday"] + [f"v{i}" for i in range(ncol - 2)]
    df = pd.DataFrame(rows, columns=cols).astype(float)
    df[["year", "jday"]] = df[["year", "jday"]].astype(int)
    return ClimateFile(lines[0], int(nbyr), int(tstep), float(lat), float(lon), float(elev), df)


def write_pcp(path: Path, title: str, lat: float, lon: float, elev: float, series: pd.Series) -> None:
    """寫日雨量檔。series 以日期為索引，缺測以 NaN 或 -99 表示。"""
    s = series.fillna(MISSING)
    years = s.index.year
    out = [title, " NBYR    TSTEP      LAT     LONG     ELEV",
           f"{len(np.unique(years)):6d}{0:9d}{lat:9.3f}{lon:9.3f}{elev:9.1f}"]
    out += [f"{d.year} {d.dayofyear} {v:.3f}" for d, v in zip(s.index, s.to_numpy())]
    Path(path).write_text("\n".join(out) + "\n")


# ---------------------------------------------------------------- parameters.bsn
def get_bsn_param(path: Path, name: str) -> str:
    lines = Path(path).read_text().splitlines()
    names, vals = lines[1].split(), lines[2].split()
    return vals[names.index(name)]


def set_bsn_param(path: Path, name: str, value: float) -> None:
    lines = Path(path).read_text().splitlines()
    names, vals = lines[1].split(), lines[2].split()
    vals[names.index(name)] = f"{value:.5f}"
    lines[2] = "".join(f"{v:>14s}" for v in vals)
    Path(path).write_text("\n".join(lines) + "\n")


# ---------------------------------------------------------------- print.prt
def set_print_daily(path: Path, objects: list[str], daily: bool = True) -> None:
    """打開（或關閉）指定輸出物件的每日輸出，例如 ['channel_sd', 'basin_wb']。"""
    lines = Path(path).read_text().splitlines()
    flag = "y" if daily else "n"
    for i, ln in enumerate(lines):
        tok = ln.split()
        if tok and tok[0] in objects and len(tok) == 5:
            tok[1] = flag
            lines[i] = tok[0].ljust(29) + "".join(t.ljust(14) for t in tok[1:])
    Path(path).write_text("\n".join(lines) + "\n")


# ---------------------------------------------------------------- 每日輸出
def output_version(path: Path) -> str:
    """輸出檔第一行含 SWAT+ 版本，例如 'MODULAR Rev 2026.61.0.2'。"""
    with open(path) as f:
        return f.readline().strip()


def read_daily_output(path: Path, names: list[str] | None = None,
                      cols: list[str] | None = None) -> pd.DataFrame:
    """讀 channel_sd_day.txt、basin_wb_day.txt 等每日輸出。

    names：只保留這些物件（name 欄，例如 ['cha001']）。
    cols：只保留這些數值欄（例如 ['flo_out']）。
    回傳長表：date, name, 以及數值欄。
    """
    path = Path(path)
    with open(path) as f:
        f.readline()
        raw = f.readline().split()
    # 實際的 channel_sd_day.txt 有重複欄名（如 flo_in/flo_out 出現多次）：第二次起加 _2、_3…
    seen, header = {}, []
    for h in raw:
        seen[h] = seen.get(h, 0) + 1
        header.append(h if seen[h] == 1 else f"{h}_{seen[h]}")
    df = pd.read_csv(path, sep=r"\s+", skiprows=3, header=None, names=header,
                     usecols=range(len(header)), engine="c")
    if names is not None:
        df = df[df["name"].isin(names)]
    df["date"] = pd.to_datetime(dict(year=df["yr"], month=df["mon"], day=df["day"]))
    keep = ["date", "name"] + (cols if cols else
                                [c for c in header if c not in ("jday", "mon", "day", "yr", "unit", "gis_id", "name")])
    return df[keep].reset_index(drop=True)
