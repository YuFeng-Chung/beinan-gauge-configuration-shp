"""讀取 config.toml，並提供站名與組合編碼的共用工具。"""
from __future__ import annotations

import re
import sys
from itertools import combinations
from pathlib import Path

import pandas as pd

if sys.version_info >= (3, 11):
    import tomllib
else:  # pragma: no cover
    import tomli as tomllib

ROOT = Path(__file__).resolve().parents[1]  # analysis/


class Config:
    def __init__(self, path: Path | None = None):
        # 環境變數 RGNS_CONFIG 可指定另一份設定檔（例如修正向陽後的 config_fix.toml）
        import os
        path = Path(path) if path else Path(os.environ.get("RGNS_CONFIG", ROOT / "config.toml"))
        if not path.is_absolute():
            path = ROOT / path
        if not path.exists():
            sys.exit(f"找不到 {path}。請先把 config.example.toml 複製成 config.toml 並修改路徑。")
        self.raw = tomllib.loads(path.read_text(encoding="utf-8"))
        self.gauge_files: list[str] = list(self.raw["stations"].keys())
        self.station_names: list[str] = list(self.raw["stations"].values())
        self.file_to_name = dict(self.raw["stations"])
        self.name_to_file = {v: k for k, v in self.file_to_name.items()}
        self.high = self.raw["highland"]["stations"]
        self.outlet = self.raw["model"]["outlet"]
        self.start, self.end = self.raw["model"]["start"], self.raw["model"]["end"]

    def path(self, key: str) -> Path:
        p = Path(self.raw["paths"][key]).expanduser()
        return p if p.is_absolute() else (ROOT / p).resolve()


def combo_id(retained_names: list[str], order: list[str]) -> str:
    """9 位元字串，依 config 站序，1 = 保留。例：'110000000'。"""
    s = set(retained_names)
    return "".join("1" if n in s else "0" for n in order)


def all_combos(order: list[str]) -> list[list[str]]:
    return [list(c) for k in range(len(order), 0, -1) for c in combinations(order, k)]


def add_station_columns(df: pd.DataFrame, order: list[str], file_to_name: dict | None = None) -> pd.DataFrame:
    """讓結果表一定有 9 個 0/1 站欄。

    支援三種原始格式：已有站名欄；有 combo 欄（9 位元字串）；有一欄列出保留站名
    （以逗號、頓號、空白、+ 等分隔）。
    """
    if all(n in df.columns for n in order):
        return df
    d = df.copy()
    # 學生資料以雨量檔代號當欄名（dianguang…xinwu）：依 config 的檔名→站名對照改名
    if file_to_name:
        stems = {f.rsplit(".", 1)[0]: n for f, n in file_to_name.items()}
        if all(k in d.columns for k in stems):
            return d.rename(columns=stems)
    for col in d.columns:
        vals = d[col].astype(str)
        if vals.str.fullmatch(r"[01]{%d}" % len(order)).all():
            for i, n in enumerate(order):
                d[n] = vals.str[i].astype(int)
            return d
        if vals.apply(lambda v: any(n in v for n in order)).mean() > 0.95:
            parts = vals.apply(lambda v: set(re.split(r"[,，、;；+\s/]+", v.strip())))
            for n in order:
                d[n] = parts.apply(lambda p: int(n in p))
            return d
    raise ValueError("找不到可辨識的站別欄位，請在 03 腳本用 --station-col 指定。")
