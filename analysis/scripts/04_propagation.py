"""誤差傳遞斜率與信賴區間（Q10）。

用法：python scripts/04_propagation.py --x 面雨量偏差 --y 流量PBIAS 年發電量誤差
"""
import _common  # noqa: F401
import argparse
import json

import pandas as pd

from rgns.config import Config, add_station_columns
from rgns.propagation import propagation_slope

ap = argparse.ArgumentParser()
ap.add_argument("--csv", default=None)
ap.add_argument("--x", required=True)
ap.add_argument("--y", nargs="+", required=True)
a = ap.parse_args()

cfg = Config()
order = cfg.station_names
df = add_station_columns(pd.read_csv(a.csv or cfg.path("combo_metrics_csv")), order, cfg.file_to_name)
out = cfg.path("results") / "propagation"; out.mkdir(parents=True, exist_ok=True)
res = []
for y in a.y:
    for signed in (True, False):
        r = propagation_slope(df, a.x, y, order, signed=signed)
        res.append(r)
        print(f"{a.x} → {y}（{'有號' if signed else '絕對值'}）：斜率 {r['slope']:.3f}，R² {r['r2']:.3f}，"
              f"OLS CI {tuple(round(float(v), 3) for v in r['ols_ci'])}，"
              f"jackknife CI {tuple(round(float(v), 3) for v in r['jackknife_ci'])}")
(out / "propagation.json").write_text(json.dumps(res, ensure_ascii=False, indent=2, default=float))
