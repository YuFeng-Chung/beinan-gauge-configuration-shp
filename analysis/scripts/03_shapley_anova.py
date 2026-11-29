"""Shapley value＋ANOVA：量化「配置效應 vs 站數效應」，並檢查台東站重複組合（Q6）。

用法：
  python scripts/03_shapley_anova.py --metric 年發電量誤差
  python scripts/03_shapley_anova.py --csv results/idw_all/summary.csv --metric Q80_err
"""
import _common  # noqa: F401
import argparse

import pandas as pd

from rgns.config import Config, add_station_columns
from rgns.shapley import (anova_config_vs_count, duplicate_pairs, exact_shapley,
                          paired_contribution)

ap = argparse.ArgumentParser()
ap.add_argument("--csv", default=None, help="預設用 config 的 combo_metrics_csv")
ap.add_argument("--metric", nargs="+", required=True, help="誤差欄位（可多個）")
ap.add_argument("--empty", default="exclude", help="v(∅) 約定：exclude（預設）/ worst_single / 數值")
a = ap.parse_args()

cfg = Config()
order = cfg.station_names
df = add_station_columns(pd.read_csv(a.csv or cfg.path("combo_metrics_csv")), order, cfg.file_to_name)
out = cfg.path("results") / "shapley_anova"; out.mkdir(parents=True, exist_ok=True)

print("Q6 台東重複組合：", {m: duplicate_pairs(df, order, "台東", [m]) for m in a.metric},
      "（255 對中結果完全相同的對數）")

for m in a.metric:
    phi = exact_shapley(df, order, m, a.empty)
    phi.to_csv(out / f"shapley_{m}.csv", encoding="utf-8-sig")
    print(f"\n== {m} ==\nShapley（越大＝該站越重要）：\n{phi.round(3).to_string()}")
    av = anova_config_vs_count(df, order, cfg.high, m)
    av.to_csv(out / f"anova_{m}.csv", index=False, encoding="utf-8-sig")
    print(f"\n只用站數 R² = {av.attrs['r2_count_only']:.3f}；只用高山站配置 R² = {av.attrs['r2_config_only']:.3f}")
    print(av[["model", "term", "df", "F", "PR(>F)", "partial_eta2", "share_of_total_SS"]].round(4).to_string(index=False))
