"""場址排名一致性與場址誤差對海拔（Q12）。

需要：場址 × 組合 的年發電量表（列 = 場址，欄 = 組合碼，含基準 '111111111'），
      以及場址屬性表（含平均海拔欄）。
用法：python scripts/05_sites.py --energy RawData/results/site_energy.csv \
        --attrs RawData/results/sites.csv --elev-col mean_elev
"""
import _common  # noqa: F401
import argparse

import pandas as pd

from rgns.config import Config
from rgns.shapley import config_group
from rgns.sites import ranking_agreement, site_error_vs_elevation

ap = argparse.ArgumentParser()
ap.add_argument("--energy", required=True)
ap.add_argument("--attrs", required=True)
ap.add_argument("--elev-col", required=True)
ap.add_argument("--baseline", default="111111111")
a = ap.parse_args()

cfg = Config()
order = cfg.station_names
E = pd.read_csv(a.energy, index_col=0, dtype={0: str})
E.columns = E.columns.astype(str).str.zfill(len(order))
attrs = pd.read_csv(a.attrs, index_col=0)
out = cfg.path("results") / "sites"; out.mkdir(parents=True, exist_ok=True)

ra = ranking_agreement(E, a.baseline)
st = pd.DataFrame([{n: int(b) for n, b in zip(order, c)} for c in ra.index], index=ra.index)
ra["config"] = config_group(st, cfg.high)
ra["k"] = st.sum(axis=1)
ra.to_csv(out / "ranking_agreement.csv", encoding="utf-8-sig")
print(ra.groupby("config")[["spearman", "kendall", "top_overlap", "total_bias_pct"]].median().round(3))

for grp in ra["config"].unique():
    combos = list(ra.index[ra["config"] == grp])
    se = site_error_vs_elevation(E, a.baseline, combos, attrs, a.elev_col)
    se.to_csv(out / f"site_err_vs_elev_{grp}.csv", encoding="utf-8-sig")
    print(f"{grp}：場址誤差與海拔 Spearman ρ = {se.attrs['spearman_elev_err']:.3f}")
