"""場址層級分析：排名相關、前 N 名重疊、場址誤差對海拔（Q12）。"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats


def ranking_agreement(energy: pd.DataFrame, baseline_col: str, top_n: int = 10) -> pd.DataFrame:
    """energy：列 = 場址，欄 = 組合 ID（含基準欄），值 = 年發電量。

    回傳每組的 Spearman ρ、Kendall τ、前 N 名重疊數、整體發電量偏差 (%)。
    """
    base = energy[baseline_col]
    top_base = set(base.nlargest(top_n).index)
    rows = []
    for c in energy.columns:
        if c == baseline_col:
            continue
        e = energy[c]
        rows.append(dict(combo=c,
                         spearman=stats.spearmanr(base, e).statistic,
                         kendall=stats.kendalltau(base, e).statistic,
                         top_overlap=len(top_base & set(e.nlargest(top_n).index)),
                         total_bias_pct=100 * (e.sum() - base.sum()) / base.sum()))
    return pd.DataFrame(rows).set_index("combo")


def site_error_vs_elevation(energy: pd.DataFrame, baseline_col: str, combos: list,
                            site_attr: pd.DataFrame, elev_col: str) -> pd.DataFrame:
    """指定組合（例如所有「缺向陽」組合）的場址發電量誤差中位數，對場址海拔做相關。"""
    base = energy[baseline_col]
    err = energy[combos].sub(base, axis=0).div(base, axis=0) * 100
    out = site_attr[[elev_col]].copy()
    out["median_err_pct"] = err.median(axis=1)
    rho = stats.spearmanr(out[elev_col], out["median_err_pct"], nan_policy="omit").statistic
    out.attrs["spearman_elev_err"] = rho
    return out
