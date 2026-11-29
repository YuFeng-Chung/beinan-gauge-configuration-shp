"""配置效應 vs 站數效應：精確 Shapley value 與 ANOVA。

輸入是 511 組的表：9 個站各一欄（1 = 保留、0 = 拿掉），加上誤差指標欄。
"""
from __future__ import annotations

from itertools import combinations
from math import factorial

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf


def _key(row, stations):
    return tuple(int(row[s]) for s in stations)


def exact_shapley(df: pd.DataFrame, stations: list[str], value_col: str,
                  empty_value: float | str = "exclude") -> pd.Series:
    """精確 Shapley value。

    v(S) = −|誤差(S)|（誤差越小，價值越高）。
    v(∅)（一站都沒有）在實驗中不存在，需要約定：
      'exclude'（預設）：去掉 S=∅ 項，其餘權重重新正規化。不影響結果的站（如台東）
                        Shapley 恰為 0，適合當論文主結果。
      'worst_single'：用單站組合中最差者當 v(∅)，可當敏感度分析；總和 = v(全站) − v(∅)，
                      但無作用的站也會分到 S=∅ 那一項。
      或直接給數值。
    """
    n = len(stations)
    v = {_key(r, stations): -abs(r[value_col]) for _, r in df.iterrows()}
    if len(v) != 2 ** n - 1:
        raise ValueError(f"需要 {2 ** n - 1} 組，實際 {len(v)} 組")
    empty = tuple([0] * n)
    if empty_value == "worst_single":
        v[empty] = min(v[tuple(int(j == i) for j in range(n))] for i in range(n))
    elif empty_value != "exclude":
        v[empty] = -abs(float(empty_value))

    phi = {}
    for i, s in enumerate(stations):
        others = [j for j in range(n) if j != i]
        tot, wsum = 0.0, 0.0
        for k in range(n):
            w = factorial(k) * factorial(n - k - 1) / factorial(n)
            for S in combinations(others, k):
                base = [0] * n
                for j in S:
                    base[j] = 1
                if k == 0 and empty_value == "exclude":
                    continue
                with_i = base.copy(); with_i[i] = 1
                tot += w * (v[tuple(with_i)] - v[tuple(base)])
                wsum += w
        phi[s] = tot / wsum if empty_value == "exclude" else tot
    return pd.Series(phi, name=f"shapley_{value_col}").sort_values(ascending=False)


def paired_contribution(df: pd.DataFrame, stations: list[str], value_col: str) -> pd.Series:
    """學生報告用的「有這站 − 沒這站」：同站數下成對比較的中位數（指標越大越好時直接相減）。"""
    out = {}
    for s in stations:
        others = [o for o in stations if o != s]
        a = df[df[s] == 1].set_index(others)[value_col]
        b = df[df[s] == 0].set_index(others)[value_col]
        diff = (a - b).dropna()
        out[s] = diff.median()
    return pd.Series(out, name=f"paired_{value_col}").sort_values(ascending=False)


def config_group(df: pd.DataFrame, high: list[str]) -> pd.Series:
    a, b = high
    lab = np.select([(df[a] == 1) & (df[b] == 1), (df[a] == 1), (df[b] == 1)],
                    [f"{a}+{b}", f"只有{a}", f"只有{b}"], default="兩站皆無")
    return pd.Series(lab, index=df.index, name="config")


def anova_config_vs_count(df: pd.DataFrame, stations: list[str], high: list[str],
                          value_col: str, absolute: bool = True) -> pd.DataFrame:
    """以 ANOVA 把誤差變異拆成「站數」與「高山站配置」。回傳 Type II 表與偏 η²。"""
    d = df.copy()
    d["y"] = d[value_col].abs() if absolute else d[value_col]
    d["k"] = d[stations].sum(axis=1)
    d["config"] = config_group(d, high)
    rows = []
    # 交互作用模型有空格子（例如 9 站只有「兩站都有」），係數不完全可估，statsmodels 會警告；
    # 論文以主效應模型為主，交互作用模型僅供參考。
    import warnings
    warnings.filterwarnings("ignore", message="covariance of constraints does not have full rank")
    warnings.filterwarnings("ignore", message="The design matrix is rank-deficient")
    for name, formula in [("站數＋配置", "y ~ C(k) + C(config)"),
                          ("站數＋配置＋交互作用", "y ~ C(k) * C(config)")]:
        m = smf.ols(formula, data=d).fit()
        t = sm.stats.anova_lm(m, typ=2)
        ss_res = t.loc["Residual", "sum_sq"]
        t["partial_eta2"] = t["sum_sq"] / (t["sum_sq"] + ss_res)
        t.loc["Residual", "partial_eta2"] = float("nan")
        t["share_of_total_SS"] = t["sum_sq"] / t["sum_sq"].sum()
        t.insert(0, "model", name)
        t.attrs["r2"] = m.rsquared
        rows.append(t.reset_index().rename(columns={"index": "term"}))
    # 只看站數時能解釋多少
    r2_k = smf.ols("y ~ C(k)", data=d).fit().rsquared
    r2_c = smf.ols("y ~ C(config)", data=d).fit().rsquared
    out = pd.concat(rows, ignore_index=True)
    out.attrs.update(r2_count_only=r2_k, r2_config_only=r2_c)
    return out


def duplicate_pairs(df: pd.DataFrame, stations: list[str], station: str,
                    value_cols: list[str], tol: float = 1e-9) -> int:
    """有/沒有某站（例如台東）其餘相同的成對組合中，結果完全相同的對數（Q6）。"""
    others = [s for s in stations if s != station]
    a = df[df[station] == 1].set_index(others)[value_cols]
    b = df[df[station] == 0].set_index(others)[value_cols]
    a, b = a.align(b, join="inner")
    return int(((a - b).abs() <= tol).all(axis=1).sum())
