"""水文與發電指標。"""
from __future__ import annotations

import numpy as np
import pandas as pd


def _align(sim, ref):
    df = pd.concat([pd.Series(sim, name="sim"), pd.Series(ref, name="ref")], axis=1).dropna()
    return df["sim"].to_numpy(float), df["ref"].to_numpy(float)


def nse(sim, ref):
    s, r = _align(sim, ref)
    return 1 - np.sum((s - r) ** 2) / np.sum((r - r.mean()) ** 2)


def kge(sim, ref):
    s, r = _align(sim, ref)
    rho = np.corrcoef(s, r)[0, 1]
    return 1 - np.sqrt((rho - 1) ** 2 + (s.std() / r.std() - 1) ** 2 + (s.mean() / r.mean() - 1) ** 2)


def pbias(sim, ref):
    """(sim − ref) / ref × 100。正值代表高估。"""
    s, r = _align(sim, ref)
    return 100 * (s.sum() - r.sum()) / r.sum()


def exceedance_flow(q, p):
    """超越機率 p% 的流量（Q80 = 80% 時間會超過的流量，即第 20 百分位數）。"""
    return float(np.nanpercentile(np.asarray(q, float), 100 - p))


def pct_err(sim_value, ref_value):
    return 100 * (sim_value - ref_value) / ref_value


def summary(sim, ref) -> dict:
    return dict(NSE=nse(sim, ref), KGE=kge(sim, ref), PBIAS=pbias(sim, ref),
                Q80_err=pct_err(exceedance_flow(sim, 80), exceedance_flow(ref, 80)),
                Q90_err=pct_err(exceedance_flow(sim, 90), exceedance_flow(ref, 90)))
