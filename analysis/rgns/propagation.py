"""誤差傳遞斜率（雨量→流量→發電量）與考慮組合不獨立的信賴區間（Q10）。"""
from __future__ import annotations

import numpy as np
import pandas as pd


def _fit(x, y, intercept=True):
    X = np.column_stack([np.ones_like(x), x]) if intercept else x[:, None]
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    yhat = X @ beta
    r2 = 1 - np.sum((y - yhat) ** 2) / np.sum((y - y.mean()) ** 2)
    return beta[-1], r2


def propagation_slope(df: pd.DataFrame, x: str, y: str, stations: list[str],
                      signed: bool = True, intercept: bool = True,
                      n_boot: int = 2000, seed: int = 0) -> dict:
    """回傳斜率、R²，以及三種信賴區間：

    ols_ci：一般 OLS（假設 511 組獨立，會過窄，僅供對照）
    boot_ci：對組合重抽樣
    jackknife_ci：站別刪除 jackknife——每次排除含某站的所有組合後重算斜率，
                  反映「組合共享測站」造成的相依性（建議在論文採用）
    """
    d = df[[x, y] + stations].dropna()
    xv, yv = d[x].to_numpy(float), d[y].to_numpy(float)
    if not signed:
        xv, yv = np.abs(xv), np.abs(yv)
    slope, r2 = _fit(xv, yv, intercept)

    # OLS 標準誤
    n = len(xv)
    X = np.column_stack([np.ones(n), xv]) if intercept else xv[:, None]
    beta, *_ = np.linalg.lstsq(X, yv, rcond=None)
    resid = yv - X @ beta
    s2 = resid @ resid / (n - X.shape[1])
    se = np.sqrt(s2 * np.linalg.inv(X.T @ X)[-1, -1])

    rng = np.random.default_rng(seed)
    boots = [_fit(xv[i], yv[i], intercept)[0]
             for i in (rng.integers(0, n, n) for _ in range(n_boot))]

    jk = []
    for s in stations:
        m = d[s].to_numpy() == 0
        if m.sum() > 3:
            jk.append(_fit(xv[m], yv[m], intercept)[0])
    jk = np.array(jk)
    g = len(jk)
    se_jk = np.sqrt((g - 1) / g * np.sum((jk - jk.mean()) ** 2))

    return dict(x=x, y=y, signed=signed, intercept=intercept, n=n, slope=slope, r2=r2,
                ols_ci=(slope - 1.96 * se, slope + 1.96 * se),
                boot_ci=tuple(np.percentile(boots, [2.5, 97.5])),
                jackknife_ci=(slope - 1.96 * se_jk, slope + 1.96 * se_jk),
                jackknife_slopes=dict(zip([s for s in stations if (d[s] == 0).sum() > 3], jk)))
