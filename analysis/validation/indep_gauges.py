"""RGNS 獨立驗證站：四種分配方法在未參與 511 組的氣象署站點，雨量估得準不準。

做法
  * 9 個水利署站的逐日雨量取自基準 TxtInOut（與 511 組實驗用的同一份，已補值）；
    向陽(2) 預設改用 data_fix/xiangyang.pcp（2026-11-21 修正 17 天，實際改值 13 天），--orig 用原檔。
  * 在每個獨立站點，依四種站網配置（9 站全開、缺向陽、缺霧鹿、兩站都缺），
    用四種方法算出該點的逐日估值，再與氣象署實測比較。
  * 四種方法與學生 run_interp.py 完全相同：
      nn  ：最近站（等距圓柱近似距離，同 run_interp.km）
      idw ：w ∝ 1/d²
      ok  ：普通克利金，指數型變異函數，由 9 站逐日相關係數對距離擬合（同 fit_variogram）
      cai ：P(x) = C(x)·Σ w_s·P_s / C(s)，w＝IDW；C(z) = a + b·z 取自 bg_cai.npz。
            獨立站的 C(x) 用測站海拔（學生的 442 點是 ±1 km 方框平均海拔，見 README）。
  * 實測只用 P_mm 有值的日子；缺值後的第一個有值日可能含「累積於後」的多日雨量，預設排除。

指標：年雨量偏差（%）、枯水期（11–4 月）與豐水期（5–10 月）偏差、逐日相關係數 r、
     有雨日判別（門檻 1 mm：POD、FAR、CSI）。

用法（在 analysis/ 下）：
    python validation/indep_gauges.py                       # 預設 2017-01-01～2023-06-30
    python validation/indep_gauges.py --keep-after-gap      # 不排除缺值後第一天
輸出：validation/out/indep_long.csv、indep_summary.md、fig_rain_elev.png
"""
from __future__ import annotations

import argparse
import io
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PROJ = HERE.parents[1]                                   # 1-2測站不足/
RAW = PROJ / "RawData" / "RawData(claude整理)"
CODIS = PROJ / "RawData" / "外部資料_氣象署CODiS_20261121"
TXTINOUT_ZIP = RAW / "model" / "01_SWATplus模型_9站基準_TxtInOut.zip"
CAI_NPZ = RAW / "model" / "03_程式" / "CAI背景場" / "bg_cai.npz"

# 9 站（順序同 gauges.csv / mask 位元）
GAUGES = [("dianguang", "電光"), ("liji", "利吉國小"), ("luming", "鹿鳴橋"), ("shangli", "上里"),
          ("taitung", "台東(7)"), ("wuling", "武陵"), ("wulu", "霧鹿"), ("xiangyang", "向陽(2)"),
          ("xinwu", "新武(3)")]
WULU, XIANGYANG = 6, 7
CONFIGS = {"9站全開": [], "缺向陽": [XIANGYANG], "缺霧鹿": [WULU], "兩站都缺": [WULU, XIANGYANG]}

# 獨立站：站號、站名、檔名、角色
INDEP = [
    ("C0S760", "紅石", "C0S760_紅石_逐日_主要要素.csv", "流域內驗證站"),
    ("C1S670", "摩天", "C1S670_摩天_逐日_主要要素.csv", "流域內驗證站"),
    ("C0S660", "下馬", "下馬_C1S660+C0S660_合併_逐日雨量.csv", "流域內驗證站"),
    ("C1V190", "南天池", "C1V190_南天池_逐日_主要要素.csv", "流域外參考（3.6 km，分水嶺西側）"),
    ("82S580", "茶改東部分場", "82S580_茶改東部分場_逐日_主要要素.csv", "流域內參考（縱谷）"),
]
METHODS = {"nn": "最近站", "idw": "IDW", "ok": "克利金", "cai": "CAI"}
LAT0 = np.deg2rad(23.0)


def km(a, b):
    """a:[n,2] b:[m,2] (lat,lon) → [n,m] 公里（同 run_interp.km）"""
    a, b = np.atleast_2d(a), np.atleast_2d(b)
    dy = (a[:, None, 0] - b[None, :, 0]) * 110.57
    dx = (a[:, None, 1] - b[None, :, 1]) * 111.32 * np.cos(LAT0)
    return np.hypot(dx, dy)


def read_gauges():
    """回傳 dates[ndays]、G[9,ndays]、ll[9,2]、elev[9]"""
    z = zipfile.ZipFile(TXTINOUT_ZIP)
    names = {Path(n).name: n for n in z.namelist()}
    series, ll, el = [], [], []
    for f, _ in GAUGES:
        L = z.read(names[f + ".pcp"]).decode().split("\n")
        h = L[2].split(); ll.append([float(h[2]), float(h[3])]); el.append(float(h[4]))
        rows = [r.split() for r in L[3:] if r.strip()]
        d = pd.to_datetime([f"{r[0]}-{int(r[1]):03d}" for r in rows], format="%Y-%j")
        series.append(pd.Series([float(r[2]) for r in rows], index=d))
    G = pd.concat(series, axis=1)
    assert (G.values >= 0).all(), "基準雨量檔有缺測值"
    return G.index, G.values.T, np.array(ll), np.array(el)


def fit_variogram(G, D_GG):
    from scipy.optimize import curve_fit
    iu = np.triu_indices(9, 1)
    f = lambda x, c0, a: c0 * np.exp(-x / a)
    (c0, a), _ = curve_fit(f, D_GG[iu], np.corrcoef(G)[iu], p0=(0.9, 30.0), bounds=([0.1, 1.0], [1.0, 500.0]))
    return 1 - c0, a


def weights(method, d_pt, keep, D_GG, vg):
    """d_pt:[9] 該點到各站距離；回傳 w[9]"""
    w = np.zeros(9); k = list(keep); d = d_pt[k]
    if len(k) == 1:
        w[k[0]] = 1; return w
    if method == "nn":
        w[k[int(np.argmin(d))]] = 1; return w
    if method in ("idw", "cai"):
        if (d < 1e-6).any():
            w[k[int(np.argmin(d))]] = 1; return w
        v = 1 / d ** 2; w[k] = v / v.sum(); return w
    nug, rng = vg
    gam = lambda x: np.where(x > 0, nug + (1 - nug) * (1 - np.exp(-x / rng)), 0.0)
    n = len(k)
    A = np.ones((n + 1, n + 1)); A[:n, :n] = gam(D_GG[np.ix_(k, k)]); A[n, n] = 0
    B = np.ones(n + 1); B[:n] = gam(d)
    s = np.clip(np.linalg.solve(A, B)[:n], 0, None)
    w[k] = s / s.sum(); return w


def read_obs(fname):
    s = pd.read_csv(CODIS / "逐日_主要要素" / fname, encoding="utf-8-sig", parse_dates=["date"]).set_index("date")["P_mm"]
    return s.asfreq("D")


def metrics(obs, est, months, thr=1.0):
    o, e = obs.values, est
    def bias(sel):
        return (e[sel].sum() / o[sel].sum() - 1) * 100 if sel.any() and o[sel].sum() > 0 else np.nan
    dry = np.isin(months, [11, 12, 1, 2, 3, 4]); wet = ~dry; allm = np.ones_like(dry)
    ow, ew = o >= thr, e >= thr
    hit, miss, fa = (ow & ew).sum(), (ow & ~ew).sum(), (~ow & ew).sum()
    return dict(n_days=len(o), obs_mm_yr=o.mean() * 365.25, est_mm_yr=e.mean() * 365.25,
                bias_pct=bias(allm), bias_dry_pct=bias(dry), bias_wet_pct=bias(wet),
                r_daily=np.corrcoef(o, e)[0, 1],
                POD=hit / (hit + miss) if hit + miss else np.nan,
                FAR=fa / (hit + fa) if hit + fa else np.nan,
                CSI=hit / (hit + miss + fa) if hit + miss + fa else np.nan)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--start", default="2017-01-01")
    ap.add_argument("--end", default="2023-06-30")
    ap.add_argument("--keep-after-gap", action="store_true", help="不排除缺值後第一個有值日")
    ap.add_argument("--orig", action="store_true", help="向陽(2) 用未修正的原檔")
    ap.add_argument("--out", default=str(HERE / "out"))
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

    dates, G, gll, gel = read_gauges()
    fix = HERE.parent / "data_fix" / "xiangyang.pcp"
    if not a.orig:
        L = [r.split() for r in fix.read_text().split("\n")[3:] if r.strip()]
        assert len(L) == G.shape[1]
        G[XIANGYANG] = [float(r[2]) for r in L]
    note = "向陽(2) 用原檔。" if a.orig else "向陽(2) 用修正版（data_fix/xiangyang.pcp）。"
    D_GG = km(gll, gll)
    vg = fit_variogram(G, D_GG)
    bg = np.load(CAI_NPZ); ca, cb = float(bg["a"]), float(bg["b"])
    C = lambda z: ca + cb * z
    lst = pd.read_csv(CODIS / "測站清單_CODiS_流域內及5km.csv", encoding="utf-8-sig").set_index("站號")

    per = (dates >= a.start) & (dates <= a.end)
    Gp = pd.DataFrame(G.T, index=dates)[per]
    rows, pts = [], []
    for code, name, fname, role in INDEP:
        info = lst.loc[code]; pll = np.array([info["緯度"], info["經度"]]); z = float(info["海拔_m"])
        obs = read_obs(fname).reindex(Gp.index)
        valid = obs.notna()
        if not a.keep_after_gap:
            valid &= obs.shift(1).notna() | (obs.index == obs.index[0])
        o = obs[valid]; gv = Gp[valid].values.T; mon = o.index.month.values
        d_pt = km(pll, gll)[0]
        pts.append(dict(站號=code, 站名=name, 角色=role, 海拔_m=z, 實測_mm_yr=o.mean() * 365.25,
                        有效天數=len(o), 分析期天數=int(per.sum())))
        for cfg, drop in CONFIGS.items():
            keep = [i for i in range(9) if i not in drop]
            for m in METHODS:
                w = weights(m, d_pt, keep, D_GG, vg)
                if m == "cai":
                    w = w * C(z) / C(gel)
                est = w @ gv
                r = dict(站號=code, 站名=name, 角色=role, 海拔_m=z, 配置=cfg, 方法=METHODS[m],
                         主要權重站=GAUGES[int(np.argmax(w))][1])
                r.update(metrics(o, est, mon))
                rows.append(r)
    L = pd.DataFrame(rows)
    L.to_csv(out / "indep_long.csv", index=False, encoding="utf-8-sig", float_format="%.4g")
    P = pd.DataFrame(pts)

    # 摘要表
    md = [f"# 獨立驗證站：四方法 × 四配置（{a.start}～{a.end}）", "",
          f"克利金變異函數：nugget 比例 {vg[0]:.3f}、range {vg[1]:.1f} km；CAI 背景 C(z) = {ca:.1f} + {cb:.3f}·z。"
          + ("" if a.keep_after_gap else "已排除缺值後第一個有值日。") + note, "",
          "## 測站", "", P.to_markdown(index=False, floatfmt=".0f"), ""]
    for col, title in [("bias_pct", "年雨量偏差（%）"), ("bias_dry_pct", "枯水期（11–4 月）偏差（%）"),
                       ("r_daily", "逐日相關係數 r"), ("CSI", "有雨日判別 CSI（門檻 1 mm）")]:
        T = L.pivot_table(index=["站名", "方法"], columns="配置", values=col, sort=False)[list(CONFIGS)]
        md += [f"## {title}", "", T.to_markdown(floatfmt="+.1f" if "pct" in col else ".2f"), ""]
    (out / "indep_summary.md").write_text("\n".join(md), encoding="utf-8")

    # 雨量－海拔散點圖
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    for f in ["PingFang TC", "Noto Sans CJK TC", "Microsoft JhengHei", "Heiti TC"]:
        if any(f == x.name for x in matplotlib.font_manager.fontManager.ttflist):
            plt.rcParams["font.family"] = f; break
    fig, ax = plt.subplots(figsize=(7.5, 5.5))
    gmean = Gp.mean().values * 365.25
    ax.scatter(gel, gmean, c="k", marker="s", label="水利署 9 站（實測）", zorder=3)
    for (_, nm), x, y in zip(GAUGES, gel, gmean):
        ax.annotate(nm, (x, y), textcoords="offset points", xytext=(4, 3), fontsize=8)
    ax.scatter(P["海拔_m"], P["實測_mm_yr"], c="tab:red", marker="o", s=60, label="氣象署獨立站（實測）", zorder=4)
    for _, r in P.iterrows():
        ax.annotate(r["站名"], (r["海拔_m"], r["實測_mm_yr"]), textcoords="offset points", xytext=(4, -10),
                    fontsize=8, color="tab:red")
    full = L[L["配置"] == "9站全開"]
    for (m, mk), col in zip([("最近站", "v"), ("IDW", "^"), ("克利金", "D"), ("CAI", "P")],
                            ["tab:blue", "tab:orange", "tab:green", "tab:purple"]):
        s = full[full["方法"] == m]
        ax.scatter(s["海拔_m"], s["est_mm_yr"], marker=mk, facecolors="none", edgecolors=col, s=50,
                   label=f"{m} 估值（9 站全開）")
    zz = np.linspace(0, 2800, 50)
    ax.plot(zz, C(zz), "--", c="gray", lw=1, label="CAI 背景 C(z)（TReAD 1991–2020）")
    ax.set_xlabel("海拔（m）"); ax.set_ylabel(f"年雨量（mm/年，{a.start[:4]}–{a.end[:4]}）")
    ax.legend(fontsize=7.5, loc="upper left"); ax.grid(alpha=.3)
    fig.tight_layout(); fig.savefig(out / "fig_rain_elev.png", dpi=200)
    print((out / "indep_summary.md").read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
