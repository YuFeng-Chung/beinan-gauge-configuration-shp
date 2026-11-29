"""工具包自我測試：用合成資料檢查統計程式，用 SWAT+ 官方範例（Ames_sub1）檢查換雨量流程。

用法：python tests/test_toolkit.py [SWAT+執行檔] [Ames_sub1 資料夾]
沒有提供執行檔時只跑統計測試。
"""
import shutil
import sys
import tempfile
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from rgns import assign, run, shapley, propagation, sites  # noqa: E402
from rgns import swat_io as io  # noqa: E402

ST = ["向陽", "霧鹿", "新武", "武陵", "上里", "電光", "鹿鳴", "利吉", "台東"]


def synthetic_combos(seed=1):
    """合成 511 組：誤差主要由「是否同時有向陽、霧鹿」決定，站數只有很小的影響；台東無作用。"""
    rng = np.random.default_rng(seed)
    rows = []
    for k in range(9, 0, -1):
        for c in combinations(ST, k):
            r = {s: int(s in c) for s in ST}
            both = r["向陽"] and r["霧鹿"]
            rain = (0 if both else (-10 if r["霧鹿"] else (12 if r["向陽"] else -9))) + rng.normal(0, 0.5) - 0.2 * (k - 5) * (not both)
            flow = 1.8 * rain + rng.normal(0, 0.5)
            r.update(rain_err=rain, flow_err=flow, energy_err=2.0 * rain + rng.normal(0, 0.5))
            rows.append(r)
    df = pd.DataFrame(rows)
    # 讓台東完全沒作用：有/沒有台東的成對組合結果相同
    others = [s for s in ST if s != "台東"]
    base = df[df["台東"] == 0].set_index(others)
    m = (df["台東"] == 1) & (df[others].sum(axis=1) > 0)   # 只留台東的那組沒有對照
    for col in ("rain_err", "flow_err", "energy_err"):
        df.loc[m, col] = base.loc[[tuple(r) for r in df.loc[m, others].to_numpy()], col].to_numpy()
    return df


def test_stats():
    df = synthetic_combos()
    assert len(df) == 511
    phi = shapley.exact_shapley(df, ST, "energy_err", "worst_single")
    full = -abs(df[df[ST].sum(axis=1) == 9]["energy_err"].iloc[0])
    worst = min(-abs(df[(df[ST].sum(axis=1) == 1) & (df[s] == 1)]["energy_err"].iloc[0]) for s in ST)
    assert abs(phi.sum() - (full - worst)) < 1e-9, "Shapley 效率性不成立"
    assert set(phi.index[:2]) == {"向陽", "霧鹿"}, phi
    phi_ex = shapley.exact_shapley(df, ST, "energy_err")
    assert set(phi_ex.index[:2]) == {"向陽", "霧鹿"}
    assert abs(phi_ex["台東"]) < 1e-9, "無作用的站 Shapley 應為 0"

    av = shapley.anova_config_vs_count(df, ST, ["向陽", "霧鹿"], "energy_err")
    assert av.attrs["r2_config_only"] > 0.9 > av.attrs["r2_count_only"] + 0.3, av.attrs
    assert shapley.duplicate_pairs(df, ST, "台東", ["energy_err"]) == 255

    r = propagation.propagation_slope(df, "rain_err", "flow_err", ST, n_boot=300)
    assert abs(r["slope"] - 1.8) < 0.05 and r["r2"] > 0.95, r
    lo, hi = r["jackknife_ci"]
    assert lo < r["slope"] < hi

    # 場址排名：10 個場址，組合 A 與基準相同，組合 B 打亂前段
    E = pd.DataFrame({"111111111": np.arange(20, 0, -1.0)}, index=[f"s{i}" for i in range(20)])
    E["011111111"] = E["111111111"]
    E["101111111"] = E["111111111"][::-1].to_numpy()
    ra = sites.ranking_agreement(E, "111111111")
    assert ra.loc["011111111", "top_overlap"] == 10 and ra.loc["101111111", "spearman"] < -0.99
    print("統計測試通過：Shapley 效率性、ANOVA 分辨配置/站數、台東重複 255 對、斜率與 CI、排名指標")


def test_idw_math():
    wst = pd.DataFrame({"lat": [23.0, 23.1], "lon": [121.0, 121.1], "elev": [0, 0]}, index=["a", "b"])
    g = pd.DataFrame({"lat": [23.0, 23.2], "lon": [121.0, 121.2], "elev": [0, 0]}, index=["g1", "g2"])
    w = assign.idw_weights(wst, g, ["g1", "g2"])
    rain = pd.DataFrame({"g1": [10.0, np.nan, np.nan], "g2": [20.0, 30.0, np.nan]},
                        index=pd.date_range("2020-01-01", periods=3))
    est = assign.idw_series(w, rain)
    assert abs(est.loc["2020-01-01", "a"] - 10.0) < 1e-3  # 與 g1 重合
    assert abs(est.loc["2020-01-01", "b"] - 15.0) < 0.05  # 近似等距（球面距離略有差異）
    assert np.allclose(est.loc["2020-01-02"], 30.0)      # g1 缺測時只用 g2
    assert est.loc["2020-01-03"].isna().all()             # 全缺測 → -99
    assert assign.nearest(wst, g, ["g1", "g2"])["a"] == "g1"
    assert assign.nearest(wst, g, ["g2"]).eq("g2").all()
    print("IDW／最近站測試通過")


def test_swat(exe: Path, ames: Path):
    """在官方範例上換雨量：做 3 個假雨量站（原雨量 ×0.5、×1、×2），檢查分配與流域雨量。"""
    tmp = Path(tempfile.mkdtemp())
    tx = tmp / "TxtInOut"
    shutil.copytree(ames, tx)
    cf = io.read_climate(tx / "ames.pcp")
    s = cf.series.replace(io.MISSING, np.nan)
    gauges = {"g_half.pcp": (0.5, cf.lat + 1, cf.lon), "g_one.pcp": (1.0, cf.lat, cf.lon + 0.01),
              "g_two.pcp": (2.0, cf.lat - 0.5, cf.lon)}
    for f, (m, la, lo) in gauges.items():
        io.write_pcp(tx / f, f, la, lo, cf.elev, s * m)
    title, _ = io.read_cli_list(tx / "pcp.cli")
    io.write_cli_list(tx / "pcp.cli", title, list(gauges))
    t, sta = io.read_weather_sta(tx / "weather-sta.cli")
    sta["pcp"] = "g_one.pcp"
    io.write_weather_sta(tx / "weather-sta.cli", t, sta)

    rain = {}
    for tag, kw in {"base": {}, "nn_half_two": dict(retained=["g_half.pcp", "g_two.pcp"], method="nearest"),
                    "idw_all": dict(retained=list(gauges), method="idw"),
                    "plaps": dict(plaps=1.0)}.items():
        rd = run.prepare(tx, tmp / tag, all_gauges=list(gauges), daily_objects=("basin_wb",), **kw)
        run.execute(rd, exe)
        wb = io.read_daily_output(rd / "basin_wb_day.txt", cols=["precip"])
        rain[tag] = wb["precip"].sum()
    # wst 在 Ames 原座標：最近站為 g_one；拿掉 g_one 後最近者為 g_two（距 0.5° < 1°）
    assert abs(rain["nn_half_two"] / rain["base"] - 2.0) < 0.02, rain
    assert 1.0 < rain["idw_all"] / rain["base"] < 1.1, rain   # g_one 很近，權重主導
    assert io.get_bsn_param(tmp / "plaps" / "parameters.bsn", "plaps") == "1.00000"
    assert io.read_weather_sta(tx / "weather-sta.cli")[1]["pcp"].iloc[0] == "g_one.pcp", "原始檔被改動"
    shutil.rmtree(tmp)
    print("SWAT+ 流程測試通過：最近站換站、IDW、參數修改都正確，原始 TxtInOut 未被改動", rain)


if __name__ == "__main__":
    test_stats()
    test_idw_math()
    if len(sys.argv) >= 3:
        test_swat(Path(sys.argv[1]), Path(sys.argv[2]))
