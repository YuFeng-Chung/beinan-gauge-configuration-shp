"""重現 9 站基準：(1) 檢查最近站規則能否重現 weather-sta.cli；(2) 原封不動跑一次基準，
和學生的基準輸出逐日比對；(3) 回報單次運算時間。

用法：python scripts/01_reproduce_baseline.py
通過標準：雨量分配 0 個不符；出口逐日流量最大差異 < 1e-3 m³/s。
"""
import _common  # noqa: F401
import numpy as np

from rgns import assign, run
from rgns import swat_io as io
from rgns.config import Config

cfg = Config()
tx = cfg.path("txtinout")
out = cfg.path("results"); out.mkdir(parents=True, exist_ok=True)

print("1) 最近站規則檢查（不符的站點數）：", assign.check_editor_rule(tx, cfg.gauge_files))

rd = run.run_root(cfg.raw["paths"]["run_root"]) / "baseline_repro"
run.prepare(tx, rd)
sec = run.execute(rd, cfg.path("swat_exe"))
mine = run.collect(rd, cfg.outlet, out / "baseline_repro_q.csv")["q"]
print(f"2) 基準執行時間：{sec:.0f} 秒（511 組約 {sec * 511 / 3600:.1f} 小時，單核心）")
print("   本機 SWAT+ 版本：", io.output_version(rd / "channel_sd_day.txt"))

ref = io.read_daily_output(cfg.path("baseline_channel_day"), names=[cfg.outlet], cols=["flo_out"])
ref = ref.set_index("date")["flo_out"]
d = (mine - ref).dropna()
print(f"3) 與學生基準比對：{len(d)} 天，最大絕對差 {d.abs().max():.6g} m³/s，"
      f"總量差 {100 * (mine.sum() - ref.sum()) / ref.sum():.4f}%")
print("   ✅ 完全重現" if d.abs().max() < 1e-3 else
      "   ⚠️ 未完全重現：先確認 SWAT+ 小版本與編譯器（官方 Windows 版用 Intel 編譯器）")
