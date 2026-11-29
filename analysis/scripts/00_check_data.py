"""檢查學生交來的資料是否齊全，並列出關鍵檔案的內容摘要。

用法：python scripts/00_check_data.py
"""
import _common  # noqa: F401
from pathlib import Path

import pandas as pd

from rgns import swat_io as io
from rgns.config import Config, ROOT

cfg = Config()
ok = True


def check(label, cond, detail=""):
    global ok
    ok &= bool(cond)
    print(f"[{'OK' if cond else '缺'}] {label}" + (f"　{detail}" if detail else ""))


tx = cfg.path("txtinout")
check("基準版 TxtInOut", (tx / "file.cio").exists(), str(tx))
if (tx / "file.cio").exists():
    for f in ("weather-sta.cli", "pcp.cli", "parameters.bsn", "print.prt", "time.sim"):
        check(f, (tx / f).exists())
    for g in cfg.gauge_files:
        check(f"雨量檔 {g}（{cfg.file_to_name[g]}）", (tx / g).exists())
    _, sta = io.read_weather_sta(tx / "weather-sta.cli")
    check("氣象站點數", len(sta) > 0, f"{len(sta)} 個（報告為 442）")
    print("　目前分配：", sta["pcp"].value_counts().to_dict())
    print("　plaps =", io.get_bsn_param(tx / "parameters.bsn", "plaps"),
          "　tlaps =", io.get_bsn_param(tx / "parameters.bsn", "tlaps"))
    print("　time.sim：", " ".join((tx / "time.sim").read_text().split()[-5:]))

exe = cfg.path("swat_exe")
check("SWAT+ 執行檔", exe.exists() or Path(str(exe) + ".exe").exists(), str(exe))

b = cfg.path("baseline_channel_day")
check("學生的基準輸出 channel_sd_day.txt", b.exists(), str(b))
if b.exists():
    print("　學生使用的 SWAT+ 版本：", io.output_version(b))

c = cfg.path("combo_metrics_csv")
check("511 組結果表", c.exists(), str(c))
if c.exists():
    df = pd.read_csv(c)
    print(f"　{len(df)} 列；欄位：{list(df.columns)}")

raw = ROOT.parent / "RawData"
print("\nRawData 內容：")
for p in sorted(raw.rglob("*")):
    if p.is_file() and not p.name.startswith("."):
        print(f"　{p.relative_to(raw)}　{p.stat().st_size / 1e6:.1f} MB")
print("\n全部齊全" if ok else "\n仍有缺漏，見上方「缺」")
