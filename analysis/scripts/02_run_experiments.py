"""批次跑減站實驗。

例：
  # 最近站，四個高山站分組 × 各站數，每層抽 3 組（IDW 對照用的代表性組合）
  python scripts/02_run_experiments.py --method nearest --design strata --per-stratum 3 --tag nn_rep
  python scripts/02_run_experiments.py --method idw     --design strata --per-stratum 3 --tag idw_rep
  # 基準敏感度：PLAPS 打開
  python scripts/02_run_experiments.py --method nearest --design full9 --plaps 1 --tag plaps_on
  # 全部 511 組
  python scripts/02_run_experiments.py --method idw --design all --tag idw_all --jobs 6

每組輸出 results/<tag>/<combo>.csv（出口逐日流量），以及 results/<tag>/summary.csv。
已完成的組合會跳過，可中斷後續跑。
"""
import _common  # noqa: F401
import argparse
import random
from concurrent.futures import ProcessPoolExecutor, as_completed

import pandas as pd

from rgns import metrics, run
from rgns import swat_io as io
from rgns.config import Config, all_combos, combo_id
from rgns.shapley import config_group

ap = argparse.ArgumentParser()
ap.add_argument("--method", choices=["nearest", "idw"], default="nearest")
ap.add_argument("--design", choices=["all", "strata", "full9", "list"], default="strata")
ap.add_argument("--per-stratum", type=int, default=3)
ap.add_argument("--combos", nargs="*", help="--design list 時給 9 位元組合碼")
ap.add_argument("--plaps", type=float, default=None)
ap.add_argument("--idw-power", type=float, default=2.0)
ap.add_argument("--jobs", type=int, default=1)
ap.add_argument("--tag", required=True)
ap.add_argument("--keep-runs", action="store_true", help="保留模擬資料夾（預設刪除以省空間）")
ap.add_argument("--seed", type=int, default=2026)
a = ap.parse_args()

cfg = Config()
order = cfg.station_names
combos = all_combos(order)
if a.design == "full9":
    combos = [order]
elif a.design == "list":
    combos = [[n for n, b in zip(order, c) if b == "1"] for c in a.combos]
elif a.design == "strata":
    df = pd.DataFrame([{n: int(n in c) for n in order} for c in combos])
    df["k"] = df.sum(axis=1)
    df["config"] = config_group(df, cfg.high)
    rnd = random.Random(a.seed)
    pick = []
    for _, g in df.groupby(["k", "config"]):
        idx = list(g.index); rnd.shuffle(idx)
        pick += idx[: a.per_stratum]
    combos = [combos[i] for i in sorted(pick)]  # k=9 只有一組（基準），一定會被選到

out = cfg.path("results") / a.tag
out.mkdir(parents=True, exist_ok=True)
root = run.run_root(cfg.raw["paths"]["run_root"]) / a.tag
if __name__ == "__main__":
    print(f"{len(combos)} 組，方法 {a.method}，輸出 {out}")


def one(retained):
    cid = combo_id(retained, order)
    f = out / f"{cid}.csv"
    if f.exists():
        return cid, "skip"
    rd = root / cid
    run.prepare(cfg.path("txtinout"), rd, retained=[cfg.name_to_file[n] for n in retained],
                all_gauges=cfg.gauge_files, method=a.method, idw_power=a.idw_power, plaps=a.plaps)
    sec = run.execute(rd, cfg.path("swat_exe"))
    run.collect(rd, cfg.outlet, f, cleanup=not a.keep_runs)
    return cid, f"{sec:.0f}s"


def main():
  with ProcessPoolExecutor(max_workers=a.jobs) as ex:
    futs = [ex.submit(one, c) for c in combos]
    for i, fu in enumerate(as_completed(futs), 1):
        try:
            cid, msg = fu.result()
            print(f"[{i}/{len(combos)}] {cid} {msg}")
        except Exception as e:  # 單組失敗不中斷整批
            print(f"[{i}/{len(combos)}] 失敗：{e}")
  summarize()


def summarize():
  # 對學生基準算指標（沒有學生基準輸出時略過，不影響各組流量檔）
  if not cfg.path("baseline_channel_day").exists():
      print("略過 summary：找不到", cfg.path("baseline_channel_day")); return
  ref = io.read_daily_output(cfg.path("baseline_channel_day"), names=[cfg.outlet], cols=["flo_out"])
  ref = ref.set_index("date")["flo_out"].loc[cfg.start:cfg.end]
  rows = []
  for f in sorted(out.glob("[01]*.csv")):
      q = pd.read_csv(f, index_col=0, parse_dates=True)["q"].loc[cfg.start:cfg.end]
      rows.append(dict(combo=f.stem, **{n: int(b) for n, b in zip(order, f.stem)},
                       k=f.stem.count("1"), **metrics.summary(q, ref)))
  pd.DataFrame(rows).to_csv(out / "summary.csv", index=False, encoding="utf-8-sig")
  print("完成：", out / "summary.csv")


if __name__ == "__main__":
    main()
