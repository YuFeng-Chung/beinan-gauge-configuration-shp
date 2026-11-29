"""比較向陽(2) 原檔與修正版的台東大橋流量（由 run_fix_check.sh 呼叫）。
輸出 data_fix/fix_impact.csv 與 fix_impact.md。"""
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
A = HERE.parent / "results"
B = A / "xiangyang_fix"
NAMES = {"111111111": "9站全開", "111111011": "缺霧鹿", "000010010": "只留台東＋向陽"}


def stats(q):
    q = q["2017-01-01":"2023-07-01"]
    return {"平均流量": q.mean(), "Q80": q.quantile(0.20), "Q90": q.quantile(0.10),
            "2018-10/11 平均": q["2018-10-01":"2018-11-30"].mean(), "2022 平均": q["2022"].mean()}


rows = []
for m in ["nearest", "idw"]:
    for c, nm in NAMES.items():
        fa, fb = A / f"fixchk_{m}" / f"{c}.csv", B / f"fixchk_{m}" / f"{c}.csv"
        if not (fa.exists() and fb.exists()):
            print("缺檔：", fa if not fa.exists() else fb); continue
        qa = pd.read_csv(fa, index_col=0, parse_dates=True).iloc[:, 0]
        qb = pd.read_csv(fb, index_col=0, parse_dates=True).iloc[:, 0]
        sa, sb = stats(qa), stats(qb)
        for k in sa:
            rows.append(dict(方法=m, 組合=nm, 指標=k, 原檔_cms=sa[k], 修正_cms=sb[k],
                             差_pct=(sb[k] / sa[k] - 1) * 100))
D = pd.DataFrame(rows)
if D.empty:
    raise SystemExit("沒有可比較的結果：SWAT+ 各組都沒跑成功，請看 ~/RGNS_runs/fixchk_*/*/run.log")
D.to_csv(HERE / "fix_impact.csv", index=False, encoding="utf-8-sig", float_format="%.4g")
T = D.pivot_table(index=["方法", "組合"], columns="指標", values="差_pct", sort=False)
(HERE / "fix_impact.md").write_text("# 向陽(2) 修正對台東大橋流量的影響（%）\n\n" + T.to_markdown(floatfmt="+.2f") + "\n",
                                    encoding="utf-8")
print(T.round(2).to_string())
