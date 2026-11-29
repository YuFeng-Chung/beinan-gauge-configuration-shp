"""修正水利署向陽(2)（2200P044）疑似記錯的日雨量（使用者 2026-11-21 決定修正）。

依據：氣象署向陽 C0S750 與水利署向陽(2) 同址（0.15 km，日相關 0.996）。
  * 2018-10-18～10-31：水利署官方檔逐日記「無雨」（原始檔即如此，非學生轉檔錯誤），
    同期氣象署向陽 55.5 mm、霧鹿 26 mm、摩天 39 mm。以氣象署向陽逐日值取代。
  * 2022-05-06、07-12、09-14：只有水利署記到 16、12、10 mm，氣象署向陽、霧鹿、摩天皆 ≤0.5 mm。
    以氣象署向陽逐日值取代。
  * 2015-01～2023-07 全期掃描「水利署連續 ≥5 天記 0、氣象署同期 ≥10 mm」只有 2018-10 這一段。
  * 其他兩站量不同的日子（向陽兩站差異日_2017-2023.csv 其餘 21 天）兩站都有雨，視為儀器差異，不改。

RawData/ 不動。輸出：
  analysis/data_fix/xiangyang.pcp           修正後雨量檔（格式同原檔，可直接放進 TxtInOut）
  analysis/data_fix/xiangyang_fix_log.csv   逐日修正紀錄
另可用 --txtinout 與 --out 產生一份修正版 TxtInOut（複製後只換 xiangyang.pcp）：
  python data_fix/make_xiangyang_fix.py --txtinout ~/RGNS_runs/base_TxtInOut --out ~/RGNS_runs/base_TxtInOut_fix
"""
from __future__ import annotations

import argparse
import shutil
import zipfile
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
PROJ = HERE.parents[1]
ZIP = PROJ / "RawData" / "RawData(claude整理)" / "model" / "01_SWATplus模型_9站基準_TxtInOut.zip"
CWA = PROJ / "RawData" / "外部資料_氣象署CODiS_20261121" / "逐日_主要要素" / "C0S750_向陽_逐日_主要要素.csv"
FIX_DATES = list(pd.date_range("2018-10-18", "2018-10-31")) + list(pd.to_datetime(["2022-05-06", "2022-07-12", "2022-09-14"]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--txtinout", help="原基準 TxtInOut 資料夾（只讀）")
    ap.add_argument("--out", help="修正版 TxtInOut 輸出資料夾")
    a = ap.parse_args()

    z = zipfile.ZipFile(ZIP)
    name = next(n for n in z.namelist() if n.endswith("/xiangyang.pcp") or n == "xiangyang.pcp")
    lines = z.read(name).decode().split("\n")
    head, body = lines[:3], [l for l in lines[3:] if l.strip()]
    dates = pd.to_datetime([f"{l.split()[0]}-{int(l.split()[1]):03d}" for l in body], format="%Y-%j")
    vals = pd.Series([float(l.split()[2]) for l in body], index=dates)
    cwa = pd.read_csv(CWA, encoding="utf-8-sig", parse_dates=["date"]).set_index("date")["P_mm"]

    log = []
    new = vals.copy()
    for d in FIX_DATES:
        assert pd.notna(cwa.get(d)), f"氣象署向陽 {d.date()} 缺值"
        new[d] = cwa[d]
        log.append(dict(date=d.date(), 水利署原值_mm=vals[d], 氣象署向陽_mm=cwa[d], 修正後_mm=new[d],
                        理由="水利署連續記無雨、鄰站有雨" if d.year == 2018 else "只有水利署有雨、鄰站皆≤0.5"))

    # 寫回：保留原檔每列的欄寬格式，只改數值欄
    out_lines = head[:]
    for l, d in zip(body, dates):
        if d in FIX_DATES:
            y, j, v = l.split()
            fmt = lambda x: f"{y}{int(j):4d}{x:9.1f}"
            assert fmt(float(v)) == l, f"原檔格式與預期不同：{l!r}"
            l = fmt(new[d])
        out_lines.append(l)
    HERE.mkdir(exist_ok=True)
    (HERE / "xiangyang.pcp").write_text("\n".join(out_lines) + "\n", encoding="utf-8", newline="\n")
    L = pd.DataFrame(log)
    L.to_csv(HERE / "xiangyang_fix_log.csv", index=False, encoding="utf-8-sig")

    # 核對：只有 17 天改變，且重讀後數值正確
    chk = [l for l in (HERE / "xiangyang.pcp").read_text().split("\n")[3:] if l.strip()]
    v2 = pd.Series([float(l.split()[2]) for l in chk], index=dates)
    changed = v2[v2 != vals]
    assert len(chk) == len(body) and set(changed.index) <= set(FIX_DATES) and (v2[FIX_DATES] == new[FIX_DATES]).all()
    yr = pd.DataFrame({"原": vals, "修正": v2}).groupby(dates.year).sum()
    yr["差_mm"] = yr["修正"] - yr["原"]; yr["差_pct"] = yr["差_mm"] / yr["原"] * 100
    print(L.to_string(index=False))
    print(f"\n改變天數 {len(changed)}；淨增 {v2.sum() - vals.sum():+.1f} mm")
    print(yr.round(1).to_string())

    if a.txtinout and a.out:
        src, dst = Path(a.txtinout).expanduser(), Path(a.out).expanduser()
        if dst.exists():
            shutil.rmtree(dst)
        shutil.copytree(src, dst)
        shutil.copy2(HERE / "xiangyang.pcp", dst / "xiangyang.pcp")
        print(f"\n修正版 TxtInOut：{dst}")


if __name__ == "__main__":
    main()
