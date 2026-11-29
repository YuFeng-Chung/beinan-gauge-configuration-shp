"""Table S7 補充 (b)–(d) 與正文 §3.5 分配方法段引用數字的來源。2026-11-29, claude-chat.
輸入：out_sites/0X_*_場址_兩口徑.csv、out_stats/T5_Shapley_四方法.csv、../extra/C_逐年停機/C_四法S3逐年停機中位數.csv、
      RawData/RawData(claude整理)/results/09_延伸分析結果_供參考/0[45]_CAI*_各組合發電偏差.csv
輸出：out_stats/T7_TableS7補充.csv（長表，欄位 panel, 方法, 組, 情境, 項目, 值）
母體：最近站排除重複遮罩（最近站重複組）與 m511；其餘方法排除 m511。
"""
import pandas as pd, numpy as np
from pathlib import Path
H = Path(__file__).resolve().parent; RES = H.parents[1] / 'RawData' / 'RawData(claude整理)' / 'results' / '09_延伸分析結果_供參考'
M = {'01_最近站': '最近站', '02_IDW': 'IDW', '03_Kriging': '克利金', '04_CAI地形輔助': 'CAI'}
S = {'S1': '既有電廠_總偏差_pct', 'S2': '規劃電廠_總偏差_pct', 'S3': '完工情境_總偏差_pct'}
rows = []
def load(stem):
    d = pd.read_csv(H / 'out_sites' / f'{stem}_場址_兩口徑.csv', encoding='utf-8-sig'); d = d[d['mask'] != 511]
    return d[~d['最近站重複組']] if stem == '01_最近站' else d
# (b) 依保留站數：IDW、克利金兩站皆保留 S1/S2；CAI 缺向陽 S2
for stem, grp, scs in [('02_IDW', '兩站都在', ['S1', 'S2']), ('03_Kriging', '兩站都在', ['S1', 'S2']), ('04_CAI地形輔助', '缺向陽', ['S2'])]:
    d = load(stem); d = d[d['高山站分組'] == grp]
    for sc in scs:
        for k, v in d.groupby('保留站數k')[S[sc]].median().items():
            rows.append(dict(panel='b', 方法=M[stem], 組=grp, 情境=sc, 項目=f'k={k}', 值=v))
# (c) 霧鹿、向陽精確 Shapley 占比（排除空集合）
t5 = pd.read_csv(H / 'out_stats' / 'T5_Shapley_四方法.csv', encoding='utf-8-sig')
t5 = t5[(t5['空集合參照'] == '排除空集合') & t5['站'].isin(['霧鹿', '向陽']) & t5['情境'].isin(['S2', 'S3'])]
for _, r in t5.iterrows():
    rows.append(dict(panel='c', 方法={'Kriging': '克利金'}.get(r['方法'], r['方法']), 組='', 情境=r['情境'], 項目=r['站'], 值=r['占比_pct']))
# (d) 缺霧鹿 S3 年停機天數變化中位數
c = pd.read_csv(H.parent / 'extra' / 'C_逐年停機' / 'C_四法S3逐年停機中位數.csv', encoding='utf-8-sig')
for _, r in c[c['高山站分組'] == '缺霧鹿'].iterrows():
    rows.append(dict(panel='d', 方法=M[r['方法']], 組='缺霧鹿', 情境='S3', 項目=str(r['年']), 值=r['S3停機天數變化中位數']))
# 註：CAI 保序背景 m383；最近站組間相關
a = pd.read_csv(RES / '05_CAI保序背景_7組_各組合發電偏差.csv', encoding='utf-8-sig').set_index('mask')
b = pd.read_csv(RES / '04_CAI地形輔助_各組合發電偏差.csv', encoding='utf-8-sig').set_index('mask')
rows.append(dict(panel='note', 方法='CAI', 組='缺向陽 m383', 情境='S2', 項目='線性背景', 值=b.loc[383, '重新設計_年發電量偏差_%']))
rows.append(dict(panel='note', 方法='CAI', 組='缺向陽 m383', 情境='S2', 項目='保序背景', 值=a.loc[383, '重新設計_年發電量偏差_%']))
for stem in M:
    d = load(stem); cc = d[list(S.values())].corr()
    for x, y in [('S1', 'S2'), ('S1', 'S3'), ('S2', 'S3')]:
        rows.append(dict(panel='corr', 方法=M[stem], 組='全部', 情境=f'{x}-{y}', 項目='r', 值=cc.loc[S[x], S[y]]))
out = pd.DataFrame(rows); out.to_csv(H / 'out_stats' / 'T7_TableS7補充.csv', index=False, encoding='utf-8-sig', float_format='%.4f')
print(out.round(2).to_string())
