"""RQ4 缺口補強：四種雨量分配法下的 C2（關鍵站，精確 Shapley）與 C4（場址選擇）。
資料：RawData(claude整理)/results/09_延伸分析結果_供參考/0X_*_各組合發電偏差.csv（S1、S2）
      analysis/redesign/out_sites/0X_*_場址_兩口徑.csv（S3 與場址指標）
Shapley 函式與 analysis/redesign/both_designs_stats.py 相同（v(S) = -|偏差|，m511 = 0，空集合排除後重新正規化）。
用法：RGNS_ROOT=<專案根目錄>/ python rq4_gaps.py
"""
import os, math
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(os.environ.get('RGNS_ROOT', Path(__file__).resolve().parents[2]))
R = ROOT / 'RawData' / 'RawData(claude整理)' / 'results'
SITES = ROOT / 'analysis' / 'redesign' / 'out_sites'
OUT = ROOT / 'analysis' / 'redesign' / 'out_stats'; OUT.mkdir(parents=True, exist_ok=True)
G = ['兩站都在', '缺向陽', '缺霧鹿', '兩站都缺']
GN = ['電光', '利吉', '鹿鳴橋', '上里', '台東', '武陵', '霧鹿', '向陽', '新武']
FILES = {'最近站': '01_最近站', 'IDW': '02_IDW', 'Kriging': '03_Kriging', 'CAI': '04_CAI地形輔助'}
COL = {'S1': '固定設計_年發電量偏差_%', 'S2': '重新設計_年發電量偏差_%', 'S3': '完工情境_年發電量偏差_%'}
combo = pd.read_csv(R / '01_組合對照表_511組.csv', encoding='utf-8-sig')
dup = set(combo.loc[combo['最近站法_結果與此組完全相同'].notna(), 'mask'])

def shapley(v, empty=None):
    n = 9; phi = np.zeros(n)
    for i in range(n):
        tot = wsum = 0.0
        for m in range(512):
            if m >> i & 1: continue
            if m == 0 and empty is None: continue
            s = bin(m).count('1')
            w = math.factorial(s) * math.factorial(n - s - 1) / math.factorial(n)
            vm = empty if m == 0 else v[m]
            tot += w * (v[m | 1 << i] - vm); wsum += w
        phi[i] = tot / wsum
    return phi

T5, T6 = [], []
for meth, stem in FILES.items():
    d = pd.read_csv(R / '09_延伸分析結果_供參考' / f'{stem}_各組合發電偏差.csv', encoding='utf-8-sig')
    s = pd.read_csv(SITES / f'{stem}_場址_兩口徑.csv', encoding='utf-8-sig')
    d = d.merge(s[['mask', '完工情境_總偏差_pct']].rename(columns={'完工情境_總偏差_pct': COL['S3']}), on='mask')
    d = d.set_index('mask')
    for sc, col in COL.items():
        v = {m: (-abs(d.loc[m, col]) if m != 511 else 0.0) for m in range(1, 512)}
        for ref, empty in [('排除空集合', None), ('最差單站', min(v[1 << i] for i in range(9)))]:
            phi = shapley(v, empty); share = phi / np.abs(phi).sum() * 100
            rank = (-share).argsort().argsort() + 1
            for i, g in enumerate(GN):
                T5.append(dict(方法=meth, 情境=sc, 空集合參照=ref, 站=g, Shapley=phi[i], 占比_pct=share[i], 排名=int(rank[i])))
    # C4 場址指標
    ss = s[s['mask'] != 511]
    if meth == '最近站': ss = ss[~ss['mask'].isin(dup)]
    for g in G:
        t = ss[ss['高山站分組'] == g]
        T6.append(dict(方法=meth, 組=g, n=len(t),
                       S2場址數=t['規劃電廠_場址數'].median(), S2精確率=t['規劃電廠_精確率'].median(),
                       S2召回率=t['規劃電廠_召回率'].median(), S2排名rho=t['規劃電廠_共同場址排名rho'].median(),
                       S2前10重疊=t['規劃電廠_前10重疊'].median(),
                       S1排名rho=t['既有電廠_排名rho'].median(), S1場址誤差中位數_pct=t['既有電廠_場址誤差中位數_pct'].median()))
T5 = pd.DataFrame(T5); T6 = pd.DataFrame(T6)
T5.to_csv(OUT / 'T5_Shapley_四方法.csv', index=False, encoding='utf-8-sig')
T6.to_csv(OUT / 'T6_場址_四方法.csv', index=False, encoding='utf-8-sig')
if __name__ == '__main__':
    pd.set_option('display.width', 200)
    for sc in ['S2', 'S3']:
        p = T5[(T5['情境'] == sc) & (T5['空集合參照'] == '排除空集合')].pivot(index='站', columns='方法', values='占比_pct')[list(FILES)]
        print(f'\n== Shapley 占比 {sc}（排除空集合）=='); print(p.round(1).sort_values('最近站', ascending=False))
        p = T5[(T5['情境'] == sc) & (T5['空集合參照'] == '最差單站')].pivot(index='站', columns='方法', values='排名')[list(FILES)]
        print(f'-- 排名（最差單站參照）{sc}'); print(p.loc[['霧鹿', '向陽']])
    print('\n== 場址指標（中位數）=='); print(T6.round(3).to_string(index=False))
