"""
三情境統計補算：S1 既有電廠（原固定設計）、S2 規劃電廠（原重新設計）、S3 完工情境（輕量，幾秒內跑完）
S3 取自 out_sites/<方法>_場址_兩口徑.csv 的 完工情境_總偏差_pct（需先跑 redesign_sites_yearly.py）

內容：假門檻曲線、ANOVA（站數 vs 配置）、精確 Shapley value、誤差傳遞斜率（最近站）、
      四方法 × 三情境四組中位數。三情境並列輸出，最後列出「結論是否因口徑改變」的對照。

用法（Mac 或 PC）：
    cd "<專案資料夾>/analysis/redesign"
    python both_designs_stats.py
需要套件：pandas numpy statsmodels matplotlib
輸出：analysis/redesign/out_stats/
"""
from pathlib import Path
import itertools, math, numpy as np, pandas as pd
import statsmodels.formula.api as smf, statsmodels.api as sm
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
R = HERE.parent.parent / 'RawData' / 'RawData(claude整理)' / 'results'
OUT = HERE / 'out_stats'; OUT.mkdir(exist_ok=True)
plt.rcParams.update({'font.sans-serif': ['Noto Sans CJK TC', 'PingFang TC', 'Heiti TC', 'Microsoft JhengHei', 'Arial Unicode MS', 'DejaVu Sans'],
                     'axes.unicode_minus': False, 'font.size': 9})
G = ['兩站都在', '缺向陽', '缺霧鹿', '兩站都缺']
COL = {'S1既有電廠': '固定設計_年發電量偏差_%', 'S2規劃電廠': '重新設計_年發電量偏差_%', 'S3完工情境': '完工情境_年發電量偏差_%'}  # 前兩個為 results/09 原欄名，勿改
FILES = {'最近站': '01_最近站_各組合發電偏差.csv', 'IDW': '02_IDW_各組合發電偏差.csv',
         'Kriging': '03_Kriging_各組合發電偏差.csv', 'CAI': '04_CAI地形輔助_各組合發電偏差.csv'}
GN = ['電光', '利吉', '鹿鳴橋', '上里', '台東', '武陵', '霧鹿', '向陽', '新武']   # mask 第 0–8 位元

combo = pd.read_csv(R / '01_組合對照表_511組.csv', encoding='utf-8-sig')
dup = set(combo.loc[combo['最近站法_結果與此組完全相同'].notna(), 'mask'])
lines = []
def log(s=''):
    print(s); lines.append(s)

def anova(d, col):
    d = d.assign(a=d[col].abs(), k=d['保留站數k'], g=d['高山站分組'])
    a = sm.stats.anova_lm(smf.ols('a~C(k)+C(g)', d).fit(), typ=2)
    pe = lambda r: a.loc[r, 'sum_sq'] / (a.loc[r, 'sum_sq'] + a.loc['Residual', 'sum_sq'])
    return dict(R2站數=smf.ols('a~C(k)', d).fit().rsquared, R2配置=smf.ols('a~C(g)', d).fit().rsquared,
                偏eta2站數=pe('C(k)'), 偏eta2配置=pe('C(g)'), p站數=a.loc['C(k)', 'PR(>F)'])

# ---------- 1. 四方法 × 兩口徑：四組中位數與 ANOVA ----------
rows = []; data = {}
for meth, f in FILES.items():
    d = pd.read_csv(R / '09_延伸分析結果_供參考' / f, encoding='utf-8-sig')
    s3 = HERE / 'out_sites' / f.replace('_各組合發電偏差.csv', '_場址_兩口徑.csv')
    if not s3.exists(): raise SystemExit(f'找不到 {s3}，請先跑 redesign_sites_yearly.py')
    s3 = pd.read_csv(s3, encoding='utf-8-sig')[['mask', '完工情境_總偏差_pct']].rename(columns={'完工情境_總偏差_pct': '完工情境_年發電量偏差_%'})
    d = d.merge(s3, on='mask', how='left'); assert d['完工情境_年發電量偏差_%'].notna().all(), f'{meth} S3 有缺組合'
    data[meth] = d.copy()
    ds = d[d['mask'] != 511]
    if meth == '最近站': ds = ds[~ds['mask'].isin(dup)]
    for lab, col in COL.items():
        med = ds.groupby('高山站分組')[col].median().reindex(G)
        rows.append(dict(方法=meth, 情境=lab, n=len(ds), **med.round(1).to_dict(), **{k: round(v, 4) for k, v in anova(ds, col).items()}))
T1 = pd.DataFrame(rows); T1.to_csv(OUT / 'T1_四方法三情境_中位數與ANOVA.csv', index=False, encoding='utf-8-sig')
log('== T1 四方法 × 三情境 =='); log(T1.to_string(index=False))

# ---------- 2. 假門檻曲線（最近站）：全部 510 組 與 去重 383 組 兩種算法 ----------
d_all = data['最近站']; d_all = d_all[d_all['mask'] != 511]
d = d_all[~d_all['mask'].isin(dup)]
T2 = []
fig, ax = plt.subplots(2, 3, figsize=(14, 7), sharey=True)
for r_, (pop, dd) in enumerate([('全部510組', d_all), ('去重383組', d)]):
    for c_, (lab, col) in enumerate(COL.items()):
        a = dd.assign(a=dd[col].abs()); axx = ax[r_, c_]
        allm = a.groupby('保留站數k')['a'].median()
        axx.plot(allm.index, allm.values, 'k--', label='不分組')
        for g in G:
            s_ = a[a['高山站分組'] == g].groupby('保留站數k')['a'].median()
            axx.plot(s_.index, s_.values, marker='o', ms=3, label=g)
            T2 += [dict(母體=pop, 情境=lab, 組=g, k=k, 中位數=v) for k, v in s_.items()]
        T2 += [dict(母體=pop, 情境=lab, 組='不分組', k=k, 中位數=v) for k, v in allm.items()]
        both = (a['高山站分組'] == '兩站都在').groupby(a['保留站數k']).mean() * 100
        T2 += [dict(母體=pop, 情境=lab, 組='兩站都在比例_pct', k=k, 中位數=v) for k, v in both.items()]
        axx.set_title(f'{pop}・{lab}', fontsize=9); axx.set_xlabel('保留站數 k')
ax[0, 0].set_ylabel('|年發電量偏差| 中位數 (%)'); ax[1, 0].set_ylabel('|年發電量偏差| 中位數 (%)'); ax[0, 2].legend(fontsize=7)
fig.tight_layout(); fig.savefig(OUT / 'F1_假門檻_三情境兩母體.png', dpi=200)
T2 = pd.DataFrame(T2); T2.to_csv(OUT / 'T2_假門檻_三情境兩母體.csv', index=False, encoding='utf-8-sig')
log('\n== T2 不分組 |偏差| 中位數與「兩站都在」比例 ==')
for pop in ['全部510組', '去重383組']:
    for lab in COL:
        t = T2[(T2['母體'] == pop) & (T2['情境'] == lab)]
        med = t[t['組'] == '不分組'].set_index('k')['中位數'].round(1).to_dict()
        pr = t[t['組'] == '兩站都在比例_pct'].set_index('k')['中位數'].round(0).to_dict()
        log(f'{pop} {lab}: 中位數 {med}'); log(f'   兩站都在比例 {pr}')

# ---------- 3. 精確 Shapley（511 子集，空集合排除後重新正規化） ----------
def shapley(v):  # v: dict mask->value，v(S) = -|err(S)|
    n = 9; phi = np.zeros(n)
    for i in range(n):
        tot = 0; wsum = 0
        for m in range(512):
            if m >> i & 1: continue
            if m == 0: continue                     # 空集合不定義
            s = bin(m).count('1')
            w = math.factorial(s) * math.factorial(n - s - 1) / math.factorial(n)
            tot += w * (v[m | 1 << i] - v[m]); wsum += w
        phi[i] = tot / wsum
    return phi
dall = data['最近站'].set_index('mask')
T3 = []
for lab, col in COL.items():
    v = {m: -abs(dall.loc[m, col]) if m != 511 else 0.0 for m in range(1, 512)}
    phi = shapley(v); share = phi / np.abs(phi).sum() * 100
    for i, g in enumerate(GN):
        T3.append(dict(情境=lab, 站=g, Shapley=phi[i], 占比_pct=share[i]))
T3 = pd.DataFrame(T3); T3.to_csv(OUT / 'T3_Shapley_三情境.csv', index=False, encoding='utf-8-sig')
log('\n== T3 Shapley 占比（%） ==')
log(T3.pivot(index='站', columns='情境', values='占比_pct').round(1).sort_values('S2規劃電廠', ascending=False).to_string())

# ---------- 4. 誤差傳遞斜率（最近站，雨量 → 發電） ----------
three = pd.read_csv(R / '02_全部組合_三層指標_最近站.csv', encoding='utf-8-sig')[['mask', '面雨量偏差_pct']]
d4 = d[d['mask'] != 511].merge(three, on='mask')
T4 = []
for lab, col in COL.items():
    x, y = d4['面雨量偏差_pct'], d4[col]
    b = np.polyfit(x, y, 1)[0]; lo = np.polyfit(x[x < 0], y[x < 0], 1)[0]; hi = np.polyfit(x[x > 0], y[x > 0], 1)[0]
    r2 = np.corrcoef(x, y)[0, 1] ** 2
    T4.append(dict(情境=lab, 斜率=b, 低估側=lo, 高估側=hi, R2=r2, 不對稱比=lo / hi))
T4 = pd.DataFrame(T4); T4.to_csv(OUT / 'T4_傳遞斜率_三情境.csv', index=False, encoding='utf-8-sig')
log('\n== T4 雨量 → 年發電量 斜率 =='); log(T4.round(3).to_string(index=False))

# ---------- 5. 兩口徑一致性 ----------
cc = d[list(COL.values())].corr().round(3); cc.index = cc.columns = list(COL)
log('\n== 三情境逐組相關（最近站 383 組）=='); log(cc.to_string())
(OUT / '摘要.txt').write_text('\n'.join(lines), encoding='utf-8')
print('\n輸出在', OUT)
