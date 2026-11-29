"""E15 敏感度：把多個率定版本並排比較（未率定、主案、排除 2019 A/B…）。
用法：python3 e15_versions.py <out_dir> <名稱1>=<compare_dir1> [<名稱2>=<compare_dir2> ...]
每個 compare_dir 是 e15_compare.py 的輸出（內含 E15_逐組_率定前後.csv）；
「未率定」欄取自第一個 compare_dir 的 *_未率定 欄。
輸出：E15_版本比較.txt、E15_版本比較_逐組.csv
"""
import sys, os, numpy as np, pandas as pd
from scipy.stats import pearsonr
OUT = sys.argv[1]; os.makedirs(OUT, exist_ok=True)
pairs = [a.split('=', 1) for a in sys.argv[2:]]
mets = ['S1', 'S2', '對基準_PBIAS', '對基準_Q80誤差_pct', '對基準_Q90誤差_pct', '停機天數變化中位數', 'rho79', 'top10_same']
first = pd.read_csv(f'{pairs[0][1]}/E15_逐組_率定前後.csv', index_col=0)
V = {'未率定': first[[m + '_未率定' for m in mets]].set_axis(mets, axis=1)}
for name, d in pairs:
    t = pd.read_csv(f'{d}/E15_逐組_率定前後.csv', index_col=0)
    assert (t[[m + '_未率定' for m in mets]].values == V['未率定'].values).all() or np.allclose(
        t[[m + '_未率定' for m in mets]].values, V['未率定'].values, equal_nan=True), f'{name} 的未率定欄不一致'
    V[name] = t[[m + '_率定' for m in mets]].set_axis(mets, axis=1)
grp = first['組別']; k = first['k']
names = list(V)
wide = pd.concat({n: V[n] for n in names}, axis=1); wide.columns = [f'{m}_{n}' for n, m in wide.columns]
wide['組別'] = grp; wide['k'] = k; wide.to_csv(f'{OUT}/E15_版本比較_逐組.csv', encoding='utf-8-sig')
keep = first.index != 511
L = []
L.append('[逐組相關 r（Pearson，510 組，不含 m511）]')
for i in range(len(names)):
    for j in range(i + 1, len(names)):
        a, b = names[i], names[j]
        L.append(f'{a} vs {b}: ' + '、'.join(f'{m} {pearsonr(V[a][m][keep], V[b][m][keep])[0]:.3f}' for m in mets))
L.append('\n[四組中位數（' + ' → '.join(names) + '）]')
G = ['兩站都在', '缺向陽', '缺霧鹿', '兩站都缺']
for m in mets:
    L.append(f'{m}: ' + '；'.join(g + ' ' + ' / '.join(f'{V[n][m][keep & (grp == g)].median():.2f}' for n in names) for g in G))
L.append('\n[|偏差| 的 R²：站數 k vs 組別]')
for m in ['S1', 'S2']:
    for n in names:
        a = V[n][m][keep].abs(); tot = ((a - a.mean()) ** 2).sum()
        r2 = lambda g: 1 - ((a - a.groupby(g).transform('mean')) ** 2).sum() / tot
        L.append(f'{m} {n}: R²(k)={r2(k[keep]):.3f}  R²(組別)={r2(grp[keep]):.3f}')
L.append('\n[事先訂的三條判定，對每個率定版本（相對未率定）]')
for n in names[1:]:
    r = pearsonr(V['未率定']['S1'][keep], V[n]['S1'][keep])[0]
    same = all(np.sign(V['未率定']['S1'][keep & (grp == g)].median()) == np.sign(V[n]['S1'][keep & (grp == g)].median()) for g in G[1:])
    a = V[n]['S1'][keep].abs(); tot = ((a - a.mean()) ** 2).sum()
    r2 = lambda g: 1 - ((a - a.groupby(g).transform('mean')) ** 2).sum() / tot
    L.append(f'{n}: r(S1)={r:.3f} {"✓" if r >= .9 else "✗"}；三缺站組方向一致 {"✓" if same else "✗"}；R²組別 {r2(grp[keep]):.3f} vs R²站數 {r2(k[keep]):.3f} {"✓" if r2(grp[keep]) > 2 * r2(k[keep]) else "✗"}')
open(f'{OUT}/E15_版本比較.txt', 'w').write('\n'.join(L) + '\n')
print('\n'.join(L))
