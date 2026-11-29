"""E10 三情境：第二基準（上里負責區換 TReAD）vs 原基準，71 組（最近站法）。
發電規則與 redesign_sites_yearly.py 相同。原基準的逐組結果取自 out_sites/01_最近站_場址_兩口徑.csv。
用法：python3 e10_three.py <allcha 資料夾> <原基準 csv> <輸出資料夾>
"""
import sys, glob, os, re, numpy as np, pandas as pd
import statsmodels.formula.api as smf, statsmodels.api as sm
HERE = os.path.dirname(os.path.abspath(__file__))
ETA = 0.7
def group(m): return {(1, 1): '兩站都在', (1, 0): '缺向陽', (0, 1): '缺霧鹿', (0, 0): '兩站都缺'}[(m >> 6 & 1, m >> 7 & 1)]
def minf(h, qd):
    out = np.full(h.shape, np.nan); ok = (h >= 2) & (qd >= 0.1)
    pel = ok & (h >= 50) & (qd <= 3); kap = ok & ~pel & (h <= 40) & (qd >= 5)
    cf = ok & ~pel & ~kap & (h >= 5) & (h <= 200); fr = ok & ~pel & ~kap & ~cf & (h > 200); rest = ok & ~pel & ~kap & ~cf & ~fr
    out[pel] = .2; out[kap] = .2; out[cf] = 1 / 6; out[fr] = .5; out[rest] = .2; return out
def design(Q, H):
    qd = np.percentile(Q, 70, axis=1); qr = np.percentile(Q, 5, axis=1); mf = minf(H, qd); sel = ~np.isnan(mf) & (qd > qr)
    return np.where(sel)[0], qd[sel], qr[sel], mf[sel]
def daily_power(Q, qd, qr, h, mf):
    qu = np.minimum(qd[:, None], np.maximum(0, Q - qr[:, None]))
    qu = np.where(qu < (mf * qd)[:, None], 0, qu)
    return 9.81 * ETA * qu * h[:, None]

def energy(Q, qd, qr, h, mf):
    return daily_power(Q, qd, qr, h, mf).sum()

def main():
    D, ORIG, OUT = sys.argv[1:4]
    os.makedirs(OUT, exist_ok=True)
    attr = pd.read_csv(sys.argv[4] if len(sys.argv) > 4 else f'{HERE}/attr.csv', encoding='utf-8-sig').set_index('channel')
    F = {int(re.search(r'm(\d{3})', f).group(1)): f for f in glob.glob(f'{D}/m*.npz')}
    z = np.load(F[511]); CH = list(z['channels']); H = attr.loc[CH, '水頭_m'].to_numpy(float); B = z['flow'].astype(float)
    bi, bqd, bqr, bmf = design(B, H); TB = energy(B[bi], bqd, bqr, H[bi], bmf)
    rows = []
    for m in sorted(F):
        Q = np.load(F[m])['flow'].astype(float)
        i2, qd2, qr2, mf2 = design(Q, H)
        rows.append(dict(mask=m, 保留站數k=bin(m).count('1'), 高山站分組=group(m),
                         既有電廠_總偏差_pct=(energy(Q[bi], bqd, bqr, H[bi], bmf) / TB - 1) * 100,
                         規劃電廠_總偏差_pct=(energy(Q[i2], qd2, qr2, H[i2], mf2) / TB - 1) * 100,
                         完工情境_總偏差_pct=(energy(B[i2], qd2, qr2, H[i2], mf2) / TB - 1) * 100,
                         規劃電廠_場址數=len(i2), PBIAS_台東大橋_pct=(Q[CH.index('cha001')].sum() / B[CH.index('cha001')].sum() - 1) * 100))
    t = pd.DataFrame(rows)
    original_metrics = ['既有電廠_總偏差_pct', '規劃電廠_總偏差_pct', '完工情境_總偏差_pct', '規劃電廠_場址數']
    o = pd.read_csv(ORIG, encoding='utf-8-sig', float_precision='round_trip')
    paired_columns = {f'{metric}_原基準': metric for metric in original_metrics}
    if set(paired_columns).issubset(o.columns):
        o = o[['mask', *paired_columns]].rename(columns=paired_columns)
    else:
        o = o[['mask', *original_metrics]]
    d = t.merge(o, on='mask', suffixes=('_TReAD基準', '_原基準'), validate='one_to_one')
    if len(d) != len(t):
        raise ValueError('逐組結果缺少對應的原基準 mask')
    d.to_csv(f'{OUT}/E10_三情境_逐組.csv', index=False, encoding='utf-8-sig')
    dd = d[d['mask'] != 511]; G = ['兩站都在', '缺向陽', '缺霧鹿', '兩站都缺']; S = ['既有電廠', '規劃電廠', '完工情境']
    L = [f'E10 三情境（最近站，{len(dd)} 組 + m511）；TReAD 基準 79→{len(bi)} 場址、{TB * 24 / (Q.shape[1] / 365.25) / 1000:,.0f} MWh/年']
    med = []
    for s in S:
        for b in ['原基準', 'TReAD基準']:
            c = f'{s}_總偏差_pct_{b}'; r = dd.groupby('高山站分組')[c].median().reindex(G).round(1).to_dict()
            x = dd.assign(a=dd[c].abs(), k=dd['保留站數k'], g=dd['高山站分組'])
            a = sm.stats.anova_lm(smf.ols('a~C(k)+C(g)', x).fit(), typ=2)
            pe = lambda q: a.loc[q, 'sum_sq'] / (a.loc[q, 'sum_sq'] + a.loc['Residual', 'sum_sq'])
            med.append(dict(情境=s, 基準=b, **r, R2站數=round(smf.ols('a~C(k)', x).fit().rsquared, 3), R2配置=round(smf.ols('a~C(g)', x).fit().rsquared, 3),
                            偏eta2站數=round(pe('C(k)'), 3), 偏eta2配置=round(pe('C(g)'), 3)))
        med.append(dict(情境=s, 基準='兩基準逐組相關r', 兩站都在=round(np.corrcoef(dd[f'{s}_總偏差_pct_原基準'], dd[f'{s}_總偏差_pct_TReAD基準'])[0, 1], 3)))
    M = pd.DataFrame(med); M.to_csv(f'{OUT}/E10_三情境_四組中位數與ANOVA.csv', index=False, encoding='utf-8-sig')
    L.append(M.to_string(index=False)); L.append('（「兩基準逐組相關r」列的數字放在「兩站都在」欄）')
    open(f'{OUT}/E10_摘要.txt', 'w', encoding='utf-8').write('\n'.join(L)); print('\n'.join(L))


if __name__ == "__main__":
    main()
