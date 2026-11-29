"""各組合的總年發電量偏差：固定設計、重新設計（每組合用自己的流量重選場址與設計）、出口平均流量縮放（D-1），
另有場址精確率／召回率與台東大橋平均流量、Q80 偏差；印出組中位數、IQR、P5–P95、R²。
用法：python redesign_check.py <allcha_dir> <tag>   →  ext/redesign_<tag>.csv
"""
import sys, os, numpy as np, pandas as pd
src, tag = sys.argv[1], sys.argv[2]
z0 = np.load(f'{src}/m511.npz'); CH = list(z0['channels']); BASE = z0['flow'].astype(float)
YRS = BASE.shape[1] / 365.25
H = [l.split() for l in open('/home/claude/exp/v2/hyd-sed-lte.cha').read().split('\n')[2:] if l.strip()]
hi = {x[0].replace('hydcha', 'cha'): (float(x[4]), float(x[5])) for x in H}
HEAD = np.array([hi[c][0] * min(hi[c][1], 1.0) * 1000 for c in CH])

def mf_of(h, qd):
    # 回傳最低運轉比；不合格回傳 nan
    out = np.full(h.shape, np.nan)
    ok = (h >= 2) & (qd >= 0.1)
    pel = ok & (h >= 50) & (qd <= 3)
    kap = ok & ~pel & (h <= 40) & (qd >= 5)
    cf = ok & ~pel & ~kap & (h >= 5) & (h <= 200)
    fr = ok & ~pel & ~kap & ~cf & (h > 200)
    rest = ok & ~pel & ~kap & ~cf & ~fr
    out[pel] = .2; out[kap] = .2; out[cf] = 1 / 6; out[fr] = .5; out[rest] = .2
    return out

def design(Q):
    qd = np.percentile(Q, 70, axis=1); qr = np.percentile(Q, 5, axis=1)
    mf = mf_of(HEAD, qd); sel = ~np.isnan(mf) & (qd > qr)
    return np.where(sel)[0], qd[sel], qr[sel], mf[sel]

def energy(Q, qd, qr, hd, mf):
    qu = np.minimum(qd[:, None], np.maximum(0, Q - qr[:, None]))
    qu = np.where(qu < (mf * qd)[:, None], 0, qu)
    return (9.81 * qu * hd[:, None]).sum(1) * 24 / YRS / 1000

bi, bqd, bqr, bmf = design(BASE); Eb = energy(BASE[bi], bqd, bqr, HEAD[bi], bmf); TB = Eb.sum()
j1 = CH.index('cha001'); mb = BASE[j1].mean(); bq80 = np.percentile(BASE[j1], 20)
rows = []
for m in range(1, 512):
    f = f'{src}/m{m:03d}.npz'
    if not os.path.exists(f): continue
    Q = np.load(f)['flow'].astype(float)
    Ef = energy(Q[bi], bqd, bqr, HEAD[bi], bmf).sum()
    i2, qd2, qr2, mf2 = design(Q); E2 = energy(Q[i2], qd2, qr2, HEAD[i2], mf2).sum()
    c = mb / Q[j1].mean(); Qs = Q * c
    Es = energy(Qs[bi], bqd, bqr, HEAD[bi], bmf).sum()
    i3, a, b, d = design(Qs); Es2 = energy(Qs[i3], a, b, HEAD[i3], d).sum()
    tp = len(set(i2) & set(bi))
    rows.append(dict(mask=m, k=bin(m).count('1'), wl=m >> 6 & 1, xy=m >> 7 & 1, fixed=(Ef / TB - 1) * 100,
                     redesign=(E2 / TB - 1) * 100, d1f=(Es / TB - 1) * 100, d1r=(Es2 / TB - 1) * 100,
                     n=len(i2), prec=tp / len(i2), rec=tp / len(bi),
                     meanQ=(Q[j1].mean() / mb - 1) * 100, q80=(np.percentile(Q[j1], 20) / bq80 - 1) * 100))
d = pd.DataFrame(rows); d = d[d['mask'] != 511].reset_index(drop=True)   # 基準本身不算進分組
d['grp'] = np.select([(d.wl == 1) & (d.xy == 1), d.wl == 1, d.xy == 1], ['both', 'noXY', 'noWL'], 'none')
d.to_csv(os.path.join(os.environ.get('EXT_OUT', '/home/claude/exp/ext'), f'redesign_{tag}.csv'), index=False)
pd.set_option('display.width', 200)
print(tag, 'n masks', len(d), 'baseline sites', len(bi), 'TB', round(TB, 1))
G = ['both', 'noXY', 'noWL', 'none']
print(d.groupby('grp')[['fixed', 'redesign', 'd1f', 'd1r', 'meanQ', 'q80', 'n', 'prec', 'rec']].median().round(3).loc[G])
print('IQR redesign'); print(d.groupby('grp').redesign.quantile([.25, .75]).unstack().round(1).loc[G])
print('P5/P95 redesign'); print(d.groupby('grp').redesign.quantile([.05, .95]).unstack().round(1).loc[G])
for col in ['fixed', 'redesign']:
    a = d[col].abs(); tot = ((a - a.mean()) ** 2).sum()
    r2 = lambda g: 1 - ((a - a.groupby(g).transform('mean')) ** 2).sum() / tot
    print(col, '|bias| R2 k', round(r2(d.k), 3), 'grp', round(r2(d.grp), 3))
print('single-removal'); print(d[d['mask'].isin([383, 447, 319, 255])][['mask', 'fixed', 'redesign', 'd1r', 'meanQ', 'q80', 'n']].round(2))
print('noXY by k'); print(d[d.grp == 'noXY'].groupby('k').redesign.median().round(1).to_dict())
print('none by k'); print(d[d.grp == 'none'].groupby('k').redesign.median().round(1).to_dict())
print('both by k'); print(d[d.grp == 'both'].groupby('k').redesign.median().round(1).to_dict())
