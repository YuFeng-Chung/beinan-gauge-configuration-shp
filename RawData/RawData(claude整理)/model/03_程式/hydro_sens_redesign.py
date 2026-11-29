"""發電參數敏感度（重新設計口徑：每組合用自己的流量重選場址與設計），6 種設定的組中位數。
用法：python hydro_sens_redesign.py <allcha_dir> <tag>   →  ext/d10_redesign_<tag>.csv
"""
import sys, os, numpy as np, pandas as pd
src, tag = sys.argv[1], sys.argv[2]
z0 = np.load(f'{src}/m511.npz'); CH = list(z0['channels']); BASE = z0['flow'].astype(float)
YRS = BASE.shape[1] / 365.25
H = [l.split() for l in open('/home/claude/exp/v2/hyd-sed-lte.cha').read().split('\n')[2:] if l.strip()]
hi = {x[0].replace('hydcha', 'cha'): (float(x[4]), float(x[5])) for x in H}
SLP = np.array([hi[c][0] for c in CH]); LEN = np.array([hi[c][1] for c in CH])
CF = dict(base=(1.0, 30, 95, True), L05=(0.5, 30, 95, True), L2=(2.0, 30, 95, True), Qd50=(1.0, 50, 95, True),
          Qres90=(1.0, 30, 90, True), nomin=(1.0, 30, 95, False))

def mf_of(h, qd):
    out = np.full(h.shape, np.nan); ok = (h >= 2) & (qd >= 0.1)
    pel = ok & (h >= 50) & (qd <= 3); kap = ok & ~pel & (h <= 40) & (qd >= 5)
    cf = ok & ~pel & ~kap & (h >= 5) & (h <= 200); fr = ok & ~pel & ~kap & ~cf & (h > 200)
    rest = ok & ~pel & ~kap & ~cf & ~fr
    out[pel] = .2; out[kap] = .2; out[cf] = 1 / 6; out[fr] = .5; out[rest] = .2
    return out

def total(Q, P, c):
    L, pd_, pr, minf = CF[c]; head = SLP * np.minimum(LEN, L) * 1000
    qd = P[100 - pd_]; qr = P[100 - pr]
    mf = mf_of(head, qd); sel = ~np.isnan(mf) & (qd > qr)
    if not minf: mf = np.zeros_like(mf)
    q, d, r, m, h = Q[sel], qd[sel], qr[sel], mf[sel], head[sel]
    qu = np.minimum(d[:, None], np.maximum(0, q - r[:, None])); qu = np.where(qu < (m * d)[:, None], 0, qu)
    return (9.81 * qu * h[:, None]).sum() * 24 / YRS / 1000

def pcts(Q): return {p: np.percentile(Q, p, axis=1) for p in (5, 10, 50, 70)}
PB = pcts(BASE); TB = {c: total(BASE, PB, c) for c in CF}
rows = []
for m in range(1, 511):
    f = f'{src}/m{m:03d}.npz'
    if not os.path.exists(f): continue
    Q = np.load(f)['flow'].astype(float); P = pcts(Q)
    r = dict(mask=m, wl=m >> 6 & 1, xy=m >> 7 & 1)
    for c in CF: r[c] = (total(Q, P, c) / TB[c] - 1) * 100
    rows.append(r)
d = pd.DataFrame(rows)
d['grp'] = np.select([(d.wl == 1) & (d.xy == 1), d.wl == 1, d.xy == 1], ['both', 'noXY', 'noWL'], 'none')
d.to_csv(os.path.join(os.environ.get('EXT_OUT', '/home/claude/exp/ext'), f'd10_redesign_{tag}.csv'), index=False)
print(tag, len(d)); print(d.groupby('grp')[list(CF)].median().round(1).loc[['both', 'noXY', 'noWL', 'none']])
