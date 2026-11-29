"""只對部分組合算 S1／S2／ρ79／Q80（用該版本自己的 m511 當基準；算法與 e15_compare.py 相同）。
用法：python3 e15_subset.py <WORK> <masks 逗號分隔>  → 印出表格
"""
import sys, numpy as np, pandas as pd
from scipy.stats import spearmanr
W = sys.argv[1]; MS = [int(x) for x in sys.argv[2].split(',')]
H = [l.split() for l in open('/home/claude/exp/v2/hyd-sed-lte.cha').read().split('\n')[2:] if l.strip()]
hi = {x[0].replace('hydcha', 'cha'): (float(x[4]), float(x[5])) for x in H}
def mf_of(h, qd):
    out = np.full(h.shape, np.nan); ok = (h >= 2) & (qd >= 0.1)
    pel = ok & (h >= 50) & (qd <= 3); kap = ok & ~pel & (h <= 40) & (qd >= 5)
    cf = ok & ~pel & ~kap & (h >= 5) & (h <= 200); fr = ok & ~pel & ~kap & ~cf & (h > 200)
    rest = ok & ~pel & ~kap & ~cf & ~fr
    out[pel] = .2; out[kap] = .2; out[cf] = 1 / 6; out[fr] = .5; out[rest] = .2
    return out
z0 = np.load(f'{W}/allcha/m511.npz'); CH = list(z0['channels']); B = z0['flow'].astype(float); YRS = B.shape[1] / 365.25
HEAD = np.array([hi[c][0] * min(hi[c][1], 1.0) * 1000 for c in CH])
def design(Q):
    qd = np.percentile(Q, 70, axis=1); qr = np.percentile(Q, 5, axis=1); mf = mf_of(HEAD, qd); sel = ~np.isnan(mf) & (qd > qr)
    return np.where(sel)[0], qd[sel], qr[sel], mf[sel]
def energy(Q, qd, qr, hd, mf):
    qu = np.minimum(qd[:, None], np.maximum(0, Q - qr[:, None])); qu = np.where(qu < (mf * qd)[:, None], 0, qu)
    return (9.81 * qu * hd[:, None]).sum(1) * 24 / YRS / 1000
bi, bqd, bqr, bmf = design(B); Eb = energy(B[bi], bqd, bqr, HEAD[bi], bmf)
fb = pd.read_csv(f'{W}/flow/m511.csv', parse_dates=['date']).set_index('date').flo_out_cms
rows = []
for m in MS:
    Q = np.load(f'{W}/allcha/m{m:03d}.npz')['flow'].astype(float)
    E = energy(Q[bi], bqd, bqr, HEAD[bi], bmf); i2, qd2, qr2, mf2 = design(Q); E2 = energy(Q[i2], qd2, qr2, HEAD[i2], mf2).sum()
    f = pd.read_csv(f'{W}/flow/m{m:03d}.csv', parse_dates=['date']).set_index('date').flo_out_cms
    rows.append(dict(mask=m, S1=(E.sum() / Eb.sum() - 1) * 100, S2=(E2 / Eb.sum() - 1) * 100, rho79=spearmanr(Eb, E).correlation,
                     PBIAS=(f.sum() / fb.sum() - 1) * 100, Q80=(np.percentile(f, 20) / np.percentile(fb, 20) - 1) * 100))
print(f'S1 場址 {len(bi)}；基準總潛能（未乘 η）{Eb.sum():,.0f}')
print(pd.DataFrame(rows).set_index('mask').round(2).to_string())
