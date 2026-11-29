"""E16：三種版本比較（未率定／共用 E15 參數／各自率定）。
用法：python3 e16_compare.py <out_dir> <masks逗號>
"""
import sys, os, json, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
from scipy.stats import spearmanr
sys.path.insert(0, '/home/claude/e15/code'); import e15_lib as L
OUT = sys.argv[1]; MASKS = [int(x) for x in sys.argv[2].split(',')]; os.makedirs(OUT, exist_ok=True)
UW, SW = '/home/claude/exp/work', '/home/claude/e15/work_cal_main'
ATT = pd.read_csv('/home/claude/exp/cloud_pkg/v2/RawData/gis/河段屬性_295個.csv', encoding='utf-8-sig').set_index('channel')
H = [l.split() for l in open('/home/claude/exp/v2/hyd-sed-lte.cha').read().split('\n')[2:] if l.strip()]
hi = {x[0].replace('hydcha', 'cha'): (float(x[4]), float(x[5])) for x in H}
def mf_of(h, qd):
    out = np.full(h.shape, np.nan); ok = (h >= 2) & (qd >= 0.1)
    pel = ok & (h >= 50) & (qd <= 3); kap = ok & ~pel & (h <= 40) & (qd >= 5)
    cf = ok & ~pel & ~kap & (h >= 5) & (h <= 200); fr = ok & ~pel & ~kap & ~cf & (h > 200); rest = ok & ~pel & ~kap & ~cf & ~fr
    out[pel] = .2; out[kap] = .2; out[cf] = 1 / 6; out[fr] = .5; out[rest] = .2; return out
def load(path):
    z = np.load(path); return list(z['channels']), z['flow'].astype(float), pd.to_datetime(z['dates'])
obs = L.load_obs()
def outlet(Q, CH, D, a, b):
    s = pd.Series(Q[CH.index('cha001')], index=D); j = pd.concat([s, obs], axis=1, keys=['s', 'o']).loc[a:b].dropna()
    s_, o_ = j.s.values, j.o.values; eps = 0.01 * o_.mean(); k = L.kge(s_, o_); ki = L.kge(1 / (s_ + eps), 1 / (o_ + eps))
    return dict(obj=(k + ki) / 2, KGE=k, KGEinv=ki, PBIAS=(s_.sum() / o_.sum() - 1) * 100)
def compare(Q, Ref, CH, D):
    YRS = Ref.shape[1] / 365.25
    HEAD = np.array([hi[c][0] * min(hi[c][1], 1.0) * 1000 for c in CH])
    qd = np.percentile(Ref, 70, axis=1); qr = np.percentile(Ref, 5, axis=1); mf = mf_of(HEAD, qd); bi = np.where(~np.isnan(mf) & (qd > qr))[0]
    def en(X): qu = np.minimum(qd[bi, None], np.maximum(0, X[bi] - qr[bi, None])); qu = np.where(qu < (mf[bi] * qd[bi])[:, None], 0, qu); return (9.81 * qu * HEAD[bi, None]).sum(1) * 24 / YRS / 1000
    Eb, E = en(Ref), en(Q); err = (E / np.where(Eb > 0, Eb, np.nan) - 1) * 100
    elev = ATT.loc[[CH[i] for i in bi], '上游集水區平均海拔_m'].values; ok = np.isfinite(err)
    q80 = lambda X: np.percentile(X, 20, axis=1)
    mq = (Q.mean(1) / Ref.mean(1) - 1) * 100; e80 = (q80(Q) / np.where(q80(Ref) > 0, q80(Ref), np.nan) - 1) * 100
    hiel = ATT.loc[CH, '上游集水區平均海拔_m'].values > 1500
    top = set(np.argsort(-Eb)[:10])
    return dict(n_sites=len(bi), S1=(E.sum() / Eb.sum() - 1) * 100, rho79=spearmanr(Eb, E).correlation, top10_same=len(top & set(np.argsort(-E)[:10])),
                site_err_vs_elev_rho=spearmanr(err[ok], elev[ok]).correlation, ch_meanQ_abs_med=np.nanmedian(np.abs(mq)),
                ch_Q80_abs_med=np.nanmedian(np.abs(e80)), hiel_Q80_med=np.nanmedian(e80[hiel]), n_hiel=int(hiel.sum()))
CHu, RefU, D = load(f'{UW}/allcha/m511.npz'); CHs, RefS, _ = load(f'{SW}/allcha/m511.npz'); assert CHu == CHs
P7 = [p[0] for p in L.PARAMS if p[0] != 'epco']
e15 = json.load(open('/home/claude/e15/out/E15_main_best_params.json'))
rows, prm = [], [dict(mask=511, version='E15 共用', **e15)]
for m in MASKS:
    vers = {'未率定': (f'{UW}/allcha/m{m:03d}.npz', RefU), '共用E15參數': (f'{SW}/allcha/m{m:03d}.npz', RefS)}
    own = f'/home/claude/e15/work_e16_m{m:03d}/allcha/m{m:03d}.npz'
    if os.path.exists(own): vers['各自率定'] = (own, RefS)
    for v, (p, Ref) in vers.items():
        CH, Q, DD = load(p); r = dict(mask=m, version=v)
        r.update({f'率定期_{k}': x for k, x in outlet(Q, CH, DD, '2017-01-01', '2020-12-31').items()})
        r.update({f'全期_{k}': x for k, x in outlet(Q, CH, DD, '2017-01-01', '2023-07-01').items() if k in ('KGE', 'PBIAS')})
        r.update(compare(Q, Ref, CH, DD)); rows.append(r)
    bj = f'/home/claude/e15/out/E16_m{m:03d}_best_params.json'
    if os.path.exists(bj): prm.append(dict(mask=m, version='各自率定', **json.load(open(bj))))
T = pd.DataFrame(rows); P = pd.DataFrame(prm)
T.to_csv(f'{OUT}/E16_三版本比較.csv', index=False, encoding='utf-8-sig'); P.to_csv(f'{OUT}/E16_各組參數.csv', index=False, encoding='utf-8-sig')
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)
print(T.round(3).to_string()); print(P.round(3).to_string())
