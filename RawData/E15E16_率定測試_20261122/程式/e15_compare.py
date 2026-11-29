"""E15：率定前後逐組比較。
用法：python3 e15_compare.py <uncal_work> <cal_work> <uncal_analysis> <cal_analysis> <out_dir>
輸出：逐組對照表、四組中位數、R²（站數 vs 配置）、誤差傳遞斜率（低估／高估）、79 場址 Spearman ρ 與前 10 名。
"""
import sys, os, numpy as np, pandas as pd
from scipy.stats import spearmanr, pearsonr
UW, CW, UA, CA, OUT = sys.argv[1:6]; os.makedirs(OUT, exist_ok=True)
H = [l.split() for l in open('/home/claude/exp/v2/hyd-sed-lte.cha').read().split('\n')[2:] if l.strip()]
hi = {x[0].replace('hydcha', 'cha'): (float(x[4]), float(x[5])) for x in H}

def mf_of(h, qd):                      # 與 redesign_check.py 相同
    out = np.full(h.shape, np.nan); ok = (h >= 2) & (qd >= 0.1)
    pel = ok & (h >= 50) & (qd <= 3); kap = ok & ~pel & (h <= 40) & (qd >= 5)
    cf = ok & ~pel & ~kap & (h >= 5) & (h <= 200); fr = ok & ~pel & ~kap & ~cf & (h > 200)
    rest = ok & ~pel & ~kap & ~cf & ~fr
    out[pel] = .2; out[kap] = .2; out[cf] = 1 / 6; out[fr] = .5; out[rest] = .2
    return out

def per_version(W):
    z0 = np.load(f'{W}/allcha/m511.npz'); CH = list(z0['channels']); B = z0['flow'].astype(float); YRS = B.shape[1] / 365.25
    HEAD = np.array([hi[c][0] * min(hi[c][1], 1.0) * 1000 for c in CH])
    def design(Q):
        qd = np.percentile(Q, 70, axis=1); qr = np.percentile(Q, 5, axis=1); mf = mf_of(HEAD, qd); sel = ~np.isnan(mf) & (qd > qr)
        return np.where(sel)[0], qd[sel], qr[sel], mf[sel]
    def energy(Q, qd, qr, hd, mf):
        qu = np.minimum(qd[:, None], np.maximum(0, Q - qr[:, None])); qu = np.where(qu < (mf * qd)[:, None], 0, qu)
        return (9.81 * qu * hd[:, None]).sum(1) * 24 / YRS / 1000
    bi, bqd, bqr, bmf = design(B); Eb = energy(B[bi], bqd, bqr, HEAD[bi], bmf); top = set(np.argsort(-Eb)[:10])
    rows = []
    for m in range(1, 512):
        Q = np.load(f'{W}/allcha/m{m:03d}.npz')['flow'].astype(float)
        E = energy(Q[bi], bqd, bqr, HEAD[bi], bmf)
        i2, qd2, qr2, mf2 = design(Q); E2 = energy(Q[i2], qd2, qr2, HEAD[i2], mf2).sum()
        rho = spearmanr(Eb, E).correlation
        rows.append(dict(mask=m, S1=(E.sum() / Eb.sum() - 1) * 100, S2=(E2 / Eb.sum() - 1) * 100, rho79=rho,
                         top10_same=len(top & set(np.argsort(-E)[:10])), n_sites_S2=len(i2)))
    return pd.DataFrame(rows).set_index('mask'), len(bi), Eb.sum()

import pickle, hashlib
def cached(W):
    f = f'/home/claude/e15/cache_{hashlib.md5(W.encode()).hexdigest()[:8]}.pkl'
    if os.path.exists(f) and os.path.getmtime(f) > os.path.getmtime(f'{W}/allcha/m511.npz'): return pickle.load(open(f, 'rb'))
    r = per_version(W); pickle.dump(r, open(f, 'wb')); return r
U, nU, TU = cached(UW); C, nC, TC = cached(CW)
A_u = pd.read_csv(f'{UA}/全部組合_三層指標.csv', index_col=0); A_c = pd.read_csv(f'{CA}/全部組合_三層指標.csv', index_col=0)
cols = ['面雨量偏差_pct', '對基準_PBIAS', '對基準_Q80誤差_pct', '對基準_Q90誤差_pct', '停機天數變化中位數', '前10名重疊率_pct', '對實測_KGE', '對實測_NSE', '對實測_PBIAS']
T = U.add_suffix('_未率定').join(C.add_suffix('_率定')).join(A_u[cols].add_suffix('_未率定')).join(A_c[cols].add_suffix('_率定'))
T['k'] = [bin(m).count('1') for m in T.index]
mm = T.index.to_numpy(); wl = mm >> 6 & 1; xy = mm >> 7 & 1
T['組別'] = np.select([(wl == 1) & (xy == 1), wl == 1, xy == 1], ['兩站都在', '缺向陽', '缺霧鹿'], '兩站都缺')
T.to_csv(f'{OUT}/E15_逐組_率定前後.csv', encoding='utf-8-sig')
D = T[T.index != 511]
lines = [f'基準場址數 S1：未率定 {nU}、率定 {nC}；基準總潛能 MWh/年：未率定 {TU:,.0f}、率定 {TC:,.0f}']
mets = ['S1', 'S2', '對基準_PBIAS', '對基準_Q80誤差_pct', '對基準_Q90誤差_pct', '停機天數變化中位數', 'rho79', 'top10_same']
lines.append('\n[逐組相關 r（Pearson，510 組，不含 m511）]')
for c in mets:
    lines.append(f'{c}: r = {pearsonr(D[c+"_未率定"], D[c+"_率定"])[0]:.4f}')
lines.append('\n[四組中位數：未率定 → 率定]')
G = ['兩站都在', '缺向陽', '缺霧鹿', '兩站都缺']
for c in mets:
    a = D.groupby('組別')[c + '_未率定'].median(); b = D.groupby('組別')[c + '_率定'].median()
    lines.append(f'{c}: ' + '；'.join(f'{g} {a[g]:.2f}→{b[g]:.2f}' for g in G))
lines.append('\n[|偏差| 的 R²：站數 k vs 配置（四組）]')
for c in ['S1', 'S2']:
    for v in ['未率定', '率定']:
        a = D[f'{c}_{v}'].abs(); tot = ((a - a.mean()) ** 2).sum()
        r2 = lambda g: 1 - ((a - a.groupby(g).transform('mean')) ** 2).sum() / tot
        lines.append(f'{c} {v}: R²(k)={r2(D.k):.3f}  R²(組別)={r2(D["組別"]):.3f}')
lines.append('\n[誤差傳遞斜率（本研究定義：對面雨量偏差做過原點迴歸，分低估、高估兩側）]')
for v in ['未率定', '率定']:
    x = D[f'面雨量偏差_pct_{v}']
    for c in ['對基準_PBIAS', 'S1', 'S2']:
        y = D[f'{c}_{v}']; s = {}
        for side, mk in (('雨量偏低', x < 0), ('雨量偏高', x > 0)):
            xx, yy = x[mk], y[mk]; s[side] = (xx * yy).sum() / (xx * xx).sum()
        lines.append(f'{v} {c}: 偏低側斜率 {s["雨量偏低"]:.2f}、偏高側 {s["雨量偏高"]:.2f}')
b0 = A_u.loc[511]; b1 = A_c.loc[511]
lines.append(f'\n[m511 對實測（排除 −99）] 未率定 KGE {b0["對實測_KGE"]:.3f} NSE {b0["對實測_NSE"]:.3f} PBIAS {b0["對實測_PBIAS"]:.1f}%；率定 KGE {b1["對實測_KGE"]:.3f} NSE {b1["對實測_NSE"]:.3f} PBIAS {b1["對實測_PBIAS"]:.1f}%')
r = pearsonr(D['S1_未率定'], D['S1_率定'])[0]
ok_dir = all(np.sign(D.groupby('組別')['S1_未率定'].median()[g]) == np.sign(D.groupby('組別')['S1_率定'].median()[g]) for g in ['缺向陽', '缺霧鹿', '兩站都缺'])
lines.append(f'\n[事先訂的判定] S1 r={r:.3f}（≥0.9？{r>=0.9}）；缺高山三組方向一致？{ok_dir}')
open(f'{OUT}/E15_比較摘要.txt', 'w').write('\n'.join(lines)); print('\n'.join(lines))
