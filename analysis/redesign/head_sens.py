"""水頭假設敏感度（最近站 383 組）：以模型水頭（坡度 × min(L, 1 km)）與兩種 DEM 水頭（下游 1 km、上游 1 km 落差）
分別重算規劃電廠（S2）與完工情境（S3），比較基準場址、前 10 名、四組中位數、配置 R² 與站數偏 η²、選址指標。
發電規則同 redesign_sites_yearly.py（H ≥ 2 m、Qd = Q30、Qres = Q95、η = 0.7）。"""
import io, re, zipfile, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr
CHUNK=int(sys.argv[1]) if len(sys.argv)>1 else -1; LIM=int(sys.argv[2]) if len(sys.argv)>2 else 10**9
sys.argv=[sys.argv[0]]
exec(open(Path(__file__).with_name('redesign_sites_yearly.py'),encoding='utf-8').read().split('for meth in A.methods:')[0])
dh = pd.read_csv(HERE / 'out_stats' / 'H_DEM水頭_295河段.csv', index_col=0)
folder = RAW / 'results' / '07_全河段逐日流量_295河段' / '01_最近站'
zs = sorted(folder.glob('*.zip'))
with zipfile.ZipFile(zs[-1]) as zf:
    nm = [n for n in zf.namelist() if n.endswith('m511.npz')][0]
    with zf.open(nm) as f: npz = np.load(io.BytesIO(f.read()))
B = npz['flow'].astype(float); CH = [c if isinstance(c, str) else c.decode() for c in npz['channels']]
Hs = {'模型水頭': attr.loc[CH, '水頭_m'].to_numpy(float), 'DEM下游1km': dh.loc[CH, 'down'].to_numpy(float), 'DEM上游1km': dh.loc[CH, 'up'].to_numpy(float)}
nd = B.shape[1]; YRS = nd / 365.25
rows = []; base = {}; pre = {}
for hn, H in Hs.items():
    bi, bqd, bqr, bmf = design(B, H); Eb = daily_power(B[bi], bqd, bqr, H[bi], bmf).sum(1) * 24 / YRS / 1000
    rank = [CH[i] for i in bi[np.argsort(-Eb)]]; base[hn] = dict(n=len(bi), TB=Eb.sum(), top10=rank[:10])
    pre[hn] = (bi, Eb, rank, set(CH[i] for i in bi))
zs = sorted(folder.glob('*.zip'))
def iter_one(z):
    with zipfile.ZipFile(z) as zf:
        for nm in zf.namelist():
            mm = re.search(r'm(\d{3})\.npz$', nm)
            if mm:
                with zf.open(nm) as f: npz = np.load(io.BytesIO(f.read()))
                yield int(mm.group(1)), npz['flow']
cnt = 0
for m, Q in (iter_one(zs[CHUNK]) if CHUNK >= 0 else (x for z in zs for x in iter_one(z))):
    if m == 511 or m in dup: continue
    cnt += 1
    if cnt > LIM: break
    Q = Q.astype(float)
    for hn, H in Hs.items():
        bi, Eb, rank, bset = pre[hn]; TB = base[hn]['TB']
        i2, qd2, qr2, mf2 = design(Q, H)
        Er = daily_power(Q[i2], qd2, qr2, H[i2], mf2).sum(1) * 24 / YRS / 1000
        Ez = daily_power(B[i2], qd2, qr2, H[i2], mf2).sum() * 24 / YRS / 1000
        ch2 = [CH[i] for i in i2]; common = sorted(bset & set(ch2))
        rr = [ch2[j] for j in np.argsort(-Er)]
        eb = pd.Series(Eb, index=[CH[i] for i in bi]).loc[common]; er = pd.Series(Er, index=ch2).loc[common]
        rows.append(dict(水頭=hn, mask=m, k=bin(m).count('1'), 組=group(m), S2=(Er.sum() / TB - 1) * 100, S3=(Ez / TB - 1) * 100,
                         場址數=len(i2), 召回率=len(common) / len(bi), 排名rho=spearmanr(eb, er).statistic, 前10重疊=len(set(rank[:10]) & set(rr[:10]))))
d = pd.DataFrame(rows)
if CHUNK >= 0:
    d.to_csv(HERE / 'out_stats' / f'H_水頭敏感度_逐組_part{CHUNK}.csv', index=False, encoding='utf-8-sig'); pd.Series(base).to_pickle(HERE / 'out_stats' / 'H_base.pkl'); sys.exit(0)
d.to_csv(HERE / 'out_stats' / 'H_水頭敏感度_逐組.csv', index=False, encoding='utf-8-sig')
def anova(g):
    y = g.S2.abs(); sst = ((y - y.mean()) ** 2).sum()
    Xc = pd.get_dummies(g.組, drop_first=True).astype(float); Xk = pd.get_dummies(g.k, drop_first=True).astype(float)
    def sse(X):
        X = np.c_[np.ones(len(y)), X]; b = np.linalg.lstsq(X, y, rcond=None)[0]; return ((y - X @ b) ** 2).sum()
    sc, sk, sf = sse(Xc), sse(Xk), sse(np.c_[Xc, Xk])
    return pd.Series(dict(配置R2=1 - sc / sst, 站數偏eta2=(sc - sf) / sc))
G = ['兩站都在', '缺向陽', '缺霧鹿', '兩站都缺']
out = []
for hn, g in d.groupby('水頭', sort=False):
    med = g.groupby('組')[['S2', 'S3', '場址數', '召回率', '排名rho']].median().reindex(G)
    r = dict(水頭=hn, 基準場址數=base[hn]['n'], 基準年發電量_MWh=round(base[hn]['TB']), 前10與模型水頭重疊=len(set(base[hn]['top10']) & set(base['模型水頭']['top10'])))
    for c in ['S2', 'S3']:
        for gg in G: r[f'{c}_{gg}'] = round(med.loc[gg, c], 2)
    r.update(anova(g).round(3).to_dict())
    r['缺向陽召回率'] = round(med.loc['缺向陽', '召回率'], 3); r['缺霧鹿場址數'] = med.loc['缺霧鹿', '場址數']; r['兩站都在場址數'] = med.loc['兩站都在', '場址數']
    r['缺站三組排名rho'] = f"{med.loc[G[1:], '排名rho'].min():.2f}–{med.loc[G[1:], '排名rho'].max():.2f}"
    r['缺站三組前10重疊中位數'] = '／'.join(str(int(g[g.組 == gg]['前10重疊'].median())) for gg in G[1:])
    out.append(r)
o = pd.DataFrame(out); o.to_csv(HERE / 'out_stats' / 'H_水頭敏感度_摘要.csv', index=False, encoding='utf-8-sig'); print(o.T.to_string())
