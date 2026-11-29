"""文章一延伸分析（不用重跑模型）：各河道誤差、豐枯水期、海拔、Shapley＋ANOVA、發電參數敏感度。
用法：python analyze_ext.py <tag>      讀 ext/metrics_<tag>.npz、ext/hydro_<tag>.npz、<flow_summary>
輸出 ext/<tag>/*.csv，並印出重點數字。
"""
import sys, os, itertools, math, json, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from geo_common import *

tag = sys.argv[1]
EXT = os.environ.get('EXT_OUT', '/home/claude/exp/ext'); OUT = f'{EXT}/{tag}'; os.makedirs(OUT, exist_ok=True)
SUMMARY = sys.argv[2] if len(sys.argv) > 2 else pstr(WORK / 'summary.csv')
M = np.load(f'{EXT}/metrics_{tag}.npz'); HY = np.load(f'{EXT}/hydro_{tag}.npz')
CH = list(M['channels']); masks = np.arange(1, 512); B = 510          # m511 的列
summ = pd.read_csv(SUMMARY).drop_duplicates('mask', keep='last').set_index('mask').sort_index()
k_of = np.array([bin(m).count('1') for m in masks])
wu = np.array([m >> GN.index('wulu') & 1 for m in masks]); xy = np.array([m >> GN.index('xiangyang') & 1 for m in masks])
GRP = np.array(['兩站都在' if a and b else '只留霧鹿' if a else '只留向陽' if b else '兩站都缺' for a, b in zip(wu, xy)])
GORDER = ['兩站都在', '只留霧鹿', '只留向陽', '兩站都缺']
def rel(X): return (X - X[B]) / np.where(np.abs(X[B]) < 1e-9, np.nan, X[B]) * 100
def med(x): return float(np.nanmedian(x))
P = {}  # 重點數字

# ---------- 共用：HRU、上游、海拔 ----------
h = hrus().set_index('channel'); up, rv = topology()
g = gauges(); st = stations()
up_area = {c: h.loc[list(s), 'area_ha'].sum() / 100 for c, s in up.items()}
up_elev = {c: np.average(h.loc[list(s), 'elev'], weights=h.loc[list(s), 'area_ha']) for c, s in up.items()}
assign0 = nearest_gauge(GN, st, g)
h['gauge0'] = h.wst.map(assign0)
def share(c, gname): s = list(up[c]); return h.loc[s].area_ha[h.loc[s].gauge0 == gname].sum() / h.loc[s].area_ha.sum()

# ---------- A. 各河道誤差 ----------
mQ = rel(M['meanQ'].astype(float)); q80 = rel(M['Q80'].astype(float))
rows = []
for j, c in enumerate(CH):
    r = dict(channel=c, 上游面積_km2=up_area[c], 上游平均海拔_m=up_elev[c], 向陽雨占比=share(c, 'xiangyang'), 霧鹿雨占比=share(c, 'wulu'),
             基準平均流量_cms=float(M['meanQ'][B, j]), 基準Q80_cms=float(M['Q80'][B, j]))
    for gname in GORDER:
        s = (GRP == gname) & (masks != 511)
        r[f'|平均流量誤差|中位數_{gname}'] = med(np.abs(mQ[s, j])); r[f'|Q80誤差|中位數_{gname}'] = med(np.abs(q80[s, j]))
    s = masks != 511
    r['|平均流量誤差|中位數_全部'] = med(np.abs(mQ[s, j])); r['|Q80誤差|中位數_全部'] = med(np.abs(q80[s, j]))
    rows.append(r)
# 每段河道的「關鍵站」：以 −|平均流量誤差| 為值的 Shapley（不含空集合），取貢獻最大的站
W = np.zeros(512)
for S in range(1, 512):
    k = bin(S).count("1"); W[S] = math.factorial(k) * math.factorial(9 - k - 1) / math.factorial(9) if k < 9 else 0
absm = np.abs(np.nan_to_num(mQ)); val = np.vstack([np.zeros((1, absm.shape[1])), -absm])   # val[S] for S=0..511
SH = np.zeros((9, absm.shape[1]))
for i in range(9):
    Ss = np.array([S for S in range(1, 512) if not S >> i & 1]); w = W[Ss]
    SH[i] = (w[:, None] * (val[Ss | 1 << i] - val[Ss])).sum(0) / w.sum()
A = pd.DataFrame(rows).set_index('channel')
for i, gname in enumerate(GN): A[f'Shapley平均流量_{ZH[gname]}'] = SH[i]
A['關鍵站'] = [ZH[GN[i]] for i in SH.argmax(0)]; A['關鍵站貢獻_百分點'] = SH.max(0)
A.to_csv(f'{OUT}/A_各河道誤差.csv', encoding='utf-8-sig')
from scipy.stats import spearmanr
big = A[(A.上游面積_km2 >= 20) & (A.基準Q80_cms >= 0.1)]     # Q80 太小的源頭河段，相對誤差沒有意義
P['A_河道Q80≥0.1cms 的比例'] = f"{(A.基準Q80_cms >= 0.1).sum()}/{len(A)}"
P['A_全部河道|平均流量誤差|中位數：上游高山站雨占比 Spearman'] = spearmanr(A.向陽雨占比 + A.霧鹿雨占比, A['|平均流量誤差|中位數_全部']).correlation
P['A_平均流量|誤差|中位數 各組（所有河道的中位數）'] = {gn: round(A[f'|平均流量誤差|中位數_{gn}'].median(), 1) for gn in GORDER}
from scipy.stats import spearmanr
P['A_n河道(上游≥20km²)'] = len(big)
P['A_各河道關鍵站（以河道數計）'] = A.關鍵站.value_counts().to_dict()
P['A_各河道關鍵站（以上游面積加權, 只算 ≥20 km² 的河道）'] = A[A.上游面積_km2>=20].groupby('關鍵站').size().to_dict()
P['A_全部組合|Q80誤差|中位數：上游高山站雨占比 vs 誤差 Spearman'] = spearmanr(big.向陽雨占比 + big.霧鹿雨占比, big['|Q80誤差|中位數_全部']).correlation
P['A_兩站都在時各河道|Q80誤差|中位數的最大值'] = big['|Q80誤差|中位數_兩站都在'].max()
P['A_兩站都缺時各河道|Q80誤差|中位數範圍'] = (big['|Q80誤差|中位數_兩站都缺'].min(), big['|Q80誤差|中位數_兩站都缺'].max())
P['A_cha001(台東大橋)|Q80誤差|中位數_兩站都缺'] = A.loc['cha001', '|Q80誤差|中位數_兩站都缺']

# ---------- B. 豐枯水期（cha001 與 79 場址）＋ 豐枯年 ----------
i1 = CH.index('cha001')
rowsB = []
for key, lab in [('meanQ_wet', '豐水期平均流量'), ('meanQ_dry', '枯水期平均流量'), ('Q80_wet', '豐水期Q80'), ('Q80_dry', '枯水期Q80')]:
    e = rel(M[key].astype(float))[:, i1]
    for gname in GORDER:
        s = (GRP == gname) & (masks != 511)
        rowsB.append(dict(指標=lab, 組別=gname, 誤差中位數_pct=med(e[s]), 絕對誤差中位數_pct=med(np.abs(e[s]))))
Bt = pd.DataFrame(rowsB); Bt.to_csv(f'{OUT}/B_豐枯水期_cha001.csv', index=False, encoding='utf-8-sig')
yrs = list(M['years']); yb = M['yr_meanQ'][B, :, i1].astype(float)
order = np.argsort(yb); wetY = [yrs[i] for i in order[-3:]]; dryY = [yrs[i] for i in order[:3]]
rowsY = []
for jy, y in enumerate(yrs):
    eQ = rel(M['yr_Q80'][:, jy, :].astype(float))[:, i1]; eM = rel(M['yr_meanQ'][:, jy, :].astype(float))[:, i1]
    for gname in GORDER:
        s = (GRP == gname) & (masks != 511)
        rowsY.append(dict(年=y, 年型='豐水年' if y in wetY else '枯水年', 基準年平均流量_cms=yb[jy], 組別=gname,
                          Q80誤差中位數_pct=med(eQ[s]), Q80絕對誤差中位數_pct=med(np.abs(eQ[s])), 平均流量絕對誤差中位數_pct=med(np.abs(eM[s]))))
Yt = pd.DataFrame(rowsY); Yt.to_csv(f'{OUT}/B_豐枯年_cha001.csv', index=False, encoding='utf-8-sig')
P['B_豐水年'] = wetY; P['B_枯水年'] = dryY
P['B_cha001|誤差|中位數（缺任一高山站=三組合併）'] = {}
for key in ['meanQ_wet', 'meanQ_dry', 'Q80_wet', 'Q80_dry']:
    e = rel(M[key].astype(float))[:, i1]; s = (GRP != '兩站都在') & (masks != 511); s2 = (GRP == '兩站都在') & (masks != 511)
    P['B_cha001|誤差|中位數（缺任一高山站=三組合併）'][key] = (round(med(np.abs(e[s])), 1), '兩站都在', round(med(np.abs(e[s2])), 1))
for t in ['豐水年', '枯水年']:
    x = Yt[(Yt.年型 == t)]
    P[f'B_{t}Q80|誤差|中位數（各年平均）'] = x.groupby('組別')['Q80絕對誤差中位數_pct'].mean().round(1).to_dict()

# ---------- C. 海拔 ----------
E = HY['base_E']; sidx = HY['base_idx']; sites = [CH[i] for i in sidx]
Eerr = (E - E[B]) / E[B] * 100
tot = (E.sum(1) - E[B].sum()) / E[B].sum() * 100
site_el = np.array([up_elev[c] for c in sites])
rowsC = []
for gname in GORDER:
    s = (GRP == gname) & (masks != 511)
    m_abs = np.nanmedian(np.abs(Eerr[s]), 0)
    rho = spearmanr(site_el, m_abs).correlation
    rowsC.append({'組別': gname, 'Spearman_場址海拔vs絕對誤差': rho})
Ct = pd.DataFrame(rowsC); Ct.to_csv(f'{OUT}/C1_場址海拔相關.csv', index=False, encoding='utf-8-sig')
pd.DataFrame(dict(channel=sites, 集水區平均海拔_m=site_el, **{f'|發電量誤差|中位數_{gn}': np.nanmedian(np.abs(Eerr[(GRP == gn) & (masks != 511)]), 0) for gn in GORDER})
             ).to_csv(f'{OUT}/C1_場址海拔與誤差.csv', index=False, encoding='utf-8-sig')
P['C1_Spearman(場址海拔, |誤差|)'] = Ct.set_index('組別').iloc[:, 0].round(2).to_dict()
# 海拔落差指標：每組合、全流域面積加權 (HRU 海拔 − 所用雨量站海拔)
hh = h.reset_index(); wts = hh.area_ha.to_numpy(); hel = hh.elev.to_numpy()
mis = np.zeros(511); mis_site = np.zeros((511, len(sites)))
site_hru = [np.array([hh.index[hh.channel == ch][0] for ch in up[c]]) for c in sites]
for i, m in enumerate(masks):
    a = nearest_gauge(keep_of(m), st, g); ge = g.loc[hh.wst.map(a), 'elev'].to_numpy()
    d = hel - ge; mis[i] = np.average(d, weights=wts)
    mis_site[i] = [np.average(d[ix], weights=wts[ix]) for ix in site_hru]
dmis = mis - mis[B]
s = masks != 511
r_tot = np.corrcoef(dmis[s], tot[s])[0, 1]
pb = summ.loc[masks, 'precip_aa_mm'].to_numpy(float); pbias = (pb / pb[B] - 1) * 100
r_p = np.corrcoef(dmis[s], pbias[s])[0, 1]
dms = (mis_site - mis_site[B])[s].ravel(); es = Eerr[s].ravel(); ok = np.isfinite(es)
r_site = np.corrcoef(dms[ok], es[ok])[0, 1]
pd.DataFrame(dict(mask=masks, k=k_of, 組別=GRP, 海拔落差_m=mis, 海拔落差變化_m=dmis, 面雨量偏差_pct=pbias, 總發電量偏差_pct=tot)
             ).to_csv(f'{OUT}/C2_海拔落差指標.csv', index=False, encoding='utf-8-sig')
P['C2_基準海拔落差(全流域面積加權, m)'] = round(mis[B], 0)
P['C2_r(海拔落差變化, 總發電量偏差)'] = round(r_tot, 3); P['C2_r(海拔落差變化, 面雨量偏差)'] = round(r_p, 3)
P['C2_r(場址上游海拔落差變化, 場址發電量誤差) 全部組合×場址'] = round(r_site, 3)
P['C2_線性斜率：每增加 100 m 落差，總發電量偏差 %'] = round(np.polyfit(dmis[s], tot[s], 1)[0] * 100, 2)

# ---------- D. Shapley ＋ ANOVA ----------
def shapley_nonempty(val):
    """Shapley 權重，但不含「從空集合加入」那一項（空集合＝完全沒有雨，沒有比較意義），權重重新正規化。
    同時回傳：所有非空組合的平均邊際貢獻、邊際貢獻中位數。"""
    n = 9; out = []
    for i in range(n):
        num = den = 0.0; mc = []
        for S in range(1, 512):
            if S >> i & 1: continue
            k = bin(S).count('1'); w = math.factorial(k) * math.factorial(n - k - 1) / math.factorial(n)
            d = val[S | 1 << i] - val[S]; num += w * d; den += w; mc.append(d)
        out.append((num / den, np.mean(mc), np.median(mc)))
    return out
q80c = rel(M['Q80'].astype(float))[:, i1]
targets = {'年發電量': tot, '台東大橋Q80': q80c, '面雨量': pbias}
rowsD = []
for name, e in targets.items():
    v = {int(m): -abs(e[i]) for i, m in enumerate(masks)}          # 值 = −|誤差|，加入某站讓誤差變小就是正貢獻
    for j, (sh, mm, md) in enumerate(shapley_nonempty(v)):
        rowsD.append(dict(指標=name, 站=ZH[GN[j]], Shapley_誤差縮小_百分點=sh, 平均邊際貢獻=mm, 邊際貢獻中位數=md))
Dt = pd.DataFrame(rowsD); Dt.to_csv(f'{OUT}/D_Shapley.csv', index=False, encoding='utf-8-sig')
P['D_Shapley（加入該站平均讓|年發電量誤差|縮小幾個百分點）'] = Dt[Dt.指標 == '年發電量'].set_index('站').Shapley_誤差縮小_百分點.round(1).sort_values(ascending=False).to_dict()
P['D_Shapley（台東大橋Q80）'] = Dt[Dt.指標 == '台東大橋Q80'].set_index('站').Shapley_誤差縮小_百分點.round(1).sort_values(ascending=False).to_dict()
import statsmodels.formula.api as smf, statsmodels.api as sm
df = pd.DataFrame(dict(err=np.abs(tot), k=k_of, grp=GRP))[masks != 511]
rowsA = []
for resp, lab in [('err', '|年發電量誤差|')]:
    for form in ['err ~ C(k) + C(grp)', 'err ~ C(k) + C(grp) + C(k):C(grp)']:
        fit = smf.ols(form, data=df).fit(); an = sm.stats.anova_lm(fit, typ=2)
        tss = ((df.err - df.err.mean()) ** 2).sum()
        for f_, row in an.iterrows():
            rowsA.append(dict(模型=form, 因子=f_, SS=row.sum_sq, df=row.df, F=row.F, p=row['PR(>F)'], 解釋比例_pct=row.sum_sq / tss * 100))
At = pd.DataFrame(rowsA); At.to_csv(f'{OUT}/D_ANOVA.csv', index=False, encoding='utf-8-sig')
a1 = At[At.模型 == 'err ~ C(k) + C(grp)'].set_index('因子').解釋比例_pct
P['D_ANOVA解釋比例%（站數 / 高山站組別 / 殘差）'] = (round(a1['C(k)'], 1), round(a1['C(grp)'], 1), round(a1['Residual'], 1))
# 以 k 為唯一因子 vs 以組別為唯一因子
for f_ in ['C(k)', 'C(grp)']:
    fit = smf.ols(f'err ~ {f_}', data=df).fit(); P[f'D_單因子R²_{f_}'] = round(fit.rsquared, 3)

# ---------- E. 發電參數敏感度 ----------
rowsE = []
for cfg in HY['configs']:
    Ec = HY[f'{cfg}_E']; t = (Ec.sum(1) - Ec[B].sum()) / Ec[B].sum() * 100
    rank0 = np.argsort(-Ec[B])[:10]
    ov = np.array([len(set(np.argsort(-Ec[i])[:10]) & set(rank0)) * 10 for i in range(511)])
    for gname in GORDER:
        s = (GRP == gname) & (masks != 511)
        rowsE.append(dict(設定=cfg, 場址數=Ec.shape[1], 組別=gname, 總發電量偏差中位數_pct=med(t[s]), 前10名重疊率中位數_pct=med(ov[s])))
Et = pd.DataFrame(rowsE); Et.to_csv(f'{OUT}/E_發電參數敏感度.csv', index=False, encoding='utf-8-sig')
P['E_總發電量偏差中位數'] = Et.pivot(index='設定', columns='組別', values='總發電量偏差中位數_pct')[GORDER].round(1).to_dict('index')
P['E_前10名重疊率中位數'] = Et.pivot(index='設定', columns='組別', values='前10名重疊率中位數_pct')[GORDER].round(0).to_dict('index')

# 主結果（供方法間比較）
grpmed = {gn: (round(med(tot[(GRP == gn) & (masks != 511)]), 1), round(med(q80c[(GRP == gn) & (masks != 511)]), 1)) for gn in GORDER}
P['主結果_各組中位數(總發電量%, 台東大橋Q80%)'] = grpmed
json.dump(P, open(f'{OUT}/重點數字.json', 'w'), ensure_ascii=False, indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist') else str(o))
for k, v in P.items(): print(k, ':', v)
