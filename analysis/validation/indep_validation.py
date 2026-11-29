"""四種雨量分配法的獨立驗證：以未納入模型的氣象署 CODiS 測站當「實測」，檢查各方法在這些地點給的雨量準不準。
做法：每個驗證站取最近的 SWAT+ 氣象點（模型實際讀的雨量位置），該點逐日雨量＝係數矩陣 W[m] @ 9 站逐日雨量
（最近站法用 511 組分配表）；與驗證站實測比較。期間 2017-01-01～2023-06-30，只用驗證站有值的日子。
指標：總量偏差 PBIAS、乾季（11–4 月）PBIAS、濕季（5–10 月）PBIAS、日相關 r、KGE、雨日（≥1 mm）頻率比。
用法：python3 indep_validation.py <results 資料夾> <9站 pcp 資料夾> <CODiS 資料夾> <輸出資料夾>
"""
import sys, os, glob, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
RES, PCP, COD, OUT = sys.argv[1:5]; os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({'font.sans-serif': ['Noto Sans CJK TC', 'PingFang TC', 'Microsoft JhengHei', 'DejaVu Sans'], 'axes.unicode_minus': False, 'font.size': 9})
D0, D1 = '2017-01-01', '2023-06-30'
VAL = {'C0S760': '紅石', 'C1S670': '摩天', 'C1V190': '南天池', 'C1SA50': '利嘉林道', 'XIAMA': '下馬', 'C0S710': '鹿野', 'C0S890': '關山',
       'C0SA40': '瑞和', 'C0SA10': '檳榔四格山', '82S580': '茶改東部分場', '72S200': '東改班鳩分場', '72S590': '東改賓朗果園',
       'C0S740': '池上', 'C1S860': '利嘉', 'C1S850': '豐南', 'C0S950': '七塊厝'}
GN = ['dianguang', 'liji', 'luming', 'shangli', 'taitung', 'wuling', 'wulu', 'xiangyang', 'xinwu']
def hav(a, b, c, d):
    a, b, c, d = map(np.radians, (a, b, c, d)); return 6371 * 2 * np.arcsin(np.sqrt(np.sin((c - a) / 2) ** 2 + np.cos(a) * np.cos(c) * np.sin((d - b) / 2) ** 2))
def group(m): return {(1, 1): '兩站都在', (1, 0): '缺向陽', (0, 1): '缺霧鹿', (0, 0): '兩站都缺'}[(m >> 6 & 1, m >> 7 & 1)]
# 9 站
P = {}
for g in GN:
    x = [l.split() for l in open(f'{PCP}/{g}.pcp').read().split('\n')[3:] if l.strip()]
    P[g] = pd.Series([float(a[2]) for a in x], index=pd.to_datetime([f'{a[0]}-01-01' for a in x]) + pd.to_timedelta([int(a[1]) - 1 for a in x], unit='D'))
P = pd.DataFrame(P)[GN].loc[D0:D1]; dates = P.index
# 驗證站
st = pd.read_csv(f'{COD}/測站清單_CODiS_流域內及5km.csv', encoding='utf-8-sig').set_index('站號')
obs, meta = {}, {}
for sid, nm in VAL.items():
    if sid == 'XIAMA':
        s = pd.read_csv(glob.glob(f'{COD}/逐日_主要要素/下馬_*合併*.csv')[0], encoding='utf-8-sig', index_col=0, parse_dates=True)['P_mm']; r = st.loc['C0S660']
    else:
        s = pd.read_csv(f'{COD}/逐日_主要要素/{sid}_{nm}_逐日_主要要素.csv', encoding='utf-8-sig', index_col=0, parse_dates=True)['P_mm']; r = st.loc[sid]
    obs[nm] = s.reindex(dates); meta[nm] = dict(站號=sid if sid != 'XIAMA' else 'C1S660+C0S660', 海拔_m=r.海拔_m, 緯度=r.緯度, 經度=r.經度, 在流域內=r.在流域內)
obs = pd.DataFrame(obs)
pts = pd.read_csv(f'{RES}/00_雨量站與氣象點/氣象點_442點.csv', encoding='utf-8-sig')
for nm, m_ in meta.items():
    d = hav(m_['緯度'], m_['經度'], pts.緯度.values, pts.經度.values); i = int(d.argmin())
    m_.update(最近氣象點=pts.氣象點名稱[i], 氣象點距離_km=round(d[i], 2), 分析期有值比例=round(obs[nm].notna().mean(), 3), 實測年均_mm=round(obs[nm].mean() * 365.25, 0))
M = pd.DataFrame(meta).T; M.to_csv(f'{OUT}/V0_驗證站清單.csv', encoding='utf-8-sig')
# 各方法 W
W = {}
for meth, fn in [('IDW', 'IDW'), ('Kriging', 'Kriging'), ('CAI', 'CAI地形輔助')]:
    z = np.load(f'{RES}/06_雨量分配_442氣象點/{fn}_係數矩陣.npz'); assert list(z['gauges']) == GN
    W[meth] = (z['W'], list(z['points']), list(z['masks']))
A = pd.read_csv(f'{RES}/06_雨量分配_442氣象點/最近站_442氣象點分配_511組.csv', encoding='utf-8-sig', index_col=0)
dry = dates.month.isin([11, 12, 1, 2, 3, 4])
def metrics(e, o):
    k = o.notna().values; e, o = e[k], o.values[k]; dk = dry[k]
    pb = lambda a, b: (a.sum() / b.sum() - 1) * 100
    r = np.corrcoef(e, o)[0, 1]; a = e.std() / o.std(); b = e.mean() / o.mean()
    return dict(PBIAS=pb(e, o), 乾季PBIAS=pb(e[dk], o[dk]), 濕季PBIAS=pb(e[~dk], o[~dk]), r=r, KGE=1 - np.sqrt((r - 1) ** 2 + (a - 1) ** 2 + (b - 1) ** 2),
                雨日頻率比=(e >= 1).mean() / (o >= 1).mean())
rows = []
Pv = P.values
for nm, m_ in meta.items():
    p = m_['最近氣象點']; o = obs[nm]
    for mask in range(1, 512):
        g = A.loc[p, f'm{mask:03d}']; rows.append(dict(站=nm, 方法='最近站', mask=mask, **metrics(P[g].values, o)))
        for meth, (w, pl, ml) in W.items():
            rows.append(dict(站=nm, 方法=meth, mask=mask, **metrics(Pv @ w[ml.index(mask), pl.index(p)], o)))
R = pd.DataFrame(rows); R['保留站數k'] = R['mask'].map(lambda m: bin(m).count('1')); R['高山站分組'] = R['mask'].map(group)
R['海拔帶'] = R['站'].map(lambda s: '高山（≥1,000 m）' if M.loc[s, '海拔_m'] >= 1000 else '中低海拔')
R.to_csv(f'{OUT}/V1_逐站逐方法逐組_指標.csv', index=False, encoding='utf-8-sig')
MO = ['最近站', 'IDW', 'Kriging', 'CAI']; G = ['兩站都在', '缺向陽', '缺霧鹿', '兩站都缺']
f9 = R[R['mask'] == 511].pivot(index='站', columns='方法', values='PBIAS')[MO].round(1)
f9 = M[['海拔_m', '在流域內', '氣象點距離_km']].join(f9).sort_values('海拔_m', ascending=False); f9.to_csv(f'{OUT}/V2_9站全開_各站PBIAS.csv', encoding='utf-8-sig')
summ = []
for band in ['高山（≥1,000 m）', '中低海拔']:
    for meth in MO:
        x = R[(R['海拔帶'] == band) & (R['方法'] == meth)]
        for gname in G:
            y = x[x['高山站分組'] == gname]
            summ.append(dict(海拔帶=band, 方法=meth, 分組=gname, PBIAS中位數=y.PBIAS.median(), 絕對PBIAS中位數=y.PBIAS.abs().median(),
                             乾季PBIAS中位數=y['乾季PBIAS'].median(), r中位數=y.r.median(), KGE中位數=y.KGE.median(), 雨日頻率比中位數=y['雨日頻率比'].median()))
S = pd.DataFrame(summ).round(3); S.to_csv(f'{OUT}/V3_海拔帶x方法x分組_中位數.csv', index=False, encoding='utf-8-sig')
# 圖 1：9 站全開，各站 PBIAS vs 海拔
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
mk = dict(最近站='o', IDW='s', Kriging='^', CAI='D')
for meth in MO:
    ax[0].scatter(f9['海拔_m'], f9[meth], marker=mk[meth], label=meth, s=28, alpha=.8)
ax[0].axhline(0, c='k', lw=.6); ax[0].set_xlabel('驗證站海拔 (m)'); ax[0].set_ylabel('PBIAS (%)'); ax[0].set_title('(a) 9 站全開：各驗證站雨量偏差'); ax[0].legend(fontsize=7)
hb = S[S['海拔帶'] == '高山（≥1,000 m）'].pivot(index='分組', columns='方法', values='PBIAS中位數').reindex(G)[MO]
hb.plot.bar(ax=ax[1], rot=0, width=.8); ax[1].axhline(0, c='k', lw=.6); ax[1].set_ylabel('PBIAS 中位數 (%)'); ax[1].set_xlabel('')
ax[1].set_title('(b) 高山驗證站（紅石、摩天、南天池、利嘉林道）'); ax[1].legend(fontsize=7)
fig.tight_layout(); fig.savefig(f'{OUT}/F_V1_獨立驗證.png', dpi=300)
# 圖 2：雨量—海拔散布（實測）
fig, ax = plt.subplots(figsize=(5, 4))
ax.scatter(M['海拔_m'].astype(float), M['實測年均_mm'].astype(float), c='C0', label='氣象署驗證站')
for s, r in M.iterrows(): ax.annotate(s, (float(r['海拔_m']), float(r['實測年均_mm'])), fontsize=6, xytext=(2, 2), textcoords='offset points')
gm = P.mean() * 365.25; gi = pd.read_csv(f'{RES}/00_雨量站與氣象點/雨量站資訊_9站.csv', encoding='utf-8-sig').set_index('英文代號')
ax.scatter(gi.loc[GN, '海拔_m'], gm[GN], c='C3', marker='s', label='水利署 9 站')
for g in GN: ax.annotate(gi.loc[g, '站名'], (gi.loc[g, '海拔_m'], gm[g]), fontsize=6, xytext=(2, -8), textcoords='offset points', color='C3')
ax.set_xlabel('海拔 (m)'); ax.set_ylabel('年平均雨量 (mm, 2017–2023/06，有值日)'); ax.legend(fontsize=7); fig.tight_layout(); fig.savefig(f'{OUT}/F_V2_雨量海拔.png', dpi=300)
L = ['== 驗證站 ==', M.to_string(), '\n== 9 站全開 PBIAS（%）==', f9.to_string(), '\n== 海拔帶 × 方法 × 分組（中位數，511 組）==', S.to_string(index=False)]
open(f'{OUT}/摘要.txt', 'w', encoding='utf-8').write('\n'.join(L)); print('\n'.join(L))
