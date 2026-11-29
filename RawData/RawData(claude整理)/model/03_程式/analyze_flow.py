"""文章一：減站實驗 流量層級分析（台東大橋 cha001，以 9 站全開 m511 為基準）"""
import csv, glob, os, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
for f in font_manager.findSystemFonts():
    if 'NotoSansCJK' in f: font_manager.fontManager.addfont(f)
plt.rcParams['font.family'] = 'Noto Sans CJK TC'
plt.rcParams['axes.unicode_minus'] = False

RES = '/home/claude/exp/results'
OUT = f'{RES}/analysis'; os.makedirs(OUT, exist_ok=True)
AREA_KM2 = 1574.08
summ = pd.read_csv(f'{RES}/summary.csv').drop_duplicates('mask', keep='last')
GN = ['dianguang', 'liji', 'luming', 'shangli', 'taitung', 'wuling', 'wulu', 'xiangyang', 'xinwu']
ZH = dict(dianguang='電光', liji='利吉', luming='鹿鳴', shangli='上里', taitung='台東', wuling='武陵', wulu='霧鹿', xiangyang='向陽', xinwu='新武')

def load(m):
    d = pd.read_csv(f'{RES}/flow/m{m:03d}.csv'); return d['flo_out_cms'].to_numpy(float)
ref = load(511)

def fdc_q(x, p):  # 被超越 p% 時間的流量
    return np.percentile(x, 100 - p)

def metrics(sim, obs):
    r = np.corrcoef(obs, sim)[0, 1]
    a = sim.std() / obs.std(); b = sim.mean() / obs.mean()
    out = dict(NSE=1 - ((obs - sim) ** 2).sum() / ((obs - obs.mean()) ** 2).sum(),
               KGE=1 - np.sqrt((r - 1) ** 2 + (a - 1) ** 2 + (b - 1) ** 2),
               PBIAS=(sim.sum() - obs.sum()) / obs.sum() * 100, r=r)
    for p in (50, 80, 90):
        out[f'Q{p}_err%'] = (fdc_q(sim, p) - fdc_q(obs, p)) / fdc_q(obs, p) * 100
    out['低流量天數比'] = None
    return out

rows = []
for _, s in summ.iterrows():
    if not s['ok']: continue
    sim = load(int(s['mask']))
    m = metrics(sim, ref)
    m.update(mask=int(s['mask']), k=int(s['k']), stations=s['stations'], 密度_站每100km2=s['k'] / AREA_KM2 * 100,
             precip_mm=s['precip_aa_mm'], 雨量偏差_pct=(s['precip_aa_mm'] / summ.loc[summ['mask'] == 511, 'precip_aa_mm'].iloc[0] - 1) * 100)
    for g in GN: m[g] = int(g in s['stations'].split('+'))
    rows.append(m)
df = pd.DataFrame(rows).drop(columns=['低流量天數比']).sort_values(['k', 'mask'])
df.to_csv(f'{OUT}/各組合指標_cha001.csv', index=False, encoding='utf-8-sig')

# 依站數彙整
mets = ['雨量偏差_pct', 'NSE', 'KGE', 'PBIAS', 'Q50_err%', 'Q80_err%', 'Q90_err%']
agg = []
for k, g in df.groupby('k'):
    row = {'k': k, 'n_組合': len(g), '密度_站每100km2': round(k / AREA_KM2 * 100, 3)}
    for mt in mets:
        v = g[mt].to_numpy()
        av = np.abs(v) if mt not in ('NSE', 'KGE') else v
        row[f'{mt}_中位數'] = np.median(v)
        row[f'{mt}_P5'] = np.percentile(v, 5); row[f'{mt}_P95'] = np.percentile(v, 95)
        if mt not in ('NSE', 'KGE'): row[f'|{mt}|_中位數'] = np.median(av)
    agg.append(row)
agg = pd.DataFrame(agg); agg.to_csv(f'{OUT}/依站數彙整.csv', index=False, encoding='utf-8-sig')

# 各站貢獻：同一 k 之下，含該站 vs 不含該站的 |Q80 誤差| 與 KGE 差
contrib = []
for g in GN:
    for k in range(2, 9):
        sub = df[df.k == k]
        a, b = sub[sub[g] == 1], sub[sub[g] == 0]
        if len(a) and len(b):
            contrib.append(dict(station=f'{g}({ZH[g]})', k=k, KGE_含減不含=a.KGE.median() - b.KGE.median(),
                                absQ80_含減不含=a['Q80_err%'].abs().median() - b['Q80_err%'].abs().median(),
                                absPBIAS_含減不含=a.PBIAS.abs().median() - b.PBIAS.abs().median()))
cdf = pd.DataFrame(contrib); cdf.to_csv(f'{OUT}/各站貢獻.csv', index=False, encoding='utf-8-sig')

# 圖：站數－誤差
fig, ax = plt.subplots(2, 3, figsize=(15, 8.5))
panels = [('KGE', 'KGE（對 9 站基準）'), ('PBIAS', '總量偏差 PBIAS (%)'), ('雨量偏差_pct', '流域年雨量偏差 (%)'),
          ('Q50_err%', 'Q50 相對誤差 (%)'), ('Q80_err%', 'Q80 相對誤差 (%)'), ('Q90_err%', 'Q90 相對誤差 (%)')]
ks = sorted(df.k.unique())
for a, (mt, title) in zip(ax.ravel(), panels):
    data = [df[df.k == k][mt].to_numpy() for k in ks]
    a.boxplot(data, positions=ks, widths=0.6, whis=(5, 95), showfliers=True, flierprops=dict(markersize=2, alpha=.4))
    a.axhline(1 if mt == 'KGE' else 0, color='gray', lw=.8, ls='--')
    a.set_title(title); a.set_xlabel('保留雨量站數'); a.grid(alpha=.3)
    sec = a.secondary_xaxis('top', functions=(lambda x: x / AREA_KM2 * 100, lambda d: d * AREA_KM2 / 100))
    sec.set_xlabel('站／100 km²', fontsize=8); sec.tick_params(labelsize=7)
fig.suptitle('卑南溪（台東大橋）雨量站減量對流量的影響：511 組站網組合（盒＝四分位，鬚＝5–95%）', fontsize=13)
fig.tight_layout(); fig.savefig(f'{OUT}/站數_誤差圖.png', dpi=130)
print(agg[['k', 'n_組合', 'KGE_中位數', 'KGE_P5', '|PBIAS|_中位數', '|Q80_err%|_中位數', 'Q80_err%_P5', 'Q80_err%_P95', '|Q90_err%|_中位數']].round(2).to_string())

# 圖2：依「山區站（霧鹿、向陽）是否保留」分組
df['山區站'] = (df.wulu.astype(str) + df.xiangyang.astype(str)).map({'11': '霧鹿＋向陽都保留', '10': '只留霧鹿', '01': '只留向陽', '00': '兩站都拿掉'})
grp = df.groupby(['山區站', 'k']).agg(n=('KGE', 'size'), KGE中位數=('KGE', 'median'), PBIAS中位數=('PBIAS', 'median'),
      Q80誤差中位數=('Q80_err%', 'median'), Q90誤差中位數=('Q90_err%', 'median'), 雨量偏差中位數=('雨量偏差_pct', 'median')).round(2)
grp.to_csv(f'{OUT}/依山區站分組彙整.csv', encoding='utf-8-sig')
fig, ax = plt.subplots(1, 3, figsize=(16, 5))
cols = {'霧鹿＋向陽都保留': 'tab:green', '只留霧鹿': 'tab:blue', '只留向陽': 'tab:orange', '兩站都拿掉': 'tab:red'}
for a, (mt, t) in zip(ax, [('KGE', 'KGE'), ('Q80_err%', 'Q80 相對誤差 (%)'), ('Q90_err%', 'Q90 相對誤差 (%)')]):
    for name, c in cols.items():
        sub = df[df['山區站'] == name]
        a.scatter(sub.k + {'霧鹿＋向陽都保留': -.2, '只留霧鹿': -.07, '只留向陽': .07, '兩站都拿掉': .2}[name], sub[mt], s=8, alpha=.5, color=c, label=name)
        med = sub.groupby('k')[mt].median(); a.plot(med.index, med.values, color=c, lw=2)
    a.axhline(1 if mt == 'KGE' else 0, color='gray', ls='--', lw=.8); a.set_xlabel('保留雨量站數'); a.set_title(t); a.grid(alpha=.3)
    if mt != 'KGE': a.set_ylim(-110, 300)
ax[0].set_ylim(-0.6, 1.05); ax[0].legend(fontsize=9)
fig.suptitle('站數之外，「留哪幾站」的影響：依高山雨量站（霧鹿 925 m、向陽 2362 m）是否保留分組（點＝各組合，線＝中位數）')
fig.tight_layout(); fig.savefig(f'{OUT}/山區站分組_誤差圖.png', dpi=130)
