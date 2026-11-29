"""Fig. S19 九座水利署站與 16 座氣象署驗證站的年平均雨量與海拔（2026-11-29, claude-chat；取代 indep_validation.py 的 F_V2，改善標籤可讀性）。
資料：9 站逐日雨量取自 RawData/RawData(claude整理)/model/01_SWATplus模型_9站基準_TxtInOut.zip 的 *.pcp（與主分析相同）；
      驗證站年均雨量取自 analysis/validation/V0_驗證站清單.csv（實測年均_mm，有值日）。期間 2017-01-01～2023-06-30。
版面：(a) 全範圍，標示海拔 ≥ 500 m 的測站與向陽、霧鹿；(b) 放大 0–600 m，標示低海拔水利署站。
用法：python figS19_rain_elev.py ; RGNS_LANG=en python figS19_rain_elev.py
"""
from common import *
import zipfile, pandas as pd, numpy as np
from matplotlib.patches import Rectangle
enc = 'utf-8-sig'
gi = pd.read_csv(RAW + 'results/00_雨量站與氣象點/雨量站資訊_9站.csv', encoding=enc)
z = zipfile.ZipFile(RAW + 'model/01_SWATplus模型_9站基準_TxtInOut.zip'); names = z.namelist()
g9 = []
for _, r in gi.iterrows():
    n = [x for x in names if x.split('/')[-1] == r['檔名']][0]
    L = [l.split() for l in z.read(n).decode().split('\n')[3:] if l.strip()]
    s = pd.Series([float(a[2]) for a in L], index=pd.to_datetime([f'{a[0]}-01-01' for a in L]) + pd.to_timedelta([int(a[1]) - 1 for a in L], unit='D'))
    g9.append(dict(zh=r['站名'].replace('台東', '臺東'), en=r['英文代號'].capitalize(), z=r['海拔_m'], p=s.loc['2017-01-01':'2023-06-30'].mean() * 365.25))
g9 = pd.DataFrame(g9).set_index('zh')
EN = {'紅石': 'Hongshi', '摩天': 'Motian', '南天池': 'Nantianchi', '利嘉林道': 'Lijia Forest Rd.', '下馬': 'Xiama', '利嘉': 'Lijia'}
v = pd.read_csv(AN + 'validation/V0_驗證站清單.csv', encoding=enc, index_col=0)
v = v.assign(z=v['海拔_m'].astype(float), p=v['實測年均_mm'].astype(float))
hi = v[v.z >= 500]; lo = v[v.z < 500]
RED, BLUE, GRAY = '#C0392B', '#2E6FA7', '#9AA5B1'
def nm(zh, en): return zh if ZH else en
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.4), gridspec_kw={'width_ratios': [1.35, 1]})
a = ax[0]
a.scatter(lo.z, lo.p, s=22, c=GRAY, edgecolors='none', zorder=2, label=T(f'氣象署驗證站（< 500 m，{len(lo)} 站）', f'CWA gauges (< 500 m, n = {len(lo)})'))
a.scatter(hi.z, hi.p, s=30, c=BLUE, edgecolors='none', zorder=3, label=T(f'氣象署驗證站（≥ 500 m，{len(hi)} 站）', f'CWA gauges (≥ 500 m, n = {len(hi)})'))
a.scatter(g9.z, g9.p, s=30, c=RED, marker='s', zorder=4, label=T('水利署 9 站', 'WRA gauges (9)'))
off = {'南天池': (-8, -4, 'right'), '利嘉林道': (8, 2, 'left'), '紅石': (8, 3, 'left'), '摩天': (8, -9, 'left'), '下馬': (0, 7, 'center'), '利嘉': (7, -3, 'left')}
for s, r in hi.iterrows():
    dx, dy, ha = off[s]; a.annotate(nm(s, EN[s]), (r.z, r.p), xytext=(dx, dy), textcoords='offset points', fontsize=7, color=BLUE, ha=ha)
for s, (dx, dy, ha) in {'向陽(2)': (-8, 4, 'right'), '霧鹿': (6, -11, 'left')}.items():
    r = g9.loc[s]; a.annotate(nm(s, r.en), (r.z, r.p), xytext=(dx, dy), textcoords='offset points', fontsize=7, color=RED, ha=ha)
a.add_patch(Rectangle((-20, 1100), 620, 800, fill=False, ls='--', lw=0.7, ec='#555', zorder=1))
a.text(-5, 1885, '(b)', fontsize=7, color='#555', ha='left', va='top')
a.set_xlim(-60, 2850); a.set_ylim(1050, 3450)
a.set_xlabel(T('海拔 (m)', 'Elevation (m)')); a.set_ylabel(T('年平均雨量 (mm/yr)', 'Mean annual rainfall (mm/yr)'))
a.legend(frameon=False, fontsize=6.6, loc='upper left'); grid(a); panel(a, T('(a) 全部測站', '(a) All gauges'))
b = ax[1]
lo2 = v[(v.z < 600)]
b.scatter(lo2.z, lo2.p, s=22, c=[BLUE if z >= 500 else GRAY for z in lo2.z], edgecolors='none', zorder=2)
g = g9[g9.z < 600]; b.scatter(g.z, g.p, s=30, c=RED, marker='s', zorder=4)
pos = {'上里': (330, 1640), '武陵': (330, 1640), '鹿鳴橋': (120, 1700), '利吉國小': (15, 1560), '電光': (330, 1300), '臺東(7)': (60, 1215), '新武(3)': (300, 1150)}
done = set()
for s, (tx, ty) in pos.items():
    r = g9.loc[s]
    if s in ('上里', '武陵'):
        for k in ('上里', '武陵'): b.annotate('', (g9.loc[k].z, g9.loc[k].p), xytext=(tx + 40, ty - 10), arrowprops=dict(arrowstyle='-', lw=0.5, color=RED))
        if '上武' not in done: b.text(tx, ty, nm('上里、武陵', 'Shangli, Wuling'), fontsize=7, color=RED, va='bottom'); done.add('上武')
        continue
    b.annotate(nm(s, r.en), (r.z, r.p), xytext=(tx, ty), textcoords='data', fontsize=7, color=RED, va='center',
               arrowprops=dict(arrowstyle='-', lw=0.5, color=RED, shrinkA=0, shrinkB=3))
r = v.loc['利嘉']; b.annotate(nm('利嘉', 'Lijia'), (r.z, r.p), xytext=(6, 4), textcoords='offset points', fontsize=7, color=BLUE)
b.set_xlim(-20, 600); b.set_ylim(1100, 1900)
b.set_xlabel(T('海拔 (m)', 'Elevation (m)')); grid(b); panel(b, T('(b) 放大：海拔 < 600 m', '(b) Zoom: elevation < 600 m'))
b.text(0.02, 0.98, T('灰點為中低海拔氣象署站，站名見 Table 2', 'Grey: low-elevation CWA gauges (see Table 2)'), transform=b.transAxes, fontsize=6.2, color='#666', ha='left', va='top')
fig.tight_layout(); save(fig, 'FigS19_rain_elev')
print(g9.round(0).to_string()); print(v[['z', 'p']].to_string())
