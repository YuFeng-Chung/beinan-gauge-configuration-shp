"""
重新產生學生「文章一 進度報告（二）」（2026-11-20）的圖 5、19、20、21、22、23。

用法（研究室 PC 或個人 Mac 都可以）：
    cd "<專案資料夾>/analysis/report"
    python make_figs_student_report.py              # 中文版
    python make_figs_student_report.py --lang en    # 英文版（投稿用）
    python make_figs_student_report.py --dpi 600    # 改解析度（預設 300）

需要的套件：pandas numpy scipy matplotlib geopandas
（RGNS venv 沒有 geopandas 時：pip install geopandas）

資料全部讀 ../../RawData/RawData(claude整理)/（唯讀），輸出到 fig/學生報告重製/。
"""
import argparse, os, sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Patch
from matplotlib.lines import Line2D
warnings.filterwarnings('ignore')

ap = argparse.ArgumentParser()
ap.add_argument('--lang', default='zh', choices=['zh', 'en'])
ap.add_argument('--dpi', type=int, default=300)
ap.add_argument('--raw', default=None, help='RawData(claude整理) 路徑；預設為 ../../RawData/RawData(claude整理)')
ap.add_argument('--out', default=None)
A = ap.parse_args()
HERE = Path(__file__).resolve().parent
R = Path(A.raw) if A.raw else HERE.parent.parent / 'RawData' / 'RawData(claude整理)'
OUT = Path(A.out) if A.out else HERE / 'fig' / '學生報告重製'
OUT.mkdir(parents=True, exist_ok=True)
if not R.exists():
    sys.exit(f'找不到資料夾：{R}')
ZH = A.lang == 'zh'
T = lambda zh, en: zh if ZH else en

# ---------- 共同樣式 ----------
FONTS = ['Noto Sans CJK TC', 'Microsoft JhengHei', 'PingFang TC', 'Heiti TC', 'Arial Unicode MS', 'DejaVu Sans']
plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': FONTS, 'axes.unicode_minus': False,
                     'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': '#888',
                     'axes.grid': True, 'grid.color': '#e6e6e3', 'grid.linewidth': 0.6, 'legend.frameon': False,
                     'figure.facecolor': 'white', 'savefig.facecolor': 'white'})
INK, MUTED = '#333333', '#777777'
C_OBS, C_SIM = '#333333', '#2a78d6'
GRP = ['兩站都在', '缺霧鹿', '缺向陽', '兩站都缺']
GRP_EN = {'兩站都在': 'Both kept', '缺霧鹿': 'No Wulu', '缺向陽': 'No Xiangyang', '兩站都缺': 'Both removed'}
GCOL = {'兩站都在': '#2a78d6', '缺霧鹿': '#1baf7a', '缺向陽': '#eb6834', '兩站都缺': '#eda100'}
gname = lambda g: g if ZH else GRP_EN[g]
P0, P1 = '2017-01-01', '2023-07-01'           # 分析期（不含 P1）

def save(fig, name):
    fig.savefig(OUT / f"{name}{'' if ZH else '_en'}.png", dpi=A.dpi, bbox_inches='tight')
    plt.close(fig)
    print('  ->', name)

def metrics(sim, obs):
    m = obs.notna() & sim.notna() & (obs >= 0)
    s, o = sim[m].values, obs[m].values
    nse = 1 - ((s - o) ** 2).sum() / ((o - o.mean()) ** 2).sum()
    r = np.corrcoef(s, o)[0, 1]
    kge = 1 - np.sqrt((r - 1) ** 2 + (s.std() / o.std() - 1) ** 2 + (s.mean() / o.mean() - 1) ** 2)
    pb = (s.sum() - o.sum()) / o.sum() * 100
    q = lambda x, p: np.percentile(x, 100 - p)          # Qp：p% 時間超過的流量
    return dict(n=int(m.sum()), NSE=nse, KGE=kge, PBIAS=pb,
                Q80=(q(s, 80) / q(o, 80) - 1) * 100, Q90=(q(s, 90) / q(o, 90) - 1) * 100,
                q80s=q(s, 80), q80o=q(o, 80), q90s=q(s, 90), q90o=q(o, 90))

def fdc(ax, x, **kw):
    x = np.sort(np.asarray(x)[np.isfinite(x)])[::-1]
    p = np.arange(1, len(x) + 1) / (len(x) + 1) * 100
    ax.plot(p, x, **kw)

def fdc_axes(ax):
    ax.set_yscale('log'); ax.set_xlim(0, 100)
    ax.set_xlabel(T('超越機率（%）', 'Exceedance probability (%)'))
    ax.set_ylabel(T('流量（cms）', 'Discharge (m³/s)'))
    for p in (80, 90):
        ax.axvline(p, color='#bbb', lw=0.8, ls=':')
        ax.text(p, 1.02, f'Q{p}', transform=ax.get_xaxis_transform(), ha='center', fontsize=7.5, color=MUTED)

# ---------- 讀共用資料 ----------
obs = pd.read_csv(R / '官方數據/03_台東大橋_整理後日流量/TaitungBr_2015-2023_cleaned.csv', encoding='utf-8-sig')
obs['date'] = pd.to_datetime(obs['Date'], format='%d/%m/%Y')
obs = obs.set_index('date')['Value'].replace(-99, np.nan)
obs = obs[(obs.index >= P0) & (obs.index < P1)]
nn = pd.read_csv(R / 'results/03_台東大橋cha001_逐日流量/最近站_cms.csv', encoding='utf-8-sig', index_col=0, parse_dates=True)
nn = nn[(nn.index >= P0) & (nn.index < P1)]
base = nn['m511']
obs = obs.reindex(base.index)
combo = pd.read_csv(R / 'results/01_組合對照表_511組.csv', encoding='utf-8-sig')
res = pd.read_csv(R / 'results/02_全部組合_三層指標_最近站.csv', encoding='utf-8-sig')
log = []

# =====================================================================
# 圖 5｜9 站基準 vs 台東大橋實測
# =====================================================================
print('圖 5')
mb = metrics(base, obs)
fig, ax = plt.subplots(1, 2, figsize=(10, 3.6), gridspec_kw=dict(width_ratios=[1.7, 1]))
ax[0].plot(obs.index, obs.values, color=C_OBS, lw=0.7, label=T('實測', 'Observed'))
ax[0].plot(base.index, base.values, color=C_SIM, lw=0.7, alpha=0.9, label=T('9 站基準（未率定）', '9-gauge baseline (uncalibrated)'))
ax[0].set_yscale('log'); ax[0].set_ylabel(T('流量（cms）', 'Discharge (m³/s)'))
ax[0].legend(loc='upper left', ncol=2, fontsize=8)
ax[0].set_title(T('(a) 台東大橋逐日流量，2017-01～2023-06', '(a) Daily discharge at Taitung Bridge, 2017-01 to 2023-06'), loc='left', fontsize=9)
m = obs.notna()
fdc(ax[1], obs[m], color=C_OBS, lw=1.4, label=T('實測', 'Observed'))
fdc(ax[1], base[m], color=C_SIM, lw=1.4, label=T('9 站基準', 'Baseline'))
fdc_axes(ax[1]); ax[1].legend(fontsize=8, loc='lower left')
ax[1].set_title(T('(b) 流量延時曲線', '(b) Flow duration curve'), loc='left', fontsize=9)
txt = (f"KGE {mb['KGE']:.3f}　NSE {mb['NSE']:.3f}\nPBIAS {mb['PBIAS']:+.1f}%\nQ80 {mb['Q80']:+.0f}%　Q90 {mb['Q90']:+.0f}%\n"
       + T(f"有效天數 {mb['n']:,}", f"n = {mb['n']:,} days"))
ax[1].text(0.97, 0.97, txt, transform=ax[1].transAxes, ha='right', va='top', fontsize=8,
           bbox=dict(boxstyle='round,pad=0.4', fc='white', ec='#ccc'))
fig.tight_layout(); save(fig, '圖05_9站基準與台東大橋實測')
log.append(('圖5', f"KGE {mb['KGE']:.3f} NSE {mb['NSE']:.3f} PBIAS {mb['PBIAS']:.1f}% Q80 {mb['Q80']:.1f}% Q90 {mb['Q90']:.1f}% n={mb['n']}"))

# =====================================================================
# 圖 19｜PLAPS＝0 與 3.5
# =====================================================================
print('圖 19')
pl = pd.read_csv(R / 'model/05_PLAPS對照/台東大橋cha001_逐日流量_PLAPS三版本.csv', encoding='utf-8-sig', index_col=0, parse_dates=True)
pl = pl[(pl.index >= P0) & (pl.index < P1)]
pm = pd.read_csv(R / 'model/05_PLAPS對照/PLAPS對照_台東大橋指標.csv', encoding='utf-8-sig')
c0, c35, cold, cobs = pl.columns[:4]
fig, ax = plt.subplots(1, 2, figsize=(10, 3.6), gridspec_kw=dict(width_ratios=[1.2, 1]))
mo = pl[cobs].notna()
fdc(ax[0], pl.loc[mo, cobs], color=C_OBS, lw=1.6, label=T('實測', 'Observed'))
fdc(ax[0], pl.loc[mo, c0], color=C_SIM, lw=1.4, label=T('PLAPS＝0（實驗基準）', 'PLAPS = 0 (experiment baseline)'))
fdc(ax[0], pl.loc[mo, c35], color='#eb6834', lw=1.4, label='PLAPS = 3.5')
fdc_axes(ax[0]); ax[0].legend(fontsize=8, loc='lower left')
ax[0].set_title(T('(a) 流量延時曲線：PLAPS 3.5 把枯水灌高', '(a) Flow duration: PLAPS 3.5 inflates low flows'), loc='left', fontsize=9)
r0 = pm.iloc[0]; r1 = pm.iloc[1]
labs = [T('流域雨量\n(mm/年)', 'Basin rain\n(mm/yr)'), T('Q80 模擬÷實測', 'Q80 sim/obs'), T('Q90 模擬÷實測', 'Q90 sim/obs'), 'PBIAS (%)']
v0 = [r0['流域雨量_mm每年'], r0['Q80_模擬'] / r0['Q80_實測'], r0['Q90_模擬'] / r0['Q90_實測'], r0['PBIAS_pct']]
v1 = [r1['流域雨量_mm每年'], r1['Q80_模擬'] / r1['Q80_實測'], r1['Q90_模擬'] / r1['Q90_實測'], r1['PBIAS_pct']]
ax[1].axis('off')
cell = [[l, f'{a:,.0f}' if i == 0 else (f'{a:+.1f}' if i == 3 else f'{a:.2f}'),
         f'{b:,.0f}' if i == 0 else (f'{b:+.1f}' if i == 3 else f'{b:.2f}')] for i, (l, a, b) in enumerate(zip(labs, v0, v1))]
tb = ax[1].table(cellText=cell, colLabels=['', 'PLAPS = 0', 'PLAPS = 3.5'], loc='center', cellLoc='center', colWidths=[0.42, 0.29, 0.29])
tb.auto_set_font_size(False); tb.set_fontsize(9); tb.scale(1, 1.9)
for (i, j), c in tb.get_celld().items():
    c.set_edgecolor('#ddd')
    if i == 0: c.set_text_props(weight='bold'); c.set_facecolor('#f3f3f1')
ax[1].set_title(T('(b) 總水量接近實測，但枯水是實測的 3.8–7 倍', '(b) Total volume matches, low flows 3.8–7× observed'), loc='left', fontsize=9)
fig.tight_layout(); save(fig, '圖19_PLAPS對照')
log.append(('圖19', f"rain {r0['流域雨量_mm每年']:.0f}->{r1['流域雨量_mm每年']:.0f}; Q80 ratio {v1[1]:.2f}; Q90 ratio {v1[2]:.2f}; PBIAS {v1[3]:+.1f}"))

# =====================================================================
# 圖 20｜上里站負責範圍與 TReAD
# =====================================================================
print('圖 20')
import geopandas as gpd
from pyproj import Transformer
lsu = gpd.read_file(R / 'gis/Shapes/lsus2.shp')
hru = pd.read_csv(R / 'results/06_雨量分配_442氣象點/HRU_氣象點_河段對照_295個.csv', encoding='utf-8-sig')
wp = pd.read_csv(R / 'results/00_雨量站與氣象點/氣象點_442點.csv', encoding='utf-8-sig')
hru = hru.merge(wp[['氣象點名稱', '9站全開時指派的雨量站']], left_on='氣象點', right_on='氣象點名稱', how='left')
hru['ch'] = hru['channel'].str.replace('cha', '').astype(int)
lsu = lsu.merge(hru[['ch', '9站全開時指派的雨量站', '平均高程_m', '面積_ha']], left_on='Channel', right_on='ch', how='left')
sl = lsu['9站全開時指派的雨量站'] == '上里'
area_sl = lsu.loc[sl, '面積_ha'].sum() / 100; area_all = lsu['面積_ha'].sum() / 100
z_sl = np.average(lsu.loc[sl, '平均高程_m'], weights=lsu.loc[sl, '面積_ha'])
p1000 = lsu.loc[sl & (lsu['平均高程_m'] > 1000), '面積_ha'].sum() / lsu.loc[sl, '面積_ha'].sum() * 100
riv = gpd.read_file(R / 'gis/Shapes/rivs1.shp')
st = pd.read_csv(R / 'results/00_雨量站與氣象點/雨量站資訊_9站.csv', encoding='utf-8-sig')
tf = Transformer.from_crs('EPSG:4326', 'EPSG:3826', always_xy=True)
st['x'], st['y'] = tf.transform(st['經度'].values, st['緯度'].values)
yr = pd.read_csv(R / 'model/06_上里負責區_TReAD日雨量/上里負責區_年雨量比較.csv', encoding='utf-8-sig')
yr = yr[(yr['年'] >= 2017) & (yr['年'] <= 2022)]

fig = plt.figure(figsize=(10, 5.2))
a0 = fig.add_axes([0.0, 0.0, 0.50, 0.90]); a1 = fig.add_axes([0.60, 0.12, 0.39, 0.70])
lsu.plot(ax=a0, color=np.where(sl, '#eb6834', '#e3e6ea'), edgecolor='white', linewidth=0.3)
lsu.dissolve().boundary.plot(ax=a0, color=INK, linewidth=0.9)
riv.plot(ax=a0, color='#2a78d6', linewidth=0.4, alpha=0.7)
for _, s in st.iterrows():
    hi = s['站名'] == '上里'
    a0.scatter(s.x, s.y, s=40 if hi else 22, marker='^', color='#b23b0e' if hi else INK, edgecolor='white', linewidth=0.6, zorder=5)
    nm = s['站名'] if ZH else s['英文代號'].capitalize()
    a0.annotate(f"{nm} {int(s['海拔_m'])} m", (s.x, s.y), xytext=(4, 3), textcoords='offset points', fontsize=7, color=INK, zorder=6)
a0.set_axis_off(); a0.set_aspect('equal')
a0.legend(handles=[Patch(color='#eb6834', label=T(f'上里站負責範圍 {area_sl:,.0f} km²（{area_sl/area_all*100:.1f}%）',
                                                  f'Area assigned to Shangli: {area_sl:,.0f} km² ({area_sl/area_all*100:.1f}%)')),
                   Patch(color='#e3e6ea', label=T('其他 8 站負責範圍', 'Areas of the other 8 gauges')),
                   Line2D([], [], marker='^', ls='', color=INK, label=T('雨量站', 'Rain gauge'))],
           loc='upper left', bbox_to_anchor=(0.0, 0.0), ncol=2, fontsize=7.5)
a0.set_title(T(f'(a) 最近站法下上里站（274 m）負責的山區\n　　面積加權平均海拔 {z_sl:,.0f} m，{p1000:.0f}% 高於 1,000 m',
               f'(a) Mountain area assigned to Shangli (274 m)\n     area-weighted mean elevation {z_sl:,.0f} m; {p1000:.0f}% above 1,000 m'),
             loc='left', fontsize=9)
x = np.arange(len(yr)); w = 0.38
a1.bar(x - w / 2, yr['上里站_實測'], w, color='#9aa3ad', label=T('上里站實測', 'Shangli gauge'))
a1.bar(x + w / 2, yr['TReAD_HRU面積加權平均'], w, color='#eb6834', label=T('TReAD（負責範圍面積加權）', 'TReAD (area-weighted)'))
for i, rr in enumerate(yr['比值_TReAD除以上里站']):
    a1.annotate(f'×{rr:.2f}', (i + w / 2, yr['TReAD_HRU面積加權平均'].iloc[i]), xytext=(0, 2), textcoords='offset points', ha='center', fontsize=7.5)
a1.set_xticks(x, yr['年'].astype(int)); a1.set_ylabel(T('年雨量（mm）', 'Annual rainfall (mm)'))
a1.legend(fontsize=8, loc='upper right')
a1.set_title(T('(b) 同一範圍：上里站 vs TReAD 年雨量（2017–2022）', '(b) Same area: Shangli gauge vs TReAD (2017–2022)'), loc='left', fontsize=9)
save(fig, '圖20_上里負責區與TReAD')
log.append(('圖20', f"上里 area {area_sl:.0f} km2 ({area_sl/area_all*100:.1f}%), mean elev {z_sl:.0f} m, >1000m {p1000:.0f}%; ratio {yr['比值_TReAD除以上里站'].min():.2f}-{yr['比值_TReAD除以上里站'].max():.2f}"))

# =====================================================================
# 圖 21｜NSE、KGE 看不出枯水誤差（m382）
# =====================================================================
print('圖 21')
m382 = nn['m382']
mm = metrics(m382, base)
r382 = res[res['組合代號'] == 'm382'].iloc[0]
fig, ax = plt.subplots(1, 2, figsize=(10, 3.6), gridspec_kw=dict(width_ratios=[1.6, 1]))
y20 = (base.index >= '2020-01-01') & (base.index < '2021-01-01')
ax[0].plot(base.index[y20], base[y20], color=C_SIM, lw=1.1, label=T('9 站基準 m511', 'Baseline m511'))
ax[0].plot(base.index[y20], m382[y20], color='#eb6834', lw=1.1, label=T('m382（拿掉電光、向陽）', 'm382 (Dianguang & Xiangyang removed)'))
ax[0].set_yscale('log'); ax[0].set_ylabel(T('流量（cms）', 'Discharge (m³/s)')); ax[0].legend(fontsize=8, loc='upper left')
ax[0].set_title(T('(a) 2020 年逐日流量：洪峰幾乎重合，低流量差很多', '(a) Daily flow, 2020: peaks match, low flows do not'), loc='left', fontsize=9)
fdc(ax[1], base, color=C_SIM, lw=1.4, label='m511'); fdc(ax[1], m382, color='#eb6834', lw=1.4, label='m382')
fdc_axes(ax[1]); ax[1].legend(fontsize=8, loc='lower left')
txt = (f"{T('對 9 站基準', 'vs. baseline')}\nNSE {mm['NSE']:.3f}　KGE {mm['KGE']:.3f}\nQ80 {mm['Q80']:+.0f}%　Q90 {mm['Q90']:+.0f}%\n"
       + T(f"總年發電量 {r382['總發電量偏差_pct']:+.0f}%（固定設計）", f"Annual energy {r382['總發電量偏差_pct']:+.0f}% (fixed design)"))
ax[1].text(0.97, 0.97, txt, transform=ax[1].transAxes, ha='right', va='top', fontsize=8, bbox=dict(boxstyle='round,pad=0.4', fc='white', ec='#ccc'))
ax[1].set_title(T('(b) 流量延時曲線', '(b) Flow duration curve'), loc='left', fontsize=9)
fig.tight_layout(); save(fig, '圖21_NSE與KGE掩蓋枯水誤差_m382')
log.append(('圖21', f"m382 NSE {mm['NSE']:.3f} KGE {mm['KGE']:.3f} Q80 {mm['Q80']:.1f}% Q90 {mm['Q90']:.1f}% energy {r382['總發電量偏差_pct']:.1f}% (table: NSE {r382['對基準_NSE']:.3f} KGE {r382['對基準_KGE']:.3f} Q80 {r382['對基準_Q80誤差_pct']:.1f} Q90 {r382['對基準_Q90誤差_pct']:.1f})"))

# =====================================================================
# 圖 22｜79 場址排名與海拔（固定設計、最近站）
# =====================================================================
print('圖 22')
site = pd.read_csv(R / 'results/04_候選場址79個_屬性表.csv', encoding='utf-8-sig')
E = pd.read_csv(R / 'results/05_候選場址79個_年發電量MWh_固定設計_最近站511組.csv', encoding='utf-8-sig')
idc = [c for c in E.columns if not c.startswith('m')][0]
E = E.set_index(idc); E.index = E.index.astype(str)
site['key'] = site['channel'].astype(str)
if not set(site['key']).issubset(set(E.index)):
    site['key'] = site['基準排名'].astype(str)
E = E.loc[site['key']]
dup = combo['最近站法_結果與此組完全相同'].isna()
cb = combo[dup & (combo['組合代號'] != 'm511')].set_index('組合代號')
b0 = E['m511'].values; top_b = set(np.argsort(-b0)[:10])
rows = []
for m_ in cb.index:
    e = E[m_].values
    rows.append(dict(m=m_, grp=cb.loc[m_, '高山站分組'], rho=stats.spearmanr(b0, e).statistic,
                     top10=len(top_b & set(np.argsort(-e)[:10]))))
rk = pd.DataFrame(rows)
grp_map = {g: g for g in GRP}
gl = [g for g in GRP if g in set(rk['grp'])]
if len(gl) < 4:      # 對照表的分組名稱若不同，依霧鹿、向陽是否保留重新分組
    w_, x_ = combo.set_index('組合代號').loc[rk['m'], 'wulu'].values, combo.set_index('組合代號').loc[rk['m'], 'xiangyang'].values
    rk['grp'] = np.select([(w_ == 1) & (x_ == 1), (w_ == 0) & (x_ == 1), (w_ == 1) & (x_ == 0)], ['兩站都在', '缺霧鹿', '缺向陽'], '兩站都缺')
err = {}
for g in ['缺霧鹿', '缺向陽', '兩站都缺']:
    ms = rk.loc[rk['grp'] == g, 'm']
    err[g] = (E[ms].div(E['m511'], axis=0) - 1).median(axis=1).values * 100
zsite = site['上游集水區平均海拔_m'].values
fig, ax = plt.subplots(1, 2, figsize=(10, 3.8), gridspec_kw=dict(width_ratios=[1, 1.25]))
data = [rk.loc[rk['grp'] == g, 'rho'] for g in GRP]
bp = ax[0].boxplot(data, widths=0.55, patch_artist=True, showfliers=False, medianprops=dict(color=INK))
for p, g in zip(bp['boxes'], GRP): p.set_facecolor(GCOL[g]); p.set_alpha(0.55); p.set_edgecolor(GCOL[g])
for i, g in enumerate(GRP):
    t = rk[rk['grp'] == g]
    ax[0].annotate(T(f"ρ {t['rho'].median():.3f}\n前10同 {t['top10'].median():.0f}", f"ρ {t['rho'].median():.3f}\ntop-10 {t['top10'].median():.0f}"),
                   (i + 1, t['rho'].min()), xytext=(0, -4), textcoords='offset points', ha='center', va='top', fontsize=7.5, color=INK)
ax[0].set_xticks(range(1, 5), [gname(g) for g in GRP]); ax[0].set_ylabel(T('79 場址排名 Spearman ρ（對 9 站基準）', 'Spearman ρ of 79-site ranking'))
lo = min(d.min() for d in data); ax[0].set_ylim(lo - 0.12, 1.01)
ax[0].set_title(T(f'(a) 場址排名一致性（{len(rk)} 組獨立組合）', f'(a) Site-ranking agreement ({len(rk)} unique combinations)'), loc='left', fontsize=9)
for g in ['缺霧鹿', '缺向陽', '兩站都缺']:
    r_ = stats.spearmanr(zsite, err[g]).statistic
    ax[1].scatter(zsite, err[g], s=16, color=GCOL[g], alpha=0.8, edgecolor='white', linewidth=0.4, label=f'{gname(g)}  ρ = {r_:+.2f}')
    log.append(('圖22', f'{g} elev-error rho {r_:+.2f}'))
ax[1].axhline(0, color='#999', lw=0.8)
ax[1].set_xlabel(T('場址上游集水區平均海拔（m）', 'Mean upstream elevation of site (m)'))
ax[1].set_ylabel(T('場址年發電量誤差中位數（%）', 'Median site energy error (%)'))
ax[1].legend(fontsize=8, loc='upper left')
ax[1].set_title(T('(b) 誤差隨場址海拔變化（固定設計、最近站法）', '(b) Site error vs elevation (fixed design, nearest gauge)'), loc='left', fontsize=9)
fig.tight_layout(); save(fig, '圖22_79場址排名與海拔')
for g in GRP:
    t = rk[rk['grp'] == g]; log.append(('圖22', f"{g}: n={len(t)} rho_med {t['rho'].median():.3f} top10_med {t['top10'].median():.0f}"))

# =====================================================================
# 圖 23｜實驗流程
# =====================================================================
print('圖 23')
fig, ax = plt.subplots(figsize=(10, 3.9)); ax.set_xlim(0, 100); ax.set_ylim(0, 40); ax.axis('off')
def box(x, y, w, h, title, body, fc):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.4,rounding_size=1.2', fc=fc, ec='#bbb', lw=0.8))
    ax.text(x + 1.2, y + h - 1.6, title, fontsize=9, weight='bold', va='top', color=INK)
    ax.text(x + 1.2, y + h - 5.4, body, fontsize=7.8, va='top', color=INK, linespacing=1.45)
def arrow(x0, y0, x1, y1):
    ax.annotate('', xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle='-|>', color='#888', lw=1.1))
box(1, 22, 22, 16, T('① 雨量站組合', '① Gauge subsets'),
    T('9 站全部非空子集\n$2^9-1$ ＝ 511 組\n（最近站法獨立 383 組）\n依霧鹿、向陽是否保留\n分四組',
      'All non-empty subsets of 9 gauges\n$2^9-1$ = 511\n(383 distinct under nearest-gauge)\nGrouped by Wulu / Xiangyang'), '#eef4fc')
box(27, 22, 22, 16, T('② 雨量分配', '② Rainfall assignment'),
    T('442 氣象點\n最近站（主）／IDW／\nKriging／CAI\n只換雨量，其他輸入全固定',
      '442 weather points\nnearest (main) / IDW /\nKriging / CAI\nOnly rainfall changes'), '#eef4fc')
box(53, 22, 22, 16, T('③ SWAT+ 模擬', '③ SWAT+ runs'),
    T('rev 61.0.2，295 HRU\n2015–2016 暖機\n分析 2017-01～2023-06\n未率定，PLAPS＝0',
      'rev 61.0.2, 295 HRUs\nwarm-up 2015–2016\nanalysis 2017-01 to 2023-06\nuncalibrated, PLAPS = 0'), '#eef4fc')
box(79, 22, 20, 16, T('④ 三層比較', '④ Three-level comparison'),
    T('雨量 → 流量\n（台東大橋 Q80／Q90）\n→ 79 場址發電量\n固定設計／重新設計',
      'Rainfall → flow\n(Q80 / Q90 at outlet)\n→ energy at 79 sites\nfixed / re-design'), '#eef4fc')
for x0 in (24, 50, 76): arrow(x0 - 0.6, 30, x0 + 2.4, 30)
box(27, 2, 46, 11, T('標準答案：同一方法的 9 站全開（m511）', 'Reference: all 9 gauges, same method (m511)'),
    T('所有偏差都相對 m511 計算，不對實測比\n→ 可分離「站網造成的誤差」與「模型本身的偏差」',
      'All errors are relative to m511, not to observations\n→ isolates network-induced error from model bias'), '#fff5e8')
arrow(89, 21.4, 73.6, 9)
ax.text(1, 7.5, T('統計：ANOVA（站數 vs 配置）\nShapley 單站貢獻\n誤差傳遞斜率',
                'Stats: ANOVA (count vs configuration)\nShapley gauge contribution\nerror-propagation slopes'), fontsize=7.8, color=MUTED, va='center')
save(fig, '圖23_實驗流程')

# ---------- 數字紀錄 ----------
with open(OUT / '重製數字核對.txt', 'w', encoding='utf-8') as f:
    for k, v in log: f.write(f'{k}\t{v}\n')
print('\n'.join(f'{k}  {v}' for k, v in log))
