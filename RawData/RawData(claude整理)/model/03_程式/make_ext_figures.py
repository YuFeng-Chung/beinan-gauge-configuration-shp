"""文章一延伸分析圖（圖11–圖15）。用法：python make_ext_figures.py <tag> <輸出資料夾>"""
import sys, os, json, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.lines import Line2D
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from geo_common import *
import geopandas as gpd

tag, OUTD = sys.argv[1], sys.argv[2]; os.makedirs(OUTD, exist_ok=True)
EXT = os.environ.get('EXT_OUT', '/home/claude/exp/ext'); D = f'{EXT}/{tag}'
for f in fm.findSystemFonts():
    if 'NotoSansCJK' in f: fm.fontManager.addfont(f)
plt.rcParams.update({'font.family': 'Noto Sans CJK TC', 'axes.unicode_minus': False})
BG, INK, MUTED, LINE = '#F7F5F0', '#1F2328', '#6B6F76', '#D9D5CC'
GC = {'兩站都在': '#2a78d6', '只留霧鹿': '#eda100', '只留向陽': '#1baf7a', '兩站都缺': '#eb6834'}
GL = {'兩站都在': '霧鹿＋向陽都在', '只留霧鹿': '缺向陽', '只留向陽': '缺霧鹿', '兩站都缺': '兩站都缺'}
GORDER = list(GC)
SC = dict(xiangyang='#2F4B7C', wulu='#4F7CAC', xinwu='#7FA9A3', wuling='#A7C4A0', shangli='#D8C99B', dianguang='#E3A87C',
          luming='#C9786B', liji='#9E5A6B', taitung='#8A8A8A')
ZH2 = {v: k for k, v in ZH.items()}
def style(ax, grid='y'):
    ax.set_facecolor(BG)
    for s in ['top', 'right']: ax.spines[s].set_visible(False)
    for s in ['left', 'bottom']: ax.spines[s].set_color(LINE)
    ax.tick_params(colors=MUTED, labelsize=11)
    if grid: ax.grid(axis=grid, color=LINE, lw=.7); ax.set_axisbelow(True)
def fig(w, h): f = plt.figure(figsize=(w, h), dpi=200); f.patch.set_facecolor(BG); return f
def title(f, t, sub=None):
    f.text(.04, .965, t, fontsize=17, fontweight='bold', color=INK, va='top')
    if sub: f.text(.04, .915, sub, fontsize=11, color=MUTED, va='top')
def save(f, name): f.savefig(f'{OUTD}/{name}.png', facecolor=BG); plt.close(f); print('saved', name)

# ---------- 圖11 各河道關鍵站 ----------
A = pd.read_csv(f'{D}/A_各河道誤差.csv', index_col=0)
rv = gpd.read_file(f'{SHP}/rivs1.shp'); ws = gpd.read_file(f'{SHP}/DEMwshed.shp').dissolve()
rv['cha'] = rv.Channel.map(lambda c: f'cha{c:03d}'); rv = rv.join(A, on='cha')
g = gauges(); gp = gpd.GeoDataFrame(g, geometry=gpd.points_from_xy(g.lon, g.lat), crs=4326).to_crs(rv.crs)
f = fig(13, 8.6); title(f, '每段河道的「關鍵雨量站」：拿掉哪一站，這段河的平均流量誤差最大',
                     '以 511 組計算各站的 Shapley 值（加入該站平均讓 |平均流量誤差| 縮小多少），取最大者；線寬＝河川級序')
ax = f.add_axes([.03, .03, .55, .84]); ax.set_axis_off(); ax.set_facecolor(BG)
ws.boundary.plot(ax=ax, color=INK, lw=1.2)
for st_, sub in rv.groupby('關鍵站'):
    sub.plot(ax=ax, color=SC[ZH2[st_]], linewidth=sub.strmOrder * 0.9)
gp.plot(ax=ax, color='white', edgecolor=INK, markersize=55, zorder=5)
for n, r in gp.iterrows():
    ax.annotate(ZH[n], (r.geometry.x, r.geometry.y), xytext=(6, 4), textcoords='offset points', fontsize=10.5, fontweight='bold', color=INK)
ax2 = f.add_axes([.63, .12, .33, .7]); style(ax2, 'x')
cnt = A[A.上游面積_km2 >= 0].groupby('關鍵站').size(); area = A.groupby('關鍵站').apply(lambda x: 0)
# 各關鍵站「直接負責」的河道面積（該河道自身 HRU 面積）
h = hrus().set_index('channel'); own = h.area_ha / 100
A['own_km2'] = [own[int(c[3:])] for c in A.index]
sh = A.groupby('關鍵站').own_km2.sum().sort_values()
ax2.barh([s for s in sh.index], sh.values, color=[SC[ZH2[s]] for s in sh.index], height=.62)
for i, (s, v) in enumerate(sh.items()):
    ax2.text(v + 8, i, f'{v:.0f} km²（{v / sh.sum() * 100:.0f}%）', va='center', fontsize=10.5, color=INK)
ax2.set_xlim(0, sh.max() * 1.45); ax2.set_xlabel('以該站為關鍵站的河段，其直接集水面積（km²）', color=INK, fontsize=11)
ax2.set_title('各站「掌管」的面積', loc='left', fontsize=13, color=INK, fontweight='bold')
save(f, '圖11_各河道關鍵雨量站')

# ---------- 圖12 豐枯水期 ----------
B = pd.read_csv(f'{D}/B_豐枯水期_cha001.csv'); Y = pd.read_csv(f'{D}/B_豐枯年_cha001.csv')
f = fig(13, 6.4); title(f, '豐水期與枯水期分開看：缺高山站時，兩季的誤差都很大', '台東大橋（cha001），511 組依兩高山站保留情形分組，取 |誤差| 中位數')
labs = ['豐水期平均流量', '枯水期平均流量', '豐水期Q80', '枯水期Q80']
ax = f.add_axes([.06, .14, .52, .68]); style(ax)
x = np.arange(len(labs)); w = .2
for i, gn in enumerate(GORDER):
    v = [B[(B.指標 == l) & (B.組別 == gn)].絕對誤差中位數_pct.item() for l in labs]
    ax.bar(x + (i - 1.5) * w, v, w * .9, color=GC[gn], label=GL[gn])
    for xx, vv in zip(x + (i - 1.5) * w, v): ax.text(xx, vv + 1, f'{vv:.0f}', ha='center', fontsize=8.5, color=INK)
ax.set_xticks(x, ['豐水期\n平均流量', '枯水期\n平均流量', '豐水期\nQ80', '枯水期\nQ80'], fontsize=11, color=INK)
ax.set_ylabel('|誤差| 中位數（%，相對 9 站全開）', color=INK, fontsize=11); ax.legend(frameon=False, fontsize=10, ncol=2, loc='upper left')
ax.text(0, -0.2, '豐水期 5–10 月、枯水期 11–4 月（水利署定義）', transform=ax.transAxes, fontsize=9.5, color=MUTED)
ax = f.add_axes([.68, .14, .29, .68]); style(ax)
yt = Y.groupby(['年型', '組別']).Q80絕對誤差中位數_pct.mean().unstack(0)
wy = sorted(Y[Y.年型 == '豐水年'].年.unique()); dy = sorted(Y[Y.年型 == '枯水年'].年.unique())
for i, gn in enumerate(GORDER):
    for j, (t, mk) in enumerate([('豐水年', 'o'), ('枯水年', 's')]):
        vv = yt.loc[gn, t]; ax.scatter(i + (j - .5) * .28, vv, s=80, marker=mk, color=GC[gn], edgecolor='white', lw=1.2, zorder=3)
        ax.text(i + (j - .5) * .28, vv + 3, f'{vv:.0f}', ha='center', fontsize=9, color=INK)
ax.set_xticks(range(4), [GL[g].replace('＋', '＋\n') for g in GORDER], fontsize=10, color=INK); ax.set_xlim(-.6, 3.6)
ax.set_ylabel('當年 Q80 |誤差| 中位數（%，各年平均）', color=INK, fontsize=10.5); ax.set_ylim(0, max(92, yt.max().max() + 8))
ax.legend(handles=[Line2D([], [], marker='o', ls='', color=MUTED, label=f"豐水年 {', '.join(map(str, wy))}"), Line2D([], [], marker='s', ls='', color=MUTED, label=f"枯水年 {', '.join(map(str, dy))}")],
          frameon=False, fontsize=9, loc='upper left')
ax.set_title('豐水年 vs 枯水年（依基準年平均流量分）', loc='left', fontsize=12, color=INK, fontweight='bold')
save(f, '圖12_豐枯水期與豐枯年')

# ---------- 圖13 海拔 ----------
C2 = pd.read_csv(f'{D}/C2_海拔落差指標.csv'); C1 = pd.read_csv(f'{D}/C1_場址海拔與誤差.csv'); P = json.load(open(f'{D}/重點數字.json'))
f = fig(13, 6.4); title(f, '雨量站與它負責範圍的「海拔落差」，能解釋大部分誤差', None)
ax = f.add_axes([.06, .13, .42, .7]); style(ax, 'both')
s = C2[C2['mask'] != 511]
for gn in GORDER:
    t = s[s.組別 == gn]; ax.scatter(t.海拔落差變化_m, t.總發電量偏差_pct, s=16, color=GC[gn], alpha=.75, lw=0, label=GL[gn])
b = np.polyfit(s.海拔落差變化_m, s.總發電量偏差_pct, 1); xx = np.linspace(s.海拔落差變化_m.min(), s.海拔落差變化_m.max(), 10)
ax.plot(xx, np.polyval(b, xx), color=INK, lw=1.2, ls='--')
ax.text(.02, .04, f"r = {P['C2_r(海拔落差變化, 總發電量偏差)']}；每多 100 m 落差，年發電量約 {b[0]*100:+.1f}%", transform=ax.transAxes, fontsize=10.5, color=INK)
ax.axhline(0, color=LINE, lw=1); ax.axvline(0, color=LINE, lw=1)
ax.set_xlabel('海拔落差變化（m）：HRU 海拔 − 所用雨量站海拔，面積加權，相對 9 站全開', color=INK, fontsize=10)
ax.set_ylabel('年發電量誤差（%）', color=INK, fontsize=11); ax.legend(frameon=False, fontsize=9.5, loc='upper right', markerscale=1.6)
ax.set_title('(a) 511 組：落差變大→低估，落差變小→高估', loc='left', fontsize=12, color=INK, fontweight='bold')
ax = f.add_axes([.56, .13, .41, .7]); style(ax, 'both')
for gn in ['兩站都在', '只留霧鹿', '只留向陽']:
    ax.scatter(C1.集水區平均海拔_m, C1[f'|發電量誤差|中位數_{gn}'], s=22, color=GC[gn], lw=0, alpha=.85, label=GL[gn])
ax.set_yscale('symlog', linthresh=1); ax.set_ylim(0, 300); ax.set_yticks([0, 1, 10, 100], ['0', '1', '10', '100'])
ax.set_xlabel('場址集水區平均海拔（m）', color=INK, fontsize=11); ax.set_ylabel('場址年發電量 |誤差| 中位數（%，對數）', color=INK, fontsize=11)
ax.legend(frameon=False, fontsize=9.5, loc='upper left', markerscale=1.4)
ax.set_title(f'(b) {len(np.load(f"{EXT}/hydro_{tag}.npz")["base_idx"])} 個候選場址：缺高山站時，越高的場址誤差越大', loc='left', fontsize=12, color=INK, fontweight='bold')
save(f, '圖13_海拔落差與誤差')

# ---------- 圖14 Shapley＋ANOVA ----------
Dt = pd.read_csv(f'{D}/D_Shapley.csv')
f = fig(13, 6.2); title(f, '量化「配置 vs 站數」：誤差幾乎全由高山站決定', None)
ax = f.add_axes([.07, .13, .5, .7]); style(ax, 'x')
d = Dt[Dt.指標 == '年發電量'].sort_values('Shapley_誤差縮小_百分點')
ax.barh(d.站, d.Shapley_誤差縮小_百分點, color=[SC[ZH2[s]] for s in d.站], height=.62)
for i, v in enumerate(d.Shapley_誤差縮小_百分點): ax.text(v + (0.4 if v >= 0 else -0.4), i, f'{v:+.1f}', va='center', ha='left' if v >= 0 else 'right', fontsize=10.5, color=INK)
ax.axvline(0, color=INK, lw=.8); ax.set_xlim(min(-7, d.Shapley_誤差縮小_百分點.min() - 3), max(20, d.Shapley_誤差縮小_百分點.max() + 3))
ax.set_xlabel('Shapley 值：加入該站，平均讓 |年發電量誤差| 縮小幾個百分點', color=INK, fontsize=10.5)
ax.set_title('(a) 各站的貢獻', loc='left', fontsize=12, color=INK, fontweight='bold')
ax = f.add_axes([.66, .13, .3, .7]); style(ax, 'y')
v = [P['D_單因子R²_C(k)'] * 100, P['D_單因子R²_C(grp)'] * 100]
ax.bar([0, 1], v, .55, color=['#9AA0A6', '#2a78d6'])
for i, vv in enumerate(v): ax.text(i, vv + 2, f'{vv:.0f}%', ha='center', fontsize=14, fontweight='bold', color=INK)
ax.set_xticks([0, 1], ['只看站數\n（1–8 站）', '只看高山站\n（4 組）'], fontsize=11, color=INK); ax.set_ylim(0, 100)
ax.set_ylabel('能解釋的 |年發電量誤差| 變異（R²，%）', color=INK, fontsize=10.5)
ax.set_title('(b) 單因子變異數分析', loc='left', fontsize=12, color=INK, fontweight='bold')
save(f, '圖14_Shapley與ANOVA')

# ---------- 圖15 發電參數敏感度 ----------
E = pd.read_csv(f'{D}/E_發電參數敏感度.csv')
CL = {'base': '基準：引水路 1 km、Q30、保留 Q95', 'L05': '引水路 0.5 km', 'L2': '引水路 2 km', 'Qd50': '設計流量改 Q50', 'Qres90': '保留流量改 Q90', 'nomin': '不設最低運轉流量'}
f = fig(13, 6.2); title(f, '發電參數改來改去，「高山站最關鍵」的結論都不變', '各設定都用自己的 9 站基準重新篩選場址；點＝各組 511 組中位數')
for pi, (col, lab, xr) in enumerate([('總發電量偏差中位數_pct', '年發電量誤差中位數（%）', (-45, 50)), ('前10名重疊率中位數_pct', '前 10 名場址與基準相同的比例中位數（%）', (40, 105))]):
    ax = f.add_axes([.27 + pi * .37, .13, .32, .7]); style(ax, 'x')
    for yi, c in enumerate(CL):
        for gn in GORDER:
            vv = E[(E.設定 == c) & (E.組別 == gn)][col].item()
            ax.scatter(vv, -yi + (GORDER.index(gn) - 1.5) * 0.12, s=70, color=GC[gn], edgecolor='white', lw=1.2, zorder=3, label=GL[gn] if yi == 0 else None)
    ax.set_yticks(-np.arange(len(CL)), list(CL.values()) if pi == 0 else [''] * len(CL), fontsize=10.5, color=INK)
    ax.set_xlim(*xr); ax.set_xlabel(lab, color=INK, fontsize=10.5)
    if pi == 0: ax.axvline(0, color=INK, lw=.8); ax.legend(frameon=False, fontsize=9.5, loc='lower left', bbox_to_anchor=(-.02, 1.0), ncol=4)
save(f, '圖15_發電參數敏感度')
