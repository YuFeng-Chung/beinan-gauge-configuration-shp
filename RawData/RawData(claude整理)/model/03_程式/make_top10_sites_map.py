"""圖10：9 站全開基準下的前 10 名候選場址"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import *
import csv, sys, numpy as np, pandas as pd, geopandas as gpd, rasterio
from rasterio.enums import Resampling
from rasterio.features import geometry_mask
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager, patheffects as pe
from matplotlib.patches import Rectangle, Circle
from shapely.ops import unary_union

for f in font_manager.findSystemFonts():
    if 'NotoSansCJK' in f:
        font_manager.fontManager.addfont(f)
plt.rcParams['font.family'] = 'Noto Sans CJK TC'
plt.rcParams['axes.unicode_minus'] = False

B = pstr(GIS_WS) + os.sep
UP = pstr(ROOT)
M = pstr(MODEL_V2)
SITES = os.path.join(pstr(ANALYSIS_FULL), '候選場址_設計流量Q30.csv')
OUT = os.path.join(pstr(PRODUCTS), '圖10_前10名候選場址_9站基準.png')

ZH = dict(xiangyang='向陽', wulu='霧鹿', xinwu='新武', wuling='武陵', shangli='上里', dianguang='電光', luming='鹿鳴', liji='利吉', taitung='台東')
ELEV = dict(xiangyang=2362, wulu=925, xinwu=465, wuling=288, shangli=274, dianguang=220, luming=195, liji=130, taitung=31)
COL = dict(xiangyang='#2F4B7C', wulu='#4F7CAC', xinwu='#7FA9A3', wuling='#A7C4A0',
           shangli='#D8C99B', dianguang='#E3A87C', luming='#C9786B', liji='#9E5A6B', taitung='#8A8A8A')
ORDER = sorted(ELEV, key=lambda g: -ELEV[g])
BG, INK, QUIET, LINE = '#F7F5F0', '#1F2328', '#6B6F76', '#D9D5CC'
RIVER = '#8DB3CF'
TURB = {'Cross-flow': '#C2573A', 'Kaplan': '#2F4B7C', 'Pelton': '#7A8F3A'}
TURB_ZH = {'Cross-flow': 'Cross-flow（橫流式）', 'Kaplan': 'Kaplan（軸流式）', 'Pelton': 'Pelton（衝擊式）'}

# ---------- data ----------
L = gpd.read_file(B + 'Shapes/lsus2.shp'); R = gpd.read_file(B + 'Shapes/rivs1.shp')
down = dict(zip(R.Channel, R.ChannelR))
H = []
for l in open(f'{M}/hru.con').readlines()[2:]:
    p = l.split(); H.append(dict(area=float(p[3]), lat=float(p[4]), lon=float(p[5]), wst=p[8]))
W = {l.split()[0]: l.split()[2].replace('.pcp', '') for l in open(f'{M}/weather-sta.cli').readlines()[2:]}
for h in H:
    c = L[(L.Area - h['area']).abs() < 0.01]; h['li'] = ((c.Lat - h['lat']) ** 2 + (c.Lon - h['lon']) ** 2).idxmin()
L = L.join(pd.DataFrame(H).set_index('li')[['wst', 'area']]); L['gauge'] = L.wst.map(W)
G = {g['file'].replace('.pcp', ''): (float(g['lat']), float(g['lon'])) for g in csv.DictReader(open(f'{UP}/gauges.csv', encoding='utf-8-sig'))}
gxy = gpd.GeoSeries(gpd.points_from_xy([G[g][1] for g in ORDER], [G[g][0] for g in ORDER]), crs=4326).to_crs(3826)
GP = {g: (pt.x, pt.y) for g, pt in zip(ORDER, gxy)}
WS = unary_union(L.geometry)
MT = unary_union(L[L.gauge.isin(['wulu', 'xiangyang'])].geometry)

def ups(ch):
    out, todo = {ch}, [ch]
    while todo:
        c = todo.pop()
        for k, v in down.items():
            if v == c and k not in out: out.add(k); todo.append(k)
    return out

S = pd.read_csv(SITES).sort_values('基準排名')
S['ch'] = S.channel.str[3:].astype(int)
top = S.head(10).copy()
mix = []
for _, s in top.iterrows():
    sub = L[L.Channel.isin(ups(s.ch))]
    mix.append((sub.groupby('gauge')['area'].sum() / sub['area'].sum()).reindex(ORDER).fillna(0))
top['mix'] = mix
top['mt'] = [m['wulu'] + m['xiangyang'] for m in mix]
Rg = R.set_index('Channel')
top['pt'] = [Rg.geometry[c].interpolate(0.5, normalized=True) for c in top.ch]

with rasterio.open(B + 'Rasters/DEM/DEM.tif') as src:
    f = 4
    dem = src.read(1, out_shape=(src.height // f, src.width // f), resampling=Resampling.average).astype(float)
    tr = src.transform * src.transform.scale(src.width / dem.shape[1], src.height / dem.shape[0])
    dem[dem == src.nodata] = np.nan
gy_, gx_ = np.gradient(np.nan_to_num(dem, nan=np.nanmean(dem)), tr.a)
slope = np.pi / 2 - np.arctan(np.hypot(gx_, gy_)); aspect = np.arctan2(-gx_, gy_)
hs = np.sin(np.radians(40)) * np.sin(slope) + np.cos(np.radians(40)) * np.cos(slope) * np.cos(np.radians(315) - aspect)
inside = geometry_mask([WS], out_shape=dem.shape, transform=tr, invert=True)
EXT = (tr.c, tr.c + tr.a * dem.shape[1], tr.f + tr.e * dem.shape[0], tr.f)

# ---------- figure ----------
fig = plt.figure(figsize=(15, 11), dpi=300, facecolor=BG)
ax = fig.add_axes([0.01, 0.035, 0.52, 0.855]); ax.set_facecolor(BG)
# elevation tint (very light) + hillshade
from matplotlib.colors import LinearSegmentedColormap
tint = LinearSegmentedColormap.from_list('t', ['#F1EEE6', '#E4DFD3', '#D3CCBC', '#C2BAA8'])
ax.imshow(np.ma.masked_where(~inside, dem), extent=EXT, cmap=tint, vmin=0, vmax=3500, zorder=1, interpolation='bilinear')
ax.imshow(np.ma.masked_where(~inside, 1 - hs), extent=EXT, cmap='Greys', alpha=0.30, vmin=0, vmax=1.2, zorder=2, interpolation='bilinear')
# mountain-gauge territory
gpd.GeoSeries([MT]).plot(ax=ax, color='#4F7CAC', alpha=0.13, linewidth=0, zorder=2.5)
gpd.GeoSeries([MT]).boundary.plot(ax=ax, color='#2F4B7C', linewidth=1.1, linestyle=(0, (4, 2)), alpha=0.8, zorder=2.6)
gpd.GeoSeries([WS]).boundary.plot(ax=ax, color=INK, linewidth=1.5, zorder=6)
for o, gdf in R.groupby('strmOrder'):
    gdf.plot(ax=ax, color=RIVER, linewidth=0.3 + 0.5 * (o - 1) ** 1.25, zorder=3, capstyle='round')
# all 79 candidates (thin), top 10 (bold)
cand = R[R.Channel.isin(S.ch)]
cand.plot(ax=ax, color='#3E6A8A', linewidth=1.6, zorder=3.5, alpha=0.75)
for _, s in top.iterrows():
    gpd.GeoSeries([Rg.geometry[s.ch]]).plot(ax=ax, color=TURB[s.水輪機], linewidth=4.2, zorder=4, capstyle='round')

halo = [pe.withStroke(linewidth=3, foreground=BG)]
for g in ORDER:
    x, y = GP[g]
    ax.scatter(x, y, s=46, color='white', edgecolor=INK, linewidth=1.0, zorder=7)
    left = g in ('wuling', 'shangli', 'wulu')
    ax.annotate(f'{ZH[g]} {ELEV[g]} m', (x, y), xytext=(-8 if left else 8, 0), textcoords='offset points',
                ha='right' if left else 'left', va='center', fontsize=8.8, color=QUIET, path_effects=halo, zorder=7)

# numbered badges with optional offsets (points)
OFF = {int(k): v for k, v in (a.split(':') for a in sys.argv[1:])} if len(sys.argv) > 1 else {}
DEF = {1: (-30, 28), 2: (30, 24), 3: (36, -8), 4: (-30, -30), 5: (-42, 0), 6: (-22, 14), 7: (32, 24), 8: (-26, 10), 9: (24, -8), 10: (24, -12)}
for _, s in top.iterrows():
    r = int(s.基準排名); x, y = s.pt.x, s.pt.y
    dx, dy = DEF.get(r, (20, 10))
    ax.annotate(f'{r}', (x, y), xytext=(dx, dy), textcoords='offset points', ha='center', va='center',
                fontsize=10.5, fontweight='bold', color='white', zorder=10,
                bbox=dict(boxstyle='circle,pad=0.32', fc=TURB[s.水輪機], ec='white', lw=1.4),
                arrowprops=dict(arrowstyle='-', color=TURB[s.水輪機], lw=1.0, shrinkA=0, shrinkB=2))

ob = gpd.GeoSeries(gpd.points_from_xy([121.1457], [22.7892]), crs=4326).to_crs(3826).iloc[0]
ax.scatter(ob.x, ob.y, marker='D', s=40, color=INK, edgecolor='white', linewidth=1.1, zorder=8)
ax.annotate('台東大橋', (ob.x, ob.y), xytext=(-9, -3), textcoords='offset points', ha='right', va='center', fontsize=9, color=INK, path_effects=halo)
mx = MT.centroid
ax.text(mx.x - 3500, mx.y + 7000, '霧鹿＋向陽\n負責的範圍', fontsize=10, color='#2F4B7C', ha='center', fontweight='bold', path_effects=halo, zorder=9)

minx, miny, maxx, maxy = WS.bounds
ax.set_xlim(minx - 3000, maxx + 6000); ax.set_ylim(GP['taitung'][1] - 3500, maxy + 2500)
ax.set_aspect('equal'); ax.axis('off')
sx, sy = minx + 1000, GP['taitung'][1] - 1500
for i in range(2):
    ax.add_patch(Rectangle((sx + i * 5000, sy), 5000, 500, facecolor=INK if i == 0 else BG, edgecolor=INK, linewidth=0.8, zorder=9))
for v in (0, 5, 10):
    ax.text(sx + v * 1000, sy + 900, f'{v}', ha='center', fontsize=8, color=QUIET)
ax.text(sx + 10600, sy + 900, 'km', fontsize=8, color=QUIET)
nx, ny = maxx + 2500, maxy - 1000
ax.annotate('', (nx, ny), xytext=(nx, ny - 5000), arrowprops=dict(arrowstyle='-|>,head_width=0.35,head_length=0.7', color=INK, lw=1.2))
ax.text(nx, ny + 600, 'N', ha='center', fontsize=11, fontweight='bold', color=INK)

# ---------- title ----------
n_mt = int((top.mt >= 0.9).sum())
fig.text(0.035, 0.945, f'前 10 名候選場址，有 {n_mt} 個的上游雨量幾乎全部來自霧鹿和向陽', fontsize=21, fontweight='bold', color=INK)
fig.text(0.035, 0.912, f'9 站全開基準 · 依年發電量排名 · 79 個候選河段中的前 10 名 · 設計流量 Q30、保留流量 Q95、效率 0.7、引水路 1 km',
         fontsize=10.5, color=QUIET)

# ---------- right panel: ranked list ----------
px = 0.555
cols = dict(rank=px, ch=px + 0.028, turb=px + 0.078, head=px + 0.148, q=px + 0.183, e=px + 0.228, mix=px + 0.318)
hy = 0.835
for k, t in [('ch', '河段'), ('turb', '水輪機'), ('head', '水頭'), ('q', '設計流量'), ('e', '年發電量 (MWh)'), ('mix', '上游雨量來自')]:
    fig.text(cols[k], hy, t, fontsize=9, color=QUIET, va='center')
fig.text(cols['head'], hy - 0.017, 'm', fontsize=8, color=QUIET, va='center')
fig.text(cols['q'], hy - 0.017, 'm³/s', fontsize=8, color=QUIET, va='center')
fig.add_artist(plt.Line2D([px, 0.97], [hy - 0.03, hy - 0.03], transform=fig.transFigure, color=LINE, lw=0.8))
emax = top.基準年發電量_MWh.max()
y0, dy = hy - 0.06, 0.052
for i, (_, s) in enumerate(top.iterrows()):
    y = y0 - i * dy; c = TURB[s.水輪機]
    fig.text(cols['rank'] + 0.009, y, f'{int(s.基準排名)}', fontsize=10, fontweight='bold', color='white', ha='center', va='center',
             bbox=dict(boxstyle='circle,pad=0.3', fc=c, ec='none'))
    fig.text(cols['ch'], y, s.channel, fontsize=10.5, color=INK, va='center', fontweight='bold')
    fig.text(cols['turb'], y, s.水輪機, fontsize=9.5, color=c, va='center')
    fig.text(cols['head'], y, f'{s.水頭_m:.0f}', fontsize=10, color=INK, va='center')
    fig.text(cols['q'], y, f'{s.Q30:.1f}', fontsize=10, color=INK, va='center')
    w = 0.045 * s.基準年發電量_MWh / emax
    fig.patches.append(Rectangle((cols['e'], y - 0.006), w, 0.012, transform=fig.transFigure, facecolor=c, alpha=0.85, edgecolor='none'))
    fig.text(cols['e'] + w + 0.004, y, f'{s.基準年發電量_MWh:,.0f}', fontsize=9, color=INK, va='center')
    # stacked bar of upstream rain source
    xx, bw = cols['mix'], 0.06
    for g in ORDER:
        v = s.mix[g]
        if v <= 0: continue
        fig.patches.append(Rectangle((xx, y - 0.007), bw * v, 0.014, transform=fig.transFigure, facecolor=COL[g], edgecolor=BG, lw=0.3))
        xx += bw * v
    fig.text(cols['mix'] + bw + 0.006, y, f'{s.mt * 100:.0f}%', fontsize=9, color=INK if s.mt >= 0.9 else QUIET,
             fontweight='bold' if s.mt >= 0.9 else 'normal', va='center')
fig.text(cols['mix'], hy - 0.017, '色條＝各站占比；% ＝霧鹿＋向陽', fontsize=7.5, color=QUIET, va='center')

# legend
ly = 0.215
fig.add_artist(plt.Line2D([px, 0.97], [ly + 0.03, ly + 0.03], transform=fig.transFigure, color=LINE, lw=0.8))
lax = fig.add_axes([px, 0.03, 0.04, 0.2]); lax.set_xlim(0, 1); lax.set_ylim(0.03, 0.23); lax.axis('off')
def txt(x, y, t, **k): fig.text(x, y, t, fontsize=9.5, color=INK, va='center', **k)
for j, (t, c) in enumerate([('Cross-flow', TURB['Cross-flow']), ('Kaplan', TURB['Kaplan'])]):
    lax.plot([0.05, 0.75], [ly - j * 0.03] * 2, color=c, lw=4.2, solid_capstyle='round')
    txt(px + 0.05, ly - j * 0.03, f'前 10 名場址：{TURB_ZH[t]}')
lax.plot([0.05, 0.75], [ly - 0.06] * 2, color='#3E6A8A', lw=1.6, alpha=0.75); txt(px + 0.05, ly - 0.06, '其他候選河段（共 79 個）')
lax.plot([0.05, 0.75], [ly - 0.09] * 2, color=RIVER, lw=2.0); txt(px + 0.05, ly - 0.09, '模型河道（線寬依河川級序）')
lax.add_patch(Rectangle((0.08, ly - 0.128), 0.64, 0.018, facecolor='#4F7CAC', alpha=0.13, edgecolor='#2F4B7C', lw=1.0, linestyle=(0, (4, 2))))
txt(px + 0.05, ly - 0.119, '霧鹿＋向陽負責的雨量範圍')
lax.scatter([0.4], [ly - 0.15], s=34, color='white', edgecolor=INK, lw=1.0); txt(px + 0.05, ly - 0.15, '雨量站')
# rain source color key
kx = px + 0.215
fig.text(kx, ly + 0.003, '上游雨量來自（色條）', fontsize=8.5, color=QUIET, va='center')
for j, g in enumerate(ORDER[:8]):
    yy = ly - 0.024 - (j % 4) * 0.022; xx = kx + (j // 4) * 0.075
    fig.patches.append(Rectangle((xx, yy - 0.006), 0.011, 0.012, transform=fig.transFigure, facecolor=COL[g], edgecolor='none'))
    fig.text(xx + 0.016, yy, ZH[g], fontsize=8.5, color=INK, va='center')

fig.text(0.035, 0.016, '資料：本研究 SWAT+ 9 站全開基準模擬（2017–2022）；候選場址與發電參數見表4；上游雨量來源依 weather-sta.cli 的 HRU 雨量分配計算。座標 TWD97 / TM2。',
         fontsize=7.5, color=QUIET)
fig.savefig(OUT, dpi=300, facecolor=BG)
print('saved', OUT)
print(top[['基準排名', 'channel', '水輪機', 'mt']].to_string())
