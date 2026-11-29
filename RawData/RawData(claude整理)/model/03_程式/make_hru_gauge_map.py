"""圖：每個 HRU 的雨量來自哪一站（9 站全開基準，SWAT+ Editor 實際分配）"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import *
import csv, numpy as np, pandas as pd, geopandas as gpd, rasterio
from rasterio.enums import Resampling
from rasterio.features import geometry_mask
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager, patheffects as pe
from matplotlib.patches import Rectangle, FancyBboxPatch
from shapely.ops import unary_union

for f in font_manager.findSystemFonts():
    if 'NotoSansCJK' in f or 'NotoSerifCJK' in f:
        font_manager.fontManager.addfont(f)
plt.rcParams['font.family'] = 'Noto Sans CJK TC'
plt.rcParams['axes.unicode_minus'] = False

B = pstr(GIS_WS) + os.sep
UP = pstr(ROOT)
M = pstr(MODEL_V2)
OUT = os.path.join(pstr(PRODUCTS), '圖6_HRU雨量來源分配圖.png')

# ---------------- data ----------------
L = gpd.read_file(B + 'Shapes/lsus2.shp')
R = gpd.read_file(B + 'Shapes/rivs1.shp')
H = []
for l in open(f'{M}/hru.con').readlines()[2:]:
    p = l.split(); H.append(dict(hru=p[1], area=float(p[3]), lat=float(p[4]), lon=float(p[5]), wst=p[8]))
W = {l.split()[0]: l.split()[2].replace('.pcp', '') for l in open(f'{M}/weather-sta.cli').readlines()[2:]}
G = {g['file'].replace('.pcp', ''): (float(g['lat']), float(g['lon'])) for g in csv.DictReader(open(f'{UP}/gauges.csv', encoding='utf-8-sig'))}
S = {s['name']: (float(s['lat']), float(s['lon'])) for s in csv.DictReader(open(f'{UP}/stations.csv', encoding='utf-8-sig'))}
d2 = lambda a, b: (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2
for h in H:
    c = L[(L.Area - h['area']).abs() < 0.01]
    h['li'] = ((c.Lat - h['lat']) ** 2 + (c.Lon - h['lon']) ** 2).idxmin()
    h['gauge'] = W[h['wst']]
    h['direct'] = min(G, key=lambda g: d2(G[g], (h['lat'], h['lon'])))
hd = pd.DataFrame(H).set_index('li')
L = L.join(hd[['hru', 'gauge', 'direct', 'area']])
assert L.gauge.notna().all()

ZH = dict(xiangyang='向陽', wulu='霧鹿', xinwu='新武', wuling='武陵', shangli='上里', dianguang='電光', luming='鹿鳴', liji='利吉', taitung='台東')
ELEV = dict(xiangyang=2362, wulu=925, xinwu=465, wuling=288, shangli=274, dianguang=220, luming=195, liji=130, taitung=31)
# 依海拔排序；色彩：高山冷色 → 低地暖色，彩度壓低
COL = dict(xiangyang='#2F4B7C', wulu='#4F7CAC', xinwu='#7FA9A3', wuling='#A7C4A0',
           shangli='#D8C99B', dianguang='#E3A87C', luming='#C9786B', liji='#9E5A6B', taitung='#8A8A8A')
order = sorted(ELEV, key=lambda g: -ELEV[g])

gxy = gpd.GeoSeries(gpd.points_from_xy([G[g][1] for g in order], [G[g][0] for g in order]), crs=4326).to_crs(3826)
GP = {g: (pt.x, pt.y) for g, pt in zip(order, gxy)}
grid = gpd.GeoSeries(gpd.points_from_xy([v[1] for v in S.values()], [v[0] for v in S.values()]), crs=4326).to_crs(3826)
ws = unary_union(L.geometry)
terr = L.dissolve('gauge')

# hillshade
with rasterio.open(B + 'Rasters/DEM/DEM.tif') as src:
    f = 4
    dem = src.read(1, out_shape=(src.height // f, src.width // f), resampling=Resampling.average).astype(float)
    tr = src.transform * src.transform.scale(src.width / dem.shape[1], src.height / dem.shape[0])
    nod = src.nodata
dem[dem == nod] = np.nan
res = tr.a
gy, gx = np.gradient(np.nan_to_num(dem, nan=np.nanmean(dem)), res)
slope = np.pi / 2 - np.arctan(np.hypot(gx, gy))
aspect = np.arctan2(-gx, gy)
az, alt = np.radians(315), np.radians(40)
hs = np.sin(alt) * np.sin(slope) + np.cos(alt) * np.cos(slope) * np.cos(az - aspect)
mask = geometry_mask([ws], out_shape=dem.shape, transform=tr, invert=True)
shade = np.ma.masked_where(~mask, 1 - hs)  # 陰影越暗值越大
ext = (tr.c, tr.c + tr.a * dem.shape[1], tr.f + tr.e * dem.shape[0], tr.f)

# ---------------- figure ----------------
BG, INK, QUIET, LINE = '#F7F5F0', '#1F2328', '#6B6F76', '#D9D5CC'
fig = plt.figure(figsize=(13, 11), dpi=300, facecolor=BG)
ax = fig.add_axes([0.02, 0.035, 0.62, 0.855]); ax.set_facecolor(BG)

for g, poly in terr.geometry.items():
    gpd.GeoSeries([poly]).plot(ax=ax, color=COL[g], linewidth=0, zorder=1)
ax.imshow(shade, extent=ext, cmap='Greys', alpha=0.42, vmin=0, vmax=1.2, zorder=2, interpolation='bilinear')
L.boundary.plot(ax=ax, color='white', linewidth=0.25, alpha=0.55, zorder=3)
terr.boundary.plot(ax=ax, color=INK, linewidth=0.9, alpha=0.75, zorder=4)
gpd.GeoSeries([ws]).boundary.plot(ax=ax, color=INK, linewidth=1.6, zorder=6)

# rivers: white, width by stream order
for o, gdf in R.groupby('strmOrder'):
    gdf.plot(ax=ax, color='white', linewidth=0.25 + 0.42 * (o - 1) ** 1.25, alpha=0.95, zorder=5, capstyle='round')

# HRUs whose gauge would differ if assigned directly
diff = L[L.gauge != L.direct]
diff.plot(ax=ax, facecolor='none', edgecolor=INK, hatch='//////', linewidth=0.0, zorder=4.5, alpha=0.9)
diff.boundary.plot(ax=ax, color=INK, linewidth=0.7, linestyle=(0, (2, 1.2)), zorder=4.6)

# TReAD grid points (faint)
grid.plot(ax=ax, markersize=1.2, color=INK, alpha=0.22, zorder=4.8)

# gauges
halo = [pe.withStroke(linewidth=3.2, foreground=BG)]
LBL = dict(xiangyang=(10, 8, 'left'), wulu=(10, 7, 'left'), xinwu=(10, 6, 'left'), wuling=(-10, 6, 'right'),
           shangli=(-10, -14, 'right'), dianguang=(10, 6, 'left'), luming=(10, 6, 'left'), liji=(10, 4, 'left'), taitung=(10, -2, 'left'))
for g in order:
    x, y = GP[g]
    ax.scatter(x, y, s=120, color=COL[g], edgecolor='white', linewidth=1.8, zorder=8)
    ax.scatter(x, y, s=190, facecolor='none', edgecolor=INK, linewidth=0.9, zorder=8)
    dx, dy, ha = LBL[g]
    sx_ = 13 if ha == 'left' else -13
    ax.annotate(ZH[g], (x, y), xytext=(sx_, 0), textcoords='offset points', ha=ha, va='bottom',
                fontsize=11.5, fontweight='bold', color=INK, path_effects=halo, zorder=9)
    ax.annotate(f'{ELEV[g]} m', (x, y), xytext=(sx_, -1), textcoords='offset points', ha=ha, va='top',
                fontsize=8.5, color=QUIET, path_effects=halo, zorder=9)

# outlet: Taitung Bridge
ob = gpd.GeoSeries(gpd.points_from_xy([121.1457], [22.7892]), crs=4326).to_crs(3826).iloc[0]
ax.scatter(ob.x, ob.y, marker='D', s=46, color=INK, edgecolor='white', linewidth=1.2, zorder=8)
ax.annotate('台東大橋', (ob.x, ob.y), xytext=(-10, -3), textcoords='offset points', ha='right', va='center',
            fontsize=9.5, color=INK, path_effects=halo, zorder=9)

minx, miny, maxx, maxy = ws.bounds
ax.set_xlim(minx - 3000, maxx + 6000); ax.set_ylim(GP['taitung'][1] - 3500, maxy + 2500)
ax.set_aspect('equal'); ax.axis('off')

# scale bar + north
sx, sy = minx + 1000, GP['taitung'][1] - 1500
for i in range(2):
    ax.add_patch(Rectangle((sx + i * 5000, sy), 5000, 500, facecolor=INK if i == 0 else BG, edgecolor=INK, linewidth=0.8, zorder=9))
for v in (0, 5, 10):
    ax.text(sx + v * 1000, sy + 900, f'{v}', ha='center', fontsize=8, color=QUIET)
ax.text(sx + 10600, sy + 900, 'km', ha='left', fontsize=8, color=QUIET)
nx, ny = maxx + 2500, maxy - 1000
ax.annotate('', (nx, ny), xytext=(nx, ny - 5000), arrowprops=dict(arrowstyle='-|>,head_width=0.35,head_length=0.7', color=INK, lw=1.2))
ax.text(nx, ny + 600, 'N', ha='center', fontsize=11, fontweight='bold', color=INK)

# ---------------- title ----------------
fig.text(0.04, 0.945, '每個 HRU 的雨量，來自哪一個雨量站', fontsize=22, fontweight='bold', color=INK)
fig.text(0.04, 0.912, '卑南溪流域（台東大橋以上 1574 km²）· 9 站全開基準 · 295 個 HRU · 依 SWAT+ Editor 實際分配',
         fontsize=11, color=QUIET)

# ---------------- right panel ----------------
px = 0.665
fig.text(px, 0.80, '各站負責的面積', fontsize=13, fontweight='bold', color=INK)
fig.text(px, 0.778, '依海拔由高到低排列', fontsize=9, color=QUIET)
tot = L['area'].sum()
L['wel'] = L['area'] * L['Elev']
stat = L.groupby('gauge').agg(n=('hru', 'count'), a=('area', 'sum'), we=('wel', 'sum'))
stat['me'] = stat.we / stat.a
y0, dy, bw = 0.745, 0.048, 0.15
amax = stat.a.max() / tot
for i, g in enumerate(order):
    y = y0 - i * dy
    fig.patches.append(FancyBboxPatch((px, y - 0.012), 0.016, 0.022, boxstyle='round,pad=0,rounding_size=0.003',
                                      transform=fig.transFigure, facecolor=COL[g], edgecolor='none'))
    fig.text(px + 0.026, y + 0.003, ZH[g], fontsize=12, fontweight='bold', color=INK, va='center')
    fig.text(px + 0.068, y + 0.002, f'{ELEV[g]} m', fontsize=9, color=QUIET, va='center')
    if g in stat.index:
        share = stat.a[g] / tot
        fig.patches.append(Rectangle((px + 0.125, y - 0.006), bw * share / amax, 0.011, transform=fig.transFigure,
                                     facecolor=COL[g], edgecolor='none'))
        fig.text(px + 0.125 + bw * share / amax + 0.006, y, f'{share * 100:.1f}%', fontsize=10, color=INK, va='center')
        fig.text(px + 0.125, y - 0.018, f'{stat.n[g]} 個 HRU · 範圍平均海拔 {stat.me[g]:,.0f} m', fontsize=8, color=QUIET, va='center')
    else:
        fig.text(px + 0.125, y, '0%　位在流域外，未分到 HRU', fontsize=9, color=QUIET, va='center')

# key note
sh = stat.loc['shangli']
hi = (L[(L.gauge == 'shangli') & (L.Elev > 1000)]['area'].sum() / sh.a) * 100
fig.patches.append(Rectangle((px, 0.262), 0.0025, 0.046, transform=fig.transFigure, facecolor=COL['shangli'], edgecolor='none'))
fig.text(px + 0.012, 0.296, f'上里站在 274 m，負責的範圍平均海拔卻有 {sh.me:,.0f} m', fontsize=10, fontweight='bold', color=INK, va='center')
fig.text(px + 0.012, 0.274, f'其中 {hi:.0f}% 在 1000 m 以上：西南側高山用的是山腳下的雨量', fontsize=9, color=QUIET, va='center')

# legend for symbols
ly = 0.215
fig.add_artist(plt.Line2D([px, px + 0.31], [ly + 0.028, ly + 0.028], transform=fig.transFigure, color=LINE, lw=0.8))
def leg(y, draw, text, sub=None):
    draw(y)
    fig.text(px + 0.04, y, text, fontsize=10, color=INK, va='center')
    if sub: fig.text(px + 0.04, y - 0.018, sub, fontsize=8.3, color=QUIET, va='center')
lax = fig.add_axes([px, 0.03, 0.03, 0.23]); lax.set_xlim(0, 1); lax.set_ylim(0.03, 0.26); lax.axis('off')
lax.scatter([0.4], [ly], s=80, color='#B9B4AA', edgecolor='white', linewidth=1.4); lax.scatter([0.4], [ly], s=130, facecolor='none', edgecolor=INK, lw=0.8)
leg(ly, lambda y: None, '雨量站')
lax.plot([0.05, 0.75], [ly - 0.04] * 2, color=INK, lw=0.9)
leg(ly - 0.04, lambda y: None, '雨量站分界（負責範圍的邊界）')
lax.add_patch(Rectangle((0.1, ly - 0.09), 0.6, 0.02, facecolor='#E9E5DC', edgecolor=INK, hatch='//////', lw=0.6, linestyle=(0, (2, 1.2))))
leg(ly - 0.08, lambda y: None, f'經格點後換站的 HRU（{len(diff)} 個，{diff['area'].sum() / tot * 100:.1f}% 面積）',
    '若 HRU 直接找最近雨量站，會分到另一站')
lax.scatter([0.4], [ly - 0.135], s=3, color=INK, alpha=0.4)
leg(ly - 0.135, lambda y: None, 'TReAD 氣象格點（442 個）', 'HRU → 最近格點 → 格點最近的雨量站')
lax.plot([0.05, 0.75], [ly - 0.175] * 2, color='#9AA0A6', lw=4.0, solid_capstyle='round'); lax.plot([0.05, 0.75], [ly - 0.175] * 2, color='white', lw=2.4, solid_capstyle='round')
leg(ly - 0.175, lambda y: None, '模型河道（線寬依河川級序）')

fig.text(0.04, 0.018, '資料：QSWAT+ 專案 bbanana3（lsus2、rivs1、DEM）；weather-sta.cli、hru.con（SWAT+ Editor v3.2.3，2026-10-27 寫出）；水利署雨量站。座標 TWD97 / TM2。',
         fontsize=7.5, color=QUIET)
fig.savefig(OUT, dpi=300, facecolor=BG)
print('saved', OUT, len(diff), round(diff['area'].sum() / tot * 100, 2))
