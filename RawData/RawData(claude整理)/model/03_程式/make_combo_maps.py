"""圖7-1～7-6：挑選的減站組合，每個 HRU 的雨量來源（與 9 站全開比較）"""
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
    if 'NotoSansCJK' in f:
        font_manager.fontManager.addfont(f)
plt.rcParams['font.family'] = 'Noto Sans CJK TC'
plt.rcParams['axes.unicode_minus'] = False
plt.rcParams['hatch.linewidth'] = 0.45

B = pstr(GIS_WS) + os.sep
UP = pstr(ROOT)
M = pstr(MODEL_V2)
RES = os.path.join(pstr(ANALYSIS_FULL), '全部組合_三層指標.csv')
OUTD = pstr(PRODUCTS) + os.sep

ZH = dict(xiangyang='向陽', wulu='霧鹿', xinwu='新武', wuling='武陵', shangli='上里', dianguang='電光', luming='鹿鳴', liji='利吉', taitung='台東')
ELEV = dict(xiangyang=2362, wulu=925, xinwu=465, wuling=288, shangli=274, dianguang=220, luming=195, liji=130, taitung=31)
COL = dict(xiangyang='#2F4B7C', wulu='#4F7CAC', xinwu='#7FA9A3', wuling='#A7C4A0',
           shangli='#D8C99B', dianguang='#E3A87C', luming='#C9786B', liji='#9E5A6B', taitung='#8A8A8A')
ORDER = sorted(ELEV, key=lambda g: -ELEV[g])
BG, INK, QUIET, LINE, OFF = '#F7F5F0', '#1F2328', '#6B6F76', '#D9D5CC', '#B4B0A8'

# ---------- shared data ----------
L = gpd.read_file(B + 'Shapes/lsus2.shp')
R = gpd.read_file(B + 'Shapes/rivs1.shp')
H = []
for l in open(f'{M}/hru.con').readlines()[2:]:
    p = l.split(); H.append(dict(hru=p[1], area=float(p[3]), lat=float(p[4]), lon=float(p[5]), wst=p[8]))
G = {g['file'].replace('.pcp', ''): (float(g['lat']), float(g['lon'])) for g in csv.DictReader(open(f'{UP}/gauges.csv', encoding='utf-8-sig'))}
S = {s['name']: (float(s['lat']), float(s['lon'])) for s in csv.DictReader(open(f'{UP}/stations.csv', encoding='utf-8-sig'))}
d2 = lambda a, b: (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2
for h in H:
    c = L[(L.Area - h['area']).abs() < 0.01]
    h['li'] = ((c.Lat - h['lat']) ** 2 + (c.Lon - h['lon']) ** 2).idxmin()
L = L.join(pd.DataFrame(H).set_index('li')[['hru', 'wst', 'area']])
TOT = L['area'].sum()

def assign(keep):  # 與 run_combos.py 相同：格點 → 保留站中最近的一站；HRU 用其 wst 格點
    st = {s: min(keep, key=lambda g: d2(G[g], S[s])) for s in S}
    return L.wst.map(st)
BASE = assign(list(G))

gxy = gpd.GeoSeries(gpd.points_from_xy([G[g][1] for g in ORDER], [G[g][0] for g in ORDER]), crs=4326).to_crs(3826)
GP = {g: (pt.x, pt.y) for g, pt in zip(ORDER, gxy)}
WS = unary_union(L.geometry)
OB = gpd.GeoSeries(gpd.points_from_xy([121.1457], [22.7892]), crs=4326).to_crs(3826).iloc[0]

with rasterio.open(B + 'Rasters/DEM/DEM.tif') as src:
    f = 4
    dem = src.read(1, out_shape=(src.height // f, src.width // f), resampling=Resampling.average).astype(float)
    tr = src.transform * src.transform.scale(src.width / dem.shape[1], src.height / dem.shape[0])
    dem[dem == src.nodata] = np.nan
gy_, gx_ = np.gradient(np.nan_to_num(dem, nan=np.nanmean(dem)), tr.a)
slope = np.pi / 2 - np.arctan(np.hypot(gx_, gy_)); aspect = np.arctan2(-gx_, gy_)
hs = np.sin(np.radians(40)) * np.sin(slope) + np.cos(np.radians(40)) * np.cos(slope) * np.cos(np.radians(315) - aspect)
SHADE = np.ma.masked_where(~geometry_mask([WS], out_shape=dem.shape, transform=tr, invert=True), 1 - hs)
EXT = (tr.c, tr.c + tr.a * dem.shape[1], tr.f + tr.e * dem.shape[0], tr.f)

RD = pd.read_csv(RES)
def metrics(keep):
    key = set(keep)
    r = RD[RD.stations.map(lambda s: set(s.split('+')) == {k + '.pcp' if not k.endswith('.pcp') else k for k in key} or set(s.split('+')) == key)]
    assert len(r) == 1, keep
    return r.iloc[0]

def sgn(v, d=1):
    v = round(v, d)
    return f'+{v:.{d}f}%' if v > 0 else (f'−{-v:.{d}f}%' if v < 0 else f'{0:.{d}f}%')

SHARE_MAX = 0.62  # 所有圖共用的長條比例尺

def draw(keep, title, fname):
    gauge = assign(keep)
    Lc = L.assign(gauge=gauge, base=BASE)
    chg = Lc[Lc.gauge != Lc.base]
    m = metrics(keep)
    terr = Lc.dissolve('gauge')
    removed = [g for g in ORDER if g not in keep]

    fig = plt.figure(figsize=(13, 11), dpi=300, facecolor=BG)
    ax = fig.add_axes([0.02, 0.035, 0.62, 0.855]); ax.set_facecolor(BG)
    for g, poly in terr.geometry.items():
        gpd.GeoSeries([poly]).plot(ax=ax, color=COL[g], linewidth=0, zorder=1)
    ax.imshow(SHADE, extent=EXT, cmap='Greys', alpha=0.42, vmin=0, vmax=1.2, zorder=2, interpolation='bilinear')
    Lc.boundary.plot(ax=ax, color='white', linewidth=0.25, alpha=0.55, zorder=3)
    if len(chg):
        chg.plot(ax=ax, facecolor='none', edgecolor=(0.12, 0.14, 0.16, 0.55), hatch='/////', linewidth=0, zorder=3.5)
        gpd.GeoSeries([unary_union(chg.geometry)]).boundary.plot(ax=ax, color=INK, linewidth=1.3, linestyle=(0, (3, 1.6)), zorder=4.2)
    terr.boundary.plot(ax=ax, color=INK, linewidth=0.9, alpha=0.75, zorder=4)
    gpd.GeoSeries([WS]).boundary.plot(ax=ax, color=INK, linewidth=1.6, zorder=6)
    for o, gdf in R.groupby('strmOrder'):
        gdf.plot(ax=ax, color='white', linewidth=0.25 + 0.42 * (o - 1) ** 1.25, alpha=0.95, zorder=5)

    halo = [pe.withStroke(linewidth=3.2, foreground=BG)]
    left = {'wuling', 'shangli'}
    for g in ORDER:
        x, y = GP[g]; on = g in keep
        if on:
            ax.scatter(x, y, s=120, color=COL[g], edgecolor='white', linewidth=1.8, zorder=8)
            ax.scatter(x, y, s=190, facecolor='none', edgecolor=INK, linewidth=0.9, zorder=8)
        else:
            ax.scatter(x, y, s=150, color=BG, edgecolor=OFF, linewidth=1.3, zorder=8)
            ax.scatter(x, y, s=55, marker='x', color=QUIET, linewidth=1.3, zorder=8.5)
        ha = 'right' if g in left else 'left'; dx = -13 if g in left else 13
        ax.annotate(ZH[g] + ('' if on else '（拿掉）'), (x, y), xytext=(dx, 0), textcoords='offset points', ha=ha, va='bottom',
                    fontsize=11.5, fontweight='bold', color=INK if on else QUIET, path_effects=halo, zorder=9)
        ax.annotate(f'{ELEV[g]} m', (x, y), xytext=(dx, -1), textcoords='offset points', ha=ha, va='top',
                    fontsize=8.5, color=QUIET, path_effects=halo, zorder=9)
    ax.scatter(OB.x, OB.y, marker='D', s=46, color=INK, edgecolor='white', linewidth=1.2, zorder=8)
    ax.annotate('台東大橋', (OB.x, OB.y), xytext=(-10, -3), textcoords='offset points', ha='right', va='center',
                fontsize=9.5, color=INK, path_effects=halo, zorder=9)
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

    # title
    fig.text(0.04, 0.945, title, fontsize=21, fontweight='bold', color=INK)
    kept_names = '、'.join(ZH[g] for g in ORDER if g in keep)
    fig.text(0.04, 0.912, f'保留 {len(keep)} 站：{kept_names}　·　與 9 站全開比較　·　2017–2022', fontsize=11, color=QUIET)

    # right panel: results
    px = 0.665
    fig.text(px, 0.815, '這一組的結果', fontsize=13, fontweight='bold', color=INK)
    fig.text(px, 0.793, '相對 9 站全開的差異', fontsize=9, color=QUIET)
    tiles = [('流域面雨量', sgn(m['面雨量偏差_pct'])), ('枯水流量 Q80', sgn(m['對基準_Q80誤差_pct'])),
             ('年發電量', sgn(m['總發電量偏差_pct'])), ('前 10 名場址', f"{m['前10名重疊率_pct']:.0f}% 相同")]
    for i, (lab, val) in enumerate(tiles):
        tx = px + (i % 2) * 0.16; ty = 0.745 - (i // 2) * 0.075
        fig.text(tx, ty + 0.012, lab, fontsize=9.5, color=QUIET)
        fig.text(tx, ty - 0.022, val, fontsize=21, fontweight='bold', color=INK)
    # changed area note
    cs = chg.groupby('gauge')['area'].sum().sort_values(ascending=False) / TOT * 100
    fig.patches.append(Rectangle((px, 0.592), 0.0025, 0.04, transform=fig.transFigure, facecolor=INK, edgecolor='none'))
    fig.text(px + 0.012, 0.622, f'雨量來源改變的範圍：{len(chg) / len(Lc) * 100:.0f}% 的 HRU、{chg["area"].sum() / TOT * 100:.1f}% 的面積',
             fontsize=10, fontweight='bold', color=INK, va='center')
    if len(cs):
        fig.text(px + 0.012, 0.601, '改用：' + '、'.join(f'{ZH[g]} {v:.1f}%' for g, v in cs.items() if v >= 0.05),
                 fontsize=9, color=QUIET, va='center')
    fig.add_artist(plt.Line2D([px, px + 0.31], [0.572, 0.572], transform=fig.transFigure, color=LINE, lw=0.8))

    # area bars
    fig.text(px, 0.545, '各站負責的面積', fontsize=12, fontweight='bold', color=INK)
    st = Lc.groupby('gauge').agg(n=('hru', 'count'), a=('area', 'sum'))
    rows = [g for g in ORDER if g in st.index]
    y0, dy, bw = 0.51, 0.036, 0.16
    for i, g in enumerate(rows):
        y = y0 - i * dy; share = st.a[g] / TOT
        fig.patches.append(FancyBboxPatch((px, y - 0.009), 0.013, 0.018, boxstyle='round,pad=0,rounding_size=0.003',
                                          transform=fig.transFigure, facecolor=COL[g], edgecolor='none'))
        fig.text(px + 0.022, y, ZH[g], fontsize=11, fontweight='bold', color=INK, va='center')
        fig.text(px + 0.062, y, f'{ELEV[g]} m', fontsize=8.5, color=QUIET, va='center')
        fig.patches.append(Rectangle((px + 0.115, y - 0.006), bw * share / SHARE_MAX, 0.012, transform=fig.transFigure,
                                     facecolor=COL[g], edgecolor='none'))
        fig.text(px + 0.115 + bw * share / SHARE_MAX + 0.006, y, f'{share * 100:.1f}%', fontsize=9.5, color=INK, va='center')

    # legend
    ly = 0.185
    fig.add_artist(plt.Line2D([px, px + 0.31], [ly + 0.025, ly + 0.025], transform=fig.transFigure, color=LINE, lw=0.8))
    lax = fig.add_axes([px, 0.03, 0.03, 0.2]); lax.set_xlim(0, 1); lax.set_ylim(0.03, 0.23); lax.axis('off')
    def txt(y, t): fig.text(px + 0.04, y, t, fontsize=9.5, color=INK, va='center')
    lax.scatter([0.4], [ly], s=70, color='#B9B4AA', edgecolor='white', linewidth=1.4); lax.scatter([0.4], [ly], s=115, facecolor='none', edgecolor=INK, lw=0.8); txt(ly, '保留的雨量站')
    lax.scatter([0.4], [ly - 0.032], s=90, color=BG, edgecolor=OFF, lw=1.2); lax.scatter([0.4], [ly - 0.032], s=34, marker='x', color=QUIET, lw=1.1); txt(ly - 0.032, '拿掉的雨量站')
    lax.plot([0.05, 0.75], [ly - 0.064] * 2, color=INK, lw=0.9); txt(ly - 0.064, '雨量站分界（負責範圍的邊界）')
    lax.add_patch(Rectangle((0.1, ly - 0.105), 0.6, 0.018, facecolor='#E9E5DC', edgecolor=(0.12, 0.14, 0.16, 0.6), hatch='/////', lw=0))
    lax.add_patch(Rectangle((0.1, ly - 0.105), 0.6, 0.018, facecolor='none', edgecolor=INK, lw=1.0, linestyle=(0, (3, 1.6))))
    txt(ly - 0.096, '雨量來源和 9 站全開不同的 HRU')
    lax.plot([0.05, 0.75], [ly - 0.128] * 2, color='#9AA0A6', lw=4.0, solid_capstyle='round'); lax.plot([0.05, 0.75], [ly - 0.128] * 2, color='white', lw=2.4, solid_capstyle='round')
    txt(ly - 0.128, '模型河道（線寬依河川級序）')

    fig.text(0.04, 0.018, '雨量分配規則與 SWAT+ Editor 相同：HRU → 最近氣象格點 → 格點最近的保留雨量站。數值為 511 組實驗中該組的結果（全部組合_三層指標.csv）。',
             fontsize=7.5, color=QUIET)
    fig.savefig(OUTD + fname, dpi=300, facecolor=BG)
    plt.close(fig)
    print(fname, len(keep), round(chg['area'].sum() / TOT * 100, 1), sgn(m['總發電量偏差_pct']))

ALL = list(G)
CASES = [
    ([g for g in ALL if g != 'xiangyang'], '拿掉向陽：北側高山改用霧鹿的雨，年發電量低估 26.5%', '圖7-1_拿掉向陽_8站.png'),
    ([g for g in ALL if g != 'wulu'], '拿掉霧鹿：部分山區改用雨量多的向陽，年發電量高估 30.3%', '圖7-2_拿掉霧鹿_8站.png'),
    ([g for g in ALL if g != 'shangli'], '拿掉上里：負責面積最大的站，拿掉後年發電量只差 +0.3%', '圖7-3_拿掉上里_8站.png'),
    ([g for g in ALL if g not in ('wulu', 'xiangyang')], '拿掉兩個高山站：還有 7 站，年發電量仍低估 33.8%', '圖7-4_拿掉兩高山站_7站.png'),
    (['wulu', 'xiangyang', 'luming'], '兩個高山站＋鹿鳴：只用 3 站，年發電量只差 −0.3%', '圖7-5_兩高山站加鹿鳴_3站.png'),
    (['wulu', 'xiangyang'], '只留兩個高山站：只剩 2 站，年發電量低估 4.9%', '圖7-6_只留兩高山站_2站.png'),
    (['xiangyang', 'xinwu', 'luming'], '向陽＋新武＋鹿鳴：少了霧鹿，3 站年發電量高估 29.7%', '圖7-7_向陽新武鹿鳴_3站.png'),
]
import sys
sel = sys.argv[1:] if len(sys.argv) > 1 else None
for i, (keep, title, fn) in enumerate(CASES):
    if sel and str(i + 1) not in sel: continue
    draw(keep, title, fn)
