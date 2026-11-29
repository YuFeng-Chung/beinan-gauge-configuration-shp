"""Fig. 1 Study area: DEM, rivers, 9 WRA gauges, 16 CWA independent gauges, outlet, candidate sites."""
from common import *
import numpy as np, pandas as pd, shapefile, rasterio
from rasterio.features import geometry_mask
from rasterio.enums import Resampling
from pyproj import Transformer
from matplotlib.colors import LightSource, LinearSegmentedColormap
from matplotlib.lines import Line2D
import matplotlib.patheffects as pe
import geopandas as gpd

G = RAW + 'gis/'
with rasterio.open(G + 'DEM/DEM.tif') as d:
    f = 3
    z = d.read(1, out_shape=(d.height // f, d.width // f), resampling=Resampling.average).astype(float)
    tr = d.transform * d.transform.scale(d.width / z.shape[1], d.height / z.shape[0]); b = d.bounds
z[z < -1000] = np.nan
subs = shapefile.Reader(G + 'Shapes/subs1')
inside = ~geometry_mask([s.__geo_interface__ for s in subs.shapes()], out_shape=z.shape, transform=tr)
ext = [b.left, b.right, b.bottom, b.top]
ls = LightSource(azdeg=315, altdeg=40)
hs = ls.hillshade(np.nan_to_num(z, nan=0), vert_exag=1.6, dx=60, dy=60)
cmap = LinearSegmentedColormap.from_list('t', ['#e3ecd9', '#bcd3a6', '#9fbf8c', '#d6cc9c', '#c0a47c', '#9f8466', '#ece8e2'])
VMAX = 3600
rgb = cmap(np.clip(np.nan_to_num(z, nan=0) / VMAX, 0, 1))[..., :3] * (0.50 + 0.50 * hs[..., None])
grey = (0.93 + 0.07 * hs)[..., None] * np.ones(3)
img = np.where(inside[..., None], rgb, 0.55 * rgb + 0.45 * grey)

fig = plt.figure(figsize=(6.9, 8.3))
ax = fig.add_axes([0.06, 0.13, 0.80, 0.85])
ax.imshow(img, extent=ext, origin='upper', zorder=0, interpolation='bilinear')
for s in subs.shapes():
    p = np.array(s.points); parts = list(s.parts) + [len(p)]
    for i in range(len(parts) - 1):
        ax.plot(*p[parts[i]:parts[i + 1]].T, color='white', lw=0.35, alpha=0.75, zorder=1)
ax.contour(inside.astype(float), levels=[0.5], extent=ext, origin='upper', colors=INK, linewidths=1.1, zorder=2)
riv = shapefile.Reader(G + 'Shapes/rivs1'); oi = [x[0] for x in riv.fields[1:]].index('strmOrder')
for sr in riv.shapeRecords():
    o = sr.record[oi]; p = np.array(sr.shape.points)
    ax.plot(*p.T, color='#1f6fc5', lw=0.25 + 0.4 * max(o - 1, 0), alpha=0.9, zorder=3, solid_capstyle='round')

Tf = Transformer.from_crs('EPSG:4326', 'EPSG:3826', always_xy=True)
Ti = Transformer.from_crs('EPSG:3826', 'EPSG:4326', always_xy=True)
site = pd.read_csv(RAW + 'results/04_候選場址79個_屬性表.csv', encoding='utf-8-sig')
sx, sy = Tf.transform(site['中點經度'].values, site['中點緯度'].values)
top = site['基準排名'].values <= 10
ax.scatter(sx[~top], sy[~top], s=7, c='white', edgecolors=INK, linewidths=0.45, zorder=5)
ax.scatter(sx[top], sy[top], s=20, c='#F0B000', edgecolors=INK, linewidths=0.5, zorder=6)

# ---------- gauges ----------
st = pd.read_csv(RAW + 'results/00_雨量站與氣象點/雨量站資訊_9站.csv', encoding='utf-8-sig')
EN_W = {'dianguang': 'Dianguang', 'liji': 'Liji', 'luming': 'Lumingqiao', 'shangli': 'Shangli', 'taitung': 'Taitung',
        'wuling': 'Wuling', 'wulu': 'Wulu', 'xiangyang': 'Xiangyang', 'xinwu': 'Xinwu'}
val = pd.read_csv(AN + 'validation/V0_驗證站清單.csv', encoding='utf-8-sig').rename(columns={'Unnamed: 0': '站名'})
val = val.rename(columns={val.columns[0]: '站名'})
EN_C = {'紅石': 'Hongshi', '摩天': 'Motian', '南天池': 'Nantianchi', '利嘉林道': 'Lijia Forest Rd.', '下馬': 'Xiama',
        '鹿野': 'Luye', '關山': 'Guanshan', '瑞和': 'Ruihe', '檳榔四格山': 'Binlang Sigeshan',
        '茶改東部分場': 'TRES Eastern Br.', '東改班鳩分場': 'TTDARES Banjiu', '東改賓朗果園': 'TTDARES Binlang',
        '池上': 'Chishang', '利嘉': 'Lijia', '豐南': 'Fengnan', '七塊厝': 'Qikuaicuo'}
# manual label offsets (points): (dx, dy, ha)
OFF_W = {'xiangyang': (8, 2, 'left'), 'wulu': (8, -3, 'left'), 'xinwu': (8, 4, 'left'), 'dianguang': (8, 0, 'left'),
         'wuling': (-8, 0, 'right'), 'luming': (-8, 5, 'right'), 'shangli': (-8, -2, 'right'),
         'liji': (8, 2, 'left'), 'taitung': (8, 0, 'left')}
OFF_C = {'南天池': (8, -2, 'left'), '摩天': (-8, 2, 'right'), '下馬': (-7, -7, 'right'), '紅石': (-8, 0, 'right'),
         '利嘉林道': (-8, 0, 'right'), '池上': (-4, 10, 'right'), '豐南': (2, 11, 'center'), '關山': (8, 0, 'left'),
         '七塊厝': (-2, -11, 'center'), '瑞和': (8, -2, 'left'), '鹿野': (-16, 8, 'right'), '茶改東部分場': (14, -6, 'left'),
         '東改班鳩分場': (-14, 10, 'right'), '東改賓朗果園': (2, -14, 'center'), '利嘉': (-14, -6, 'right'),
         '檳榔四格山': (14, -10, 'left')}
if not ZH:
    OFF_C.update({'池上': (10, -8, 'left'), '東改賓朗果園': (14, -24, 'center'), '利嘉': (-6, -12, 'right'), '下馬': (-8, -6, 'right')})
halo = [pe.withStroke(linewidth=2.2, foreground='white', alpha=0.9)]

def lab(x, y, txt, off, bold=False, col=INK, size=6.6):
    dx, dy, ha = off
    ax.annotate(txt, (x, y), xytext=(dx, dy), textcoords='offset points', ha=ha, va='center',
                fontsize=size, color=col, zorder=12, fontweight='bold' if bold else 'normal', path_effects=halo,
                arrowprops=dict(arrowstyle='-', lw=0.4, color=col, shrinkA=0, shrinkB=2) if abs(dx) + abs(dy) > 15 else None)

WCOL = {'key': '#C0392B', 'gap': '#7B3FA0', 'oth': '#1a1a1a'}
for _, r in st.iterrows():
    x, y = Tf.transform(r['經度'], r['緯度']); c = r['英文代號']
    role = 'key' if c in ('wulu', 'xiangyang') else ('gap' if c == 'xinwu' else 'oth')
    ax.scatter(x, y, marker='o', s=58 if role == 'key' else 40, c=WCOL[role], edgecolors='white', linewidths=0.9, zorder=10)
    name = r['站名'] if ZH else EN_W[c]
    lab(x, y, f"{name} {int(r['海拔_m']):,} m", OFF_W[c], bold=(role == 'key'), col=WCOL[role] if role != 'oth' else INK, size=7)
VC = '#0B6E8A'
for _, r in val.iterrows():
    x, y = Tf.transform(r['經度'], r['緯度']); hi = r['海拔_m'] >= 1000
    ax.scatter(x, y, marker='^', s=46 if hi else 30, c=VC if hi else 'white', edgecolors=VC, linewidths=1.0, zorder=9)
    name = r['站名'] if ZH else EN_C[r['站名']]
    lab(x, y, f"{name} {int(r['海拔_m']):,} m", OFF_C[r['站名']], col=VC, size=6.3, bold=hi)

o = shapefile.Reader(G + 'Shapes/drawoutlets').shapes()[0].points[0]
ax.scatter(*o, marker='s', s=46, c='#1f6fc5', edgecolors='white', linewidths=0.9, zorder=10)
ax.annotate(T('台東大橋（流量出口）', 'Taitung Bridge (outlet)'), o, xytext=(-9, -4) if ZH else (8, -12), textcoords='offset points',
            ha='right' if ZH else 'left', va='center', fontsize=6.8, color='#1f6fc5', zorder=12, path_effects=halo)

# ---------- frame: lat/lon ticks ----------
ax.set_xlim(b.left, b.right); ax.set_ylim(b.bottom, b.top); ax.set_aspect('equal')
lons = [120.95, 121.05, 121.15, 121.25]; lats = [22.8, 22.9, 23.0, 23.1, 23.2]
ymid = (b.bottom + b.top) / 2; xmid = (b.left + b.right) / 2
xt = [Tf.transform(lo, 23.0)[0] for lo in lons]; yt = [Tf.transform(121.1, la)[1] for la in lats]
ax.set_xticks(xt); ax.set_xticklabels([f'{lo:.2f}°E' for lo in lons])
ax.set_yticks(yt); ax.set_yticklabels([f'{la:.1f}°N' for la in lats], rotation=90, va='center')
for s in ax.spines.values(): s.set_visible(True); s.set_color('#888'); s.set_linewidth(0.6)
ax.tick_params(length=2.5, labelsize=7, direction='out')
# scale bar & north arrow
x0, y0 = b.left + 3000, b.bottom + 3500
ax.plot([x0, x0 + 10000], [y0, y0], color=INK, lw=2.4, solid_capstyle='butt', zorder=11)
ax.plot([x0, x0 + 5000], [y0, y0], color='white', lw=1.2, solid_capstyle='butt', zorder=12)
ax.text(x0 + 5000, y0 + 900, '10 km', ha='center', va='bottom', fontsize=7, color=INK, path_effects=halo, zorder=12)
ax.annotate('N', xy=(b.right - 2600, b.top - 3200), xytext=(b.right - 2600, b.top - 8200), ha='center', va='top',
            fontsize=9, color=INK, arrowprops=dict(arrowstyle='-|>', color=INK, lw=1.1), zorder=12)

# ---------- inset: Taiwan ----------
iax = fig.add_axes([0.665, 0.785, 0.17, 0.19])
tw = gpd.read_file(os.path.join(HERE, 'taiwan_ne10.geojson')).to_crs(3826)
iax.set_xlim(140000, 360000); iax.set_ylim(2410000, 2800000)
tw.plot(ax=iax, color='#e8e8e8', edgecolor='#666', lw=0.5)
bx = [b.left, b.right, b.right, b.left, b.left]; by = [b.bottom, b.bottom, b.top, b.top, b.bottom]
iax.contour(inside.astype(float), levels=[0.5], extent=ext, origin='upper', colors='#C0392B', linewidths=0.9)
iax.fill([*bx], [*by], fc='none', ec='#C0392B', lw=0.6)
iax.set_xticks([]); iax.set_yticks([]); iax.set_aspect('equal')
for s in iax.spines.values(): s.set_visible(True); s.set_color('#888'); s.set_linewidth(0.5)
iax.set_facecolor('#f4f8fb')
iax.text(0.05, 0.95, T('臺灣', 'Taiwan'), transform=iax.transAxes, fontsize=7, va='top')

# ---------- colorbar ----------
cax = fig.add_axes([0.875, 0.20, 0.018, 0.30])
sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(0, VMAX))
cb = fig.colorbar(sm, cax=cax); cb.set_label(T('高程 (m)', 'Elevation (m)'), fontsize=7.5)
cb.ax.tick_params(labelsize=7); cb.outline.set_linewidth(0.4)

# ---------- legend (below map) ----------
h = [Line2D([], [], marker='o', ls='', ms=7.5, mfc=WCOL['key'], mec='white', label=T('水利署關鍵山區站（霧鹿、向陽）', 'WRA key mountain gauges (Wulu, Xiangyang)')),
     Line2D([], [], marker='o', ls='', ms=6.5, mfc=WCOL['gap'], mec='white', label=T('水利署山口站（新武）', 'WRA valley-mouth gauge (Xinwu)')),
     Line2D([], [], marker='o', ls='', ms=6.5, mfc=WCOL['oth'], mec='white', label=T('其他水利署雨量站', 'Other WRA gauges')),
     Line2D([], [], marker='^', ls='', ms=7, mfc=VC, mec=VC, label=T('氣象署獨立驗證站，≥ 1,000 m（4 站）', 'CWA validation gauges ≥ 1,000 m (n = 4)')),
     Line2D([], [], marker='^', ls='', ms=6, mfc='white', mec=VC, label=T('氣象署獨立驗證站，< 1,000 m（12 站）', 'CWA validation gauges < 1,000 m (n = 12)')),
     Line2D([], [], marker='s', ls='', ms=6.5, mfc='#1f6fc5', mec='white', label=T('流量出口（台東大橋）', 'Streamflow outlet (Taitung Bridge)')),
     Line2D([], [], marker='o', ls='', ms=5.5, mfc='#F0B000', mec=INK, label=T('九站基準前 10 名候選場址', 'Top-10 candidate sites (nine-gauge reference)')),
     Line2D([], [], marker='o', ls='', ms=4, mfc='white', mec=INK, label=T('其他候選場址（共 79 處）', 'Other candidate sites (79 in total)')),
     Line2D([], [], color='#1f6fc5', lw=1.4, label=T('河段（295）', 'Model reaches (295)')),
     Line2D([], [], color=INK, lw=1.1, label=T('集水區界（1,574 km²）', 'Catchment boundary (1,574 km²)'))]
fig.legend(handles=h, loc='lower center', ncol=2, bbox_to_anchor=(0.46, 0.0), frameon=False, fontsize=7,
           columnspacing=1.4, handletextpad=0.5, labelspacing=0.55)
save(fig, 'Fig01_study_area')

# point-in-basin check for the 16 CWA gauges (report only)
from matplotlib.path import Path
inb = []
for _, r in val.iterrows():
    x, y = Tf.transform(r['經度'], r['緯度'])
    i = int((b.top - y) / abs(tr.e)); j = int((x - b.left) / tr.a)
    inb.append((r['站名'], r['在流域內'], bool(inside[i, j])))
print(inb)
