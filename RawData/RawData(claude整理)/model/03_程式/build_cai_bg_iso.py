"""第 4 法敏感度：背景改用保序迴歸（isotonic，單調不減、最高格點以上持平），其餘同 build_cai_bg.py。
原說明：第 4 法（CAI-TReAD 海拔迴歸）背景場：
C(z) = a + b·z，以 TReAD 1991–2020 年均雨量（432 格點）對格點 ±1 km 方框內 20 m DEM 平均海拔做最小平方迴歸。
氣象點 x：TReAD 格點與氣溫站用 ±1 km 方框平均海拔；9 個雨量站點（及雨量站本身）用 pcp 檔表頭海拔（確保站點上 C(x)/C(s)=1，原值重現）。
輸出 npz：cs[442,1]、cg[9,1]（mm/yr，只用比值）、以及迴歸係數。
用法：python build_cai_bg.py <tread.pkl> <DEM.tif> <out.npz>
"""
import sys, csv, numpy as np, pandas as pd, rasterio, warnings
from pyproj import Transformer
warnings.filterwarnings('ignore')
tr_pkl, dem_path, out = sys.argv[1:4]
ROOT = '/home/claude/exp/root'; V2 = '/home/claude/exp/v2'
T = pd.read_pickle(tr_pkl).loc[:, '1991-01-01':'2020-12-31']
clim = T.mean(axis=1).values * 365.25
tll = np.array(T.index.tolist())                     # (LON, LAT)
tf = Transformer.from_crs('EPSG:4326', 'EPSG:3826', always_xy=True)
dem = rasterio.open(dem_path); Z = dem.read(1).astype(float); Z[Z <= -9999] = np.nan
def box(lon, lat, half=1000):
    x, y = tf.transform(lon, lat); r0, c0 = dem.index(x - half, y + half); r1, c1 = dem.index(x + half, y - half)
    r0, r1 = max(r0, 0), min(r1, Z.shape[0] - 1); c0, c1 = max(c0, 0), min(c1, Z.shape[1] - 1)
    v = Z[r0:r1 + 1, c0:c1 + 1] if (r1 >= r0 and c1 >= c0) else np.array([np.nan])
    return np.nanmean(v) if np.isfinite(v).any() else np.nan
tz = np.array([box(lo, la) for lo, la in tll])
ok = np.isfinite(tz)
from sklearn.isotonic import IsotonicRegression
b, a = np.polyfit(tz[ok], clim[ok], 1)
iso = IsotonicRegression(increasing=True, out_of_bounds='clip').fit(tz[ok], clim[ok])
r2 = 1 - ((clim[ok] - iso.predict(tz[ok])) ** 2).sum() / ((clim[ok] - clim[ok].mean()) ** 2).sum()
C = lambda z: iso.predict(np.atleast_1d(np.asarray(z, float)))
g = list(csv.DictReader(open(f'{ROOT}/gauges.csv')))
gel = np.array([float(open(f'{V2}/{r["file"]}').read().split('\n')[2].split()[4]) for r in g])
st = list(csv.DictReader(open(f'{ROOT}/stations.csv')))
zx = []
for s in st:
    hit = [i for i, r in enumerate(g) if abs(float(r['lat']) - float(s['lat'])) < 1e-6 and abs(float(r['lon']) - float(s['lon'])) < 1e-6]
    if hit:
        zx.append(gel[hit[0]])
    else:
        z = box(float(s['lon']), float(s['lat']))
        if not np.isfinite(z):   # 方框不在 DEM 內：用最近 TReAD 格點的海拔
            k = np.argmin((tll[:, 0] - float(s['lon'])) ** 2 + (tll[:, 1] - float(s['lat'])) ** 2); z = tz[k]
        zx.append(z)
zx = np.array(zx)
np.savez(out, cs=C(zx)[:, None], cg=C(gel)[:, None], a=a, b=b, r2=r2, zx=zx, zg=gel, n_cells=ok.sum())
print(f'isotonic R²={r2:.3f}; C(500,1000,1500,2000,2362,3000)=', np.round(C([500,1000,1500,2000,2362,3000])), ' max cell z', round(np.nanmax(tz)))
print('weather points coinciding with gauges:', sum(any(abs(float(r['lat']) - float(s['lat'])) < 1e-6 and abs(float(r['lon']) - float(s['lon'])) < 1e-6 for r in g) for s in st))
print('C at gauges:', dict(zip([r['file'][:-4] for r in g], np.round(C(gel)))))
print('C range over weather points:', round(C(zx).min()), round(C(zx).max()), ' NaN:', np.isnan(zx).sum())
