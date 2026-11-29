"""延伸分析共用：HRU／河道拓樸、海拔、雨量站指派。"""
import os, csv, numpy as np, pandas as pd, geopandas as gpd
from paths import *

GN = ['dianguang', 'liji', 'luming', 'shangli', 'taitung', 'wuling', 'wulu', 'xiangyang', 'xinwu']
ZH = dict(dianguang='電光', liji='利吉', luming='鹿鳴', shangli='上里', taitung='台東', wuling='武陵', wulu='霧鹿', xiangyang='向陽', xinwu='新武')
SHP = os.environ.get('BEINAN_SHAPES', pstr(GIS_WS) + '/Shapes')
MV2 = pstr(MODEL_V2)


def gauges():
    g = pd.read_csv(ROOT / 'gauges.csv'); g['name'] = g.file.str[:-4]
    g['elev'] = [float(open(f'{MV2}/{f}').read().split('\n')[2].split()[4]) for f in g.file]
    return g.set_index('name').loc[GN]


def stations():
    return pd.read_csv(ROOT / 'stations.csv').set_index('name')


def hrus():
    """hru.con 每列 + 對應的 lsus2 Channel（以面積＋海拔配對）。"""
    L = [l.split() for l in open(f'{MV2}/hru.con').read().split('\n')[2:] if l.strip()]
    h = pd.DataFrame([dict(id=int(x[0]), area_ha=float(x[3]), lat=float(x[4]), lon=float(x[5]), elev=float(x[6]), wst=x[8]) for x in L])
    ls = gpd.read_file(f'{SHP}/lsus2.shp')
    ch = []
    for _, r in h.iterrows():
        d = (ls.Area - r.area_ha).abs() + (ls.Elev - r.elev).abs()
        j = d.idxmin(); assert d[j] < 0.05, (r.id, d[j]); ch.append(int(ls.loc[j, 'Channel']))
    h['channel'] = ch
    assert h.channel.nunique() == len(h)
    return h


def topology():
    """回傳 dict: cha 名稱 → 上游（含自己）所有 channel 編號集合；以及 rivs1 GeoDataFrame。"""
    rv = gpd.read_file(f'{SHP}/rivs1.shp')
    down = dict(zip(rv.Channel, rv.ChannelR))
    up = {c: {c} for c in rv.Channel}
    for c in rv.Channel:
        d = down[c]
        while d and d in up:
            up[d].add(c); d = down[d]
    return {f'cha{c:03d}': s for c, s in up.items()}, rv


def nearest_gauge(keep, st=None, g=None):
    """每個氣象點 → 保留站中最近的一站（經緯度歐氏距離，與 Editor 相同）。"""
    st = stations() if st is None else st; g = gauges() if g is None else g
    kk = [x for x in GN if x in keep]
    gl = g.loc[kk, ['lat', 'lon']].to_numpy()
    d = (st.lat.to_numpy()[:, None] - gl[None, :, 0]) ** 2 + (st.lon.to_numpy()[:, None] - gl[None, :, 1]) ** 2
    return pd.Series(np.array(kk)[d.argmin(1)], index=st.index)


def keep_of(mask): return [g for i, g in enumerate(GN) if mask >> i & 1]
