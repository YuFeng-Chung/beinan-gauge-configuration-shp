"""RGNS V4.3 tasks A and B, using the 383 distinct reduced nearest-station networks."""
from pathlib import Path
import warnings

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np
import pandas as pd
import rasterio
from rasterio.features import geometry_mask
from rasterio.warp import transform, transform_geom
import shapefile

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
RAW = ROOT / 'RawData/RawData(claude整理)'
RES = RAW / 'results'
INFO = RES / '00_雨量站與氣象點'
GIS = RAW / 'gis'
GROUP = '高山站分組'
K = '保留站數k'
S2 = 'S2偏差_pct'
S3 = 'S3偏差_pct'
FLOW = '台東大橋PBIAS_pct'
Q80 = '台東大橋Q80偏差_pct'
GROUPS = ['兩站都在', '缺向陽', '缺霧鹿', '兩站都缺']
INDICES = ['最高站高程_m', '面積加權高程差_m', '高程涵蓋率_pct', K]
OUTCOMES = ['|S2偏差|', 'S3偏差', '|流量PBIAS|', '|Q80偏差|']


def terrain(positions):
    stem = GIS / 'Shapes/subs1'
    with shapefile.Reader(str(stem)) as shp:
        polygons = [shape.__geo_interface__ for shape in shp.shapes()]
    with rasterio.open(GIS / 'DEM/DEM.tif') as dem:
        assert dem.crs.is_projected and dem.crs.linear_units.lower() in {'metre','meter'}
        px, py = transform('EPSG:4326', dem.crs, positions['經度'].tolist(), positions['緯度'].tolist())
        point_z = np.ma.array([sample[0] for sample in dem.sample(zip(px, py), masked=True)])
        if np.ma.getmaskarray(point_z).any() or not np.isfinite(point_z).all():
            raise ValueError('使用中的氣象點有 DEM 缺值，請查座標與高程來源')
        boundary_crs = stem.with_suffix('.prj').read_text()
        if rasterio.crs.CRS.from_wkt(boundary_crs) != dem.crs:
            polygons = [transform_geom(boundary_crs, dem.crs, p) for p in polygons]
        inside = geometry_mask(polygons, dem.shape, dem.transform, invert=True)
        elevation = dem.read(1, masked=True)
        basin_z = np.sort(elevation[inside].compressed())
        if not len(basin_z):
            raise ValueError('DEM 與子流域界線無交集')
        pixel_area = abs(dem.transform.a * dem.transform.e - dem.transform.b * dem.transform.d)
        print(f'流域有效 DEM {len(basin_z):,} 像元，{len(basin_z)*pixel_area/1e6:.2f} km²；'
              f'{len(point_z)} 個使用中氣象點，DEM 像元面積 {pixel_area:g} m²')
    return np.asarray(point_z), basin_z


def build_data():
    gauges = pd.read_csv(INFO / '雨量站資訊_9站.csv').sort_values('mask位元')
    elevations = gauges.set_index('英文代號')['海拔_m']
    g_names = gauges['站名'].to_numpy()
    points = pd.read_csv(INFO / '氣象點_442點.csv').set_index('氣象點名稱')
    live = points[points['HRU面積_ha'].gt(0)]
    point_z, basin_z = terrain(live)
    weights = live['HRU面積_ha'].to_numpy()
    assign = pd.read_csv(RES / '06_雨量分配_442氣象點/最近站_442氣象點分配_511組.csv',
                         index_col='氣象點').loc[live.index]

    sites = pd.read_csv(ROOT / 'analysis/redesign/out_sites/01_最近站_場址_兩口徑.csv')
    reduced = sites.loc[sites['mask'].ne(511) & ~sites['最近站重複組']].copy()
    hydro = pd.read_csv(RES / '02_全部組合_三層指標_最近站.csv')
    reduced = reduced[['mask', K, GROUP, '規劃電廠_總偏差_pct', '完工情境_總偏差_pct']]
    d = reduced.merge(hydro[['mask','對基準_PBIAS','對基準_Q80誤差_pct']], on='mask', validate='one_to_one')
    d = d.rename(columns={'規劃電廠_總偏差_pct':S2, '完工情境_總偏差_pct':S3,
                          '對基準_PBIAS':FLOW, '對基準_Q80誤差_pct':Q80})
    assert len(d) == 383 and not d.isna().any().any()
    kept = (d['mask'].to_numpy()[:, None] & (1 << gauges['mask位元'].to_numpy())) > 0
    assert (kept.sum(axis=1) == d[K]).all()
    d['站名'] = ['、'.join(g_names[row]) for row in kept]
    d['含霧鹿'] = d['mask'].map(lambda m: bool(m & 64))
    d['含向陽'] = d['mask'].map(lambda m: bool(m & 128))
    d[INDICES[0]] = np.where(kept, gauges['海拔_m'].to_numpy(), -np.inf).max(axis=1)
    assigned_names = assign[[f'm{m:03}' for m in d['mask']]].to_numpy()
    assigned_z = elevations.loc[assigned_names.ravel()].to_numpy().reshape(assigned_names.shape)
    d[INDICES[1]] = np.average(point_z[:, None] - assigned_z, axis=0, weights=weights)
    d[INDICES[2]] = 100 * np.searchsorted(basin_z, d[INDICES[0]] + 500, side='right') / len(basin_z)
    return d


def summaries(d):
    y = pd.DataFrame(dict(zip(OUTCOMES, [d[S2].abs(), d[S3], d[FLOW].abs(), d[Q80].abs()])))
    results = []
    for label in OUTCOMES:
        target = y[label]
        fit = target.groupby(d[GROUP]).transform('mean')
        for x in INDICES:
            rho = d[x].rank().corr(target.rank())
            r2 = d[x].corr(target)**2
            results.append([label,x,rho,r2,len(d)])
        r2 = 1 - float(np.sum((target-fit)**2)/np.sum((target-target.mean())**2))
        results.append([label,'配置四組',np.nan,r2,len(d)])
    pd.DataFrame(results,columns=['結果指標','解釋指標','Spearman_rho','R2','n']).to_csv(
        OUT/'A_相關與R2.csv',index=False,encoding='utf-8-sig')
    return y


def plot(d, y):
    names = ['Noto Sans CJK TC','PingFang TC','Heiti TC','Arial Unicode MS']
    for name in names:
        try:
            font_manager.findfont(name, fallback_to_default=False)
        except ValueError:
            continue
        plt.rcParams['font.sans-serif'] = [name]
        break
    else:
        warnings.warn('未找到繁體中文字型')
    plt.rcParams['axes.unicode_minus'] = False
    axis_names = ['|S2 規劃偏差|（%）','S3 完工偏差（%）','|台東大橋 PBIAS|（%）','|台東大橋 Q80 偏差|（%）']
    fig, axes = plt.subplots(2,2,figsize=(8.4,5.9),sharex=True)
    x = d[INDICES[1]]
    for ax, label, heading in zip(axes.flat, OUTCOMES, axis_names):
        for group, color in zip(GROUPS,['#0072B2','#D55E00','#009E73','#9C5592']):
            keep = d[GROUP].eq(group)
            ax.scatter(x[keep],y[label][keep],label=group,s=12,alpha=.54,color=color,linewidths=0)
        slope, intercept = np.polyfit(x,y[label],1)
        span = np.array([x.min(),x.max()])
        ax.plot(span, span*slope+intercept, color='#444444', lw=1, ls='--')
        ax.set_ylabel(heading)
        ax.grid(axis='y',alpha=.22)
        ax.set_axisbelow(True)
    for ax in axes[1]:
        ax.set_xlabel('HRU 面積加權高程差（m）')
    handles, labels = axes[0,0].get_legend_handles_labels()
    fig.legend(handles,labels,ncol=4,loc='upper center',frameon=False)
    fig.tight_layout(rect=[0,0,1,.93])
    fig.savefig(OUT/'A_指標散布.png',dpi=260)
    plt.close(fig)


def best_networks(d):
    ranking = d.assign(S2絕對偏差_pct=d[S2].abs())
    rows = []
    for k, frame in ranking.groupby(K, sort=True):
        order = frame.sort_values(['S2絕對偏差_pct','mask'])
        for rank, (_, row) in enumerate(order.head(3).iterrows(),1):
            rows.append(dict(類別='整體最佳',名次=rank,**row))
        worst = frame.sort_values(['S2絕對偏差_pct','mask'],ascending=[False,True]).iloc[0]
        rows.append(dict(類別='整體最差',名次=1,**worst))
        both = order[order['含霧鹿'] & order['含向陽']]
        if not both.empty:
            rows.append(dict(類別='含兩高山站最佳',名次=1,**both.iloc[0]))
    columns = [K,'類別','名次','mask','站名',S2,'S2絕對偏差_pct',S3,FLOW,Q80,'含霧鹿','含向陽']
    pd.DataFrame(rows)[columns].to_csv(OUT/'B_最佳站組合.csv',index=False,encoding='utf-8-sig')


if __name__ == '__main__':
    data = build_data()
    data.to_csv(OUT/'A_指標與誤差_逐組.csv',index=False,encoding='utf-8-sig')
    outcomes = summaries(data)
    plot(data,outcomes)
    best_networks(data)
