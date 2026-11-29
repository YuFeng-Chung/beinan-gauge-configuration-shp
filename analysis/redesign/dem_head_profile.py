import sys
GIS=sys.argv[1] if len(sys.argv)>1 else '../../RawData/RawData(claude整理)/gis/'
# 以 20 m DEM 沿 rivs1 河道每 10 m 取高程（下游→上游、單調化），計算三種 1 km 水頭：下游 1 km、上游 1 km、最大 1 km 窗；另存全段落差
import shapefile,rasterio,numpy as np,pandas as pd
sf=shapefile.Reader(GIS+'Shapes/rivs1'); dem=rasterio.open(GIS+'DEM/DEM.tif'); A=dem.read(1)
def prof(pts):
    pts=np.array(pts); seg=np.r_[0,np.cumsum(np.hypot(*np.diff(pts,axis=0).T))]
    s=np.arange(0,seg[-1]+1e-9,10.); x=np.interp(s,seg,pts[:,0]); y=np.interp(s,seg,pts[:,1])
    rr,cc=rasterio.transform.rowcol(dem.transform,x,y); z=A[np.array(rr),np.array(cc)].astype(float)
    return s,z
out={}
for sr in sf.iterShapeRecords():
    ch='cha%03d'%sr.record['Channel']; s,z=prof(sr.shape.points)
    if z[0]>z[-1]: z=z[::-1]          # 讓 z 由下游往上游
    zr=np.minimum.accumulate(z[::-1])[::-1]  # 河床單調化：上游點不低於下游最小值(去凹陷)
    L=s[-1]; w=min(L,1000.); n=int(round(w/10))
    zz=np.maximum.accumulate(z)  # 由下游往上游單調不降
    d_down=zz[n]-zz[0] if n<len(zz) else zz[-1]-zz[0]
    d_up=zz[-1]-zz[-1-n] if n<len(zz) else zz[-1]-zz[0]
    d_max=max(zz[i+n]-zz[i] for i in range(0,len(zz)-n)) if n<len(zz) else zz[-1]-zz[0]
    out[ch]=dict(L=L,down=d_down,up=d_up,maxw=d_max,full=zz[-1]-zz[0])
pd.DataFrame(out).T.to_csv('out_stats/H_DEM水頭_295河段.csv')
