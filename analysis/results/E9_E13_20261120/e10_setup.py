import os, re, csv, shutil, pandas as pd, numpy as np
U="/mnt/user-data/uploads/1-2測站不足/RawData/RawData(claude整理)"
BASE="/home/claude/rgns_run/base"; TPL="/home/claude/exp/tpl_tread"
st=pd.read_csv(f"{U}/model/03_程式/stations.csv")
zone=st[st.pcp_editor=='shangli.pcp']['name'].tolist(); print("上里負責點數", len(zone))
T=pd.read_csv(f"{U}/model/06_上里負責區_TReAD日雨量/上里負責區_TReAD逐日雨量_mm_2015-2023.csv",index_col=0,parse_dates=True)
missing=[z for z in zone if z not in T.columns]; print("TReAD 缺欄", missing)
dates=pd.date_range('2015-01-01','2024-12-31')
if os.path.exists(TPL): shutil.rmtree(TPL)
shutil.copytree(BASE,TPL)
for f in ['SWIFT','success.fin','fort.7777']:
    p=f"{TPL}/{f}"
    if os.path.isdir(p): shutil.rmtree(p)
    elif os.path.exists(p): os.remove(p)
for z in zone:
    v=T[z].reindex(dates).fillna(0.0).values
    lat=int(z[1:6])/1000; lon=int(z[7:13])/1000
    body='\n'.join(f'{d.year:4d}{d.dayofyear:5d}{max(x,0.0):9.2f}' for d,x in zip(dates,v))
    with open(f"{TPL}/tr_{z}.pcp",'w',newline='\n') as f:
        f.write(f"tr_{z}.pcp: TReAD daily precip for {z}\nnbyr tstep   lat       lon       elev\n{10:4d}{0:6d}{lat:10.5f}{lon:10.5f}{0.0:8.1f}\n{body}\n")
pc=open(f"{TPL}/pcp.cli").read().rstrip('\n').split('\n')
files=sorted(set(pc[2:]+[f"tr_{z}.pcp" for z in zone]))
open(f"{TPL}/pcp.cli",'w',newline='\n').write('\n'.join(pc[:2]+files)+'\n')
open("/home/claude/exp/zone.txt","w").write('\n'.join(zone))
print("template ok", len(os.listdir(TPL)))
