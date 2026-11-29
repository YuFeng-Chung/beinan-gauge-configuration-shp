import sys, pandas as pd, numpy as np, openpyxl, calendar, datetime as dt
sys.path.insert(0,'/home/claude/analysis')
from rgns import swat_io as io, metrics as mt
MAP={'延平':('cha030',444.70),'台東大橋':('cha001',1574.08),'新武呂(4)':('cha029',629.04),'瑞源':('cha014',775.08)}
sim=io.read_daily_output('/home/claude/rgns_run/run_base/channel_sd_day.txt',names=[v[0] for v in MAP.values()],cols=['flo_out'])
sim=sim.pivot(index='date',columns='name',values='flo_out').sort_index()
ws=openpyxl.load_workbook("/mnt/user-data/uploads/00Call4Paper/0小水力測站資料/流量/卑南溪2015-2024流量.xlsx",data_only=True).worksheets[0]
obs={}
for r in ws.iter_rows(values_only=True):
    if r[1] is None or not str(r[3]).strip().isdigit(): continue
    st=str(r[1]).strip(); y,m=int(r[3]),int(r[4])
    for d in range(calendar.monthrange(y,m)[1]):
        s=str(r[5+d]).strip()
        try: v=float(s)
        except: v=np.nan
        obs.setdefault(st,{})[pd.Timestamp(y,m,d+1)]=v
O=pd.DataFrame(obs).sort_index()
m=(O.index>='2016-10-12')&(O.index<='2017-04-11')&(O['台東大橋']==0); O.loc[m,'台東大橋']=np.nan
P=slice('2017-01-01','2023-07-01')
rows=[]
for st,(ch,area) in MAP.items():
    o=O[st].loc[P]; s=sim[ch].loc[P]; df=pd.concat([o,s],axis=1,keys=['o','s']).dropna()
    r=dict(測站=st,模型河段=ch,集水面積_km2=area,有效天數=len(df),實測零值天數=int((o==0).sum()),
           實測平均_cms=df.o.mean(),模擬平均_cms=df.s.mean(),PBIAS=mt.pbias(df.s,df.o),NSE=mt.nse(df.s,df.o),KGE=mt.kge(df.s,df.o),
           Q50比=mt.exceedance_flow(df.s,50)/mt.exceedance_flow(df.o,50),Q80比=mt.exceedance_flow(df.s,80)/mt.exceedance_flow(df.o,80),Q90比=mt.exceedance_flow(df.s,90)/mt.exceedance_flow(df.o,90),
           實測逕流深_mm=df.o.mean()*86400*365.25/(area*1e3),模擬逕流深_mm=df.s.mean()*86400*365.25/(area*1e3))
    rows.append(r)
T=pd.DataFrame(rows).round(3); print(T.to_string(index=False)); T.to_csv('E9_多點驗證.csv',index=False,encoding='utf-8-sig')
def inc(a,bs,area):
    o=O[a].loc[P]-sum(O[b].loc[P] for b in bs); s=sim[MAP[a][0]].loc[P]-sum(sim[MAP[b][0]].loc[P] for b in bs)
    df=pd.concat([o,s],axis=1,keys=['o','s']).dropna()
    return dict(區間=f"{a}−{'−'.join(bs)}",面積_km2=round(area,1),實測逕流深=round(df.o.mean()*86400*365.25/(area*1e3)),模擬逕流深=round(df.s.mean()*86400*365.25/(area*1e3)),PBIAS=round(mt.pbias(df.s,df.o),1),天數=len(df))
I=pd.DataFrame([inc('瑞源',['新武呂(4)'],775.08-629.04),inc('台東大橋',['瑞源','延平'],1574.08-775.08-444.70)]); print(I.to_string(index=False)); I.to_csv('E9_區間.csv',index=False,encoding='utf-8-sig')
# 年
yy=[]
for st,(ch,area) in MAP.items():
    for y in range(2017,2023):
        o=O[st].loc[f'{y}']; s=sim[ch].loc[f'{y}']; df=pd.concat([o,s],axis=1,keys=['o','s']).dropna()
        yy.append(dict(測站=st,年=y,天數=len(df),實測平均=round(df.o.mean(),1),模擬平均=round(df.s.mean(),1)))
Y=pd.DataFrame(yy); print(Y.pivot(index='年',columns='測站',values='實測平均')); Y.to_csv('E9_逐年.csv',index=False,encoding='utf-8-sig')
O.loc[P].to_pickle('obs4.pkl'); sim.loc[P].to_pickle('sim4.pkl')
