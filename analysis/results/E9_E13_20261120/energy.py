import numpy as np, pandas as pd, glob, os
U="/mnt/user-data/uploads/1-2測站不足/RawData/RawData(claude整理)"
ST=pd.read_csv(f"{U}/results/04_候選場址79個_屬性表.csv")
ETA=0.7; YEARS=2373/365.25
def turbine(h,qd):
    if h<2 or qd<0.1: return None,None
    if h>=50 and qd<=3: return 'Pelton',0.20
    if h<=40 and qd>=5: return 'Kaplan',0.20
    if 5<=h<=200: return 'Cross-flow',1/6
    if h>200: return 'Francis',0.50
    return 'Kaplan',0.20
def load(world,mask):
    z=np.load(f"/home/claude/exp/out_{world}/m{mask:03d}.npz"); ch=list(z['channels'])
    return {c:z['flow'][i].astype(float) for i,c in enumerate(ch)}, pd.to_datetime(z['dates'])
def design(base):
    S=ST[['channel','水頭_m']].copy()
    Q=np.array([base[c] for c in S.channel])
    S['Qd']=np.percentile(Q,70,axis=1); S['Qres']=np.percentile(Q,5,axis=1)
    tm=[turbine(h,q) for h,q in zip(S['水頭_m'],S['Qd'])]; S['mf']=[t[1] if t[0] else np.nan for t in tm]
    S=S[S.mf.notna()&(S.Qd>S.Qres)].reset_index(drop=True); return S
def energy(Q,S,rules=('qres','cap','off')):
    qd=S.Qd.values[:,None]; qres=S.Qres.values[:,None] if 'qres' in rules else 0
    q=np.maximum(0,Q-qres)
    if 'cap' in rules: q=np.minimum(qd,q)
    if 'off' in rules: q=np.where(q<(S.mf.values[:,None]*qd),0,q)
    return 1000*9.81*ETA*q*S['水頭_m'].values[:,None]/1000*24/YEARS/1000   # MWh 逐日貢獻（加總=年發電量）
def siteQ(f,S): return np.array([f[c] for c in S.channel])
