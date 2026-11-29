import sys; sys.path.insert(0,'/home/claude/exp')
from energy import *
import statsmodels.formula.api as smf, statsmodels.api as sm, json
grp=lambda m: ('兩站都在' if (m>>6&1 and m>>7&1) else '缺向陽' if m>>6&1 else '缺霧鹿' if m>>7&1 else '兩站都缺')
def q80(x): return np.percentile(x,20)
def world_table(world):
    b,dates=load(world,511); S=design(b); Qb=siteQ(b,S); Eb=energy(Qb,S).sum()
    rows=[]
    for f in sorted(glob.glob(f"/home/claude/exp/out_{world}/m*.npz")):
        m=int(os.path.basename(f)[1:4])
        if m==511: continue
        fl,_=load(world,m); Q=siteQ(fl,S)
        rows.append(dict(mask=m,grp=grp(m),k=bin(m).count('1'),
            能量偏差=100*(energy(Q,S).sum()/Eb-1),
            PBIAS=100*(fl['cha001'].sum()/b['cha001'].sum()-1),
            Q80誤差=100*(q80(fl['cha001'])/q80(b['cha001'])-1)))
    return pd.DataFrame(rows),S,b
def anova(T,col):
    T=T.assign(y=T[col].abs()); m=smf.ols('y~C(k)+C(grp)',T).fit(); t=sm.stats.anova_lm(m,typ=2); r=t.loc['Residual','sum_sq']
    return dict(R2_站數=smf.ols('y~C(k)',T).fit().rsquared,R2_配置=smf.ols('y~C(grp)',T).fit().rsquared,
                偏eta2_站數=t.loc['C(k)','sum_sq']/(t.loc['C(k)','sum_sq']+r),偏eta2_配置=t.loc['C(grp)','sum_sq']/(t.loc['C(grp)','sum_sq']+r),p_站數=t.loc['C(k)','PR(>F)'])
out={}
To,So,bo=world_table('orig'); Tt,St_,bt=world_table('tread')
# 驗證：原世界我的計算 vs 學生 02 表
U="/mnt/user-data/uploads/1-2測站不足/RawData/RawData(claude整理)/results/02_全部組合_三層指標_最近站.csv"
d=pd.read_csv(U).set_index('mask'); v=To.set_index('mask').join(d[['總發電量偏差_pct','對基準_PBIAS']])
out['驗證_能量最大差']=float((v['能量偏差']-v['總發電量偏差_pct']).abs().max()); out['驗證_PBIAS最大差']=float((v['PBIAS']-v['對基準_PBIAS']).abs().max())
print("驗證（原基準，我的計算 vs 學生）：能量偏差最大差",round(out['驗證_能量最大差'],4),"；PBIAS 最大差",round(out['驗證_PBIAS最大差'],4))
M=To.merge(Tt,on=['mask','grp','k'],suffixes=('_原基準','_TReAD基準'))
M.to_csv('E10_兩基準.csv',index=False,encoding='utf-8-sig')
med=M.groupby('grp')[['能量偏差_原基準','能量偏差_TReAD基準','Q80誤差_原基準','Q80誤差_TReAD基準','PBIAS_原基準','PBIAS_TReAD基準']].median().round(1)
print(med); med.to_csv('E10_四組中位數.csv',encoding='utf-8-sig')
A=pd.DataFrame({'原基準':anova(To,'能量偏差'),'TReAD基準':anova(Tt,'能量偏差')}).T.round(4); print(A); A.to_csv('E10_ANOVA.csv',encoding='utf-8-sig')
out['r_兩基準能量偏差']=float(np.corrcoef(M['能量偏差_原基準'],M['能量偏差_TReAD基準'])[0,1]); print("兩基準能量偏差相關 r",round(out['r_兩基準能量偏差'],3))
out['TReAD基準_台東大橋平均流量']=float(bt['cha001'].mean()); out['原基準_台東大橋平均流量']=float(bo['cha001'].mean())
# E11（原基準）
b=bo; S=So; Qb=siteQ(b,S); dates=pd.to_datetime(np.load('/home/claude/exp/out_orig/m511.npz')['dates'])
wet=(dates.month>=5)&(dates.month<=10)
V={'完整規則':('qres','cap','off'),'不扣保留流量':('cap','off'),'不設上限':('qres','off'),'不停機':('qres','cap'),'純水力（Q×H）':()}
Eb={k:energy(Qb,S,r) for k,r in V.items()}
rows=[]
for f in sorted(glob.glob("/home/claude/exp/out_orig/m*.npz")):
    m=int(os.path.basename(f)[1:4])
    if m==511: continue
    fl,_=load('orig',m); Q=siteQ(fl,S); r=dict(mask=m,grp=grp(m))
    for k,rr in V.items(): r[k]=100*(energy(Q,S,rr).sum()/Eb[k].sum()-1)
    e=energy(Q,S); 
    r['豐水期能量']=100*(e[:,wet].sum()/Eb['完整規則'][:,wet].sum()-1); r['枯水期能量']=100*(e[:,~wet].sum()/Eb['完整規則'][:,~wet].sum()-1)
    hq=(Q*S['水頭_m'].values[:,None]); hb=(Qb*S['水頭_m'].values[:,None])
    r['豐水期流量']=100*(hq[:,wet].sum()/hb[:,wet].sum()-1); r['枯水期流量']=100*(hq[:,~wet].sum()/hb[:,~wet].sum()-1)
    # 停機天數變化（場址平均）
    off=lambda QQ:(np.minimum(S.Qd.values[:,None],np.maximum(0,QQ-S.Qres.values[:,None]))<(S.mf.values[:,None]*S.Qd.values[:,None])).sum(1).mean()/YEARS
    r['停機天數變化']=off(Q)-off(Qb); rows.append(r)
K=pd.DataFrame(rows); K.to_csv('E11_機制.csv',index=False,encoding='utf-8-sig')
km=K.groupby('grp').median(numeric_only=True).drop(columns='mask').round(1); print(km.T); km.to_csv('E11_四組中位數.csv',encoding='utf-8-sig')
json.dump(out,open('E10_E11_summary.json','w'),ensure_ascii=False,indent=1)
