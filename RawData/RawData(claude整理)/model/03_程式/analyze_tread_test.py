"""分析 run_tread_test.py 的三個情境，加上四種分配法的 9 站基準（m511），對照台東大橋實測。
輸出：work/tread_test/{wb_yearly.csv, obs_compare.csv}
"""
import numpy as np, pandas as pd

EXP = '/home/claude/exp'; D = f'{EXP}/work/tread_test'
AREA_KM2 = 1574.08                      # 模型 HRU 面積（到 cha001）
OBS = '/mnt/user-data/uploads/01_論文研究_卑南溪SWAT/流量雨量氣象資料/TaitungBr_2015-2023_cleaned.csv'
T0, T1 = '2017-01-01', '2023-07-01'


def wb_yr(case):
    L = open(f'{D}/{case}/basin_wb_yr.txt').read().split('\n')
    h = L[1].split(); rows = [l.split() for l in L[3:] if l.strip()]
    df = pd.DataFrame(rows, columns=h[:len(rows[0])])
    out = df[['yr', 'precip', 'surq_gen', 'latq', 'wateryld', 'perc', 'et', 'ecanopy', 'eplant', 'esoil', 'pet']].astype(float)
    out['yr'] = out.yr.astype(int); out.insert(0, 'case', case)
    return out


def flow_series(path_npz):
    z = np.load(path_npz); ch = list(z['channels'])
    return pd.Series(z['flow'][ch.index('cha001')].astype(float), index=pd.to_datetime(z['dates']))


def to_mm(q_cms_series):   # 年逕流深 mm
    return q_cms_series * 86400 / (AREA_KM2 * 1e6) * 1000


obs = pd.read_csv(OBS, encoding='utf-8-sig')
obs['Date'] = pd.to_datetime(obs['Date'], format='%d/%m/%Y')
obs = obs.set_index('Date')['Value'].astype(float)
obs = obs[(obs >= 0)]
obs = obs[(obs.index >= T0) & (obs.index < T1)]

# 1A 水平衡（逐年）
wb = pd.concat([wb_yr(c) for c in ['base', 'shangli_tread', 'all_tread']])
rows = []
for c in ['base', 'shangli_tread', 'all_tread']:
    q = flow_series(f'{D}/{c}/cha_all.npz')
    for y in range(2017, 2023):
        qq = q[q.index.year == y]; oo = obs[obs.index.year == y]
        rows.append(dict(case=c, yr=y, Qsim_mm=to_mm(qq).sum(), Qobs_mm=to_mm(oo).mean() * 365 if len(oo) > 300 else np.nan,
                         obs_days=len(oo)))
wb = wb.merge(pd.DataFrame(rows), on=['case', 'yr'], how='left')
wb['resid_P_ET_Q'] = wb.precip - wb.et - wb.Qsim_mm
wb['Qsim_over_P'] = wb.Qsim_mm / wb.precip
wb['Qobs_over_P'] = wb.Qobs_mm / wb.precip
wb.round(1).to_csv(f'{D}/wb_yearly.csv', index=False)

# 1B 對照實測
def metrics(sim, name, src):
    s = sim[(sim.index >= T0) & (sim.index < T1)]
    j = pd.concat([s.rename('s'), obs.rename('o')], axis=1).dropna()
    o, s2 = j.o.values, j.s.values
    nse = 1 - ((s2 - o) ** 2).sum() / ((o - o.mean()) ** 2).sum()
    r = np.corrcoef(s2, o)[0, 1]; a = s2.std() / o.std(); b = s2.mean() / o.mean()
    kge = 1 - np.sqrt((r - 1) ** 2 + (a - 1) ** 2 + (b - 1) ** 2)
    return dict(case=name, source=src, n_days=len(j), sim_mean=s2.mean(), obs_mean=o.mean(),
                PBIAS=(s2.sum() - o.sum()) / o.sum() * 100, NSE=nse, KGE=kge, r=r,
                Q80_sim=np.percentile(s2, 20), Q80_obs=np.percentile(o, 20),
                Q90_sim=np.percentile(s2, 10), Q90_obs=np.percentile(o, 10))

res = [metrics(flow_series(f'{D}/{c}/cha_all.npz'), c, '本次') for c in ['base', 'shangli_tread', 'all_tread']]
for t, p in [('idw', 'interp_idw'), ('ok', 'interp_ok'), ('cai', 'interp_cai'), ('cai_iso', 'interp_cai_iso')]:
    res.append(metrics(flow_series(f'{EXP}/work/{p}/allcha/m511.npz'), f'{t}_m511', '既有 9 站基準'))
oc = pd.DataFrame(res)
pp = {r.case: r.precip for r in wb.groupby('case').precip.mean().reset_index().itertuples()}
oc.round(3).to_csv(f'{D}/obs_compare.csv', index=False)
pd.set_option('display.width', 250)
print(wb[['case', 'yr', 'precip', 'et', 'pet', 'wateryld', 'perc', 'Qsim_mm', 'Qobs_mm', 'resid_P_ET_Q', 'Qobs_over_P']].round(0).to_string(index=False))
print('\n2017-2022 mean'); print(wb.groupby('case')[['precip', 'et', 'pet', 'Qsim_mm', 'Qobs_mm', 'resid_P_ET_Q']].mean().round(0))
print(); print(oc.round(3).to_string(index=False))
