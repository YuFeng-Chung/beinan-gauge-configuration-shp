"""從各條 DDS 鏈挑最佳參數，跑全期（到 2023-07-01）算率定期／驗證期／全期指標。
用法：python3 e15_best.py <out_json> <evals.csv> [<evals.csv> ...]  [--wsta path]
"""
import sys, json, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
sys.path.insert(0, '/home/claude/e15/code'); import e15_lib as L
args = sys.argv[1:]; wsta = None
if '--wsta' in args: i = args.index('--wsta'); wsta = args[i + 1]; args = args[:i] + args[i + 2:]
out, files = args[0], args[1:]
P7 = [p[0] for p in L.PARAMS if p[0] != 'epco']
best = None; chains = []
for f in files:
    d = pd.read_csv(f); r = d.loc[d.obj.idxmax()]
    chains.append(dict(file=f, n=len(d), best_obj=float(r.obj), **{k: float(r[k]) for k in P7}))
    if best is None or r.obj > best['obj']: best = dict(obj=float(r.obj), **{k: float(r[k]) for k in P7}, src=f)
d = '/home/claude/e15/runs/best_full'; L.make_dir(d, end_year=2023, weather_sta=wsta)
x = [best.get(p[0], p[4]) for p in L.PARAMS]; L.write_cal(d, x); q = L.run(d)
x0 = [p[4] for p in L.PARAMS]; L.write_cal(d, x0); q0 = L.run(d)
o = L.load_obs()
def m(s, a, b):
    j = pd.concat([s, o], axis=1, keys=['s', 'o']).loc[a:b].dropna(); s_, o_ = j.s.values, j.o.values
    eps = 0.01 * o_.mean(); k = L.kge(s_, o_); ki = L.kge(1 / (s_ + eps), 1 / (o_ + eps))
    return dict(n=len(o_), obj=(k + ki) / 2, KGE=k, KGEinv=ki, NSE=1 - ((s_ - o_) ** 2).sum() / ((o_ - o_.mean()) ** 2).sum(),
                PBIAS=(s_.sum() / o_.sum() - 1) * 100, Q80_sim=np.percentile(s_, 20), Q80_obs=np.percentile(o_, 20),
                Q90_sim=np.percentile(s_, 10), Q90_obs=np.percentile(o_, 10), mean_sim=s_.mean(), mean_obs=o_.mean())
res = dict(best=best, chains=chains, metrics={})
for lab, a, b in [('率定期2017-2020', '2017-01-01', '2020-12-31'), ('驗證期2021-2023.07', '2021-01-01', '2023-07-01'), ('全期', '2017-01-01', '2023-07-01')]:
    res['metrics'][lab] = {'未率定': {k: round(float(v), 4) for k, v in m(q0, a, b).items()}, '率定': {k: round(float(v), 4) for k, v in m(q, a, b).items()}}
yr = {}
for y in range(2017, 2024):
    j = pd.concat([o, q0, q], axis=1, keys=['o', 'u', 'c']).loc[str(y)].dropna()   # 只用三者都有值的日子（2023 只到 7/1）
    yr[y] = dict(n=len(j), 實測=round(float(j.o.mean()), 2), 未率定=round(float(j.u.mean()), 2), 率定=round(float(j.c.mean()), 2))
res['逐年平均流量_cms'] = yr
json.dump(res, open(out, 'w'), ensure_ascii=False, indent=1)
json.dump({k: best[k] for k in P7}, open(out.replace('.json', '_params.json'), 'w'), indent=1)
print(json.dumps(res, ensure_ascii=False, indent=1))
