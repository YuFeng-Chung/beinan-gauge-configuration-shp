"""E15/E16 率定（DDS，spotpy）。
目標函數：(KGE(Q) + KGE(1/(Q+eps)))/2，eps＝率定期實測平均的 1%（Garcia et al., 2017；Santos et al., 2018）。
率定期 2017-01-01～2020-12-31（暖機 2015–2016），實測 −99 當缺值。可選擇排除 2019。
參數 7 個（epco 經測試在本模型無作用，不納入）。
用法：python3 e15_calibrate.py <tag> <seed> <reps> <drop2019 0/1> <start default/random> [weather-sta.cli 路徑]
"""
import sys, os, time, json, numpy as np, pandas as pd, spotpy, warnings
warnings.filterwarnings('ignore')
import e15_lib as L

PARAMS7 = [p for p in L.PARAMS if p[0] != 'epco']
tag, seed, reps, drop19, start = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4] == '1', sys.argv[5]
wsta = sys.argv[6] if len(sys.argv) > 6 else None
np.random.seed(seed)
OUT = f'/home/claude/e15/out/{tag}'; os.makedirs(OUT, exist_ok=True)
RUN = f'/home/claude/e15/runs/{tag}'
L.make_dir(RUN, end_year=2020, weather_sta=wsta)
obs_all = L.load_obs()
OBS = obs_all['2017-01-01':'2020-12-31']
mask = OBS.notna().values.copy()
if drop19: mask &= (OBS.index.year != 2019)
o = OBS.values[mask]
EPS = 0.01 * o.mean()

def kge(s, ob):
    r = np.corrcoef(s, ob)[0, 1]; a = s.std() / ob.std(); b = s.mean() / ob.mean()
    return 1 - np.sqrt((r - 1) ** 2 + (a - 1) ** 2 + (b - 1) ** 2), r, a, b

def full_x(x7):          # 補回 epco 原值，給 write_cal 用
    d = dict(zip([p[0] for p in PARAMS7], x7)); return [d.get(p[0], p[4]) for p in L.PARAMS]

log = open(f'{OUT}/evals.csv', 'a')
if os.path.getsize(f'{OUT}/evals.csv') == 0:
    log.write('i,time_s,' + ','.join(p[0] for p in PARAMS7) + ',obj,KGE,KGEinv,kge_r,kge_a,kge_b,NSE,PBIAS,Q80_s,Q80_o,Q90_s,Q90_o\n')
state = {'i': 0}

class Setup:
    def __init__(self):
        self.params = [spotpy.parameter.Uniform(n, lo, hi, optguess=g, minbound=lo, maxbound=hi) for n, t, lo, hi, g in PARAMS7]   # 11/21 19:05 起明確指定邊界（之前由 SPOTPY 抽樣 1,000 次估邊界，與設定差 <0.1%）
    def parameters(self): return spotpy.parameter.generate(self.params)
    def simulation(self, x):
        t0 = time.time(); L.write_cal(RUN, full_x(list(x)))
        q = L.run(RUN).reindex(OBS.index)
        self._t = time.time() - t0; self._x = list(x)
        return list(q.values)
    def evaluation(self): return list(OBS.values)
    def objectivefunction(self, simulation, evaluation, params=None):
        s = np.asarray(simulation)[mask]
        k, r, a, b = kge(s, o); ki, *_ = kge(1 / (s + EPS), 1 / (o + EPS))
        f = (k + ki) / 2
        nse = 1 - ((s - o) ** 2).sum() / ((o - o.mean()) ** 2).sum()
        state['i'] += 1
        log.write(f"{state['i']},{self._t:.1f}," + ','.join(f'{v:.6g}' for v in self._x) +
                  f",{f:.5f},{k:.5f},{ki:.5f},{r:.4f},{a:.4f},{b:.4f},{nse:.4f},{(s.sum()/o.sum()-1)*100:.3f},"
                  f"{np.percentile(s,20):.3f},{np.percentile(o,20):.3f},{np.percentile(s,10):.3f},{np.percentile(o,10):.3f}\n")
        log.flush()
        return f

if __name__ == '__main__':
    json.dump(dict(tag=tag, seed=seed, reps=reps, drop2019=drop19, start=start, eps=EPS, n_days=int(mask.sum()),
                   params=[list(p) for p in PARAMS7], weather_sta=wsta), open(f'{OUT}/config.json', 'w'), ensure_ascii=False, indent=1)
    sampler = spotpy.algorithms.dds(Setup(), dbname=f'{OUT}/spotpy', dbformat='csv', save_sim=False)
    x0 = np.array([p[4] for p in PARAMS7]) if start == 'default' else np.array([])
    sampler.sample(reps, x_initial=x0)
    print('done', tag)
