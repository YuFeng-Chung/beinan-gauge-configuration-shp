"""E15/E16 率定工具：建立執行目錄、寫 calibration.cal、跑 SWAT+、讀 cha001、算目標函數。"""
import os, shutil, subprocess, numpy as np, pandas as pd
EXE = '/home/claude/exp/bin/swatplus-61.0.2-ifx-lin_x86_64-Rel'
V2 = '/home/claude/exp/v2'
OBS = '/mnt/user-data/uploads/01_論文研究_卑南溪SWAT/流量雨量氣象資料/TaitungBr_2015-2023_cleaned.csv'
TEMPLATE = '/home/claude/e15/t1'          # print.prt 精簡、object.prt 只印 cha001（已驗證 m3/d ÷86400＝channel_sd flo_out）
SHALLOW_AQU = list(range(1, 30))          # 29 個淺層含水層；第 30 個是深層含水層，不動

# 名稱, 改法, 下限, 上限, 原值（cal_parms.cal 的 abs_min/abs_max 內）
PARAMS = [
    ('cn2',      'pctchg', -20.0, 20.0, 0.0),
    ('esco',     'absval',  0.01, 1.00, 0.95),
    ('epco',     'absval',  0.01, 1.00, 0.50),
    ('awc',      'pctchg', -50.0, 50.0, 0.0),
    ('alpha',    'absval',  0.001, 1.00, 0.05),
    ('flo_min',  'absval',  0.0, 10.0, 3.0),
    ('revap_co', 'absval',  0.02, 0.20, 0.02),
    ('surlag',   'absval',  0.05, 24.0, 4.0),
]
AQU = {'alpha', 'flo_min', 'revap_co'}

def load_obs():
    o = pd.read_csv(OBS); o.columns = ['date', 'q']
    o['date'] = pd.to_datetime(o['date'], dayfirst=True)
    s = o.set_index('date')['q']
    return s.where(s >= 0)                   # −99 → NaN

def make_dir(d, end_year=2020, weather_sta=None):
    if os.path.exists(d): shutil.rmtree(d)
    shutil.copytree(TEMPLATE, d, ignore=shutil.ignore_patterns('*.out', '*.txt', '*.csv'))
    for f in os.listdir(TEMPLATE):            # 補回輸入用的 .txt（如有）
        pass
    end_day = 366 if end_year % 4 == 0 else 365
    if end_year == 2023: end_day = 182
    open(f'{d}/time.sim', 'w').write('time.sim: e15\nday_start  yrc_start   day_end   yrc_end      step  \n'
                                     f'       0      2015       {end_day}      {end_year}         0  \n')
    cio = open(f'{d}/file.cio').read().replace('cal_parms.cal     null ', 'cal_parms.cal     calibration.cal ')
    open(f'{d}/file.cio', 'w').write(cio)
    if weather_sta: shutil.copy(weather_sta, f'{d}/weather-sta.cli')

def write_cal(d, x):
    lines = []
    for (name, typ, lo, hi, _), v in zip(PARAMS, x):
        objs = SHALLOW_AQU if name in AQU else []
        lines.append(f'{name:<15}{typ:<10}{v:>16.6f}       0     0      0      0      0      0      0  {len(objs):>4}  ' + ' '.join(str(i) for i in objs))
    open(f'{d}/calibration.cal', 'w').write('calibration.cal: e15\n' + f'{len(lines)}\n' +
        'NAME           CHG_TYPE                  VAL   CONDS  LYR1   LYR2  YEAR1  YEAR2   DAY1   DAY2  OBJ_TOT\n' + '\n'.join(lines) + '\n')

def run(d):
    for f in os.listdir(d):
        if f.endswith('.out') or f.endswith('_day.txt') or f.endswith('_yr.txt') or f.endswith('_aa.txt'): os.remove(f'{d}/{f}')
    r = subprocess.run([EXE], cwd=d, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, text=True)
    if 'Execution successfully completed' not in r.stdout:
        raise RuntimeError(r.stdout[-500:])
    o = pd.read_csv(f'{d}/cha001_tot.out', sep=r'\s+', skiprows=1, header=None, usecols=[1, 2, 3, 6])
    o.columns = ['mon', 'day', 'yr', 'flo']
    o.index = pd.to_datetime(dict(year=o.yr, month=o.mon, day=o.day))
    return o.flo / 86400.0

def kge(s, o):
    r = np.corrcoef(s, o)[0, 1]; a = s.std() / o.std(); b = s.mean() / o.mean()
    return 1 - np.sqrt((r - 1) ** 2 + (a - 1) ** 2 + (b - 1) ** 2)

def metrics(sim, obs, start, end, drop_years=()):
    j = pd.concat([sim, obs], axis=1, keys=['s', 'o']).loc[start:end].dropna()
    if drop_years: j = j[~j.index.year.isin(drop_years)]
    s, o = j.s.values, j.o.values
    eps = 0.01 * o.mean()                      # log 轉換常數：實測平均的 1%（Pushpalatha et al., 2012 建議）
    k, kl = kge(s, o), kge(np.log(s + eps), np.log(o + eps))
    nse = 1 - ((s - o) ** 2).sum() / ((o - o.mean()) ** 2).sum()
    return dict(n=len(o), obj=(k + kl) / 2, KGE=k, KGElog=kl, NSE=nse, PBIAS=(s.sum() / o.sum() - 1) * 100,
                Q80_s=np.percentile(s, 20), Q80_o=np.percentile(o, 20), Q90_s=np.percentile(s, 10), Q90_o=np.percentile(o, 10))
