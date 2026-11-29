"""用率定後的參數重跑 511 組（最近站法；只跑 383 個不同結果，重複組直接複製）。
輸出結構與原實驗相同（WORK/flow、WORK/allcha、WORK/summary.csv），之後可直接套 analyze_full.py、redesign_check.py。
用法：python3 e15_rerun.py <WORK目錄> <best_params.json> [masks（逗號分隔，可省略＝全部）]
"""
import sys, os, json, shutil, csv, time
WORK, PJ = sys.argv[1], sys.argv[2]
only = [int(x) for x in sys.argv[3].split(',')] if len(sys.argv) > 3 else None
os.environ['BEINAN_WORK'] = WORK
os.environ['BEINAN_ROOT'] = '/home/claude/exp/root'
os.environ['SWATPLUS_EXE'] = '/home/claude/exp/bin/swatplus-61.0.2-ifx-lin_x86_64-Rel'
sys.path.insert(0, '/home/claude/e15/code'); import e15_lib as L
best = json.load(open(PJ))                       # {"cn2":..,"esco":..,...}（7 個；epco 用原值）
x = [best.get(p[0], p[4]) for p in L.PARAMS]
M = f'{WORK}/master'
if not os.path.exists(f'{M}/calibration.cal'):
    os.makedirs(WORK, exist_ok=True)
    shutil.copytree('/home/claude/exp/v2', M)
    shutil.copy('/home/claude/exp/root/scripts/config/print.prt', f'{M}/print.prt')
    cio = open(f'{M}/file.cio').read().replace('cal_parms.cal     null ', 'cal_parms.cal     calibration.cal ')
    assert 'calibration.cal' in cio; open(f'{M}/file.cio', 'w').write(cio)
    L.write_cal(M, x)
sys.path.insert(0, '/home/claude/exp/root/scripts')
import run_combos as R
from multiprocessing import Pool
tab = list(csv.DictReader(open('/home/claude/exp/cloud_pkg/v2/RawData/results/01_組合對照表_511組.csv', encoding='utf-8-sig')))
dup = {int(r['mask']): int(r['最近站法_結果與此組完全相同'][1:]) for r in tab if r['最近站法_結果與此組完全相同']}
masks = [int(r['mask']) for r in tab if int(r['mask']) not in dup]
if only:
    sel = [m for m in masks if m in only]
    masks = sel + [dup[m] for m in only if m in dup and dup[m] not in sel]
masks = sorted(set(masks), key=lambda m: (-bin(m).count('1'), m))
for d in ('flow', 'allcha'): os.makedirs(f'{WORK}/{d}', exist_ok=True)
os.makedirs(f'{WORK}/runs', exist_ok=True)
fields = ['mask', 'k', 'stations', 'ok', 'runtime_s', 'precip_aa_mm', 'wateryld_aa_mm', 'et_aa_mm', 'n_days', 'gridpts_per_gauge']
summ = f'{WORK}/summary.csv'; new = not os.path.exists(summ)
rows = {}
with open(summ, 'a', newline='') as f, Pool(2) as pool:
    w = csv.DictWriter(f, fieldnames=fields)
    if new: w.writeheader()
    for r in pool.imap_unordered(R.run, masks):
        if r:
            w.writerow(r); f.flush(); rows[r['mask']] = r
            print(time.strftime('%H:%M:%S'), r['mask'], r['k'], r['ok'], r['runtime_s'], flush=True)
# 重複組：複製結果
import pandas as pd
S = pd.read_csv(summ).drop_duplicates('mask', keep='last').set_index('mask')
G = R.GNAMES
with open(summ, 'a', newline='') as f:
    w = csv.DictWriter(f, fieldnames=fields)
    for m, src in sorted(dup.items()):
        if only and m not in only: continue
        if m in S.index or src not in S.index: continue
        for a, b in ((f'flow/m{src:03d}.csv', f'flow/m{m:03d}.csv'), (f'allcha/m{src:03d}.npz', f'allcha/m{m:03d}.npz')):
            shutil.copy(f'{WORK}/{a}', f'{WORK}/{b}')
        keep = [g for i, g in enumerate(G) if m >> i & 1]
        r = S.loc[src].to_dict(); r.update(mask=m, k=len(keep), stations='+'.join(g[:-4] for g in keep), gridpts_per_gauge='copied_from_m%03d' % src)
        w.writerow({k: r[k] for k in fields})
print('rerun done', time.strftime('%H:%M:%S'))
