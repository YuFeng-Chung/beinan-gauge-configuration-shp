"""老師 2026-11-19 第二類：基準模型的完整水平衡輸出，以及 PLAPS=3.5 對照（其他設定與 v2 基準完全相同）。
  base_wb  ：9 站基準（最近站、PLAPS=0），basin_wb 改成逐日／逐月／逐年／全期平均都輸出
  plaps35  ：同上，只把 parameters.bsn 的 plaps 改成 3.5（SWAT+ Editor 的預設值，也是修正前的設定）
輸出：work/v2_extra/<case>/{cha_all.npz, cha001.csv, basin_wb_day/mon/yr/aa.txt, hru_wb_aa.txt, run.log}
"""
import os, re, sys, shutil, subprocess, numpy as np, pandas as pd
EXP = '/home/claude/exp'; MASTER = f'{EXP}/work/master'; OUT = f'{EXP}/work/v2_extra'
EXE = os.environ.get('SWATPLUS_EXE', f'{EXP}/bin/swatplus-61.0.2-ifx-lin_x86_64-Rel')


def set_print(d):
    L = open(f'{d}/print.prt').read().split('\n')
    for i, l in enumerate(L):
        p = l.split()
        if p and p[0] == 'basin_wb':
            L[i] = re.sub(r'(basin_wb\s+)n(\s+)n', r'\1y\2y', l)
    open(f'{d}/print.prt', 'w', newline='\n').write('\n'.join(L))


def set_plaps(d, v):
    L = open(f'{d}/parameters.bsn').read().split('\n'); h = L[1].split()
    toks = list(re.finditer(r'\S+', L[2])); t = toks[h.index('plaps')]
    new = f'{v:.5f}'.rjust(t.end() - t.start())
    L[2] = L[2][:t.start()] + new + L[2][t.end():]
    open(f'{d}/parameters.bsn', 'w', newline='\n').write('\n'.join(L))


def run(case):
    d = f'{OUT}/{case}'
    if os.path.exists(d): shutil.rmtree(d)
    shutil.copytree(MASTER, d); set_print(d)
    if case == 'plaps35': set_plaps(d, 3.5)
    with open(f'{d}/run.log', 'w') as log:
        subprocess.run([EXE], cwd=d, stdout=log, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL)
    assert 'Execution successfully completed' in open(f'{d}/run.log').read(), case
    data, dates = {}, []
    with open(f'{d}/channel_sd_day.txt') as f:
        for k, line in enumerate(f):
            if k < 3: continue
            p = line.split()
            if p[6] == 'cha001': dates.append(f'{int(p[3]):04d}-{int(p[1]):02d}-{int(p[2]):02d}')
            data.setdefault(p[6], []).append(float(p[47]))
    names = sorted(data)
    np.savez_compressed(f'{d}/cha_all.npz', flow=np.array([data[n] for n in names], dtype=np.float32), channels=np.array(names), dates=np.array(dates))
    pd.DataFrame({'date': dates, 'flo_out_cms': data['cha001']}).to_csv(f'{d}/cha001.csv', index=False)
    keep = {'basin_wb_day.txt', 'basin_wb_mon.txt', 'basin_wb_yr.txt', 'basin_wb_aa.txt', 'hru_wb_aa.txt', 'run.log', 'cha_all.npz', 'cha001.csv',
            'parameters.bsn', 'print.prt'}
    for fn in os.listdir(d):
        if fn not in keep:
            p = f'{d}/{fn}'; shutil.rmtree(p) if os.path.isdir(p) else os.remove(p)
    print(case, 'ok')


if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    for c in sys.argv[1:] or ['base_wb', 'plaps35']: run(c)
