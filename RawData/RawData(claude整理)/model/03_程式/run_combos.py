"""文章一：雨量站減量排列組合實驗
對 9 個雨量站的所有非空子集合（511 組）各跑一次 SWAT+，
每個 TReAD 格點站的雨量改由「保留站中最近的一站」提供（與 SWAT+ Editor 相同：經緯度直接算歐氏距離）。
其他氣象輸入、土壤、土地利用、參數全部固定。
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import *
import csv, os, shutil, subprocess, sys, time, itertools
from multiprocessing import Pool

MASTER = pstr(globals()['MASTER'])     # WORK/master（setup_work.py --master 建立）
EXE = SWAT_EXE                      # 環境變數 SWATPLUS_EXE；Linux 雲端用的是 swatplus-61.0.2-ifx-lin_x86_64-Rel
RES = pstr(WORK)                       # flow/、allcha/、summary.csv 都寫在 WORK
UP = pstr(ROOT)
assert os.path.exists(os.path.join(MASTER, 'weather-sta.cli')), f'找不到 {MASTER}：請先執行 python setup_work.py --master'

gauges = [r for r in csv.DictReader(open(f'{UP}/gauges.csv'))]
GNAMES = [g['file'] for g in gauges]          # 固定順序：bit i 對應 GNAMES[i]
GXY = {g['file']: (float(g['lat']), float(g['lon'])) for g in gauges}
stations = [r for r in csv.DictReader(open(f'{UP}/stations.csv'))]
SXY = {s['name']: (float(s['lat']), float(s['lon'])) for s in stations}
WSTA_LINES = open(f'{MASTER}/weather-sta.cli').read().split('\n')


def nearest(name, keep):
    la, lo = SXY[name]
    return min(keep, key=lambda g: (GXY[g][0] - la) ** 2 + (GXY[g][1] - lo) ** 2)


def write_wsta(path, keep):
    import re
    out = WSTA_LINES[:2]
    for line in WSTA_LINES[2:]:
        toks = list(re.finditer(r'\S+', line))
        if len(toks) < 3:
            out.append(line); continue
        t = toks[2]                                  # 第 3 欄 = pcp
        prev_end = toks[1].end()
        w = t.end() - prev_end
        line = line[:prev_end] + nearest(toks[0].group(), keep).rjust(w) + line[t.end():]
        out.append(line)
    with open(path, 'w', newline='\n') as f:
        f.write('\n'.join(out))


def _force_rm(func, path, exc):
    import stat
    os.chmod(path, stat.S_IWRITE); func(path)


def _rmtree(d):
    if os.path.exists(d):
        shutil.rmtree(d, onerror=_force_rm)


def run(mask):
    keep = [g for i, g in enumerate(GNAMES) if mask >> i & 1]
    tag = f'm{mask:03d}'
    flow_file = f'{RES}/flow/{tag}.csv'
    if os.path.exists(flow_file):
        return None
    d = os.path.join(pstr(RUNS), tag)
    _rmtree(d)
    try:                                            # 同一磁碟用硬連結（快、不佔空間），不行就複製
        shutil.copytree(MASTER, d, copy_function=os.link)
    except OSError:
        _rmtree(d); shutil.copytree(MASTER, d)
    os.unlink(f'{d}/weather-sta.cli')              # 解除硬連結，避免改到母本
    write_wsta(f'{d}/weather-sta.cli', keep)
    t0 = time.time()
    with open(f'{d}/run.log', 'w') as log:
        subprocess.run([EXE], cwd=d, stdout=log, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL)  # 防止 Windows 版跑完等待按鍵
    dt = time.time() - t0
    ok = 'Execution successfully completed' in open(f'{d}/run.log').read()
    rows = []
    if ok:
        import numpy as np
        dates=[]; data={}
        with open(f'{d}/channel_sd_day.txt') as f:
            for k, line in enumerate(f):
                if k < 3: continue
                p = line.split()
                if p[6] == 'cha001':
                    dates.append(f'{int(p[3]):04d}-{int(p[1]):02d}-{int(p[2]):02d}')
                    rows.append(f'{dates[-1]},{float(p[47])}')
                data.setdefault(p[6], []).append(float(p[47]))
        names = sorted(data)
        np.savez_compressed(f'{RES}/allcha/{tag}.npz', flow=np.array([data[n] for n in names], dtype=np.float32),
                            channels=np.array(names), dates=np.array(dates))
        wb = open(f'{d}/basin_wb_aa.txt').read().split('\n')
        h = wb[1].split(); v = wb[3].split()
        pcp, wyld, et = v[h.index('precip')], v[h.index('wateryld')], v[h.index('et')]
        tmp = flow_file + '.tmp'
        with open(tmp, 'w') as f:
            f.write('date,flo_out_cms\n' + '\n'.join(rows) + '\n')
        os.replace(tmp, flow_file)
    else:
        pcp = wyld = et = ''
    # 記錄每個格點站被指派到哪一站
    assign = {s['name']: nearest(s['name'], keep) for s in stations}
    cnt = {g: sum(1 for v in assign.values() if v == g) for g in keep}
    _rmtree(d)
    return dict(mask=mask, k=len(keep), stations='+'.join(g[:-4] for g in keep), ok=ok,
                runtime_s=round(dt, 1), precip_aa_mm=pcp, wateryld_aa_mm=wyld, et_aa_mm=et,
                n_days=len(rows), gridpts_per_gauge=';'.join(f'{g[:-4]}:{c}' for g, c in cnt.items()))


if __name__ == '__main__':
    os.makedirs(f'{RES}/flow', exist_ok=True)
    os.makedirs(f'{RES}/allcha', exist_ok=True)
    os.makedirs(pstr(RUNS), exist_ok=True)
    assert EXE and os.path.exists(EXE), '請設定環境變數 SWATPLUS_EXE 指向 SWAT+ rev 61.0.2 執行檔（61.0.2.11 不能用）'
    masks = sorted(range(1, 512), key=lambda m: (-bin(m).count('1'), m))
    if len(sys.argv) > 1 and sys.argv[1] == 'test':
        masks = [511]
    summ = f'{RES}/summary.csv'
    fields = ['mask', 'k', 'stations', 'ok', 'runtime_s', 'precip_aa_mm', 'wateryld_aa_mm', 'et_aa_mm', 'n_days', 'gridpts_per_gauge']
    new = not os.path.exists(summ)
    with open(summ, 'a', newline='') as f, Pool(2) as pool:
        w = csv.DictWriter(f, fieldnames=fields)
        if new: w.writeheader()
        for r in pool.imap_unordered(run, masks):
            if r:
                w.writerow(r); f.flush()
                print(time.strftime('%H:%M:%S'), r['mask'], r['k'], r['ok'], r['runtime_s'], flush=True)
