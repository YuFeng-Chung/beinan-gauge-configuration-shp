"""E10 補跑：第二基準「上里負責區換 TReAD」下的減站實驗，輸出全河段逐日流量（供 S1/S2/S3 三情境計算）。
設計同 2026-11-20 E10：上里站在 9 站基準負責的 117 個氣象點固定用最近 TReAD 格點日雨量（不隨站網改變），
其餘 325 點用保留站中最近的一站。PLAPS=0，其他輸入不變。SWAT+ rev 61.0.2（Linux）。
組合：383 個獨立組合依「高山站分組 × 站數」分層，每層隨機抽 3 組（seed 20261121），另加 m511。
原 E10 的 71 組清單未保存，故重抽；分層規則相同。
用法：python3 e10_run.py sample|run
"""
import os, re, sys, csv, shutil, subprocess, time, numpy as np, pandas as pd
from multiprocessing import Pool
E = os.path.dirname(os.path.abspath(__file__)); MASTER = f'{E}/master'; OUT = f'{E}/allcha'; RUNS = f'{E}/runs'
EXE = f'{E}/bin/swatplus-61.0.2-ifx-lin_x86_64-Rel'
G = [r for r in csv.DictReader(open(f'{E}/gauges.csv'))]; GN = [g['file'] for g in G]
GXY = {g['file']: (float(g['lat']), float(g['lon'])) for g in G}
SXY = {s['name']: (float(s['lat']), float(s['lon'])) for s in csv.DictReader(open(f'{E}/stations.csv'))}
def group(m): return {(1, 1): '兩站都在', (1, 0): '缺向陽', (0, 1): '缺霧鹿', (0, 0): '兩站都缺'}[(m >> 6 & 1, m >> 7 & 1)]

def sample():
    c = pd.read_csv(f'{E}/combo.csv', encoding='utf-8-sig')
    u = c[c['最近站法_結果與此組完全相同'].isna() & (c['mask'] != 511)][['mask']].copy()
    u['k'] = u['mask'].map(lambda m: bin(m).count('1')); u['g'] = u['mask'].map(group)
    rng = np.random.default_rng(20261121)
    pick = [int(m) for _, s in u.groupby(['g', 'k']) for m in rng.choice(s['mask'].values, min(3, len(s)), replace=False)]
    pd.DataFrame({'mask': sorted(pick + [511])}).to_csv(f'{E}/e10_masks.csv', index=False)
    print(len(pick), '組 + m511；各組', u[u['mask'].isin(pick)].groupby('g').size().to_dict(), '；母體', len(u))

def build_master():
    if os.path.exists(MASTER): shutil.rmtree(MASTER)
    shutil.copytree(f'{E}/tx', MASTER); shutil.copy2(f'{E}/print.prt', f'{MASTER}/print.prt')
    L = open(f'{MASTER}/parameters.bsn').read().split('\n'); assert float(L[2].split()[L[1].split().index('plaps')]) == 0
    T = pd.read_csv(f'{E}/tread117.csv', encoding='utf-8-sig', index_col=0)
    pts = [c for c in T.columns if c.startswith('s')]; assert len(pts) == 117
    dates = pd.to_datetime(T.index); pad = pd.date_range('2024-01-01', '2024-12-31')      # 補成 10 年（同 run_tread_test.py）
    alld = dates.append(pad)
    for p in pts:
        lat, lon = int(p[1:6]) / 1000, int(p[7:13]) / 1000
        vals = np.r_[T[p].values, np.zeros(len(pad))]
        body = '\n'.join(f'{d.year:4d}{d.dayofyear:5d}{max(v, 0.0):9.2f}' for d, v in zip(alld, vals))
        open(f'{MASTER}/tr_{p}.pcp', 'w', newline='\n').write(
            f'tr_{p}.pcp: TReAD daily precip (E10 second baseline)\nnbyr tstep   lat       lon       elev\n{len(set(alld.year)):4d}{0:6d}{lat:10.5f}{lon:10.5f}{0.0:8.1f}\n{body}\n')
    pc = open(f'{MASTER}/pcp.cli').read().rstrip('\n').split('\n')
    open(f'{MASTER}/pcp.cli', 'w', newline='\n').write('\n'.join(pc[:2] + sorted(set(pc[2:] + [f'tr_{p}.pcp' for p in pts]))) + '\n')
    return set(pts)

def write_wsta(path, keep, TR):
    L = open(f'{MASTER}/weather-sta.cli').read().split('\n'); out = L[:2]
    for line in L[2:]:
        toks = list(re.finditer(r'\S+', line))
        if len(toks) < 3: out.append(line); continue
        nm = toks[0].group()
        if nm in TR: new = f'tr_{nm}.pcp'
        else:
            la, lo = SXY[nm]; new = min(keep, key=lambda g: (GXY[g][0] - la) ** 2 + (GXY[g][1] - lo) ** 2)
        w = toks[2].end() - toks[1].end()
        out.append(line[:toks[1].end()] + new.rjust(w) + line[toks[2].end():])
    open(path, 'w', newline='\n').write('\n'.join(out))

def run(args):
    m, TR = args; tag = f'm{m:03d}'
    if os.path.exists(f'{OUT}/{tag}.npz'): return m, 'skip', 0
    d = f'{RUNS}/{tag}'; shutil.rmtree(d, ignore_errors=True); shutil.copytree(MASTER, d)
    write_wsta(f'{d}/weather-sta.cli', [g for i, g in enumerate(GN) if m >> i & 1], TR)
    t0 = time.time()
    with open(f'{d}/run.log', 'w') as log:
        subprocess.run([EXE], cwd=d, stdout=log, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL)
    ok = 'Execution successfully completed' in open(f'{d}/run.log').read()
    if ok:
        data, dates = {}, []
        with open(f'{d}/channel_sd_day.txt') as f:
            for k, line in enumerate(f):
                if k < 3: continue
                p = line.split()
                if p[6] == 'cha001': dates.append(f'{int(p[3]):04d}-{int(p[1]):02d}-{int(p[2]):02d}')
                data.setdefault(p[6], []).append(float(p[47]))
        nm = sorted(data)
        np.savez_compressed(f'{OUT}/{tag}.npz', flow=np.array([data[n] for n in nm], dtype=np.float32), channels=np.array(nm), dates=np.array(dates))
    shutil.rmtree(d, ignore_errors=True)
    return m, ok, round(time.time() - t0)

if __name__ == '__main__':
    if sys.argv[1] == 'sample': sample(); sys.exit()
    os.makedirs(OUT, exist_ok=True); os.makedirs(RUNS, exist_ok=True)
    TR = build_master()
    ms = pd.read_csv(f'{E}/e10_masks.csv')['mask'].tolist(); ms = [511] + [m for m in ms if m != 511]
    with Pool(2) as p:
        for m, ok, t in p.imap_unordered(run, [(m, TR) for m in ms]):
            print(time.strftime('%H:%M:%S'), m, ok, t, flush=True)
