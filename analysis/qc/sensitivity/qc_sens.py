"""雨量品質敏感度測試（2026-11-21，使用者選 A：原始資料不改，另跑修正版比較）。
修正三處（依 analysis/qc/RGNS_9站雨量品質檢查_20261121.md）：
  1. 新武(3) 2021-05-01～09-30：改為 r × 鄰站平均（氣象署下馬、池上，與 9 站無關），
     r＝其他年（2017–2020、2022）同期 新武總量／鄰站平均總量。
  2. 向陽(2) 2018-10-18～10-31：改用同址氣象署向陽 C0S750。
  3. 台東(7) 2019-09-30：改用同址氣象署臺東 467660。
其他不變（最近站法、PLAPS=0、原基準）。組合同 E10（e10_masks.csv：71 組＋m511）。
用法：python3 qc_sens.py build <CODiS 資料夾>；python3 qc_sens.py run
"""
import os, re, sys, csv, shutil, subprocess, time, numpy as np, pandas as pd
from multiprocessing import Pool
E = os.path.dirname(os.path.abspath(__file__)); MASTER = f'{E}/master_qc'; OUT = f'{E}/allcha_qc'; RUNS = f'{E}/runs_qc'
EXE = f'{E}/bin/swatplus-61.0.2-ifx-lin_x86_64-Rel'
G = [r for r in csv.DictReader(open(f'{E}/gauges.csv'))]; GN = [g['file'] for g in G]
GXY = {g['file']: (float(g['lat']), float(g['lon'])) for g in G}
SXY = {s['name']: (float(s['lat']), float(s['lon'])) for s in csv.DictReader(open(f'{E}/stations.csv'))}

def read_pcp(f):
    L = open(f).read().split('\n'); x = [l.split() for l in L[3:] if l.strip()]
    idx = pd.to_datetime([f'{a[0]}-01-01' for a in x]) + pd.to_timedelta([int(a[1]) - 1 for a in x], unit='D')
    return L[:3], pd.Series([float(a[2]) for a in x], index=idx)
def write_pcp(f, head, s):
    open(f, 'w', newline='\n').write('\n'.join(head + [f'{d.year:4d}{d.dayofyear:4d}{v:9.1f}' for d, v in s.items()]) + '\n')
def cod(C, fn): return pd.read_csv(f'{C}/逐日_主要要素/{fn}', encoding='utf-8-sig', index_col=0, parse_dates=True)['P_mm']

def build(C):
    if os.path.exists(MASTER): shutil.rmtree(MASTER)
    shutil.copytree(f'{E}/tx', MASTER); shutil.copy2(f'{E}/print.prt', f'{MASTER}/print.prt')
    log = []
    # 1 新武
    h, s = read_pcp(f'{MASTER}/xinwu.pcp')
    nb = pd.concat([pd.read_csv(f'{C}/逐日_主要要素/下馬_C1S660+C0S660_合併_逐日雨量.csv', encoding='utf-8-sig', index_col=0, parse_dates=True)['P_mm'],
                    cod(C, 'C0S740_池上_逐日_主要要素.csv')], axis=1).mean(1)
    num = den = 0
    for y in [2017, 2018, 2019, 2020, 2022]:
        k = (s.index >= f'{y}-05-01') & (s.index <= f'{y}-09-30'); ok = k & nb.reindex(s.index).notna().values
        num += s[ok].sum(); den += nb.reindex(s.index)[ok].sum()
    r = num / den; p = (s.index >= '2021-05-01') & (s.index <= '2021-09-30')
    old = s[p].sum(); s[p] = (r * nb.reindex(s.index)[p]).round(1).values; write_pcp(f'{MASTER}/xinwu.pcp', h, s)
    log.append(f'新武 2021-05～09：r={r:.3f}（其他年同期 新武／(下馬,池上)平均），{old:.1f} → {s[p].sum():.1f} mm（+{s[p].sum() - old:.1f}）')
    # 2 向陽
    h, s = read_pcp(f'{MASTER}/xiangyang.pcp'); c = cod(C, 'C0S750_向陽_逐日_主要要素.csv')
    p = (s.index >= '2018-10-18') & (s.index <= '2018-10-31'); old = s[p].sum(); s[p] = c.reindex(s.index)[p].values
    write_pcp(f'{MASTER}/xiangyang.pcp', h, s); log.append(f'向陽 2018-10-18～31：{old:.1f} → {s[p].sum():.1f} mm')
    # 3 台東
    h, s = read_pcp(f'{MASTER}/taitung.pcp'); c = cod(C, '467660_臺東_逐日_主要要素.csv')
    t = pd.Timestamp('2019-09-30'); old = s[t]; s[t] = c[t]; write_pcp(f'{MASTER}/taitung.pcp', h, s)
    log.append(f'台東 2019-09-30：{old:.1f} → {s[t]:.1f} mm')
    for f in ['xinwu.pcp', 'xiangyang.pcp', 'taitung.pcp']:
        a, b = read_pcp(f'{E}/tx/{f}')[1], read_pcp(f'{MASTER}/{f}')[1]; log.append(f'{f}: 改動 {int((a != b).sum())} 天，總量 {a.sum():.1f} → {b.sum():.1f}')
    open(f'{E}/qc_fix_log.txt', 'w').write('\n'.join(log)); print('\n'.join(log))

def write_wsta(path, keep):
    L = open(f'{MASTER}/weather-sta.cli').read().split('\n'); out = L[:2]
    for line in L[2:]:
        toks = list(re.finditer(r'\S+', line))
        if len(toks) < 3: out.append(line); continue
        la, lo = SXY[toks[0].group()]; new = min(keep, key=lambda g: (GXY[g][0] - la) ** 2 + (GXY[g][1] - lo) ** 2)
        w = toks[2].end() - toks[1].end(); out.append(line[:toks[1].end()] + new.rjust(w) + line[toks[2].end():])
    open(path, 'w', newline='\n').write('\n'.join(out))

def run(m):
    tag = f'm{m:03d}'
    if os.path.exists(f'{OUT}/{tag}.npz'): return m, 'skip', 0
    d = f'{RUNS}/{tag}'; shutil.rmtree(d, ignore_errors=True); shutil.copytree(MASTER, d)
    write_wsta(f'{d}/weather-sta.cli', [g for i, g in enumerate(GN) if m >> i & 1]); t0 = time.time()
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
    shutil.rmtree(d, ignore_errors=True); return m, ok, round(time.time() - t0)

if __name__ == '__main__':
    if sys.argv[1] == 'build': build(sys.argv[2]); sys.exit()
    os.makedirs(OUT, exist_ok=True); os.makedirs(RUNS, exist_ok=True)
    ms = pd.read_csv(f'{E}/e10_masks.csv')['mask'].tolist(); ms = [511] + [m for m in ms if m != 511]
    with Pool(2) as p:
        for m, ok, t in p.imap_unordered(run, ms): print(time.strftime('%H:%M:%S'), m, ok, t, flush=True)
