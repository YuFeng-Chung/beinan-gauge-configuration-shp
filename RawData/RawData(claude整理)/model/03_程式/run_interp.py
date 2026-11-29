"""文章一：插值穩健性檢查 —— 用 IDW／普通克利金（OK）取代「最近站」分配，重跑 511 組。

做法（與 run_combos.py 的差別只在雨量）：
  * 442 個氣象點（432 TReAD 格點 + 9 雨量站 + 1 氣溫站）每點都給一個自己的雨量檔 ipNNN.pcp，
    weather-sta.cli 的 pcp 欄改成指向自己的檔；HRU→氣象點的指派完全不動。
  * 每一組 mask：用「保留的雨量站」逐日雨量，以固定權重 W[點, 站] 算出每個點的逐日雨量。
      idw ：w ∝ 1/d^p（p=2），距離用公里（等距圓柱近似）；點與站重合時直接取該站。
      ok  ：普通克利金，變異函數為「氣候型」固定指數模型（由 9 站逐日雨量的站對相關係數 vs 距離擬合，
            見 fit_variogram()），權重每組固定、不逐日重估；負權重截為 0 再正規化。
  * 每種方法以「自己的 9 站全開（m511）」為基準，不跟最近站的基準比。

用法：python run_interp.py idw [test]      python run_interp.py ok [test]
      CAI_BG=<背景npz> python run_interp.py cai [test]   （第 4 法：氣候輔助內插，IDW 內插比值）
輸出：WORK/interp_<method>/{flow,allcha,summary.csv}
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import *
import csv, shutil, subprocess, time, re, json
import numpy as np
from multiprocessing import Pool

METHOD = sys.argv[1] if len(sys.argv) > 1 else 'idw'
assert METHOD in ('idw', 'ok', 'cai')
IDW_P = 2.0
EXE = SWAT_EXE
SRC_MASTER = pstr(MASTER)
TAG = os.environ.get('INTERP_TAG', METHOD)   # 敏感度用：另存到 interp_<TAG>
OUT = pstr(WORK / f'interp_{TAG}')
IMASTER = pstr(WORK / 'master_interp')
RUNS_I = pstr(WORK / f'runs_{TAG}')

gauges = [r for r in csv.DictReader(open(ROOT / 'gauges.csv'))]
GNAMES = [g['file'] for g in gauges]
GLL = np.array([[float(g['lat']), float(g['lon'])] for g in gauges])
stations = [r for r in csv.DictReader(open(ROOT / 'stations.csv'))]
SNAMES = [s['name'] for s in stations]
SLL = np.array([[float(s['lat']), float(s['lon'])] for s in stations])
LAT0 = np.deg2rad(23.0)


def km(a, b):
    """a:[n,2] b:[m,2] (lat,lon) → [n,m] 公里"""
    dy = (a[:, None, 0] - b[None, :, 0]) * 110.57
    dx = (a[:, None, 1] - b[None, :, 1]) * 111.32 * np.cos(LAT0)
    return np.hypot(dx, dy)


D_SG = km(SLL, GLL)          # [442, 9]
D_GG = km(GLL, GLL)          # [9, 9]


def read_pcp(path):
    L = open(path).read().split('\n')
    head = L[:3]
    rows = [l.split() for l in L[3:] if l.strip()]
    yr = np.array([int(r[0]) for r in rows]); jd = np.array([int(r[1]) for r in rows])
    v = np.array([float(r[2]) for r in rows])
    return head, yr, jd, v


_h, YR, JD, _ = read_pcp(os.path.join(SRC_MASTER, GNAMES[0]))
import datetime as _dt
MON = np.array([(_dt.date(int(y), 1, 1) + _dt.timedelta(int(j) - 1)).month for y, j in zip(YR, JD)])
G = np.vstack([read_pcp(os.path.join(SRC_MASTER, g))[3] for g in GNAMES])   # [9, ndays]
assert (G >= 0).all(), '雨量站有缺測值，需先處理'


def fit_variogram():
    """站對逐日雨量相關係數 r(d) 擬合 r = c0·exp(-d/a)；回傳 (nugget比例 n, range a)。
    半變異函數 γ(d) = 1 - r(d)（以變異數正規化），即 nugget = 1-c0、sill = 1、range a（指數模型）。"""
    from scipy.optimize import curve_fit
    iu = np.triu_indices(9, 1)
    d = D_GG[iu]; r = np.corrcoef(G)[iu]
    f = lambda x, c0, a: c0 * np.exp(-x / a)
    (c0, a), _ = curve_fit(f, d, r, p0=(0.9, 30.0), bounds=([0.1, 1.0], [1.0, 500.0]))
    return 1 - c0, a, d, r


if METHOD == 'ok':
    NUG, RNG, _d, _r = fit_variogram()
if METHOD == 'cai':
    # 氣候輔助內插（CAI）：P(x,t) = C(x)·Σ w_s(x)·P_s(t)/C(s)，w＝IDW；背景氣候由 CAI_BG（npz：cs[442,12或1]、cg[9,12或1]，同單位）提供
    _bg = np.load(os.environ['CAI_BG']); CS = _bg['cs'].astype(float); CG = _bg['cg'].astype(float)
    assert CS.shape[0] == len(SNAMES) and CG.shape[0] == 9 and (CG > 0).all()


def gamma(d):
    g = NUG + (1 - NUG) * (1 - np.exp(-d / RNG))
    return np.where(d > 0, g, 0.0)


def weights(keep_idx):
    """回傳 W [442, 9]，每列加總 = 1，只在保留站上非零。"""
    W = np.zeros((len(SNAMES), 9))
    k = list(keep_idx)
    if len(k) == 1:
        W[:, k[0]] = 1; return W
    d = D_SG[:, k]
    if METHOD in ('idw', 'cai'):
        hit = d < 1e-6
        w = np.where(hit, 0, 1 / np.maximum(d, 1e-6) ** IDW_P)
        rows = hit.any(1)
        w[rows] = hit[rows].astype(float)
        w /= w.sum(1, keepdims=True)
    else:
        n = len(k)
        A = np.ones((n + 1, n + 1)); A[:n, :n] = gamma(D_GG[np.ix_(k, k)]); A[n, n] = 0
        B = np.ones((len(SNAMES), n + 1)); B[:, :n] = gamma(d)
        sol = np.linalg.solve(A, B.T).T[:, :n]
        sol = np.clip(sol, 0, None)
        w = sol / sol.sum(1, keepdims=True)
    W[:, k] = w
    return W


PCP_FILES = [f'ip{i+1:03d}.pcp' for i in range(len(SNAMES))]


def build_master():
    """master_interp = master + weather-sta.cli pcp 欄指向自己的 ipNNN.pcp + pcp.cli 列出 442 檔。"""
    if os.path.exists(os.path.join(IMASTER, '.ok')):
        return
    if os.path.exists(IMASTER): shutil.rmtree(IMASTER)
    shutil.copytree(SRC_MASTER, IMASTER)
    L = open(os.path.join(IMASTER, 'weather-sta.cli')).read().split('\n')
    idx = {n: i for i, n in enumerate(SNAMES)}
    out = L[:2]
    for line in L[2:]:
        toks = list(re.finditer(r'\S+', line))
        if len(toks) < 3: out.append(line); continue
        t = toks[2]; prev_end = toks[1].end(); w = t.end() - prev_end
        out.append(line[:prev_end] + PCP_FILES[idx[toks[0].group()]].rjust(w) + line[t.end():])
    open(os.path.join(IMASTER, 'weather-sta.cli'), 'w', newline='\n').write('\n'.join(out))
    with open(os.path.join(IMASTER, 'pcp.cli'), 'w', newline='\n') as f:
        f.write('pcp.cli: interpolated precipitation, one file per weather point\nfilename\n' + '\n'.join(PCP_FILES) + '\n')
    open(os.path.join(IMASTER, '.ok'), 'w').write('ok')


_YJ = [f'{y:4d}{j:5d}' for y, j in zip(YR, JD)]


def write_pcps(d, R):
    nb = len(set(YR))
    for i, fn in enumerate(PCP_FILES):
        la, lo = SLL[i]
        body = '\n'.join(f'{yj}{v:9.2f}' for yj, v in zip(_YJ, R[i]))
        with open(os.path.join(d, fn), 'w', newline='\n') as f:
            f.write(f'{fn}: {METHOD} interpolated precip at {SNAMES[i]}\nnbyr tstep   lat       lon       elev\n'
                    f'{nb:4d}{0:6d}{la:10.5f}{lo:10.5f}{0.0:8.1f}\n{body}\n')


def _rm(d):
    if os.path.exists(d): shutil.rmtree(d, ignore_errors=True)


def run(mask):
    keep = [i for i in range(9) if mask >> i & 1]
    tag = f'm{mask:03d}'
    flow_file = f'{OUT}/flow/{tag}.csv'
    if os.path.exists(flow_file): return None
    if time.time() > DEADLINE: return None
    d = os.path.join(RUNS_I, tag); _rm(d)
    try: shutil.copytree(IMASTER, d, copy_function=os.link)
    except OSError: _rm(d); shutil.copytree(IMASTER, d)
    W = weights(keep)
    if METHOD == 'cai':
        R = np.zeros((W.shape[0], G.shape[1]))
        for m in range(1, 13):
            sel = MON == m; c = min(m - 1, CS.shape[1] - 1)
            R[:, sel] = (W * CS[:, [c]] / CG[None, :, c]) @ G[:, sel]
    else:
        R = W @ G
    write_pcps(d, R)
    t0 = time.time()
    with open(f'{d}/run.log', 'w') as log:
        subprocess.run([EXE], cwd=d, stdout=log, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL)
    dt = time.time() - t0
    ok = 'Execution successfully completed' in open(f'{d}/run.log').read()
    pcp = wyld = et = ''; rows = []
    if ok:
        dates = []; data = {}
        with open(f'{d}/channel_sd_day.txt') as f:
            for k, line in enumerate(f):
                if k < 3: continue
                p = line.split()
                if p[6] == 'cha001':
                    dates.append(f'{int(p[3]):04d}-{int(p[1]):02d}-{int(p[2]):02d}')
                    rows.append(f'{dates[-1]},{float(p[47])}')
                data.setdefault(p[6], []).append(float(p[47]))
        names = sorted(data)
        np.savez_compressed(f'{OUT}/allcha/{tag}.npz', flow=np.array([data[n] for n in names], dtype=np.float32),
                            channels=np.array(names), dates=np.array(dates))
        wb = open(f'{d}/basin_wb_aa.txt').read().split('\n')
        h = wb[1].split(); v = wb[3].split()
        pcp, wyld, et = v[h.index('precip')], v[h.index('wateryld')], v[h.index('et')]
        tmp = flow_file + '.tmp'
        open(tmp, 'w').write('date,flo_out_cms\n' + '\n'.join(rows) + '\n'); os.replace(tmp, flow_file)
    _rm(d)
    return dict(mask=mask, k=len(keep), stations='+'.join(GNAMES[i][:-4] for i in keep), ok=ok,
                runtime_s=round(dt, 1), precip_aa_mm=pcp, wateryld_aa_mm=wyld, et_aa_mm=et, n_days=len(rows))


DEADLINE = time.time() + float(os.environ.get('MAX_SEC', '1e12'))

if __name__ == '__main__':
    assert EXE and os.path.exists(EXE), '請設定 SWATPLUS_EXE'
    for sub in ('flow', 'allcha'): os.makedirs(f'{OUT}/{sub}', exist_ok=True)
    os.makedirs(RUNS_I, exist_ok=True)
    if METHOD == 'ok':
        json.dump({'nugget_ratio': NUG, 'range_km': RNG, 'pairs_km': _d.tolist(), 'pairs_r': _r.tolist()},
                  open(f'{OUT}/variogram.json', 'w'), indent=1)
        print(f'variogram: nugget ratio {NUG:.3f}, range {RNG:.1f} km')
    build_master()
    masks = sorted(range(1, 512), key=lambda m: (-bin(m).count('1'), m))
    if 'test' in sys.argv[2:]: masks = [511]
    if os.environ.get('MASKS'): masks = [int(x) for x in os.environ['MASKS'].split(',')]
    summ = f'{OUT}/summary.csv'
    fields = ['mask', 'k', 'stations', 'ok', 'runtime_s', 'precip_aa_mm', 'wateryld_aa_mm', 'et_aa_mm', 'n_days']
    new = not os.path.exists(summ)
    with open(summ, 'a', newline='') as f, Pool(2) as pool:
        w = csv.DictWriter(f, fieldnames=fields)
        if new: w.writeheader()
        for r in pool.imap_unordered(run, masks):
            if r:
                w.writerow(r); f.flush()
                print(time.strftime('%H:%M:%S'), r['mask'], r['k'], r['ok'], r['runtime_s'], r['precip_aa_mm'], flush=True)
