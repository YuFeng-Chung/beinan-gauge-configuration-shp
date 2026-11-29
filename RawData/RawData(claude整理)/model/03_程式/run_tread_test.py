"""老師建議的診斷測試（2026-11-17）：水平衡 1A ＋ 上里負責區換 TReAD 1B ＋ 全流域 TReAD 對照。
三個情境，都用最近站法 9 站基準模型（work/master，PLAPS=0）：
  base         ：原樣（1A 水平衡就讀這個）
  shangli_tread：原本 pcp 指向 shangli.pcp 的氣象點，改用最近 TReAD 格點的日雨量；其他點不動
  all_tread    ：442 個氣象點全部改用最近 TReAD 格點的日雨量
輸出：work/tread_test/<case>/{cha_all.npz, cha001.csv, basin_wb_yr.txt, basin_wb_aa.txt, hru_wb_aa.txt}
用法：python run_tread_test.py [case ...]
"""
import os, re, sys, shutil, subprocess, numpy as np, pandas as pd, datetime as dt

EXP = '/home/claude/exp'
MASTER = f'{EXP}/work/master'
OUT = f'{EXP}/work/tread_test'
EXE = os.environ.get('SWATPLUS_EXE', f'{EXP}/bin/swatplus-61.0.2-ifx-lin_x86_64-Rel')
CASES = sys.argv[1:] or ['base', 'shangli_tread', 'all_tread']

T = pd.read_pickle(f'{EXP}/cai/tread.pkl')            # index (lon, lat)，欄＝日期，mm/day
T = T.loc[:, (T.columns >= '2015-01-01') & (T.columns <= '2023-12-31')]
# 雨量站檔是 2015–2024 共 10 年；SWAT+ 61.0.2 混用不同年數的 pcp 檔時，其他站的雨量會讀錯（實測：霧鹿等 HRU 年雨量變成 3–4 倍），
# 所以 TReAD 檔也補成 10 年：2024 年填 0（模擬只到 2023-07-01，用不到）。
_pad = pd.date_range('2024-01-01', '2024-12-31')
T = pd.concat([T, pd.DataFrame(0.0, index=T.index, columns=_pad)], axis=1)
TLL = np.array(T.index.tolist())
DATES = pd.to_datetime(T.columns)


def tread_series(lat, lon):
    d = np.hypot(TLL[:, 0] - lon, TLL[:, 1] - lat); i = int(d.argmin())
    return T.iloc[i].values.astype(float), float(d[i]), TLL[i]


def write_pcp(path, name, lat, lon, vals, src_ll):
    body = '\n'.join(f'{d.year:4d}{d.dayofyear:5d}{max(v, 0.0):9.2f}' for d, v in zip(DATES, vals))
    with open(path, 'w', newline='\n') as f:
        f.write(f'{os.path.basename(path)}: TReAD daily precip, nearest cell ({src_ll[0]:.5f}E,{src_ll[1]:.5f}N) to {name}\n'
                f'nbyr tstep   lat       lon       elev\n{len(set(DATES.year)):4d}{0:6d}{lat:10.5f}{lon:10.5f}{0.0:8.1f}\n{body}\n')


def setup(case):
    d = f'{OUT}/{case}'
    if os.path.exists(d): shutil.rmtree(d)
    shutil.copytree(MASTER, d)
    if case == 'base':
        return d, []
    L = open(f'{d}/weather-sta.cli').read().split('\n')
    out, new, info = L[:2], [], []
    for line in L[2:]:
        toks = list(re.finditer(r'\S+', line))
        if len(toks) < 3: out.append(line); continue
        name, pcp = toks[0].group(), toks[2].group()
        if case == 'all_tread' or (case == 'shangli_tread' and pcp == 'shangli.pcp'):
            lat = int(name[1:6]) / 1000; lon = int(name[7:13]) / 1000
            fn = f'tr_{name}.pcp'
            vals, dist, ll = tread_series(lat, lon)
            write_pcp(f'{d}/{fn}', name, lat, lon, vals, ll)
            new.append(fn); info.append((name, pcp, round(dist, 4)))
            w = toks[2].end() - toks[1].end()
            line = line[:toks[1].end()] + fn.rjust(w) + line[toks[2].end():]
        out.append(line)
    open(f'{d}/weather-sta.cli', 'w', newline='\n').write('\n'.join(out))
    pc = open(f'{d}/pcp.cli').read().rstrip('\n').split('\n')
    # SWAT+ 依名稱查 pcp 檔時假設 pcp.cli 已依字母排序（未排序時，排在 tr_ 之後的 wuling、wulu… 會對到錯的檔）
    files = sorted(set(pc[2:] + new))
    open(f'{d}/pcp.cli', 'w', newline='\n').write('\n'.join(pc[:2] + files) + '\n')
    pd.DataFrame(info, columns=['weather_point', 'orig_pcp', 'tread_dist_deg']).to_csv(f'{d}/replaced_points.csv', index=False)
    return d, info


def run(case):
    d, info = setup(case)
    with open(f'{d}/run.log', 'w') as log:
        subprocess.run([EXE], cwd=d, stdout=log, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL)
    ok = 'Execution successfully completed' in open(f'{d}/run.log').read()
    print(case, 'ok' if ok else 'FAILED', 'replaced points:', len(info))
    if not ok: return
    data, dates = {}, []
    with open(f'{d}/channel_sd_day.txt') as f:
        for k, line in enumerate(f):
            if k < 3: continue
            p = line.split()
            if p[6] == 'cha001': dates.append(f'{int(p[3]):04d}-{int(p[1]):02d}-{int(p[2]):02d}')
            data.setdefault(p[6], []).append(float(p[47]))
    names = sorted(data)
    np.savez_compressed(f'{d}/cha_all.npz', flow=np.array([data[n] for n in names], dtype=np.float32),
                        channels=np.array(names), dates=np.array(dates))
    pd.DataFrame({'date': dates, 'flo_out_cms': data['cha001']}).to_csv(f'{d}/cha001.csv', index=False)
    keep = {'basin_wb_yr.txt', 'basin_wb_aa.txt', 'hru_wb_aa.txt', 'run.log', 'replaced_points.csv',
            'cha_all.npz', 'cha001.csv', 'weather-sta.cli', 'pcp.cli', 'hru.con'}
    for fn in os.listdir(d):
        if fn not in keep:
            p = f'{d}/{fn}'
            if os.path.isdir(p): shutil.rmtree(p)
            else: os.remove(p)


if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    for c in CASES: run(c)
