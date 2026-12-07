"""E18 等比例放大雨量測試：9 站逐日雨量同乘係數 c（空間型態不變），檢驗 51% 水量不足是否為結論成因。

沿用 run_plaps.py 的 E10 71 組 + m511、最近站指派、原始 TxtInOut 與官方 SWAT+ 61.0.2 ifx。
唯一改動：9 個雨量站 .pcp 的逐日雨量 × c（雨量站檔無缺測值；檢查到負值即停止）。

用法：
  python run_scale.py calib --exe EXE --cs 1.6 1.8 2.0 --output DIR   # 只跑 m511，算對實測 PBIAS
  python run_scale.py batch --exe EXE --c 1.80 --output DIR --jobs 2   # 72 組 + 三情境彙整
"""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil, subprocess, sys
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
AN = HERE.parent
sys.path.insert(0, str(AN / 'plaps'))
import run_plaps as P  # noqa: E402

GAUGES = ['dianguang', 'liji', 'luming', 'shangli', 'taitung', 'wuling', 'wulu', 'xiangyang', 'xinwu']
OBS = AN.parent / 'RawData/RawData(claude整理)/官方數據/03_台東大橋_整理後日流量/TaitungBr_2015-2023_cleaned.csv'


def scale_pcp(folder, c):
    for g in GAUGES:
        f = folder / f'{g}.pcp'
        lines = f.read_text().splitlines()
        out = lines[:3]
        for line in lines[3:]:
            if not line.strip():
                continue
            yr, jd, v = line.split()
            v = float(v)
            if v < 0:
                raise ValueError(f'{g} 有負值 {line}')
            out.append(f'{yr}   {jd:>3}   {v * c:10.4f}')
        f.write_text('\n'.join(out) + '\n')


def simulate(job):
    exe, master, out, c, mask, weather = job
    stem = f'm{mask:03d}'
    log = out / f'{stem}.log'
    with TemporaryDirectory(prefix=f'scale_{stem}_') as scratch:
        sim = Path(scratch) / 'TxtInOut'
        shutil.copytree(master, sim)
        (sim / 'weather-sta.cli').write_text(weather)
        if c != 1.0:
            scale_pcp(sim, c)
        with log.open('w') as stream:
            run = subprocess.run([str(exe)], cwd=sim, stdin=subprocess.DEVNULL, stdout=stream,
                                 stderr=subprocess.STDOUT, check=False, timeout=900)
        if run.returncode or 'execution successfully completed' not in log.read_text(errors='replace').lower():
            raise RuntimeError(f'{stem} SWAT+ 未正常結束，見 {log}')
        daily = P.collect(sim / 'channel_sd_day.txt')
        np.savez_compressed(out / f'{stem}.npz', flow=daily.to_numpy(), channels=daily.index.to_numpy(dtype='str'),
                            dates=daily.columns.strftime('%Y-%m-%d').to_numpy(dtype='str'))
        print(f'c={c:g} {stem} 完成', flush=True)
        return daily.loc['cha001']


def load_obs():
    o = pd.read_csv(OBS, encoding='utf-8-sig')
    o.columns = ['date', 'q']
    s = o.assign(date=pd.to_datetime(o['date'], dayfirst=True)).set_index('date')['q']
    return s.where(s >= 0).reindex(P.DATES)


def vs_obs(sim, obs):
    ok = obs.notna()
    s, o = sim[ok].to_numpy(), obs[ok].to_numpy()
    r = np.corrcoef(s, o)[0, 1]
    kge = 1 - np.sqrt((r - 1) ** 2 + (s.std() / o.std() - 1) ** 2 + (s.mean() / o.mean() - 1) ** 2)
    nse = 1 - ((s - o) ** 2).sum() / ((o - o.mean()) ** 2).sum()
    q80s, q80o = np.percentile(s, 20), np.percentile(o, 20)
    q90s, q90o = np.percentile(s, 10), np.percentile(o, 10)
    return dict(n=int(ok.sum()), PBIAS_pct=(s.sum() / o.sum() - 1) * 100, KGE=kge, NSE=nse,
                Q80_sim=q80s, Q80_obs=q80o, Q80_err_pct=(q80s / q80o - 1) * 100,
                Q90_sim=q90s, Q90_obs=q90o, Q90_err_pct=(q90s / q90o - 1) * 100)


def setup(output):
    masks = sorted(pd.read_csv(AN / 'e10_tread/e10_masks.csv')['mask'].astype(int).tolist())
    assert len(masks) == 72 and masks[-1] == 511
    assignment = pd.read_csv(P.RES / '06_雨量分配_442氣象點/最近站_442氣象點分配_511組.csv', index_col='氣象點')
    output.mkdir(parents=True, exist_ok=False)
    return masks, assignment


def main():
    ap = ArgumentParser(description=__doc__)
    ap.add_argument('mode', choices=['calib', 'batch'])
    ap.add_argument('--exe', type=Path, required=True)
    ap.add_argument('--output', type=Path, required=True)
    ap.add_argument('--cs', type=float, nargs='*', default=[])
    ap.add_argument('--c', type=float)
    ap.add_argument('--jobs', type=int, default=2)
    a = ap.parse_args()
    masks, assignment = setup(a.output)
    exe = a.exe.resolve()
    obs = load_obs()
    with TemporaryDirectory(prefix='scale_master_') as scratch:
        master = Path(scratch)
        P.prepare_master(master)
        weather = {m: P.weather_for(master / 'weather-sta.cli', assignment, m) for m in masks}
        # 基準核對：c=1 須重現學生 m511
        ref = pd.read_csv(P.REF, usecols=['日期', 'm511'], parse_dates=['日期']).set_index('日期')['m511']
        base = a.output / 'c1_baseline'
        base.mkdir()
        q1 = simulate((exe, master, base, 1.0, 511, weather[511]))
        gap = (q1 - ref).abs().max()
        (base / '基準核對.txt').write_text(f'台東大橋共 {len(ref)} 日；最大絕對差 {gap:.8f} cms\n')
        if gap > .001:
            raise ValueError(f'基準最大逐日差 {gap:.8f} > 0.001，停止')
        rows = [dict(c=1.0, **vs_obs(q1, obs))]
        if a.mode == 'calib':
            for c in a.cs:
                d = a.output / f'c{c:.2f}'.replace('.', 'p')
                d.mkdir()
                rows.append(dict(c=c, **vs_obs(simulate((exe, master, d, c, 511, weather[511])), obs)))
            t = pd.DataFrame(rows)
            t.to_csv(a.output / 'm511_係數對實測.csv', index=False, encoding='utf-8-sig')
            print(t.round(3).to_string(index=False))
            return
        c = a.c
        d = a.output / f'c{c:.2f}'.replace('.', 'p')
        d.mkdir()
        rows.append(dict(c=c, **vs_obs(simulate((exe, master, d, c, 511, weather[511])), obs)))
        pd.DataFrame(rows).to_csv(a.output / 'm511_對實測.csv', index=False, encoding='utf-8-sig')
        with ThreadPoolExecutor(max_workers=a.jobs) as pool:
            list(pool.map(simulate, [(exe, master, d, c, m, weather[m]) for m in masks if m != 511]))
    summarize(d, c, a.output)


def summarize(d, c, output):
    """呼叫 e10_three.py 算三情境，並把欄名改成 原始／放大。"""
    subprocess.run([sys.executable, str(AN / 'e10_tread/e10_three.py'), str(d), str(AN / 'e10_tread/E10_三情境_逐組.csv'),
                    str(output), str(P.ATTR)], check=True)
    for name in ['逐組', '四組中位數與ANOVA']:
        p = output / f'E10_三情境_{name}.csv'
        t = pd.read_csv(p).rename(columns=lambda s: s.replace('TReAD基準', '放大').replace('原基準', '原始'))
        if '基準' in t:
            t['基準'] = t['基準'].replace({'原基準': '原始', 'TReAD基準': f'放大c={c:g}'})
        t.to_csv(output / f'E18_三情境_{name}.csv', index=False, encoding='utf-8-sig')
        p.unlink()
    s = output / 'E10_摘要.txt'
    (output / 'E18_摘要.txt').write_text(s.read_text().replace('E10', 'E18').replace('TReAD 基準', f'放大 c={c:g}'))
    s.unlink()

if __name__ == '__main__':
    main()
