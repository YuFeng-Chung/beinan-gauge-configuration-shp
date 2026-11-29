"""Paired PLAPS=0 and student PLAPS>0 experiment on the E10 masks."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
AN = HERE.parent
RAW = AN.parent / 'RawData/RawData(claude整理)'
MODEL = RAW / 'model'
RES = RAW / 'results'
ORIGINAL_E10 = AN / 'e10_tread/E10_三情境_逐組.csv'
ATTR = RAW / 'gis/河段屬性_295個.csv'
REF = RES / '03_台東大橋cha001_逐日流量/最近站_cms.csv'
DATES = pd.date_range('2017-01-01','2023-07-01',freq='D')
sys.path.insert(0, str(AN))
from rgns.swat_io import get_bsn_param  # noqa: E402


def prepare_master(folder):
    archive = MODEL / '01_SWATplus模型_9站基準_TxtInOut.zip'
    with ZipFile(archive) as bundle:
        bundle.extractall(folder)
    # Disable other report intervals to reduce I/O; daily channel output is retained.
    f = folder / 'print.prt'
    settings = f.read_text().splitlines()
    found = False
    for i, line in enumerate(settings):
        parts = line.split()
        if len(parts) == 5 and all(flag in {'n','y'} for flag in parts[1:]):
            found |= parts[0] == 'channel_sd'
            flags = ['y' if parts[0] == 'channel_sd' else 'n', 'n', 'n', 'n']
            settings[i] = parts[0].ljust(29) + ''.join(flag.ljust(14) for flag in flags)
    if not found:
        raise ValueError('print.prt 缺少 channel_sd')
    f.write_text('\n'.join(settings)+'\n')
    assert float(get_bsn_param(folder/'parameters.bsn','plaps')) == 0.0


def adjust_plaps(path, value):
    lines = path.read_text().splitlines(keepends=True)
    index = lines[1].split().index('plaps')
    span = list(re.finditer(r'\S+', lines[2]))[index]
    lines[2] = lines[2][:span.start()] + f'{value:.5f}'.rjust(len(span[0])) + lines[2][span.end():]
    path.write_text(''.join(lines))
    assert float(get_bsn_param(path,'plaps')) == value


def weather_for(master, assignment, mask):
    lines = master.read_text().splitlines(keepends=True)
    rain = assignment[f'm{mask:03d}']
    names = set()
    for i, line in enumerate(lines[2:],2):
        tokens = list(re.finditer(r'\S+',line))
        if not tokens:
            continue
        name, wgn, pcp = tokens[:3]
        new = rain.loc[name[0]] + '.pcp'
        if not (master.parent/new).is_file():
            raise ValueError(f'氣象站 {name[0]} 缺輸入 {new}')
        names.add(name[0])
        if mask == 511 and new != pcp[0]:
            raise ValueError(f'm511 分配與原始模型不符：{name[0]} {pcp[0]} vs {new}')
        lines[i] = line[:wgn.end()] + new.rjust(pcp.end()-wgn.end()) + line[pcp.end():]
    if names != set(assignment.index) or len(names) != 442:
        raise ValueError('模型與分配表的 442 個氣象點不一致')
    return ''.join(lines)


def collect(output):
    with output.open() as stream:
        version = stream.readline().strip()
        header = stream.readline().split()
    if not re.search(r'\b61\.0\.2\b(?!\.)', version):
        raise ValueError(f'SWAT+ 版本不符：{version}')
    wanted = ['yr','mon','day','name','flo_out']
    columns = [header.index(name) for name in wanted]
    raw = pd.read_csv(output, sep=r'\s+', skiprows=3, header=None, usecols=columns)
    raw.columns = [header[i] for i in sorted(columns)]
    raw['date'] = pd.to_datetime(dict(year=raw.yr,month=raw.mon,day=raw.day))
    daily = raw.pivot(index='name',columns='date',values='flo_out').sort_index()
    expected = sorted(pd.read_csv(ATTR,usecols=['channel'])['channel'])
    if list(daily.index) != expected or not daily.columns.equals(DATES) or not np.isfinite(daily.to_numpy()).all():
        raise ValueError(f'河段／日期／流量檢查失敗：{output}')
    return daily


def simulate(job):
    exe, master, out, value, mask, weather = job
    stem = f'm{mask:03d}'
    log = out / f'{stem}.log'
    with TemporaryDirectory(prefix=f'plaps_{stem}_') as scratch:
        sim = Path(scratch) / 'TxtInOut'
        shutil.copytree(master,sim)
        (sim/'weather-sta.cli').write_text(weather)
        adjust_plaps(sim/'parameters.bsn',value)
        with log.open('w') as stream:
            run = subprocess.run([str(exe)],cwd=sim,stdin=subprocess.DEVNULL,stdout=stream,
                                 stderr=subprocess.STDOUT,check=False,timeout=900)
        if run.returncode or 'execution successfully completed' not in log.read_text(errors='replace').lower():
            raise RuntimeError(f'{stem} SWAT+ 未正常結束，見 {log}')
        daily = collect(sim/'channel_sd_day.txt')
        np.savez_compressed(out/f'{stem}.npz',flow=daily.to_numpy(), channels=daily.index.to_numpy(dtype='str'),
                            dates=daily.columns.strftime('%Y-%m-%d').to_numpy(dtype='str'))
        print(f'PLAPS {value:g} {stem} 完成',flush=True)
        return daily.loc['cha001']


def rename_summary(out):
    for name in ['逐組','四組中位數與ANOVA']:
        path = out / f'E10_三情境_{name}.csv'
        data = pd.read_csv(path).rename(columns=lambda label: label.replace('TReAD基準','PLAPS啟用').replace('原基準','PLAPS零'))
        if '基準' in data:
            data['基準'] = data['基準'].replace({'原基準':'PLAPS零','TReAD基準':'PLAPS啟用'})
        data.to_csv(out/f'PLAPS_三情境_{name}.csv',encoding='utf-8-sig',index=False)
        path.unlink()
    summary = out / 'E10_摘要.txt'
    value = summary.read_text().replace('E10','PLAPS').replace('TReAD 基準','PLAPS 啟用')
    value = value.replace('TReAD基準','PLAPS 啟用').replace('原基準','PLAPS 零')
    (out/'PLAPS_摘要.txt').write_text(value)
    summary.unlink()


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--exe', type=Path, help='官方 SWAT+ rev 61.0.2 可執行檔')
    parser.add_argument('--output',type=Path,required=True,help='新建結果目錄')
    parser.add_argument('--jobs',type=int,default=2)
    parser.add_argument('--prepare-only',action='store_true',help='驗證來源、雨量分配與參數改寫，不執行 SWAT+')
    args = parser.parse_args()
    if not args.prepare_only and (args.exe is None or not args.exe.is_file()):
        parser.error('請指定 CPU／作業系統相容的 rev 61.0.2 --exe')
    if args.jobs < 1:
        parser.error('--jobs 必須至少為 1')
    masks = sorted(pd.read_csv(AN/'e10_tread/e10_masks.csv')['mask'].astype(int).tolist())
    if len(masks) != 72 or len(set(masks)) != 72 or masks[-1] != 511:
        raise ValueError('E10 清單應含 71 個減站組和 m511')
    assignment = pd.read_csv(RES/'06_雨量分配_442氣象點/最近站_442氣象點分配_511組.csv',index_col='氣象點')
    value = float(get_bsn_param(MODEL/'05_PLAPS對照/v2土壤_PLAPS3.5_parameters.bsn','plaps'))
    if value != 3.5:
        raise ValueError(f'學生 v2 對照 PLAPS 值不符：{value:g}')

    args.output.mkdir(parents=True,exist_ok=False)
    with TemporaryDirectory(prefix='plaps_master_') as scratch:
        master = Path(scratch)
        prepare_master(master)
        weather = {m:weather_for(master/'weather-sta.cli',assignment,m) for m in masks}
        if args.prepare_only:
            param = master/'parameters.bsn'
            before = param.read_text().splitlines()[2].split()
            adjust_plaps(param,value)
            after = param.read_text().splitlines()[2].split()
            assert sum(a!=b for a,b in zip(before,after)) == 1
            message = f'已驗證 72 × 442 點雨量指派、m511 與模型檔一致、單獨更改 PLAPS=0→{value:g}。'
            (args.output/'輸入查驗.txt').write_text(message+'\n')
            print(message)
            return

        exe = args.exe.resolve()
        reference = pd.read_csv(REF, usecols=['日期','m511'],parse_dates=['日期']).set_index('日期')['m511']
        baseline = args.output/'plaps_0_baseline'
        baseline.mkdir()
        measured = simulate((exe,master,baseline,0.0,511,weather[511]))
        if not measured.index.equals(reference.index):
            raise ValueError('基準與學生日期不一致，停止批次')
        gap = (measured-reference).abs().max()
        (baseline/'基準核對.txt').write_text(f'台東大橋共 {len(reference)} 日；最大絕對差 {gap:.8f} cms\n')
        if gap > .001:
            raise ValueError(f'基準最大逐日差 {gap:.8f} cms > 0.001，停止批次')
        enabled = args.output/'plaps_3p5'
        enabled.mkdir()
        simulate((exe,master,enabled,value,511,weather[511]))
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            list(pool.map(simulate,[(exe,master,enabled,value,m,weather[m]) for m in masks if m != 511]))

    subprocess.run([sys.executable,str(AN/'e10_tread/e10_three.py'),str(enabled),str(ORIGINAL_E10),
                    str(args.output),str(ATTR)],check=True)
    rename_summary(args.output)


if __name__ == '__main__':
    main()
