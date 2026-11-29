"""Task F. Q20/Q30/Q50 sensitivity derived from redesign_sites_yearly.py.

Read the archived nearest-station SWAT+ flows. Only the exceedance percentile
for the design flow changes. Each design rule uses its own m511 baseline.
"""
import argparse
import io
from pathlib import Path
import re
import sys
import zipfile

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
RAW = ROOT / 'RawData/RawData(claude整理)'
ETA = 0.7
METHOD = '01_最近站'
GROUPS = ['兩站都在', '缺向陽', '缺霧鹿', '兩站都缺']
GROUP = '高山站分組'
METRICS = ['S2_pct', 'S3_pct', '規劃高估_pct']


def group(m):
    w, x = m >> 6 & 1, m >> 7 & 1      # 霧鹿第 6 位元、向陽第 7 位元
    return {(1, 1): '兩站都在', (1, 0): '缺向陽', (0, 1): '缺霧鹿', (0, 0): '兩站都缺'}[(w, x)]

def minf(h, qd):
    out = np.full(h.shape, np.nan); ok = (h >= 2) & (qd >= 0.1)
    pel = ok & (h >= 50) & (qd <= 3); kap = ok & ~pel & (h <= 40) & (qd >= 5)
    cf = ok & ~pel & ~kap & (h >= 5) & (h <= 200); fr = ok & ~pel & ~kap & ~cf & (h > 200)
    rest = ok & ~pel & ~kap & ~cf & ~fr
    out[pel] = .2; out[kap] = .2; out[cf] = 1 / 6; out[fr] = .5; out[rest] = .2
    return out

def design(Q, H, exceedance):
    qd = np.percentile(Q, 100 - exceedance, axis=1); qr = np.percentile(Q, 5, axis=1); mf = minf(H, qd)
    sel = ~np.isnan(mf) & (qd > qr)
    return np.where(sel)[0], qd[sel], qr[sel], mf[sel]

def daily_power(Q, qd, qr, h, mf):
    qu = np.minimum(qd[:, None], np.maximum(0, Q - qr[:, None]))
    qu = np.where(qu < (mf * qd)[:, None], 0, qu)
    return 9.81 * ETA * qu * h[:, None]          # kW，每場址每日

def iter_npz(folder):
    zs = sorted(folder.glob('*.zip'))
    if not zs: sys.exit(f'找不到 zip：{folder}')
    for z in zs:
        with zipfile.ZipFile(z) as zf:
            for nm in zf.namelist():
                mm = re.search(r'm(\d{3})\.npz$', nm)
                if mm:
                    with np.load(io.BytesIO(zf.read(nm))) as npz:
                        yield int(mm.group(1)), list(npz['channels']), npz['flow'].astype(float), npz['dates']

def evaluate(raw):
    results = raw / 'results'
    flow_dir = results / '07_全河段逐日流量_295河段' / METHOD
    members = {}
    for mask, names, flow, days in iter_npz(flow_dir):
        if mask in members:
            raise ValueError(f'重複 mask {mask}')
        members[mask] = flow, names, days
    if set(members) != set(range(1, 512)):
        raise ValueError('應有 m001 至 m511 共 511 組')

    baseline, names, dates = members[511]
    expected_dates = pd.date_range('2017-01-01', '2023-07-01')
    if baseline.shape != (295, 2373) or not pd.DatetimeIndex(pd.to_datetime(dates)).equals(expected_dates):
        raise ValueError('m511 日流量應涵蓋 295 河段及 2,373 日')
    for mask, (flow, channels, days) in members.items():
        if channels != names or not np.array_equal(days, dates) or flow.shape != baseline.shape:
            raise ValueError(f'm{mask:03d} 河段或日期與 m511 不一致')
        if not np.isfinite(flow).all():
            raise ValueError(f'm{mask:03d} 有非有限流量值')
    head_table = pd.read_csv(raw / 'gis/河段屬性_295個.csv').set_index('channel')
    head = head_table.loc[names, '水頭_m'].to_numpy(float)
    combo = pd.read_csv(results / '01_組合對照表_511組.csv').set_index('mask')
    repeats = combo['最近站法_結果與此組完全相同'].notna()
    rows = []
    for rule in (20, 30, 50):
        base, qd_base, qr_base, mf_base = design(baseline, head, rule)
        base_energy = daily_power(baseline[base], qd_base, qr_base, head[base], mf_base).sum()
        for mask, (flow, _, _) in sorted(members.items()):
            selected, qd, qr, mf = design(flow, head, rule)
            s2_energy = daily_power(flow[selected], qd, qr, head[selected], mf).sum()
            s3_energy = daily_power(baseline[selected], qd, qr, head[selected], mf).sum()
            rows.append(dict(設計規則=f'Q{rule}', mask=mask, 高山站分組=group(mask),
                             重複組=bool(repeats.loc[mask]), 基準場址數=len(base),
                             基準年發電量_MWh=base_energy * 24 / (len(dates) / 365.25) / 1000,
                             S2_pct=(s2_energy / base_energy - 1) * 100,
                             S3_pct=(s3_energy / base_energy - 1) * 100,
                             規劃高估_pct=(s2_energy / s3_energy - 1) * 100 if s3_energy else np.nan))
    return pd.DataFrame(rows)


def compare_reference(rows, raw):
    reference = pd.read_csv(ROOT / 'analysis/redesign/out_sites/01_最近站_場址_兩口徑.csv')
    q30 = rows.loc[rows['設計規則'].eq('Q30')].merge(reference, on='mask', suffixes=('', '_原版'), validate='one_to_one')
    if len(q30) != 511:
        raise ValueError('Q30 逐組核對需要完整 511 組')
    q30_deltas = (q30[METRICS].to_numpy()
                  - q30[['規劃電廠_總偏差_pct','完工情境_總偏差_pct','規劃高估_pct_原版']].to_numpy())
    print('Q30 逐組核對最大差（S2、S3、規劃高估，百分點）', np.nanmax(np.abs(q30_deltas),axis=0))
    np.testing.assert_allclose(q30_deltas, 0, atol=1e-9)

    student = pd.read_csv(raw / 'results/09_延伸分析結果_供參考/01_最近站_發電參數敏感度_重新設計.csv')
    q50 = rows.loc[rows['設計規則'].eq('Q50') & rows['mask'].ne(511)].merge(
        student[['mask','設計流量Q50']], on='mask', validate='one_to_one')
    if len(q50) != 510:
        raise ValueError('Q50 學生逐組核對需要完整 510 組')
    delta = q50['S2_pct'] - q50['設計流量Q50']
    print('Q50 S2 與學生 E8 最大差（百分點）', delta.abs().max())
    np.testing.assert_allclose(delta, 0, atol=1e-9)


def summarize(rows):
    reductions = rows[rows['mask'].ne(511)]
    distinct = reductions[~reductions['重複組']]
    if not distinct.groupby('設計規則').size().eq(383).all():
        raise ValueError('去重後應每種設計規則有 383 組')
    output = []
    for rule, cases in distinct.groupby('設計規則', sort=True):
        for group_name in GROUPS:
            d = cases[cases[GROUP].eq(group_name)]
            s3 = d['S3_pct']
            all_s3 = reductions.loc[reductions['設計規則'].eq(rule) & reductions[GROUP].eq(group_name), 'S3_pct']
            output.append(dict(設計規則=rule, 高山站分組=group_name, 去重組數=len(d),
                               基準場址數=d['基準場址數'].iloc[0],
                               基準年發電量_MWh=d['基準年發電量_MWh'].iloc[0],
                               **d[METRICS].median().add_suffix('_中位數').to_dict(),
                               S3最小_pct=s3.min(), S3最大_pct=s3.max(),
                               S3負組數=int(s3.lt(0).sum()), S3零組數=int(s3.eq(0).sum()),
                               S3正組數=int(s3.gt(0).sum()), S3全負=bool(s3.lt(0).all()),
                               S3正組mask=';'.join(str(m) for m in d.loc[s3.gt(0),'mask']),
                               全部組數=len(all_s3), 全部S3負組數=int(all_s3.lt(0).sum()),
                               全部S3零組數=int(all_s3.eq(0).sum()), 全部S3正組數=int(all_s3.gt(0).sum()),
                               全部S3全負=bool(all_s3.lt(0).all())))
    return pd.DataFrame(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--methods', nargs='+', choices=[METHOD], default=[METHOD])
    parser.add_argument('--raw', type=Path, default=RAW)
    args = parser.parse_args()
    rows = evaluate(args.raw)
    compare_reference(rows, args.raw)
    summary = summarize(rows)
    output = HERE / 'F_設計規則敏感度.csv'
    summary.to_csv(output, index=False, encoding='utf-8-sig')
    print(summary.round(4).to_string(index=False))


if __name__ == '__main__':
    main()
