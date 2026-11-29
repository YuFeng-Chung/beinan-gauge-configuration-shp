"""Compare paired original and independently reconstructed E10 SWAT+ runs."""
from argparse import ArgumentParser
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from statsmodels.formula.api import ols
from statsmodels.stats.anova import anova_lm

ANALYSIS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ANALYSIS / 'e10_tread'))
from e10_three import daily_power, design, group

SCENARIOS = ('既有電廠', '規劃電廠', '完工情境')
GROUPS = ('兩站都在', '缺向陽', '缺霧鹿', '兩站都缺')
MODES = ('原土壤', '重建土壤')


def read_flow(path, expected_channels, expected_dates):
    with np.load(path) as run:
        np.testing.assert_array_equal(run['channels'], expected_channels, err_msg=str(path))
        np.testing.assert_array_equal(run['dates'], expected_dates, err_msg=str(path))
        flow = run['flow']
    if flow.shape != (len(expected_channels), len(expected_dates)) or not np.isfinite(flow).all():
        raise ValueError(f'Invalid daily flow: {path}')
    return flow


def summarize_mode(folder, masks, channels, dates, head):
    saved_masks = {int(p.stem[1:]) for p in folder.glob('m*.npz')}
    if saved_masks != set(masks):
        raise ValueError(f'Mask set mismatch: {folder}, missing {sorted(set(masks) - saved_masks)}')
    baseline = read_flow(folder / 'm511.npz', channels, dates)
    i0, qd0, qr0, mf0 = design(baseline, head)
    base_power = daily_power(baseline[i0], qd0, qr0, head[i0], mf0)
    total_base = base_power.sum()
    outlet = list(channels).index('cha001')
    q80_base, q90_base = np.percentile(baseline[outlet], [20, 10])
    base_top10 = set(i0[np.argsort(-base_power.sum(axis=1), kind='stable')[:10]])
    rows = []
    top10 = {}
    for mask in masks:
        flow = read_flow(folder / f'm{mask:03d}.npz', channels, dates)
        i2, qd2, qr2, mf2 = design(flow, head)
        fixed = daily_power(flow[i0], qd0, qr0, head[i0], mf0)
        planned = daily_power(flow[i2], qd2, qr2, head[i2], mf2)
        completed = daily_power(baseline[i2], qd2, qr2, head[i2], mf2)
        scores = [(p.sum() / total_base - 1) * 100 for p in (fixed, planned, completed)]
        q80, q90 = np.percentile(flow[outlet], [20, 10])
        planned_rank = i2[np.argsort(-planned.sum(axis=1), kind='stable')[:10]]
        top10[mask] = set(planned_rank)
        rows.append({
            'mask': mask,
            '保留站數k': bin(mask).count('1'),
            '高山站分組': group(mask),
            **{f'{scenario}_總偏差_pct': value for scenario, value in zip(SCENARIOS, scores)},
            '規劃電廠_場址數': len(i2),
            '規劃電廠_前十名與自身基準重疊': len(top10[mask] & base_top10),
            'PBIAS_台東大橋_pct': (flow[outlet].sum() / baseline[outlet].sum() - 1) * 100,
            'Q80_台東大橋_偏差_pct': (q80 / q80_base - 1) * 100,
            'Q90_台東大橋_偏差_pct': (q90 / q90_base - 1) * 100,
        })
    return pd.DataFrame(rows), top10


def statistics(data):
    sample = data[data['mask'] != 511]
    rows = []
    for scenario in SCENARIOS:
        metric = f'{scenario}_總偏差_pct'
        for mode in MODES:
            values = sample[f'{metric}_{mode}']
            medians = sample.assign(value=values).groupby('高山站分組')['value'].median().reindex(GROUPS)
            fit = pd.DataFrame({'error': values.abs(), 'k': sample['保留站數k'], 'g': sample['高山站分組']})
            terms = anova_lm(ols('error ~ C(k) + C(g)', fit).fit(), typ=2)
            residual = terms.loc['Residual', 'sum_sq']
            rows.append({
                '情境': scenario, '基準': mode,
                **medians.round(3).to_dict(),
                'R2站數': ols('error ~ C(k)', fit).fit().rsquared,
                'R2配置': ols('error ~ C(g)', fit).fit().rsquared,
                '偏eta2站數': terms.loc['C(k)', 'sum_sq'] / (terms.loc['C(k)', 'sum_sq'] + residual),
                '偏eta2配置': terms.loc['C(g)', 'sum_sq'] / (terms.loc['C(g)', 'sum_sq'] + residual),
            })
        corr = sample[f'{metric}_{MODES[0]}'].corr(sample[f'{metric}_{MODES[1]}'])
        rows.append({'情境': scenario, '基準': '兩基準逐組相關', '逐組 Pearson r': corr})
    return pd.DataFrame(rows).round(3)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--runs', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    raw = ANALYSIS.parent / 'RawData/RawData(claude整理)'
    attr = pd.read_csv(raw / 'gis/河段屬性_295個.csv').sort_values('channel')
    channels = attr['channel'].to_numpy()
    dates = pd.date_range('2017-01-01', '2023-07-01').strftime('%Y-%m-%d').to_numpy()
    head = attr['水頭_m'].to_numpy(float)
    masks = sorted(pd.read_csv(ANALYSIS / 'e10_tread/e10_masks.csv')['mask'].astype(int))
    original, top0 = summarize_mode(args.runs / 'original', masks, channels, dates, head)
    reconstructed, top1 = summarize_mode(args.runs / 'reconstructed', masks, channels, dates, head)
    keys = ['mask', '保留站數k', '高山站分組']
    paired = original.merge(reconstructed, on=keys, suffixes=tuple(f'_{x}' for x in MODES), validate='one_to_one')
    paired['兩土壤同組_規劃前十名重疊'] = paired['mask'].map(lambda mask: len(top0[mask] & top1[mask]))
    assert len(paired) == 72
    student = pd.read_csv(ANALYSIS / 'e10_tread/E10_三情境_逐組.csv').set_index('mask')
    assert set(student.index) == set(masks)
    computed = original.set_index('mask')
    deltas = pd.DataFrame(index=computed.index)
    for scenario in SCENARIOS:
        metric = f'{scenario}_總偏差_pct'
        deltas[f'{scenario}_重跑原土壤減既有紀錄_百分點'] = computed[metric] - student[f'{metric}_原基準']
    deltas['場址數_重跑原土壤減既有紀錄'] = computed['規劃電廠_場址數'] - student['規劃電廠_場址數_原基準']

    args.output.mkdir(parents=True, exist_ok=False)
    paired.to_csv(args.output / '土壤E10_逐組.csv', index=False, encoding='utf-8-sig')
    summary = statistics(paired)
    summary.to_csv(args.output / '土壤E10_四組中位數與ANOVA.csv', index=False, encoding='utf-8-sig')
    deltas.to_csv(args.output / '土壤E10_原土壤與既有結果核對.csv', encoding='utf-8-sig')
    print(summary.to_string(index=False))
    print('原土壤與既有紀錄最大絕對差：')
    print(deltas.abs().max().to_string())


if __name__ == '__main__':
    main()
