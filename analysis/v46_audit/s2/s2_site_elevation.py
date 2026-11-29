"""Rebuild the nearest-gauge S2 site-elevation figure using the original model outputs."""
from argparse import ArgumentParser
from io import BytesIO
from pathlib import Path
import re
import sys
from zipfile import ZipFile

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

GROUPS = ('兩站都在', '缺向陽', '缺霧鹿', '兩站都缺')
LABELS = ('Both gauges retained', 'Xiangyang missing', 'Wulu missing', 'Both gauges missing')
COLORS = ('#40738f', '#1d6b64', '#a45128', '#855086')


def load_case(archive, member):
    with np.load(BytesIO(archive.read(member))) as case:
        channels = np.asarray(case['channels'], dtype=str)
        flow = case['flow'].astype(float)
        dates = np.asarray(case['dates'], dtype=str)
    assert flow.shape == (295, 2373) and len(set(channels)) == 295
    np.testing.assert_array_equal(dates, pd.date_range('2017-01-01', '2023-07-01').strftime('%Y-%m-%d'))
    return channels, flow


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument('--project', type=Path, required=True)
    cli.add_argument('--out', type=Path, required=True)
    args = cli.parse_args()
    project = args.project.resolve()
    raw = project / 'RawData/RawData(claude整理)'
    sys.path.insert(0, str(project / 'analysis/e10_tread'))
    from e10_three import daily_power, design
    args.out.mkdir(parents=True, exist_ok=True)

    attr = pd.read_csv(raw / 'gis/河段屬性_295個.csv').set_index('channel', verify_integrity=True)
    base_sites = pd.read_csv(raw / 'results/04_候選場址79個_屬性表.csv').set_index('channel', verify_integrity=True)
    listed = pd.read_csv(project / 'analysis/redesign/out_sites/01_最近站_場址_兩口徑.csv').set_index('mask', verify_integrity=True)
    masks = set(listed.index[~listed['最近站重複組']])
    assert len(masks) == 383 and 495 in masks and 511 not in masks
    archives = sorted((raw / 'results/07_全河段逐日流量_295河段/01_最近站').glob('*.zip'))
    assert len(archives) == 3
    matches = []
    for path in archives:
        with ZipFile(path) as z:
            matches.extend((path, name) for name in z.namelist() if re.search(r'm511\.npz$', name))
    [(base_path, base_member)] = matches
    with ZipFile(base_path) as z:
        channels, b = load_case(z, base_member)
    head = attr.loc[channels, '水頭_m'].to_numpy(float)
    factor = 24 / (2373 / 365.25) / 1000
    bi, bqd, bqr, bmf = design(b, head)
    b_energy = daily_power(b[bi], bqd, bqr, head[bi], bmf).sum(1) * factor
    baseline = pd.Series(b_energy, index=channels[bi])
    assert len(baseline) == 79 and set(baseline.index) == set(base_sites.index)
    np.testing.assert_allclose(baseline.loc[base_sites.index], base_sites['基準年發電量_MWh'], rtol=2e-4)
    assert min(baseline) > 0

    rows = []
    validated = set()
    maximum_difference = 0
    for path in archives:
        with ZipFile(path) as z:
            for name in z.namelist():
                match = re.search(r'm(\d{3})\.npz$', name)
                if not match or (mask := int(match[1])) not in masks:
                    continue
                assert mask not in validated
                current_channels, q = load_case(z, name)
                np.testing.assert_array_equal(current_channels, channels)
                si, sqd, sqr, smf = design(q, head)
                planned = pd.Series(daily_power(q[si], sqd, sqr, head[si], smf).sum(1) * factor,
                                    index=channels[si])
                reference = listed.loc[mask]
                diff = abs((planned.sum() / baseline.sum() - 1) * 100 - reference['規劃電廠_總偏差_pct'])
                maximum_difference = max(maximum_difference, diff)
                assert len(planned) == reference['規劃電廠_場址數'] and diff < 1e-8, mask
                shared_energy = planned.reindex(baseline.index)
                common = shared_energy.notna()
                rho = spearmanr(baseline[common], shared_energy[common]).statistic
                np.testing.assert_allclose(rho, reference['規劃電廠_共同場址排名rho'], atol=1e-10)
                if mask == 495:
                    assert diff < 1e-8
                    np.testing.assert_array_equal(q, b)
                for channel, annual in shared_energy.items():
                    rows.append({'mask': mask, 'configuration': reference['高山站分組'], 'channel': channel,
                                 'upstream_elevation_m': base_sites.at[channel, '上游集水區平均海拔_m'],
                                 'baseline_mwh_yr': baseline[channel], 'selected': pd.notna(annual),
                                 's2_mwh_yr': annual,
                                 's2_deviation_pct': (annual / baseline[channel] - 1) * 100})
                validated.add(mask)
        print(f'{len(validated)}/{len(masks)} masks validated', flush=True)
    assert validated == masks and len(rows) == 383 * 79
    raw_data = pd.DataFrame(rows)
    data = raw_data.groupby(['configuration', 'channel', 'upstream_elevation_m'], as_index=False).agg(
        n_masks=('mask', 'size'), n_selected=('selected', 'sum'), median_s2_pct=('s2_deviation_pct', 'median'))
    data['selection_pct'] = 100 * data['n_selected'] / data['n_masks']
    stats = []
    for group in GROUPS:
        selected = data.loc[data.configuration == group, ['upstream_elevation_m', 'median_s2_pct']].dropna()
        n_masks = int(data.loc[data.configuration == group, 'n_masks'].iat[0])
        stats.append({'configuration': group, 'n_masks': n_masks, 'n_sites': len(selected),
                      'rho_elevation_vs_median_s2': spearmanr(selected.iloc[:, 0], selected.iloc[:, 1]).statistic})

    fig, axes = plt.subplots(2, 2, figsize=(8.6, 6.2), sharex=True, sharey=True, layout='constrained')
    for j, (ax, group, label, color, stat) in enumerate(zip(axes.flat, GROUPS, LABELS, COLORS, stats)):
        ss = data[data.configuration == group].dropna(subset=['median_s2_pct']).sort_values('selection_pct')
        ax.axhline(0, color='#7a8390', lw=.8, zorder=0)
        ax.scatter(ss.upstream_elevation_m, ss.median_s2_pct, s=16+35*ss.selection_pct/100,
                   c=color, alpha=.74, linewidths=.35, edgecolors='#ffffff')
        ax.set_title(f"{chr(97+j)})  {label}", loc='left', fontsize=10.5, fontweight='semibold')
        ax.text(.04, .94, f"Spearman ρ = {stat['rho_elevation_vs_median_s2']:+.2f}  ·  {stat['n_sites']} sites",
                transform=ax.transAxes, va='top', fontsize=8,
                bbox={'facecolor':'white', 'edgecolor':'none', 'alpha':.8, 'pad':2})
        ax.set_axisbelow(True)
        ax.grid(axis='y', color='#dfe4e8', linewidth=.6)
        ax.spines[['top', 'right']].set_visible(False)
        ax.tick_params(labelsize=8)
        if j >= 2:
            ax.set_xlabel('Mean upstream catchment elevation (m)', fontsize=9)
        if j % 2 == 0:
            ax.set_ylabel('Median S2 energy deviation (%)', fontsize=9)
    fig.savefig(args.out / 'FigS15b_S2_site_elevation.png', dpi=350, facecolor='white')
    plt.close(fig)
    raw_data.to_csv(args.out / 'S2_逐組逐場址.csv', index=False, encoding='utf-8-sig')
    data.to_csv(args.out / 'S2_配置別逐場址中位數.csv', index=False, encoding='utf-8-sig')
    pd.DataFrame(stats).to_csv(args.out / 'S2_海拔相關彙整.csv', index=False, encoding='utf-8-sig')
    print(f'Verified {len(masks)} masks, {len(baseline)} baseline sites, max total deviation difference {maximum_difference:.3g} pp.')
    print(pd.DataFrame(stats).to_string(index=False))


if __name__ == '__main__':
    main()
