"""Recalculate the ET regression from the archived student output and verify rerun cases."""
from argparse import ArgumentParser
import csv
from pathlib import Path
import statistics

COLUMNS = {
    'precip_mm_yr': ('流域年平均雨量_mm', 'precip'),
    'et_mm_yr': ('年平均蒸發散_mm', 'et'),
    'water_yield_mm_yr': ('年平均產水量_mm（地表＋側向，不含地下水）', 'wateryld'),
}


def read_csv(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def write_csv(path, fields, rows):
    with path.open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument('--raw', type=Path, required=True, help='RawData(claude整理) path')
    p.add_argument('--rerun', type=Path, required=True, help='Independent case-level basin_wb_aa text files')
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    source = a.raw / 'results/08_各組合執行摘要/最近站.csv'
    entries = read_csv(source)
    assert len(entries) == 511 and all(r['SWAT+執行成功'] == 'True' and r['輸出天數'] == '2373' for r in entries)
    cases = {int(r['mask']): {col: float(r[inputs[0]]) for col, inputs in COLUMNS.items()} for r in entries}
    assert set(cases) == set(range(1, 512))
    configurations = read_csv(a.raw / 'results/01_組合對照表_511組.csv')
    masks = {int(r['mask']): r for r in configurations if not r['最近站法_結果與此組完全相同']}
    assert len(masks) == 383 and 495 in masks and 511 not in masks
    base = cases[511]
    assert cases[495] == base
    rows = []
    for mask in sorted(masks):
        case = cases[mask]
        rows.append({'mask': mask, 'configuration': masks[mask]['高山站分組'], **case,
                     'precip_bias_pct': (case['precip_mm_yr']/base['precip_mm_yr'] - 1)*100,
                     'et_bias_pct': (case['et_mm_yr']/base['et_mm_yr'] - 1)*100})
    x, y = ([r[name] for r in rows] for name in ('precip_bias_pct', 'et_bias_pct'))
    slope, intercept = statistics.linear_regression(x,y)
    r = statistics.correlation(x,y)
    frac = base['et_mm_yr']/base['precip_mm_yr']
    summary = dict(n=len(rows), slope=slope, intercept_pct=intercept, pearson_r=r, r_squared=r*r,
                   baseline_et_over_precip=frac, water_balance_factor=(1-frac*slope)/(1-frac))
    checks = []
    for path in sorted(a.rerun.glob('m*.txt')):
        mask = int(path.stem[1:])
        assert mask in masks or mask == 511
        lines = path.read_text().splitlines()
        assert len(lines) == 4 and '61.0.2' in lines[0]
        observed = dict(zip(lines[1].split(),lines[3].split()))
        diff = {k + '_difference': float(observed[labels[1]])-cases[mask][k] for k,labels in COLUMNS.items()}
        assert all(value == 0 for value in diff.values()), (path, diff)
        checks.append({'mask':mask, **diff})
    assert len(checks) > 1 and 511 in {r['mask'] for r in checks}
    summary['n_independent_rerun_including_m511'] = len(checks)
    a.out.mkdir(parents=True, exist_ok=True)
    write_csv(a.out/'ET_383_逐組年均水平衡.csv', rows[0].keys(), rows)
    write_csv(a.out/'ET_383_迴歸摘要.csv', summary.keys(), [summary])
    write_csv(a.out/'ET_學生原表與獨立重跑核對.csv', checks[0].keys(), checks)
    write_csv(a.out/'ET_m511_基準.csv', ['mask', *base], [{'mask': 511, **base}])
    print(summary)


if __name__ == '__main__':
    main()
