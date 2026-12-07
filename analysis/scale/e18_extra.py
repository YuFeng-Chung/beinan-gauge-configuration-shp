"""E18 補充指標：流量層（出口 PBIAS、Q80、Q90 相對各自 m511）、誤差放大斜率、規劃場址數。
原始版取學生 results/03 台東大橋逐日流量（511 組）；放大版取 run_scale 的 npz。
用法：python e18_extra.py <E15逐組csv> <out_c155> [<out_c130> ...]
"""
import sys, glob, re
from pathlib import Path
import numpy as np, pandas as pd

AN = Path(__file__).resolve().parent.parent
REF = AN.parent / 'RawData/RawData(claude整理)/results/03_台東大橋cha001_逐日流量/最近站_cms.csv'
G = ['兩站都在', '缺向陽', '缺霧鹿', '兩站都缺']


def group(m):
    return {(1, 1): '兩站都在', (1, 0): '缺向陽', (0, 1): '缺霧鹿', (0, 0): '兩站都缺'}[(m >> 6 & 1, m >> 7 & 1)]


def flow_metrics(q, b):
    return dict(出口PBIAS=(q.sum() / b.sum() - 1) * 100,
                Q80誤差=(np.percentile(q, 20) / np.percentile(b, 20) - 1) * 100,
                Q90誤差=(np.percentile(q, 10) / np.percentile(b, 10) - 1) * 100)


def slope(x, y):  # 過原點迴歸
    return float((x * y).sum() / (x * x).sum())


def table(version, outlet, masks, rain):
    b = outlet[511]
    rows = [dict(版本=version, mask=m, 組別=group(m), 面雨量偏差=rain[m], **flow_metrics(outlet[m], b)) for m in masks if m != 511]
    return pd.DataFrame(rows)


def summarize(t):
    out = []
    for v, d in t.groupby('版本', sort=False):
        r = dict(版本=v)
        for col in ['出口PBIAS', 'Q80誤差', 'Q90誤差']:
            med = d.groupby('組別')[col].median().reindex(G)
            r.update({f'{col}_{g}': round(med[g], 1) for g in G})
        r['斜率_雨量到流量'] = round(slope(d.面雨量偏差, d.出口PBIAS), 2)
        r['斜率_雨量到Q80'] = round(slope(d.面雨量偏差, d.Q80誤差), 2)
        out.append(r)
    return pd.DataFrame(out)


def main():
    e15, *outs = sys.argv[1:]
    rain = pd.read_csv(e15, encoding='utf-8-sig').set_index('mask')['面雨量偏差_pct_未率定'].to_dict()
    rain[511] = 0.0
    masks = sorted(pd.read_csv(AN / 'e10_tread/e10_masks.csv')['mask'].astype(int))
    ref = pd.read_csv(REF, parse_dates=['日期']).set_index('日期')
    ref = ref.loc['2017-01-01':'2023-07-01']
    parts = [table('原始', {m: ref[f'm{m:03d}'].to_numpy() for m in masks}, masks, rain)]
    for o in outs:
        npz = glob.glob(f'{o}/c*p*/m*.npz')
        c = re.search(r'c(\d)p(\d+)', npz[0]).group(0).replace('p', '.')
        outlet = {}
        for f in npz:
            z = np.load(f)
            outlet[int(re.search(r'm(\d{3})', f).group(1))] = z['flow'][list(z['channels']).index('cha001')]
        parts.append(table(f'放大{c}', outlet, masks, rain))
    t = pd.concat(parts)
    s = summarize(t)
    dest = Path(outs[0]).parent / 'E18_流量層'
    dest.mkdir(exist_ok=True)
    t.to_csv(dest / 'E18_流量層_逐組.csv', index=False, encoding='utf-8-sig')
    s.to_csv(dest / 'E18_流量層_四組中位數與斜率.csv', index=False, encoding='utf-8-sig')
    print(s.T.to_string())


if __name__ == '__main__':
    main()
