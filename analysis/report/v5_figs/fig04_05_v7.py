"""Fig. 4 and Fig. 5, v7 (2026-11-27, claude-chat). Replaces fig04()/fig05() in figs_main.py.
Fig. 4: main text shows only the 510-mask population (S2, S3); the share of subsets with both key
mountain gauges retained is a separate strip under each panel (0–100 %, 50 % line), and the 6→7
threshold is annotated. The 383-run version goes to the supplement (FigS_threshold383).
Fig. 5: 台東 → 臺東; stations still ordered by S3 share.
Usage: python fig04_05_v7.py ; RGNS_LANG=en python fig04_05_v7.py
"""
from common import *
import numpy as np, pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

enc = 'utf-8-sig'
OS = AN + 'redesign/out_stats/'
SC = {'S1': 'S1既有電廠', 'S2': 'S2規劃電廠', 'S3': 'S3完工情境'}
SCN = {'S1': T('S1 固定設計', 'S1 fixed design'), 'S2': T('S2 規劃估值', 'S2 planning estimate'),
       'S3': T('S3 模擬運轉', 'S3 simulated operation')}
POP = {'510': ('全部510組', T('全部 510 個遮罩', 'All 510 masks')),
       '383': ('去重383組', T('383 個不重複模擬', '383 unique runs'))}
BAR = '#cfcfcf'; BAR_HI = '#8c8c8c'


def threshold_fig(popkey, name, scen=('S2', 'S3')):
    t = pd.read_csv(OS + 'T2_假門檻_三情境兩母體.csv', encoding=enc)
    pop, plab = POP[popkey]
    fig = plt.figure(figsize=(7.2, 3.9))
    gs = fig.add_gridspec(2, len(scen), height_ratios=[4, 1.25], hspace=0.08, wspace=0.22)
    for j, s in enumerate(scen):
        d = t[(t['母體'] == pop) & (t['情境'] == SC[s])]
        sh = d[d['組'] == '兩站都在比例_pct'].sort_values('k').set_index('k')['中位數']
        cross = int(sh[sh >= 50].index.min())            # first k with share >= 50 %
        a = fig.add_subplot(gs[0, j]); b = fig.add_subplot(gs[1, j], sharex=a)
        # threshold band
        for ax_ in (a, b):
            ax_.axvspan(cross - 1, cross, color='#fff3d6', zorder=0, lw=0)
        for g in GROUPS:
            dd = d[d['組'] == g].sort_values('k')
            a.plot(dd.k, dd['中位數'], color=GCOL[g], lw=1.3, marker='o', ms=3, zorder=3)
        dd = d[d['組'] == '不分組'].sort_values('k')
        a.plot(dd.k, dd['中位數'], color='#111', lw=1.5, ls='--', zorder=4)
        y0 = float(dd.set_index('k')['中位數'][cross - 1]); y1 = float(dd.set_index('k')['中位數'][cross])
        ymax = a.get_ylim()[1]
        a.annotate(T(f'不分組中位數\n{y0:.1f}% → {y1:.1f}%', f'All subsets\n{y0:.1f}% → {y1:.1f}%'),
                   xy=(cross - 0.5, (y0 + y1) / 2), xytext=(7.55, ymax * 0.62),
                   fontsize=6.8, color='#111', ha='center', va='center',
                   arrowprops=dict(arrowstyle='-|>', lw=0.6, color='#111', mutation_scale=6))
        grid(a); a.tick_params(labelbottom=False)
        a.set_ylabel(T('|年發電量偏差| 中位數 (%)', 'Median |energy bias| (%)') if j == 0 else '')
        panel(a, f"({'ab'[j]}) {plab}｜{SCN[s]}" if ZH else f"({'ab'[j]}) {plab} | {SCN[s]}")
        # share strip
        cols = [BAR_HI if k in (cross - 1, cross) else BAR for k in sh.index]
        b.bar(sh.index, sh.values, width=0.55, color=cols, zorder=2)
        for k, v in sh.items():
            if v > 0:
                b.text(k, v + 4, f'{v:.0f}', ha='center', va='bottom', fontsize=6.2,
                       color='#111' if k in (cross - 1, cross) else MUTED)
        b.axhline(50, color='#555', lw=0.6, ls=':', zorder=3)
        b.text(0.62, 53, '50%', fontsize=6, color='#555', va='bottom')
        b.set_ylim(0, 125); b.set_yticks([0, 50, 100]); b.set_xlim(0.5, 8.5); b.set_xticks(range(1, 9))
        b.tick_params(labelsize=6.5)
        b.set_ylabel(T('兩站皆保留\n比例 (%)', 'Both retained\n(%)') if j == 0 else '', fontsize=7)
        b.set_xlabel(T('保留站數', 'Number of retained gauges'))
    h = ([Line2D([], [], color='#111', lw=1.5, ls='--', label=T('不分組', 'All subsets'))] +
         [Line2D([], [], color=GCOL[g], lw=1.3, marker='o', ms=3.5, label=glab(g)) for g in GROUPS] +
         [Patch(color='#fff3d6', label=T('門檻區間（比例跨過 50%）', 'Threshold (share crosses 50%)'))])
    fig.legend(handles=h, loc='lower center', ncol=6, fontsize=6.8, frameon=False, bbox_to_anchor=(0.5, 0.0))
    fig.subplots_adjust(left=0.08, right=0.99, top=0.93, bottom=0.17)
    save(fig, name)


def fig05():
    t = pd.read_csv(OS + 'T3_Shapley_三情境.csv', encoding=enc)
    t['站'] = t['站'].replace({'台東': '臺東'})
    p = t.pivot(index='站', columns='情境', values='占比_pct')
    order = p[SC['S3']].sort_values().index.tolist()
    ENS = {'電光': 'Dianguang', '利吉': 'Liji', '鹿鳴橋': 'Lumingqiao', '上里': 'Shangli', '臺東': 'Taitung',
           '武陵': 'Wuling', '霧鹿': 'Wulu', '向陽': 'Xiangyang', '新武': 'Xinwu'}
    ELEV = {'電光': 220, '利吉': 130, '鹿鳴橋': 195, '上里': 274, '臺東': 31, '武陵': 288, '霧鹿': 925,
            '向陽': 2362, '新武': 465}
    fig, ax = plt.subplots(figsize=(4.6, 3.4))
    y = np.arange(len(order)); hh = 0.26
    cols = {'S1': '#BBBBBB', 'S2': '#0072B2', 'S3': '#D55E00'}
    for k, s in enumerate(['S1', 'S2', 'S3']):
        ax.barh(y + (k - 1) * hh, p.loc[order, SC[s]], height=hh, color=cols[s], label=SCN[s], zorder=3)
    ax.set_yticks(y); ax.set_yticklabels([f"{(st if ZH else ENS[st])} ({ELEV[st]:,} m)" for st in order])
    ax.axvline(0, color=INK, lw=0.6); grid(ax, 'x')
    ax.set_xlabel(T('Shapley 占比 (%)', 'Shapley share (%)'))
    h, l = ax.get_legend_handles_labels()
    ax.legend(h[::-1], l[::-1], frameon=False, loc='lower right', fontsize=7)
    fig.tight_layout(); save(fig, 'Fig05_shapley_v7')


if __name__ == '__main__':
    threshold_fig('510', 'Fig04_threshold_v7')
    threshold_fig('383', 'FigS_threshold383_v7')
    fig05()
