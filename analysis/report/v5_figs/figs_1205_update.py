"""Redraw Fig. 6 (Xinwu spatial substitution, actual km² bar + inline labels)
and Fig. S6 (HRU area-weighted elevation difference, unified Okabe–Ito style)
at 600 dpi PNG + vector PDF, zh and en.

Usage:
  MPLCONFIGDIR=/tmp/mpl python3 analysis/report/v5_figs/figs_1205_update.py
  RGNS_LANG=en MPLCONFIGDIR=/tmp/mpl python3 analysis/report/v5_figs/figs_1205_update.py
"""
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from common import *  # noqa: F401, F403

ENC = 'utf-8-sig'
E913 = AN + 'results/E9_E13_20261120/'
EXTRA = AN + 'extra/'


def glab2(g):
    return {
        '兩站都在': T('兩站\n皆保留', 'Both\nretained'),
        '缺向陽': T('缺\n向陽', 'Xiangyang\nremoved'),
        '缺霧鹿': T('缺\n霧鹿', 'Wulu\nremoved'),
        '兩站都缺': T('兩站\n皆缺', 'Both\nremoved'),
    }[g]


def boxg(a, data, ylab):
    bp = a.boxplot(
        [data[g] for g in GROUPS],
        widths=0.55, patch_artist=True, showfliers=True,
        flierprops=dict(marker='.', ms=2.8, mec=MUTED, mfc=MUTED),
        medianprops=dict(color=INK, lw=1.15),
        whiskerprops=dict(lw=0.7), capprops=dict(lw=0.7),
    )
    for b, g in zip(bp['boxes'], GROUPS):
        b.set_facecolor(GCOL[g])
        b.set_alpha(0.55)
        b.set_edgecolor(GCOL[g])
    a.set_xticks(range(1, 5))
    a.set_xticklabels([glab2(g) for g in GROUPS])
    a.set_ylabel(ylab)
    grid(a)


def fig06_xinwu():
    """Fig. 6: Xinwu spatial substitution (S1, 255 pairs); panel (b) uses actual taken-over km²."""
    p = pd.read_csv(E913 + 'E13_新武成對.csv', encoding=ENC)
    tk = pd.read_csv(E913 + 'E13_新武接手.csv', encoding=ENC)

    fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0), gridspec_kw={'width_ratios': [1.0, 1.45]})

    # Panel (a): change in S1 |energy bias|
    boxg(
        ax[0],
        {g: p.loc[p.grp == g, 'd_abs'] for g in GROUPS},
        T('加入新武後 |偏差| 變化（百分點）', 'Change in |bias|\nafter adding Xinwu (pp)'),
    )
    ax[0].axhline(0, color=INK, lw=0.6)
    panel(ax[0], T('(a) S1 |年發電量偏差| 變化', '(a) Change in S1 |energy bias|'))

    # Panel (b): actual taken-over area (km²) stacked by previously borrowed gauge
    ENS = {
        'wulu': '霧鹿', 'xiangyang': '向陽', 'wuling': '武陵', 'dianguang': '電光',
        'luming': '鹿鳴橋', 'shangli': '上里', 'liji': '利吉', 'taitung': '臺東',
    }
    ENE = {
        'wulu': 'Wulu', 'xiangyang': 'Xiangyang', 'wuling': 'Wuling', 'dianguang': 'Dianguang',
        'luming': 'Lumingqiao', 'shangli': 'Shangli', 'liji': 'Liji', 'taitung': 'Taitung',
    }
    # Distinct, high-contrast colors for the 8 gauges
    G_COLORS = {
        'wulu':      '#2B6CB0',  # deep blue
        'xiangyang': '#D55E00',  # vermilion
        'wuling':    '#48A9A6',  # teal
        'dianguang': '#63B3ED',  # sky blue
        'luming':    '#E69F00',  # amber
        'shangli':   '#F6C97D',  # sand
        'liji':      '#666666',  # dark grey
        'taitung':   '#B0B0B0',  # light grey
    }
    TEXT_DARK = {'dianguang', 'luming', 'shangli', 'taitung', 'wuling'}

    sh = tk.groupby(['grp', 'from_'])['km2'].sum().unstack(fill_value=0)
    sh_frac = sh.div(sh.sum(axis=1), axis=0).loc[GROUPS]
    med_km2 = tk.groupby(['grp', 'mask'])['tot'].first().groupby('grp').median().loc[GROUPS]

    order = ['wulu', 'xiangyang', 'wuling', 'dianguang', 'luming', 'shangli', 'liji', 'taitung']
    left = np.zeros(4)
    for st in order:
        widths = (sh_frac[st].values * med_km2.values)
        ax[1].barh(
            range(4), widths, left=left, color=G_COLORS[st],
            height=0.58, edgecolor='white', lw=0.4,
            label=ENS[st] if ZH else ENE[st], zorder=3,
        )
        # Annotate prominent segments directly inside the bar
        for i in range(4):
            w_km = widths[i]
            pct = sh_frac[st].values[i] * 100.0
            if w_km >= 88:
                nm = ENS[st] if ZH else ENE[st]
                tc = INK if st in TEXT_DARK else 'white'
                if ZH:
                    lbl = f'{nm} {pct:.0f}%' if w_km >= 135 else f'{nm}\n{pct:.0f}%'
                    fs = 6.2
                else:
                    lbl = f'{nm} {pct:.0f}%' if (w_km >= 180 or (w_km >= 135 and len(nm) <= 6)) else f'{nm}\n{pct:.0f}%'
                    fs = 4.7 if len(nm) >= 9 and w_km < 120 else 6.1
                ax[1].text(
                    left[i] + w_km / 2, i, lbl,
                    ha='center', va='center', fontsize=fs,
                    color=tc, fontweight='medium', zorder=4,
                )
        left += widths

    # Put total median km² cleanly at the right end of each bar
    for i, g in enumerate(GROUPS):
        ax[1].text(
            med_km2[g] + 12, i, f'{med_km2[g]:.0f} km²',
            ha='left', va='center', fontsize=6.8, color=INK, fontweight='medium',
        )

    ax[1].set_yticks(range(4))
    ax[1].set_yticklabels([glab(g) for g in GROUPS])
    ax[1].invert_yaxis()
    ax[1].set_xlim(0, 810)
    ax[1].set_xlabel(T('新武接手面積中位數（km²；依原借用站分色）', 'Median area taken over by Xinwu (km²; by prior gauge)'))
    grid(ax[1], 'x')
    ax[1].legend(
        ncol=4, fontsize=6.4, frameon=False,
        loc='upper center', bbox_to_anchor=(0.48, -0.24),
        handlelength=1.1, columnspacing=1.0,
    )
    panel(ax[1], T('(b) 接手面積與原借用站組成', '(b) Taken-over area and prior-gauge share'))

    fig.tight_layout()
    save(fig, 'Fig06_xinwu_v2')


def fig_s06_elev_diff():
    """Fig. S6: HRU area-weighted elevation difference vs energy & flow bias (383 unique runs)."""
    df = pd.read_csv(EXTRA + 'A_指標與誤差_逐組.csv', encoding=ENC)
    r2df = pd.read_csv(EXTRA + 'A_相關與R2.csv', encoding=ENC)
    assert len(df) == 383

    panels = [
        (df['S2偏差_pct'].abs().values, '|S2偏差|',
         T('(a) |S2 規劃估值偏差|', '(a) |S2 planning-estimate bias|'),
         T('|S2 規劃估值偏差| (%)', '|S2 planning bias| (%)'), 'upper right'),
        (df['S3偏差_pct'].values, 'S3偏差',
         T('(b) S3 模擬運轉偏差', '(b) S3 simulated-operation bias'),
         T('S3 模擬運轉偏差 (%)', 'S3 operation bias (%)'), 'lower left'),
        (df['台東大橋PBIAS_pct'].abs().values, '|流量PBIAS|',
         T('(c) |臺東大橋 PBIAS|', '(c) |Taitung Bridge PBIAS|'),
         T('|臺東大橋 PBIAS| (%)', '|Taitung Br. PBIAS| (%)'), 'upper right'),
        (df['台東大橋Q80偏差_pct'].abs().values, '|Q80偏差|',
         T('(d) |臺東大橋 Q80 偏差|', '(d) |Taitung Bridge Q80 bias|'),
         T('|臺東大橋 Q80 偏差| (%)', '|Taitung Br. Q80 bias| (%)'), 'upper right'),
    ]

    x_all = df['面積加權高程差_m'].values
    xs = np.linspace(x_all.min(), x_all.max(), 50)

    fig, axes = plt.subplots(2, 2, figsize=(7.2, 4.9), sharex=True)
    for idx, (ax, (yv, r2key, title, ylab, boxloc)) in enumerate(zip(axes.flat, panels)):
        for g in GROUPS:
            m = (df['高山站分組'] == g).values
            ax.scatter(x_all[m], yv[m], s=11, color=GCOL[g], alpha=0.72, lw=0, zorder=3)
        b = np.polyfit(x_all, yv, 1)
        ax.plot(xs, np.polyval(b, xs), color='#222222', ls='--', lw=0.95, zorder=4)

        r2_elev = r2df[(r2df['結果指標'] == r2key) & (r2df['解釋指標'] == '面積加權高程差_m')]['R2'].values[0]
        r2_cfg = r2df[(r2df['結果指標'] == r2key) & (r2df['解釋指標'] == '配置四組')]['R2'].values[0]

        if boxloc == 'upper right':
            tx, ty, ha, va = 0.97, 0.95, 'right', 'top'
        else:
            tx, ty, ha, va = 0.03, 0.06, 'left', 'bottom'
        ax.text(
            tx, ty,
            T(f'高程差 R² = {r2_elev:.3f}\n配置四組 R² = {r2_cfg:.3f}',
              f'Elev. diff. R² = {r2_elev:.3f}\nConfig. group R² = {r2_cfg:.3f}'),
            transform=ax.transAxes, ha=ha, va=va, fontsize=6.6,
            bbox=dict(fc='white', ec='#cccccc', lw=0.5, boxstyle='round,pad=0.28'),
            zorder=5,
        )

        # Label m128 outlier on panel (a) for immediate visual clarity
        if idx == 0:
            i128 = int(np.argmin(x_all))
            ax.annotate(
                'm128', xy=(x_all[i128], yv[i128]), xytext=(x_all[i128] + 180, yv[i128] - 3),
                fontsize=6.4, color=MUTED, va='center',
                arrowprops=dict(arrowstyle='-', color=MUTED, lw=0.5),
            )

        grid(ax, 'both')
        ax.set_ylabel(ylab)
        panel(ax, title)
        if idx >= 2:
            ax.set_xlabel(T('HRU 面積加權高程差（m，點高程 − 指派站高程）',
                            'HRU area-weighted elevation diff. (m, point − gauge)'))

    handles = [
        Line2D([], [], marker='o', ls='', color=GCOL[g], ms=4.5, label=glab(g)) for g in GROUPS
    ] + [
        Line2D([], [], color='#222222', ls='--', lw=0.95, label=T('一元線性迴歸', 'Linear OLS'))
    ]
    fig.legend(
        handles=handles, loc='upper center', ncol=5, frameon=False,
        bbox_to_anchor=(0.5, 1.01), fontsize=7.2,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    save(fig, 'FigS06_elev_diff')


if __name__ == '__main__':
    fig06_xinwu()
    fig_s06_elev_diff()
