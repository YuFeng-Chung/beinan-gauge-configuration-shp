"""Redraw Fig. S5 (Shangli TReAD replacement, E6) and Fig. S18 (yearly Q80 error, E4)
in RGNS V5 style (600 dpi PNG + vector PDF, zh & en).

Usage:
  MPLCONFIGDIR=/tmp/mpl python3 analysis/report/v5_figs/figs_supp_s5_s18.py
  RGNS_LANG=en MPLCONFIGDIR=/tmp/mpl python3 analysis/report/v5_figs/figs_supp_s5_s18.py
"""
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from common import *  # noqa: F401, F403

# common.py already sets a macOS/Linux CJK font list with DejaVu Sans fallback.

ENC = 'utf-8-sig'


def fig_s5_tread_shangli():
    """Fig. S5: Taitung Bridge PBIAS before/after TReAD replacement & annual rainfall ratio."""
    obs = pd.read_csv(RAW + '官方數據/03_台東大橋_整理後日流量/TaitungBr_2015-2023_cleaned.csv', encoding=ENC)
    obs['date'] = pd.to_datetime(obs['Date'], format='%d/%m/%Y').dt.strftime('%Y-%m-%d')
    obs['obs'] = pd.to_numeric(obs['Value'], errors='coerce')
    obs.loc[obs['obs'] < 0, 'obs'] = np.nan

    base = pd.read_csv(RAW + 'results/03_台東大橋cha001_逐日流量/最近站_cms.csv', encoding=ENC, usecols=['日期', 'm511'])
    sh = pd.read_csv(RAW + 'model/07_診斷測試_水平衡與TReAD/上里負責區換TReAD_台東大橋cha001_日流量.csv', encoding=ENC)
    al = pd.read_csv(RAW + 'model/07_診斷測試_水平衡與TReAD/全流域換TReAD_台東大橋cha001_日流量.csv', encoding=ENC)

    m = (base.rename(columns={'日期': 'date', 'm511': 'base'})
         .merge(sh.rename(columns={'flo_out_cms': 'shangli'}), on='date')
         .merge(al.rename(columns={'flo_out_cms': 'all_tread'}), on='date')
         .merge(obs[['date', 'obs']], on='date', how='left')
         .dropna(subset=['obs']))

    pbias = [(m[c].sum() - m['obs'].sum()) / m['obs'].sum() * 100 for c in ('base', 'shangli', 'all_tread')]

    ratio_df = pd.read_csv(RAW + 'model/06_上里負責區_TReAD日雨量/上里負責區_年雨量比較.csv', encoding=ENC)
    ratio_df = ratio_df[(ratio_df['年'] >= 2017) & (ratio_df['年'] <= 2022)].sort_values('年')

    fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.75), gridspec_kw={'width_ratios': [1.0, 1.2]})

    # Panel (a): Outlet PBIAS
    x0 = np.arange(3)
    cols0 = ['#56B4E9', '#0072B2', '#004B7A']
    bars0 = ax[0].bar(x0, pbias, width=0.52, color=cols0, zorder=3)
    for b, val in zip(bars0, pbias):
        ax[0].text(b.get_x() + b.get_width() / 2, val - 1.8, f'{val:.1f}%',
                   ha='center', va='top', fontsize=7.2, color=INK, fontweight='medium')
    ax[0].axhline(0, color=INK, lw=0.6)
    ax[0].set_xticks(x0)
    ax[0].set_xticklabels([
        T('九站基準', 'Nine-gauge\nbaseline'),
        T('上里區換\nTReAD', 'Shangli zone\nTReAD'),
        T('全流域換\nTReAD', 'Whole-basin\nTReAD'),
    ])
    ax[0].set_ylim(-59, 2)
    ax[0].set_ylabel(T('臺東大橋 PBIAS（%，對實測）', 'Taitung Bridge PBIAS vs. obs. (%)'))
    grid(ax[0], 'y')
    panel(ax[0], T('(a) 換用 TReAD 雨量後總水量偏差', '(a) Outlet PBIAS with TReAD rainfall'))

    # Panel (b): Annual rainfall ratio (TReAD / Shangli)
    x1 = np.arange(len(ratio_df))
    vals1 = ratio_df['比值_TReAD除以上里站'].values
    bars1 = ax[1].bar(x1, vals1, width=0.56, color='#0072B2', zorder=3)
    for b, val in zip(bars1, vals1):
        ax[1].text(b.get_x() + b.get_width() / 2, val + 0.035, f'{val:.2f}',
                   ha='center', va='bottom', fontsize=7.0, color=INK)
    ax[1].axhline(1.0, color=MUTED, ls='--', lw=0.8, zorder=2)
    ax[1].set_xticks(x1)
    ax[1].set_xticklabels(ratio_df['年'].astype(int))
    ax[1].set_ylim(0, 1.98)
    ax[1].set_ylabel(T('TReAD ÷ 上里站年雨量', 'Annual rainfall ratio (TReAD / Shangli)'))
    grid(ax[1], 'y')
    panel(ax[1], T('(b) 上里負責山區（平均海拔 1,534 m）逐年雨量比', '(b) Shangli mountain zone (mean 1,534 m)'))

    fig.tight_layout()
    save(fig, 'FigS05_tread_shangli')
    print('S5 PBIAS:', [round(v, 2) for v in pbias], 'Ratios:', [round(v, 2) for v in vals1])


def fig_s18_yearly_q80():
    """Fig. S18: 2017–2022 yearly Taitung Bridge Q80 relative bias medians (383 unique runs)."""
    df = pd.read_csv(RAW + 'results/03_台東大橋cha001_逐日流量/最近站_cms.csv', encoding=ENC)
    df['year'] = pd.to_datetime(df['日期']).dt.year

    # 383 unique non-reference runs: exclude masks where both Liji (bit 1 = 2) and Taitung (bit 4 = 16) are retained
    unique_masks = [mk for mk in range(1, 511) if not ((mk & 2) and (mk & 16))]
    assert len(unique_masks) == 383

    def grp_of(mk):
        wulu = bool(mk & (1 << 6))
        xy = bool(mk & (1 << 7))
        if wulu and xy:
            return '兩站都在'
        if wulu and not xy:
            return '缺向陽'
        if not wulu and xy:
            return '缺霧鹿'
        return '兩站都缺'

    years = [2017, 2018, 2019, 2020, 2021, 2022]
    med = {g: [] for g in GROUPS}
    for y in years:
        sub = df[df['year'] == y]
        q80_ref = np.percentile(sub['m511'].values, 20)
        bucket = {g: [] for g in GROUPS}
        for mk in unique_masks:
            q80 = np.percentile(sub[f'm{mk:03d}'].values, 20)
            bucket[grp_of(mk)].append((q80 - q80_ref) / q80_ref * 100.0)
        for g in GROUPS:
            med[g].append(float(np.median(bucket[g])))

    fig, ax = plt.subplots(figsize=(5.8, 3.0))
    markers = {'兩站都在': 'o', '缺向陽': 's', '缺霧鹿': '^', '兩站都缺': 'D'}
    for g in GROUPS:
        ax.plot(years, med[g], color=GCOL[g], marker=markers[g], ms=4.5, lw=1.4, label=glab(g), zorder=3)

    ax.axhline(0, color=INK, lw=0.6, zorder=2)
    ax.set_xticks(years)
    ax.set_xlabel(T('年份', 'Year'))
    ax.set_ylabel(T('臺東大橋 Q80 誤差中位數 (%)', 'Median Taitung Bridge Q80 bias (%)'))
    ax.set_ylim(-82, 168)
    grid(ax, 'both')
    ax.legend(ncol=4, frameon=False, fontsize=7.0, loc='upper left')
    fig.tight_layout()
    save(fig, 'FigS18_yearly_Q80')
    print('S18 yearly Q80 medians (383 unique runs):')
    for g in GROUPS:
        print(' ', g, [round(v, 1) for v in med[g]])


if __name__ == '__main__':
    fig_s5_tread_shangli()
    fig_s18_yearly_q80()
