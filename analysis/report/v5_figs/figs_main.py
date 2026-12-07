"""Main-text data figures 3–12 for RGNS V5 (zh/en via RGNS_LANG)."""
from common import *
import numpy as np, pandas as pd, sys
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

enc = 'utf-8-sig'
OS = AN + 'redesign/out_stats/'; SITES = AN + 'redesign/out_sites/'; E913 = AN + 'results/E9_E13_20261120/'
SC = {'S1': 'S1既有電廠', 'S2': 'S2規劃電廠', 'S3': 'S3完工情境'}
SCN = {'S1': T('S1 固定設計', 'S1 fixed design'), 'S2': T('S2 規劃估值', 'S2 planning estimate'), 'S3': T('S3 模擬運轉', 'S3 simulated operation')}
glegend = lambda: [Line2D([], [], color=GCOL[g], lw=1.6, marker='o', ms=3.5, label=glab(g)) for g in GROUPS]

# unique nearest-neighbour population (383) and site table
site = pd.read_csv(SITES + '01_最近站_場址_兩口徑.csv', encoding=enc)
u383 = site[(~site['最近站重複組']) & (site['mask'] != 511)].copy()
assert len(u383) == 383

def fig03():
    o = pd.read_csv(RAW + '官方數據/03_台東大橋_整理後日流量/TaitungBr_2015-2023_cleaned.csv', encoding=enc)
    o['Date'] = pd.to_datetime(o.Date, dayfirst=True); o = o.set_index('Date').Value
    s = pd.read_csv(RAW + 'results/03_台東大橋cha001_逐日流量/最近站_cms.csv', encoding=enc, usecols=['日期', 'm511'], parse_dates=['日期']).set_index('日期')
    d = pd.concat([s, o.rename('obs')], axis=1, sort=True).loc['2017-01-01':'2023-07-01']
    d.loc[d.obs <= 0, 'obs'] = np.nan
    v = d.dropna()
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.6), gridspec_kw={'width_ratios': [2.3, 1]})
    ax[0].plot(d.index, d.obs, color='#222', lw=0.55, label=T('實測（台東大橋）', 'Observed (Taitung Bridge)'))
    ax[0].plot(d.index, d.m511, color='#D55E00', lw=0.55, alpha=0.9, label=T('九站基準模擬（最近站法，未率定）', 'Nine-gauge simulation (nearest, uncalibrated)'))
    ax[0].set_yscale('log'); ax[0].set_ylabel(T('日流量 (m³/s)', 'Daily discharge (m³ s⁻¹)')); grid(ax[0])
    ax[0].legend(loc='upper left', frameon=False, ncol=2, fontsize=7); panel(ax[0], '(a)')
    ax[0].set_ylim(0.5, 8000)
    for c, col in (('obs', '#222'), ('m511', '#D55E00')):
        x = np.sort(v[c].values)[::-1]; p = np.arange(1, len(x) + 1) / (len(x) + 1) * 100
        ax[1].plot(p, x, color=col, lw=1.1)
    for q, lab in ((80, 'Q80'), (90, 'Q90')):
        ax[1].axvline(q, color=MUTED, lw=0.6, ls=':')
        ax[1].text(q + (-1 if q == 80 else 1), 3000, lab, fontsize=6.6, color=MUTED, ha='right' if q == 80 else 'left')
    ax[1].set_yscale('log'); ax[1].set_xlim(0, 100); ax[1].set_ylim(0.5, 8000)
    ax[1].set_xlabel(T('超越機率 (%)', 'Exceedance probability (%)')); ax[1].set_ylabel(T('流量 (m³/s)', 'Discharge (m³ s⁻¹)'))
    grid(ax[1], 'both'); panel(ax[1], '(b)')
    pb = (v.m511.sum() / v.obs.sum() - 1) * 100
    ax[1].text(3, 1.0, f'PBIAS = {pb:.1f}%\nn = {len(v):,} d', fontsize=6.8, color=INK)
    fig.tight_layout(); save(fig, 'Fig03_baseline')

def fig04():
    t = pd.read_csv(OS + 'T2_假門檻_三情境兩母體.csv', encoding=enc)
    pops = [('全部510組', T('全部 510 個遮罩', 'All 510 masks')), (t['母體'].unique()[1], T('383 個不重複模擬', '383 unique runs'))]
    fig, ax = plt.subplots(2, 2, figsize=(7.2, 4.6), sharex=True)
    for i, (pop, pl) in enumerate(pops):
        for j, s in enumerate(['S2', 'S3']):
            a = ax[i, j]; d = t[(t['母體'] == pop) & (t['情境'] == SC[s])]
            sh = d[d['組'] == '兩站都在比例_pct'].sort_values('k')
            a2 = a.twinx(); a2.bar(sh.k, sh['中位數'], width=0.5, color='#d9d9d9', zorder=0)
            a2.set_ylim(0, 250); a2.set_yticks([0, 50, 100]); a2.tick_params(labelsize=6.5, colors=MUTED)
            a2.spines['right'].set_visible(True); a2.spines['right'].set_color('#bbb')
            if j == 1: a2.set_ylabel(T('兩站皆保留比例 (%)', 'Share with both retained (%)'), fontsize=7, color=MUTED, y=0.2)
            a.set_zorder(a2.get_zorder() + 1); a.patch.set_visible(False)
            for g in GROUPS + ['不分組']:
                dd = d[d['組'] == g].sort_values('k')
                if dd.empty: continue
                if g == '不分組': a.plot(dd.k, dd['中位數'], color='#111', lw=1.4, ls='--', zorder=5)
                else: a.plot(dd.k, dd['中位數'], color=GCOL[g], lw=1.3, marker='o', ms=3)
            grid(a); a.set_xticks(range(1, 9))
            panel(a, f"({'abcd'[2 * i + j]}) {pl}｜{SCN[s]}" if ZH else f"({'abcd'[2 * i + j]}) {pl} | {SCN[s]}")
            if j == 0: a.set_ylabel(T('|年發電量偏差| 中位數 (%)', 'Median |energy bias| (%)'))
            if i == 1: a.set_xlabel(T('保留站數', 'Number of retained gauges'))
    h = [Line2D([], [], color='#111', lw=1.4, ls='--', label=T('不分組', 'All subsets'))] + glegend() + [Patch(color='#d9d9d9', label=T('兩站皆保留比例（右軸）', 'Share with both retained (right axis)'))]
    fig.legend(handles=h, loc='lower center', ncol=6, fontsize=7, frameon=False, bbox_to_anchor=(0.5, -0.01))
    fig.tight_layout(rect=(0, 0.05, 1, 1)); save(fig, 'Fig04_threshold')
    print(t['母體'].unique())

def fig05():
    t = pd.read_csv(OS + 'T3_Shapley_三情境.csv', encoding=enc)
    p = t.pivot(index='站', columns='情境', values='占比_pct')
    order = p[SC['S3']].sort_values().index.tolist()
    ENS = {'電光': 'Dianguang', '利吉': 'Liji', '鹿鳴橋': 'Lumingqiao', '上里': 'Shangli', '台東': 'Taitung', '武陵': 'Wuling',
           '霧鹿': 'Wulu', '向陽': 'Xiangyang', '新武': 'Xinwu'}
    ELEV = {'電光': 220, '利吉': 130, '鹿鳴橋': 195, '上里': 274, '台東': 31, '武陵': 288, '霧鹿': 925, '向陽': 2362, '新武': 465}
    fig, ax = plt.subplots(figsize=(4.6, 3.4))
    y = np.arange(len(order)); hh = 0.26
    cols = {'S1': '#BBBBBB', 'S2': '#0072B2', 'S3': '#D55E00'}
    for k, s in enumerate(['S1', 'S2', 'S3']):
        ax.barh(y + (k - 1) * hh, p.loc[order, SC[s]], height=hh, color=cols[s], label=SCN[s], zorder=3)
    ax.set_yticks(y); ax.set_yticklabels([f"{(st if ZH else ENS[st])} ({ELEV[st]:,} m)" for st in order])
    ax.axvline(0, color=INK, lw=0.6); grid(ax, 'x')
    ax.set_xlabel(T('Shapley 占比 (%)', 'Shapley share (%)'))
    ax.legend(frameon=False, loc='lower right', fontsize=7)
    fig.tight_layout(); save(fig, 'Fig05_shapley')

def fig06():
    rb = pd.read_csv(RAW + 'results/02_全部組合_三層指標_最近站.csv', encoding=enc)[['mask', '面雨量偏差_pct']]
    d = u383.merge(rb, on='mask')
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0))
    for a, (col, s) in zip(ax, [('規劃電廠_總偏差_pct', 'S2'), ('完工情境_總偏差_pct', 'S3')]):
        for g in GROUPS:
            dd = d[d['高山站分組'] == g]
            a.scatter(dd['面雨量偏差_pct'], dd[col], s=9, color=GCOL[g], alpha=0.75, lw=0, zorder=3)
        slopes = {}
        for side, msk in (('neg', d['面雨量偏差_pct'] < 0), ('pos', d['面雨量偏差_pct'] > 0)):
            x = d.loc[msk, '面雨量偏差_pct']; yv = d.loc[msk, col]
            b = np.polyfit(x, yv, 1); xs = np.linspace(x.min(), min(x.max(), 40), 10)  # 高估側只畫到主群集（≤ 40%），m128 另標
            a.plot(xs, np.polyval(b, xs), color='#111', lw=0.9, ls='-', zorder=4)
            slopes[side] = b[0]
        r = d.loc[d['mask'] == 128].iloc[0]
        a.annotate(T('m128（只留向陽）', 'm128 (Xiangyang only)'), (r['面雨量偏差_pct'], r[col]), xytext=(-7, 0), va='center',
                   textcoords='offset points', ha='right', fontsize=6.5, color='#444')
        a.text(0.97, 0.04 if s == 'S2' else 0.96, T(f"斜率：低估側 {slopes['neg']:+.2f}\n　　　高估側 {slopes['pos']:+.2f}", f"Slope: under {slopes['neg']:+.2f}\n          over {slopes['pos']:+.2f}"),
               transform=a.transAxes, ha='right', va='bottom' if s == 'S2' else 'top', fontsize=6.8,
               bbox=dict(fc='white', ec='#ccc', lw=0.5, boxstyle='round,pad=0.3'))
        a.axhline(0, color=MUTED, lw=0.5); a.axvline(0, color=MUTED, lw=0.5); grid(a, 'both')
        a.set_xlabel(T('流域面雨量偏差 (%)', 'Areal rainfall bias (%)'))
        a.set_ylabel(T('年發電量偏差 (%)', 'Energy bias (%)'))
        panel(a, f"({'ab'[s == 'S3']}) {SCN[s]}")
    fig.legend(handles=[Line2D([], [], marker='o', ls='', color=GCOL[g], ms=4, label=glab(g)) for g in GROUPS] +
               [Line2D([], [], color='#111', lw=0.9, label=T('分段線性迴歸（斜率）', 'Piecewise OLS (slope)'))],
               loc='lower center', ncol=5, frameon=False, bbox_to_anchor=(0.5, -0.02))
    fig.tight_layout(rect=(0, 0.08, 1, 1)); save(fig, 'Fig06_propagation')

def fig07():
    y = pd.read_csv(SITES + '01_最近站_逐年_兩口徑.csv', encoding=enc)
    y = y[(~y['最近站重複組']) & (y['mask'] != 511)]
    m = y.groupby(['高山站分組', '年']).median(numeric_only=True)
    base = y.groupby('年')['基準_年停機天數'].first()
    yrs = sorted(y['年'].unique()); yrs = [k for k in yrs if k <= 2022]
    fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.6), gridspec_kw={'width_ratios': [1.25, 1.25, 0.9]})
    for g in GROUPS[1:]:
        mm = m.loc[g].loc[yrs]
        ax[0].plot(yrs, mm['規劃電廠_年偏差_pct'], color=GCOL[g], ls='--', lw=1.1, marker='o', ms=2.5, mfc='white')
        ax[0].plot(yrs, mm['完工情境_年偏差_pct'], color=GCOL[g], ls='-', lw=1.3, marker='s', ms=2.8)
        ax[1].plot(yrs, mm['完工情境_年停機天數變化'], color=GCOL[g], lw=1.3, marker='s', ms=2.8)
    for a in ax[:2]: a.axhline(0, color=MUTED, lw=0.6); grid(a)
    ax[0].set_ylabel(T('年發電量偏差中位數 (%)', 'Median annual energy bias (%)')); panel(ax[0], T('(a) S2（虛線）與 S3（實線）', '(a) S2 (dashed), S3 (solid)'))
    ax[1].set_ylabel(T('S3 停機天數變化 (d/yr)', 'S3 change in downtime (d yr⁻¹)')); panel(ax[1], T('(b) S3 停機天數，相對同年基準', '(b) S3 downtime vs reference'))
    ax[2].bar(yrs, base.loc[yrs], color='#999', width=0.65, zorder=3); grid(ax[2])
    ax[2].set_ylabel(T('基準停機天數 (d/yr)', 'Reference downtime (d yr⁻¹)')); panel(ax[2], T('(c) 九站基準', '(c) Nine-gauge reference'))
    for a in ax: a.set_xticks(yrs); a.set_xticklabels([str(k)[2:] if False else str(k) for k in yrs], rotation=45)
    fig.legend(handles=[Line2D([], [], color=GCOL[g], lw=1.3, label=glab(g)) for g in GROUPS[1:]], loc='lower center', ncol=3,
               frameon=False, bbox_to_anchor=(0.5, -0.03))
    fig.tight_layout(rect=(0, 0.07, 1, 1)); save(fig, 'Fig07_yearly')
    print(m.loc['缺霧鹿'].loc[2020, ['規劃電廠_年偏差_pct', '完工情境_年偏差_pct', '完工情境_年停機天數變化']].round(1).to_dict())

def glab2(g):
    return {'兩站都在': T('兩站\n皆保留', 'Both\nretained'), '缺向陽': T('缺\n向陽', 'Xiangyang\nremoved'),
            '缺霧鹿': T('缺\n霧鹿', 'Wulu\nremoved'), '兩站都缺': T('兩站\n皆缺', 'Both\nremoved')}[g]

def boxg(a, data, ylab):
    bp = a.boxplot([data[g] for g in GROUPS], widths=0.55, patch_artist=True, showfliers=True,
                   flierprops=dict(marker='.', ms=2.5, mec=MUTED), medianprops=dict(color=INK, lw=1.1), whiskerprops=dict(lw=0.7), capprops=dict(lw=0.7))
    for b, g in zip(bp['boxes'], GROUPS): b.set_facecolor(GCOL[g]); b.set_alpha(0.55); b.set_edgecolor(GCOL[g])
    a.set_xticks(range(1, 5)); a.set_xticklabels([glab2(g) for g in GROUPS])
    a.set_ylabel(ylab); grid(a)

def fig08():
    d = u383
    fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.7 if ZH else 3.15))
    boxg(ax[0], {g: d.loc[d['高山站分組'] == g, '規劃電廠_共同場址排名rho'] for g in GROUPS}, T('共同場址排名 Spearman ρ', 'Spearman ρ, common sites'))
    panel(ax[0], T('(a) 排名一致性', '(a) Ranking agreement'))
    cats = list(range(6, 11)); cm = plt.cm.Greys(np.linspace(0.85, 0.2, len(cats)))
    bottom = np.zeros(4)
    for c, col in zip(cats, cm):
        val = np.array([(d.loc[d['高山站分組'] == g, '規劃電廠_前10重疊'] == c).mean() * 100 for g in GROUPS])
        ax[1].bar(range(4), val, bottom=bottom, color=col, width=0.62, label=str(c), zorder=3); bottom += val
    ax[1].set_xticks(range(4)); ax[1].set_xticklabels([glab2(g) for g in GROUPS])
    ax[1].set_ylabel(T('組合比例 (%)', 'Share of subsets (%)')); ax[1].set_ylim(0, 100); grid(ax[1])
    ax[1].legend(title=T('重疊數', 'Overlap'), ncol=1, fontsize=6.3, title_fontsize=6.5, frameon=False,
                 loc='center left', bbox_to_anchor=(1.0, 0.5), handlelength=1.0)
    panel(ax[1], T('(b) 前 10 名與基準重疊', '(b) Top-10 overlap with reference'))
    boxg(ax[2], {g: d.loc[d['高山站分組'] == g, '規劃電廠_場址數'] for g in GROUPS}, T('候選場址數', 'Number of candidate sites'))
    ax[2].axhline(79, color=INK, lw=0.7, ls='--'); ax[2].text(4.45, 79.4, T('基準 79', 'Ref. 79'), fontsize=6.5, ha='right', va='bottom')
    panel(ax[2], T('(c) 篩出場址數', '(c) Sites selected'))
    if not ZH:
        for a in ax:
            a.set_xticks(a.get_xticks(), [glab(g) for g in GROUPS],
                         rotation=40, ha='right', rotation_mode='anchor')
    fig.tight_layout(); save(fig, 'Fig08_siting')
    print(d.groupby('高山站分組')[['規劃電廠_共同場址排名rho', '規劃電廠_前10重疊', '規劃電廠_場址數', '規劃電廠_召回率', '規劃電廠_精確率']].median())

def fig09():
    p = pd.read_csv(E913 + 'E13_新武成對.csv', encoding=enc); tk = pd.read_csv(E913 + 'E13_新武接手.csv', encoding=enc)
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8), gridspec_kw={'width_ratios': [1, 1.25]})
    boxg(ax[0], {g: p.loc[p.grp == g, 'd_abs'] for g in GROUPS}, T('加入新武後 |偏差| 變化（百分點）', 'Change in |bias| after adding Xinwu (pp)'))
    ax[0].axhline(0, color=INK, lw=0.6); panel(ax[0], T('(a) S1 |年發電量偏差| 變化', '(a) Change in S1 |energy bias|'))
    ENS = {'dianguang': '電光', 'liji': '利吉', 'luming': '鹿鳴橋', 'shangli': '上里', 'taitung': '台東', 'wuling': '武陵', 'wulu': '霧鹿', 'xiangyang': '向陽'}
    ENE = {'dianguang': 'Dianguang', 'liji': 'Liji', 'luming': 'Lumingqiao', 'shangli': 'Shangli', 'taitung': 'Taitung', 'wuling': 'Wuling', 'wulu': 'Wulu', 'xiangyang': 'Xiangyang'}
    sh = tk.groupby(['grp', 'from_'])['km2'].sum().unstack(fill_value=0)
    sh = sh.div(sh.sum(axis=1), axis=0).loc[GROUPS] * 100
    med = tk.groupby(['grp', 'mask'])['tot'].first().groupby('grp').median().loc[GROUPS]
    order = sh.mean().sort_values(ascending=False).index
    cmap = dict(zip(order, plt.cm.tab20c(np.array([0, 1, 2, 4, 5, 6, 16, 17]))))
    left = np.zeros(4)
    for st in order:
        ax[1].barh(range(4), sh[st].values, left=left, color=cmap[st], height=0.6, label=ENS[st] if ZH else ENE[st], zorder=3); left += sh[st].values
    ax[1].set_yticks(range(4)); ax[1].set_yticklabels([f"{glab(g)}\n({med[g]:.0f} km²)" for g in GROUPS]); ax[1].invert_yaxis()
    ax[1].set_xlim(0, 100); ax[1].set_xlabel(T('新武接手面積原借用站比例 (%)', 'Share of area taken over, by previous gauge (%)'))
    ax[1].legend(ncol=4, fontsize=6.3, frameon=False, loc='upper center', bbox_to_anchor=(0.5, -0.24))
    panel(ax[1], T('(b) 接手面積來源（括號為面積中位數）', '(b) Origin of taken-over area (median area)'))
    fig.tight_layout(); save(fig, 'Fig09_xinwu')
    print(p.groupby('grp').d_abs.median().round(1).to_dict(), med.round(0).to_dict())

def fig10():
    t = pd.read_csv(OS + 'T1_四方法三情境_中位數與ANOVA.csv', encoding=enc)
    mmap = {'最近站': '最近站', 'IDW': 'IDW', 'Kriging': 'Kriging', 'CAI': 'CAI'}
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9), sharey=False)
    w = 0.2
    for a, s in zip(ax, ['S2', 'S3']):
        d = t[t['情境'] == SC[s]].set_index('方法')
        for k, g in enumerate(GROUPS):
            a.bar(np.arange(4) + (k - 1.5) * w, d.loc[METHODS, g], width=w, color=GCOL[g], label=glab(g), zorder=3)
        a.set_xticks(range(4)); a.set_xticklabels([f"{mlab(m)}\nR²={d.loc[m, 'R2配置']:.2f}" for m in METHODS])
        a.axhline(0, color=INK, lw=0.6); grid(a)
        a.set_ylabel(T('年發電量偏差中位數 (%)', 'Median energy bias (%)')); panel(a, f"({'ab'[s == 'S3']}) {SCN[s]}")
    fig.legend(handles=[Patch(color=GCOL[g], label=glab(g)) for g in GROUPS], loc='lower center', ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.02))
    fig.text(0.5, 0.085, T('R² = 配置四組對 |偏差| 的單因子解釋力', 'R² = one-way variance explained by configuration group'), ha='center', fontsize=6.5, color=MUTED)
    fig.tight_layout(rect=(0, 0.11, 1, 1)); save(fig, 'Fig10_methods')

def fig11():
    v2 = pd.read_csv(AN + 'validation/V2_9站全開_各站PBIAS.csv', encoding=enc); v2 = v2.rename(columns={v2.columns[0]: '站'})
    v3 = pd.read_csv(AN + 'validation/V3_海拔帶x方法x分組_中位數.csv', encoding=enc)
    mk = {'最近站': 'o', 'IDW': 's', 'Kriging': 'D', 'CAI': '^'}
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw={'width_ratios': [1.15, 1]})
    for m in METHODS:
        ax[0].scatter(v2['海拔_m'], v2[m], marker=mk[m], s=16, facecolor=MCOL[m] if m != '最近站' else 'none', edgecolor=MCOL[m], lw=0.8, label=mlab(m), zorder=3)
    ax[0].axhline(0, color=INK, lw=0.6); ax[0].axvline(1000, color=MUTED, lw=0.6, ls=':')
    ax[0].text(1030, 0.97, '≥ 1,000 m', transform=ax[0].get_xaxis_transform(), fontsize=6.5, color=MUTED, va='top')
    ax[0].set_xlabel(T('驗證站海拔 (m)', 'Validation-gauge elevation (m)')); ax[0].set_ylabel(T('雨量 PBIAS (%)', 'Rainfall PBIAS (%)'))
    grid(ax[0], 'both'); ax[0].legend(frameon=False, fontsize=6.8, ncol=2, loc='lower left'); panel(ax[0], T('(a) 九站全開，16 站', '(a) Nine gauges, 16 validation gauges'))
    hi = v3[v3['海拔帶'].str.contains('1,000') & ~v3['海拔帶'].str.contains('<')]
    if hi.empty: hi = v3[v3['海拔帶'] == v3['海拔帶'].unique()[0]]
    w = 0.2
    for k, m in enumerate(METHODS):
        d = hi[hi['方法'] == m].set_index('分組').loc[GROUPS]
        ax[1].bar(np.arange(4) + (k - 1.5) * w, d['PBIAS中位數'], width=w, color=MCOL[m], label=mlab(m), zorder=3)
    ax[1].set_xticks(range(4)); ax[1].set_xticklabels([glab(g) for g in GROUPS], rotation=20 if not ZH else 0, ha='right' if not ZH else 'center')
    ax[1].axhline(0, color=INK, lw=0.6); grid(ax[1])
    ax[1].set_ylabel(T('雨量 PBIAS 中位數 (%)', 'Median rainfall PBIAS (%)')); panel(ax[1], T('(b) 4 座高海拔驗證站，511 組', '(b) Four gauges ≥ 1,000 m, 511 subsets'))
    ax[1].legend(frameon=False, fontsize=6.8, ncol=4, loc='lower center')
    ax[1].set_ylim(-42, 5)
    fig.tight_layout(); save(fig, 'Fig11_validation')
    print(hi[['方法', '分組', 'PBIAS中位數']].to_string())

def fig12():
    """Robustness: group medians (71 paired subsets) under alternative settings."""
    e10 = pd.read_csv(AN + 'e10_tread/E10_三情境_四組中位數與ANOVA.csv', encoding=enc)
    pl = pd.read_csv(AN + 'plaps/paired_D_mac_20261121/PLAPS_三情境_四組中位數與ANOVA.csv', encoding=enc)
    qc_df = pd.read_csv(AN + 'qc/sensitivity/QC_三情境_四組中位數與ANOVA.csv', encoding=enc)
    soil_df = pd.read_csv(AN + 'soil_rebuild/E10_獨立重跑_20261121/土壤E10_四組中位數與ANOVA.csv', encoding=enc)
    settings = [(T('主分析（原雨量、PLAPS = 0）', 'Main (official rainfall, PLAPS = 0)'), 'base', '#111111', 'o'),
                (T('上里區改用 TReAD（E10）', 'Shangli zone from TReAD (E10)'), 'tread', '#0072B2', 's'),
                (T('雨量品質修正', 'QC-corrected rainfall'), 'qc', '#009E73', 'D'),
                (T('土壤獨立重建', 'Rebuilt soil table'), 'soil', '#E69F00', 'v'),
                (T('PLAPS = 3.5 mm/km（E17）', 'PLAPS = 3.5 mm/km (E17)'), 'plaps', '#D55E00', '^')]
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0), sharey=True)
    for a, sc, lab in zip(ax, ['規劃電廠', '完工情境'], ['S2', 'S3']):
        for k, (nm, key, col, mk) in enumerate(settings):
            if key == 'base': v = e10[(e10['情境'] == sc) & (e10['基準'] == '原基準')][GROUPS].values[0]
            elif key == 'tread': v = e10[(e10['情境'] == sc) & (e10['基準'] == 'TReAD基準')][GROUPS].values[0]
            elif key == 'plaps': v = pl[(pl['情境'] == sc) & (pl['基準'] == 'PLAPS啟用')][GROUPS].values[0]
            elif key == 'qc': v = qc_df[(qc_df['情境'] == sc) & (qc_df['基準'] == '修正資料')][GROUPS].values[0]
            else: v = soil_df[(soil_df['情境'] == sc) & (soil_df['基準'] == '重建土壤')][GROUPS].values[0]
            yy = np.arange(4) + (k - 2) * 0.13
            a.scatter(v, yy, color=col, marker=mk, s=20, zorder=3, label=nm, edgecolor='white' if key != 'base' else col, lw=0.4)
        a.axvline(0, color=INK, lw=0.6); grid(a, 'x')
        a.set_yticks(range(4)); a.set_yticklabels([glab(g) for g in GROUPS]); a.set_ylim(3.6, -0.6)
        a.set_xlabel(T('年發電量偏差中位數 (%)', 'Median energy bias (%)')); panel(a, f"({'ab'[lab == 'S3']}) {SCN[lab]}")
        for yv in (0.5, 1.5, 2.5): a.axhline(yv, color=GRID, lw=0.6)
    h, l = ax[0].get_legend_handles_labels()
    fig.legend(h, l, loc='lower center', ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.03), fontsize=6.8)
    fig.tight_layout(rect=(0, 0.13, 1, 1)); save(fig, 'Fig12_robustness')

if __name__ == '__main__':
    which = sys.argv[1:] or ['03', '04', '05', '06', '07', '08', '09', '10', '11', '12']
    for w in which: globals()['fig' + w]()
