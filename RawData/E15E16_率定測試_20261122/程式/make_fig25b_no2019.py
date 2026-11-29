"""圖25附：E15 敏感度——率定排除 2019 年。用法：python3 make_fig25b_no2019.py <輸出png>"""
import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
for f in fm.findSystemFonts():
    if 'NotoSansCJK' in f: fm.fontManager.addfont(f)
plt.rcParams.update({'font.family': 'Noto Sans CJK TC', 'axes.unicode_minus': False})
BG, INK, MUTED, LINE = '#F7F5F0', '#1F2328', '#6B6F76', '#D9D5CC'
W = pd.read_csv('/home/claude/e15/compare_versions/E15_版本比較_逐組.csv', index_col=0, encoding='utf-8-sig'); W = W[W.index != 511]
VER = [('未率定', '未率定', '#2a78d6', 'o'), ('主案', '率定・主案（含 2019）', '#eb6834', 's'), ('排除2019', '率定・排除 2019', '#1baf7a', 'D')]
G = ['兩站都缺', '缺霧鹿', '缺向陽', '兩站都在']
PAN = [('S1', '(a) S1 既有電廠\n總年發電量偏差（%）'), ('S2', '(b) S2 規劃電廠\n總年發電量偏差（%）'), ('對基準_Q80誤差_pct', '(c) 台東大橋 Q80\n偏差（%）')]
f, axs = plt.subplots(1, 3, figsize=(13.5, 5.6), sharey=True); f.patch.set_facecolor(BG)
f.text(.03, .97, '圖 25 附　E15 敏感度：率定時排除 2019 年，減站結論不變', fontsize=15, fontweight='bold', color=INK, va='top')
f.text(.03, .915, '最近站法 510 組，依缺哪個高山站分四組。點＝組中位數，線＝四分位距（25%–75%）。偏差都相對同一版本自己的 9 站基準。',
       fontsize=10, color=MUTED, va='top')
for ax, (c, t) in zip(axs, PAN):
    ax.set_facecolor(BG); [ax.spines[s].set_visible(False) for s in ['top', 'right', 'left']]; ax.spines['bottom'].set_color(LINE)
    ax.tick_params(colors=MUTED, labelsize=10, left=False); ax.grid(axis='x', color=LINE, lw=.6); ax.set_axisbelow(True)
    ax.axvline(0, color=MUTED, lw=.9)
    for gi, g in enumerate(G):
        for vi, (k, lab, col, mk) in enumerate(VER):
            v = W.loc[W['組別'] == g, f'{c}_{k}']; y = gi + (1 - vi) * .22
            q1, md, q3 = np.percentile(v, [25, 50, 75])
            ax.plot([q1, q3], [y, y], color=col, lw=2.2, solid_capstyle='round')
            ax.scatter([md], [y], s=46, color=col, marker=mk, zorder=3, edgecolor=BG, linewidth=1.2,
                       label=lab if (gi == 0 and ax is axs[0]) else None)
    ax.set_title(t, loc='left', fontsize=11.5, color=INK)
axs[0].set_yticks(range(len(G))); axs[0].set_yticklabels([f'{g}（{(W["組別"] == g).sum()} 組）' for g in G], fontsize=10.5, color=INK)
h, l = axs[0].get_legend_handles_labels(); f.legend(h, l, frameon=False, fontsize=10, loc='lower center', bbox_to_anchor=(.5, .1), ncol=3)
f.text(.03, .015, '排除 2019：目標函數只用 2017、2018、2020 年（1,015 天），其餘設定同主案。三版本逐組相關 r：S1、S2 ≥ 0.999；Q80 ≥ 0.996。'
       '\n組別中位數方向都不變；改變的是枯水偏差放大的幅度：主案 Q80 放大較多，排除 2019 後放大較少。', fontsize=9, color=MUTED)
f.subplots_adjust(left=.13, right=.98, top=.78, bottom=.24, wspace=.12); plt.savefig(sys.argv[1], dpi=150, facecolor=BG); print('saved')
