"""圖26：E16 各組各自率定 vs 共用 E15 參數 vs 未率定。用法：python3 make_fig26_e16.py <compare_dir> <輸出png>"""
import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
sys.path.insert(0, '/home/claude/e15/code'); import e15_lib as L
for f in fm.findSystemFonts():
    if 'NotoSansCJK' in f: fm.fontManager.addfont(f)
plt.rcParams.update({'font.family': 'Noto Sans CJK TC', 'axes.unicode_minus': False})
BG, INK, MUTED, LINE = '#F7F5F0', '#1F2328', '#6B6F76', '#D9D5CC'
VC = {'未率定': '#9aa3ad', '共用E15參數': '#2a78d6', '各自率定': '#eb6834'}
D, OUT = sys.argv[1], sys.argv[2]
T = pd.read_csv(f'{D}/E16_三版本比較.csv', encoding='utf-8-sig'); P = pd.read_csv(f'{D}/E16_各組參數.csv', encoding='utf-8-sig')
LAB = {199: 'm199\n兩站都在', 70: 'm070\n缺向陽', 64: 'm064\n只剩霧鹿', 139: 'm139\n缺霧鹿', 290: 'm290\n兩站都缺', 258: 'm258\n利吉＋新武', 382: 'm382\n缺電光、向陽'}
order = [m for m in [199, 70, 64, 139, 290, 258, 382] if m in set(T['mask'])]
def style(ax):
    ax.set_facecolor(BG); [ax.spines[s].set_visible(False) for s in ['top', 'right']]; [ax.spines[s].set_color(LINE) for s in ['left', 'bottom']]
    ax.tick_params(colors=MUTED, labelsize=9.5); ax.grid(axis='y', color=LINE, lw=.6); ax.set_axisbelow(True)
f, axs = plt.subplots(2, 2, figsize=(13, 10)); f.patch.set_facecolor(BG)
f.text(.04, .975, '圖 26　E16：各組自己率定，出口變好、總量誤差縮小，但場址層級的錯還在', fontsize=15.5, fontweight='bold', color=INK, va='top')
f.text(.04, .945, '最近站法 7 個代表組合。偏差相對 9 站基準（未率定版本對未率定基準；另兩版對 E15 率定後基準）。率定期 2017–2020，DDS 300 次。', fontsize=10, color=MUTED, va='top')
x = np.arange(len(order)); w = .26
panels = [('S1', '(a) S1 總年發電量偏差（%）', None), ('率定期_KGE', '(b) 台東大橋對實測 KGE（率定期）', None),
          ('rho79', '(c) 79 場址發電量排名與基準的 Spearman ρ', None), ('hiel_Q80_med', '(d) 高海拔河段（上游平均 >1,500 m）Q80 偏差中位數（%）', None)]
for ax, (c, t, _) in zip(axs.flat, panels):
    style(ax)
    for i, (v, col) in enumerate(VC.items()):
        vals = [T[(T['mask'] == m) & (T.version == v)][c].values for m in order]
        vals = [a[0] if len(a) else np.nan for a in vals]
        ax.bar(x + (i - 1) * w, vals, w, color=col, label=v)
    ax.set_xticks(x); ax.set_xticklabels([LAB[m] for m in order], fontsize=9); ax.axhline(0, color=MUTED, lw=.8)
    ax.set_title(t, loc='left', fontsize=11.5, color=INK)
axs[0, 0].legend(frameon=False, fontsize=9.5, loc='lower right')
axs[1, 0].set_ylim(.6, 1.02)
Q = P[P.version == '各自率定']
rng = lambda c, fmt: (f"全部 {fmt.format(Q[c].min())}" if np.isclose(Q[c].min(), Q[c].max()) else f"{fmt.format(Q[c].min())}～{fmt.format(Q[c].max())}")
cap = (f"參數（{len(Q)} 組各自率定）：cn2 {rng('cn2','{:+.0f}')}%、surlag {rng('surlag','{:.1f}')}（都在上限，與 E15 相同）；esco {rng('esco','{:.2f}')}、awc {rng('awc','{:+.0f}')}%、"
       f"alpha {rng('alpha','{:.2f}')}、flo_min {rng('flo_min','{:.1f}')} m，組間差很大。")
f.text(.04, .012, cap,
       fontsize=9, color=MUTED)
plt.tight_layout(rect=(0, .03, 1, .93)); plt.savefig(OUT, dpi=150, facecolor=BG); print('saved')
