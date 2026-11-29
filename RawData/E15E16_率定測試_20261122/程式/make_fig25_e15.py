"""圖25：E15 率定前後比較（最近站法，510 組）。用法：python3 make_fig25_e15.py <輸出png>"""
import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from scipy.stats import pearsonr
sys.path.insert(0, '/home/claude/e15/code'); import e15_lib as L
for f in fm.findSystemFonts():
    if 'NotoSansCJK' in f: fm.fontManager.addfont(f)
plt.rcParams.update({'font.family': 'Noto Sans CJK TC', 'axes.unicode_minus': False})
BG, INK, MUTED, LINE = '#F7F5F0', '#1F2328', '#6B6F76', '#D9D5CC'
GC = {'兩站都在': '#2a78d6', '缺向陽': '#eda100', '缺霧鹿': '#1baf7a', '兩站都缺': '#eb6834'}
T = pd.read_csv('/home/claude/e15/compare_main/E15_逐組_率定前後.csv', index_col=0, encoding='utf-8-sig'); T = T[T.index != 511]
def style(ax):
    ax.set_facecolor(BG); [ax.spines[s].set_visible(False) for s in ['top', 'right']]; [ax.spines[s].set_color(LINE) for s in ['left', 'bottom']]
    ax.tick_params(colors=MUTED, labelsize=10); ax.grid(color=LINE, lw=.6); ax.set_axisbelow(True)
f, axs = plt.subplots(2, 2, figsize=(12.5, 10.5)); f.patch.set_facecolor(BG)
f.text(.04, .975, '圖 25　E15：基準模型率定後，減站結論不變', fontsize=16, fontweight='bold', color=INK, va='top')
f.text(.04, .945, '最近站法 510 組（不含 9 站基準）。每個點是一組雨量站組合；橫軸未率定、縱軸用率定後參數重跑。偏差都相對同一版本的 9 站基準。', fontsize=10, color=MUTED, va='top')
panels = [('S1', '(a) S1 既有電廠：總年發電量偏差（%）'), ('S2', '(b) S2 規劃電廠：總年發電量偏差（%）'), ('對基準_Q80誤差_pct', '(c) 台東大橋 Q80 偏差（%）')]
for ax, (c, t) in zip(axs.flat[:3], panels):
    style(ax); x, y = T[c + '_未率定'], T[c + '_率定']
    for g, col in GC.items():
        m = T['組別'] == g; ax.scatter(x[m], y[m], s=14, color=col, alpha=.75, lw=0, label=f'{g}（{m.sum()} 組）')
    lo, hi = min(x.min(), y.min()), max(x.max(), y.max()); pad = (hi - lo) * .05
    ax.plot([lo - pad, hi + pad], [lo - pad, hi + pad], color=MUTED, lw=1, ls='--')
    ax.set_xlim(lo - pad, hi + pad); ax.set_ylim(lo - pad, hi + pad)
    ax.set_xlabel('未率定（%）', color=MUTED, fontsize=10.5); ax.set_ylabel('率定後（%）', color=MUTED, fontsize=10.5)
    ax.set_title(t, loc='left', fontsize=12, color=INK); ax.text(.97, .05, f'r = {pearsonr(x, y)[0]:.3f}', transform=ax.transAxes, ha='right', fontsize=11, color=INK)
axs[0, 0].legend(frameon=False, fontsize=9.5, loc='upper left')
axs[1, 0].text(.03, .95, '虛線＝1:1。率定後枯水偏差變大\n（點在虛線外側），方向不變', transform=axs[1, 0].transAxes, va='top', fontsize=9.5, color=MUTED)
# (d) 流量延時曲線
ax = axs[1, 1]; style(ax); o = L.load_obs()
u = pd.read_csv('/home/claude/exp/work/flow/m511.csv', parse_dates=['date']).set_index('date').flo_out_cms
c = pd.read_csv('/home/claude/e15/work_cal_main/flow/m511.csv', parse_dates=['date']).set_index('date').flo_out_cms
for (a, b, ls, lab) in [('2017-01-01', '2020-12-31', '-', '率定期 2017–2020'), ('2021-01-01', '2023-07-01', ':', '驗證期 2021–2023.6')]:
    j = pd.concat([o, u, c], axis=1, keys=['o', 'u', 'c']).loc[a:b].dropna()
    for k, col, nm in [('o', INK, '實測'), ('u', '#2a78d6', '未率定'), ('c', '#eb6834', '率定後')]:
        v = np.sort(j[k].values)[::-1]; p = np.arange(1, len(v) + 1) / (len(v) + 1) * 100
        ax.plot(p, v, color=col, ls=ls, lw=1.6, label=f'{nm}・{lab}')
ax.set_yscale('log'); ax.set_xlabel('超越機率（%）', color=MUTED, fontsize=10.5); ax.set_ylabel('台東大橋日流量（cms，對數）', color=MUTED, fontsize=10.5)
ax.set_title('(d) 9 站基準在台東大橋的流量延時曲線', loc='left', fontsize=12, color=INK); ax.legend(frameon=False, fontsize=8.5, loc='lower left', ncol=1)
ax.text(.97, .97, '實測枯水在 2021 年後整體變高，\n率定後模型反而更低（驗證期變差）', transform=ax.transAxes, ha='right', va='top', fontsize=9.5, color=MUTED)
f.text(.04, .012, '率定：DDS 500 次×2 鏈，目標 (KGE(Q)+KGE(1/Q))/2，2017–2020；cn2 與 surlag 撞到上限。S1 場址與設計流量由各版本自己的 9 站基準決定（未率定 79 處、率定後 80 處）。',
       fontsize=9, color=MUTED)
plt.tight_layout(rect=(0, .03, 1, .93)); plt.savefig(sys.argv[1], dpi=150, facecolor=BG); print('saved')
