"""圖17：四種雨量分配方法（最近站／IDW／Kriging／CAI）的總年發電量偏差（重新設計口徑）。
(a) 四組 × 四法：點＝中位數，粗線＝25–75 百分位，細線＝5–95 百分位
(b) 缺向陽組依保留站數 k 的中位數
資料：ext/redesign_<tag>.csv（redesign_check.py 產生）
用法：python make_fig17.py <輸出資料夾>
"""
import sys, os, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.lines import Line2D

OUTD = sys.argv[1]; os.makedirs(OUTD, exist_ok=True)
EXT = os.environ.get('EXT_OUT', '/home/claude/exp/ext')
for f in fm.findSystemFonts():
    if 'NotoSansCJK' in f: fm.fontManager.addfont(f)
plt.rcParams.update({'font.family': 'Noto Sans CJK TC', 'axes.unicode_minus': False})
BG, INK, MUTED, LINE = '#F7F5F0', '#1F2328', '#6B6F76', '#D9D5CC'
GRP = ['both', 'noXY', 'noWL', 'none']
GC = {'both': '#2a78d6', 'noXY': '#eda100', 'noWL': '#1baf7a', 'none': '#eb6834'}
GL = {'both': '霧鹿＋向陽\n都在', 'noXY': '缺向陽', 'noWL': '缺霧鹿', 'none': '兩站都缺'}
METH = {'nearest': '最近站', 'idw': 'IDW', 'ok': 'Kriging', 'cai': 'CAI（地形）'}
MK = {'nearest': 'o', 'idw': 's', 'ok': '^', 'cai': 'D'}
D = {t: pd.read_csv(f'{EXT}/redesign_{t}.csv') for t in METH}
for t, d in D.items():
    d['grp'] = np.select([(d.wl == 1) & (d.xy == 1), d.wl == 1, d.xy == 1], GRP[:3], 'none')

def style(ax):
    ax.set_facecolor(BG)
    for s in ['top', 'right']: ax.spines[s].set_visible(False)
    for s in ['left', 'bottom']: ax.spines[s].set_color(LINE)
    ax.tick_params(colors=MUTED, labelsize=11)
    ax.grid(axis='y', color=LINE, lw=.7); ax.set_axisbelow(True)

f = plt.figure(figsize=(14, 7.6), dpi=200); f.patch.set_facecolor(BG)
f.text(.04, .965, '用地形背景分配雨量後，缺向陽的發電量偏差從約三成降到約一成（保留 3 站以上時）', fontsize=17, fontweight='bold', color=INK, va='top')
f.text(.04, .925, '總年發電量偏差（重新設計：每個組合用自己的模擬流量重新篩場址、定設計流量）；每種方法相對於該方法自己的 9 站基準',
       fontsize=11, color=MUTED, va='top')
ax = f.add_axes([.06, .1, .56, .72]); style(ax)
off = dict(zip(METH, [-.3, -.1, .1, .3]))
for i, g in enumerate(GRP):
    for t in METH:
        v = D[t].loc[D[t].grp == g, 'redesign'].values; x = i + off[t]
        p5, q1, md, q3, p95 = np.percentile(v, [5, 25, 50, 75, 95])
        ax.plot([x, x], [p5, p95], color=GC[g], lw=1.2, alpha=.6, solid_capstyle='round')
        ax.plot([x, x], [q1, q3], color=GC[g], lw=5, solid_capstyle='round')
        ax.scatter(x, md, s=62, marker=MK[t], facecolor=GC[g] if t == 'cai' else BG, edgecolor=GC[g] if t != 'cai' else INK,
                   linewidth=1.5, zorder=3)
        if g == 'noXY' or (g == 'noWL' and t in ('nearest', 'cai')):
            ax.text(x + .04, md, f'{md:+.0f}', fontsize=9.5, color=INK, va='center', ha='left')
ax.axhline(0, color=INK, lw=.8)
ax.set_xticks(range(4)); ax.set_xticklabels([GL[g] for g in GRP], fontsize=12, color=INK)
ax.set_ylabel('總年發電量偏差（%）', fontsize=11, color=MUTED)
ax.set_title('(a) 四組 × 四種分配法（點＝中位數，粗線＝25–75%，細線＝5–95%）', loc='left', fontsize=12.5, color=INK, pad=8)
hd = [Line2D([], [], marker=MK[t], ls='', color=INK, markerfacecolor=INK if t == 'cai' else 'none', markersize=8, label=METH[t]) for t in METH]
ax.legend(handles=hd, loc='upper right', frameon=False, fontsize=10.5, ncol=2, title='方法（形狀，由左到右）', title_fontsize=9.5)

bx = f.add_axes([.7, .1, .27, .72]); style(bx)
for t in METH:
    d = D[t][D[t].grp == 'noXY'].groupby('k').redesign.median()
    bx.plot(d.index, d.values, marker=MK[t], color=INK if t == 'cai' else MUTED, lw=2 if t == 'cai' else 1.2,
            markerfacecolor=INK if t == 'cai' else BG, markersize=6.5)
    bx.text(d.index[-1] + .15, d.values[-1], METH[t], fontsize=9.5, color=INK if t == 'cai' else MUTED, va='center')
bx.axhline(0, color=INK, lw=.8)
bx.set_xlim(.6, 9.6); bx.set_xticks(range(1, 9))
bx.set_xlabel('保留站數 k（含流域外的台東站）', fontsize=10.5, color=MUTED)
bx.set_title('(b) 缺向陽組：依保留站數的中位數（%）', loc='left', fontsize=12.5, color=INK, pad=8)
f.text(.04, .02, 'CAI＝氣候輔助內插：TReAD 1991–2020 年均雨量對海拔的線性迴歸作背景，IDW 內插各站「實測／背景」比值。CAI 的 9 站基準比最近站濕（台東大橋平均流量 +53%），量級取決於背景梯度是否正確。',
       fontsize=9.5, color=MUTED)
f.savefig(f'{OUTD}/圖17_四種分配方法_重新設計.png', facecolor=BG); print('saved 圖17')
