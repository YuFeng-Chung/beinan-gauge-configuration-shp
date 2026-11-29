"""圖16：三種雨量空間分配方法（最近站／IDW／Kriging）比較。另印出方法間基準差異。
用法：python make_fig16.py <輸出資料夾>
"""
import sys, os, json, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.lines import Line2D
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from geo_common import GN, ZH

OUTD = sys.argv[1]; os.makedirs(OUTD, exist_ok=True)
EXT = os.environ.get('EXT_OUT', '/home/claude/exp/ext')
WORK = os.environ.get('BEINAN_WORK', '/home/claude/exp/work')
for f in fm.findSystemFonts():
    if 'NotoSansCJK' in f: fm.fontManager.addfont(f)
plt.rcParams.update({'font.family': 'Noto Sans CJK TC', 'axes.unicode_minus': False})
BG, INK, MUTED, LINE = '#F7F5F0', '#1F2328', '#6B6F76', '#D9D5CC'
GC = {'兩站都在': '#2a78d6', '只留霧鹿': '#eda100', '只留向陽': '#1baf7a', '兩站都缺': '#eb6834'}
GL = {'兩站都在': '霧鹿＋向陽\n都在', '只留霧鹿': '缺向陽', '只留向陽': '缺霧鹿', '兩站都缺': '兩站都缺'}
GORDER = list(GC)
METH = {'nearest': '最近站', 'idw': 'IDW', 'ok': 'Kriging'}
MK = {'nearest': 'o', 'idw': 's', 'ok': '^'}
masks = np.arange(1, 512); B = 510
wu = np.array([m >> GN.index('wulu') & 1 for m in masks]); xy = np.array([m >> GN.index('xiangyang') & 1 for m in masks])
GRP = np.array(['兩站都在' if a and b else '只留霧鹿' if a else '只留向陽' if b else '兩站都缺' for a, b in zip(wu, xy)])
NB = masks != 511

R = {}
for t in METH:
    M = np.load(f'{EXT}/metrics_{t}.npz'); H = np.load(f'{EXT}/hydro_{t}.npz')
    E = H['base_E']; tot = (E.sum(1) - E[B].sum()) / E[B].sum() * 100
    i1 = list(M['channels']).index('cha001'); q = M['Q80'][:, i1].astype(float); q80 = (q - q[B]) / q[B] * 100
    J = json.load(open(f'{EXT}/{t}/重點數字.json'))
    sh = pd.read_csv(f'{EXT}/{t}/D_Shapley.csv'); sh = sh[sh.指標 == '年發電量'].set_index('站').Shapley_誤差縮小_百分點
    R[t] = dict(tot=tot, q80=q80, sh=sh, r2k=J['D_單因子R²_C(k)'], r2g=J['D_單因子R²_C(grp)'], M=M)

# ---- 方法間基準差異（9 站全用時，換方法本身造成多少差） ----
base = {}
for t in METH:
    z = np.load(f'{WORK}/{"allcha" if t == "nearest" else "interp_" + t + "/allcha"}/m511.npz')
    ch = list(z['channels']); i1 = ch.index('cha001'); Q = z['flow'][i1].astype(float)
    s = pd.read_csv(f'{WORK}/summary.csv' if t == 'nearest' else f'{WORK}/interp_{t}/summary.csv').set_index('mask').loc[511]
    base[t] = dict(雨量_mm=float(s.precip_aa_mm), 台東大橋平均流量=Q.mean(), 台東大橋Q80=np.percentile(Q, 20))
bt = pd.DataFrame(base).T
print('9 站基準（各方法）\n', bt.round(2))
print('相對最近站 %\n', ((bt / bt.loc['nearest'] - 1) * 100).round(1))
bt.to_csv(f'{EXT}/方法間基準比較.csv', encoding='utf-8-sig')

# ---- 圖 ----
def style(ax, grid='y'):
    ax.set_facecolor(BG)
    for s in ['top', 'right']: ax.spines[s].set_visible(False)
    for s in ['left', 'bottom']: ax.spines[s].set_color(LINE)
    ax.tick_params(colors=MUTED, labelsize=11)
    if grid: ax.grid(axis=grid, color=LINE, lw=.7); ax.set_axisbelow(True)

f = plt.figure(figsize=(14, 10.4), dpi=200); f.patch.set_facecolor(BG)
f.text(.04, .975, '換成 IDW 或 Kriging，結論還成立嗎？三種雨量分配方法的比較', fontsize=17, fontweight='bold', color=INK, va='top')
f.text(.04, .943, '每種方法各跑 511 組，誤差都相對於「該方法自己的 9 站基準」；點＝組內中位數，線段＝25–75 百分位', fontsize=11, color=MUTED, va='top')
pos = [[.07, .54, .41, .33], [.56, .54, .41, .33], [.07, .07, .41, .36], [.65, .07, .32, .36]]
off = {'nearest': -.28, 'idw': 0, 'ok': .28}
for p, key, lab, letter in [(0, 'tot', '總年發電量誤差（%）', 'a'), (1, 'q80', '台東大橋 Q80 誤差（%）', 'b')]:
    ax = f.add_axes(pos[p]); style(ax)
    ax.axhline(0, color=INK, lw=.9)
    for gi, g in enumerate(GORDER):
        for t in METH:
            v = R[t][key][(GRP == g) & NB]; lo, md, hi = np.percentile(v, [25, 50, 75]); x = gi + off[t]
            ax.plot([x, x], [lo, hi], color=GC[g], lw=2.2, solid_capstyle='round')
            ax.scatter(x, md, s=70, marker=MK[t], facecolor=GC[g] if t == 'nearest' else BG, edgecolor=GC[g], linewidth=1.6, zorder=3)
            mr = round(md) + 0; ax.text(x + .07, md, f'{mr:+d}' if mr else '0', fontsize=9, color=INK, va='center')
    ax.set_xticks(range(4)); ax.set_xticklabels([GL[g] for g in GORDER], fontsize=11.5, color=INK)
    ax.set_xlim(-.55, 3.65)
    ax.set_title(f'({letter}) {lab}', loc='left', fontsize=13, color=INK, pad=8)
# (c) Shapley
ax = f.add_axes(pos[2]); style(ax, 'x')
order = R['nearest']['sh'].sort_values().index.tolist()
for t in METH:
    v = R[t]['sh'].reindex(order)
    ax.scatter(v.values, np.arange(len(order)) + {'nearest': .2, 'idw': 0, 'ok': -.2}[t], marker=MK[t], s=55, color=INK if t == 'nearest' else MUTED,
               facecolor=INK if t == 'nearest' else 'none', linewidth=1.4, zorder=3)
ax.axvline(0, color=INK, lw=.9); ax.set_xlim(-4.5, 24)
ax.set_yticks(range(len(order))); ax.set_yticklabels(order, fontsize=11.5, color=INK)
ax.set_xlabel('Shapley 值：加入該站平均讓 |年發電量誤差| 縮小幾個百分點', fontsize=10.5, color=MUTED)
ax.set_title('(c) 每一站的重要性（Shapley 值）', loc='left', fontsize=13, color=INK, pad=8)
# (d) R²
ax = f.add_axes(pos[3]); style(ax, 'x')
yy = {'r2g': 1, 'r2k': 0}
for t in METH:
    for k, y in yy.items():
        ax.scatter(R[t][k], y + {'nearest': .15, 'idw': 0, 'ok': -.15}[t], marker=MK[t], s=70, color=INK, facecolor=INK if t == 'nearest' else 'none', linewidth=1.4, zorder=3)
        ax.text(R[t][k] + .02, y + {'nearest': .15, 'idw': 0, 'ok': -.15}[t], f'{R[t][k]:.2f}', fontsize=9.5, color=INK, va='center')
ax.set_yticks([0, 1]); ax.set_yticklabels(['只看「剩幾站」', '只看「兩個高山站\n在不在」'], fontsize=11.5, color=INK)
ax.set_xlim(0, 1); ax.set_ylim(-.5, 1.5)
ax.set_xlabel('單一因子能解釋的 |年發電量誤差| 變異比例（R²）', fontsize=10.5, color=MUTED)
ax.set_title('(d) 誤差主要由什麼決定？', loc='left', fontsize=13, color=INK, pad=8)
hd = [Line2D([], [], marker=MK[t], ls='', color=INK, markerfacecolor=INK if t == 'nearest' else 'none', markersize=8, label=METH[t]) for t in METH]
f.legend(handles=hd, loc='upper right', bbox_to_anchor=(.97, .985), ncol=3, frameon=False, fontsize=11.5, title='方法（形狀）', title_fontsize=10)
f.savefig(f'{OUTD}/圖16_三種插值方法比較.png', facecolor=BG); print('saved 圖16')
