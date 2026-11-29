"""圖18：老師建議的診斷測試（2026-11-17）
(a) 9 站基準（最近站）逐年水平衡：雨量 P、蒸發散 ET、模擬逕流 Qsim、台東大橋實測逕流 Qobs（mm/年）
(b) 台東大橋流量延時曲線：實測、9 站基準、上里負責區換 TReAD、全流域 TReAD
資料：work/tread_test/（run_tread_test.py、analyze_tread_test.py）
用法：python make_fig18.py <輸出資料夾>
"""
import sys, os, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm

OUTD = sys.argv[1]; os.makedirs(OUTD, exist_ok=True)
D = '/home/claude/exp/work/tread_test'
OBS = '/mnt/user-data/uploads/01_論文研究_卑南溪SWAT/流量雨量氣象資料/TaitungBr_2015-2023_cleaned.csv'
for f in fm.findSystemFonts():
    if 'NotoSansCJK' in f: fm.fontManager.addfont(f)
plt.rcParams.update({'font.family': 'Noto Sans CJK TC', 'axes.unicode_minus': False})
BG, INK, MUTED, LINE = '#F7F5F0', '#1F2328', '#6B6F76', '#D9D5CC'

wb = pd.read_csv(f'{D}/wb_yearly.csv'); b = wb[(wb.case == 'base') & (wb.yr.between(2018, 2022))]
obs = pd.read_csv(OBS, encoding='utf-8-sig'); obs['Date'] = pd.to_datetime(obs.Date, format='%d/%m/%Y')
obs = obs.set_index('Date').Value; obs = obs[(obs >= 0) & (obs.index >= '2017-01-01') & (obs.index < '2023-07-01')]


def flow(case):
    z = np.load(f'{D}/{case}/cha_all.npz'); ch = list(z['channels'])
    s = pd.Series(z['flow'][ch.index('cha001')].astype(float), index=pd.to_datetime(z['dates']))
    return s[s.index.isin(obs.index)]


def style(ax):
    ax.set_facecolor(BG)
    for s in ['top', 'right']: ax.spines[s].set_visible(False)
    for s in ['left', 'bottom']: ax.spines[s].set_color(LINE)
    ax.tick_params(colors=MUTED, labelsize=11); ax.grid(axis='y', color=LINE, lw=.7); ax.set_axisbelow(True)


f = plt.figure(figsize=(14, 7.2), dpi=200); f.patch.set_facecolor(BG)
f.text(.04, .965, '模型蒸發散不算高；實測逕流在 2021–2022 年超過模型雨量，2019 年又只有兩成', fontsize=16.5, fontweight='bold', color=INK, va='top')
f.text(.04, .925, '最近站 9 站基準（PLAPS=0，未率定）；台東大橋實測已去除 −99 缺值；逕流深以模型面積 1,574 km² 換算', fontsize=11, color=MUTED, va='top')

ax = f.add_axes([.06, .1, .5, .72]); style(ax)
C = {'precip': ('雨量 P（9 站最近站）', '#2a78d6'), 'et': ('蒸發散 ET（模型）', '#1baf7a'),
     'Qsim_mm': ('模擬逕流（台東大橋）', '#eda100'), 'Qobs_mm': ('實測逕流（台東大橋）', '#eb6834')}
x = np.arange(len(b)); w = .2
for i, (k, (lab, col)) in enumerate(C.items()):
    ax.bar(x + (i - 1.5) * w, b[k], w * .9, color=col, label=lab)
ax.set_xticks(x); ax.set_xticklabels(b.yr.astype(str), fontsize=12, color=INK)
ax.set_ylabel('mm/年', fontsize=11, color=MUTED)
ax.set_ylim(0, 2900)
ax.legend(frameon=False, fontsize=10, loc='upper left', ncol=2)
for xi, v in zip(x, b.Qobs_mm): ax.text(xi + 1.5 * w, v + 30, f'{v:.0f}', ha='center', fontsize=9, color=INK)
ax.set_title('(a) 逐年水平衡（2017 實測缺 81 天，不列）', loc='left', fontsize=12.5, color=INK, pad=8)

bx = f.add_axes([.64, .1, .33, .72]); style(bx)
S = [('實測', obs, '#eb6834', 2.2), ('9 站基準', flow('base'), INK, 1.6),
     ('上里區換 TReAD', flow('shangli_tread'), '#2a78d6', 1.6), ('全流域 TReAD', flow('all_tread'), MUTED, 1.4)]
for lab, s, col, lw in S:
    v = np.sort(s.values)[::-1]; p = np.arange(1, len(v) + 1) / (len(v) + 1) * 100
    bx.plot(p, v, color=col, lw=lw, label=f'{lab}（平均 {s.mean():.0f}）')
bx.set_yscale('log'); bx.set_xlim(0, 100); bx.set_ylim(1, 3000)
bx.set_xlabel('超越機率（%）', fontsize=10.5, color=MUTED); bx.set_ylabel('流量（cms）', fontsize=10.5, color=MUTED)
bx.axvline(80, color=LINE, lw=1); bx.text(81, 1.3, 'Q80', fontsize=9.5, color=MUTED)
bx.legend(frameon=False, fontsize=9.5, loc='upper right')
bx.set_title('(b) 台東大橋流量延時曲線', loc='left', fontsize=12.5, color=INK, pad=8)
f.savefig(f'{OUTD}/圖18_水平衡與TReAD診斷.png', facecolor=BG); print('saved 圖18')
