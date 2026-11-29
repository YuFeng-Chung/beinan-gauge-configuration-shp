"""Supplementary figures redrawn for V5 (≥ 600 dpi)."""
from common import *
import numpy as np, pandas as pd, sys
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from figs_main import u383, glab2, boxg, SC, SCN, OS, E913, enc

def s_wb():
    wb = pd.read_csv(RAW + 'model/07_診斷測試_水平衡與TReAD/逐年水平衡_三情境.csv', encoding=enc)
    b = wb[(wb['情境'] == 'base') & (wb['年'] <= 2022)]
    fig, ax = plt.subplots(figsize=(5.6, 2.8)); x = np.arange(len(b)); w = 0.26
    ax.bar(x - w, b['雨量P_mm'], w, color='#0072B2', label=T('模型流域雨量 P', 'Model areal rainfall P'), zorder=3)
    ax.bar(x, b['模擬台東大橋逕流深_mm'], w, color='#9ecae1', label=T('模擬逕流深', 'Simulated runoff depth'), zorder=3)
    ax.bar(x + w, b['實測台東大橋逕流深_mm'], w, color='#D55E00', label=T('實測逕流深', 'Observed runoff depth'), zorder=3)
    ax.plot(x, b['蒸發散ET_mm'], 'o-', color=INK, lw=1.1, ms=3.5, label=T('模型蒸發散 ET', 'Model ET'), zorder=4)
    for i, (p, o) in enumerate(zip(b['雨量P_mm'], b['實測台東大橋逕流深_mm'])):
        if pd.notna(o) and o >= 0.95 * p: ax.text(i + w, o + 40, f'{o / p:.1f}×P', ha='center', fontsize=6.5)
    ax.set_xticks(x); ax.set_xticklabels(b['年'].astype(int)); ax.set_ylabel(T('mm/yr', 'mm yr⁻¹')); grid(ax)
    ax.legend(ncol=4, frameon=False, fontsize=6.6, loc='upper center', bbox_to_anchor=(0.5, -0.1))
    fig.tight_layout(); save(fig, 'FigS_waterbalance')

def s_e9():
    d = pd.read_csv(E913 + 'E9_多點驗證.csv', encoding=enc)
    EN = {'延平': 'Yanping', '台東大橋': 'Taitung Br.', '新武呂(4)': 'Xinwulü (4)', '瑞源': 'Ruiyuan'}
    fig, ax = plt.subplots(figsize=(4.8, 2.7)); x = np.arange(len(d)); w = 0.36
    ax.bar(x - w / 2, d['實測逕流深_mm'], w, color='#D55E00', label=T('實測逕流深', 'Observed runoff depth'), zorder=3)
    ax.bar(x + w / 2, d['模擬逕流深_mm'], w, color='#0072B2', label=T('模擬逕流深（九站基準）', 'Simulated (nine-gauge)'), zorder=3)
    ax.axhline(1532, color=INK, ls='--', lw=0.8, label=T('流域年均雨量 1,532 mm', 'Basin rainfall 1,532 mm'))  # 改列入圖例，避免與長條重疊
    ax.set_xticks(x); ax.set_xticklabels([f"{n if ZH else EN[n]}\n{a:,.0f} km²" for n, a in zip(d['測站'], d['集水面積_km2'])])
    ax.set_ylabel(T('年逕流深 (mm/yr)', 'Runoff depth (mm yr⁻¹)')); grid(ax); ax.legend(frameon=False, fontsize=6.8)
    fig.tight_layout(); save(fig, 'FigS_upstream')

def s_s1threshold():
    t = pd.read_csv(OS + 'T2_假門檻_三情境兩母體.csv', encoding=enc)
    fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.6), sharey=True)
    for a, pop, pl in zip(ax, ['全部510組', '去重383組'], [T('(a) 全部 510 個遮罩', '(a) All 510 masks'), T('(b) 383 個不重複模擬', '(b) 383 unique runs')]):
        d = t[(t['母體'] == pop) & (t['情境'] == SC['S1'])]
        for g in GROUPS + ['不分組']:
            dd = d[d['組'] == g].sort_values('k')
            if g == '不分組': a.plot(dd.k, dd['中位數'], color='#111', ls='--', lw=1.3)
            else: a.plot(dd.k, dd['中位數'], color=GCOL[g], marker='o', ms=3, lw=1.2)
        grid(a); a.set_xticks(range(1, 9)); a.set_xlabel(T('保留站數', 'Retained gauges')); panel(a, pl)
    ax[0].set_ylabel(T('S1 |年發電量偏差| 中位數 (%)', 'Median S1 |energy bias| (%)'))
    fig.legend(handles=[Line2D([], [], color='#111', ls='--', label=T('不分組', 'All'))] + [Line2D([], [], color=GCOL[g], marker='o', ms=3, label=glab(g)) for g in GROUPS],
               ncol=5, loc='lower center', frameon=False, bbox_to_anchor=(0.5, -0.03))
    fig.tight_layout(rect=(0, 0.08, 1, 1)); save(fig, 'FigS_S1threshold')

def s_borrow():
    m = pd.read_csv(E913 + 'S8_逐站借雨總量偏差矩陣.csv', encoding=enc, index_col=0)
    EN = {'向陽': 'Xiangyang', '霧鹿': 'Wulu', '新武': 'Xinwu', '武陵': 'Wuling', '上里': 'Shangli', '電光': 'Dianguang', '鹿鳴': 'Lumingqiao', '利吉': 'Liji', '台東': 'Taitung'}
    fig, ax = plt.subplots(figsize=(4.6, 4.0))
    im = ax.imshow(m.values.astype(float), cmap='RdBu', vmin=-120, vmax=120)
    for i in range(9):
        for j in range(9):
            v = m.values[i, j]
            if pd.notna(v): ax.text(j, i, f'{v:+.0f}', ha='center', va='center', fontsize=6.2, color='white' if abs(v) > 70 else INK)
    lab = [n if ZH else EN[n] for n in m.columns]
    ax.set_xticks(range(9)); ax.set_xticklabels(lab, rotation=45 if not ZH else 0, ha='right' if not ZH else 'center')
    ax.set_yticks(range(9)); ax.set_yticklabels([n if ZH else EN[n] for n in m.index])
    ax.set_xlabel(T('借用的保留站', 'Retained gauge borrowed')); ax.set_ylabel(T('被移除的站', 'Removed gauge'))
    for s in ax.spines.values(): s.set_visible(False)
    cb = fig.colorbar(im, ax=ax, shrink=0.75); cb.set_label(T('總雨量偏差 (%)', 'Total rainfall bias (%)'))
    fig.tight_layout(); save(fig, 'FigS_borrow')

def s_s1prop():
    rb = pd.read_csv(RAW + 'results/02_全部組合_三層指標_最近站.csv', encoding=enc)[['mask', '面雨量偏差_pct']]
    e = pd.read_csv(RAW + 'results/09_延伸分析結果_供參考/01_最近站_各組合發電偏差.csv', encoding=enc)
    d = u383[['mask', '高山站分組']].merge(rb, on='mask').merge(e[['mask', '台東大橋平均流量偏差_%', '台東大橋Q80偏差_%', '固定設計_年發電量偏差_%']], on='mask')
    cols = [('台東大橋平均流量偏差_%', T('(a) 出口流量 PBIAS', '(a) Outlet PBIAS')), ('台東大橋Q80偏差_%', T('(b) Q80 偏差', '(b) Q80 bias')),
            ('固定設計_年發電量偏差_%', T('(c) S1 年發電量偏差', '(c) S1 energy bias'))]
    fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.5))
    for a, (c, t) in zip(ax, cols):
        for g in GROUPS:
            dd = d[d['高山站分組'] == g]; a.scatter(dd['面雨量偏差_pct'], dd[c], s=7, color=GCOL[g], alpha=0.75, lw=0)
        b = np.polyfit(d['面雨量偏差_pct'], d[c], 1)
        a.text(0.04, 0.95, T(f'斜率 {b[0]:.2f}', f'slope {b[0]:.2f}'), transform=a.transAxes, va='top', fontsize=6.8)
        a.axhline(0, color=MUTED, lw=0.5); a.axvline(0, color=MUTED, lw=0.5); grid(a, 'both'); panel(a, t)
        a.set_xlabel(T('面雨量偏差 (%)', 'Areal rainfall bias (%)'))
    ax[0].set_ylabel(T('偏差 (%)', 'Bias (%)'))
    fig.legend(handles=[Line2D([], [], marker='o', ls='', color=GCOL[g], ms=4, label=glab(g)) for g in GROUPS], ncol=4, loc='lower center', frameon=False, bbox_to_anchor=(0.5, -0.04))
    fig.tight_layout(rect=(0, 0.08, 1, 1)); save(fig, 'FigS_S1propagation')

def s_rules():
    d = pd.read_csv(E913 + 'E11_四組中位數.csv', encoding=enc).set_index('grp').loc[GROUPS]
    rules = [('純水力（Q×H）', T('純水力 Q×H', 'Pure Q×H')), ('不設上限', T('不設上限', 'No Qd cap')), ('不扣保留流量', T('不扣保留流量', 'No reserve flow')),
             ('不停機', T('不設最低運轉', 'No min. load')), ('完整規則', T('完整規則', 'All rules'))]
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8), gridspec_kw={'width_ratios': [1.35, 1]})
    w = 0.16
    for k, (c, l) in enumerate(rules):
        ax[0].bar(np.arange(4) + (k - 2) * w, d[c], width=w, color=plt.cm.Greys(0.3 + 0.14 * k), label=l, zorder=3)
    ax[0].set_xticks(range(4)); ax[0].set_xticklabels([glab2(g) for g in GROUPS]); ax[0].axhline(0, color=INK, lw=0.6); grid(ax[0])
    ax[0].set_ylabel(T('S1 年發電量偏差中位數 (%)', 'Median S1 energy bias (%)')); ax[0].legend(frameon=False, fontsize=6.3, ncol=2)
    panel(ax[0], T('(a) 逐一移除運轉規則', '(a) Removing one rule at a time'))
    for k, (cq, ce, l, mk) in enumerate([('豐水期流量', '豐水期能量', T('豐水期（5–10 月）', 'Wet (May–Oct)'), 'o'), ('枯水期流量', '枯水期能量', T('枯水期（11–4 月）', 'Dry (Nov–Apr)'), 's')]):
        for g in GROUPS:
            ax[1].annotate('', xy=(k, d.loc[g, ce]), xytext=(k, d.loc[g, cq]), arrowprops=dict(arrowstyle='-|>', color=GCOL[g], lw=1.1))
            ax[1].scatter([k], [d.loc[g, cq]], color=GCOL[g], s=14, marker=mk, zorder=3)
    ax[1].set_xticks([0, 1]); ax[1].set_xticklabels([T('豐水期', 'Wet season'), T('枯水期', 'Dry season')]); ax[1].set_xlim(-0.6, 1.6)
    ax[1].axhline(0, color=INK, lw=0.6); grid(ax[1]); ax[1].set_ylabel(T('偏差中位數 (%)', 'Median bias (%)'))
    panel(ax[1], T('(b) 流量偏差（點）→ 發電偏差（箭頭）', '(b) Flow bias (dot) → energy bias (arrow)'))
    ax[1].legend(handles=[Line2D([], [], color=GCOL[g], lw=1.2, label=glab(g)) for g in GROUPS], frameon=False, fontsize=6.3, loc='lower left')
    fig.tight_layout(); save(fig, 'FigS_rules')

def s_m382():
    s = pd.read_csv(RAW + 'results/03_台東大橋cha001_逐日流量/最近站_cms.csv', encoding=enc, usecols=['日期', 'm511', 'm382'], parse_dates=['日期']).set_index('日期')
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.6), gridspec_kw={'width_ratios': [1.8, 1]})
    y = s.loc['2020']
    ax[0].plot(y.index, y.m511, color=INK, lw=0.8, label=T('九站基準 m511', 'Nine-gauge m511'))
    ax[0].plot(y.index, y.m382, color='#D55E00', lw=0.8, label=T('m382（缺電光、向陽）', 'm382 (no Dianguang, Xiangyang)'))
    ax[0].set_yscale('log'); grid(ax[0]); ax[0].set_ylabel(T('日流量 (m³/s)', 'Discharge (m³ s⁻¹)')); ax[0].legend(frameon=False, fontsize=6.8)
    panel(ax[0], T('(a) 2020 年逐日流量', '(a) Daily discharge, 2020'))
    for c, col in (('m511', INK), ('m382', '#D55E00')):
        x = np.sort(s[c].values)[::-1]; p = np.arange(1, len(x) + 1) / (len(x) + 1) * 100; ax[1].plot(p, x, color=col, lw=1)
    ax[1].set_yscale('log'); grid(ax[1], 'both'); ax[1].set_xlabel(T('超越機率 (%)', 'Exceedance (%)')); panel(ax[1], T('(b) 全期流量延時曲線', '(b) Flow-duration curve'))
    nse = 1 - ((s.m382 - s.m511) ** 2).sum() / ((s.m511 - s.m511.mean()) ** 2).sum()
    q80 = (np.percentile(s.m382, 20) / np.percentile(s.m511, 20) - 1) * 100
    ax[1].text(3, 0.02 if s.values.min() < 0.1 else 0.5, f'NSE = {nse:.3f}\nQ80 {q80:+.1f}%', fontsize=6.8, transform=ax[1].get_yaxis_transform() if False else ax[1].transData)
    fig.tight_layout(); save(fig, 'FigS_m382'); print('m382', nse, q80)

def s_head():
    d = pd.read_csv(E913 + 'E12_水頭核對.csv', encoding=enc)
    fig, ax = plt.subplots(figsize=(5.2, 2.6)); x = np.arange(len(d)); w = 0.38
    ax.bar(x - w / 2, d['模型水頭_m'], w, color='#0072B2', label=T('模型水頭（坡度 × min(L, 1 km)）', 'Model head (slope × min(L, 1 km))'), zorder=3)
    ax.bar(x + w / 2, d['DEM水頭_m'], w, color='#E69F00', label=T('20 m DEM 水頭', '20-m DEM head'), zorder=3)
    for i, r in d.iterrows(): ax.text(i, max(r['模型水頭_m'], r['DEM水頭_m']) + 3, f"{r['比值']:.2f}", ha='center', fontsize=6.2)
    ax.set_xticks(x); ax.set_xticklabels([f"{r}\n{c}" for r, c in zip(d['排名'], d['場址'])], fontsize=6.3)
    ax.set_ylabel(T('水頭 (m)', 'Head (m)')); grid(ax); ax.legend(frameon=False, fontsize=6.6, loc='upper right')
    fig.tight_layout(); save(fig, 'FigS_head')

def s_s1methods():
    t = pd.read_csv(OS + 'T1_四方法三情境_中位數與ANOVA.csv', encoding=enc); d = t[t['情境'] == SC['S1']].set_index('方法')
    fig, ax = plt.subplots(figsize=(4.8, 2.7)); w = 0.2
    for k, g in enumerate(GROUPS): ax.bar(np.arange(4) + (k - 1.5) * w, d.loc[METHODS, g], w, color=GCOL[g], label=glab(g), zorder=3)
    ax.set_xticks(range(4)); ax.set_xticklabels([f"{mlab(m)}\nR²={d.loc[m, 'R2配置']:.2f}" for m in METHODS])
    ax.axhline(0, color=INK, lw=0.6); grid(ax); ax.set_ylabel(T('S1 年發電量偏差中位數 (%)', 'Median S1 energy bias (%)')); ax.legend(frameon=False, fontsize=6.5, ncol=2)
    fig.tight_layout(); save(fig, 'FigS_S1methods')

def s_idwcount():
    d = pd.read_csv(E913 + 'E7_兩站都在_站數.csv', encoding=enc)
    fig, ax = plt.subplots(figsize=(4.0, 2.6))
    for m in ['最近站', 'IDW', 'Kriging']: ax.plot(d.k, d[m], marker='o', ms=3, color=MCOL[m], lw=1.2, label=mlab(m))
    ax.axhline(0, color=INK, lw=0.6); grid(ax); ax.set_xlabel(T('保留站數（兩關鍵站皆保留）', 'Retained gauges (both key gauges kept)'))
    ax.set_ylabel(T('S1 年發電量偏差中位數 (%)', 'Median S1 energy bias (%)')); ax.legend(frameon=False, fontsize=6.8)
    fig.tight_layout(); save(fig, 'FigS_IDWcount')

def s_design():
    e = pd.read_csv(RAW + 'results/09_延伸分析結果_供參考/01_最近站_發電參數敏感度_重新設計.csv', encoding=enc)
    e = e[e['mask'].isin(u383['mask'])]
    cols = [('正式設定', T('正式設定', 'Default')), ('引水0.5km', T('引水 0.5 km', 'Diversion 0.5 km')), ('引水2km', T('引水 2 km', 'Diversion 2 km')),
            ('設計流量Q50', T('設計流量 Q50', 'Design flow Q50')), ('保留流量Q90', T('保留流量 Q90', 'Reserve flow Q90')), ('不設最低運轉', T('不設最低運轉', 'No minimum load'))]
    m = e.groupby('高山站分組')[[c for c, _ in cols]].median().loc[GROUPS]
    fig, ax = plt.subplots(figsize=(6.0, 2.7)); w = 0.13
    for k, (c, l) in enumerate(cols): ax.bar(np.arange(4) + (k - 2.5) * w, m[c], w, color=plt.cm.Blues(0.3 + 0.12 * k) if k else '#222', label=l, zorder=3)
    ax.set_xticks(range(4)); ax.set_xticklabels([glab(g) for g in GROUPS]); ax.axhline(0, color=INK, lw=0.6); grid(ax)
    ax.set_ylabel(T('S2 年發電量偏差中位數 (%)', 'Median S2 energy bias (%)')); ax.legend(frameon=False, fontsize=6.3, ncol=3, loc='upper left')
    fig.tight_layout(); save(fig, 'FigS_design'); print(m.round(1))

if __name__ == '__main__':
    for f in (sys.argv[1:] or ['wb', 'e9', 's1threshold', 'borrow', 's1prop', 'rules', 'm382', 'head', 's1methods', 'idwcount', 'design']):
        globals()['s_' + f]()
