import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import *
import os, numpy as np, pandas as pd, matplotlib, json
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib import font_manager
for f in font_manager.findSystemFonts():
    if 'NotoSansCJK' in f: font_manager.fontManager.addfont(f)
plt.rcParams.update({'font.family': 'Noto Sans CJK TC', 'axes.unicode_minus': False, 'font.size': 11})
R = pstr(WORK); A = pstr(ANALYSIS_FULL); F = pstr(PRODUCTS); os.makedirs(F, exist_ok=True)
d = pd.read_csv(f'{A}/全部組合_三層指標.csv', index_col=0)
COL = {'霧鹿＋向陽都保留': '#2ca02c', '只留霧鹿': '#1f77b4', '只留向陽': '#ff7f0e', '兩站都拿掉': '#d62728'}
ORDER = list(COL)
absmed = lambda s: s.abs().median()

# ---------- 圖2 誤差傳遞 ----------
fig, ax = plt.subplots(1, 2, figsize=(15, 6))
g = d.groupby('k')
lines = [('驗證站_|總量偏差|', '雨量：驗證站點雨量總量偏差', '#9467bd', 'o'), ('面雨量偏差_pct', '雨量：流域面雨量偏差', '#8c564b', 's'),
         ('對基準_PBIAS', '流量：總量偏差 PBIAS', '#1f77b4', '^'), ('對基準_Q80誤差_pct', '流量：枯水 Q80', '#17becf', 'v'),
         ('總發電量偏差_pct', '發電：流域總年發電量', '#d62728', 'D'), ('場址發電量絕對誤差中位數_pct', '發電：單一場址年發電量', '#ff7f0e', 'P')]
for c, lab, col, mk in lines:
    s = g[c].apply(lambda x: x.abs().median()) if c != '場址發電量絕對誤差中位數_pct' else g[c].median()
    ax[0].plot(s.index, s.values, marker=mk, color=col, label=lab, lw=2)
ax[0].set_xlabel('保留雨量站數'); ax[0].set_ylabel('絕對誤差中位數 (%)'); ax[0].set_title('(a) 各層誤差隨站數變化（511 組的中位數）')
ax[0].legend(fontsize=9); ax[0].grid(alpha=.3); ax[0].set_xticks(range(1, 10))
for grp in ORDER:
    s = d[d['山區站'] == grp]
    ax[1].scatter(s['面雨量偏差_pct'], s['對基準_PBIAS'], s=14, color=COL[grp], alpha=.6, marker='o')
    ax[1].scatter(s['面雨量偏差_pct'], s['總發電量偏差_pct'], s=14, color=COL[grp], alpha=.6, marker='x')
x = np.linspace(-30, 80, 10); ax[1].plot(x, x, 'k--', lw=1, label='1:1（誤差不變）')
for lab, col in COL.items(): ax[1].scatter([], [], color=col, label=lab)
ax[1].scatter([], [], marker='o', color='gray', label='● 流量總量偏差'); ax[1].scatter([], [], marker='x', color='gray', label='× 總發電量偏差')
b1 = np.polyfit(d['面雨量偏差_pct'], d['對基準_PBIAS'], 1)[0]; b2 = np.polyfit(d['面雨量偏差_pct'], d['總發電量偏差_pct'], 1)[0]
ax[1].text(0.02, 0.97, f'雨量偏差 1% → 流量偏差約 {b1:.1f}% → 發電量偏差約 {b2:.1f}%（線性迴歸斜率）', transform=ax[1].transAxes, va='top', fontsize=10,
           bbox=dict(fc='white', alpha=.85))
ax[1].set_xlabel('流域面雨量偏差 (%)'); ax[1].set_ylabel('偏差 (%)'); ax[1].set_title('(b) 誤差傳遞：雨量 → 流量 → 發電量（每點＝一組站網）')
ax[1].grid(alpha=.3); ax[1].legend(fontsize=8.5, loc='lower right')
fig.suptitle('圖2　雨量站減量的誤差傳遞（以 9 站全開為基準）', fontsize=14); fig.tight_layout(); fig.savefig(f'{F}/圖2_誤差傳遞.png', dpi=150); plt.close()

# ---------- 圖3 站數 vs 誤差，依山區站分組 ----------
fig, ax = plt.subplots(1, 3, figsize=(17, 5.5))
for a, (c, t) in zip(ax, [('對基準_Q80誤差_pct', '枯水流量 Q80 誤差 (%)'), ('總發電量偏差_pct', '流域總年發電量偏差 (%)'), ('前10名重疊率_pct', '前 10 名場址重疊率 (%)')]):
    for grp in ORDER:
        s = d[d['山區站'] == grp]; off = {'霧鹿＋向陽都保留': -.21, '只留霧鹿': -.07, '只留向陽': .07, '兩站都拿掉': .21}[grp]
        a.scatter(s.k + off, s[c], s=9, color=COL[grp], alpha=.45)
        m = s.groupby('k')[c].median(); a.plot(m.index, m.values, color=COL[grp], lw=2.2, label=grp)
    a.axhline(100 if '重疊' in c else 0, color='gray', ls='--', lw=.8); a.set_title(t); a.set_xlabel('保留雨量站數'); a.grid(alpha=.3); a.set_xticks(range(1, 10))
ax[0].set_ylim(-110, 260); ax[1].set_ylim(-60, 130); ax[2].set_ylim(-5, 105); ax[0].legend(fontsize=9)
fig.suptitle('圖3　「留哪幾站」比「留幾站」重要：依高山雨量站（霧鹿 925 m、向陽 2362 m）是否保留分組（點＝各組合，線＝中位數）', fontsize=13)
fig.tight_layout(); fig.savefig(f'{F}/圖3_站數與配置_誤差.png', dpi=150); plt.close()

# ---------- 圖4 年份穩定性 ----------
y = pd.read_csv(f'{A}/逐年_cha001指標.csv')
y = y.merge(d[['山區站']], left_on='mask', right_index=True)
fig, ax = plt.subplots(1, 2, figsize=(14, 5))
for yr, s in y.groupby('year'):
    m = s.groupby('k')['Q80誤差_pct'].apply(lambda x: x.abs().median()); ax[0].plot(m.index, m.values, marker='o', label=str(yr))
    m2 = s.groupby('山區站')['Q80誤差_pct'].median().reindex(ORDER); ax[1].plot(range(4), m2.values, marker='o', label=str(yr))
ax[0].set_xlabel('保留雨量站數'); ax[0].set_ylabel('|Q80 誤差| 中位數 (%)'); ax[0].set_title('(a) 依站數'); ax[0].legend(title='年份', fontsize=9); ax[0].grid(alpha=.3)
ax[1].set_xticks(range(4)); ax[1].set_xticklabels(ORDER); ax[1].set_ylabel('Q80 誤差中位數 (%)'); ax[1].set_title('(b) 依山區站保留情形'); ax[1].axhline(0, color='gray', lw=.8); ax[1].grid(alpha=.3)
fig.suptitle('圖4　結論在不同年份是否成立（台東大橋，逐年計算）', fontsize=14); fig.tight_layout(); fig.savefig(f'{F}/圖4_年份穩定性.png', dpi=150); plt.close()

# ---------- 圖5 模型對實測 ----------
import datetime as dt
obs = {}
for l in list(open(pstr(OBS_FLOW), encoding='utf-8-sig'))[1:]:
    a_, b_ = l.strip().split(',')
    try: obs[pd.to_datetime(a_, format='%d/%m/%Y')] = float(b_)
    except: pass
obs = pd.Series(obs)
z = np.load(f'{R}/allcha/m511.npz'); q = pd.Series(z['flow'][list(z['channels']).index('cha001')].astype(float), index=pd.to_datetime(z['dates']))
com = q.index.intersection(obs.index)
fig, ax = plt.subplots(1, 2, figsize=(15, 5), gridspec_kw={'width_ratios': [2, 1]})
ax[0].plot(obs[com], color='k', lw=.8, label='台東大橋實測'); ax[0].plot(q[com], color='#1f77b4', lw=.8, label='模擬（9 站）')
ax[0].set_yscale('log'); ax[0].set_ylabel('日流量 (m³/s)'); ax[0].legend(); ax[0].grid(alpha=.3); ax[0].set_title('(a) 逐日流量（對數座標）')
for s_, lab, col in [(obs[com], '實測', 'k'), (q[com], '模擬（9 站）', '#1f77b4')]:
    v = np.sort(s_.values)[::-1]; p = np.arange(1, len(v) + 1) / (len(v) + 1) * 100; ax[1].plot(p, v, color=col, label=lab)
ax[1].set_yscale('log'); ax[1].set_xlabel('超越機率 (%)'); ax[1].set_ylabel('流量 (m³/s)'); ax[1].set_title('(b) 流量延時曲線'); ax[1].grid(alpha=.3)
for p_ in (80, 90): ax[1].axvline(p_, color='gray', ls=':', lw=.8)
r = d.loc[511]
ax[1].legend(title=f"KGE {r['對實測_KGE']:.2f}　NSE {r['對實測_NSE']:.2f}\n總量 {r['對實測_PBIAS']:+.0f}%　Q80 {r['對實測_Q80誤差_pct']:+.0f}%　Q90 {r['對實測_Q90誤差_pct']:+.0f}%", fontsize=9, title_fontsize=9)
fig.suptitle('圖5　基準模型（9 站）與台東大橋實測流量比較（2017/1–2023/7）', fontsize=14); fig.tight_layout(); fig.savefig(f'{F}/圖5_模型對實測.png', dpi=150); plt.close()

# ---------- 表 ----------
t1 = d.groupby('k').agg(組合數=('stations', 'size'), 驗證站雨量總量偏差=('驗證站_|總量偏差|', 'median'), 面雨量偏差=('面雨量偏差_pct', absmed),
      流量總量偏差=('對基準_PBIAS', absmed), Q80誤差=('對基準_Q80誤差_pct', absmed), Q90誤差=('對基準_Q90誤差_pct', absmed), KGE=('對基準_KGE', 'median'),
      總發電量偏差=('總發電量偏差_pct', absmed), 單一場址發電量誤差=('場址發電量絕對誤差中位數_pct', 'median'), 前10名重疊率=('前10名重疊率_pct', 'median'),
      停機天數變化=('停機天數變化中位數', 'median')).round(1)
t1.index.name = '保留站數'
t1['站密度_站每100km2'] = (t1.index / 1574.08 * 100).round(2)
t2 = d.groupby('山區站').agg(組合數=('stations', 'size'), 面雨量偏差=('面雨量偏差_pct', 'median'), 流量總量偏差=('對基準_PBIAS', 'median'),
      Q80誤差=('對基準_Q80誤差_pct', 'median'), Q90誤差=('對基準_Q90誤差_pct', 'median'), 總發電量偏差=('總發電量偏差_pct', 'median'),
      單一場址發電量誤差=('場址發電量絕對誤差中位數_pct', 'median'), 前10名重疊率=('前10名重疊率_pct', 'median'), 停機天數變化=('停機天數變化中位數', 'median')).reindex(ORDER).round(1)
with pd.ExcelWriter(f'{F}/表1-4_結果彙整.xlsx') as w:
    t1.to_excel(w, sheet_name='表1 依站數')
    t2.to_excel(w, sheet_name='表2 依高山站保留情形')
    S = pd.read_csv(f'{A}/候選場址_設計流量Q30.csv')
    S.head(20)[['基準排名', 'channel', '集水面積_km2', '水頭_m', 'Q30', 'Q95', '水輪機', '裝置容量_kW', '基準年發電量_MWh', '基準容量因子', '基準停機天數']].round(2).to_excel(w, sheet_name='表3 前20名候選場址', index=False)
    cfg = json.load(open(pstr(HYDRO_CFG)))
    pd.DataFrame([['效率 η', '0.7', '沿用團隊卑南溪論文'], ['保留流量', '各場址基準 Q95', '臺灣常用生態基流量（濁水溪生態基流量文獻）'],
                  ['設計流量', '各場址基準 Q30（敏感度：Q50）', '無統一標準，以兩種比較'], ['水頭', '河段坡度 × min(河段長, 1 km)', '假設 1 km 引水路，各場址一致'],
                  ['水輪機水頭範圍', 'Kaplan 2–40、Francis 25–350、Pelton 50–1300、Cross-flow 5–200 m', 'ESHA (2004) Table 6.3'],
                  ['最低運轉流量（占設計流量）', 'Pelton、雙調節 Kaplan 20%；Francis 50%；Cross-flow 1/6', 'ESHA (2004)；Oyebode & Olaoye (2019)'],
                  ['候選場址條件', '水頭 ≥ 2 m、設計流量 ≥ 0.1 m³/s、設計流量 > 保留流量', f"Q30 下 {len(S)} 個河段符合"]],
                 columns=['項目', '設定', '依據']).to_excel(w, sheet_name='表4 發電參數', index=False)
print(t1.to_string()); print(t2.to_string())
