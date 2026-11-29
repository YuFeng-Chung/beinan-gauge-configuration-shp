"""補充圖：S2 場址上游平均海拔與年發電偏差（最近站 383 組），中文化並改為 (c)–(f) 子圖，供與 S1 海拔圖合併為同一張補充圖。
2026-11-29, claude-chat。資料：analysis/v46_audit/s2/S2_配置別逐場址中位數.csv、S2_海拔相關彙整.csv（由 v46_audit/s2/s2_site_elevation.py 產生）。
用法：python figS_site_elev_s2.py ; RGNS_LANG=en python figS_site_elev_s2.py
"""
from common import *
import pandas as pd
enc = 'utf-8-sig'
d = pd.read_csv(AN + 'v46_audit/s2/S2_配置別逐場址中位數.csv', encoding=enc)
st = pd.read_csv(AN + 'v46_audit/s2/S2_海拔相關彙整.csv', encoding=enc).set_index('configuration')
G = ['兩站都在', '缺向陽', '缺霧鹿', '兩站都缺']
fig, ax = plt.subplots(2, 2, figsize=(7.2, 4.6), sharex=True, sharey=True)
for k, (a, g) in enumerate(zip(ax.flat, G)):
    s = d[d.configuration == g].dropna(subset=['median_s2_pct'])
    a.axhline(0, color='#7a8390', lw=.6, zorder=0)
    a.scatter(s.upstream_elevation_m, s.median_s2_pct, s=6 + 22 * s.selection_pct / 100, c=GCOL[g], alpha=.75, lw=.3, edgecolors='white', zorder=3)
    lab = glab(g).replace('\n', '') if callable(glab) else g
    panel(a, f"({'cdef'[k]}) {lab}")
    a.text(.03, .93, T(f"ρ = {st.at[g, 'rho_elevation_vs_median_s2']:+.2f}，{int(st.at[g, 'n_sites'])} 處場址", f"ρ = {st.at[g, 'rho_elevation_vs_median_s2']:+.2f}, {int(st.at[g, 'n_sites'])} sites"),
           transform=a.transAxes, va='top', fontsize=7)
    grid(a)
    if k >= 2: a.set_xlabel(T('場址上游集水區平均海拔（m）', 'Mean upstream catchment elevation (m)'))
    if k % 2 == 0: a.set_ylabel(T('S2 年發電偏差中位數（%）', 'Median S2 energy bias (%)'))
fig.tight_layout(); save(fig, 'FigS_site_elev_S2')
