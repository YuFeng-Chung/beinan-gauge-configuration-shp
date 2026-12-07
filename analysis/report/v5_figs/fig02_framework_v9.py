"""Fig. 2 Research framework, v9 (2026-12-07, claude-chat): RQ4 box adds uniform rainfall scaling (E18), matching Table 4.
v8 (2026-11-28, claude-chat): RQ4 box drops C1–C4 labels (conclusions now referred to by RQ).
v7 (2026-11-28, claude-chat): RQs re-scoped to the story line (Xinwu E13 → RQ1; RQ3 = site selection; RQ4 = robustness of C1–C4).
v6 (2026-11-26, claude-chat).
Checked against manuscript Table 4 (E-codes), §2.3 QC script (qc_9gauges.py: CODiS neighbours within 10 km),
validation/V0_驗證站清單.csv (16 CWA gauges) and §2.5 CAI background (TReAD 1991–2020 vs elevation).
Changes vs v5: CWA box split into QC neighbours vs 16 independent gauges (linked to RQ4 by ◆ tag instead of a footnote);
TReAD now feeds both the CAI background and SWAT+; S1 marked supplementary; RQ boxes list E-codes as in Table 4;
real arrow between methods and runs; tier labels as side bands.
Usage: python fig02_framework_v6.py ; RGNS_LANG=en python fig02_framework_v6.py
"""
from common import *
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle

fig = plt.figure(figsize=(7.2, 7.25))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 100); ax.set_ylim(0, 100.5); ax.axis('off')

PAL = {  # fill, edge
    'in':  ('#EEF3F8', '#4F6F8F'),
    'pre': ('#F5F1E8', '#86724A'),
    'exp': ('#E8F3EE', '#357A5C'),
    'out': ('#FFF4E3', '#B26E12'),
    'an':  ('#F2EDF7', '#6E5193'),
}
ARROW = '#5A5A5A'
VAL = '#4F6F8F'  # colour of the ◆ validation tag
X0 = 6.5         # left edge of boxes (gutter holds tier bands)
XR = 98.5        # right edge

def box(x, y, w, h, title, body, tier, tsize=7.4, bsize=6.25, body_dy=None):
    fc, ec = PAL[tier]
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0,rounding_size=1.2', fc=fc, ec=ec, lw=0.8, zorder=2))
    nt = title.count('\n') + 1
    ax.text(x + w / 2, y + h - 1.5, title, ha='center', va='top', fontsize=tsize, fontweight='bold', color=ec,
            linespacing=1.15, zorder=3)
    ty = y + h - 1.5 - (2.75 * nt + 0.9 if body_dy is None else body_dy)
    ax.plot([x + 2, x + w - 2], [ty + 0.55, ty + 0.55], color=ec, lw=0.35, alpha=0.45, zorder=3)
    ax.text(x + w / 2, ty - 0.35, body, ha='center', va='top', fontsize=bsize, color=INK, linespacing=1.38, zorder=3)

def arr(x1, y1, x2, y2, col=ARROW, lw=0.8, ls='-'):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle='-|>', mutation_scale=7.5, lw=lw, color=col,
                                 shrinkA=0, shrinkB=0, linestyle=ls, zorder=1))

def elbow(x1, y1, x2, y2, ym, col=ARROW, lw=0.8):
    ax.plot([x1, x1, x2], [y1, ym, ym], color=col, lw=lw, zorder=1, solid_joinstyle='miter', solid_capstyle='projecting')
    arr(x2, ym, x2, y2, col=col, lw=lw)

def band(y, h, label, tier):
    fc, ec = PAL[tier]
    ax.add_patch(Rectangle((0.6, y), 3.6, h, fc=ec, ec='none', alpha=0.9, zorder=1))
    ax.text(2.4, y + h / 2, label, rotation=90, ha='center', va='center', fontsize=6.6, color='white',
            fontweight='bold', linespacing=1.1, zorder=2)

# ---------------- Tier 1: data ----------------
y1, h1 = 85.5, 13
band(y1, h1, T('資料', 'Data'), 'in')
gap = 1.6; w1 = (XR - X0 - 3 * gap) / 4
xs1 = [X0 + i * (w1 + gap) for i in range(4)]
box(xs1[0], y1, w1, h1, T('水利署 9 雨量站', '9 WRA rain gauges'),
    T('逐日雨量 2015–2024\n減站對象（2⁹ − 1 子集）', 'Daily rainfall 2015–2024\nObjects of removal'), 'in')
box(xs1[1], y1, w1, h1, T('氣象署 CODiS 雨量站', 'CWA CODiS gauges'),
    T('10 km 內鄰站：品質檢查\n◆ 16 獨立站：外部驗證\n（不參與減站）', 'Neighbours ≤ 10 km: QC\n◆ 16 independent gauges:\nexternal validation'), 'in')
box(xs1[2], y1, w1, h1, T('TReAD 2 km 網格', 'TReAD 2-km grid'),
    T('1991–2020 氣候值（CAI）\n其他氣象要素\n較濕基準（E6、E10）', '1991–2020 climatology (CAI)\nOther weather variables\nWetter reference (E6, E10)'), 'in')
box(xs1[3], y1, w1, h1, T('地形、土地、土壤、流量', 'Terrain, land, soil, flow'),
    T('20 m DEM、WorldCover\n土壤圖\n臺東大橋日流量', '20-m DEM, WorldCover\nSoil map\nOutlet daily discharge'), 'in')

# ---------------- Tier 2: preprocessing ----------------
y2, h2 = 66.5, 14
band(y2, h2, T('前處理', 'Pre-\nprocessing'), 'pre')
xq, wq = X0, 33.5                       # QC
xc, wc = xq + wq + 2.0, 20.5            # CAI background
xsw = xc + wc + 2.0; wsw = XR - xsw     # SWAT+
box(xq, y2, wq, h2, T('雨量品質檢查（§2.3）', 'Rainfall quality control (§2.3)'),
    T('五項準則（A–E）＋逐日人工確認\n確認錯誤 3 處、存疑 2 處\n主分析用官方原始值\n修正值僅作敏感度分析',
      'Five rules (A–E) + manual check\n3 errors confirmed, 2 doubtful\nOfficial values in main analysis\nCorrected series: sensitivity only'), 'pre')
box(xc, y2, wc, h2, T('CAI 背景場（§2.5）', 'CAI background (§2.5)'),
    T('年雨量對高程迴歸\nC(z) = 1,460 + 0.715 z\nR² = 0.41', 'Annual rainfall\nvs. elevation\nC(z) = 1,460 + 0.715 z\nR² = 0.41'), 'pre')
box(xsw, y2, wsw, h2, T('SWAT+ 基準模型（§2.2）', 'SWAT+ reference model (§2.2)'),
    T('rev 61.0.2；29 子集水區、295 HRU\n442 氣象點；暖機 2015–2016\n分析 2017-01-01～2023-07-01（2,373 d）\n參數不率定；PLAPS = 0\n基準對實測僅作診斷（E0、E5、E6、E9；§3.1）',
      'rev. 61.0.2; 29 subbasins, 295 HRUs\n442 weather points; warm-up 2015–2016\nAnalysis 2017-01-01 to 2023-07-01\nUncalibrated; PLAPS = 0\nFit to observed: diagnosis only (§3.1)'),
    'pre', bsize=6.05)
# data -> preprocessing
arr(xs1[0] + w1 / 2, y1, xs1[0] + w1 / 2, y2 + h2)
arr(xs1[1] + w1 * 0.3, y1, xs1[1] + w1 * 0.3, y2 + h2)
elbow(xs1[2] + w1 * 0.15, y1, xc + wc / 2, y2 + h2, (y1 + y2 + h2) / 2)
arr(xs1[2] + w1 * 0.8, y1, xs1[2] + w1 * 0.8, y2 + h2)
arr(xs1[3] + w1 / 2, y1, xs1[3] + w1 / 2, y2 + h2)

# ---------------- Tier 3: controlled experiment ----------------
y3, h3 = 49, 12
band(y3, h3, T('受控實驗', 'Controlled\nexperiment'), 'exp')
we = 27.5; xe = [X0, X0 + we + 5.0, XR - we]
box(xe[0], y3, we, h3, T('全子集減站（§2.5）', 'All-subset removal (§2.5)'),
    T('2⁹ − 1 = 511 個保留子集\n依霧鹿、向陽保留狀態分四組\n最近站法不重複 383 組', '2⁹ − 1 = 511 retained subsets\nFour groups by Wulu/Xiangyang\n383 unique runs (nearest)'), 'exp')
box(xe[1], y3, we, h3, T('四種雨量分配法（§2.5）', 'Four allocation methods (§2.5)'),
    T('最近站（主結果）、IDW\n普通克利金、CAI\n442 × 9 權重矩陣，全期固定', 'Nearest (main), IDW\nOrdinary kriging, CAI\n442 × 9 weights, time-invariant'), 'exp')
box(xe[2], y3, we, h3, T('2,044 次 SWAT+ 模擬', '2,044 SWAT+ runs'),
    T('511 子集 × 4 方法\n只替換雨量，其餘固定\n參照 = 同方法九站模擬 m511', '511 subsets × 4 methods\nOnly rainfall replaced\nReference = same-method m511'), 'exp')
ax.text(xe[0] + we + 2.5, y3 + h3 / 2, '×', fontsize=13, ha='center', va='center', color=PAL['exp'][1])
arr(xe[1] + we, y3 + h3 / 2, xe[2], y3 + h3 / 2, col=PAL['exp'][1], lw=1.0)
# preprocessing -> experiment
arr(xq + wq * 0.45, y2, xq + wq * 0.45, y3 + h3)
arr(xc + wc / 2, y2, xc + wc / 2, y3 + h3)
arr(xe[2] + we / 2, y2, xe[2] + we / 2, y3 + h3)

# ---------------- Tier 4: outputs ----------------
y4, h4 = 29, 13
band(y4, h4, T('三層輸出', 'Outputs'), 'out')
wr, wf = 20.0, 20.0; xr = X0; xf = xr + wr + 4.0; xh = xf + wf + 4.0; wh = XR - xh
box(xr, y4, wr, h4, T('雨量層', 'Rainfall'), T('流域面雨量偏差\n逐站借雨偏差與接手面積', 'Areal rainfall bias\nGauge borrowing\nTakeover area'), 'out')
box(xf, y4, wf, h4, T('流量層', 'Streamflow'), T('出口 PBIAS\nQ80、Q90 偏差\n（NSE、KGE 輔助）', 'Outlet PBIAS\nQ80, Q90 bias\n(NSE, KGE aux.)'), 'out')
box(xh, y4, wh, h4, T('小水力層（§2.6，Q₃₀ 設計）', 'Small hydropower (§2.6, Q₃₀ design)'),
    T('S2 規劃估值：缺站流量選址、設計並估算\nS3 模擬運轉：S2 設計 × 九站參照流量\nS1 固定設計（補充）：九站設計 × 缺站流量\n年發電量、停機天數、選址與排名',
      'S2 planning: siting, design & energy on reduced flow\nS3 operation: S2 design run on nine-gauge flow\nS1 fixed design (suppl.): reference design, reduced flow\nEnergy, downtime, site selection, ranking'),
    'out', bsize=6.05)
ym34 = (y3 + y4 + h4) / 2
col_r = X0 + ((XR - X0 - 3 * gap) / 4) / 2          # RQ1 column
col_f = X0 + 1.5 * ((XR - X0 - 3 * gap) / 4) + gap  # RQ2 column
col_h = X0 + 3.5 * ((XR - X0 - 3 * gap) / 4) + 3 * gap  # hydropower column = RQ4 column
elbow(xe[1] + we * 0.3, y3, col_r, y4 + h4, ym34 + 0.9)          # allocation -> rainfall layer
arr(col_h, y3, col_h, y4 + h4)      # runs -> hydropower
elbow(xe[2] + we * 0.15, y3, col_f, y4 + h4, ym34 - 0.9)          # runs -> streamflow
arr(xr + wr, y4 + h4 / 2, xf, y4 + h4 / 2)
arr(xf + wf, y4 + h4 / 2, xh, y4 + h4 / 2)

# ---------------- Tier 5: RQs ----------------
y5, h5 = 3, 21
band(y5, h5, T('分析與研究問題', 'Analyses & RQs'), 'an')
w5 = (XR - X0 - 3 * gap) / 4; xs5 = [X0 + i * (w5 + gap) for i in range(4)]
RQ = [
    (T('RQ1 站數或\n配置', 'RQ1 Count or\nconfiguration'),
     T('站數 × 配置 ANOVA\n精確 Shapley 值\n站數曲線（E1）\n新武有／無 255 對（E13）\n§3.2',
       'Count × config. ANOVA\nExact Shapley values\nCount curves (E1)\n255 Xinwu pairs (E13)\n§3.2')),
    (T('RQ2 誤差傳遞與\n規劃—運轉落差', 'RQ2 Propagation;\nplanning vs operation'),
     T('雨量→流量→發電斜率（E2）\nS2／S3、逐年停機（E4）\n發電參數與設計流量（E8）\n運轉規則（E11）\n§3.3',
       'Rain→flow→energy (E2)\nS2 vs S3; yearly (E4)\nHydropower settings (E8)\nOperating rules (E11)\n§3.3')),
    (T('RQ3 場址選擇\n與排名', 'RQ3 Site selection\nand ranking'),
     T('精確率／召回率（E3）\n排名 ρ、前 10 名\n場址偏差—海拔 ρ\n水頭核對（E12）\n§3.4',
       'Precision / recall (E3)\nRank ρ, top-10\nSite bias vs elevation\nHead check (E12)\n§3.4')),
    (T('RQ4 結論的\n穩健性', 'RQ4 Robustness of\nthe conclusions'),
     T('四種分配法（E7）\n◆ 16 站雨量驗證\nTReAD（E10）、PLAPS（E17）\n雨量修正、土壤、率定（E15–16）\n雨量等比例放大（E18）\nRQ1–RQ3 結論檢驗；§3.5',
       'Four methods (E7)\n◆ 16-gauge validation\nTReAD (E10), PLAPS (E17)\nQC, soil, calib. (E15–16)\nUniform scaling (E18)\nTests of RQ1–RQ3; §3.5')),
]
for x, (t, bd) in zip(xs5, RQ):
    box(x, y5, w5, h5, t, bd, 'an', tsize=7.1, bsize=6.0, body_dy=5.9)
# which output layers each RQ uses, traced in the analysis code (2026-11-26)
USE = [(1, 1, 1), (1, 1, 1), (0, 0, 1), (1, 1, 1)]   # v7: E13 (rain take-over area) moved to RQ1; RQ3 = site metrics only   # from code: B1 anova/shapley, both_designs_stats, figs_main fig06–fig12, e10_three
LAY = [T('雨量', 'Rain'), T('流量', 'Flow'), T('發電', 'Power')]
OC = PAL['out'][1]
for x, use in zip(xs5, USE):
    yy = y5 + 2.0; step = w5 / 3.3; x0 = x + w5 / 2 - step
    for k, (u, lab) in enumerate(zip(use, LAY)):
        cx = x0 + k * step
        ax.scatter([cx - 2.3], [yy], s=11, marker='o', facecolor=OC if u else 'white', edgecolor=OC, lw=0.7, zorder=4)
        ax.text(cx - 1.4, yy, lab, ha='left', va='center', fontsize=5.6, color=OC if u else '#B9A27F', zorder=4)
# fan-out bus from outputs
yb = y4 - 2.2
drops = (col_r, col_f, col_h)   # rainfall→RQ1 column, flow→RQ2 column, hydropower centre
assert xr < drops[0] < xr + wr and xf < drops[1] < xf + wf
bx = sorted(list(drops) + [x + w5 / 2 for x in xs5])
ax.plot([bx[0], bx[-1]], [yb, yb], color=ARROW, lw=0.8, zorder=1, solid_capstyle='projecting')
for xx in drops:
    ax.plot([xx, xx], [y4, yb], color=ARROW, lw=0.8, zorder=1, solid_capstyle='projecting')
for x in xs5:
    arr(x + w5 / 2, yb, x + w5 / 2, y5 + h5)
ft = ax.text(XR, 0.6, T('◆ 氣象署 16 獨立站不進入模型，直接用於 RQ4 雨量驗證', '◆ The 16 CWA gauges bypass the model and enter RQ4 directly'),
             ha='right', va='bottom', fontsize=5.8, color=VAL)
ax.text(X0, 0.6, T('●／○ 該研究問題使用／未使用的輸出層', '●/○ Output layer used / not used by each RQ'),
        ha='left', va='bottom', fontsize=5.8, color=PAL['out'][1])
save(fig, 'Fig02_framework_v9')
