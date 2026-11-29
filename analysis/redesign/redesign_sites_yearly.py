"""
既有電廠／規劃電廠／完工情境：場址排名、選址重疊與逐年發電量（需讀 295 河段逐日流量，建議在本機跑）

讀取 RawData/RawData(claude整理)/results/07_全河段逐日流量_295河段/<方法>/*.zip（直接讀 zip，不必解壓）
每組合計算：
  既有電廠（原稱固定設計）：場址、Qd、Qres、水輪機由同方法 m511 決定 → 79 場址發電量、排名 Spearman ρ、前 10 名重疊
  規劃電廠（原稱重新設計）：以本組流量重選場址並重定 Q30、Q95 → 場址數、精確率／召回率（對基準場址集合）、
            共同場址的排名 ρ、前 10 名重疊（依河段代號比較）
  完工情境：用本組流量設計（重新設計的場址與 Qd、Qres），但以基準 m511 流量計算發電量
            → 依錯誤資料蓋好的電廠「實際」會發多少電；並算規劃高估＝規劃電廠估值／實現值 − 1
  逐年：三種情境的各年總發電量相對基準（同年）偏差；以及各年停機天數（發電量為 0 的日數，場址平均）相對基準的變化（11/21 新增）
規則與 analyze_full.py / redesign_check.py 相同：H ≥ 2 m、Qd ≥ 0.1、Qd > Qres；η = 0.7；
水輪機與最低運轉比：Pelton 0.2、Kaplan 0.2、Cross-flow 1/6、Francis 0.5。

用法（Mac）：
    cd "<專案資料夾>/analysis/redesign"
    python redesign_sites_yearly.py                    # 四種方法全部
    python redesign_sites_yearly.py --methods 01_最近站  # 只跑一種
注意：Google Drive 的 zip 若是「僅雲端」，請先在 Finder 設為「離線可用」。
需要套件：numpy pandas scipy
輸出：analysis/redesign/out_sites/
"""
import argparse, io, re, sys, time, zipfile
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr

ap = argparse.ArgumentParser()
ap.add_argument('--methods', nargs='*', default=['01_最近站', '02_IDW', '03_Kriging', '04_CAI地形輔助'])
ap.add_argument('--raw', default=None, help='RawData(claude整理) 路徑（預設自動找）')
ap.add_argument('--start', default='2017-01-01', help='npz 沒有 dates 時才用：流量第一天')
A = ap.parse_args()
HERE = Path(__file__).resolve().parent
RAW = Path(A.raw) if A.raw else HERE.parent.parent / 'RawData' / 'RawData(claude整理)'
OUT = HERE / 'out_sites'; OUT.mkdir(exist_ok=True)
ETA = 0.7
attr = pd.read_csv(RAW / 'gis' / '河段屬性_295個.csv', encoding='utf-8-sig').set_index('channel')
combo = pd.read_csv(RAW / 'results' / '01_組合對照表_511組.csv', encoding='utf-8-sig')
dup = set(combo.loc[combo['最近站法_結果與此組完全相同'].notna(), 'mask'])

def group(m):
    w, x = m >> 6 & 1, m >> 7 & 1      # 霧鹿第 6 位元、向陽第 7 位元
    return {(1, 1): '兩站都在', (1, 0): '缺向陽', (0, 1): '缺霧鹿', (0, 0): '兩站都缺'}[(w, x)]

def minf(h, qd):
    out = np.full(h.shape, np.nan); ok = (h >= 2) & (qd >= 0.1)
    pel = ok & (h >= 50) & (qd <= 3); kap = ok & ~pel & (h <= 40) & (qd >= 5)
    cf = ok & ~pel & ~kap & (h >= 5) & (h <= 200); fr = ok & ~pel & ~kap & ~cf & (h > 200)
    rest = ok & ~pel & ~kap & ~cf & ~fr
    out[pel] = .2; out[kap] = .2; out[cf] = 1 / 6; out[fr] = .5; out[rest] = .2
    return out

def design(Q, H):
    qd = np.percentile(Q, 70, axis=1); qr = np.percentile(Q, 5, axis=1); mf = minf(H, qd)
    sel = ~np.isnan(mf) & (qd > qr)
    return np.where(sel)[0], qd[sel], qr[sel], mf[sel]

def daily_power(Q, qd, qr, h, mf):
    qu = np.minimum(qd[:, None], np.maximum(0, Q - qr[:, None]))
    qu = np.where(qu < (mf * qd)[:, None], 0, qu)
    return 9.81 * ETA * qu * h[:, None]          # kW，每場址每日

def iter_npz(folder):
    zs = sorted(folder.glob('*.zip'))
    if not zs: sys.exit(f'找不到 zip：{folder}')
    for z in zs:
        with zipfile.ZipFile(z) as zf:
            for nm in zf.namelist():
                mm = re.search(r'm(\d{3})\.npz$', nm)
                if mm:
                    with zf.open(nm) as f:
                        npz = np.load(io.BytesIO(f.read()))
                        dts = npz['dates'] if 'dates' in npz.files else None
                        yield int(mm.group(1)), list(npz['channels']), npz['flow'].astype(float), dts

for meth in A.methods:
    folder = RAW / 'results' / '07_全河段逐日流量_295河段' / meth
    t0 = time.time(); print(f'== {meth}：讀取 {folder}', flush=True)
    flows = {}
    DTS = None
    for m, ch, Q, dts in iter_npz(folder):
        flows[m] = Q; CH = ch
        if m == 511 and dts is not None: DTS = dts
    if 511 not in flows: sys.exit(f'{meth} 缺 m511')
    CH = [c if isinstance(c, str) else c.decode() for c in CH]
    H = attr.loc[CH, '水頭_m'].to_numpy(float)
    nd = flows[511].shape[1]; YRS = nd / 365.25
    dates = pd.to_datetime(DTS) if DTS is not None else pd.date_range(A.start, periods=nd, freq='D')
    if DTS is None: print('   注意：npz 內沒有日期，假設從', A.start, '起算')
    yr = dates.year.to_numpy()
    print(f'   {len(flows)} 組，{nd} 天（{dates[0].date()}～{dates[-1].date()}），讀檔 {time.time()-t0:.0f} 秒', flush=True)
    B = flows[511]
    bi, bqd, bqr, bmf = design(B, H)
    Pb = daily_power(B[bi], bqd, bqr, H[bi], bmf)
    Eb_site = Pb.sum(1) * 24 / YRS / 1000; TB = Eb_site.sum()
    base_rank = [CH[i] for i in bi[np.argsort(-Eb_site)]]; base_top10 = set(base_rank[:10]); base_set = set(CH[i] for i in bi)
    yrs = np.unique(yr); Eb_y = {y: Pb[:, yr == y].sum() for y in yrs}
    # 停機天數：發電量為 0 的日數，取場址平均（每年）
    Db_y = {y: (Pb[:, yr == y] <= 0).sum(1).mean() for y in yrs}
    rows, yrows = [], []
    for m in sorted(flows):
        Q = flows[m]
        # 既有電廠
        Pf = daily_power(Q[bi], bqd, bqr, H[bi], bmf); Ef_site = Pf.sum(1) * 24 / YRS / 1000
        rf = [CH[i] for i in bi[np.argsort(-Ef_site)]]
        # 規劃電廠
        i2, qd2, qr2, mf2 = design(Q, H)
        Pr = daily_power(Q[i2], qd2, qr2, H[i2], mf2); Er_site = Pr.sum(1) * 24 / YRS / 1000
        ch2 = [CH[i] for i in i2]; rr = [ch2[j] for j in np.argsort(-Er_site)]
        # 完工情境：本組流量設計、基準流量發電
        Pz = daily_power(B[i2], qd2, qr2, H[i2], mf2); Ez = Pz.sum() * 24 / YRS / 1000
        common = sorted(base_set & set(ch2))
        eb_c = pd.Series(Eb_site, index=[CH[i] for i in bi]).loc[common]
        er_c = pd.Series(Er_site, index=ch2).loc[common]
        rows.append(dict(mask=m, 保留站數k=bin(m).count('1'), 高山站分組=group(m), 最近站重複組=m in dup,
                         既有電廠_總偏差_pct=(Ef_site.sum() / TB - 1) * 100,
                         既有電廠_場址誤差中位數_pct=np.median((Ef_site / Eb_site - 1) * 100),
                         既有電廠_排名rho=spearmanr(Eb_site, Ef_site).statistic, 既有電廠_前10重疊=len(base_top10 & set(rf[:10])),
                         規劃電廠_總偏差_pct=(Er_site.sum() / TB - 1) * 100, 規劃電廠_場址數=len(i2),
                         規劃電廠_精確率=len(common) / len(i2) if len(i2) else np.nan, 規劃電廠_召回率=len(common) / len(bi),
                         規劃電廠_共同場址排名rho=spearmanr(eb_c, er_c).statistic if len(common) > 2 else np.nan,
                         規劃電廠_前10重疊=len(base_top10 & set(rr[:10])),
                         完工情境_總偏差_pct=(Ez / TB - 1) * 100,
                         規劃高估_pct=(Er_site.sum() / Ez - 1) * 100 if Ez > 0 else np.nan))
        for y in yrs:
            k = yr == y
            yrows.append(dict(mask=m, 年=int(y), 高山站分組=group(m), 最近站重複組=m in dup,
                              既有電廠_年偏差_pct=(Pf[:, k].sum() / Eb_y[y] - 1) * 100,
                              規劃電廠_年偏差_pct=(Pr[:, k].sum() / Eb_y[y] - 1) * 100,
                              完工情境_年偏差_pct=(Pz[:, k].sum() / Eb_y[y] - 1) * 100,
                              基準_年停機天數=Db_y[y],
                              既有電廠_年停機天數變化=(Pf[:, k] <= 0).sum(1).mean() - Db_y[y],
                              規劃電廠_年停機天數變化=(Pr[:, k] <= 0).sum(1).mean() - Db_y[y] if len(i2) else np.nan,
                              完工情境_年停機天數變化=(Pz[:, k] <= 0).sum(1).mean() - Db_y[y] if len(i2) else np.nan))
    d = pd.DataFrame(rows); dy = pd.DataFrame(yrows)
    d.to_csv(OUT / f'{meth}_場址_兩口徑.csv', index=False, encoding='utf-8-sig')
    dy.to_csv(OUT / f'{meth}_逐年_兩口徑.csv', index=False, encoding='utf-8-sig')
    ds = d[d['mask'] != 511]
    if meth.startswith('01'): ds = ds[~ds['最近站重複組']]
    cols = ['既有電廠_總偏差_pct', '既有電廠_排名rho', '既有電廠_前10重疊', '規劃電廠_總偏差_pct', '規劃電廠_場址數', '規劃電廠_精確率', '規劃電廠_召回率', '規劃電廠_共同場址排名rho', '規劃電廠_前10重疊', '完工情境_總偏差_pct', '規劃高估_pct']
    summ = ds.groupby('高山站分組')[cols].median().reindex(['兩站都在', '缺向陽', '缺霧鹿', '兩站都缺'])
    summ.to_csv(OUT / f'{meth}_場址_四組中位數.csv', encoding='utf-8-sig')
    dys = dy[dy['mask'] != 511]
    if meth.startswith('01'): dys = dys[~dys['最近站重複組']]
    ys = dys.groupby(['年', '高山站分組'])[['既有電廠_年偏差_pct', '規劃電廠_年偏差_pct', '完工情境_年偏差_pct',
                                         '既有電廠_年停機天數變化', '規劃電廠_年停機天數變化', '完工情境_年停機天數變化']].median().unstack()
    ys.to_csv(OUT / f'{meth}_逐年_四組中位數.csv', encoding='utf-8-sig')
    print(f'   基準場址 {len(bi)} 個、總發電量 {TB:,.0f} MWh/年；完成 {time.time()-t0:.0f} 秒')
    print(summ.round(3).to_string())
    # 自我核對：固定設計總偏差應與 results/09 的檔案一致
    chk = RAW / 'results' / '09_延伸分析結果_供參考'
    f09 = {'01_最近站': '01_最近站_各組合發電偏差.csv', '02_IDW': '02_IDW_各組合發電偏差.csv',
           '03_Kriging': '03_Kriging_各組合發電偏差.csv', '04_CAI地形輔助': '04_CAI地形輔助_各組合發電偏差.csv'}.get(meth)
    if f09 and (chk / f09).exists():
        r9 = pd.read_csv(chk / f09, encoding='utf-8-sig').merge(d, on='mask')
        print(f'   核對 results/09：既有電廠最大差 {(r9["固定設計_年發電量偏差_%"] - r9["既有電廠_總偏差_pct"]).abs().max():.4f}、'
              f'規劃電廠最大差 {(r9["重新設計_年發電量偏差_%"] - r9["規劃電廠_總偏差_pct"]).abs().max():.4f}（百分點）')
    del flows
print('輸出在', OUT)
