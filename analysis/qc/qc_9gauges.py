"""水利署 9 站日雨量品質檢查：以氣象署 CODiS 鄰近站（及其他水利署站）交叉比對。
期間 2017-01-01～2023-07-01（分析期）。資料來源：SWAT+ 模型實際使用的 9 站 .pcp 檔、CODiS 逐日_主要要素。
檢查：A 連續記 0 但鄰站有雨（疑似缺測填 0）；B 單日記 0 而鄰站大雨；C 單日大雨而鄰站前後三天全無雨；
      D 逐年雨量比（本站／鄰站平均）；E 日期錯位（與最近鄰站在 lag −1、0、+1 的相關）。
用法：python3 qc_9gauges.py <pcp 資料夾> <CODiS 資料夾> <9站資訊 csv> <輸出資料夾>
"""
import sys, os, glob, numpy as np, pandas as pd
PCP, COD, INFO, OUT = sys.argv[1:5]; os.makedirs(OUT, exist_ok=True)
D0, D1 = '2017-01-01', '2023-07-01'; RMAX = 10.0      # 鄰站半徑 km
def hav(a, b, c, d):
    a, b, c, d = map(np.radians, (a, b, c, d)); return 6371 * 2 * np.arcsin(np.sqrt(np.sin((c - a) / 2) ** 2 + np.cos(a) * np.cos(c) * np.sin((d - b) / 2) ** 2))
info = pd.read_csv(INFO, encoding='utf-8-sig')
S = {}; XY = {}; EL = {}
for _, r in info.iterrows():
    L = open(f'{PCP}/{r.檔名}').read().split('\n')[3:]; x = [l.split() for l in L if l.strip()]
    idx = pd.to_datetime([f'{a[0]}-01-01' for a in x]) + pd.to_timedelta([int(a[1]) - 1 for a in x], unit='D')
    S['W_' + r.站名] = pd.Series([float(a[2]) for a in x], index=idx); XY['W_' + r.站名] = (r.緯度, r.經度); EL['W_' + r.站名] = r.海拔_m
st = pd.read_csv(f'{COD}/測站清單_CODiS_流域內及5km.csv', encoding='utf-8-sig')
for f in glob.glob(f'{COD}/逐日_主要要素/*_逐日_主要要素.csv'):
    sid, nm = os.path.basename(f).split('_')[:2]
    r = st[st.站號 == sid]
    if r.empty: continue
    r = r.iloc[0]; s = pd.read_csv(f, encoding='utf-8-sig', index_col=0, parse_dates=True)['P_mm']
    S[f'C_{nm}'] = s; XY[f'C_{nm}'] = (r.緯度, r.經度); EL[f'C_{nm}'] = r.海拔_m
f = glob.glob(f'{COD}/逐日_主要要素/下馬_*合併*.csv')[0]
S['C_下馬'] = pd.read_csv(f, encoding='utf-8-sig', index_col=0, parse_dates=True)['P_mm']; r = st[st.站號 == 'C0S660'].iloc[0]
XY['C_下馬'] = (r.緯度, r.經度); EL['C_下馬'] = r.海拔_m
A = pd.DataFrame(S).loc[D0:D1]
W = [k for k in A if k.startswith('W_')]
nb_rows, a_rows, b_rows, c_rows, d_rows, e_rows = [], [], [], [], [], []
for w in W:
    nb = sorted([(hav(*XY[w], *XY[k]), k) for k in A if k != w and A[k].notna().mean() > 0.5])
    nb = [(dd, k) for dd, k in nb if dd <= RMAX] or nb[:3]
    if w == 'W_向陽(2)': nb = [(dd, k) for dd, k in nb if k != 'C_向陽'] + [(dd, k) for dd, k in nb if k == 'C_向陽']   # 同址站另列
    names = [k for _, k in nb]
    nb_rows.append(dict(水利署站=w[2:], 海拔_m=EL[w], 鄰站=';'.join(f'{k[2:]}({k[0]},{dd:.1f}km,{EL[k]:.0f}m)' for dd, k in nb)))
    x = A[w]; N = A[names]; nm = N.mean(1, skipna=True); nv = N.notna().sum(1)
    # A：連續記 0 段
    z = (x == 0).astype(int); grp = (z.diff() != 0).cumsum()
    for g, seg in x[z == 1].groupby(grp[z == 1]):
        if len(seg) < 3: continue
        n = N.loc[seg.index]; tot = n.sum(0, min_count=1); wet = (n >= 1).sum(1)
        big = (tot >= 20).sum()
        if nm.loc[seg.index].sum() >= 30 and big >= 2:
            a_rows.append(dict(水利署站=w[2:], 起=seg.index[0].date(), 迄=seg.index[-1].date(), 天數=len(seg), 鄰站平均累積_mm=round(nm.loc[seg.index].sum(), 1),
                               鄰站有雨日數=int((wet >= 2).sum()), 累積20mm以上鄰站數=int(big), 各鄰站累積=';'.join(f'{k[2:]}:{v:.0f}' for k, v in tot.dropna().items())))
    # B：單日記 0、鄰站至少 2 站 ≥20 且所有有值鄰站 ≥5
    for t in x.index[(x == 0) & ((N >= 20).sum(1) >= 2) & ((N.min(1) >= 5))]:
        b_rows.append(dict(水利署站=w[2:], 日期=t.date(), 本站_mm=0, 鄰站=';'.join(f'{k[2:]}:{v:.0f}' for k, v in N.loc[t].dropna().items())))
    # C：單日 ≥20 而鄰站（≥2 站有值）前後各一天全為 0
    N3 = N.rolling(3, center=True, min_periods=1).sum()
    for t in x.index[(x >= 20) & (N3.max(1) == 0) & (nv >= 2)]:
        c_rows.append(dict(水利署站=w[2:], 日期=t.date(), 本站_mm=x.loc[t], 鄰站前後三天=';'.join(f'{k[2:]}:{v:.0f}' for k, v in N3.loc[t].dropna().items())))
    # D：逐年比
    for y, g in A.groupby(A.index.year):
        ok = g[[w] + names].dropna()
        if len(ok) < 150: continue
        d_rows.append(dict(水利署站=w[2:], 年=y, 共同日=len(ok), 本站_mm=ok[w].sum(), 鄰站平均_mm=round(ok[names].mean(1).sum(), 1), 比值=round(ok[w].sum() / ok[names].mean(1).sum(), 3)))
    # E：與最近 CODiS 鄰站（同址除外）的 lag 相關
    cn = [k for k in names if k.startswith('C_') and not (w == 'W_向陽(2)' and k == 'C_向陽')][:1] or names[:1]
    for k in cn:
        e = {f'lag{l}': round(x.corr(A[k].shift(-l)), 3) for l in (-1, 0, 1)}
        e_rows.append(dict(水利署站=w[2:], 比對站=k[2:], **e))
T = lambda rows, n: (pd.DataFrame(rows).to_csv(f'{OUT}/{n}.csv', index=False, encoding='utf-8-sig'), pd.DataFrame(rows))[1]
nbT = T(nb_rows, '0_鄰站清單'); aT = T(a_rows, 'A_連續記0疑似缺測'); bT = T(b_rows, 'B_單日記0鄰站大雨'); cT = T(c_rows, 'C_單日大雨鄰站無雨')
dT = T(d_rows, 'D_逐年雨量比'); eT = T(e_rows, 'E_日期錯位相關')
L = ['== 鄰站 ==', nbT.to_string(index=False), '\n== A 連續記 0（≥3 天）而鄰站平均累積 ≥30 mm、≥2 鄰站累積 ≥20 mm ==',
     aT.to_string(index=False) if len(aT) else '（無）', '\n== B 單日數 ==', bT.groupby('水利署站').size().to_string() if len(bT) else '（無）',
     '\n== C 單日數 ==', cT.groupby('水利署站').size().to_string() if len(cT) else '（無）',
     '\n== D 逐年比值 ==', dT.pivot(index='年', columns='水利署站', values='比值').to_string() if len(dT) else '',
     '\n== E lag 相關 ==', eT.to_string(index=False)]
open(f'{OUT}/摘要.txt', 'w', encoding='utf-8').write('\n'.join(L)); print('\n'.join(L))
