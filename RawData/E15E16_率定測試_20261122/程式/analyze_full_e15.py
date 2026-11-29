"""文章一：完整分析（雨量層、流量層對實測、發電層、場址排名、年份穩定性）
所有結果以 9 站全開（m511）為基準；不重跑模型。
"""
import sys, os; sys.path.insert(0, '/home/claude/exp/root/scripts')
from paths import *
import os, glob, csv, json, numpy as np, pandas as pd, datetime as dt

MV2 = pstr(MODEL_V2); RES = pstr(WORK); OUT = pstr(ANALYSIS_FULL); os.makedirs(OUT, exist_ok=True)
UP = pstr(ROOT)
GN = ['dianguang', 'liji', 'luming', 'shangli', 'taitung', 'wuling', 'wulu', 'xiangyang', 'xinwu']
ZH = dict(dianguang='電光', liji='利吉', luming='鹿鳴', shangli='上里', taitung='台東', wuling='武陵', wulu='霧鹿', xiangyang='向陽', xinwu='新武')
summ = pd.read_csv(f'{RES}/summary.csv').drop_duplicates('mask', keep='last').set_index('mask').sort_index()
if len(summ) != 511 or not summ['ok'].all():
    print(f'警告：summary.csv 只有 {len(summ)} 組（或有失敗組），結果會少算；請先檢查 run_combos.py 是否跑完', flush=True)
assert os.path.exists(pstr(OBS_FLOW)), f'找不到台東大橋實測流量：{OBS_FLOW}（設定環境變數 BEINAN_OBS）；缺檔時「對實測」欄位會整批消失'

# ---------------- 共用：日期、基準 ----------------
z0 = np.load(f'{RES}/allcha/m511.npz'); CH = list(z0['channels']); DATES = pd.to_datetime(z0['dates'])
BASE = z0['flow'].astype(float)                       # [295, ndays]
NDAYS = BASE.shape[1]; YEARS = NDAYS / 365.25
i001 = CH.index('cha001')

# ---------------- 1. 雨量層：被拿掉的站當驗證站 ----------------
gxy = {r['file'][:-4]: (float(r['lat']), float(r['lon'])) for r in csv.DictReader(open(f'{UP}/gauges.csv'))}
def read_pcp(g):
    L = open(os.path.join(pstr(MODEL_V2), f'{g}.pcp')).read().split('\n')[3:]
    v = {}
    for l in L:
        p = l.split()
        if len(p) >= 3:
            d = dt.date(int(p[0]), 1, 1) + dt.timedelta(days=int(p[1]) - 1); v[pd.Timestamp(d)] = float(p[2])
    return pd.Series(v)
P = pd.DataFrame({g: read_pcp(g) for g in GN}).loc[DATES[0]:DATES[-1]]
rain_rows = []
for m in summ.index:
    keep = [g for i, g in enumerate(GN) if m >> i & 1]; out = [g for g in GN if g not in keep]
    errs = []
    for g in out:
        near = min(keep, key=lambda k: (gxy[k][0] - gxy[g][0]) ** 2 + (gxy[k][1] - gxy[g][1]) ** 2)
        o, e = P[g].to_numpy(), P[near].to_numpy()
        errs.append(dict(MAE=np.mean(np.abs(e - o)), RMSE=np.sqrt(np.mean((e - o) ** 2)), 總量偏差=(e.sum() - o.sum()) / o.sum() * 100,
                         雨日誤判=np.mean((e >= 1) != (o >= 1)) * 100, 驗證站=g, 借用站=near))
    r = dict(mask=m, k=len(keep))
    if errs:
        for key in ['MAE', 'RMSE', '總量偏差', '雨日誤判']:
            r[f'驗證站_{key}'] = np.mean([e[key] for e in errs])
        r['驗證站_|總量偏差|'] = np.mean([abs(e['總量偏差']) for e in errs])
        r['驗證細節'] = ';'.join(f"{ZH[e['驗證站']]}←{ZH[e['借用站']]}:{e['總量偏差']:+.0f}%" for e in errs)
    rain_rows.append(r)
rain = pd.DataFrame(rain_rows).set_index('mask')
base_p = summ.loc[511, 'precip_aa_mm']
rain['面雨量偏差_pct'] = (summ['precip_aa_mm'] / base_p - 1) * 100

# ---------------- 2. 流量層：對 9 站基準 + 對實測 ----------------
obs = {}
for l in list(open(pstr(OBS_FLOW), encoding='utf-8-sig'))[1:] if os.path.exists(pstr(OBS_FLOW)) else []:
    d, v = l.strip().split(',')
    try: obs[pd.to_datetime(d, format='%d/%m/%Y')] = float(v)
    except: pass
obs = pd.Series(obs); obs = obs[obs >= 0]   # E15 版：排除 −99 缺值
def kge(o, s):
    r = np.corrcoef(o, s)[0, 1]; return 1 - np.sqrt((r - 1) ** 2 + (s.std() / o.std() - 1) ** 2 + (s.mean() / o.mean() - 1) ** 2)
def nse(o, s): return 1 - ((o - s) ** 2).sum() / ((o - o.mean()) ** 2).sum()
def fq(x, p): return np.percentile(x, 100 - p)

# ---------------- 3. 發電層設定 ----------------
CFG = json.load(open(pstr(HYDRO_CFG)))
H = [l.split() for l in open(f'{MV2}/hyd-sed-lte.cha').read().split('\n')[2:] if l.strip()]
hinfo = {x[0].replace('hydcha', 'cha'): (float(x[4]), float(x[5])) for x in H}
area = {l.split()[1]: float(l.split()[3]) / 100 for l in open(f'{MV2}/chandeg.con').read().split('\n')[2:] if l.strip()}
sites = []
for j, c in enumerate(CH):
    slp, ln = hinfo[c]
    head = slp * min(ln, CFG['diversion_len_km']) * 1000
    q = BASE[j]
    sites.append(dict(channel=c, 集水面積_km2=area[c], 河段長_km=ln, 坡度=slp, 水頭_m=head,
                      **{f'Q{p}': fq(q, p) for p in sorted(set([50, 95] + CFG['design_percentiles']))}))
S = pd.DataFrame(sites)
def turbine(h, qd):
    if h < 2 or qd < CFG['min_design_flow']: return None, None
    if h >= 50 and qd <= 3: return 'Pelton', 0.20
    if h <= 40 and qd >= 5: return 'Kaplan', 0.20
    if 5 <= h <= 200: return 'Cross-flow', 1 / 6
    if h > 200: return 'Francis', 0.50
    return 'Kaplan', 0.20

def energy(Q, qd, qres, head, minf):
    """Q: [n_sites, ndays]；回傳年發電量 kWh、停機天數/年、容量因子"""
    quse = np.minimum(qd[:, None], np.maximum(0, Q - qres[:, None]))
    off = quse < (minf * qd)[:, None]
    quse = np.where(off, 0, quse)
    P = 1000 * 9.81 * CFG['efficiency'] * quse * head[:, None] / 1000          # kW
    E = P.sum(1) * 24 / YEARS                                                    # kWh/年
    Pmax = 1000 * 9.81 * CFG['efficiency'] * qd * head / 1000
    return E, off.sum(1) / YEARS, E / (Pmax * 8766)

results = {}
for dp in CFG['design_percentiles']:
    sel = []; types = []; minf = []
    for _, s in S.iterrows():
        t, mf = turbine(s['水頭_m'], s[f'Q{dp}'])
        sel.append(t is not None); types.append(t); minf.append(mf if mf else 0)
    sel = np.array(sel); St = S[sel].copy(); St['水輪機'] = np.array(types, dtype=object)[sel]; St['最低運轉比'] = np.array(minf)[sel]
    idx = St.index.to_numpy()
    qd = St[f'Q{dp}'].to_numpy(); qres = St['Q95'].to_numpy(); head = St['水頭_m'].to_numpy(); mf = St['最低運轉比'].to_numpy()
    # 保留流量大於等於設計流量的場址無法發電 → 排除
    ok = qd > qres; St = St[ok]; idx = idx[ok]; qd, qres, head, mf = qd[ok], qres[ok], head[ok], mf[ok]
    E0, off0, cf0 = energy(BASE[idx], qd, qres, head, mf)
    St['基準年發電量_MWh'] = E0 / 1000; St['基準停機天數'] = off0; St['基準容量因子'] = cf0
    St['裝置容量_kW'] = 1000 * 9.81 * CFG['efficiency'] * qd * head / 1000
    St = St.sort_values('基準年發電量_MWh', ascending=False); St['基準排名'] = np.arange(1, len(St) + 1)
    rank0 = St['channel'].tolist()
    rows = []
    for m in summ.index:
        Z = np.load(f'{RES}/allcha/m{m:03d}.npz')['flow'].astype(float)
        E, off, cf = energy(Z[idx], qd, qres, head, mf)
        err = (E - E0) / E0 * 100
        order = [CH[i] for i in idx[np.argsort(-E)]]
        r = dict(mask=m, 總發電量偏差_pct=(E.sum() - E0.sum()) / E0.sum() * 100, 場址發電量誤差中位數_pct=np.median(err),
                 場址發電量絕對誤差中位數_pct=np.median(np.abs(err)), 場址發電量絕對誤差P90_pct=np.percentile(np.abs(err), 90),
                 停機天數變化中位數=np.median(off - off0), 容量因子變化中位數=np.median(cf - cf0))
        for k in CFG['topk']:
            r[f'前{k}名重疊率_pct'] = len(set(order[:k]) & set(rank0[:k])) / k * 100
        # cha001 流量（流量層）
        q = Z[i001]; qb = BASE[i001]
        r.update(對基準_KGE=kge(qb, q), 對基準_NSE=nse(qb, q), 對基準_PBIAS=(q.sum() - qb.sum()) / qb.sum() * 100,
                 **{f'對基準_Q{p}誤差_pct': (fq(q, p) - fq(qb, p)) / fq(qb, p) * 100 for p in (50, 80, 90)})
        if len(obs):
            s = pd.Series(q, index=DATES); com = s.index.intersection(obs.index)
            o_, s_ = obs[com].to_numpy(), s[com].to_numpy()
            r.update(對實測_KGE=kge(o_, s_), 對實測_NSE=nse(o_, s_), 對實測_PBIAS=(s_.sum() - o_.sum()) / o_.sum() * 100,
                     **{f'對實測_Q{p}誤差_pct': (fq(s_, p) - fq(o_, p)) / fq(o_, p) * 100 for p in (50, 80, 90)})
        # 各場址平均流量偏差（供誤差傳遞用）
        r['場址平均流量偏差中位數_pct'] = np.median((Z[idx].mean(1) - BASE[idx].mean(1)) / BASE[idx].mean(1) * 100)
        r['場址Q80誤差中位數_pct'] = np.median([(fq(Z[i], 80) - fq(BASE[i], 80)) / max(fq(BASE[i], 80), 1e-6) * 100 for i in idx])
        rows.append(r)
    df = pd.DataFrame(rows).set_index('mask')
    results[dp] = (St, df)
    St.to_csv(f'{OUT}/候選場址_設計流量Q{dp}.csv', index=False, encoding='utf-8-sig')

# ---------------- 合併輸出 ----------------
main = CFG['design_percentiles'][0]
St, df = results[main]
allm = summ[['k', 'stations']].join(rain.drop(columns=['k'])).join(df)
for dp in CFG['design_percentiles'][1:]:
    d2 = results[dp][1][['總發電量偏差_pct', '場址發電量絕對誤差中位數_pct', f'前{CFG["topk"][0]}名重疊率_pct']]
    allm = allm.join(d2.add_suffix(f'_Q{dp}'))
allm['wulu'] = [m >> GN.index('wulu') & 1 for m in allm.index]; allm['xiangyang'] = [m >> GN.index('xiangyang') & 1 for m in allm.index]
allm['山區站'] = (allm.wulu.astype(str) + allm.xiangyang.astype(str)).map({'11': '霧鹿＋向陽都保留', '10': '只留霧鹿', '01': '只留向陽', '00': '兩站都拿掉'})
allm.to_csv(f'{OUT}/全部組合_三層指標.csv', encoding='utf-8-sig')

# 年份穩定性（cha001：逐年 Q80 誤差、總發電量偏差）
idxm = results[main][0].index.to_numpy()
yr_rows = []
years = [y for y in range(2017, 2023)]
for m in summ.index:
    Z = np.load(f'{RES}/allcha/m{m:03d}.npz')['flow'].astype(float)
    for y in years:
        sel = (DATES.year == y)
        q, qb = Z[i001, sel], BASE[i001, sel]
        yr_rows.append(dict(mask=m, k=summ.loc[m, 'k'], year=y, Q80誤差_pct=(fq(q, 80) - fq(qb, 80)) / fq(qb, 80) * 100,
                            PBIAS=(q.sum() - qb.sum()) / qb.sum() * 100))
pd.DataFrame(yr_rows).to_csv(f'{OUT}/逐年_cha001指標.csv', index=False, encoding='utf-8-sig')
print('done', len(allm), {dp: len(results[dp][0]) for dp in results})
