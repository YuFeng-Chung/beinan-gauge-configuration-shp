"""文章一延伸：發電參數敏感度＋各組合逐場址年發電量。

每個設定（config）都用「該方法自己的 9 站基準（m511）」重新篩選候選場址與排名，再算 511 組的逐場址年發電量。
η 是固定倍數，相對誤差會互相抵消，所以不測。
設定：
  base   引水路 1 km、設計流量 Q30、保留流量 Q95、最低運轉比依水輪機（與正式分析相同）
  L05    引水路 0.5 km
  L2     引水路 2 km
  Qd50   設計流量 Q50
  Qres90 保留流量 Q90（放更多水給河川）
  nomin  不設最低運轉流量（水少也照發）
用法：python hydro_sens.py <allcha_dir> <tag>   →  ext/hydro_<tag>.npz
"""
import sys, os, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import *

src, tag = sys.argv[1], sys.argv[2]
out = os.environ.get('EXT_OUT', '/home/claude/exp/ext'); os.makedirs(out, exist_ok=True)
MV2 = pstr(MODEL_V2)
CFG = json.load(open(pstr(HYDRO_CFG)))
ETA = CFG['efficiency']
z0 = np.load(f'{src}/m511.npz'); CH = list(z0['channels']); BASE = z0['flow'].astype(float)
YEARS = BASE.shape[1] / 365.25
H = [l.split() for l in open(f'{MV2}/hyd-sed-lte.cha').read().split('\n')[2:] if l.strip()]
hinfo = {x[0].replace('hydcha', 'cha'): (float(x[4]), float(x[5])) for x in H}
SLP = np.array([hinfo[c][0] for c in CH]); LEN = np.array([hinfo[c][1] for c in CH])
def fq(x, p): return np.percentile(x, 100 - p, axis=-1)

def turbine(h, qd):
    if h < 2 or qd < CFG['min_design_flow']: return None, None
    if h >= 50 and qd <= 3: return 'Pelton', 0.20
    if h <= 40 and qd >= 5: return 'Kaplan', 0.20
    if 5 <= h <= 200: return 'Cross-flow', 1 / 6
    if h > 200: return 'Francis', 0.50
    return 'Kaplan', 0.20

CONFIGS = dict(base=dict(L=1.0, qd=30, qres=95, minf=True), L05=dict(L=0.5, qd=30, qres=95, minf=True),
               L2=dict(L=2.0, qd=30, qres=95, minf=True), Qd50=dict(L=1.0, qd=50, qres=95, minf=True),
               Qres90=dict(L=1.0, qd=30, qres=90, minf=True), nomin=dict(L=1.0, qd=30, qres=95, minf=False))

def setup(c):
    head = SLP * np.minimum(LEN, c['L']) * 1000
    qd = fq(BASE, c['qd']); qr = fq(BASE, c['qres'])
    idx, mf, tt = [], [], []
    for j in range(len(CH)):
        t, m = turbine(head[j], qd[j])
        if t is None or not qd[j] > qr[j]: continue
        idx.append(j); mf.append(m if c['minf'] else 0.0); tt.append(t)
    idx = np.array(idx)
    return idx, head[idx], qd[idx], qr[idx], np.array(mf), np.array(tt)

def energy(Q, qd, qr, head, mf):
    quse = np.minimum(qd[:, None], np.maximum(0, Q - qr[:, None]))
    off = quse < (mf * qd)[:, None]
    quse = np.where(off, 0, quse)
    E = (1000 * 9.81 * ETA * quse * head[:, None] / 1000).sum(1) * 24 / YEARS / 1000   # MWh/yr
    return E, off.sum(1) / YEARS

S = {k: setup(c) for k, c in CONFIGS.items()}
E = {k: np.full((511, len(S[k][0])), np.nan) for k in S}
OFF = {k: np.full((511, len(S[k][0])), np.nan) for k in S}
for m in range(1, 512):
    f = f'{src}/m{m:03d}.npz'
    if not os.path.exists(f): continue
    Z = np.load(f)['flow'].astype(float)
    for k, (idx, head, qd, qr, mf, tt) in S.items():
        E[k][m - 1], OFF[k][m - 1] = energy(Z[idx], qd, qr, head, mf)
    if m % 100 == 0: print(tag, m, flush=True)
save = {}
for k, (idx, head, qd, qr, mf, tt) in S.items():
    save.update({f'{k}_idx': idx, f'{k}_head': head, f'{k}_qd': qd, f'{k}_qres': qr, f'{k}_turb': tt, f'{k}_E': E[k], f'{k}_off': OFF[k]})
np.savez_compressed(f'{out}/hydro_{tag}.npz', channels=np.array(CH), configs=np.array(list(CONFIGS)), **save)
print('saved', {k: len(S[k][0]) for k in S})
