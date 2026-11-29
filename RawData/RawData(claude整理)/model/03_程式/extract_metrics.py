"""文章一延伸分析：一次讀完 511 組全河道流量，萃取精簡指標（之後各分析只讀這個檔）。

輸出 <OUTDIR>/metrics_<tag>.npz：
  channels[295], masks[511]
  meanQ, Q50, Q80, Q90            [511, 295]   全期
  meanQ_wet, meanQ_dry, Q80_dry, Q80_wet [511, 295]   豐水期 5–10 月、枯水期 11–4 月（水利署定義）
  yr_meanQ, yr_Q80                [511, 6, 295] 2017–2022 逐年
  另存 cha001 逐日不需要（已有 flow/）。
用法：python extract_metrics.py <allcha_dir> <tag>
"""
import sys, os, glob, numpy as np, pandas as pd

src, tag = sys.argv[1], sys.argv[2]
out = os.environ.get('EXT_OUT', '/home/claude/exp/ext'); os.makedirs(out, exist_ok=True)
masks = list(range(1, 512))
z = np.load(f'{src}/m511.npz'); CH = z['channels']; D = pd.to_datetime(z['dates'])
mon = np.asarray(D.month); wet = (mon >= 5) & (mon <= 10); dry = ~wet
years = list(range(2017, 2023)); ysel = [np.asarray(D.year == y) for y in years]
def pct(a, p, axis=1): return np.percentile(a, 100 - p, axis=axis)
n = len(masks); nc = len(CH)
R = {k: np.full((n, nc), np.nan, np.float32) for k in ['meanQ', 'Q50', 'Q80', 'Q90', 'meanQ_wet', 'meanQ_dry', 'Q80_wet', 'Q80_dry']}
YM = np.full((n, len(years), nc), np.nan, np.float32); YQ = YM.copy()
for i, m in enumerate(masks):
    f = f'{src}/m{m:03d}.npz'
    if not os.path.exists(f): continue
    zz = np.load(f); assert (zz['channels'] == CH).all()
    Q = zz['flow'].astype(np.float64)
    R['meanQ'][i] = Q.mean(1); R['Q50'][i] = pct(Q, 50); R['Q80'][i] = pct(Q, 80); R['Q90'][i] = pct(Q, 90)
    R['meanQ_wet'][i] = Q[:, wet].mean(1); R['meanQ_dry'][i] = Q[:, dry].mean(1)
    R['Q80_wet'][i] = pct(Q[:, wet], 80); R['Q80_dry'][i] = pct(Q[:, dry], 80)
    for j, s in enumerate(ysel):
        YM[i, j] = Q[:, s].mean(1); YQ[i, j] = pct(Q[:, s], 80)
    if i % 100 == 0: print(tag, i, flush=True)
np.savez_compressed(f'{out}/metrics_{tag}.npz', channels=CH, masks=np.array(masks), years=np.array(years), yr_meanQ=YM, yr_Q80=YQ, **R)
print('saved', f'{out}/metrics_{tag}.npz')
