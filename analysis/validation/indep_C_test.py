"""以獨立驗證站的實測雨量檢驗主分析結論 C1–C3（雨量層）。2026-11-28, claude-chat.
輸入：V1_逐站逐方法逐組_指標.csv（indep_validation.py 輸出）。
母體與主分析一致：最近站法用 383 個不重複遮罩（排除同時保留利吉國小與臺東者，含 m495、排除 m511）；
IDW、克利金、CAI 用 510 個非參照遮罩（排除 m511）。
逐站（4 座海拔 ≥ 1,000 m 驗證站）逐方法計算：
  C1：|PBIAS| 對配置四組的單因子 R²，及控制配置後站數的偏 η²（加法模型，第 II 型平方和），並列站數單因子 R²；
  C2／C3：四組 PBIAS 中位數（缺向陽、缺霧鹿相對兩站皆保留的方向）。
C4 無實測發電資料，不在此檢驗。
用法：python3 indep_C_test.py  （在 validation/ 資料夾執行）
"""
import numpy as np, pandas as pd
d = pd.read_csv('V1_逐站逐方法逐組_指標.csv', encoding='utf-8-sig')
d = d[d['海拔帶'].str.startswith('高山') & (d['mask'] != 511)].copy()
uniq = lambda m: not ((m >> 1) & 1 and (m >> 4) & 1)
G = ['兩站都在', '缺向陽', '缺霧鹿', '兩站都缺']

def dummies(s):
    return pd.get_dummies(s.astype(str), drop_first=True).astype(float).values

def rss(y, X):
    X = np.column_stack([np.ones(len(y)), X]) if X.size else np.ones((len(y), 1))
    b, *_ = np.linalg.lstsq(X, y, rcond=None); return ((y - X @ b) ** 2).sum()

rows = []
for meth in ['最近站', 'IDW', 'Kriging', 'CAI']:
    for st in ['南天池', '紅石', '摩天', '利嘉林道']:
        x = d[(d['方法'] == meth) & (d['站'] == st)]
        if meth == '最近站': x = x[x['mask'].apply(uniq)]
        y = x['PBIAS'].abs().values
        Dc, Dk = dummies(x['高山站分組']), dummies(x['保留站數k'])
        sst = ((y - y.mean()) ** 2).sum()
        r2c = 1 - rss(y, Dc) / sst; r2k = 1 - rss(y, Dk) / sst
        full = rss(y, np.column_stack([Dc, Dk]))
        ss_k = rss(y, Dc) - full; ss_c = rss(y, Dk) - full
        med = x.groupby('高山站分組')['PBIAS'].median()
        rows.append(dict(方法=meth, 站=st, n=len(x), 配置R2=r2c, 站數R2=r2k,
                         配置偏eta2=ss_c / (ss_c + full), 站數偏eta2=ss_k / (ss_k + full),
                         **{f'PBIAS中位數_{g}': med.get(g, np.nan) for g in G}))
out = pd.DataFrame(rows)
out.to_csv('out/V4_C1C3_高山站逐站檢驗.csv', index=False, encoding='utf-8-sig', float_format='%.4f')
pd.set_option('display.width', 220)
print(out.round(3).to_string(index=False))
