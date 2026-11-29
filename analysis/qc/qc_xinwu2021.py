"""重現 V4 2.3 對新武(3) 2021 年的描述數字（逐月比、日相關、雨日比、逐年比）。
用法：python3 qc_xinwu2021.py <9站 pcp 資料夾> <CODiS 資料夾>
"""
import sys, glob, pandas as pd
PCP, COD = sys.argv[1:3]
x = [l.split() for l in open(f'{PCP}/xinwu.pcp').read().split('\n')[3:] if l.strip()]
xw = pd.Series([float(a[2]) for a in x], index=pd.to_datetime([f'{a[0]}-01-01' for a in x]) + pd.to_timedelta([int(a[1]) - 1 for a in x], unit='D'))
x = [l.split() for l in open(f'{PCP}/wulu.pcp').read().split('\n')[3:] if l.strip()]
wl = pd.Series([float(a[2]) for a in x], index=pd.to_datetime([f'{a[0]}-01-01' for a in x]) + pd.to_timedelta([int(a[1]) - 1 for a in x], unit='D'))
rd = lambda f: pd.read_csv(f, encoding='utf-8-sig', index_col=0, parse_dates=True)['P_mm']
xm = rd(glob.glob(f'{COD}/逐日_主要要素/下馬_*合併*.csv')[0]); cs = rd(f'{COD}/逐日_主要要素/C0S740_池上_逐日_主要要素.csv')
A = pd.DataFrame({'新武': xw, '下馬': xm, '池上': cs, '霧鹿': wl})
m = A.loc['2021-06':'2021-08'].resample('MS').sum(); print('2021-06～08 新武／(下馬,池上,霧鹿)平均：', (m['新武'] / m[['下馬', '池上', '霧鹿']].mean(1)).round(2).tolist())
y = A.loc['2021-05-01':'2021-09-30']; n = y[['下馬', '池上', '霧鹿']].mean(1); print('2021-05～09 日相關 r =', round(y['新武'].corr(n), 3))
for yr in [2017, 2018, 2019, 2020, 2021, 2022]:
    z = A.loc[f'{yr}-05-01':f'{yr}-09-30']; mm = z[['下馬', '霧鹿']].mean(1); print(yr, '雨日（下馬霧鹿平均≥5mm）本站比中位數', round((z['新武'] / mm)[mm >= 5].median(), 2))
