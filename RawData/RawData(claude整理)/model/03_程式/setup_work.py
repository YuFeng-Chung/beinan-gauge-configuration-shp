"""建立／重建本機工作區 WORK（可重複執行，已存在的東西會跳過）

做三件事：
  1. 解壓 results/減站實驗/flow_cha001_511組.tgz → WORK/flow/mXXX.csv（511 個）
  2. 解壓 results/減站實驗/allcha/allcha_part01–43.tar → WORK/allcha/mXXX.npz（511 個，約 1.1 GB）
  3. 複製 summary.csv → WORK/summary.csv；建立 WORK/master = model_input_v2 + config/print.prt（只有要重跑模型才需要）

用法：python scripts/setup_work.py            # 全部
      python scripts/setup_work.py --no-allcha  # 不解 1.1 GB 的全河道流量（只做 cha001 分析時）
      python scripts/setup_work.py --master     # 只建 master（要跑 run_combos.py 前）
"""
import sys, shutil, tarfile, glob
from pathlib import Path
from paths import *

args = set(sys.argv[1:])
WORK.mkdir(parents=True, exist_ok=True)

if '--master' not in args:
    # 1. cha001 flow
    FLOW_DIR.mkdir(parents=True, exist_ok=True)
    if len(list(FLOW_DIR.glob('m*.csv'))) < 511:
        with tarfile.open(EXP_ARCHIVE / 'flow_cha001_511組.tgz') as t:
            t.extractall(WORK)               # 檔內路徑為 flow/mXXX.csv
    print('flow:', len(list(FLOW_DIR.glob('m*.csv'))), '個')
    # 2. all channels
    if '--no-allcha' not in args:
        ALLCHA_DIR.mkdir(parents=True, exist_ok=True)
        if len(list(ALLCHA_DIR.glob('m*.npz'))) < 511:
            for tp in sorted((EXP_ARCHIVE / 'allcha').glob('allcha_part*.tar')):
                with tarfile.open(tp) as t:
                    t.extractall(ALLCHA_DIR)     # 檔內路徑為 mXXX.npz
        print('allcha:', len(list(ALLCHA_DIR.glob('m*.npz'))), '個')
    # 3. summary
    if not SUMMARY.exists():
        shutil.copy2(EXP_ARCHIVE / 'summary.csv', SUMMARY)
    print('summary:', SUMMARY)

if '--master' in args or not MASTER.exists():
    if not MASTER.exists():
        shutil.copytree(MODEL_V2, MASTER)
    shutil.copy2(PRINT_PRT, MASTER / 'print.prt')
    # 檢查 PLAPS：Editor 每次寫檔都會改回 3.5，實驗一律要 0
    L = (MASTER / 'parameters.bsn').read_text().split('\n')
    h, v = L[1].split(), L[2].split()
    print('master:', MASTER, '| plaps =', v[h.index('plaps')], '| tlaps =', v[h.index('tlaps')])
