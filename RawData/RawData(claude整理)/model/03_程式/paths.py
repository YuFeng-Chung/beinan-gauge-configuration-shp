"""文章一：所有腳本共用的路徑設定（唯一需要依電腦調整的地方）

預設值對應 Tofu 的 Windows 電腦。換電腦或換環境時，用環境變數覆寫，不要改各腳本：
    BEINAN_ROOT   文章一工作資料夾（預設：本檔案上一層，即「文章一 雨量站密度」）
    BEINAN_WORK   本機暫存區：解壓後的 511 組流量、執行目錄（預設：<ROOT>/work，已列入 .gitignore 概念，可整個刪掉重建）
    BEINAN_GIS    QSWAT+ 專案的 Watershed 資料夾（只讀）
    BEINAN_OBS    台東大橋實測日流量 CSV（只讀）
    SWATPLUS_EXE  SWAT+ rev 61.0.2 執行檔的完整路徑（只有 run_combos.py 需要）
    BEINAN_ANALYSIS analyze_full 輸出位置（預設 <ROOT>/results/完整分析；做敏感度時改到別處，避免覆蓋）
    BEINAN_PRODUCTS 繪圖輸出位置（預設 <ROOT>/完整成品）

雲端舊路徑 → 本機對照（舊腳本若還寫著這些，就照這張表換）：
    /home/claude/exp/master            → WORK/master（= MODEL_V2 + config/print.prt；setup_work.py 建立）
    /home/claude/exp/results           → WORK（flow/、allcha/、summary.csv）
    /home/claude/exp/results/analysis_full → ANALYSIS_FULL（results/完整分析）
    /home/claude/exp/results/完整成品   → PRODUCTS（完整成品）
    /mnt/user-data/uploads/測站不足與小水力發電潛能/文章一 雨量站密度 → ROOT
    /mnt/user-data/uploads/gis binazi/bbanana3/Watershed → GIS_WS
    /dev/shm/runs                      → WORK/runs
"""
import os
from pathlib import Path

ROOT = Path(os.environ.get('BEINAN_ROOT', Path(__file__).resolve().parents[1]))
WORK = Path(os.environ.get('BEINAN_WORK', ROOT / 'work'))
GIS_WS = Path(os.environ.get('BEINAN_GIS', r'D:\gis binazi\bbanana3\Watershed'))
OBS_FLOW = Path(os.environ.get('BEINAN_OBS', r'C:\Users\liao7\Downloads\01_論文研究_卑南溪SWAT\流量雨量氣象資料\TaitungBr_2015-2023_cleaned.csv'))
SWAT_EXE = os.environ.get('SWATPLUS_EXE', '')

# ---- 只讀輸入 ----
MODEL_V2 = ROOT / 'model_input_v2_官方土壤WorldCover'   # 9 站基準模型的 TxtInOut（LF、plaps=0）
GAUGES = ROOT / 'gauges.csv'                          # 9 個雨量站：file,lat,lon（順序 = mask 的 bit 順序）
STATIONS = ROOT / 'stations.csv'                      # 442 個 TReAD 格點站：name,lat,lon,pcp_editor
CONFIG = ROOT / 'scripts' / 'config'
HYDRO_CFG = CONFIG / 'hydro_config.json'
PRINT_PRT = CONFIG / 'print.prt'                      # 實驗用：只輸出 channel_sd 日資料，關閉 csv
EXP_ARCHIVE = ROOT / 'results' / '減站實驗'            # 已完成實驗的封存（summary.csv、flow tgz、allcha tar）

# ---- 可重建的工作區 ----
MASTER = WORK / 'master'
RUNS = WORK / 'runs'
FLOW_DIR = WORK / 'flow'          # mXXX.csv：cha001 逐日流量
ALLCHA_DIR = WORK / 'allcha'      # mXXX.npz：295 條河道逐日流量 flow[295, 2373] float32
SUMMARY = WORK / 'summary.csv'
ANALYSIS_FLOW = WORK / 'analysis'

# ---- 正式輸出 ----
ANALYSIS_FULL = Path(os.environ.get('BEINAN_ANALYSIS', ROOT / 'results' / '完整分析'))
PRODUCTS = Path(os.environ.get('BEINAN_PRODUCTS', ROOT / '完整成品'))


def pstr(x):
    """回傳字串路徑（舊程式多用 f-string 拼字串）。"""
    return str(x)
