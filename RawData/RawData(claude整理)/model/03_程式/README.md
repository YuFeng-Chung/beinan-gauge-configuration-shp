# 03_程式：產生本資料夾所有結果的 Python 程式

更新：2026-11-19。這裡的 `.py` 與實驗時實際執行的版本相同（逐檔比對過）。
所有程式都從 `paths.py` 取路徑，換電腦只需設定環境變數，不必改程式。
套件版本見 `requirements.txt`。

## 重跑模型的準備

1. 建一個工作資料夾，例如 `ROOT`，放入：
   - `gauges.csv`、`stations.csv`：從本資料夾複製。
   - `model_input_v2_官方土壤WorldCover\`：把 `RawData/model/01_SWATplus模型_9站基準_TxtInOut.zip` 解壓到這個資料夾。
   - `scripts\`：把本資料夾整個複製過去。
2. 設定環境變數：
   - `BEINAN_ROOT`：設為 `ROOT`。
   - `SWATPLUS_EXE`：SWAT+ rev 61.0.2 執行檔的完整路徑，見 `RawData/model/02_SWATplus執行檔_rev61.0.2/`。
3. 執行 `python scripts/setup_work.py --master`。它會建立 `ROOT\work\master`，內容是 TxtInOut 加上 `config\print.prt`（只輸出需要的檔）。
4. 執行 `python scripts/run_combos.py test`。這只跑 9 站全開（m511）。結果 `work\flow\m511.csv` 應與 `RawData/results/03_台東大橋cha001_逐日流量/最近站_cms.csv` 的 m511 欄逐日相同（差值 0）。

**執行時間**（雲端 Linux 容器，2 核，實驗時記錄的秒數）：
- 單獨跑一組約 45 秒。
- 2 組並行時，最近站法每組 38–79 秒（平均 60 秒），511 組約 4.3 小時。
- IDW／Kriging／CAI 平均每組 32–36 秒，511 組約 2.5 小時。

**Windows 版**：2026-10-26 用同一份輸入比對過，rev 61.0.2 的 Windows 版與 Linux 版在台東大橋 2,373 天的逐日流量完全相同。
注意：**61.0.2.11 版不能用**，同一模型的河道輸出會幾乎沒有水。

## 各程式的用途

| 程式 | 用途 | 輸出（本資料夾中的對應位置） |
|---|---|---|
| `paths.py` | 共用路徑設定 | — |
| `setup_work.py` | 建立工作區與 master | — |
| `run_combos.py` | **最近站法** 511 組。每組改 `weather-sta.cli` 的 pcp 欄，讓每個氣象點使用保留站中最近的一站（經緯度直接算歐氏距離，與 SWAT+ Editor 相同） | results/03、07、08 |
| `run_interp.py idw｜ok｜cai` | **IDW、Kriging、CAI** 511 組。每個氣象點有自己的雨量檔＝係數矩陣 W（442×9）乘上 9 站逐日雨量。CAI 需要環境變數 `CAI_BG` 指向 `CAI背景場/bg_cai.npz`；保序背景版另設 `INTERP_TAG=cai_iso`、`MASKS=63,127,255,319,383,447,511` | results/03、06、07、08 |
| `build_cai_bg.py`、`build_cai_bg_iso.py` | CAI 背景場：TReAD 1991–2020 年平均雨量對海拔的線性迴歸與保序迴歸 | `CAI背景場/` |
| `geo_common.py` | 讀 HRU、河段上下游關係、最近站指派（分析用） | — |
| `analyze_flow.py` | 早期台東大橋分析：各組合指標（對 m511）、**各站貢獻**（Q9）。這支是雲端原版，路徑寫死在 `/home/claude/exp`，要用需改路徑 | results/09 |
| `analyze_full.py` | 三層指標（雨量、流量、發電），**固定設計的發電量計算與場址篩選** | results/02、04 |
| `redesign_check.py`、`hydro_sens_redesign.py` | **重新設計口徑**的發電量：每組合用自己的流量重選場址、重定 Q30／Q95 | results/09 |
| `hydro_sens.py`、`extract_metrics.py`、`analyze_ext.py` | 延伸分析：各河道誤差、豐枯水期、海拔、Shapley、ANOVA、發電參數敏感度 | — |
| `run_tread_test.py`、`analyze_tread_test.py` | 11/17 診斷測試：上里負責區換 TReAD、全流域換 TReAD | model/07 |
| `run_v2_extra.py` | 11/19 新增：基準的逐日／逐月水平衡輸出，以及 PLAPS=3.5 對照 | model/04、05 |
| `make_*.py` | 畫圖（圖 6–10、16–18） | 圖 17、18 在 results/09 |
| `打包與核對程式_20261119/` | 產生 results/01、02、04、05、06 與 model/04、05、06 的程式，以及核對步驟。路徑是雲端環境的，**僅供查核**，不需要執行 | — |

## 發電量計算與場址篩選規則

規則寫在 `analyze_full.py`，參數在 `config/hydro_config.json`。

**水頭**：河段坡度 × min(河段長, 1 km) × 1000（m）。
- 坡度、河段長取自 SWAT+ 的 `hyd-sed-lte.cha`（slp、len）。

**流量**：
- 設計流量 Qd＝該河段 9 站基準的 Q30（超越機率 30% 的流量；敏感度用 Q50）。
- 保留流量 Qres＝Q95。
- 可用流量＝min(Qd, max(0, Q − Qres))。低於「最低運轉比 × Qd」時當天停機。

**發電量**：P＝9.81 × η × 可用流量 × 水頭（kW），η＝0.7。
- 年發電量＝Σ日 P × 24 ÷ 年數。年數＝2,373 天 ÷ 365.25。

**水輪機與最低運轉比**（依序判斷）：

| 條件 | 水輪機 | 最低運轉比 |
|---|---|---|
| 水頭 ≥ 50 m 且 Qd ≤ 3 cms | Pelton | 0.20 |
| 水頭 ≤ 40 m 且 Qd ≥ 5 cms | Kaplan | 0.20 |
| 5 ≤ 水頭 ≤ 200 m | Cross-flow | 1/6 |
| 水頭 > 200 m | Francis | 0.50 |
| 其餘 | Kaplan | 0.20 |

**候選場址條件**：水頭 ≥ 2 m、Qd ≥ 0.1 cms，而且 Qd > Qres。
- 9 站基準（最近站）在 Q30 下共 79 個河段。

**兩種口徑**：
- **固定設計**：場址與 Qd、Qres 都用 9 站基準決定，每個組合只換流量。results/02、04、05 是這個口徑。
- **重新設計**：每個組合用自己的流量重選場址、重定 Q30／Q95。這是目前報告的主結果，見 results/09。
