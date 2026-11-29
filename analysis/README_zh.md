# RGNS 分析工作環境

卑南溪減站實驗（RGNS）的重現與補強分析工具。原始資料放 `../RawData/`（只讀），本資料夾放程式與分析結果。

## 一次性安裝

| 電腦 | 指令 |
|---|---|
| 個人 Mac | `bash analysis/env/setup_mac.sh`（自動安裝編譯器、編譯 SWAT+ 61.0.2、建 Python 環境、跑自我測試） |
| 研究室 PC | `powershell -ExecutionPolicy Bypass -File analysis\env\setup_pc.ps1`，再把學生用的 SWAT+ 官方執行檔複製到 `analysis\tools\swatplus-61.0.2.exe` |

學生的 SWAT+ 若是小版本（例如 61.0.2.11），Mac 改用 `SWAT_TAG=61.0.2.11 bash analysis/env/setup_mac.sh`。

大量檔案不放雲端硬碟：Python 環境與 SWAT+ 原始碼在 `~/RGNS_tools`，模擬暫存在 `~/RGNS_runs`。

## 每次使用

```bash
cd "<專案資料夾>/analysis"
source ~/RGNS_tools/venv/bin/activate        # PC：%USERPROFILE%\RGNS_tools\venv\Scripts\Activate.ps1
cp -n config.example.toml config.toml        # 第一次：複製後依實際檔名修改 [stations] 與路徑
```

## 流程（依序）

| 步驟 | 指令 | 對應工作 |
|---|---|---|
| 0 檢查資料 | `python scripts/00_check_data.py` | 資料齊全、學生的 SWAT+ 版本、511 組表的欄位 |
| 1 重現基準 | `python scripts/01_reproduce_baseline.py` | **必須先通過**：雨量分配 0 不符、出口流量逐日一致；同時量出單次運算時間 |
| 2 Shapley＋ANOVA | `python scripts/03_shapley_anova.py --metric <誤差欄>` | 貢獻一；Q6 台東重複組合 |
| 3 誤差傳遞 | `python scripts/04_propagation.py --x <雨量誤差欄> --y <流量欄> <發電量欄>` | 貢獻二；Q10 |
| 4 場址排名 | `python scripts/05_sites.py --energy ... --attrs ... --elev-col ...` | 貢獻三；Q12、排名相關 |
| 5 基準敏感度 | `python scripts/02_run_experiments.py --design full9 --plaps 1 --tag plaps_on` 等 | 偏低 48% 診斷（Q1） |
| 6 IDW 穩健性 | `python scripts/02_run_experiments.py --method idw --design strata --per-stratum 3 --tag idw_rep`（最近站用同樣設定跑 `nn_rep` 對照） | Q14 |

步驟 2–4 只用學生的現有結果，不必跑模型；步驟 5、6 要跑 SWAT+，可加 `--jobs <核心數>` 平行。

## 方法說明（寫論文時用）

- **最近站規則**：每個站點（442 個 TReAD 格點）指向保留站中球面距離最近的一站。`01` 會檢查此規則能否完全重現學生的 `weather-sta.cli`，同時比對平面距離算法。
- **IDW**：權重 = 距離⁻²；某站當天缺測時不參與，權重在可用站之間重新正規化；全部缺測的日子寫 −99，由 SWAT+ 天氣產生器補值，與原模型處理方式相同。
- **Shapley value**：v(S) = −|誤差(S)|，對 511 組精確計算。v(∅) 預設排除（去掉空集合項、權重重新正規化），此時不影響結果的站（如台東）Shapley 恰為 0；`--empty worst_single` 可做敏感度分析。
- **ANOVA**：主效應模型 `|誤差| ~ C(站數) + C(高山站配置)`，配置分四組（兩站都有／只有霧鹿／只有向陽／都沒有），報告偏 η² 與各項占總平方和比例。交互作用模型有空格子（例如 9 站只有「兩站都有」），僅供參考。
- **誤差傳遞信賴區間**：511 組共享測站、彼此不獨立，一般 OLS 信賴區間會過窄。建議採用站別刪除 jackknife（每次排除含某站的全部組合後重算斜率）。

## 自我測試

`python tests/test_toolkit.py [SWAT+執行檔] [Ames_sub1資料夾]`：用合成的 511 組資料驗證統計程式，用 SWAT+ 官方範例驗證換雨量流程（最近站、IDW、參數修改，且原始 TxtInOut 不被改動）。
