# PLAPS 配對敏感度實驗

檢驗啟用 SWAT+ 內建雨量高程修正後，最近站減站誤差中高山站配置的解釋力是否降低。使用 E10 的 71 個減站組及 m511，沿用學生最近站指派表、原始雨量及 v2 土壤模型。PLAPS 取學生 v2 對照設定 3.5。每種設定各用自己的 m511 定義 S1／S2／S3 基準。

## 本次狀態

2026-11-21 已在 Mac 的 Docker Linux x86-64 容器執行官方 SWAT+ 61.0.2 ifx。台東大橋 m511 基準 2,373 日的最大絕對差為 0.00050000 cms，PLAPS=3.5 共 72 組完成。見 [基準核對](paired_D_mac_20261121/基準核對.txt)、[逐組 CSV](paired_D_mac_20261121/PLAPS_三情境_逐組.csv)、[四組中位數與 ANOVA](paired_D_mac_20261121/PLAPS_三情境_四組中位數與ANOVA.csv)。

流域年均雨量以兩設定的 m511 各重跑一次核對。保留日河段輸出，將 `print.prt` 的 `basin_wb` 設為 `n n y y`，讀取 `basin_wb_aa.txt` 的 `precip`。雨量由 1,531.864 增至 2,528.602 mm／年（+65.1%），兩次重跑的逐日河段流量均與先前批次對應 m511 完全一致。見 [年均及各年雨量核對](paired_D_mac_20261121/m511_流域雨量核對.csv)。

## 執行方式

在專案根目錄以下列方式執行。需 Python、numpy、pandas、statsmodels，以及可用的官方 rev 61.0.2 執行檔。Linux x86-64 可解壓學生的 `RawData/RawData(claude整理)/model/02_SWATplus執行檔_rev61.0.2/`，將執行檔放在原始資料目錄之外。Windows 可改用 QSWAT+／SWAT+ Editor 安裝的同版執行檔。

```bash
python analysis/plaps/run_plaps.py --prepare-only --output analysis/plaps/input_check
python analysis/plaps/run_plaps.py --exe /path/to/swatplus-61.0.2 --jobs 2 --output analysis/plaps/paired_20261121
```

程式先以原始站網重跑 PLAPS=0 的 m511。逐日與學生台東大橋日流量對齊 2,373 日，最大絕對差超過 0.001 cms 即停止。通過後先跑 3.5 的 m511，再跑 PLAPS=3.5 的其餘 71 組。PLAPS=0 的 71 組直接取 `analysis/e10_tread/E10_三情境_逐組.csv` 的 `_原基準` 欄。三情境彙整使用現有 `analysis/e10_tread/e10_three.py`，輸出保留站數和配置的單因子 R²、雙因子偏 η²、四組中位數、兩設定逐組 Pearson r，以及逐組 CSV。輸出需為新目錄，每組留 SWAT+ 日誌，原始資料維持只讀。

核對重點是配置 R²、絕對偏差幅度，以及缺向陽和缺霧鹿的方向。各設定的偏差都相對自己的 9 站基準，結論應與 E5 的絕對流量檢查一併解讀。
