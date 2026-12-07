# Experiments, tables and figures → scripts and outputs

Paths are relative to the repository root. `RD` = `RawData/RawData(claude整理)`.

## Simulations

| ID | Content | Script | Main output |
|---|---|---|---|
| — | 511 nearest-gauge runs | `RD/model/03_程式/run_combos.py` | `RD/results/03_台東大橋cha001_逐日流量/最近站_cms.csv`, `RD/results/02_全部組合_三層指標_最近站.csv` |
| E7 | IDW, kriging, CAI runs (510 each) | `RD/model/03_程式/run_interp.py`, `build_cai_bg.py`, `build_cai_bg_iso.py` | `RD/results/03_*/{IDW,Kriging,CAI地形輔助}_cms.csv`, weight matrices in `RD/results/06_*` |
| E0 | Basin water balance | `analysis/v46_audit/et/run_et.py` | `analysis/v46_audit/et/` |
| E5, E17 | PLAPS diagnosis and paired runs (71 + m511) | `analysis/plaps/run_plaps.py` | `analysis/plaps/paired_D_mac_20261121/` |
| E6 | Shangli area / whole basin with TReAD rainfall | `RD/model/03_程式/run_tread_test.py`, `analyze_tread_test.py` | Table 6 |
| E9 | Upstream discharge stations | `analysis/results/E9_E13_20261120/e9.py` | `E9_*.csv` |
| E10 | Wetter TReAD baseline (71 + m511) | `analysis/e10_tread/e10_run.py`, `e10_three.py` | `analysis/e10_tread/E10_三情境_*.csv` |
| E11 | Operating rules (S1) | `analysis/results/E9_E13_20261120/e10_e11_analyze.py` | `E11_*.csv` (Table S5) |
| E12 | Head check and DEM-head sensitivity | `analysis/redesign/dem_head_profile.py`, `head_sens.py` | `analysis/redesign/out_stats/H_*.csv` |
| E13 | Xinwu paired comparison (255 pairs) | `analysis/results/E9_E13_20261120/` | `E13_*.csv` (Table S4, Fig. 6) |
| QC | Rain-gauge QC and corrected data | `analysis/qc/qc_9gauges.py`, `analysis/qc/sensitivity/`, `analysis/data_fix/` | Tables S2–S3 |
| Soil | Independent soil rebuild and paired runs | `analysis/soil_rebuild/` | Table S9 |
| E18 | Uniform rainfall scaling (nine-gauge rainfall × 1.55 so that the m511 outlet flow matches observations; 71 + m511; c = 1.30 as intermediate) | `analysis/scale/run_scale.py`, `analysis/scale/e18_extra.py` | `analysis/scale/out_c155/`, `out_c130/`, `out_calib/`, `E18_流量層/` (Table 10, note d) |
| E15, E16 | Calibration sensitivity (DDS, SPOTPY) | `RawData/E15E16_率定測試_20261122/程式/` | `RawData/E15E16_率定測試_20261122/E15_*`, `E16/` (Table S10) |
| Validation | 16 CWA gauges | `analysis/validation/indep_gauges.py`, `indep_validation.py`, `indep_C_test.py` | `analysis/validation/V*.csv`, `out/` (Fig. 11, Table S8) |

## Statistics

| Item | Script | Output |
|---|---|---|
| Three-scenario energy, site selection, yearly results | `analysis/redesign/redesign_sites_yearly.py` | `analysis/redesign/out_sites/` |
| Medians, two-way ANOVA, Shapley, propagation slopes (Tables 7–9) | `analysis/redesign/both_designs_stats.py`, `analysis/rgns/shapley.py`, `analysis/rgns/propagation.py` | `analysis/redesign/out_stats/T1–T4` |
| RQ4 matrix (Table 10), four-method Shapley and sites | `analysis/redesign/rq4_gaps.py` | `out_stats/T5_*`, `T6_*` |
| Table S7 | `analysis/redesign/tableS7_supp.py` | `out_stats/T7_*` |
| Design-flow sensitivity (Table S6), hydropower settings (E8, Fig. S10) | `analysis/extra/s3_design_sens.py`, `RD/model/03_程式/hydro_sens*.py` | `analysis/extra/`, `RD/results/09_*` |

## Figures (manuscript numbering)

Scripts in `analysis/report/v5_figs/` (set `RGNS_LANG=en` for English labels). Function and file names predate the final numbering:

| Figure | Function / script → output name |
|---|---|
| Fig. 1 | `fig01_study_area.py` → Fig01_study_area |
| Fig. 2 | `fig02_framework_v9.py` |
| Fig. 3 | `figs_main.fig03` → Fig03_baseline |
| Figs. 4–5 | `figs_main.fig04`, `fig05` (final layout in `fig04_05_v7.py`) |
| Fig. 6 | `figs_1205_update.fig06_xinwu` → Fig06_xinwu_v2 |
| Fig. 7 | `figs_main.fig06` → Fig06_propagation |
| Fig. 8 | `figs_main.fig07` → Fig07_yearly |
| Fig. 9 | `figs_main.fig08` → Fig08_siting |
| Figs. 10–12 | `figs_main.fig10`, `fig11`, `fig12` |
| Figs. S1, S4, S5, S7, S8, S10, S12 | `figs_supp.py`: `s_wb`, `s_e9`, `s_s1threshold`, `s_borrow`, `s_m382`, `s_design`, `s_head` |
| Figs. S2, S9 | `figs_supp_s5_s18.py` |
| Fig. S11 | `figS_site_elev_s2.py` and S1 panels from `analysis/v46_audit/s2/` |
| Fig. S3 | `analysis/report/make_figs_student_report.py` (PLAPS block) → 圖19_PLAPS對照 |
| Fig. S6 | `figs_1205_update.fig_s06_elev_diff` → FigS06_elev_diff |
| Fig. S13 | `figS19_rain_elev.py` |
