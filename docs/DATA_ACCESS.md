# Data sources and access

| Data | Source | Included here | How to obtain |
|---|---|---|---|
| Daily rainfall, 9 WRA gauges (2015–2024) | Water Resources Agency (WRA), Ministry of Economic Affairs, Taiwan | No | Apply to WRA Hydrological Information Service (https://gweb.wra.gov.tw/HydroInfo/); gauge IDs in `RawData/RawData(claude整理)/results/00_雨量站與氣象點/雨量站資訊_9站.csv` |
| Daily discharge, Taitung Bridge (2200H011) and upstream stations | WRA | No | As above |
| TReAD 2-km daily fields (1980–2024) | TCCIP, National Science and Technology Center for Disaster Reduction | No | SciDM platform, https://doi.org/10.30193/scidm-rs-2576295 (dataset description: Cheng et al., ESSD Discuss., https://doi.org/10.5194/essd-2026-242) |
| Daily rainfall, 16 CWA validation gauges | Central Weather Administration, CODiS (https://codis.cwa.gov.tw/) | No (derived metrics only) | Public download; station list in `analysis/validation/V0_驗證站清單.csv` |
| Daily temperature, Taitung (467660) | CWA | No | CODiS |
| 20 m DEM (2024) | Ministry of the Interior | Yes (`gis/DEM`) | Open Government Data |
| ESA WorldCover 10 m 2021 v200 | ESA | No (used for HRU definition) | https://doi.org/10.5281/zenodo.7254221 |
| SoilGrids 2.0 / SoilGrids250m BDTICM | ISRIC | No (used in soil parameters) | https://soilgrids.org |
| Slopeland soil survey report (1984) | Taiwan Provincial Government | No | Library holdings; derived soil parameters are inside the SWAT+ input set |

The SWAT+ input set (`model/SWATplus_TxtInOut_m511_no_weather.zip`) contains every model file of the nine-gauge baseline except the weather files. To run it, place the WRA rainfall (`*.pcp`), the CWA temperature (`*.tmp`) and the TReAD humidity, radiation and wind (`*.hmd`, `*.slr`, `*.wnd`) for the 442 weather points listed in `weather-sta.cli`; point coordinates are in `results/00_雨量站與氣象點/氣象點_442點.csv`.

Rainfall of each reduced-network combination is P(x,t) = Σ w_i(x)·P_i(t), with the weight matrices in `results/06_雨量分配_442氣象點/` (nearest-gauge assignment for all 511 masks; IDW, ordinary kriging and CAI coefficient matrices). Mask bits from low to high: 電光 Dianguang, 利吉國小 Liji Elementary School, 鹿鳴橋 Luming Bridge, 上里 Shangli, 臺東 Taitung, 武陵 Wuling, 霧鹿 Wulu, 向陽 Xiangyang, 新武 Xinwu.
