# Beyond Rain Gauge Density: How Missing Mountain Gauges Propagate into Small Hydropower Energy Estimates and Site Ranking in the Beinan River Basin, Taiwan

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24917649.svg)](https://doi.org/10.5281/zenodo.24917649)

Code, model configuration and derived results supporting the manuscript of the same title (submitted to *Water*, MDPI).

The study runs SWAT+ (rev 61.0.2) for **all 511 non-empty subsets of nine rain gauges** of the Water Resources Agency (WRA) in the Beinan River basin upstream of Taitung Bridge (1,574 km²), under four rainfall allocation methods (nearest gauge, IDW, ordinary kriging, climatologically aided interpolation, CAI; 2,044 simulations). Each simulation replaces only the rainfall input. Errors are traced from areal rainfall to outlet flow and low flows, and then to run-of-river small hydropower under three scenarios:

| Scenario | Design from | Energy computed with | Question |
|---|---|---|---|
| S1 fixed design (supplementary) | nine-gauge reference (m511) | reduced-network flow | how much does energy change when the design is fixed? |
| S2 planning estimate | reduced-network flow | reduced-network flow | what sites and energy would a planner obtain? |
| S3 simulated operation | reduced-network flow (= S2) | nine-gauge reference flow | how does the S2 plan perform under the reference flow regime? |

All biases are relative to the nine-gauge simulation of the same allocation method (model-to-model design, uncalibrated baseline).

## Repository layout

The folder layout mirrors the project working directory, so the relative paths inside the scripts work without changes.

```
analysis/                       analysis code and derived results
  rgns/                         small Python package (gauge assignment, SWAT+ I/O, metrics, Shapley, propagation)
  scripts/                      pipeline: data check, baseline reproduction, batch runs, ANOVA/Shapley, propagation, sites
  redesign/                     three-scenario energy, site selection, yearly results, statistics (Tables 7-10, S6-S7), head sensitivity
  validation/                   independent validation with 16 CWA gauges (Fig. 11, Table S8)
  qc/  data_fix/                rain-gauge quality control and corrected-data sensitivity (Tables S2-S3)
  e10_tread/                    wetter TReAD baseline for the Shangli area (E10)
  plaps/                        SWAT+ PLAPS paired experiment (E17, Table S11)
  scale/                        uniform rainfall scaling to the observed flow volume (E18, Table 10)
  soil_rebuild/                 independent soil re-transcription and paired runs (Table S9)
  results/E9_E13_20261120/      upstream gauges (E9), operating rules (E11), head check (E12), Xinwu pairs (E13)
  v46_audit/                    Editor slope check, evapotranspiration regression, site-elevation analysis
  extra/                        design-flow sensitivity and supplementary statistics
  report/v5_figs/               scripts that draw the manuscript figures (zh/en via RGNS_LANG)
  report/make_figs_student_report.py   baseline diagnostic figures (Fig. S3)
  env/                          environment setup (requirements.txt, setup scripts)
RawData/RawData(claude整理)/     model configuration and simulation results (shareable subset)
  gis/                          20 m DEM, subbasins, reaches, LSUs (TWD97/TM2, EPSG:3826), reach attributes
  model/SWATplus_TxtInOut_m511_no_weather.zip   SWAT+ input set of the nine-gauge baseline, weather files removed
  model/03_程式/                batch scripts: run_combos.py (nearest), run_interp.py (IDW/kriging/CAI), site analysis
  results/                      combination table, three-layer indicators, outlet daily flow for all runs,
                                allocation weight matrices (442 points x 9 gauges), run summaries
RawData/E15E16_率定測試_20261122/  calibration sensitivity (E15, E16) results
```

File and folder names are partly in Chinese (Traditional). `docs/EXPERIMENTS.md` maps every experiment (E0–E18), table and figure to its script and output.

## Data that are not redistributed

The following inputs are excluded because their licences do not permit redistribution. See `docs/DATA_ACCESS.md` for how to obtain them.

- WRA daily rainfall of the nine gauges and WRA daily discharge (Taitung Bridge and upstream stations)
- TCCIP TReAD daily fields (rainfall, humidity, radiation, wind) used as CAI background and auxiliary weather
- All SWAT+ weather input files (`*.pcp`, `*.tmp`, `*.hmd`, `*.slr`, `*.wnd`), which contain the data above
- Full 295-reach daily flows of the 2,044 runs (about 4.5 GB); the outlet daily flow of every run is included

With the restricted inputs in place, `RawData/RawData(claude整理)/model/03_程式/README.md` (Chinese) and `analysis/README_zh.md` describe how to rebuild the weather files and rerun the simulations. Derived statistics in the manuscript can be recomputed from the included result tables without rerunning SWAT+.

## Quick start (statistics only)

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r analysis/env/requirements.txt
cd analysis/redesign
python both_designs_stats.py      # medians, ANOVA, Shapley, propagation slopes (Tables 7-9, 10)
python rq4_gaps.py                # four-method Shapley and site metrics (Table 10)
python tableS7_supp.py            # Table S7
python dem_head_profile.py        # DEM-based heads for 295 reaches
python head_sens.py               # head sensitivity (Sect. 3.4, Fig. S12 note)
```

`redesign_sites_yearly.py` and `head_sens.py` need the full 295-reach daily flows (not included); their outputs are provided in `analysis/redesign/out_sites/` and `analysis/redesign/out_stats/`.

## Software

SWAT+ rev 61.0.2 (official Linux ifx and Windows builds give identical daily outlet flow), QSWAT+ 3.1.2, SWAT+ Editor 3.2.3, Python 3.11 (numpy, pandas, scipy, matplotlib, rasterio, pyshp, SPOTPY for calibration).

## Use of generative AI

Analysis scripts and checks were developed with the assistance of generative AI tools (Anthropic Claude, OpenAI Codex, Google Gemini) under the authors' direction. All results were verified by the authors against the model outputs.

## Licence

Code: MIT (see `LICENSE`). Data and derived results: CC BY 4.0 (see `LICENSE-data.md`), except third-party data noted in `docs/DATA_ACCESS.md`.

## Citation

See `CITATION.cff`. Archived release v1.0.0: https://doi.org/10.5281/zenodo.24917649. Please cite the article once published.
