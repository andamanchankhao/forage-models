# Code for: How Far Can Predictive Forage Models Guide Large Herbivore Habitat Management in Seasonally Dry Tropical Forest of Mainland Southeast Asia?

This repository holds the R and Python code behind the article's results. It covers total understory biomass (TUB) and available forage biomass (AFB) at 119 plots in Huai Kha Khaeng Wildlife Sanctuary, Thailand, in December (DEC) and June (JUN). Each response and period is one of the four datasets: DEC_TUB, JUN_TUB, DEC_AFB and JUN_AFB.

The code covers the whole analysis:

- the explanatory AICc analysis (Objective 1);
- the prediction analysis of GLM-TOPO, GLM-TOP-RANKED, GLM-TOPO + CART and GLM-TOPO + RF, with tuning cross-validation and nested cross-validation (Objective 2);
- the Overfitted, CV-selected and Underfitted scenarios and their maps and overlaps (Objective 3);
- the tables and figures of the article and its Supporting Information.

The scripts that format the manuscript and reports as Word or PDF files are not included.

## Data

The data are in the article's Dryad dataset; its DOI is given in the Data Availability Statement of the article. Before running anything, put the files where the scripts expect them:

| File | Put it in |
| :--- | :--- |
| `dec_understory.csv` | `DEC_TUB/input/` |
| `jun_understory.csv` | `JUN_TUB/input/` |
| `dec_forage.csv` | `DEC_AFB/input/` |
| `jun_forage.csv` | `JUN_AFB/input/` |
| `2019_dec_Composite.tif`, `2019_jun_Composite.tif` (predictor composites, EPSG:3857, 30 m) | `shared/raster/` |
| `study_area.shp` with `.shx`, `.dbf`, `.prj` and `.cpg` | `shared/raster/` |
| `tree_final.tif`, `ba.final.tif`, `canopy.final.tif` (forest-stand rasters) | `shared/raster/forest-stand/` |

The plot files hold one row per plot in the same plot order. The row order fixes the cross-validation folds, so do not sort or filter them. Each file has the response (TUB: `biomass`; AFB: `available`, both in kg/ha dry weight), the plot coordinates and the 24 predictors:

- topography: `x_utm`, `y_utm`, `elevation`, `slope`;
- Sentinel-2 bands B2–B12;
- the indices `bsi`, `evi`, `mndwi`, `ndvi`, `ndbi`;
- Sentinel-1 `VV`, `VH`;
- forest stand: `tree_density`, `basal_area`, `canopy_cover`.

The locator inset of Figure S1 also needs two Natural Earth 1:10m layers. They are in the public domain and can be downloaded from https://www.naturalearthdata.com:

- `ne_10m_land` goes in `shared/raster/natural_earth/physical/`;
- `ne_10m_admin_0_boundary_lines_land` goes in `shared/raster/natural_earth/cultural/`.

## Software

R (4.4.3 or later) with rpart, randomForest, MuMIn, spdep, car and terra for the analysis. The figures also need sf, ggplot2, tidyterra, ggnewscale, ggspatial, patchwork and cowplot. `run_all.R` installs any missing R package from CRAN.

The scenario steps and figures were run on macOS with R 4.4.3 and these package versions: rpart 4.1.24, randomForest 4.7.1.2, MuMIn 1.48.11, spdep 1.3.11, car 3.1.3, terra 1.9.1, sf 1.1.0, ggplot2 4.0.2, tidyterra 1.1.0, ggnewscale 0.5.2, ggspatial 1.1.10, patchwork 1.3.2 and cowplot 1.2.0. The steps from `vif` to `fig_s4` were run on Windows 10 (x64) with R 4.6.0, rpart 4.1.27, randomForest 4.7-1.2 and MuMIn 1.48.19, as recorded in `SESSION_INFO.txt` by the full-data refit (`module_c`).

Figures 1 and S1 are drawn in Python 3.12. The modules and their versions are in `requirements.txt`; install them with `pip install -r requirements.txt`. If Python is missing, `run_all.R` skips only these two figures.

## How to run

Open `Forage_Models_ModuleABC.Rproj` in RStudio, or open a terminal in this folder. Then run:

```
Rscript run_all.R --smoke      # code check on a reduced design, minutes; writes *_TEST folders only
Rscript run_all.R              # the full analysis
```

On Windows you can double-click `run_all.bat` instead.

`run_all.R` first checks the data files and packages, then runs the steps below in order. Logs go to `logs/run_all/`. A finished step leaves a mark in `logs/run_all/done/`, so after a crash or a reboot you can run the same command again to resume. `--from STEP` reruns from a step, `--workers N` sets the number of nested-CV processes per dataset, and `--dry-run` prints the commands only.

| Step | Script(s) | What it does | Output |
| :--- | :--- | :--- | :--- |
| `vif` | `shared/scripts/00_VIF_screening.R` | Variance inflation within each predictor group, per period | `shared/output/PREPROCESS_VIF/` |
| `objective1` | `<DS>/scripts/<DS>_Objective1.R` | AICc ranking and model averaging of the 16 candidate GLMs (sensitivity set) | `<DS>/output/OBJECTIVE1_<DS>/` |
| `objective1_tables` | `shared/scripts/04_objective1_tables_figures.R` | Objective 1 tables and figures of the 16-model set | `shared/output/OBJECTIVE1_TABLES_FIGURES/` |
| `module_a` | `<DS>/scripts/<DS>_Module_A.R` | Tuning cross-validation (10-fold × 100) of CART and RF | `<DS>/output/MODULE_A_<DS>/` |
| `module_b` | `<DS>/scripts/<DS>_Module_B.R` | Nested cross-validation (outer and inner 10-fold × 100) of the four models | `<DS>/output/MODULE_B_NESTED_CV/` |
| `module_c` | `<DS>/scripts/<DS>_Module_C.R` | Full-data refit with the tuned settings (apparent fit only) | `<DS>/output/MODULE_C_FINAL_<DS>/` |
| `objective2` | `shared/scripts/01_objective2_tables_figures.R` | Objective 2 tables and figures | `shared/output/OBJECTIVE2_TABLES_FIGURES/` |
| `objective3`, `names` | `13`, `07`, `08`, `09` in `shared/scripts/` | Configuration candidates and full-data fits used by the scenarios | `shared/output/OBJECTIVE3/` |
| `fig_s4` | `shared/scripts/12_objective2_cart_tuning_figure.R` | CART tuning figure | `shared/output/OBJECTIVE2_TABLES_FIGURES/` |
| `scenarios` | `14`, then `07`, `08`, `09` with `--out`, then `15` | The Overfitted, CV-selected and Underfitted scenarios, their maps, Jaccard overlaps, AFB:TUB ratios and supplementary checks | `shared/output/OBJECTIVE3_v6/` |
| `apriori8` | `shared/scripts/17_objective1_apriori8.R` | Objective 1: AICc ranking of the eight a priori models (null to full) | `shared/output/V7/OBJECTIVE1_APRIORI8/` |
| `main_outputs` | `18`, `20` | Main Objective 2–3 tables, and the coverage of the predictor space by the plots | `shared/output/V7/` |
| `figures` | `25`, `26` (R) and `27`, `28` (Python) | Figures of the article and Supporting Information | `shared/output/V8/` |

`<DS>` is DEC_TUB, JUN_TUB, DEC_AFB or JUN_AFB. The JUN_TUB, DEC_AFB and JUN_AFB module scripts were generated from DEC_TUB by `shared/gen_dataset_scripts.sh`. The numbers in the script names follow the order in which the scripts were written. Missing numbers are the document builders, which are not included.

The figures of the article are in `shared/output/V8/`:

| Article | File |
| :--- | :--- |
| Figure 1 | `MAIN_FIGURES/FIG0_WORKFLOW.png` (script 27) |
| Figure 2 | `MAIN_FIGURES/FIG1_MAPS_RATIO_DEC.png` (script 25) |
| Figure 3 | `MAIN_FIGURES/FIG2_MAPS_RATIO_JUN.png` (script 25) |
| Figure 4 | `MAIN_FIGURES/FIG3_PRIORITY_LOW20.png` (script 25) |
| Figure S1 | `SI_FIGURES/FIG_SI_STUDY_AREA.png` (script 28) |

The in-sample residual figure of the Supporting Information is `SI_FIGURES/FIG_SI_RESIDUALS_IS.png` (script 26). The values in the tables of the article and its Supporting Information come from the CSV files in the output folders above.

## Run time

The nested cross-validation (`module_b`) takes about 145 h per dataset in one R process, or about 580 CPU-hours for the four datasets. `run_all.R` splits it into `--workers N` processes per dataset; the default is the number of physical cores divided by 4. The tuning cross-validation takes about 12 min per dataset. Every other step takes minutes.

## Reproducibility notes

- **Seeds.** The seed is 20261018. The tuning folds use this seed and the outer nested-CV folds use 20261018 + 900000. The plot order is the same in the four input files, so all four datasets get the same folds.
- **Random forests on different platforms.** With the same seed and randomForest version (4.7-1.2; R 4.4.3 on macOS, R 4.6.0 on Windows), macOS (arm64) reproduces the Windows forests at mtry = 1 but not at mtry ≥ 2. Predictions at a plot then differ by 8–305 kg/ha.
- **Which models were refitted on macOS.** Script 14 reuses the stored models of the full-data refit (`module_c`) where they exist. It refits only the four Overfitted forests, which were not stored.
- **Platform check table.** `OBJ3_RF_PLATFORM_CHECK.csv` (script 15) lists the size of these differences for every RF setting. A rerun on another platform should give the same tables apart from RF results within this range.

## License and citation

The code is released under the MIT License (`LICENSE`). Please cite the article and this repository; citation metadata are in `CITATION.cff`.
