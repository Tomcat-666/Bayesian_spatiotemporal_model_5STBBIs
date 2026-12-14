# Bayesian spatiotemporal models for five STBBIs in China

This repository contains the R scripts for analysing reported cases of five sexually transmitted and blood-borne infections (STBBIs) across 31 provincial-level regions in mainland China. Each script fits negative binomial models with R-INLA to examine geographic variation, temporal trends and associations with province-level covariates.

**Code only.** The workbooks, spatial inputs, saved R sessions and model outputs are excluded. Running the scripts requires the external input files and a local working directory.

## Choose a script

Each disease has its own analysis. The scripts run independently.

| Infection | R script | Outcome column in R |
| --- | --- | --- |
| Gonorrhoea | [gonorrhoea-factors.R](data-analysis-Gonorrhoea%20-%202018/gonorrhoea-factors.R) | `Gonorrhoea` |
| Hepatitis B | [hepatitisB-factors.R](data-analysis-hepatitisB%20-%202018/hepatitisB-factors.R) | `Hepatitis.B` |
| Hepatitis C | [hepatitisC-factors.R](data-analysis-hepatitisC%20-%202018/hepatitisC-factors.R) | `Hepatitis.C` |
| HIV/AIDS | [HIVAIDS-factors.R](data-analysis-HIVAIDS%20-%202018/HIVAIDS-factors.R) | `HIVAIDS` |
| Syphilis | [syphilis-factors.R](data-analysis-Syphilis%20-%202018/syphilis-factors.R) | `Syphilis` |

## Analysis workflow

1. **Prepare the panel.** Read the province–year records, handle missing covariates, calculate expected case counts and assign spatial and temporal indices.
2. **Fit the spatial and temporal models.** Use Besag–York–Mollié (BYM) effects for spatial variation. Evaluate temporal terms and four space–time interaction structures using DIC and WAIC.
3. **Examine covariates.** Calculate Spearman correlations and variance inflation factors, then fit disease-specific ecological regression models.
4. **Generate estimates.** Summarise relative risks and fit separate models for the short-term and long-term prediction windows.

## Inputs

For each script, use the matching filename prefix, including its original capitalisation. The following example uses hepatitis B.

| Required file | Purpose |
| --- | --- |
| `hepatitisB-factors(2010-2018).xlsx` | Observed cases, population and covariates for model fitting |
| `hepatitisB-factors(2010-2022)-NA.xlsx` | Short-term prediction grid with the outcome masked after 2018 |
| `hepatitisB-factors(2010-2030)-NA.xlsx` | Long-term projection grid with the outcome masked after 2018 |
| `x.adj` | INLA neighbourhood graph for the 31 regions |
| `bou2_4p.shp` and companion files | Provincial boundary layer used to construct the neighbourhood graph |

The scripts read `Sheet1`. Preserve the original column names and order because some operations select columns by position. Missing outcomes in the prediction grids represent unobserved values. The final year in a filename describes the grid horizon and does not establish the availability of observed cases.

## Running a local copy

Use R 4.1 or later for the native pipe operator. Install [R-INLA](https://www.r-inla.org/download/index.html) for your R version. The following R snippet checks the packages loaded by the five scripts without installing or updating anything.

```r
packages <- c(
  "openxlsx", "ggplot2", "dplyr", "spdep", "geosphere", "INLA", "methods",
  "car", "MatrixModels", "forecast", "inlatools", "lubridate", "gridExtra",
  "raster", "tmap", "sf", "mapview", "gtools", "tidyverse", "SpatialEpi",
  "igraph", "mgcv", "Hmisc", "ggcorrplot", "ggthemes", "corrplot"
)
packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
```

1. Start a fresh R session for one disease. Work in a separate copy of its input directory. The scripts write CSV files and regenerate `x.adj` in the working directory.
2. Set the input paths in your R session before running the script. The directory must contain the workbooks and the existing adjacency file for the selected disease. The map path may be absolute or relative to that directory. If unset, the script uses the current working directory and looks there for `bou2_4p.shp`.

   ```r
   Sys.setenv(
     STBBI_DATA_DIR = "data-analysis-hepatitisB - 2018",
     STBBI_MAP_FILE = "bou2_4p.shp"
   )
   ```

   Replace the example directory with the path to your working copy. Keep machine-specific values outside the tracked source files.

3. Check the region-to-node mapping before fitting. The original scripts derive area indices from factor levels of `Region`. The order must agree with the graph used by INLA. The scripts read the existing graph before writing a new one.
4. Run the analysis section by section. In the hepatitis B and HIV/AIDS scripts, move the diagnostic plot that references `model2` below its assignment. For the hepatitis B long-term block, check the population reference against the `d22` grid. Check the hepatitis C projection grid for missing years.

The scripts use configurable input paths. The statistical calculations are unchanged. A clean end-to-end run and numerical reproduction of manuscript results have not been verified.
