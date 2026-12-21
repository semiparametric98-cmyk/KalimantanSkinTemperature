# Seven shades of heat: Kalimantan Earth skin temperature clustering and forecasting

Code and data for the manuscript

> **Seven shades of heat: when and where is Kalimantan heating up fastest? Insights from LCSS time series clustering and CatBoost forecasting**
> Dani ATR, Jamaluddin AH, Anam S, Fauziyah M, Hamdani D, Chamidah N, Aydin D, Ratnasari V, Candra Y, Purwiyanto JGC. Submitted to *Theoretical and Applied Climatology*.

The study groups the monthly Earth skin temperature series (NASA POWER parameter `TS`, January 2001 to December 2025, 300 months) of the 56 regencies and municipalities of Kalimantan with hierarchical clustering based on dynamic time warping (DTW) and the longest common subsequence (LCSS). It then forecasts the seven LCSS cluster prototypes with Fourier regression, gradient boosting (GBM), random forest and CatBoost, and describes trends, the seasonal cycle and the links with ENSO and the Indian Ocean Dipole.

## Repository structure

```
data/
  Dataset_Timeseries_Clustering.csv    56 districts x 300 months (sep ";", decimal ","), columns Z1..Z300
  Dataset_Timeseries_Clustering.xlsx   same data in Excel format
  cluster_membership_LCSS_k7.csv       final LCSS-Ward (k = 7) cluster of each district
R/
  01_DTW_clustering.R                  DTW distance, 8 hclust linkages, silhouette, dendrogram
  02_LCSS_clustering_and_forecasting.R LCSS distance and clustering, Kruskal-Wallis/Dunn, prototypes,
                                       Fourier, GBM, RF and CatBoost rolling forecasts, final model, SHAP
notebooks/                             Python (Google Colab) notebooks for figures and additional analyses
```

## Where each result comes from

| Result in the manuscript | Code |
|---|---|
| Fig. 2 (heatmap of the data) | `notebooks/01_Fig2_heatmap.ipynb` |
| Figs. 5 and 6, Table 2 (silhouette of eight linkages, DTW and LCSS) | `R/01_DTW_clustering.R`, `R/02_LCSS_clustering_and_forecasting.R`; figures redrawn in `notebooks/02_Figs5-6_silhouette_DTW_LCSS.ipynb` |
| Table 3, Fig. 7 (cluster membership and map) | `R/02_...R`; map in `notebooks/03_Fig7_cluster_map.ipynb` |
| Fig. 8 (prototypes), Tables 4-5b, Figs. 9-12, 14-17 (forecasting, final CatBoost model, SHAP) | `R/02_LCSS_clustering_and_forecasting.R` |
| Fig. 13 (comparison of model families) | `notebooks/08_Fig13_model_comparison.ipynb` |
| Tables 6 and 7; Online Resource 1, Tables S5 and S6 (trends, ENSO and IOD) | `notebooks/04_Trends_ENSO_IOD.ipynb` |
| Kruskal-Wallis and Dunn tests; Online Resource 1, Table S7 (LCSS sensitivity) | `notebooks/05_KruskalWallis_Dunn_LCSS_sensitivity.ipynb` |
| Table 5c (benchmarks and skill scores), seasonal trends in Table 6, Fig. 18; Table S8 | `notebooks/06_Seasonal_trends_harmonics_benchmarks.ipynb` |
| Fig. 19 (wavelet coherence); Tables S9-S10; Fig. S3 (LISA) | `notebooks/07_ENSO_season_hotmonths_LISA_wavelet.ipynb` |
| Online Resource 1, Figs. S1 and S2 | `notebooks/09_FigsS1-S2_supplementary.ipynb` |

## How to run

**R scripts.** Open the scripts in RStudio and run them from top to bottom. When `read.csv2(file.choose())` asks for a file, choose `data/Dataset_Timeseries_Clustering.csv`. The analysis was run with R 4.4.2 (RStudio 2026.09.0+174) and the packages dtw 1.23-1, dtwclust 6.0.0, proxy 0.4-27, cluster 2.1.8.1, FSA 0.10.1, gbm 2.2.3, randomForest 4.7-1.2, catboost 1.2.10 and ggplot2 4.0.2. CatBoost for R is installed from its GitHub releases (see https://catboost.ai/docs/en/installation/r-installation-binary-installation). Note that `gbm` uses random subsampling (`bag.fraction = 0.8`); call `set.seed()` before each GBM fit to make the GBM results exactly reproducible.

**Python notebooks.** Each notebook runs on its own.

- *Google Colab*: open the notebook (File > Open notebook > GitHub, or upload the `.ipynb`) and run all cells. The data cell first looks for the CSV in the working folder, then downloads it from this repository (`GITHUB_RAW`), and otherwise asks you to upload `Dataset_Timeseries_Clustering.csv`.
- *Locally*: `pip install -r requirements.txt`, then run the notebooks from the `notebooks/` folder; the data are read from `../data/`.

Notebooks 04 and 07 download the ONI from NOAA CPC and the DMI from NOAA PSL, and notebooks 03, 06 and 07 download the district boundaries (Dukcapil 2019) from https://github.com/eppofahmi/geojson-indonesia, so they need an internet connection.

## Data sources

- Earth skin temperature: NASA Langley Research Center, POWER Data Access Viewer (https://power.larc.nasa.gov/data-access-viewer/), monthly parameter `TS` at the coordinates of each regency or municipal government office, accessed 8 September 2026. The POWER data are derived from MERRA-2.
- Oceanic Niño Index: NOAA Climate Prediction Center, https://www.cpc.ncep.noaa.gov/data/indices/oni.ascii.txt
- Dipole Mode Index (HadISST): NOAA Physical Sciences Laboratory, https://psl.noaa.gov/gcos_wgsp/Timeseries/Data/dmi.had.long.data

## Citation

If you use this code or data, please cite the article (details will be added after publication) and this repository (see `CITATION.cff`).

## License

Code: MIT License (see `LICENSE`). The NASA POWER, NOAA and boundary data keep the terms of their original providers.
