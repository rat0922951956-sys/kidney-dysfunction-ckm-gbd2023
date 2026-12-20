# Cardiovascular and renal burden attributable to kidney dysfunction and projections to 2050 | GBD 2023

Analysis code, aggregate tables and figures for the study of **kidney dysfunction as a risk factor for cardiovascular and renal mortality**. The principal population is adults aged 65 years and older. The projections compare historical trends with a fixed-rate demographic scenario. Differences between scenarios do not estimate treatment effects.

## Explore the results

- [Figures 1–6 and supplementary figures S1–S3 with legends](outputs/figures/README.md)
- [CSV results](outputs/tables/) and [original analysis summary in Chinese](outputs/Proposal3_Results_Summary.md)
- [File checksums](SHA256SUMS)

### Supplementary table crosswalk

S1 regional estimates, S2 country estimates, S3 HDI strata, S4 APC, S5 decomposition, S6 model benchmarking, S7 rolling validation, S8 forecast, S9 demographic projection, S10 constrained sensitivity. Original file numbering is retained for compatibility with the scripts. In particular, file TableS7 contains manuscript S8 and TableS8 contains manuscript S9.

- [Table1_Global_KidneyDysfunction_CKM_2023.csv](outputs/tables/Table1_Global_KidneyDysfunction_CKM_2023.csv)
- [Table1_Global_KidneyDysfunction_CKM_2023_with_95UI.csv](outputs/tables/Table1_Global_KidneyDysfunction_CKM_2023_with_95UI.csv)
- [TableS10_ARIMA_Constrained_Sensitivity_CKM.csv](outputs/tables/TableS10_ARIMA_Constrained_Sensitivity_CKM.csv)
- [TableS2_Five_Model_Benchmark_CKM.csv](outputs/tables/TableS2_Five_Model_Benchmark_CKM.csv)
- [TableS5_Rolling_Origin_Validation_CKM.csv](outputs/tables/TableS5_Rolling_Origin_Validation_CKM.csv)
- [TableS7_CKM_2050_Forecast_COVID_Sensitivity.csv](outputs/tables/TableS7_CKM_2050_Forecast_COVID_Sensitivity.csv)
- [TableS8_CKM_2050_Demographic_Projection.csv](outputs/tables/TableS8_CKM_2050_Demographic_Projection.csv)
- [TableS9_HDI_Tier_65plus_Median_IQR_CKM.csv](outputs/tables/TableS9_HDI_Tier_65plus_Median_IQR_CKM.csv)
- [Table_APC_2000_2023_CKM.csv](outputs/tables/Table_APC_2000_2023_CKM.csv)
- [Table_Country_204_CKM_HDI_UHC_2023.csv](outputs/tables/Table_Country_204_CKM_HDI_UHC_2023.csv)
- [Table_DasGupta_Decomposition_CKM_2000_2023.csv](outputs/tables/Table_DasGupta_Decomposition_CKM_2000_2023.csv)
- [Table_Regional_27_CKM_2023.csv](outputs/tables/Table_Regional_27_CKM_2023.csv)

## Rebuild the manuscript figures offline

Run in a working copy. The supplied study-specific aggregates and cached world polygons are sufficient. The shared drawing functions use the original study identifier 3. R with Cairo graphics and Arial is recommended. Run these commands from the repository root.

    cd plotting
    Rscript --vanilla build.R --books-only

The nine-page proof is written to books/P3.pdf. To export full-resolution PNG, TIFF, SVG and PDF files, install the R packages svglite and jsonlite and run the following in plotting.

    Rscript --vanilla build.R
    Rscript --vanilla split.R

The second command exports individual panels. Map coordinates were prepared from Natural Earth via the R package maps (3.4.0). Optional map regeneration uses map_prepare.R with maps and sf. 

## Re-run the analysis from source data

Original database downloads are excluded. Obtain [GBD 2023](https://vizhub.healthdata.org/gbd-results/), [WHO UHC Service Coverage Index](https://ghoapi.azureedge.net/api/UHC_INDEX_REPORTED), [UNDP HDI](https://hdr.undp.org/) and [UN World Population Prospects 2024](https://population.un.org/wpp/) under their respective access and reuse terms. Recreating the complete analysis requires matching the release, filters, column names and locations used in the scripts. Local IHME export identifiers can differ. Use these study input paths or adapt them to your exports.

- `data/GBD2023_增补_20261217_02/gbd2023_kidney_dysfunction_attr.csv`
- `data/source_IHME_2023/IHME-GBD_2023_DATA-1bd6796a-1.csv`
- `data/source_IHME_2023/IHME-GBD_2023_DATA-657d0790-1.csv`
- `data/source_IHME_2023/IHME-GBD_2023_DATA-cc226522-1.csv`
- `data/source_IHME_2023/IHME-GBD_2023_DATA-d981b331-1.csv`
- `data/source_IHME_2023/IHME-GBD_2023_DATA-daea95f8-1.csv`

Install the R packages listed by load_required_packages in shared_R/00_setup_and_utils.R and jsonlite. Use shared_R/03_fetch_shared_base_data.R to prepare shared_data or supply release-matched files directly. Online sources can change. Work in a separate clone because reanalysis rewrites output tables.

    Rscript --vanilla shared_R/03_fetch_shared_base_data.R
    Rscript --vanilla run_proposal3_kidney_dysfunction_ckm.R
    Rscript --vanilla verify_results.R

The original analysis script produces exploratory plots. The final manuscript figures use the separate plotting pipeline above. The plotting inputs are frozen extracts of the original outputs. Rerunning the main script does not refresh them. The optional Python 3 script plotting/history_extract.py accepts the root path of a prepared analysis copy and rebuilds ages.csv and history.csv. Other plotting extracts must be updated separately if inputs change.
