# ==============================================================================
# run_peer_review_revisions.R
# P0 & P1 Peer-Review Statistical & 95% UI Verification Script
# Reads raw GBD 2023 / GLOBOCAN 2024 data and derived country tables (read-only),
# writes NEW supplementary verification tables, and prints exact values.
# ==============================================================================

base_dir <- getwd()
setwd(base_dir)

source(file.path(base_dir, "shared_R", "00_setup_and_utils.R"), encoding = "UTF-8")
source(file.path(base_dir, "shared_R", "02_multi_model_forecast_2050.R"), encoding = "UTF-8")
load_required_packages(c("dplyr", "tidyr", "readr", "purrr", "tibble", "stringr", "data.table", "mgcv", "forecast"))

who_raw_names <- c(
  "African Region", "Eastern Mediterranean Region", "European Region",
  "Region of the Americas", "South-East Asia Region", "Western Pacific Region"
)

standardize_who_region <- function(x) {
  dplyr::case_when(
    x %in% c("WHO Africa region (AFRO)", "African Region") ~ "WHO Africa",
    x %in% c("WHO Americas region (PAHO)", "Region of the Americas") ~ "WHO Americas",
    x %in% c("WHO East Mediterranean region (EMRO)", "Eastern Mediterranean Region") ~ "WHO Eastern Mediterranean",
    x %in% c("WHO Europe region (EURO)", "European Region") ~ "WHO Europe",
    x %in% c("WHO South-East Asia region (SEARO)", "South-East Asia Region") ~ "WHO South-East Asia",
    x %in% c("WHO Western Pacific region (WPRO)", "Western Pacific Region") ~ "WHO Western Pacific",
    TRUE ~ x
  )
}

segi_w <- get_segi_doll_weights_65plus()

calc_asr_with_ui <- function(df, group_cols, weights_df = segi_w) {
  df |>
    dplyr::mutate(
      rate_val   = (cases_val / population) * 1e5,
      rate_lower = (cases_lower / population) * 1e5,
      rate_upper = (cases_upper / population) * 1e5
    ) |>
    dplyr::inner_join(weights_df, by = "age_group") |>
    dplyr::group_by(dplyr::across(dplyr::all_of(group_cols))) |>
    dplyr::summarise(
      total_cases       = sum(cases_val, na.rm = TRUE),
      total_cases_lower = sum(cases_lower, na.rm = TRUE),
      total_cases_upper = sum(cases_upper, na.rm = TRUE),
      total_pop         = sum(population, na.rm = TRUE),
      asr_val           = sum(rate_val * std_weight, na.rm = TRUE) / sum(std_weight),
      asr_lower         = sum(rate_lower * std_weight, na.rm = TRUE) / sum(std_weight),
      asr_upper         = sum(rate_upper * std_weight, na.rm = TRUE) / sum(std_weight),
      .groups = "drop"
    )
}

diag_arima_and_constrained <- function(df_series, series_col = "series_name") {
  future_years <- 2024:2050
  groups <- unique(df_series[[series_col]])
  purrr::map_dfr(groups, function(g) {
    sub <- df_series |> dplyr::filter(.data[[series_col]] == g) |> dplyr::arrange(year)
    y_full <- stats::ts(sub$y, start = min(sub$year), frequency = 1)
    sub_nc <- sub |> dplyr::filter(!(year %in% 2019:2021))
    y_nc   <- stats::ts(sub_nc$y, start = min(sub_nc$year), frequency = 1)

    # Unconstrained auto.arima
    fit_u_full <- forecast::auto.arima(y_full, stepwise = FALSE, approximation = FALSE)
    fc_u_full  <- forecast::forecast(fit_u_full, h = 27)
    p2050_u_f  <- pmax(0, as.numeric(fc_u_full$mean)[27])
    lo2050_u_f <- pmax(0, as.numeric(fc_u_full$lower[27, 2]))
    hi2050_u_f <- pmax(0, as.numeric(fc_u_full$upper[27, 2]))
    ord_u_f    <- paste(forecast::arimaorder(fit_u_full), collapse = ",")

    fit_u_nc <- forecast::auto.arima(y_nc, stepwise = FALSE, approximation = FALSE)
    fc_u_nc  <- forecast::forecast(fit_u_nc, h = 27)
    p2050_u_nc <- pmax(0, as.numeric(fc_u_nc$mean)[27])
    ord_u_nc   <- paste(forecast::arimaorder(fit_u_nc), collapse = ",")

    # Constrained d = 1 auto.arima
    fit_d1_full <- forecast::auto.arima(y_full, d = 1, stepwise = FALSE, approximation = FALSE)
    fc_d1_full  <- forecast::forecast(fit_d1_full, h = 27)
    p2050_d1_f  <- pmax(0, as.numeric(fc_d1_full$mean)[27])
    lo2050_d1_f <- pmax(0, as.numeric(fc_d1_full$lower[27, 2]))
    hi2050_d1_f <- pmax(0, as.numeric(fc_d1_full$upper[27, 2]))
    ord_d1_f    <- paste(forecast::arimaorder(fit_d1_full), collapse = ",")

    fit_d1_nc <- forecast::auto.arima(y_nc, d = 1, stepwise = FALSE, approximation = FALSE)
    fc_d1_nc  <- forecast::forecast(fit_d1_nc, h = 27)
    p2050_d1_nc <- pmax(0, as.numeric(fc_d1_nc$mean)[27])
    ord_d1_nc   <- paste(forecast::arimaorder(fit_d1_nc), collapse = ",")

    # GAM comparison
    k_u <- min(8L, max(4L, floor(nrow(sub) / 3)))
    gam_f <- mgcv::gam(y ~ s(year, k = k_u, bs = "cr"), data = sub, method = "REML")
    p2050_gam_f <- pmax(0, as.numeric(stats::predict(gam_f, newdata = tibble::tibble(year = 2050))))
    k_nc <- min(8L, max(4L, floor(nrow(sub_nc) / 3)))
    gam_nc <- mgcv::gam(y ~ s(year, k = k_nc, bs = "cr"), data = sub_nc, method = "REML")
    p2050_gam_nc <- pmax(0, as.numeric(stats::predict(gam_nc, newdata = tibble::tibble(year = 2050))))

    tibble::tibble(
      series = g,
      unconstrained_order_full = ord_u_f,
      unconstrained_order_nocovid = ord_u_nc,
      unconstrained_2050_full = p2050_u_f,
      unconstrained_2050_nocovid = p2050_u_nc,
      unconstrained_diff_pct = (p2050_u_nc - p2050_u_f) / p2050_u_f * 100,
      constrained_d1_order_full = ord_d1_f,
      constrained_d1_order_nocovid = ord_d1_nc,
      constrained_d1_2050_full = p2050_d1_f,
      constrained_d1_2050_lower = lo2050_d1_f,
      constrained_d1_2050_upper = hi2050_d1_f,
      constrained_d1_2050_nocovid = p2050_d1_nc,
      constrained_d1_diff_pct = (p2050_d1_nc - p2050_d1_f) / p2050_d1_f * 100,
      gam_2050_full = p2050_gam_f,
      gam_2050_nocovid = p2050_gam_nc,
      gam_diff_pct = (p2050_gam_nc - p2050_gam_f) / p2050_gam_f * 100
    )
  })
}

# ==============================================================================
# PART 3: PROPOSAL 3 (Kidney Dysfunction CKM Iceberg)
# ==============================================================================
message("\n================ PROPOSAL 3 CHECKS ================")
p3_dir <- base_dir
p3_tbl <- file.path(p3_dir, "outputs", "tables")

ihme_cols_3a <- c("location_name", "sex_name", "age_name", "cause_name", "rei_name",
                  "measure_name", "metric_name", "year", "val", "upper", "lower")
files_3a <- c(
  file.path(p3_dir, "data", "GBD2023_增补_20261217_02", "gbd2023_kidney_dysfunction_attr.csv"),
  file.path(p3_dir, "data", "source_IHME_2023", "IHME-GBD_2023_DATA-cc226522-1.csv"),
  file.path(p3_dir, "data", "source_IHME_2023", "IHME-GBD_2023_DATA-657d0790-1.csv"),
  file.path(p3_dir, "data", "source_IHME_2023", "IHME-GBD_2023_DATA-daea95f8-1.csv"),
  file.path(p3_dir, "data", "source_IHME_2023", "IHME-GBD_2023_DATA-1bd6796a-1.csv"),
  file.path(p3_dir, "data", "source_IHME_2023", "IHME-GBD_2023_DATA-d981b331-1.csv")
)
raw_3a <- data.table::rbindlist(
  lapply(files_3a, function(f) data.table::fread(f, select = ihme_cols_3a)),
  use.names = TRUE
)
raw_3a <- unique(raw_3a, by = c("location_name", "year", "sex_name", "age_name",
                                "cause_name", "measure_name", "metric_name")) |>
  tibble::as_tibble()

short_ckm_cause <- function(x) {
  dplyr::case_when(
    x == "All causes" ~ "All causes",
    x == "Chronic kidney disease" ~ "Direct CKD",
    x == "Cardiovascular diseases" ~ "Attributable CVD",
    x == "Ischemic heart disease" ~ "IHD",
    x == "Stroke" ~ "Stroke",
    x == "Lower extremity peripheral arterial disease" ~ "PAD",
    TRUE ~ x
  )
}

clean_3a <- raw_3a |>
  dplyr::mutate(
    measure_std = dplyr::recode(measure_name, "DALYs (Disability-Adjusted Life Years)" = "DALYs", "Deaths" = "Deaths"),
    age_raw = stringr::str_remove(age_name, " years$"),
    location_std = standardize_who_region(location_name),
    cause_short = short_ckm_cause(cause_name)
  )

elder_ages7 <- c("65-69", "70-74", "75-79", "80-84", "85-89", "90-94", "95+")
p3_pop_age7 <- clean_3a |>
  dplyr::filter(age_raw %in% elder_ages7, metric_name %in% c("Number", "Rate")) |>
  dplyr::select(location_name, location_std, year, sex = sex_name, age_raw, cause_short, measure_std, metric = metric_name, val) |>
  tidyr::pivot_wider(names_from = metric, values_from = val) |>
  dplyr::filter(!is.na(Number), !is.na(Rate), Rate > 0) |>
  dplyr::mutate(pop_est = (Number / Rate) * 1e5) |>
  dplyr::group_by(location_name, location_std, year, sex, age_raw) |>
  dplyr::summarise(population = stats::median(pop_est, na.rm = TRUE), .groups = "drop")

target_causes_p3 <- c("All causes", "Direct CKD", "Attributable CVD", "IHD", "Stroke", "PAD")

# All-age global 2023 counts & Age-standardized rate with UI
p3_allage_num <- clean_3a |>
  dplyr::filter(location_name == "Global", year == 2023, age_raw == "All ages", metric_name == "Number",
                measure_std %in% c("Deaths", "DALYs"), cause_short %in% target_causes_p3) |>
  dplyr::select(cause_short, sex = sex_name, measure_std, total_cases = val, total_cases_lower = lower, total_cases_upper = upper)

p3_allage_asr <- clean_3a |>
  dplyr::filter(location_name == "Global", year == 2023, age_raw == "Age-standardized", metric_name == "Rate",
                measure_std %in% c("Deaths", "DALYs"), cause_short %in% target_causes_p3) |>
  dplyr::select(cause_short, sex = sex_name, measure_std, asr_val = val, asr_lower = lower, asr_upper = upper)

p3_allage_ui <- p3_allage_num |>
  dplyr::left_join(p3_allage_asr, by = c("cause_short", "sex", "measure_std")) |>
  dplyr::mutate(age_scope = "All ages")

# 65+ global 2023 counts & Segi-Doll truncated ASR with UI
p3_65_5age <- clean_3a |>
  dplyr::filter(location_name == "Global", year == 2023, age_raw %in% elder_ages7, metric_name == "Number",
                measure_std %in% c("Deaths", "DALYs"), cause_short %in% target_causes_p3) |>
  dplyr::left_join(p3_pop_age7, by = c("location_name", "location_std", "year", "sex_name" = "sex", "age_raw")) |>
  dplyr::mutate(age_group = dplyr::if_else(age_raw %in% c("85-89", "90-94", "95+"), "85+", age_raw)) |>
  dplyr::group_by(cause_short, sex = sex_name, age_group, measure_std) |>
  dplyr::summarise(
    cases_val = sum(val, na.rm = TRUE),
    cases_lower = sum(lower, na.rm = TRUE),
    cases_upper = sum(upper, na.rm = TRUE),
    population = sum(population, na.rm = TRUE),
    .groups = "drop"
  )

p3_65_ui <- calc_asr_with_ui(p3_65_5age, c("cause_short", "sex", "measure_std")) |>
  dplyr::mutate(age_scope = "65+ (Truncated)") |>
  dplyr::select(cause_short, sex, measure_std, total_cases, total_cases_lower, total_cases_upper, asr_val, asr_lower, asr_upper, age_scope)

p3_t1_ui <- dplyr::bind_rows(p3_allage_ui, p3_65_ui)
readr::write_csv(p3_t1_ui, file.path(p3_tbl, "Table1_Global_KidneyDysfunction_CKM_2023_with_95UI.csv"))
cat("\n--- Proposal 3 Global 2023 Both-sex Table 1 (with 95% UI) ---\n")
print(as.data.frame(p3_t1_ui |> dplyr::filter(sex == "Both", measure_std == "Deaths") |>
        dplyr::select(age_scope, cause_short, total_cases, total_cases_lower, total_cases_upper, asr_val, asr_lower, asr_upper)))
print(as.data.frame(p3_t1_ui |> dplyr::filter(sex == "Both", measure_std == "DALYs") |>
        dplyr::select(age_scope, cause_short, total_cases, total_cases_lower, total_cases_upper, asr_val, asr_lower, asr_upper)))

# Proposal 3 HDI-tier 65+ & All-age Medians (IQR)
p3_ctry <- readr::read_csv(file.path(p3_tbl, "Table_Country_204_CKM_HDI_UHC_2023.csv"), show_col_types = FALSE) |>
  dplyr::filter(!is.na(hdi_group))

p3_hdi_med <- p3_ctry |>
  dplyr::group_by(hdi_group) |>
  dplyr::summarise(
    n_countries = dplyr::n(),
    median_65plus_All_ASMR = stats::median(`asr_65plus_All causes_Deaths`, na.rm = TRUE),
    iqr_65plus_All_Q25 = stats::quantile(`asr_65plus_All causes_Deaths`, 0.25, na.rm = TRUE),
    iqr_65plus_All_Q75 = stats::quantile(`asr_65plus_All causes_Deaths`, 0.75, na.rm = TRUE),
    median_65plus_CVD_ASMR = stats::median(`asr_65plus_Attributable CVD_Deaths`, na.rm = TRUE),
    iqr_65plus_CVD_Q25 = stats::quantile(`asr_65plus_Attributable CVD_Deaths`, 0.25, na.rm = TRUE),
    iqr_65plus_CVD_Q75 = stats::quantile(`asr_65plus_Attributable CVD_Deaths`, 0.75, na.rm = TRUE),
    median_65plus_CKD_ASMR = stats::median(`asr_65plus_Direct CKD_Deaths`, na.rm = TRUE),
    iqr_65plus_CKD_Q25 = stats::quantile(`asr_65plus_Direct CKD_Deaths`, 0.25, na.rm = TRUE),
    iqr_65plus_CKD_Q75 = stats::quantile(`asr_65plus_Direct CKD_Deaths`, 0.75, na.rm = TRUE),
    mean_AllAge_All_ASMR = mean(`AllAge_ASR_All causes_Deaths`, na.rm = TRUE),
    median_AllAge_All_ASMR = stats::median(`AllAge_ASR_All causes_Deaths`, na.rm = TRUE),
    iqr_AllAge_All_Q25 = stats::quantile(`AllAge_ASR_All causes_Deaths`, 0.25, na.rm = TRUE),
    iqr_AllAge_All_Q75 = stats::quantile(`AllAge_ASR_All causes_Deaths`, 0.75, na.rm = TRUE),
    .groups = "drop"
  )
readr::write_csv(p3_hdi_med, file.path(p3_tbl, "TableS9_HDI_Tier_65plus_Median_IQR_CKM.csv"))
cat("\n--- Proposal 3 HDI Tier 65+ & All-Age Medians (IQR) ---\n")
print(as.data.frame(p3_hdi_med))

# Proposal 3 ARIMA diagnosis (Global Both 65+ Deaths: All causes, Attributable CVD, Direct CKD)
p3_hist <- clean_3a |>
  dplyr::filter(location_name == "Global", sex_name == "Both", age_raw %in% elder_ages7,
                metric_name == "Number", measure_std == "Deaths",
                cause_short %in% c("All causes", "Attributable CVD", "Direct CKD")) |>
  dplyr::group_by(cause_short, year) |>
  dplyr::summarise(y = sum(val, na.rm = TRUE), .groups = "drop")

p3_arima_diag <- diag_arima_and_constrained(p3_hist, "cause_short")
readr::write_csv(p3_arima_diag, file.path(p3_tbl, "TableS10_ARIMA_Constrained_Sensitivity_CKM.csv"))
cat("\n--- Proposal 3 ARIMA Unconstrained vs Constrained d=1 vs GAM ---\n")
print(as.data.frame(p3_arima_diag))

message("\n[DONE] All revision statistical checks completed cleanly.")
