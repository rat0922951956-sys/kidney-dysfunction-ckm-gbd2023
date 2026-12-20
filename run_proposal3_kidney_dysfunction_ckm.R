# ==============================================================================
# run_proposal3_kidney_dysfunction_ckm.R
# 方案三：心-肾-代谢（CKM）全口径——Kidney dysfunction 归因 CKD + CVD 联合负担及 2050 预测
# 自动合并去重：
#   - 3A: GBD2023_增补_20261217_02/gbd2023_kidney_dysfunction_attr.csv + 5 个 source_IHME_2023 新包
#   - 外源库: WHO UHC (who_uhc_index.csv) + UNDP HDI + UN WPP 2024
# ==============================================================================

# 1. 加载共用引擎 --------------------------------------------------------------
shared_dir <- if (dir.exists("shared_R")) "shared_R" else file.path("..", "shared_R")
source(file.path(shared_dir, "00_setup_and_utils.R"), encoding = "UTF-8")
source(file.path(shared_dir, "01_das_gupta_decomposition.R"), encoding = "UTF-8")
source(file.path(shared_dir, "02_multi_model_forecast_2050.R"), encoding = "UTF-8")

load_required_packages()

# 2. 路径配置与输出目录 --------------------------------------------------------
data_dir        <- "data"
shared_data_dir <- "shared_data"
output_dir      <- "outputs"
fig_dir         <- file.path(output_dir, "figures")
tbl_dir         <- file.path(output_dir, "tables")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(tbl_dir, showWarnings = FALSE, recursive = TRUE)

save_pub_plot <- function(plot_obj, stem, width = 12, height = 8) {
  ggplot2::ggsave(file.path(fig_dir, paste0(stem, ".pdf")), plot_obj, width = width, height = height)
  ggplot2::ggsave(file.path(fig_dir, paste0(stem, ".png")), plot_obj, width = width, height = height, dpi = 300)
}

# 3. 辅助映射 ------------------------------------------------------------------
who_raw_names <- c(
  "African Region", "Eastern Mediterranean Region", "European Region",
  "Region of the Americas", "South-East Asia Region", "Western Pacific Region"
)
gbd21_names <- c(
  "Andean Latin America", "Australasia", "Caribbean", "Central Asia", "Central Europe",
  "Central Latin America", "Central Sub-Saharan Africa", "East Asia", "Eastern Europe",
  "Eastern Sub-Saharan Africa", "High-income Asia Pacific", "High-income North America",
  "North Africa and Middle East", "Oceania", "South Asia", "Southeast Asia",
  "Southern Latin America", "Southern Sub-Saharan Africa", "Tropical Latin America",
  "Western Europe", "Western Sub-Saharan Africa"
)

standardize_who_region <- function(x) {
  dplyr::case_when(
    x == "African Region"               ~ "WHO Africa",
    x == "Region of the Americas"       ~ "WHO Americas",
    x == "Eastern Mediterranean Region" ~ "WHO Eastern Mediterranean",
    x == "European Region"              ~ "WHO Europe",
    x == "South-East Asia Region"       ~ "WHO South-East Asia",
    x == "Western Pacific Region"       ~ "WHO Western Pacific",
    TRUE ~ x
  )
}

short_ckm_cause <- function(x) {
  dplyr::case_when(
    x == "All causes" ~ "All causes",
    x == "Chronic kidney disease" ~ "Direct CKD",
    x == "Cardiovascular diseases" ~ "Attributable CVD",
    x == "Ischemic heart disease" ~ "IHD",
    x == "Stroke" ~ "Stroke",
    x == "Lower extremity peripheral arterial disease" ~ "PAD",
    x == "Gout" ~ "Gout",
    x == "Chronic kidney disease due to diabetes mellitus type 2" ~ "T2DM CKD",
    x == "Chronic kidney disease due to diabetes mellitus type 1" ~ "T1DM CKD",
    x == "Chronic kidney disease due to hypertension" ~ "HTN CKD",
    x == "Chronic kidney disease due to glomerulonephritis" ~ "GN CKD",
    x == "Chronic kidney disease due to other and unspecified causes" ~ "Other CKD",
    TRUE ~ x
  )
}

# 4. 读取并严格合并去重 GBD 2023 (3A) 与外源底表 -------------------------------
ihme_cols_3a <- c("location_name", "sex_name", "age_name", "cause_name", "rei_name",
                  "measure_name", "metric_name", "year", "val", "upper", "lower")

files_3a <- c(
  file.path(data_dir, "GBD2023_增补_20261217_02", "gbd2023_kidney_dysfunction_attr.csv"),
  file.path(data_dir, "source_IHME_2023", "IHME-GBD_2023_DATA-cc226522-1.csv"),
  file.path(data_dir, "source_IHME_2023", "IHME-GBD_2023_DATA-657d0790-1.csv"),
  file.path(data_dir, "source_IHME_2023", "IHME-GBD_2023_DATA-daea95f8-1.csv"),
  file.path(data_dir, "source_IHME_2023", "IHME-GBD_2023_DATA-1bd6796a-1.csv"),
  file.path(data_dir, "source_IHME_2023", "IHME-GBD_2023_DATA-d981b331-1.csv")
)
stopifnot(all(file.exists(files_3a)))

message("[合并去重] 读取 3A 共 ", length(files_3a), " 个数据文件...")
raw_3a <- data.table::rbindlist(
  lapply(files_3a, function(f) data.table::fread(f, select = ihme_cols_3a)),
  use.names = TRUE
)
raw_3a <- unique(raw_3a, by = c("location_name", "year", "sex_name", "age_name",
                                "cause_name", "measure_name", "metric_name")) |>
  tibble::as_tibble()
message("[3A 去重完成] 总行数: ", nrow(raw_3a), " | 地点数: ", dplyr::n_distinct(raw_3a$location_name))

uhc_df <- data.table::fread(file.path(shared_data_dir, "who_uhc_index.csv")) |> tibble::as_tibble()
hdi_df <- data.table::fread(file.path(shared_data_dir, "undp_hdi_latest.csv")) |> tibble::as_tibble()
un_pop <- data.table::fread(file.path(shared_data_dir, "un_wpp2024_pop_65plus.csv")) |> tibble::as_tibble()

un_iso_map <- un_pop |>
  dplyr::filter(!is.na(iso3), iso3 != "") |>
  dplyr::distinct(location, iso3)

extra_iso_map <- tibble::tibble(
  location = c(
    "Democratic People's Republic of Korea",
    "Micronesia (Federated States of)",
    "Palestine",
    "Taiwan"
  ),
  iso3 = c("PRK", "FSM", "PSE", "TWN")
)
gbd_iso_lookup <- dplyr::bind_rows(un_iso_map, extra_iso_map) |>
  dplyr::distinct(location, .keep_all = TRUE)

# 5. 清洗 3A：分离 65+ 老年 7 组（还原人口并合并 85+）与 全年龄/官方标化率 -------
clean_3a_base <- raw_3a |>
  dplyr::mutate(
    measure_std = dplyr::recode(
      measure_name,
      "DALYs (Disability-Adjusted Life Years)" = "DALYs",
      "YLDs (Years Lived with Disability)"     = "YLDs",
      "YLLs (Years of Life Lost)"              = "YLLs",
      "Deaths" = "Deaths"
    ),
    age_raw = stringr::str_remove(age_name, " years$"),
    region_type = dplyr::case_when(
      location_name == "Global" ~ "Global",
      location_name %in% who_raw_names ~ "WHO region",
      location_name %in% gbd21_names ~ "GBD region",
      TRUE ~ "Country"
    ),
    location_std = standardize_who_region(location_name),
    cause_short  = short_ckm_cause(cause_name)
  ) |>
  dplyr::left_join(gbd_iso_lookup, by = c("location_name" = "location")) |>
  dplyr::mutate(iso3 = dplyr::if_else(region_type == "Country", iso3, NA_character_))

missing_iso_c <- clean_3a_base |>
  dplyr::filter(region_type == "Country", is.na(iso3)) |>
  dplyr::distinct(location_name)
if (nrow(missing_iso_c) > 0) {
  stop("存在未匹配 ISO3 的 GBD 国家：", paste(missing_iso_c$location_name, collapse = ", "))
}

# 5.1 导出全年龄与官方 Age-standardized 口径表
allage_std_df <- clean_3a_base |>
  dplyr::filter(age_raw %in% c("All ages", "Age-standardized"),
                metric_name %in% c("Number", "Rate", "Percent")) |>
  dplyr::select(location_name, location_std, region_type, iso3, year, sex = sex_name,
                age_raw, cause_name, cause_short, measure_std, metric_name, val)

# 5.2 65+ 老年 7 组：仅提取 Number 与 Rate，用 All causes (或 CKD) 精确还原官方隐含人口
elder_ages7 <- c("65-69", "70-74", "75-79", "80-84", "85-89", "90-94", "95+")

elder_wide <- clean_3a_base |>
  dplyr::filter(age_raw %in% elder_ages7, metric_name %in% c("Number", "Rate")) |>
  dplyr::select(location_name, location_std, region_type, iso3, year, sex = sex_name,
                age_raw, cause_name, cause_short, measure_std, metric = metric_name, val) |>
  tidyr::pivot_wider(names_from = metric, values_from = val)

gbd_pop_age7 <- elder_wide |>
  dplyr::filter(!is.na(Number), !is.na(Rate), Rate > 0) |>
  dplyr::mutate(pop_est = (Number / Rate) * 1e5) |>
  dplyr::group_by(location_name, location_std, year, sex, age_raw) |>
  dplyr::summarise(population = stats::median(pop_est, na.rm = TRUE), .groups = "drop")

if (anyNA(gbd_pop_age7$population)) stop("GBD 3A 隐含人口还原出现 NA。")

gbd3a_5age <- elder_wide |>
  dplyr::left_join(gbd_pop_age7, by = c("location_name", "location_std", "year", "sex", "age_raw")) |>
  dplyr::mutate(age_group = dplyr::if_else(age_raw %in% c("85-89", "90-94", "95+"), "85+", age_raw)) |>
  dplyr::group_by(location_name, location_std, region_type, iso3, year, sex, age_group, cause_name, cause_short, measure_std) |>
  dplyr::summarise(
    cases      = sum(Number, na.rm = TRUE),
    population = sum(population, na.rm = TRUE),
    .groups    = "drop"
  ) |>
  dplyr::mutate(crude_rate = (cases / population) * 1e5)

asr_3a <- gbd3a_5age |>
  calc_truncated_asr(
    group_cols = c("location_name", "location_std", "region_type", "iso3", "year", "sex", "cause_name", "cause_short", "measure_std"),
    weights_df = get_segi_doll_weights_65plus(),
    rate_col   = NULL,
    cases_col  = "cases",
    pop_col    = "population"
  )

# ==============================================================================
# 6. Table 1（Global 2023 全口径：All-age / ASR / 65+）& Fig 1（冰山结构）
# ==============================================================================
t1_65 <- asr_3a |>
  dplyr::filter(region_type == "Global", year == 2023, measure_std %in% c("Deaths", "DALYs")) |>
  dplyr::mutate(age_scope = "65+ (Truncated)") |>
  dplyr::select(age_scope, cause_name, cause_short, sex, measure_std, cases = total_cases, rate = asr_65plus)

t1_all <- allage_std_df |>
  dplyr::filter(region_type == "Global", year == 2023, measure_std %in% c("Deaths", "DALYs"),
                age_raw == "All ages", metric_name == "Number") |>
  dplyr::mutate(age_scope = "All ages (Number)") |>
  dplyr::select(age_scope, cause_name, cause_short, sex, measure_std, cases = val) |>
  dplyr::left_join(
    allage_std_df |>
      dplyr::filter(region_type == "Global", year == 2023, measure_std %in% c("Deaths", "DALYs"),
                    age_raw == "Age-standardized", metric_name == "Rate") |>
      dplyr::select(cause_name, sex, measure_std, rate = val),
    by = c("cause_name", "sex", "measure_std")
  )

table1_ckm <- dplyr::bind_rows(t1_65, t1_all) |>
  tidyr::pivot_wider(names_from = c(measure_std, sex), values_from = c(cases, rate))
readr::write_csv(table1_ckm, file.path(tbl_dir, "Table1_Global_KidneyDysfunction_CKM_2023.csv"))

# Fig 1A: 1990-2023 全球 65+ 肾功能受损归因死亡冰山堆叠面积图（Direct CKD vs IHD vs Stroke vs PAD）
p1a_df <- asr_3a |>
  dplyr::filter(region_type == "Global", sex == "Both", measure_std == "Deaths",
                cause_short %in% c("Direct CKD", "IHD", "Stroke", "PAD")) |>
  dplyr::mutate(cause_short = factor(cause_short, levels = c("IHD", "Stroke", "PAD", "Direct CKD")))

p1a <- ggplot2::ggplot(p1a_df, ggplot2::aes(x = year, y = total_cases / 1e6, fill = cause_short)) +
  ggplot2::geom_area(alpha = 0.88, color = "white", linewidth = 0.25) +
  ggplot2::scale_fill_manual(values = c("IHD" = "#D62728", "Stroke" = "#FF7F0E", "PAD" = "#8C564B", "Direct CKD" = "#1F77B4")) +
  ggplot2::labs(x = "Year", y = "Attributable deaths (millions, 65+)", fill = "Outcome",
                title = "A. The global kidney dysfunction iceberg among older adults (1990-2023)") +
  theme_pub_kidney()

# Fig 1B: 2023 年全球 65-69 至 85+ 分性别归因死亡率及 CVD 占比变化
p1b_df <- gbd3a_5age |>
  dplyr::filter(region_type == "Global", year == 2023, sex != "Both", measure_std == "Deaths",
                cause_short %in% c("All causes", "Direct CKD", "Attributable CVD")) |>
  dplyr::select(sex, age_group, cause_short, cases, crude_rate) |>
  tidyr::pivot_wider(names_from = cause_short, values_from = c(cases, crude_rate)) |>
  dplyr::mutate(
    age_group = factor(age_group, levels = c("65-69", "70-74", "75-79", "80-84", "85+")),
    cvd_share_pct = (`cases_Attributable CVD` / `cases_All causes`) * 100
  )

p1b_rate <- ggplot2::ggplot(p1b_df, ggplot2::aes(x = age_group, y = `crude_rate_All causes`, color = sex, group = sex)) +
  ggplot2::geom_line(linewidth = 1.1) + ggplot2::geom_point(size = 2.4) +
  ggplot2::scale_color_manual(values = c("Male" = "#2B6CB0", "Female" = "#E53E3E")) +
  ggplot2::labs(x = "Age group (years)", y = "All-cause KD-attributable mortality (/100k)", color = "Sex",
                title = "B1. Total attributable mortality rate by age & sex (2023)") +
  theme_pub_kidney()

p1b_share <- ggplot2::ggplot(p1b_df, ggplot2::aes(x = age_group, y = cvd_share_pct, fill = sex)) +
  ggplot2::geom_col(position = "dodge", width = 0.66, alpha = 0.9) +
  ggplot2::scale_fill_manual(values = c("Male" = "#2B6CB0", "Female" = "#E53E3E")) +
  ggplot2::coord_cartesian(ylim = c(0, 85)) +
  ggplot2::labs(x = "Age group (years)", y = "CVD share of KD deaths (%)", fill = "Sex",
                title = "B2. Cardiovascular share of KD-attributable deaths (2023)") +
  theme_pub_kidney()

fig1 <- p1a / (p1b_rate | p1b_share) + patchwork::plot_layout(heights = c(1.05, 1))
save_pub_plot(fig1, "Fig1_CKM_Iceberg_Structure_2023", width = 13.5, height = 9.5)

# ==============================================================================
# 7. Fig 2（27 区域冰山对比）& Table_Regional_27_CKM_2023.csv
# ==============================================================================
reg27_ckm <- asr_3a |>
  dplyr::filter(region_type %in% c("WHO region", "GBD region"), year == 2023,
                sex == "Both", measure_std %in% c("Deaths", "DALYs"),
                cause_short %in% c("All causes", "Direct CKD", "Attributable CVD", "IHD", "Stroke", "PAD"))

reg27_wide <- reg27_ckm |>
  dplyr::select(region_type, location_std, cause_short, measure_std, total_cases, asr_65plus) |>
  tidyr::pivot_wider(names_from = c(cause_short, measure_std), values_from = c(total_cases, asr_65plus)) |>
  dplyr::mutate(
    CVD_share_deaths_pct = (`total_cases_Attributable CVD_Deaths` / `total_cases_All causes_Deaths`) * 100,
    CVD_to_CKD_deaths_ratio = `asr_65plus_Attributable CVD_Deaths` / `asr_65plus_Direct CKD_Deaths`
  )
readr::write_csv(reg27_wide, file.path(tbl_dir, "Table_Regional_27_CKM_2023.csv"))

reg_order <- reg27_wide |>
  dplyr::arrange(`asr_65plus_All causes_Deaths`) |>
  dplyr::pull(location_std)

p2a_df <- reg27_wide |>
  dplyr::mutate(location_std = factor(location_std, levels = reg_order))
p2a <- ggplot2::ggplot(p2a_df) +
  ggplot2::geom_col(ggplot2::aes(x = location_std, y = -`asr_65plus_All causes_Deaths`, fill = "ASMR (Deaths)"), width = 0.7) +
  ggplot2::geom_col(ggplot2::aes(x = location_std, y = `asr_65plus_All causes_DALYs` / 10, fill = "ASDR ÷ 10 (DALYs)"), width = 0.7) +
  ggplot2::geom_hline(yintercept = 0, color = "black", linewidth = 0.4) +
  ggplot2::coord_flip() +
  ggplot2::facet_grid(region_type ~ ., scales = "free_y", space = "free_y") +
  ggplot2::scale_y_continuous(labels = function(x) abs(x)) +
  ggplot2::scale_fill_manual(values = c("ASMR (Deaths)" = "#D62728", "ASDR ÷ 10 (DALYs)" = "#2B6CB0")) +
  ggplot2::labs(x = NULL, y = "Left: Total ASMR (/100k) | Right: Total ASDR ÷ 10 (/100k)", fill = NULL,
                title = "A. Regional total kidney-dysfunction attributable burden (65+, 2023)") +
  theme_pub_kidney()

p2b_df <- reg27_ckm |>
  dplyr::filter(measure_std == "Deaths", cause_short %in% c("Direct CKD", "IHD", "Stroke", "PAD")) |>
  dplyr::group_by(region_type, location_std) |>
  dplyr::mutate(pct = (total_cases / sum(total_cases)) * 100) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    location_std = factor(location_std, levels = reg_order),
    cause_short  = factor(cause_short, levels = c("IHD", "Stroke", "PAD", "Direct CKD"))
  )

p2b <- ggplot2::ggplot(p2b_df, ggplot2::aes(x = location_std, y = pct, fill = cause_short)) +
  ggplot2::geom_col(width = 0.72) +
  ggplot2::coord_flip() +
  ggplot2::facet_grid(region_type ~ ., scales = "free_y", space = "free_y") +
  ggplot2::scale_fill_manual(values = c("IHD" = "#D62728", "Stroke" = "#FF7F0E", "PAD" = "#8C564B", "Direct CKD" = "#1F77B4")) +
  ggplot2::labs(x = NULL, y = "Composition of KD-attributable deaths (%)", fill = "Outcome",
                title = "B. Direct CKD vs. Cardiovascular share across regions (2023)") +
  theme_pub_kidney() +
  ggplot2::theme(axis.text.y = ggplot2::element_blank())

fig2 <- (p2a | p2b) + patchwork::plot_layout(widths = c(1.2, 1))
save_pub_plot(fig2, "Fig2_Regional_CKM_Iceberg_2023", width = 14.5, height = 10)

# ==============================================================================
# 8. Fig 3（204 国三联地图）& Fig 4（HDI + WHO UHC 公平性）
# ==============================================================================
c204_65 <- asr_3a |>
  dplyr::filter(region_type == "Country", year == 2023, sex == "Both",
                measure_std %in% c("Deaths", "DALYs"),
                cause_short %in% c("All causes", "Direct CKD", "Attributable CVD")) |>
  dplyr::select(location_name, iso3, cause_short, measure_std, total_cases, asr_65plus) |>
  tidyr::pivot_wider(names_from = c(cause_short, measure_std), values_from = c(total_cases, asr_65plus)) |>
  dplyr::mutate(
    CVD_share_deaths_pct = (`total_cases_Attributable CVD_Deaths` / `total_cases_All causes_Deaths`) * 100,
    CVD_to_CKD_ratio     = `asr_65plus_Attributable CVD_Deaths` / `asr_65plus_Direct CKD_Deaths`
  )

c204_allage_asr <- allage_std_df |>
  dplyr::filter(region_type == "Country", year == 2023, sex == "Both",
                age_raw == "Age-standardized", metric_name == "Rate",
                cause_short %in% c("All causes", "Direct CKD", "Attributable CVD", "IHD", "Stroke", "PAD")) |>
  dplyr::select(iso3, cause_short, measure_std, val) |>
  tidyr::pivot_wider(names_from = c(cause_short, measure_std), values_from = val, names_prefix = "AllAge_ASR_")

country_204_ckm <- c204_65 |>
  dplyr::left_join(c204_allage_asr, by = "iso3") |>
  dplyr::left_join(hdi_df |> dplyr::select(iso3, hdi, hdi_group), by = "iso3") |>
  dplyr::left_join(uhc_df |> dplyr::select(iso3, uhc_sci), by = "iso3")

readr::write_csv(country_204_ckm, file.path(tbl_dir, "Table_Country_204_CKM_HDI_UHC_2023.csv"))

world_sf <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf") |>
  dplyr::filter(continent != "Antarctica") |>
  dplyr::mutate(iso3_clean = dplyr::case_when(
    !is.na(iso_a3) & iso_a3 != "-99" ~ iso_a3,
    !is.na(adm0_a3) & adm0_a3 != "-99" ~ adm0_a3,
    TRUE ~ NA_character_
  ))
map_p3 <- world_sf |> dplyr::left_join(country_204_ckm, by = c("iso3_clean" = "iso3"))

m3a <- ggplot2::ggplot(map_p3) +
  ggplot2::geom_sf(ggplot2::aes(fill = `asr_65plus_All causes_Deaths`), color = "grey45", linewidth = 0.1) +
  viridis::scale_fill_viridis(option = "C", na.value = "grey90", name = "ASMR (/100k)") +
  ggplot2::coord_sf(expand = FALSE) + ggplot2::labs(title = "A. Total KD-attributable ASMR (65+, 2023)") +
  ggplot2::theme_void(base_size = 10) + ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", hjust = 0.5), legend.position = "bottom")

m3b <- ggplot2::ggplot(map_p3) +
  ggplot2::geom_sf(ggplot2::aes(fill = `asr_65plus_All causes_DALYs`), color = "grey45", linewidth = 0.1) +
  viridis::scale_fill_viridis(option = "D", na.value = "grey90", name = "ASDR (/100k)", labels = scales::label_comma()) +
  ggplot2::coord_sf(expand = FALSE) + ggplot2::labs(title = "B. Total KD-attributable ASDR (65+, 2023)") +
  ggplot2::theme_void(base_size = 10) + ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", hjust = 0.5), legend.position = "bottom")

m3c <- ggplot2::ggplot(map_p3) +
  ggplot2::geom_sf(ggplot2::aes(fill = CVD_to_CKD_ratio), color = "grey45", linewidth = 0.1) +
  viridis::scale_fill_viridis(
    option = "B", na.value = "grey90", name = "CVD / CKD ratio (log scale)",
    trans = "log10", breaks = c(0.5, 1, 2, 5, 10, 30)
  ) +
  ggplot2::coord_sf(expand = FALSE) + ggplot2::labs(title = "C. Attributable CVD-to-CKD mortality ratio (65+, 2023)") +
  ggplot2::theme_void(base_size = 10) + ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", hjust = 0.5), legend.position = "bottom", legend.key.width = grid::unit(1.4, "cm"))

fig3 <- m3a / m3b / m3c
save_pub_plot(fig3, "Fig3_Global_Maps_204_Countries_CKM_2023", width = 10.5, height = 13.5)

# Fig 4: HDI 分层下 4 类结局标化率比较 + HDI/WHO UHC 三联 LOESS
c_hdi <- country_204_ckm |> dplyr::filter(!is.na(hdi), !is.na(hdi_group)) |>
  dplyr::mutate(hdi_group = factor(hdi_group, levels = c("Low", "Medium", "High", "Very high")))

p4a_long <- c_hdi |>
  dplyr::select(iso3, hdi_group,
                `Direct CKD` = `AllAge_ASR_Direct CKD_Deaths`,
                IHD = AllAge_ASR_IHD_Deaths,
                Stroke = AllAge_ASR_Stroke_Deaths,
                PAD = AllAge_ASR_PAD_Deaths) |>
  tidyr::pivot_longer(cols = c("Direct CKD", "IHD", "Stroke", "PAD"), names_to = "outcome", values_to = "asr") |>
  dplyr::group_by(hdi_group, outcome) |>
  dplyr::summarise(mean_asr = mean(asr, na.rm = TRUE), .groups = "drop") |>
  dplyr::mutate(outcome = factor(outcome, levels = c("IHD", "Stroke", "PAD", "Direct CKD")))

p4a <- ggplot2::ggplot(p4a_long, ggplot2::aes(x = hdi_group, y = mean_asr, fill = outcome)) +
  ggplot2::geom_col(width = 0.62) +
  ggplot2::scale_fill_manual(values = c("IHD" = "#D62728", "Stroke" = "#FF7F0E", "PAD" = "#8C564B", "Direct CKD" = "#1F77B4")) +
  ggplot2::labs(x = "HDI Tier", y = "Mean country ASMR (/100,000, All-age ASR)", fill = "Outcome",
                title = "A. Mean national KD-attributable ASMR composition across HDI tiers (2023)") +
  theme_pub_kidney()

c_uhc <- c_hdi |> dplyr::filter(!is.na(uhc_sci))

p4b1 <- plot_hdi_loess(c_hdi, "hdi", "asr_65plus_All causes_Deaths", "hdi_group",
                       y_lab = "Total KD-attributable ASMR (65+)", title = "B1. Total ASMR vs. HDI")
p4b2 <- plot_hdi_loess(c_hdi, "hdi", "CVD_to_CKD_ratio", "hdi_group",
                       y_lab = "Attributable CVD / CKD ratio", title = "B2. CVD-to-CKD Ratio vs. HDI")
p4b3 <- plot_hdi_loess(c_uhc, "uhc_sci", "asr_65plus_All causes_Deaths", "hdi_group",
                       x_lab = "WHO UHC Service Coverage Index (2023)",
                       y_lab = "Total KD-attributable ASMR (65+)", title = "B3. Total ASMR vs. WHO UHC Index")

p4b <- (p4b1 | p4b2 | p4b3) + patchwork::plot_layout(guides = "collect") & ggplot2::theme(legend.position = "bottom")
fig4 <- p4a / p4b + patchwork::plot_layout(heights = c(0.85, 1.15))
save_pub_plot(fig4, "Fig4_HDI_and_WHO_UHC_Disparities_2023", width = 14.5, height = 10)

cor_p3 <- list(
  asmr_hdi  = stats::cor.test(c_hdi$hdi,     c_hdi[["asr_65plus_All causes_Deaths"]], method = "spearman", exact = FALSE),
  ratio_hdi = stats::cor.test(c_hdi$hdi,     c_hdi$CVD_to_CKD_ratio, method = "spearman", exact = FALSE),
  asmr_uhc  = stats::cor.test(c_uhc$uhc_sci, c_uhc[["asr_65plus_All causes_Deaths"]], method = "spearman", exact = FALSE)
)

# ==============================================================================
# 9. Fig 5（1990-2023 趋势与 Das Gupta 分解）& 表格输出
# ==============================================================================
trend_locs <- c("Global", "WHO Africa", "WHO Americas", "WHO Eastern Mediterranean",
                "WHO Europe", "WHO South-East Asia", "WHO Western Pacific",
                "China", "India", "United States of America")

apc_2000 <- asr_3a |>
  dplyr::filter(location_std %in% trend_locs, year >= 2000,
                measure_std %in% c("Deaths", "DALYs"),
                cause_short %in% c("All causes", "Direct CKD", "Attributable CVD", "IHD", "Stroke", "PAD")) |>
  calc_apc_loglinear(group_cols = c("location_std", "sex", "cause_short", "measure_std"),
                     year_col = "year", value_col = "asr_65plus")

pct_2000 <- asr_3a |>
  dplyr::filter(location_std %in% trend_locs, year %in% c(2000, 2023),
                measure_std %in% c("Deaths", "DALYs"),
                cause_short %in% c("All causes", "Direct CKD", "Attributable CVD", "IHD", "Stroke", "PAD")) |>
  dplyr::select(location_std, sex, cause_short, measure_std, year, total_cases, asr_65plus) |>
  tidyr::pivot_wider(names_from = year, values_from = c(total_cases, asr_65plus)) |>
  dplyr::mutate(cases_pct_change_2000_2023 = ((total_cases_2023 - total_cases_2000) / total_cases_2000) * 100)

apc_out <- apc_2000 |> dplyr::left_join(pct_2000, by = c("location_std", "sex", "cause_short", "measure_std"))
readr::write_csv(apc_out, file.path(tbl_dir, "Table_APC_2000_2023_CKM.csv"))

decomp_res <- gbd3a_5age |>
  dplyr::filter(location_std %in% trend_locs, measure_std %in% c("Deaths", "DALYs"),
                cause_short %in% c("All causes", "Direct CKD", "Attributable CVD")) |>
  run_das_gupta_decomposition(
    group_cols = c("location_std", "sex", "cause_short", "measure_std"),
    t1 = 2000, t2 = 2023,
    year_col = "year", age_col = "age_group", cases_col = "cases", pop_col = "population"
  )
stopifnot(max(abs(decomp_res$residual_error)) < 1e-6)
readr::write_csv(decomp_res, file.path(tbl_dir, "Table_DasGupta_Decomposition_CKM_2000_2023.csv"))

p5a_df <- asr_3a |>
  dplyr::filter(region_type == "Global", sex == "Both", measure_std == "Deaths",
                cause_short %in% c("All causes", "Direct CKD", "Attributable CVD"))
sc5 <- max(p5a_df$total_cases) / max(p5a_df$asr_65plus)
p5a <- ggplot2::ggplot(p5a_df, ggplot2::aes(x = year, color = cause_short)) +
  ggplot2::geom_col(data = p5a_df |> dplyr::filter(cause_short != "All causes"),
                    ggplot2::aes(y = total_cases / 1e6, fill = cause_short), position = "stack", alpha = 0.35, color = NA, width = 0.7) +
  ggplot2::geom_line(ggplot2::aes(y = (asr_65plus * sc5) / 1e6), linewidth = 1.1) +
  ggplot2::scale_y_continuous(
    name = "Deaths count (millions, Stacked bars)",
    sec.axis = ggplot2::sec_axis(~ . * 1e6 / sc5, name = "Truncated ASMR (/100,000, Lines)")
  ) +
  ggplot2::scale_color_manual(values = c("All causes" = "#1A202C", "Attributable CVD" = "#D62728", "Direct CKD" = "#1F77B4")) +
  ggplot2::scale_fill_manual(values = c("Attributable CVD" = "#D62728", "Direct CKD" = "#1F77B4")) +
  ggplot2::labs(x = "Year", color = "ASMR (Line)", fill = "Count (Bar)",
                title = "A. Global 65+ KD-attributable deaths: Direct CKD vs. Attributable CVD (1990-2023)") +
  theme_pub_kidney()

p5b_df <- apc_2000 |>
  dplyr::filter(location_std %in% c("Global", "WHO Africa", "WHO Americas", "WHO Eastern Mediterranean",
                                    "WHO Europe", "WHO South-East Asia", "WHO Western Pacific"),
                sex == "Both", measure_std == "Deaths",
                cause_short %in% c("All causes", "Direct CKD", "Attributable CVD"))
p5b <- ggplot2::ggplot(p5b_df, ggplot2::aes(x = stats::reorder(location_std, APC), y = APC, fill = cause_short)) +
  ggplot2::geom_col(position = "dodge", width = 0.7) +
  ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
  ggplot2::coord_flip() +
  ggplot2::scale_fill_manual(values = c("All causes" = "#4A5568", "Attributable CVD" = "#D62728", "Direct CKD" = "#1F77B4")) +
  ggplot2::labs(x = NULL, y = "ASMR APC (%, 2000-2023)", fill = "Outcome",
                title = "B. WHO regional ASMR APC across CKM outcomes (2000-2023)") +
  theme_pub_kidney()

p5c <- decomp_res |>
  dplyr::filter(location_std %in% c("Global", "China", "India", "United States of America"),
                sex == "Both", measure_std == "Deaths",
                cause_short %in% c("Direct CKD", "Attributable CVD")) |>
  plot_decomposition(x_col = "location_std", facet_col = "cause_short",
                     title = "C. Das Gupta decomposition: Direct CKD vs. CVD deaths")

fig5 <- p5a / (p5b | p5c) + patchwork::plot_layout(heights = c(0.95, 1.15))
save_pub_plot(fig5, "Fig5_Trends_and_DasGupta_CKM_2000_2023", width = 15, height = 11.5)

# ==============================================================================
# 10. 5 模型竞技 + 滚动验证 + COVID 敏感性 + 2050 双情景预测 (Fig 6)
# ==============================================================================
ts_global_bench <- asr_3a |>
  dplyr::filter(region_type == "Global", measure_std == "Deaths",
                cause_short %in% c("All causes", "Direct CKD", "Attributable CVD")) |>
  dplyr::select(sex, cause_short, year, total_cases)

bm <- benchmark_five_models(
  ts_global_bench, group_cols = c("sex", "cause_short"),
  year_col = "year", value_col = "total_cases",
  train_end = 2018, test_years = 2019:2023
)
readr::write_csv(bm$model_ranking_table, file.path(tbl_dir, "TableS2_Five_Model_Benchmark_CKM.csv"))
best_mod <- bm$best_model
message("[方案三 5 模型胜出]: ", best_mod)

rolling_tbl <- ts_global_bench |>
  dplyr::group_by(sex, cause_short) |>
  dplyr::group_modify(~ run_rolling_origin_validation(
    .x |> dplyr::rename(y = total_cases), model_name = best_mod, origins = c(2014, 2016, 2018), horizon = 5
  )) |>
  dplyr::ungroup()
readr::write_csv(rolling_tbl, file.path(tbl_dir, "TableS5_Rolling_Origin_Validation_CKM.csv"))

ts_fc_all <- asr_3a |>
  dplyr::filter(location_std %in% trend_locs, measure_std %in% c("Deaths", "DALYs"),
                cause_short %in% c("All causes", "Direct CKD", "Attributable CVD")) |>
  dplyr::select(location_std, sex, cause_short, measure_std, year, total_cases)

fc_gbd_2050 <- forecast_to_2050_with_sensitivity(
  ts_fc_all,
  group_cols = c("location_std", "sex", "cause_short", "measure_std"),
  year_col = "year", value_col = "total_cases",
  model_name = best_mod, target_end = 2050, covid_years = 2019:2021
)
readr::write_csv(fc_gbd_2050, file.path(tbl_dir, "TableS7_CKM_2050_Forecast_COVID_Sensitivity.csv"))

# UN WPP 2024 纯人口学情景预测 (Global & 204 国)
base_2023_global <- gbd3a_5age |>
  dplyr::filter(region_type == "Global", year == 2023, measure_std %in% c("Deaths", "DALYs"),
                cause_short %in% c("All causes", "Direct CKD", "Attributable CVD")) |>
  dplyr::mutate(baseline_rate_per_100k = (cases / population) * 1e5) |>
  dplyr::select(location = location_std, sex, cause_short, measure_std, age_group, baseline_rate_per_100k)

fc_demo_global <- run_demographic_projection(
  baseline_rates_df = base_2023_global,
  un_pop_proj_df    = un_pop |> dplyr::filter(location == "Global", year >= 2024, year <= 2050),
  join_cols         = c("location", "sex", "age_group"),
  summary_cols      = c("location", "sex", "cause_short", "measure_std", "year")
)

base_2023_nat <- gbd3a_5age |>
  dplyr::filter(region_type == "Country", year == 2023, measure_std %in% c("Deaths", "DALYs"),
                cause_short %in% c("All causes", "Direct CKD", "Attributable CVD")) |>
  dplyr::mutate(baseline_rate_per_100k = (cases / population) * 1e5) |>
  dplyr::select(iso3, sex, cause_short, measure_std, age_group, baseline_rate_per_100k)

fc_demo_nat <- run_demographic_projection(
  baseline_rates_df = base_2023_nat,
  un_pop_proj_df    = un_pop |> dplyr::filter(!is.na(iso3), iso3 != "", year >= 2024, year <= 2050),
  join_cols         = c("iso3", "sex", "age_group"),
  summary_cols      = c("location", "iso3", "sex", "cause_short", "measure_std", "year")
)

fc_demo_all <- dplyr::bind_rows(fc_demo_global |> dplyr::mutate(iso3 = "GLOBAL"), fc_demo_nat)
readr::write_csv(fc_demo_all, file.path(tbl_dir, "TableS8_CKM_2050_Demographic_Projection.csv"))

# Fig 6: 双情景预测图 (统一 Y 轴上限)
d_demo_6a <- fc_demo_global |> dplyr::filter(sex == "Both", measure_std == "Deaths")
d_gbd_6a  <- fc_gbd_2050    |> dplyr::filter(location_std == "Global", sex == "Both", measure_std == "Deaths")
ymax_6a   <- max(c(d_demo_6a$projected_cases, d_gbd_6a$upper_95), na.rm = TRUE) / 1e6 * 1.06

p6a_1 <- ggplot2::ggplot(d_demo_6a, ggplot2::aes(x = year, y = projected_cases / 1e6, color = cause_short)) +
  ggplot2::geom_line(linewidth = 1.1) +
  ggplot2::scale_y_continuous(limits = c(0, ymax_6a)) +
  ggplot2::scale_color_manual(values = c("All causes" = "#1A202C", "Attributable CVD" = "#D62728", "Direct CKD" = "#1F77B4")) +
  ggplot2::labs(x = "Year", y = "Projected deaths (millions, 65+)", color = "Outcome",
                title = "A1. UN WPP 2024 Demographic Projection (2024-2050)") +
  theme_pub_kidney()

p6a_2 <- ggplot2::ggplot(d_gbd_6a, ggplot2::aes(x = year, y = pred / 1e6, color = cause_short)) +
  ggplot2::geom_ribbon(ggplot2::aes(ymin = lower_95 / 1e6, ymax = upper_95 / 1e6, fill = cause_short), alpha = 0.14, color = NA, show.legend = FALSE) +
  ggplot2::geom_line(linewidth = 1.1) +
  ggplot2::scale_y_continuous(limits = c(0, ymax_6a)) +
  ggplot2::scale_color_manual(values = c("All causes" = "#1A202C", "Attributable CVD" = "#D62728", "Direct CKD" = "#1F77B4")) +
  ggplot2::scale_fill_manual(values = c("All causes" = "#718096", "Attributable CVD" = "#FEB2B2", "Direct CKD" = "#63B3ED")) +
  ggplot2::labs(x = "Year", y = "Projected deaths (millions, 65+)", color = "Outcome",
                title = paste0("A2. GBD 2023 Trend Projection via ", best_mod, " (2024-2050, with 95% PI)")) +
  theme_pub_kidney()

p6a <- (p6a_1 | p6a_2) + patchwork::plot_layout(guides = "collect") & ggplot2::theme(legend.position = "bottom")

base_2023_fc <- asr_3a |>
  dplyr::filter(location_std %in% setdiff(trend_locs, "Global"), year == 2023, sex == "Both",
                measure_std == "Deaths", cause_short %in% c("All causes", "Direct CKD", "Attributable CVD")) |>
  dplyr::select(location_std, cause_short, cases_2023 = total_cases)

p6b_df <- fc_gbd_2050 |>
  dplyr::filter(location_std %in% setdiff(trend_locs, "Global"), year == 2050, sex == "Both",
                measure_std == "Deaths") |>
  dplyr::inner_join(base_2023_fc, by = c("location_std", "cause_short")) |>
  dplyr::mutate(pct_growth = ((pred - cases_2023) / cases_2023) * 100)

p6b <- ggplot2::ggplot(p6b_df, ggplot2::aes(x = stats::reorder(location_std, pct_growth), y = pct_growth, fill = cause_short)) +
  ggplot2::geom_col(position = "dodge", width = 0.72) +
  ggplot2::coord_flip() +
  ggplot2::scale_fill_manual(values = c("All causes" = "#4A5568", "Attributable CVD" = "#D62728", "Direct CKD" = "#1F77B4")) +
  ggplot2::labs(x = NULL, y = "Projected death growth from 2023 to 2050 (%)", fill = "Outcome",
                title = paste0("B. Projected percentage increase in KD-attributable deaths by 2050 (", best_mod, ")")) +
  theme_pub_kidney()

fig6 <- p6a / p6b + patchwork::plot_layout(heights = c(1, 1.1))
save_pub_plot(fig6, "Fig6_Dual_Scenario_Projections_CKM_2050", width = 13.5, height = 10.5)

# ==============================================================================
# 11. 生成方案三核心结果汇总文档 Proposal3_Results_Summary.md
# ==============================================================================
g65_2023 <- asr_3a |> dplyr::filter(region_type == "Global", year == 2023, sex == "Both", measure_std == "Deaths")
gall_2023 <- allage_std_df |> dplyr::filter(region_type == "Global", year == 2023, sex == "Both",
                                            measure_std == "Deaths", age_raw == "All ages", metric_name == "Number")

get_c <- function(df, cs, col) df[[col]][df$cause_short == cs][1]

all_65_d <- get_c(g65_2023, "All causes", "total_cases")
ckd_65_d <- get_c(g65_2023, "Direct CKD", "total_cases")
cvd_65_d <- get_c(g65_2023, "Attributable CVD", "total_cases")
ihd_65_d <- get_c(g65_2023, "IHD", "total_cases")
str_65_d <- get_c(g65_2023, "Stroke", "total_cases")
pad_65_d <- get_c(g65_2023, "PAD", "total_cases")

all_aa_d <- get_c(gall_2023, "All causes", "val")
ckd_aa_d <- get_c(gall_2023, "Direct CKD", "val")
cvd_aa_d <- get_c(gall_2023, "Attributable CVD", "val")

fc_demo_2050_b <- fc_demo_global |> dplyr::filter(sex == "Both", measure_std == "Deaths", year == 2050)
fc_gbd_2050_b  <- fc_gbd_2050    |> dplyr::filter(location_std == "Global", sex == "Both", measure_std == "Deaths", year == 2050)

summary_p3 <- c(
  "# 方案三（CKM 全口径：Kidney dysfunction 归因 CKD + CVD 联合负担）全量实证结果汇总",
  "",
  sprintf("- 运行时间：%s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  sprintf("- 覆盖范围：204 国 + 6 WHO 区域 + 21 GBD 亚区（1990–2023），成功关联 %d 国 HDI 与 %d 国 WHO UHC 指数",
          nrow(c_hdi), nrow(c_uhc)),
  "",
  "## 1. 2023 年“肾功能受损冰山结构”全景（Deaths）",
  sprintf("- **全人群（All ages）**：总归因死亡 **%s** 例；其中直接死于 CKD **%s** 例（%.1f%%），归因心血管病 **%s** 例（**%.1f%%**）",
          format(round(all_aa_d), big.mark = ","),
          format(round(ckd_aa_d), big.mark = ","), (ckd_aa_d / all_aa_d) * 100,
          format(round(cvd_aa_d), big.mark = ","), (cvd_aa_d / all_aa_d) * 100),
  sprintf("- **65+ 老年人群**：总归因死亡 **%s** 例（ASMR = **%.2f**/10万）；其中直接死于 CKD **%s** 例（%.1f%%），归因心血管病 **%s** 例（**%.1f%%**，含 IHD %s / Stroke %s / PAD %s）",
          format(round(all_65_d), big.mark = ","), get_c(g65_2023, "All causes", "asr_65plus"),
          format(round(ckd_65_d), big.mark = ","), (ckd_65_d / all_65_d) * 100,
          format(round(cvd_65_d), big.mark = ","), (cvd_65_d / all_65_d) * 100,
          format(round(ihd_65_d), big.mark = ","), format(round(str_65_d), big.mark = ","), format(round(pad_65_d), big.mark = ",")),
  "",
  "## 2. HDI 与 WHO UHC 公平性关联（Spearman 相关，65+）",
  sprintf("- **总归因 ASMR vs. HDI** (n=%d): rs = **%.3f** (P = %.3e)", nrow(c_hdi), cor_p3$asmr_hdi$estimate, cor_p3$asmr_hdi$p.value),
  sprintf("- **CVD/CKD 死亡比值 vs. HDI** (n=%d): rs = **%.3f** (P = %.3e)", nrow(c_hdi), cor_p3$ratio_hdi$estimate, cor_p3$ratio_hdi$p.value),
  sprintf("- **总归因 ASMR vs. WHO UHC 指数** (n=%d): rs = **%.3f** (P = %.3e)", nrow(c_uhc), cor_p3$asmr_uhc$estimate, cor_p3$asmr_uhc$p.value),
  "",
  "## 3. 2000–2023 年趋势（APC）与 Das Gupta 分解（65+ Global）",
  paste0("- **", apc_2000$cause_short[apc_2000$location_std == "Global" & apc_2000$sex == "Both" & apc_2000$measure_std == "Deaths"],
         "**：ASMR APC = **", round(apc_2000$APC[apc_2000$location_std == "Global" & apc_2000$sex == "Both" & apc_2000$measure_std == "Deaths"], 2),
         "%** (", apc_2000$trend_label[apc_2000$location_std == "Global" & apc_2000$sex == "Both" & apc_2000$measure_std == "Deaths"], ")"),
  sprintf("- **Das Gupta 分解最大恒等式残差**：%.2e", max(abs(decomp_res$residual_error))),
  "",
  "## 4. 5 模型竞技选优与 2050 双情景预测（65+ Global 死亡）",
  sprintf("- **最优模型**：**%s**（见 `TableS2_Five_Model_Benchmark_CKM.csv`）", best_mod),
  sprintf("- **UN WPP 2024 纯人口学情景 2050**：总归因死亡 **%s** 例（Direct CKD **%s** 例；Attributable CVD **%s** 例）",
          format(round(get_c(fc_demo_2050_b, "All causes", "projected_cases")), big.mark = ","),
          format(round(get_c(fc_demo_2050_b, "Direct CKD", "projected_cases")), big.mark = ","),
          format(round(get_c(fc_demo_2050_b, "Attributable CVD", "projected_cases")), big.mark = ",")),
  sprintf("- **GBD 2023 %s 外推情景 2050**：总归因死亡 **%s** 例（95%% PI: %s–%s；去 COVID 偏差 **%.2f%%**）；其中 Direct CKD **%s** 例，Attributable CVD **%s** 例",
          best_mod,
          format(round(get_c(fc_gbd_2050_b, "All causes", "pred")), big.mark = ","),
          format(round(get_c(fc_gbd_2050_b, "All causes", "lower_95")), big.mark = ","),
          format(round(get_c(fc_gbd_2050_b, "All causes", "upper_95")), big.mark = ","),
          get_c(fc_gbd_2050_b, "All causes", "covid_diff_pct"),
          format(round(get_c(fc_gbd_2050_b, "Direct CKD", "pred")), big.mark = ","),
          format(round(get_c(fc_gbd_2050_b, "Attributable CVD", "pred")), big.mark = ","))
)

writeLines(summary_p3, file.path(output_dir, "Proposal3_Results_Summary.md"), useBytes = FALSE)
message("方案三全量流水线执行完毕！结果已保存至: ", normalizePath(output_dir))
