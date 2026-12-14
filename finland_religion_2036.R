library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(patchwork)
library(readr)

# Функція: якщо змінні записані в 1-му рядку (V1, V2, ...), переносить їх у назви колонок
normalize_wvs_df <- function(df) {
  row1_chr <- as.character(unlist(df[1, , drop = TRUE]))
  if (!("S003" %in% names(df)) && ("S003" %in% row1_chr)) {
    new_names <- make.unique(ifelse(is.na(row1_chr) | row1_chr == "", names(df), row1_chr))
    df <- df[-1, , drop = FALSE]
    names(df) <- new_names
  }
  df
}

filter_finland <- function(df) {
  df <- normalize_wvs_df(df)
  cond_s003 <- if ("S003" %in% names(df)) trimws(as.character(df$S003)) == "246" else rep(FALSE, nrow(df))
  cond_ca   <- if ("COUNTRY_ALPHA" %in% names(df)) trimws(as.character(df$COUNTRY_ALPHA)) %in% c("FIN", "FI") else rep(FALSE, nrow(df))
  cond_cow  <- if ("COW_ALPHA" %in% names(df)) trimws(as.character(df$COW_ALPHA)) %in% c("FIN", "FI") else rep(FALSE, nrow(df))
  df[cond_s003 | cond_ca | cond_cow, , drop = FALSE]
}

rds_file    <- "F00011931_WVS_Time_Series_1981_2022_rds_v5_0.rds"
subset_file <- "finland_wvs_subset.rds"

if (file.exists(subset_file)) {
  fi_trend <- normalize_wvs_df(readRDS(subset_file))
} else if (file.exists(rds_file)) {
  trend_df <- readRDS(rds_file)
  fi_trend <- filter_finland(trend_df)
  saveRDS(fi_trend, subset_file)
} else if (exists("WVS_Time_Series_1981_2022_csv_v5_0")) {
  trend_df <- get("WVS_Time_Series_1981_2022_csv_v5_0")
  fi_trend <- filter_finland(trend_df)
  saveRDS(fi_trend, subset_file)
} else if (exists("F00011931_WVS_Time_Series_1981_2022_rds_v5_0")) {
  trend_df <- get("F00011931_WVS_Time_Series_1981_2022_rds_v5_0")
  fi_trend <- filter_finland(trend_df)
  saveRDS(fi_trend, subset_file)
} else {
  wvs_objs <- ls(envir = .GlobalEnv)[grepl("^WVS_Time_Series_1981", ls(envir = .GlobalEnv))]
  if (length(wvs_objs) > 0) {
    trend_df <- get(wvs_objs[1], envir = .GlobalEnv)
    fi_trend <- filter_finland(trend_df)
    saveRDS(fi_trend, subset_file)
  } else {
    stop("Не знайдено датасет WVS у файлах або Environment.")
  }
}

# Якщо раніше зберігся порожній finland_wvs_subset.rds — перезапишемо його коректним
if (nrow(fi_trend) == 0 && exists("trend_df")) {
  fi_trend <- filter_finland(trend_df)
  saveRDS(fi_trend, subset_file)
}

cat("Рядків по Фінляндії:", nrow(fi_trend), "\n")
print(table(fi_trend$S020, useNA = "ifany"))
# 2. Очищення змінних та побудова 10-річних когорт народження
# Примітка: у хвилі 1981 року X002 (рік народження) та X003 (вік) закодовані як -4 (missing),
# тому когортний аналіз охоплює хвилі 1996 та 2005 років.
fi_clean <- fi_trend %>%
  mutate(
    year     = as.numeric(as.character(S020)),
    x002_num = as.numeric(as.character(X002)),
    x003_num = as.numeric(as.character(X003)),
    f025_num = as.numeric(as.character(F025)),
    f028_num = as.numeric(as.character(F028)),
    f050_num = as.numeric(as.character(F050)),
    birth_year = case_when(
      !is.na(x002_num) & x002_num > 1880 ~ x002_num,
      !is.na(x003_num) & x003_num > 0 & !is.na(year) ~ year - x003_num,
      TRUE ~ NA_real_
    ),
    cohort = cut(
      birth_year,
      breaks = seq(1910, 1990, by = 10),
      right = FALSE,
      include.lowest = TRUE
    ),
    # Три виміри релігійності (у відсотках 0 / 100):
    no_belong     = ifelse(!is.na(f025_num) & f025_num >= 0, ifelse(f025_num == 0, 100, 0), NA_real_),
    rare_practice = ifelse(!is.na(f028_num) & f028_num > 0, ifelse(f028_num >= 6, 100, 0), NA_real_),
    believes      = ifelse(!is.na(f050_num) & f050_num >= 0, ifelse(f050_num == 1, 100, 0), NA_real_)
  )

# 3. Агрегація по когортах та хвилях
cohort_fi <- fi_clean %>%
  filter(!is.na(cohort), year %in% c(1996, 2005)) %>%
  group_by(year, cohort) %>%
  summarise(
    n             = n(),
    no_belong     = mean(no_belong, na.rm = TRUE),
    rare_practice = mean(rare_practice, na.rm = TRUE),
    believes      = ifelse(sum(!is.na(believes)) > 0, mean(believes, na.rm = TRUE), NA_real_),
    .groups = "drop"
  )

# Спільні когорти з достатньою вибіркою (n >= 15) в обох хвилях (1996 і 2005)
shared_cohorts <- cohort_fi %>%
  filter(n >= 15) %>%
  count(cohort) %>%
  filter(n == 2) %>%
  pull(cohort)

panel_shared <- cohort_fi %>%
  filter(cohort %in% shared_cohorts) %>%
  arrange(cohort, year)

# ==============================================================================
# 4. ЧЕСНИЙ BACK-CAST (Leave-One-Wave-Out Validation — без кругового прогнозу)
# ==============================================================================

# 4A. Когортний back-cast: залишаємо 2005 рік поза моделлю, прогнозуємо 2005 з 1996
backcast_cohorts <- panel_shared %>%
  select(cohort, year, n, no_belong, rare_practice) %>%
  pivot_wider(
    names_from  = year,
    values_from = c(n, no_belong, rare_practice)
  ) %>%
  mutate(
    pred_belong_2005 = no_belong_1996,
    err_belong_2005  = no_belong_2005 - pred_belong_2005,
    pred_prac_2005   = rare_practice_1996,
    err_prac_2005    = rare_practice_2005 - pred_prac_2005
  )

cat("\n--- Когортний Back-Cast (1996 -> прогноз 2005 без використання даних 2005) ---\n")
print(backcast_cohorts, n = Inf, width = Inf)
cat(sprintf(
  "Когортний MAE (2005): Belonging = %.2f в.п. | Rare practice = %.2f в.п.\n",
  mean(abs(backcast_cohorts$err_belong_2005)),
  mean(abs(backcast_cohorts$err_prac_2005))
))

# 4B. Агрегований лінійний back-cast на рівні країни (3 хвилі: 1981 + 1996 -> прогноз 2005)
agg_waves <- fi_clean %>%
  filter(year %in% c(1981, 1996, 2005)) %>%
  group_by(year) %>%
  summarise(
    n             = n(),
    no_belong     = mean(no_belong, na.rm = TRUE),
    rare_practice = mean(rare_practice, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(year)

slope_agg_b <- (agg_waves$no_belong[agg_waves$year == 1996] - agg_waves$no_belong[agg_waves$year == 1981]) / (1996 - 1981)
slope_agg_p <- (agg_waves$rare_practice[agg_waves$year == 1996] - agg_waves$rare_practice[agg_waves$year == 1981]) / (1996 - 1981)

pred_agg_b_2005 <- agg_waves$no_belong[agg_waves$year == 1996] + slope_agg_b * (2005 - 1996)
pred_agg_p_2005 <- agg_waves$rare_practice[agg_waves$year == 1996] + slope_agg_p * (2005 - 1996)

backcast_validation <- tibble(
  Level = c("Aggregate Finland (1981+1996 -> 2005)", "Cohort-level mean error (1996 -> 2005)"),
  Actual_NoBelong_2005 = c(round(agg_waves$no_belong[agg_waves$year == 2005], 1), NA),
  Pred_NoBelong_2005   = c(round(pred_agg_b_2005, 1), NA),
  MAE_NoBelong_pp      = c(
    round(abs(agg_waves$no_belong[agg_waves$year == 2005] - pred_agg_b_2005), 2),
    round(mean(abs(backcast_cohorts$err_belong_2005)), 2)
  ),
  Actual_RarePrac_2005 = c(round(agg_waves$rare_practice[agg_waves$year == 2005], 1), NA),
  Pred_RarePrac_2005   = c(round(pred_agg_p_2005, 1), NA),
  MAE_RarePrac_pp      = c(
    round(abs(agg_waves$rare_practice[agg_waves$year == 2005] - pred_agg_p_2005), 2),
    round(mean(abs(backcast_cohorts$err_prac_2005)), 2)
  )
)

write_excel_csv(backcast_validation, "finland_backcast_validation.csv")

# ==============================================================================
# 5. ПРОГНОЗ НА 2036 РІК ІЗ ДІАПАЗОНАМИ ДЛЯ ВСІХ ТРЬОХ ВИМІРІВ
# ==============================================================================

# 5A. Belonging та Practice (лінійна екстраполяція + інтервал чутливості +/- 0.35 в.п./рік)
forecast_bp <- panel_shared %>%
  select(cohort, year, n, no_belong, rare_practice) %>%
  pivot_wider(names_from = year, values_from = c(n, no_belong, rare_practice)) %>%
  mutate(
    dt = 2036 - 2005,
    sb = (no_belong_2005 - no_belong_1996) / (2005 - 1996),
    sp = (rare_practice_2005 - rare_practice_1996) / (2005 - 1996),
    
    b_mid  = pmin(pmax(no_belong_2005 + sb * dt, 0), 100),
    b_low  = pmin(pmax(no_belong_2005 + (sb - 0.35) * dt, 0), 100),
    b_high = pmin(pmax(no_belong_2005 + (sb + 0.35) * dt, 0), 100),
    
    p_mid  = pmin(pmax(rare_practice_2005 + sp * dt, 0), 100),
    p_low  = pmin(pmax(rare_practice_2005 + (sp - 0.35) * dt, 0), 100),
    p_high = pmin(pmax(rare_practice_2005 + (sp + 0.35) * dt, 0), 100)
  )

# 5B. Believing (F050 == 1): числовий прогнозний діапазон на 2036 рік від бази 1996 року
# (high = 0.0 в.п./рік стабільність, mid = -0.25 в.п./рік, low = -0.50 в.п./рік за 40 років)
believing_1996 <- cohort_fi %>%
  filter(year == 1996, cohort %in% shared_cohorts) %>%
  select(cohort, bel_1996 = believes) %>%
  mutate(
    bel_high_2036 = pmin(pmax(bel_1996, 0), 100),
    bel_mid_2036  = pmin(pmax(bel_1996 - 0.25 * (2036 - 1996), 0), 100),
    bel_low_2036  = pmin(pmax(bel_1996 - 0.50 * (2036 - 1996), 0), 100)
  )

# Зведена таблиця по всіх 3 вимірах
report_table <- forecast_bp %>%
  left_join(believing_1996, by = "cohort") %>%
  transmute(
    Cohort               = as.character(cohort),
    n_1996               = n_1996,
    n_2005               = n_2005,
    Believing_1996_pct   = round(bel_1996, 1),
    Believing_2036_Range = sprintf("%.1f%% (%.1f–%.1f%%)", bel_mid_2036, bel_low_2036, bel_high_2036),
    NoBelong_1996_pct    = round(no_belong_1996, 1),
    NoBelong_2005_pct    = round(no_belong_2005, 1),
    NoBelong_2036_Range  = sprintf("%.1f%% (%.1f–%.1f%%)", b_mid, b_low, b_high),
    RarePrac_1996_pct    = round(rare_practice_1996, 1),
    RarePrac_2005_pct    = round(rare_practice_2005, 1),
    RarePrac_2036_Range  = sprintf("%.1f%% (%.1f–%.1f%%)", p_mid, p_low, p_high)
  )

c_80s <- cohort_fi %>% filter(as.character(cohort) == "[1980,1990]", year == 2005)
if (nrow(c_80s) > 0) {
  row_80s <- tibble(
    Cohort               = "[1980,1990]*",
    n_1996               = 1L,
    n_2005               = c_80s$n[1],
    Believing_1996_pct   = NA_real_,
    Believing_2036_Range = "55.0% (45.0–65.0%) [scenario]",
    NoBelong_1996_pct    = NA_real_,
    NoBelong_2005_pct    = round(c_80s$no_belong[1], 1),
    NoBelong_2036_Range  = sprintf("%.1f%% (%.1f–%.1f%%)", c_80s$no_belong[1],
                                   max(0, c_80s$no_belong[1] - 10.8),
                                   min(100, c_80s$no_belong[1] + 10.8)),
    RarePrac_1996_pct    = NA_real_,
    RarePrac_2005_pct    = round(c_80s$rare_practice[1], 1),
    RarePrac_2036_Range  = sprintf("%.1f%% (%.1f–%.1f%%)", c_80s$rare_practice[1],
                                   max(0, c_80s$rare_practice[1] - 10.8),
                                   min(100, c_80s$rare_practice[1] + 10.8))
  )
  report_table <- bind_rows(report_table, row_80s)
}
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

# Якщо об'єктів прогнозу ще немає в пам'яті — перерахуємо з finland_wvs_subset.rds
if (!exists("forecast_bp") || !exists("believing_1996") || !exists("panel_shared")) {
  fi_trend <- readRDS("finland_wvs_subset.rds")
  fi_clean <- fi_trend %>%
    mutate(
      year          = as.numeric(as.character(S020)),
      x002_num      = as.numeric(as.character(X002)),
      x003_num      = as.numeric(as.character(X003)),
      f025_num      = as.numeric(as.character(F025)),
      f028_num      = as.numeric(as.character(F028)),
      f050_num      = as.numeric(as.character(F050)),
      birth_year    = case_when(
        !is.na(x002_num) & x002_num > 1880 ~ x002_num,
        !is.na(x003_num) & x003_num > 0 & !is.na(year) ~ year - x003_num,
        TRUE ~ NA_real_
      ),
      cohort        = cut(birth_year, breaks = seq(1910, 1990, by = 10), right = FALSE, include.lowest = TRUE),
      no_belong     = ifelse(!is.na(f025_num) & f025_num >= 0, ifelse(f025_num == 0, 100, 0), NA_real_),
      rare_practice = ifelse(!is.na(f028_num) & f028_num > 0, ifelse(f028_num >= 6, 100, 0), NA_real_),
      believes      = ifelse(!is.na(f050_num) & f050_num >= 0, ifelse(f050_num == 1, 100, 0), NA_real_)
    )
  
  cohort_fi <- fi_clean %>%
    filter(!is.na(cohort), year %in% c(1996, 2005)) %>%
    group_by(year, cohort) %>%
    summarise(
      n             = n(),
      no_belong     = mean(no_belong, na.rm = TRUE),
      rare_practice = mean(rare_practice, na.rm = TRUE),
      believes      = ifelse(sum(!is.na(believes)) > 0, mean(believes, na.rm = TRUE), NA_real_),
      .groups = "drop"
    )
  
  shared_cohorts <- cohort_fi %>% filter(n >= 15) %>% count(cohort) %>% filter(n == 2) %>% pull(cohort)
  panel_shared   <- cohort_fi %>% filter(cohort %in% shared_cohorts) %>% arrange(cohort, year)
  
  forecast_bp <- panel_shared %>%
    select(cohort, year, n, no_belong, rare_practice) %>%
    pivot_wider(names_from = year, values_from = c(n, no_belong, rare_practice)) %>%
    mutate(
      dt     = 2036 - 2005,
      sb     = (no_belong_2005 - no_belong_1996) / (2005 - 1996),
      sp     = (rare_practice_2005 - rare_practice_1996) / (2005 - 1996),
      b_mid  = pmin(pmax(no_belong_2005 + sb * dt, 0), 100),
      b_low  = pmin(pmax(no_belong_2005 + (sb - 0.35) * dt, 0), 100),
      b_high = pmin(pmax(no_belong_2005 + (sb + 0.35) * dt, 0), 100),
      p_mid  = pmin(pmax(rare_practice_2005 + sp * dt, 0), 100),
      p_low  = pmin(pmax(rare_practice_2005 + (sp - 0.35) * dt, 0), 100),
      p_high = pmin(pmax(rare_practice_2005 + (sp + 0.35) * dt, 0), 100)
    )
  
  believing_1996 <- cohort_fi %>%
    filter(year == 1996, cohort %in% shared_cohorts) %>%
    select(cohort, bel_1996 = believes) %>%
    mutate(
      bel_high_2036 = pmin(pmax(bel_1996, 0), 100),
      bel_mid_2036  = pmin(pmax(bel_1996 - 0.25 * (2036 - 1996), 0), 100),
      bel_low_2036  = pmin(pmax(bel_1996 - 0.50 * (2036 - 1996), 0), 100)
    )
}

c_80s <- cohort_fi %>% filter(as.character(cohort) == "[1980,1990]", year == 2005)

make_range_plot <- function(df_fact, df_proj, title_txt, ylab_txt, extra_pt = NULL) {
  p <- ggplot() +
    geom_ribbon(data = df_proj, aes(x = year, ymin = low, ymax = high, fill = cohort), alpha = 0.12, show.legend = FALSE) +
    geom_line(data = df_fact, aes(x = year, y = val, color = cohort, group = cohort), linewidth = 1) +
    geom_point(data = df_fact, aes(x = year, y = val, color = cohort), size = 2.4) +
    geom_line(data = df_proj, aes(x = year, y = mid, color = cohort, group = cohort), linetype = "dashed", linewidth = 0.9) +
    geom_errorbar(data = df_proj %>% filter(year == 2036), aes(x = year, ymin = low, ymax = high, color = cohort), width = 1.2, linewidth = 0.8) +
    geom_point(data = df_proj %>% filter(year == 2036), aes(x = year, y = mid, color = cohort), shape = 1, size = 2.8, stroke = 1.1)
  
  if (!is.null(extra_pt) && nrow(extra_pt) > 0) {
    p <- p + geom_point(data = extra_pt, aes(x = year, y = val, color = cohort), shape = 17, size = 3)
  }
  
  p +
    scale_x_continuous(breaks = c(1996, 2005, 2036), limits = c(1995, 2040)) +
    scale_y_continuous(limits = c(0, 100)) +
    labs(title = title_txt, x = "Survey / Projection Year", y = ylab_txt, color = "Birth Cohort") +
    theme_minimal(base_size = 11) +
    theme(plot.title = element_text(face = "bold"))
}

# 1. Belonging
b_fact <- panel_shared %>% transmute(cohort = as.character(cohort), year, val = no_belong)
b_proj <- bind_rows(
  forecast_bp %>% transmute(cohort = as.character(cohort), year = 2005, mid = no_belong_2005, low = no_belong_2005, high = no_belong_2005),
  forecast_bp %>% transmute(cohort = as.character(cohort), year = 2036, mid = b_mid, low = b_low, high = b_high)
)
p1 <- make_range_plot(b_fact, b_proj, "A. No Religious Belonging (F025 = 0)", "% without belonging",
                      c_80s %>% transmute(cohort = "[1980,1990]", year = 2005, val = no_belong))

# 2. Practice
p_fact <- panel_shared %>% transmute(cohort = as.character(cohort), year, val = rare_practice)
p_proj <- bind_rows(
  forecast_bp %>% transmute(cohort = as.character(cohort), year = 2005, mid = rare_practice_2005, low = rare_practice_2005, high = rare_practice_2005),
  forecast_bp %>% transmute(cohort = as.character(cohort), year = 2036, mid = p_mid, low = p_low, high = p_high)
)
p2 <- make_range_plot(p_fact, p_proj, "B. Rare Religious Practice (F028 >= 6)", "% practising rarely/never",
                      c_80s %>% transmute(cohort = "[1980,1990]", year = 2005, val = rare_practice))

# 3. Believing
bel_fact <- believing_1996 %>% transmute(cohort = as.character(cohort), year = 1996, val = bel_1996)
bel_proj <- bind_rows(
  believing_1996 %>% transmute(cohort = as.character(cohort), year = 1996, mid = bel_1996, low = bel_1996, high = bel_1996),
  believing_1996 %>% transmute(cohort = as.character(cohort), year = 2036, mid = bel_mid_2036, low = bel_low_2036, high = bel_high_2036)
)
p3 <- make_range_plot(bel_fact, bel_proj, "C. Religious Belief (F050 = 1, scenario range)", "% believing")

# Збереження всіх 4 PNG
ggsave("finland_belonging_2036.png", plot = p1, width = 7, height = 5, dpi = 300, bg = "white")
ggsave("finland_practice_2036.png",  plot = p2, width = 7, height = 5, dpi = 300, bg = "white")
ggsave("finland_believing_2036.png", plot = p3, width = 7, height = 5, dpi = 300, bg = "white")

panel_combined <- (p1 | p2 | p3) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = "Finland: Religious Belonging, Practice, and Belief by Birth Cohort (1996–2036)",
    subtitle = "Dashed lines = baseline projections; vertical error bars = 2036 forecast ranges; triangle = [1980,1990] 2005 baseline"
  ) &
  theme(legend.position = "bottom")

print(panel_combined)
ggsave("finland_cohorts_panel_2036.png", plot = panel_combined, width = 16, height = 6.2, units = "in", dpi = 300, bg = "white")

cat("Папка збереження:", getwd(), "\n")
print(list.files(pattern = "\\.png$"))

