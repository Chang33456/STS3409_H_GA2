# ==============================================================================
# STS3409: Computational Statistics - Group Assignment 2 (GA2)
# Standalone Data Cleaning, Auditing & Feature Engineering Script (Updated)
# Role: Person 1 (Data Engineering, Inference & Reproducibility Lead)
#
# Updates vs. initial GA_2_rcoding.R:
#   1) Completes all 12 missing Annual fields in data_dictionary_ga2.csv
#      (23 -> 35 rows, matching 100% of Daily + Annual columns)
#   2) Adds automated schema completeness check for the data dictionary
#   3) Clarifies Daily-table stats for shared fields & dynamic factor bounds
#   4) Hardens cleaning checks: metadata fill-sentinel parsing, duplicate value
#      conflict check, inner_join row-loss audit, Date-safe gap check, and
#      realistic physical range bounds
#
# Input Files (NASA Earthdata / Giovanni GLDAS CLSM025 Daily v2.0):
#   - Air_Temp.csv   (Near-surface air temperature, K)
#   - Wind_speed.csv (Near-surface wind speed, m/s)
#   - Air_Pres.csv   (Surface air pressure, Pa)
#
# Output Folder: GA2_Climate_Outputs/ (+ GA2_Climate_Outputs.zip)
# ==============================================================================

library(dplyr)
library(readr)
library(tibble)

# ------------------------------------------------------------------------------
# 0. AUTO-DETECT PROJECT DIRECTORY & LOCAL / GITHUB FALLBACK
# ------------------------------------------------------------------------------
get_project_dir <- function() {
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    ctx_path <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) "")
    if (nzchar(ctx_path) && file.exists(ctx_path)) {
      return(dirname(normalizePath(ctx_path, winslash = "/")))
    }
  }
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/")))
  }
  getwd()
}

project_dir <- get_project_dir()
setwd(project_dir)
cat("Working directory:", project_dir, "\n\n")

GITHUB_BASE_URLS <- c(
  "https://raw.githubusercontent.com/Chang33456/STS3409_Group_H/main/Rcoding%20and%20csv/",
  "https://raw.githubusercontent.com/Chang33456/STS3409/main/Rcoding%20and%20csv/",
  "https://raw.githubusercontent.com/Chang33456/STS3409/main/"
)

locate_csv <- function(filename) {
  local_candidates <- c(
    file.path(project_dir, filename),
    file.path(project_dir, "Rcoding and csv", filename),
    file.path(dirname(project_dir), "Rcoding and csv", filename),
    file.path(project_dir, "data", "raw", filename),
    file.path(dirname(project_dir), "data", "raw", filename),
    file.path(Sys.getenv("USERPROFILE"), "Downloads", filename),
    file.path(path.expand("~"), "Downloads", filename)
  )
  found <- local_candidates[file.exists(local_candidates)]
  if (length(found) > 0) {
    return(found[1])
  }
  
  check_url_ok <- function(target_url) {
    con <- NULL
    on.exit(if (!is.null(con)) try(close(con), silent = TRUE), add = TRUE)
    tryCatch({
      con <- url(target_url, open = "r")
      length(readLines(con, n = 1, warn = FALSE)) > 0
    }, error = function(e) FALSE)
  }
  
  for (base_url in GITHUB_BASE_URLS) {
    target_url <- paste0(base_url, utils::URLencode(filename))
    if (check_url_ok(target_url)) {
      message("Local '", filename, "' not found -> using GitHub fallback:\n  ", target_url)
      return(target_url)
    }
  }
  stop("Could not locate '", filename, "' locally or on GitHub.")
}

out_dir <- "GA2_Climate_Outputs"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. RAW INGESTION, VALIDATION & CLEANING AUDIT
# ------------------------------------------------------------------------------
parse_giovanni_csv <- function(filepath, clean_col_name, source_label, default_sentinel = -9999) {
  meta <- tryCatch(readLines(filepath, n = 7, warn = FALSE), error = function(e) character(7))
  req_start <- if (length(meta) >= 2 && grepl(",", meta[2])) trimws(sub("^[^,]*,", "", meta[2])) else ""
  req_end   <- if (length(meta) >= 3 && grepl(",", meta[3])) trimws(sub("^[^,]*,", "", meta[3])) else ""
  
  # Parse Fill Value sentinel from metadata line 7 (fallback to default_sentinel)
  parsed_sentinel <- if (length(meta) >= 7 && grepl(",", meta[7])) {
    suppressWarnings(as.numeric(trimws(sub("^[^,]*,", "", meta[7]))))
  } else {
    NA_real_
  }
  fill_sentinel <- if (!is.na(parsed_sentinel)) parsed_sentinel else default_sentinel
  
  cat("Reading:", source_label, "->", filepath, "\n")
  if (length(meta) >= 1 && nzchar(meta[1])) cat("  Header  :", meta[1], "\n")
  if (length(meta) >= 7 && nzchar(meta[7])) cat("  Sentinel:", meta[7], "(used:", fill_sentinel, ")\n")
  
  raw_df <- read_csv(
    filepath,
    skip = 8,
    col_types = cols(
      time = col_character(),
      .default = col_double()
    ),
    show_col_types = FALSE
  )
  names(raw_df) <- trimws(names(raw_df))
  raw_val_col <- names(raw_df)[2]
  raw_rows <- nrow(raw_df)
  
  parsed_date <- as.Date(trimws(raw_df$time), format = "%Y-%m-%d")
  parsed_val  <- suppressWarnings(as.numeric(raw_df[[raw_val_col]]))
  
  n_invalid_dates <- sum(is.na(parsed_date))
  n_raw_na        <- sum(is.na(parsed_val))
  n_sentinel      <- sum(!is.na(parsed_val) & parsed_val == fill_sentinel)
  n_dup_raw       <- sum(duplicated(parsed_date[!is.na(parsed_date)]))
  
  val_clean <- ifelse(!is.na(parsed_val) & parsed_val == fill_sentinel, NA_real_, parsed_val)
  
  valid_rows <- tibble(
    time = parsed_date,
    !!clean_col_name := val_clean
  ) %>%
    filter(!is.na(time), !is.na(.data[[clean_col_name]]))
  
  # Flag duplicate dates that carry conflicting numeric values
  n_dup_conflict <- valid_rows %>%
    group_by(time) %>%
    summarise(n_vals = n_distinct(.data[[clean_col_name]]), .groups = "drop") %>%
    filter(n_vals > 1L) %>%
    nrow()
  
  if (n_dup_conflict > 0L) {
    warning(source_label, ": detected ", n_dup_conflict, " duplicate date(s) with conflicting values; keeping first record.")
  }
  
  clean_df <- valid_rows %>%
    distinct(time, .keep_all = TRUE)
  
  audit_row <- tibble(
    Source_File               = source_label,
    Raw_Value_Column          = raw_val_col,
    Clean_Column              = clean_col_name,
    Requested_Start_Header    = req_start,
    Requested_End_Header      = req_end,
    Fill_Sentinel_Used        = fill_sentinel,
    Raw_Rows                  = as.integer(raw_rows),
    Invalid_Dates             = as.integer(n_invalid_dates),
    Raw_NA                    = as.integer(n_raw_na),
    Sentinel_Count            = as.integer(n_sentinel),
    Duplicate_Dates           = as.integer(n_dup_raw),
    Duplicate_Value_Conflicts = as.integer(n_dup_conflict),
    Clean_Rows                = as.integer(nrow(clean_df)),
    Actual_Start_Date         = as.character(min(clean_df$time)),
    Actual_End_Date           = as.character(max(clean_df$time)),
    Meets_GA2_Min_18250       = nrow(clean_df) >= 18250L
  )
  
  list(data = clean_df, audit = audit_row)
}

res_tair  <- parse_giovanni_csv(locate_csv("Air_Temp.csv"),   "Tair_K",   "Air_Temp.csv")
res_wind  <- parse_giovanni_csv(locate_csv("Wind_speed.csv"), "Wind_ms",  "Wind_speed.csv")
res_psurf <- parse_giovanni_csv(locate_csv("Air_Pres.csv"),   "Psurf_Pa", "Air_Pres.csv")

raw_audit <- bind_rows(res_tair$audit, res_wind$audit, res_psurf$audit)

# Inner join on `time` and sort chronologically
climate_daily <- res_tair$data %>%
  inner_join(res_wind$data,  by = "time") %>%
  inner_join(res_psurf$data, by = "time") %>%
  arrange(time)

n_dropped_tair  <- nrow(res_tair$data)  - nrow(climate_daily)
n_dropped_wind  <- nrow(res_wind$data)  - nrow(climate_daily)
n_dropped_psurf <- nrow(res_psurf$data) - nrow(climate_daily)

# Date continuity check (preserves Date class) and duplicate check
expected_dates <- seq(min(climate_daily$time), max(climate_daily$time), by = "day")
missing_dates  <- expected_dates[!expected_dates %in% climate_daily$time]
n_dups_merged  <- sum(duplicated(climate_daily$time))

# Realistic physical bounds for land area-averaged ASEAN climate series
stopifnot(
  all(climate_daily$Tair_K   >= 250   & climate_daily$Tair_K   <= 330),
  all(climate_daily$Wind_ms  >= 0     & climate_daily$Wind_ms  <= 60),
  all(climate_daily$Psurf_Pa >= 85000 & climate_daily$Psurf_Pa <= 108000)
)

# ------------------------------------------------------------------------------
# 2. UNIT CONVERSIONS & GA2 FEATURE ENGINEERING
#    (Matches GA1 ShinyR.R column names and 3-season monsoon factor levels)
# ------------------------------------------------------------------------------
season3_levels <- c(
  "Northeast Monsoon (Nov-Mar)",
  "Southwest Monsoon (May-Sep)",
  "Inter-Monsoon (Apr & Oct)"
)
season2_levels <- c("Cool/Dry (Nov-Apr)", "Warm/Wet (May-Oct)")
decade_levels  <- paste0(seq(1950, 2010, by = 10), "s")

climate_daily <- climate_daily %>%
  mutate(
    Country       = "Vietnam",
    Year          = as.integer(format(time, "%Y")),
    Month         = as.integer(format(time, "%m")),
    DOY           = as.integer(as.POSIXlt(time)$yday + 1L),
    Year_Centered = as.integer(Year - 1950L),
    Decade        = as.integer((Year %/% 10L) * 10L),
    Decade_Label  = factor(paste0(Decade, "s"), levels = decade_levels, ordered = TRUE),
    Season        = factor(
      case_when(
        Month %in% c(11L, 12L, 1L, 2L, 3L) ~ "Northeast Monsoon (Nov-Mar)",
        Month %in% c(5L, 6L, 7L, 8L, 9L)   ~ "Southwest Monsoon (May-Sep)",
        TRUE                               ~ "Inter-Monsoon (Apr & Oct)"
      ),
      levels = season3_levels
    ),
    Season_2      = factor(
      if_else(Month %in% 5L:10L, "Warm/Wet (May-Oct)", "Cool/Dry (Nov-Apr)"),
      levels = season2_levels
    ),
    Tair_C        = Tair_K - 273.15,   # Kelvin -> Degrees Celsius
    Psurf_hPa     = Psurf_Pa / 100.0   # Pascals -> Hectopascals
  )

# Empirical 95th / 5th percentile thresholds (R default type = 7)
tair_p95  <- as.numeric(stats::quantile(climate_daily$Tair_C,    probs = 0.95, names = FALSE, type = 7))
wind_p95  <- as.numeric(stats::quantile(climate_daily$Wind_ms,   probs = 0.95, names = FALSE, type = 7))
psurf_p05 <- as.numeric(stats::quantile(climate_daily$Psurf_hPa, probs = 0.05, names = FALSE, type = 7))

climate_daily <- climate_daily %>%
  mutate(
    Is_Hot_P95     = as.integer(Tair_C    >= tair_p95),
    Is_Windy_P95   = as.integer(Wind_ms   >= wind_p95),
    Is_LowPres_P05 = as.integer(Psurf_hPa <= psurf_p05)
  ) %>%
  select(
    Country, time, Year, Month, DOY, Year_Centered,
    Decade, Decade_Label, Season, Season_2,
    Tair_K, Tair_C, Wind_ms, Psurf_Pa, Psurf_hPa,
    Is_Hot_P95, Is_Windy_P95, Is_LowPres_P05
  )

cat("\n================ GA2 DATA CLEANING AUDIT ================\n")
cat("Country         : Vietnam (ASEAN)\n")
cat("Actual Range    :", as.character(min(climate_daily$time)), "to",
    as.character(max(climate_daily$time)), "\n")
cat("Calendar Years  :", n_distinct(climate_daily$Year),
    "(note: 2014 has", sum(climate_daily$Year == 2014L), "days)\n")
cat("Daily Records   :", nrow(climate_daily), "(GA2 min required: 18,250)\n")
cat("Join Drops      : Tair =", n_dropped_tair, "| Wind =", n_dropped_wind, "| Psurf =", n_dropped_psurf, "\n")
cat("Dup Conflicts   :", sum(raw_audit$Duplicate_Value_Conflicts), "\n")
cat("Calendar Gaps   :", length(missing_dates), "| Merged Duplicates:", n_dups_merged, "\n")
cat(sprintf("Thresholds      : Tair_C P95 = %.4f C | Wind_ms P95 = %.4f m/s | Psurf_hPa P05 = %.4f hPa\n",
            tair_p95, wind_p95, psurf_p05))

# ------------------------------------------------------------------------------
# 3. ANNUAL SUMMARY & EXTREME-DAY COUNTS (POISSON / NEGATIVE BINOMIAL GLM)
# ------------------------------------------------------------------------------
climate_annual <- climate_daily %>%
  group_by(Year) %>%
  summarise(
    n_days           = n(),
    Year_Centered    = first(Year_Centered),
    Decade           = first(Decade),
    Decade_Label     = first(Decade_Label),
    Tair_C_Mean      = mean(Tair_C),
    Tair_C_SD        = sd(Tair_C),
    Tair_C_Max       = max(Tair_C),
    Tair_C_Min       = min(Tair_C),
    Wind_ms_Mean     = mean(Wind_ms),
    Wind_ms_SD       = sd(Wind_ms),
    Wind_ms_Max      = max(Wind_ms),
    Psurf_hPa_Mean   = mean(Psurf_hPa),
    Psurf_hPa_SD     = sd(Psurf_hPa),
    Psurf_hPa_Max    = max(Psurf_hPa),
    Psurf_hPa_Min    = min(Psurf_hPa),
    Hot_Days_P95     = sum(Is_Hot_P95),
    Windy_Days_P95   = sum(Is_Windy_P95),
    LowPres_Days_P05 = sum(Is_LowPres_P05),
    .groups          = "drop"
  ) %>%
  mutate(
    Exposure_Years = n_days / 365.25,
    Log_Exposure   = log(Exposure_Years)
  )

cat("\n---- Overdispersion Check (Annual Extreme Counts: var/mean > 1 favors NB GLM) ----\n")
for (col_nm in c("Hot_Days_P95", "Windy_Days_P95", "LowPres_Days_P05")) {
  vals <- climate_annual[[col_nm]]
  cat(sprintf("  %-17s: mean = %5.2f | var = %6.2f | var/mean = %5.2f | min = %d | max = %d\n",
              col_nm, mean(vals), var(vals), var(vals) / mean(vals), min(vals), max(vals)))
}

# ------------------------------------------------------------------------------
# 4. GROUP SUMMARIES (SEASON_3, SEASON_2, DECADE) FOR HYPOTHESIS / ANOVA CHECKS
# ------------------------------------------------------------------------------
summarise_group <- function(df, grp_col, grp_type) {
  df %>%
    group_by(.data[[grp_col]]) %>%
    summarise(
      n_days           = n(),
      Tair_C_Mean      = round(mean(Tair_C), 4),
      Tair_C_SD        = round(sd(Tair_C), 4),
      Tair_C_Median    = round(median(Tair_C), 4),
      Wind_ms_Mean     = round(mean(Wind_ms), 4),
      Wind_ms_SD       = round(sd(Wind_ms), 4),
      Wind_ms_Median   = round(median(Wind_ms), 4),
      Psurf_hPa_Mean   = round(mean(Psurf_hPa), 4),
      Psurf_hPa_SD     = round(sd(Psurf_hPa), 4),
      Psurf_hPa_Median = round(median(Psurf_hPa), 4),
      Hot_Days_P95     = sum(Is_Hot_P95),
      Windy_Days_P95   = sum(Is_Windy_P95),
      LowPres_Days_P05 = sum(Is_LowPres_P05),
      .groups          = "drop"
    ) %>%
    transmute(
      Group_Type       = grp_type,
      Group_Label      = as.character(.data[[grp_col]]),
      n_days,
      Tair_C_Mean, Tair_C_SD, Tair_C_Median,
      Wind_ms_Mean, Wind_ms_SD, Wind_ms_Median,
      Psurf_hPa_Mean, Psurf_hPa_SD, Psurf_hPa_Median,
      Hot_Days_P95, Windy_Days_P95, LowPres_Days_P05
    )
}

group_summaries <- bind_rows(
  summarise_group(climate_daily, "Season",       "Season_3_Monsoon"),
  summarise_group(climate_daily, "Season_2",     "Season_2_Binary"),
  summarise_group(climate_daily, "Decade_Label", "Decade")
)

# ------------------------------------------------------------------------------
# 5. ACF / LJUNG-BOX TEMPORAL DEPENDENCE & CORRELATION MATRIX
# ------------------------------------------------------------------------------
calc_acf_row <- function(x, res_name, var_name) {
  n_val <- length(x)
  ac <- stats::acf(x, lag.max = min(30L, n_val - 1L), plot = FALSE)$acf
  lb <- stats::Box.test(x, lag = 10L, type = "Ljung-Box")
  tibble(
    Resolution     = res_name,
    Variable       = var_name,
    n              = as.integer(n_val),
    Lag1_ACF       = round(as.numeric(ac[2]), 4),
    Lag7_ACF       = if (length(ac) >= 8)  round(as.numeric(ac[8]),  4) else NA_real_,
    Lag30_ACF      = if (length(ac) >= 31) round(as.numeric(ac[31]), 4) else NA_real_,
    Ljung_Box_Q10  = round(as.numeric(lb$statistic), 2),
    Ljung_Box_pval = lb$p.value
  )
}

thinned_10d <- climate_daily %>% slice(seq(1, n(), by = 10))

acf_diagnostics <- bind_rows(
  calc_acf_row(climate_daily$Tair_C,          "Daily",       "Tair_C"),
  calc_acf_row(climate_daily$Wind_ms,         "Daily",       "Wind_ms"),
  calc_acf_row(climate_daily$Psurf_hPa,       "Daily",       "Psurf_hPa"),
  calc_acf_row(thinned_10d$Tair_C,            "Thinned_10d", "Tair_C"),
  calc_acf_row(thinned_10d$Wind_ms,           "Thinned_10d", "Wind_ms"),
  calc_acf_row(thinned_10d$Psurf_hPa,         "Thinned_10d", "Psurf_hPa"),
  calc_acf_row(climate_annual$Tair_C_Mean,    "Annual_Mean", "Tair_C"),
  calc_acf_row(climate_annual$Wind_ms_Mean,   "Annual_Mean", "Wind_ms"),
  calc_acf_row(climate_annual$Psurf_hPa_Mean, "Annual_Mean", "Psurf_hPa"),
  calc_acf_row(climate_annual$Tair_C_Max,     "Annual_Max",  "Tair_C"),
  calc_acf_row(climate_annual$Wind_ms_Max,    "Annual_Max",  "Wind_ms"),
  calc_acf_row(climate_annual$Psurf_hPa_Max,  "Annual_Max",  "Psurf_hPa")
)

corr_mat <- round(stats::cor(climate_daily[, c("Tair_C", "Wind_ms", "Psurf_hPa")]), 4)
corr_df  <- tibble::as_tibble(corr_mat, rownames = "Variable")

# ------------------------------------------------------------------------------
# 6. DATA DICTIONARY GENERATION (ALL 35 UNIQUE DAILY & ANNUAL FIELDS)
# ------------------------------------------------------------------------------
make_num_dict <- function(var_name, table, src, dtype, desc, raw_u, clean_u, formula, sent, x, usage) {
  tibble(
    Variable_Name      = var_name,
    Dataset_Table      = table,
    Source_File        = src,
    Data_Type          = dtype,
    Description        = desc,
    Raw_Unit           = raw_u,
    Clean_Unit         = clean_u,
    Conversion_Formula = formula,
    Missing_Sentinel   = sent,
    Missing_Count      = as.integer(sum(is.na(x))),
    Mean               = sprintf("%.4f", mean(x, na.rm = TRUE)),
    SD                 = sprintf("%.4f", sd(x, na.rm = TRUE)),
    Min                = sprintf("%.4f", min(x, na.rm = TRUE)),
    Max                = sprintf("%.4f", max(x, na.rm = TRUE)),
    GA2_Usage          = usage
  )
}

make_cat_dict <- function(var_name, table, src, dtype, desc, formula, x, min_lbl, max_lbl, usage) {
  tibble(
    Variable_Name      = var_name,
    Dataset_Table      = table,
    Source_File        = src,
    Data_Type          = dtype,
    Description        = desc,
    Raw_Unit           = "None",
    Clean_Unit         = "Category/Text",
    Conversion_Formula = formula,
    Missing_Sentinel   = "None",
    Missing_Count      = as.integer(sum(is.na(x))),
    Mean               = "NA",
    SD                 = "NA",
    Min                = min_lbl,
    Max                = max_lbl,
    GA2_Usage          = usage
  )
}

data_dictionary <- bind_rows(
  # --- Daily table fields (18 columns; 4 shared with Annual) ---
  make_cat_dict("Country", "Daily", "Derived (shp_239)", "Character", "Selected ASEAN country (Vietnam)", "Constant ('Vietnam')", climate_daily$Country, "Vietnam", "Vietnam", "Metadata"),
  make_cat_dict("time", "Daily", "All 3 raw CSVs", "Date", "Calendar observation date (YYYY-MM-DD)", "as.Date(time, '%Y-%m-%d')", climate_daily$time, as.character(min(climate_daily$time)), as.character(max(climate_daily$time)), "Primary key / trend axis"),
  make_num_dict("Year", "Daily & Annual", "Derived", "Integer", "Calendar year (2014 has 364 days; stats from Daily table)", "None", "Year", "format(time, '%Y')", "None", climate_daily$Year, "Annual grouping"),
  make_num_dict("Month", "Daily", "Derived", "Integer", "Calendar month (1=Jan to 12=Dec)", "None", "Month", "format(time, '%m')", "None", climate_daily$Month, "Seasonal stratification"),
  make_num_dict("DOY", "Daily", "Derived", "Integer", "Day of calendar year (1 to 366)", "None", "Day", "as.POSIXlt(time)$yday + 1L", "None", climate_daily$DOY, "Seasonality diagnostics"),
  make_num_dict("Year_Centered", "Daily & Annual", "Derived", "Integer", "Years elapsed since 1950 baseline (stats from Daily table)", "None", "Years", "Year - 1950", "None", climate_daily$Year_Centered, "GLM time-trend predictor"),
  make_num_dict("Decade", "Daily & Annual", "Derived", "Integer", "Decade start year (1950 to 2010; stats from Daily table)", "None", "Decade", "(Year %/% 10) * 10", "None", climate_daily$Decade, "Long-term grouping"),
  make_cat_dict("Decade_Label", "Daily & Annual", "Derived", "Ordered Factor", "Decade label (2010s covers 2010-2014; Min/Max show first/last level)", "paste0(Decade, 's')", climate_daily$Decade_Label, decade_levels[1], decade_levels[length(decade_levels)], "ANOVA across decades"),
  make_cat_dict("Season", "Daily", "Derived", "Factor (3 levels)", "Vietnam monsoon regime aligned with GA1 ShinyR.R (Min/Max show first/last level)", "Nov-Mar=NE; May-Sep=SW; Apr/Oct=Inter", climate_daily$Season, season3_levels[1], season3_levels[length(season3_levels)], "One-way ANOVA / Kruskal-Wallis"),
  make_cat_dict("Season_2", "Daily", "Derived", "Factor (2 levels)", "Binary climate season (Min/Max show first/last level)", "May-Oct=Warm/Wet; Nov-Apr=Cool/Dry", climate_daily$Season_2, season2_levels[1], season2_levels[length(season2_levels)], "Two-sample t-test / Wilcoxon"),
  make_num_dict("Tair_K", "Daily", "Air_Temp.csv", "Numeric", "Daily area-averaged near-surface air temperature (raw SI)", "K", "K", "None (Raw SI)", "-9999", climate_daily$Tair_K, "Raw reference"),
  make_num_dict("Tair_C", "Daily", "Air_Temp.csv", "Numeric", "Daily area-averaged near-surface air temperature (Celsius)", "K", "degC", "Tair_K - 273.15", "-9999", climate_daily$Tair_C, "ANOVA / Gaussian GLM / Outliers"),
  make_num_dict("Wind_ms", "Daily", "Wind_speed.csv", "Numeric", "Daily area-averaged near-surface wind speed", "m/s", "m/s", "None (Raw SI)", "-9999", climate_daily$Wind_ms, "ANOVA / Gamma (log-link) GLM / Outliers"),
  make_num_dict("Psurf_Pa", "Daily", "Air_Pres.csv", "Numeric", "Daily area-averaged land surface air pressure (raw SI, terrain-elevation adjusted)", "Pa", "Pa", "None (Raw SI)", "-9999", climate_daily$Psurf_Pa, "Raw reference"),
  make_num_dict("Psurf_hPa", "Daily", "Air_Pres.csv", "Numeric", "Daily area-averaged land surface air pressure (hPa, below MSL due to topography)", "Pa", "hPa", "Psurf_Pa / 100", "-9999", climate_daily$Psurf_hPa, "ANOVA / Gaussian GLM / Outliers"),
  make_num_dict("Is_Hot_P95", "Daily", "Derived", "Binary (0/1)", sprintf("Extreme warm day flag (Tair_C >= %.4f C)", tair_p95), "degC", "Flag", "as.integer(Tair_C >= quantile(0.95))", "None", climate_daily$Is_Hot_P95, "Aggregated to Hot_Days_P95"),
  make_num_dict("Is_Windy_P95", "Daily", "Derived", "Binary (0/1)", sprintf("Extreme windy day flag (Wind_ms >= %.4f m/s)", wind_p95), "m/s", "Flag", "as.integer(Wind_ms >= quantile(0.95))", "None", climate_daily$Is_Windy_P95, "Aggregated to Windy_Days_P95"),
  make_num_dict("Is_LowPres_P05", "Daily", "Derived", "Binary (0/1)", sprintf("Extreme low-pressure day flag (Psurf_hPa <= %.4f hPa)", psurf_p05), "hPa", "Flag", "as.integer(Psurf_hPa <= quantile(0.05))", "None", climate_daily$Is_LowPres_P05, "Aggregated to LowPres_Days_P05"),
  
  # --- Annual table fields (17 annual-only columns; completes all 35 unique fields) ---
  make_num_dict("n_days", "Annual", "Derived", "Integer", "Observed days per calendar year (364 in 2014; 366 in leap years)", "None", "Days", "count(Year)", "None", climate_annual$n_days, "Exposure offset reference"),
  make_num_dict("Exposure_Years", "Annual", "Derived", "Numeric", "Observed fraction of a standard 365.25-day year (0.9966 in 2014)", "None", "Years", "n_days / 365.25", "None", climate_annual$Exposure_Years, "Rate denominator / offset input"),
  make_num_dict("Log_Exposure", "Annual", "Derived", "Numeric", "Log annual exposure relative to 365.25 days", "None", "log-years", "log(n_days / 365.25)", "None", climate_annual$Log_Exposure, "GLM offset() term"),
  make_num_dict("Tair_C_Mean", "Annual", "Derived (Air_Temp.csv)", "Numeric", "Annual mean daily near-surface air temperature", "degC", "degC", "mean(Tair_C) by Year", "None", climate_annual$Tair_C_Mean, "Annual trend / ACF / GLM"),
  make_num_dict("Tair_C_SD", "Annual", "Derived (Air_Temp.csv)", "Numeric", "Within-year sample standard deviation of daily air temperature", "degC", "degC", "sd(Tair_C) by Year", "None", climate_annual$Tair_C_SD, "Annual temperature variability"),
  make_num_dict("Tair_C_Max", "Annual", "Derived (Air_Temp.csv)", "Numeric", "Annual maximum daily near-surface air temperature", "degC", "degC", "max(Tair_C) by Year", "None", climate_annual$Tair_C_Max, "Annual extreme / ACF / GLM"),
  make_num_dict("Tair_C_Min", "Annual", "Derived (Air_Temp.csv)", "Numeric", "Annual minimum daily near-surface air temperature", "degC", "degC", "min(Tair_C) by Year", "None", climate_annual$Tair_C_Min, "Annual cold-tail summary"),
  make_num_dict("Wind_ms_Mean", "Annual", "Derived (Wind_speed.csv)", "Numeric", "Annual mean daily near-surface wind speed", "m/s", "m/s", "mean(Wind_ms) by Year", "None", climate_annual$Wind_ms_Mean, "Annual trend / ACF / Gamma GLM"),
  make_num_dict("Wind_ms_SD", "Annual", "Derived (Wind_speed.csv)", "Numeric", "Within-year sample standard deviation of daily wind speed", "m/s", "m/s", "sd(Wind_ms) by Year", "None", climate_annual$Wind_ms_SD, "Annual wind variability"),
  make_num_dict("Wind_ms_Max", "Annual", "Derived (Wind_speed.csv)", "Numeric", "Annual maximum daily near-surface wind speed", "m/s", "m/s", "max(Wind_ms) by Year", "None", climate_annual$Wind_ms_Max, "Annual extreme / ACF / GLM"),
  make_num_dict("Psurf_hPa_Mean", "Annual", "Derived (Air_Pres.csv)", "Numeric", "Annual mean daily surface air pressure", "hPa", "hPa", "mean(Psurf_hPa) by Year", "None", climate_annual$Psurf_hPa_Mean, "Annual trend / ACF / GLM"),
  make_num_dict("Psurf_hPa_SD", "Annual", "Derived (Air_Pres.csv)", "Numeric", "Within-year sample standard deviation of daily surface air pressure", "hPa", "hPa", "sd(Psurf_hPa) by Year", "None", climate_annual$Psurf_hPa_SD, "Annual pressure variability"),
  make_num_dict("Psurf_hPa_Max", "Annual", "Derived (Air_Pres.csv)", "Numeric", "Annual maximum daily surface air pressure", "hPa", "hPa", "max(Psurf_hPa) by Year", "None", climate_annual$Psurf_hPa_Max, "Annual extreme / ACF / GLM"),
  make_num_dict("Psurf_hPa_Min", "Annual", "Derived (Air_Pres.csv)", "Numeric", "Annual minimum daily surface air pressure", "hPa", "hPa", "min(Psurf_hPa) by Year", "None", climate_annual$Psurf_hPa_Min, "Annual low-pressure tail summary"),
  make_num_dict("Hot_Days_P95", "Annual", "Derived", "Integer (Count)", sprintf("Annual count of days with Tair_C >= %.4f C", tair_p95), "None", "Days/yr", "sum(Is_Hot_P95) by Year", "None", climate_annual$Hot_Days_P95, "Poisson / Negative Binomial GLM"),
  make_num_dict("Windy_Days_P95", "Annual", "Derived", "Integer (Count)", sprintf("Annual count of days with Wind_ms >= %.4f m/s", wind_p95), "None", "Days/yr", "sum(Is_Windy_P95) by Year", "None", climate_annual$Windy_Days_P95, "Poisson / Negative Binomial GLM"),
  make_num_dict("LowPres_Days_P05", "Annual", "Derived", "Integer (Count)", sprintf("Annual count of days with Psurf_hPa <= %.4f hPa", psurf_p05), "None", "Days/yr", "sum(Is_LowPres_P05) by Year", "None", climate_annual$LowPres_Days_P05, "Poisson / Negative Binomial GLM")
)

# Automated schema completeness check: fail loudly if any column is undocumented
all_schema_cols   <- union(names(climate_daily), names(climate_annual))
missing_dict_cols <- setdiff(all_schema_cols, data_dictionary$Variable_Name)
extra_dict_cols   <- setdiff(data_dictionary$Variable_Name, all_schema_cols)
if (length(missing_dict_cols) > 0L) {
  stop("Data dictionary is missing columns: ", paste(missing_dict_cols, collapse = ", "))
}
if (length(extra_dict_cols) > 0L) {
  stop("Data dictionary contains unknown columns: ", paste(extra_dict_cols, collapse = ", "))
}
cat("Dictionary Check:", nrow(data_dictionary), "entries match all", length(all_schema_cols), "unique Daily & Annual columns.\n")

# ------------------------------------------------------------------------------
# 7. EXPORT ALL CLEANED DATASETS, LOGS & ZIP BUNDLE
# ------------------------------------------------------------------------------
write_csv(climate_daily,   file.path(out_dir, "vietnam_climate_daily_clean_ga2.csv"))
saveRDS(climate_daily,     file.path(out_dir, "vietnam_climate_daily_clean_ga2.rds"))
write_csv(climate_annual,  file.path(out_dir, "vietnam_climate_annual_ga2.csv"))
saveRDS(climate_annual,    file.path(out_dir, "vietnam_climate_annual_ga2.rds"))
write_csv(raw_audit,       file.path(out_dir, "raw_ingestion_audit_ga2.csv"))
write_csv(data_dictionary, file.path(out_dir, "data_dictionary_ga2.csv"))
write_csv(group_summaries, file.path(out_dir, "group_summaries_ga2.csv"))
write_csv(acf_diagnostics, file.path(out_dir, "acf_temporal_diagnostics_ga2.csv"))
write_csv(corr_df,         file.path(out_dir, "correlation_matrix_ga2.csv"))

output_files <- list.files(out_dir, full.names = TRUE)
zip_filename <- "GA2_Climate_Outputs.zip"
if (file.exists(zip_filename)) file.remove(zip_filename)

if (requireNamespace("zip", quietly = TRUE)) {
  zip::zipr(zipfile = zip_filename, files = output_files)
} else if (nzchar(Sys.which("zip"))) {
  utils::zip(zipfile = zip_filename, files = output_files)
} else if (.Platform$OS.type == "windows") {
  system2("powershell", args = c(
    "-Command",
    sprintf("Compress-Archive -Path '%s/*' -DestinationPath '%s' -Force", out_dir, zip_filename)
  ))
} else {
  warning("No zip utility found; outputs remain uncompressed in '", out_dir, "/'.")
}

cat("\nDone! Exported", length(output_files), "files into:", file.path(project_dir, out_dir), "\n")
if (file.exists(zip_filename)) {
  cat("ZIP bundle created:", file.path(project_dir, zip_filename), "\n")
}