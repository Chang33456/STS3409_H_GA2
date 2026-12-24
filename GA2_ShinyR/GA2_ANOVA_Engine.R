# ==============================================================================
# STS3409: Computational Statistics - Group Assignment 2 (GA2)
# File: GA2_ANOVA_Engine.R (v2 - Native plotly fix, zero ggplotly conflicts)
# Role: Person 1 (Data Engineering, Inference & Reproducibility Lead)
#
# Provides:
#   1. load_ga2_climate_data()     - Loads cleaned Vietnam daily & annual datasets
#   2. run_hypothesis_engine()     - Full assumption checks, omnibus & post-hoc tests
#   3. run_twoway_interaction()    - Two-way Season x Era interaction ANOVA
#   4. export_ga2_anova_tables()   - Exports report-ready CSV tables for RMarkdown/LaTeX
#   5. anova_ui(id) / anova_server(id, daily_data, annual_data) - ShinyR module
#
# Pure R implementation using native plotly::plot_ly() (immune to ggplot2 theme changes).
# ==============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(dplyr)
  library(plotly)
  library(tibble)
  library(readr)
  library(DT)
})

# ------------------------------------------------------------------------------
# 0. CONSTANTS & FORMATTING HELPERS
# ------------------------------------------------------------------------------
GA2_SEASON3_LEVELS <- c(
  "Northeast Monsoon (Nov-Mar)",
  "Southwest Monsoon (May-Sep)",
  "Inter-Monsoon (Apr & Oct)"
)

GA2_SEASON2_LEVELS <- c(
  "Cool/Dry (Nov-Apr)",
  "Warm/Wet (May-Oct)"
)

GA2_DECADE_LEVELS <- paste0(seq(1950, 2010, by = 10), "s")

GA2_PERIOD_LEVELS <- c(
  "Pre-1980 (1950-1979)",
  "Post-1980 (1980-2014)"
)

GA2_DAILY_VARS <- c(
  "Near-Surface Air Temp (degC)"  = "Tair_C",
  "Near-Surface Wind Speed (m/s)" = "Wind_ms",
  "Surface Air Pressure (hPa)"    = "Psurf_hPa"
)

GA2_ANNUAL_VARS <- c(
  "Annual Mean Air Temp (degC)"    = "Tair_C_Mean",
  "Annual Max Air Temp (degC)"     = "Tair_C_Max",
  "Annual Min Air Temp (degC)"     = "Tair_C_Min",
  "Annual Mean Wind Speed (m/s)"   = "Wind_ms_Mean",
  "Annual Max Wind Speed (m/s)"    = "Wind_ms_Max",
  "Annual Mean Air Pressure (hPa)" = "Psurf_hPa_Mean",
  "Annual Max Air Pressure (hPa)"  = "Psurf_hPa_Max",
  "Annual Min Air Pressure (hPa)"  = "Psurf_hPa_Min"
)

GA2_VAR_UNITS <- c(
  Tair_C         = "degC",
  Wind_ms        = "m/s",
  Psurf_hPa      = "hPa",
  Tair_C_Mean    = "degC",
  Tair_C_Max     = "degC",
  Tair_C_Min     = "degC",
  Wind_ms_Mean   = "m/s",
  Wind_ms_Max    = "m/s",
  Psurf_hPa_Mean = "hPa",
  Psurf_hPa_Max  = "hPa",
  Psurf_hPa_Min  = "hPa"
)

GA2_VAR_LABELS <- c(
  Tair_C         = "Daily Air Temperature (degC)",
  Wind_ms        = "Daily Wind Speed (m/s)",
  Psurf_hPa      = "Daily Surface Pressure (hPa)",
  Tair_C_Mean    = "Annual Mean Air Temperature (degC)",
  Tair_C_Max     = "Annual Max Air Temperature (degC)",
  Tair_C_Min     = "Annual Min Air Temperature (degC)",
  Wind_ms_Mean   = "Annual Mean Wind Speed (m/s)",
  Wind_ms_Max    = "Annual Max Wind Speed (m/s)",
  Psurf_hPa_Mean = "Annual Mean Surface Pressure (hPa)",
  Psurf_hPa_Max  = "Annual Max Surface Pressure (hPa)",
  Psurf_hPa_Min  = "Annual Min Surface Pressure (hPa)"
)

GA2_GROUP_LABELS <- c(
  Season       = "Monsoon Regime (3 Seasons)",
  Season_2     = "Binary Season (2 Seasons)",
  Decade_Label = "Decade (1950s-2010s)",
  Period_1980  = "Climate Period (Pre- vs Post-1980)",
  Month_Label  = "Calendar Month (Jan-Dec)"
)

ga2_viridis_pal <- function(n) {
  # Colorblind-safe Viridis subset (omits very bright yellow for crisp white-bg contrast)
  grDevices::colorRampPalette(c("#440154", "#3b528b", "#21918c", "#5ec962"))(max(1L, as.integer(n)))
}

format_pval <- function(p) {
  vapply(p, function(val) {
    if (is.na(val)) return("NA")
    if (val < 2.2e-16) return("< 2.2e-16")
    if (val < 1e-4) return(formatC(val, format = "e", digits = 2))
    sprintf("%.4f", val)
  }, character(1))
}

format_df <- function(df1, df2 = NA_real_) {
  if (is.na(df2)) {
    if (abs(df1 - round(df1)) < 1e-6) return(as.character(round(df1)))
    return(sprintf("%.2f", df1))
  }
  d1 <- if (abs(df1 - round(df1)) < 1e-6) as.character(round(df1)) else sprintf("%.2f", df1)
  d2 <- if (abs(df2 - round(df2)) < 1e-6) as.character(round(df2)) else sprintf("%.2f", df2)
  paste0(d1, ", ", d2)
}

interpret_eta2 <- function(eta2) {
  if (is.na(eta2)) return("NA")
  if (eta2 < 0.01) "Negligible"
  else if (eta2 < 0.06) "Small"
  else if (eta2 < 0.14) "Medium"
  else "Large"
}

interpret_cohens_d <- function(d) {
  if (is.na(d)) return("NA")
  ad <- abs(d)
  if (ad < 0.2) "Negligible"
  else if (ad < 0.5) "Small"
  else if (ad < 0.8) "Medium"
  else "Large"
}

calc_moments <- function(x) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 4L) return(list(skew = NA_real_, ex_kurt = NA_real_))
  s <- stats::sd(x)
  if (is.na(s) || s == 0) return(list(skew = 0, ex_kurt = 0))
  z <- (x - mean(x)) / s
  list(skew = mean(z^3), ex_kurt = mean(z^4) - 3)
}

# ------------------------------------------------------------------------------
# 1. DATA LOADER (LOCAL FIRST, OPTIONAL GITHUB FALLBACK)
# ------------------------------------------------------------------------------
add_ga2_inference_cols <- function(daily_df, annual_df) {
  daily_out <- daily_df %>%
    dplyr::mutate(
      time         = as.Date(time),
      Year         = as.integer(Year),
      Month        = as.integer(Month),
      Season       = factor(as.character(Season), levels = GA2_SEASON3_LEVELS),
      Season_2     = factor(as.character(Season_2), levels = GA2_SEASON2_LEVELS),
      Decade_Label = factor(as.character(Decade_Label), levels = GA2_DECADE_LEVELS),
      Period_1980  = factor(
        dplyr::if_else(Year < 1980L, "Pre-1980 (1950-1979)", "Post-1980 (1980-2014)"),
        levels = GA2_PERIOD_LEVELS
      ),
      Month_Label  = factor(month.abb[Month], levels = month.abb)
    ) %>%
    dplyr::arrange(time)
  
  annual_out <- annual_df %>%
    dplyr::mutate(
      Year         = as.integer(Year),
      Decade_Label = factor(as.character(Decade_Label), levels = GA2_DECADE_LEVELS),
      Period_1980  = factor(
        dplyr::if_else(Year < 1980L, "Pre-1980 (1950-1979)", "Post-1980 (1980-2014)"),
        levels = GA2_PERIOD_LEVELS
      )
    ) %>%
    dplyr::arrange(Year)
  
  list(daily = daily_out, annual = annual_out)
}

load_ga2_climate_data <- function(base_dir = getwd(), allow_github = TRUE) {
  read_any <- function(rds_name, csv_name) {
    local_dirs <- c(
      file.path(base_dir, "GA2_Climate_Outputs"),
      file.path(dirname(base_dir), "GA2_Climate_Outputs"),
      base_dir
    )
    for (d in local_dirs) {
      rds_p <- file.path(d, rds_name)
      csv_p <- file.path(d, csv_name)
      if (file.exists(rds_p)) return(list(df = readRDS(rds_p), src = rds_p))
      if (file.exists(csv_p)) return(list(df = readr::read_csv(csv_p, show_col_types = FALSE), src = csv_p))
    }
    
    if (isTRUE(allow_github)) {
      gh_bases <- c(
        "https://raw.githubusercontent.com/Chang33456/STS3409_Group_H/main/GA2_Climate_Outputs/"
      )
      for (gh in gh_bases) {
        u <- paste0(gh, csv_name)
        ok <- tryCatch({
          con <- url(u, open = "r")
          on.exit(try(close(con), silent = TRUE), add = TRUE)
          length(readLines(con, n = 1, warn = FALSE)) > 0
        }, error = function(e) FALSE)
        if (isTRUE(ok)) {
          return(list(df = readr::read_csv(u, show_col_types = FALSE), src = u))
        }
      }
    }
    stop(
      "Could not find '", rds_name, "' or '", csv_name,
      "'. Place GA2_Climate_Outputs/ in your project directory (or push it to GitHub)."
    )
  }
  
  daily_res  <- read_any("vietnam_climate_daily_clean_ga2.rds", "vietnam_climate_daily_clean_ga2.csv")
  annual_res <- read_any("vietnam_climate_annual_ga2.rds",      "vietnam_climate_annual_ga2.csv")
  prepped    <- add_ga2_inference_cols(daily_res$df, annual_res$df)
  prepped$daily_source  <- daily_res$src
  prepped$annual_source <- annual_res$src
  prepped
}

# ------------------------------------------------------------------------------
# 2. PURE R POST-HOC: GAMES-HOWELL & PAIRWISE WILCOXON (HOLM)
# ------------------------------------------------------------------------------
games_howell_pure_r <- function(df, alpha = 0.05) {
  stats_tbl <- df %>%
    dplyr::group_by(group) %>%
    dplyr::summarise(
      n       = dplyr::n(),
      mean    = mean(value, na.rm = TRUE),
      var     = stats::var(value, na.rm = TRUE),
      .groups = "drop"
    )
  
  k <- nrow(stats_tbl)
  if (k < 2L) return(tibble::tibble())
  
  pairs <- utils::combn(seq_len(k), 2L)
  out   <- vector("list", ncol(pairs))
  
  for (m in seq_len(ncol(pairs))) {
    i <- pairs[1L, m]
    j <- pairs[2L, m]
    ni <- stats_tbl$n[i];    nj <- stats_tbl$n[j]
    mi <- stats_tbl$mean[i]; mj <- stats_tbl$mean[j]
    vi <- stats_tbl$var[i];  vj <- stats_tbl$var[j]
    diff_ij <- mj - mi
    lbl <- paste0(stats_tbl$group[j], " - ", stats_tbl$group[i])
    v_sum <- (vi / ni) + (vj / nj)
    
    if (ni < 2L || nj < 2L || is.na(v_sum) || v_sum <= 0) {
      out[[m]] <- tibble::tibble(
        Comparison  = lbl,
        Diff        = diff_ij,
        SE_diff     = NA_real_,
        df          = NA_real_,
        q_stat      = NA_real_,
        CI_Low      = NA_real_,
        CI_High     = NA_real_,
        Adj_p_value = NA_real_,
        Significant = FALSE
      )
    } else {
      se_diff <- sqrt(v_sum)
      se_q    <- sqrt(0.5 * v_sum)
      q_stat  <- abs(diff_ij) / se_q
      denom   <- ((vi / ni)^2 / (ni - 1)) + ((vj / nj)^2 / (nj - 1))
      df_ws   <- if (denom > 0) (v_sum^2) / denom else (ni + nj - 2)
      p_adj   <- stats::ptukey(q_stat, nmeans = k, df = df_ws, lower.tail = FALSE)
      q_crit  <- stats::qtukey(1 - alpha, nmeans = k, df = df_ws)
      half_w  <- q_crit * se_q
      
      out[[m]] <- tibble::tibble(
        Comparison  = lbl,
        Diff        = diff_ij,
        SE_diff     = se_diff,
        df          = df_ws,
        q_stat      = q_stat,
        CI_Low      = diff_ij - half_w,
        CI_High     = diff_ij + half_w,
        Adj_p_value = p_adj,
        Significant = p_adj < alpha
      )
    }
  }
  dplyr::bind_rows(out)
}

pairwise_wilcox_tbl <- function(df, alpha = 0.05) {
  pw <- suppressWarnings(
    stats::pairwise.wilcox.test(df$value, df$group, p.adjust.method = "holm", exact = FALSE)
  )
  pm <- pw$p.value
  if (is.null(pm)) return(tibble::tibble())
  
  rows <- list()
  idx  <- 1L
  for (r in seq_len(nrow(pm))) {
    for (c_idx in seq_len(ncol(pm))) {
      p_val <- pm[r, c_idx]
      if (!is.na(p_val)) {
        g1 <- rownames(pm)[r]
        g2 <- colnames(pm)[c_idx]
        med_diff <- stats::median(df$value[df$group == g1]) -
          stats::median(df$value[df$group == g2])
        rows[[idx]] <- tibble::tibble(
          Comparison  = paste0(g1, " - ", g2),
          Median_Diff = med_diff,
          Adj_p_value = p_val,
          p_formatted = format_pval(p_val),
          Significant = p_val < alpha
        )
        idx <- idx + 1L
      }
    }
  }
  dplyr::bind_rows(rows)
}

# ------------------------------------------------------------------------------
# 3. CORE HYPOTHESIS TESTING & ANOVA ENGINE
# ------------------------------------------------------------------------------
run_hypothesis_engine <- function(df_raw,
                                  var_col,
                                  group_col,
                                  resolution = c("daily", "annual"),
                                  alpha = 0.05,
                                  year_range = NULL,
                                  exclude_2014 = FALSE,
                                  season_filter = "All",
                                  thin_10d = FALSE) {
  resolution <- match.arg(resolution)
  
  work <- df_raw
  if (!is.null(year_range) && length(year_range) == 2L) {
    work <- work %>% dplyr::filter(Year >= year_range[1L], Year <= year_range[2L])
  }
  if (isTRUE(exclude_2014)) {
    work <- work %>% dplyr::filter(Year < 2014L)
  }
  if (resolution == "daily" && !is.null(season_filter) && season_filter != "All") {
    work <- work %>% dplyr::filter(as.character(Season) == season_filter)
  }
  if (resolution == "daily" && isTRUE(thin_10d) && nrow(work) > 0L) {
    work <- work %>% dplyr::arrange(time) %>% dplyr::slice(seq(1L, dplyr::n(), by = 10L))
  }
  
  work <- work %>%
    dplyr::transmute(
      order_key = if (resolution == "daily") as.numeric(time) else as.numeric(Year),
      value     = as.numeric(.data[[var_col]]),
      group     = factor(as.character(.data[[group_col]]),
                         levels = if (is.factor(.data[[group_col]])) {
                           levels(.data[[group_col]])
                         } else {
                           sort(unique(as.character(.data[[group_col]])))
                         })
    ) %>%
    dplyr::filter(is.finite(value), !is.na(group)) %>%
    dplyr::mutate(group = droplevels(group)) %>%
    dplyr::arrange(order_key)
  
  n_total <- nrow(work)
  k <- nlevels(work$group)
  if (k < 2L) {
    stop("At least 2 non-empty groups are required after filtering (currently ", k, ").")
  }
  group_counts <- table(work$group)
  if (any(group_counts < 2L)) {
    bad_grps <- names(group_counts)[group_counts < 2L]
    stop("Every group needs >= 2 observations. Insufficient rows in: ",
         paste(bad_grps, collapse = ", "))
  }
  
  t_crit_alpha <- function(n_g) stats::qt(1 - alpha / 2, df = max(1, n_g - 1))
  
  desc_tbl <- work %>%
    dplyr::group_by(group) %>%
    dplyr::summarise(
      n       = dplyr::n(),
      Mean    = mean(value),
      SD      = stats::sd(value),
      SE      = SD / sqrt(n),
      CI_Low  = Mean - t_crit_alpha(n) * SE,
      CI_High = Mean + t_crit_alpha(n) * SE,
      Median  = stats::median(value),
      IQR     = stats::IQR(value),
      Min     = min(value),
      Max     = max(value),
      .groups = "drop"
    )
  
  # ---- 3A. Assumption Diagnostics ----
  meds <- tapply(work$value, work$group, stats::median)
  z_bf <- abs(work$value - as.numeric(meds[as.character(work$group)]))
  bf_res <- stats::oneway.test(z_bf ~ work$group, var.equal = TRUE)
  bf_p   <- as.numeric(bf_res$p.value)
  equal_var_ok <- !is.na(bf_p) && bf_p >= alpha
  
  aov_fit  <- stats::aov(value ~ group, data = work)
  resids   <- stats::residuals(aov_fit)
  fitted_v <- stats::fitted(aov_fit)
  mom <- calc_moments(resids)
  
  if (length(resids) > 5000L) {
    set.seed(3409L)
    sw_sample <- sample(resids, 5000L)
    sw_note <- "Subsampled n = 5,000 residuals (seed = 3409; Shapiro-Wilk limit)"
  } else {
    sw_sample <- resids
    sw_note <- paste0("Full sample (n = ", length(resids), ")")
  }
  sw_res <- stats::shapiro.test(sw_sample)
  sw_p   <- as.numeric(sw_res$p.value)
  norm_ok <- !is.na(sw_p) && sw_p >= alpha
  
  ac_vals  <- stats::acf(work$value, lag.max = min(10L, n_total - 1L), plot = FALSE)$acf
  lag1_acf <- as.numeric(ac_vals[2L])
  lb_lag   <- min(10L, max(1L, n_total - 1L))
  lb_res   <- stats::Box.test(work$value, lag = lb_lag, type = "Ljung-Box")
  lb_stat  <- as.numeric(lb_res$statistic)
  lb_p     <- as.numeric(lb_res$p.value)
  
  assumptions_tbl <- tibble::tibble(
    Check = c(
      "Variance Homogeneity (Brown-Forsythe)",
      "Residual Normality (Shapiro-Wilk)",
      "Residual Shape (Skewness / Excess Kurtosis)",
      paste0("Temporal Autocorrelation (Lag-1 ACF & Ljung-Box Q", lb_lag, ")")
    ),
    Statistic = c(
      sprintf("F = %.2f (df = %s)", as.numeric(bf_res$statistic),
              format_df(bf_res$parameter[1L], bf_res$parameter[2L])),
      sprintf("W = %.4f", as.numeric(sw_res$statistic)),
      sprintf("Skew = %+.3f | Ex. Kurt = %+.3f", mom$skew, mom$ex_kurt),
      sprintf("Lag-1 = %+.4f | Q(%d) = %.2f", lag1_acf, lb_lag, lb_stat)
    ),
    p_value = c(format_pval(bf_p), format_pval(sw_p), "N/A", format_pval(lb_p)),
    Status = c(
      if (equal_var_ok) "Met (equal variances plausible)" else "Violated (use Welch / non-parametric)",
      if (norm_ok) "Met (approx. normal)" else "Violated (note CLT if n is large)",
      if (!is.na(mom$skew) && abs(mom$skew) < 1) "Mild/low skew" else "Moderate/strong skew",
      if (!is.na(lb_p) && lb_p < alpha) "Strong autocorrelation (p-values inflated on daily data)" else "No significant lag dependence"
    ),
    Note = c(
      "Median-centered Levene test (equivalent to car::leveneTest)",
      sw_note,
      "Computed on full ANOVA residual vector",
      if (resolution == "daily" && !isTRUE(thin_10d)) "Try 10-day thinning or Annual tab for sensitivity" else "Reduced dependence setting"
    )
  )
  
  # ---- 3B. Omnibus / Two-Sample Tests (All 3 Side-by-Side) ----
  if (k == 2L) {
    lv <- levels(work$group)
    g1 <- work$value[work$group == lv[1L]]
    g2 <- work$value[work$group == lv[2L]]
    n1 <- length(g1); n2 <- length(g2)
    s1 <- stats::sd(g1); s2 <- stats::sd(g2)
    s_pooled  <- sqrt((((n1 - 1) * s1^2) + ((n2 - 1) * s2^2)) / (n1 + n2 - 2))
    cohens_d  <- if (s_pooled > 0) (mean(g1) - mean(g2)) / s_pooled else NA_real_
    mean_diff <- mean(g1) - mean(g2)
    med_diff  <- stats::median(g1) - stats::median(g2)
    diff_lbl  <- paste0(lv[1L], " - ", lv[2L])
    
    t_stud  <- stats::t.test(value ~ group, data = work, var.equal = TRUE,  conf.level = 1 - alpha)
    t_welch <- stats::t.test(value ~ group, data = work, var.equal = FALSE, conf.level = 1 - alpha)
    use_ci  <- n_total <= 10000L
    w_test  <- tryCatch(
      suppressWarnings(stats::wilcox.test(value ~ group, data = work,
                                          exact = FALSE, conf.int = use_ci, conf.level = 1 - alpha)),
      error = function(e) suppressWarnings(stats::wilcox.test(value ~ group, data = work,
                                                              exact = FALSE, conf.int = FALSE))
    )
    
    ci_stud  <- sprintf("[%.4f, %.4f]", t_stud$conf.int[1L],  t_stud$conf.int[2L])
    ci_welch <- sprintf("[%.4f, %.4f]", t_welch$conf.int[1L], t_welch$conf.int[2L])
    ci_wilc  <- if (!is.null(w_test$conf.int)) {
      sprintf("[%.4f, %.4f]", w_test$conf.int[1L], w_test$conf.int[2L])
    } else {
      "Not computed (n > 10,000)"
    }
    
    tests_tbl <- tibble::tibble(
      Test_Type  = c("Parametric (Equal Var)", "Parametric (Recommended)", "Non-Parametric"),
      Test_Name  = c("Student's t-test", "Welch's t-test", "Wilcoxon Rank-Sum (Mann-Whitney)"),
      Contrast   = c(diff_lbl, diff_lbl, diff_lbl),
      Estimate   = sprintf("%+.4f", c(mean_diff, mean_diff, med_diff)),
      CI         = c(ci_stud, ci_welch, ci_wilc),
      Statistic  = c(sprintf("t = %.3f", as.numeric(t_stud$statistic)),
                     sprintf("t = %.3f", as.numeric(t_welch$statistic)),
                     sprintf("W = %.0f", as.numeric(w_test$statistic))),
      df         = c(format_df(t_stud$parameter), format_df(t_welch$parameter), "N/A"),
      p_raw      = c(as.numeric(t_stud$p.value), as.numeric(t_welch$p.value), as.numeric(w_test$p.value)),
      p_value    = format_pval(c(t_stud$p.value, t_welch$p.value, w_test$p.value)),
      Effect     = c(sprintf("Cohen's d = %+.3f (%s)", cohens_d, interpret_cohens_d(cohens_d)),
                     sprintf("Cohen's d = %+.3f (%s)", cohens_d, interpret_cohens_d(cohens_d)),
                     sprintf("Median diff = %+.4f", med_diff)),
      Decision   = ifelse(c(t_stud$p.value, t_welch$p.value, w_test$p.value) < alpha,
                          "Reject H0", "Fail to reject H0")
    )
    
    recommended_key <- if (!equal_var_ok) "welch" else if (!norm_ok && n_total < 60L) "nonparam" else "classic"
    recommended_msg <- dplyr::case_when(
      recommended_key == "welch"    ~ "Welch's t-test (unequal variances detected by Brown-Forsythe).",
      recommended_key == "nonparam" ~ "Wilcoxon Rank-Sum (non-normal residuals with small sample size).",
      TRUE                          ~ "Student's or Welch's t-test (equal variance and normality assumptions met)."
    )
    
    posthoc_gh     <- tibble::tibble()
    posthoc_tukey  <- tibble::tibble()
    posthoc_wilc   <- tibble::tibble()
    effect_summary <- sprintf("Cohen's d = %+.3f (%s)", cohens_d, interpret_cohens_d(cohens_d))
    
  } else {
    aov_sum <- summary(aov_fit)[[1L]]
    ss_b <- aov_sum["group", "Sum Sq"]
    ss_w <- aov_sum["Residuals", "Sum Sq"]
    ms_w <- aov_sum["Residuals", "Mean Sq"]
    ss_t <- ss_b + ss_w
    eta2 <- ss_b / ss_t
    omega2 <- max(0, (ss_b - (k - 1) * ms_w) / (ss_t + ms_w))
    
    f_classic <- as.numeric(aov_sum["group", "F value"])
    df1_c     <- as.numeric(aov_sum["group", "Df"])
    df2_c     <- as.numeric(aov_sum["Residuals", "Df"])
    p_classic <- as.numeric(aov_sum["group", "Pr(>F)"])
    
    w_anova <- stats::oneway.test(value ~ group, data = work, var.equal = FALSE)
    f_welch <- as.numeric(w_anova$statistic)
    df1_w   <- as.numeric(w_anova$parameter[1L])
    df2_w   <- as.numeric(w_anova$parameter[2L])
    p_welch <- as.numeric(w_anova$p.value)
    
    kw_res <- stats::kruskal.test(value ~ group, data = work)
    kw_h   <- as.numeric(kw_res$statistic)
    kw_df  <- as.numeric(kw_res$parameter)
    kw_p   <- as.numeric(kw_res$p.value)
    eps2   <- min(1, max(0, (kw_h - k + 1) / (n_total - k)))
    
    tests_tbl <- tibble::tibble(
      Test_Type  = c("Parametric (Equal Var)", "Parametric (Recommended)", "Non-Parametric"),
      Test_Name  = c("Classic One-Way ANOVA", "Welch's One-Way ANOVA", "Kruskal-Wallis Rank Sum"),
      Contrast   = paste0("Omnibus (", k, " groups)"),
      Estimate   = "Global test",
      CI         = "See Post-Hoc tab",
      Statistic  = c(sprintf("F = %.2f", f_classic),
                     sprintf("F = %.2f", f_welch),
                     sprintf("H = %.2f", kw_h)),
      df         = c(format_df(df1_c, df2_c),
                     format_df(df1_w, df2_w),
                     format_df(kw_df)),
      p_raw      = c(p_classic, p_welch, kw_p),
      p_value    = format_pval(c(p_classic, p_welch, kw_p)),
      Effect     = c(sprintf("eta^2 = %.4f (%s); omega^2 = %.4f", eta2, interpret_eta2(eta2), omega2),
                     sprintf("Classic eta^2 = %.4f (%s)", eta2, interpret_eta2(eta2)),
                     sprintf("epsilon^2 = %.4f", eps2)),
      Decision   = ifelse(c(p_classic, p_welch, kw_p) < alpha,
                          "Reject H0", "Fail to reject H0")
    )
    
    recommended_key <- if (!equal_var_ok) "welch" else if (!norm_ok && n_total < 60L) "nonparam" else "classic"
    recommended_msg <- dplyr::case_when(
      recommended_key == "welch"    ~ "Welch's ANOVA + Games-Howell post-hoc (unequal variances detected).",
      recommended_key == "nonparam" ~ "Kruskal-Wallis + Holm-adjusted pairwise Wilcoxon (non-normal small sample).",
      TRUE                          ~ "Classic One-Way ANOVA + Tukey HSD (or Welch's ANOVA for extra robustness)."
    )
    
    posthoc_gh <- games_howell_pure_r(work, alpha = alpha)
    
    tk_mat <- stats::TukeyHSD(aov_fit, conf.level = 1 - alpha)[["group"]]
    posthoc_tukey <- as.data.frame(tk_mat) %>%
      tibble::rownames_to_column("Comparison") %>%
      tibble::as_tibble() %>%
      dplyr::transmute(
        Comparison  = Comparison,
        Diff        = diff,
        CI_Low      = lwr,
        CI_High     = upr,
        Adj_p_value = `p adj`,
        p_formatted = format_pval(`p adj`),
        Significant = `p adj` < alpha
      )
    
    posthoc_wilc   <- pairwise_wilcox_tbl(work, alpha = alpha)
    effect_summary <- sprintf("eta^2 = %.4f (%s) | epsilon^2 = %.4f", eta2, interpret_eta2(eta2), eps2)
  }
  
  h0_text <- if (k == 2L) {
    sprintf("H0: mu[%s] = mu[%s]   vs.   H1: mu[%s] != mu[%s] (alpha = %.3f)",
            levels(work$group)[1L], levels(work$group)[2L],
            levels(work$group)[1L], levels(work$group)[2L], alpha)
  } else {
    sprintf("H0: all %d group means are equal   vs.   H1: at least one group mean differs (alpha = %.3f)",
            k, alpha)
  }
  
  all_agree <- length(unique(tests_tbl$Decision)) == 1L
  
  list(
    data             = work,
    resids           = resids,
    fitted           = fitted_v,
    desc_tbl         = desc_tbl,
    assumptions_tbl  = assumptions_tbl,
    tests_tbl        = tests_tbl,
    posthoc_gh       = posthoc_gh,
    posthoc_tukey    = posthoc_tukey,
    posthoc_wilc     = posthoc_wilc,
    k                = k,
    n_total          = n_total,
    alpha            = alpha,
    var_col          = var_col,
    var_label        = unname(GA2_VAR_LABELS[var_col]),
    unit             = unname(GA2_VAR_UNITS[var_col]),
    group_col        = group_col,
    group_label      = unname(GA2_GROUP_LABELS[group_col]),
    resolution       = resolution,
    recommended_key  = recommended_key,
    recommended_msg  = recommended_msg,
    effect_summary   = effect_summary,
    h0_text          = h0_text,
    lag1_acf         = lag1_acf,
    lb_p             = lb_p,
    all_agree        = all_agree
  )
}

# ------------------------------------------------------------------------------
# 4. TWO-WAY INTERACTION ANOVA (SEASON x DECADE / PRE-POST 1980)
# ------------------------------------------------------------------------------
run_twoway_interaction <- function(daily_df,
                                   var_col,
                                   era_col = "Period_1980",
                                   season_col = "Season",
                                   year_range = NULL,
                                   exclude_2014 = FALSE,
                                   alpha = 0.05) {
  work <- daily_df
  if (!is.null(year_range) && length(year_range) == 2L) {
    work <- work %>% dplyr::filter(Year >= year_range[1L], Year <= year_range[2L])
  }
  if (isTRUE(exclude_2014)) work <- work %>% dplyr::filter(Year < 2014L)
  
  work <- work %>%
    dplyr::transmute(
      value  = as.numeric(.data[[var_col]]),
      season = droplevels(factor(as.character(.data[[season_col]]),
                                 levels = if (season_col == "Season") GA2_SEASON3_LEVELS else GA2_SEASON2_LEVELS)),
      era    = droplevels(factor(as.character(.data[[era_col]]),
                                 levels = if (era_col == "Period_1980") GA2_PERIOD_LEVELS else GA2_DECADE_LEVELS))
    ) %>%
    dplyr::filter(is.finite(value), !is.na(season), !is.na(era))
  
  if (nlevels(work$season) < 2L || nlevels(work$era) < 2L) {
    stop("Two-way ANOVA requires at least 2 levels for both Season and Era.")
  }
  cell_n <- table(work$season, work$era)
  if (any(cell_n < 2L)) {
    stop("Every Season x Era cell must contain >= 2 observations. Widen the year range.")
  }
  
  fit <- stats::lm(value ~ season * era, data = work)
  
  if (requireNamespace("car", quietly = TRUE)) {
    ss_type <- "Type II SS (car::Anova)"
    raw_tbl <- as.data.frame(car::Anova(fit, type = "II")) %>%
      tibble::rownames_to_column("Term")
  } else {
    ss_type <- "Type I sequential SS (install 'car' for Type II)"
    raw_tbl <- as.data.frame(stats::anova(fit)) %>%
      tibble::rownames_to_column("Term")
  }
  
  aov_tbl <- raw_tbl %>%
    dplyr::transmute(
      Term     = dplyr::recode(Term,
                               "season"     = season_col,
                               "era"        = era_col,
                               "season:era" = paste0(season_col, " : ", era_col)),
      Sum_Sq   = round(`Sum Sq`, 2),
      df       = as.integer(Df),
      F_value  = ifelse(is.na(`F value`), "—", sprintf("%.2f", `F value`)),
      p_value  = ifelse(is.na(`Pr(>F)`), "—", format_pval(`Pr(>F)`)),
      Decision = ifelse(is.na(`Pr(>F)`), "—",
                        ifelse(`Pr(>F)` < alpha, "Significant", "Not sig."))
    )
  
  cell_summary <- work %>%
    dplyr::group_by(season, era) %>%
    dplyr::summarise(
      n       = dplyr::n(),
      Mean    = mean(value),
      SE      = stats::sd(value) / sqrt(n),
      CI_Low  = Mean - stats::qt(1 - alpha / 2, df = n - 1) * SE,
      CI_High = Mean + stats::qt(1 - alpha / 2, df = n - 1) * SE,
      .groups = "drop"
    )
  
  list(
    aov_tbl      = aov_tbl,
    cell_summary = cell_summary,
    ss_type      = ss_type,
    var_label    = unname(GA2_VAR_LABELS[var_col]),
    unit         = unname(GA2_VAR_UNITS[var_col]),
    era_col      = era_col,
    season_col   = season_col
  )
}

# ------------------------------------------------------------------------------
# 5. BATCH REPORT TABLE EXPORTER (FOR 5-PAGE RMARKDOWN / LATEX REPORT)
# ------------------------------------------------------------------------------
export_ga2_anova_tables <- function(out_dir = "GA2_Climate_Outputs/ANOVA_Tables", alpha = 0.05) {
  bundle <- load_ga2_climate_data()
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  specs <- list(
    list(res = "daily",  var = "Tair_C",         grp = "Season",       thin = FALSE, tag = "Daily_Tair_Season3"),
    list(res = "daily",  var = "Wind_ms",        grp = "Season",       thin = FALSE, tag = "Daily_Wind_Season3"),
    list(res = "daily",  var = "Psurf_hPa",      grp = "Season",       thin = FALSE, tag = "Daily_Psurf_Season3"),
    list(res = "daily",  var = "Tair_C",         grp = "Season_2",     thin = FALSE, tag = "Daily_Tair_Season2"),
    list(res = "daily",  var = "Wind_ms",        grp = "Season_2",     thin = FALSE, tag = "Daily_Wind_Season2"),
    list(res = "daily",  var = "Psurf_hPa",      grp = "Season_2",     thin = FALSE, tag = "Daily_Psurf_Season2"),
    list(res = "daily",  var = "Tair_C",         grp = "Decade_Label", thin = FALSE, tag = "Daily_Tair_Decade"),
    list(res = "daily",  var = "Wind_ms",        grp = "Decade_Label", thin = FALSE, tag = "Daily_Wind_Decade"),
    list(res = "daily",  var = "Psurf_hPa",      grp = "Decade_Label", thin = FALSE, tag = "Daily_Psurf_Decade"),
    list(res = "daily",  var = "Tair_C",         grp = "Period_1980",  thin = TRUE,  tag = "Thinned10d_Tair_PrePost1980"),
    list(res = "daily",  var = "Wind_ms",        grp = "Period_1980",  thin = TRUE,  tag = "Thinned10d_Wind_PrePost1980"),
    list(res = "daily",  var = "Psurf_hPa",      grp = "Period_1980",  thin = TRUE,  tag = "Thinned10d_Psurf_PrePost1980"),
    list(res = "annual", var = "Tair_C_Mean",    grp = "Period_1980",  thin = FALSE, tag = "Annual_Tair_PrePost1980"),
    list(res = "annual", var = "Wind_ms_Mean",   grp = "Period_1980",  thin = FALSE, tag = "Annual_Wind_PrePost1980"),
    list(res = "annual", var = "Psurf_hPa_Mean", grp = "Period_1980",  thin = FALSE, tag = "Annual_Psurf_PrePost1980"),
    list(res = "annual", var = "Tair_C_Mean",    grp = "Decade_Label", thin = FALSE, tag = "Annual_Tair_Decade"),
    list(res = "annual", var = "Wind_ms_Mean",   grp = "Decade_Label", thin = FALSE, tag = "Annual_Wind_Decade"),
    list(res = "annual", var = "Psurf_hPa_Mean", grp = "Decade_Label", thin = FALSE, tag = "Annual_Psurf_Decade")
  )
  
  omni_all <- list(); asm_all <- list(); gh_all <- list(); desc_all <- list()
  
  for (i in seq_along(specs)) {
    sp <- specs[[i]]
    df_src <- if (sp$res == "daily") bundle$daily else bundle$annual
    r <- run_hypothesis_engine(df_src, sp$var, sp$grp, resolution = sp$res,
                               alpha = alpha, thin_10d = sp$thin)
    omni_all[[i]] <- r$tests_tbl %>% dplyr::mutate(Scenario = sp$tag, n_total = r$n_total, .before = 1L)
    asm_all[[i]]  <- r$assumptions_tbl %>% dplyr::mutate(Scenario = sp$tag, .before = 1L)
    desc_all[[i]] <- r$desc_tbl %>% dplyr::mutate(Scenario = sp$tag, Variable = sp$var, .before = 1L)
    if (nrow(r$posthoc_gh) > 0L) {
      gh_all[[i]] <- r$posthoc_gh %>%
        dplyr::mutate(Scenario = sp$tag, p_formatted = format_pval(Adj_p_value), .before = 1L)
    }
  }
  
  readr::write_csv(dplyr::bind_rows(omni_all), file.path(out_dir, "anova_omnibus_results_ga2.csv"))
  readr::write_csv(dplyr::bind_rows(asm_all),  file.path(out_dir, "anova_assumptions_acf_ga2.csv"))
  readr::write_csv(dplyr::bind_rows(gh_all),   file.path(out_dir, "anova_posthoc_games_howell_ga2.csv"))
  readr::write_csv(dplyr::bind_rows(desc_all), file.path(out_dir, "anova_descriptive_by_group_ga2.csv"))
  
  cat("Exported 4 report-ready ANOVA CSV tables to:", normalizePath(out_dir, winslash = "/"), "\n")
  invisible(out_dir)
}

# ------------------------------------------------------------------------------
# 6. REUSABLE SHINYR MODULE UI & SERVER
# ------------------------------------------------------------------------------
anova_ui <- function(id) {
  ns <- NS(id)
  
  tagList(
    tags$style(HTML(paste0("
      #", ns("kpi_row"), " { margin-bottom: 14px; }
      #", ns("kpi_row"), " > .shiny-html-output { display: flex; flex-wrap: wrap; gap: 12px; width: 100%; }
      .ga2-kpi { flex: 1 1 180px; background: #f8fafc; border: 1px solid #cbd5e1;
                 border-left: 4px solid #21918c; border-radius: 6px; padding: 10px 14px; }
      .ga2-kpi-label { font-size: 11px; text-transform: uppercase; letter-spacing: 0.04em;
                       color: #475569; font-weight: 600; }
      .ga2-kpi-val { font-size: 18px; font-weight: 700; color: #0f172a; margin-top: 2px; }
      .ga2-kpi-sub { font-size: 11px; color: #64748b; margin-top: 2px; }
      .ga2-rec-box { background: #eff6ff; border: 1px solid #bfdbfe; border-left: 4px solid #440154;
                     border-radius: 6px; padding: 10px 14px; margin-bottom: 12px; font-size: 13px; }
      .ga2-hyp-box { background: #ffffff; border: 1px solid #e2e8f0; border-radius: 6px;
                     padding: 8px 12px; margin-bottom: 12px; font-family: monospace; font-size: 12.5px; }
    "))),
    
    sidebarLayout(
      sidebarPanel(
        width = 3,
        h4("Inference Controls", style = "margin-top:0; font-weight:700; color:#440154;"),
        radioButtons(
          ns("resolution"), "Data Resolution:",
          choices = c("Daily (n <= 23,740)" = "daily",
                      "Annual Summary (n <= 65)" = "annual"),
          selected = "daily"
        ),
        uiOutput(ns("var_ui")),
        uiOutput(ns("group_ui")),
        sliderInput(ns("year_range"), "Year Range:",
                    min = 1950, max = 2014, value = c(1950, 2014),
                    step = 1, sep = "", ticks = FALSE),
        conditionalPanel(
          condition = sprintf("input['%s'] == 'daily'", ns("resolution")),
          selectInput(
            ns("season_filter"), "Filter to Monsoon Subset:",
            choices = c("All Seasons" = "All", GA2_SEASON3_LEVELS),
            selected = "All"
          ),
          checkboxInput(ns("thin_10d"), "10-Day Thinning (reduce lag ACF)", value = FALSE)
        ),
        checkboxInput(ns("exclude_2014"), "Exclude incomplete year 2014 (364 days)", value = FALSE),
        selectInput(
          ns("alpha"), "Significance Level (alpha):",
          choices = c("0.01 (99% CI)" = 0.01, "0.05 (95% CI)" = 0.05, "0.10 (90% CI)" = 0.10),
          selected = 0.05
        ),
        hr(),
        h5("Two-Way Interaction Controls", style = "font-weight:600;"),
        selectInput(ns("twoway_season"), "Season Factor:",
                    choices = c("3 Monsoon Regimes (Season)" = "Season",
                                "2 Binary Seasons (Season_2)" = "Season_2"),
                    selected = "Season"),
        selectInput(ns("twoway_era"), "Time/Era Factor:",
                    choices = c("Pre- vs Post-1980" = "Period_1980",
                                "Decade (1950s-2010s)" = "Decade_Label"),
                    selected = "Period_1980"),
        hr(),
        downloadButton(ns("dl_results"), "Download Results CSV", class = "btn-sm btn-block")
      ),
      
      mainPanel(
        width = 9,
        uiOutput(ns("hyp_banner")),
        uiOutput(ns("rec_banner")),
        div(id = ns("kpi_row"), uiOutput(ns("kpi_cards"))),
        
        tabsetPanel(
          id = ns("subtabs"),
          type = "tabs",
          
          tabPanel(
            "1. Test Results & Distribution",
            br(),
            plotlyOutput(ns("dist_plot"), height = "420px"),
            br(),
            h5("Side-by-Side Comparison (Classic vs. Welch vs. Non-Parametric)", style = "font-weight:700;"),
            DTOutput(ns("tests_table")),
            br(),
            h5("Descriptive Statistics by Group", style = "font-weight:700;"),
            DTOutput(ns("desc_table"))
          ),
          
          tabPanel(
            "2. Post-Hoc Comparisons",
            br(),
            uiOutput(ns("posthoc_note")),
            radioButtons(
              ns("posthoc_method"), "Post-Hoc Procedure (for k >= 3 groups):",
              choices = c("Games-Howell (unequal variances)" = "gh",
                          "Tukey HSD (equal variances)"      = "tukey",
                          "Pairwise Wilcoxon (Holm-adj)"     = "wilcox"),
              selected = "gh", inline = TRUE
            ),
            plotlyOutput(ns("posthoc_plot"), height = "390px"),
            br(),
            DTOutput(ns("posthoc_table"))
          ),
          
          tabPanel(
            "3. Assumptions & Autocorrelation",
            br(),
            h5("Formal Diagnostic Checks", style = "font-weight:700;"),
            DTOutput(ns("assumptions_table")),
            br(),
            fluidRow(
              column(6, plotlyOutput(ns("qq_plot"), height = "350px")),
              column(6, plotlyOutput(ns("acf_plot"), height = "350px"))
            )
          ),
          
          tabPanel(
            "4. Two-Way Interaction (Season x Era)",
            br(),
            uiOutput(ns("twoway_subtitle")),
            plotlyOutput(ns("twoway_plot"), height = "400px"),
            br(),
            DTOutput(ns("twoway_table"))
          )
        )
      )
    )
  )
}

anova_server <- function(id, daily_data, annual_data) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns
    
    daily_r  <- reactive({ if (is.reactive(daily_data)) daily_data() else daily_data })
    annual_r <- reactive({ if (is.reactive(annual_data)) annual_data() else annual_data })
    
    output$var_ui <- renderUI({
      if (input$resolution == "daily") {
        selectInput(ns("var_col"), "Climate Variable:", choices = GA2_DAILY_VARS, selected = "Tair_C")
      } else {
        selectInput(ns("var_col"), "Annual Climate Metric:", choices = GA2_ANNUAL_VARS, selected = "Tair_C_Mean")
      }
    })
    
    output$group_ui <- renderUI({
      if (input$resolution == "daily") {
        selectInput(
          ns("group_col"), "Grouping Factor:",
          choices = c("Monsoon Regime (3 Seasons)"     = "Season",
                      "Binary Season (2 Seasons)"      = "Season_2",
                      "Decade (1950s-2010s)"           = "Decade_Label",
                      "Climate Period (Pre/Post-1980)" = "Period_1980",
                      "Calendar Month (Jan-Dec)"       = "Month_Label"),
          selected = "Season"
        )
      } else {
        selectInput(
          ns("group_col"), "Grouping Factor:",
          choices = c("Climate Period (Pre/Post-1980)" = "Period_1980",
                      "Decade (1950s-2010s)"           = "Decade_Label"),
          selected = "Period_1980"
        )
      }
    })
    
    engine_res <- reactive({
      req(input$resolution, input$var_col, input$group_col, input$year_range, input$alpha)
      
      valid_vars <- if (input$resolution == "daily") unname(GA2_DAILY_VARS) else unname(GA2_ANNUAL_VARS)
      valid_grps <- if (input$resolution == "daily") {
        c("Season", "Season_2", "Decade_Label", "Period_1980", "Month_Label")
      } else {
        c("Period_1980", "Decade_Label")
      }
      req(input$var_col %in% valid_vars, input$group_col %in% valid_grps)
      
      df_src <- if (input$resolution == "daily") daily_r() else annual_r()
      sf <- if (input$resolution == "daily" && !is.null(input$season_filter)) input$season_filter else "All"
      th <- if (input$resolution == "daily" && !is.null(input$thin_10d)) isTRUE(input$thin_10d) else FALSE
      
      res_obj <- tryCatch(
        run_hypothesis_engine(
          df_raw        = df_src,
          var_col       = input$var_col,
          group_col     = input$group_col,
          resolution    = input$resolution,
          alpha         = as.numeric(input$alpha),
          year_range    = input$year_range,
          exclude_2014  = isTRUE(input$exclude_2014),
          season_filter = sf,
          thin_10d      = th
        ),
        error = function(e) e
      )
      validate(need(!inherits(res_obj, "error"),
                    if (inherits(res_obj, "error")) conditionMessage(res_obj) else "Invalid selection."))
      res_obj
    })
    
    # ---- Banners & KPI Cards ----
    output$hyp_banner <- renderUI({
      r <- engine_res()
      div(class = "ga2-hyp-box", strong("Formal Hypotheses: "), r$h0_text)
    })
    
    output$rec_banner <- renderUI({
      r <- engine_res()
      agree_tag <- if (r$all_agree) {
        span("All 3 tests agree.", style = "color:#047857; font-weight:600;")
      } else {
        span("Tests disagree - inspect assumptions & sample size!", style = "color:#b45309; font-weight:700;")
      }
      div(class = "ga2-rec-box",
          strong("Recommended Test: "), r$recommended_msg, " ", agree_tag)
    })
    
    output$kpi_cards <- renderUI({
      r <- engine_res()
      row_idx <- switch(r$recommended_key, classic = 1L, welch = 2L, nonparam = 3L, 2L)
      rec_row <- r$tests_tbl[row_idx, ]
      
      tagList(
        div(class = "ga2-kpi",
            div(class = "ga2-kpi-label", "Sample Size"),
            div(class = "ga2-kpi-val", format(r$n_total, big.mark = ",")),
            div(class = "ga2-kpi-sub", paste0(r$k, " groups | ", r$resolution))),
        div(class = "ga2-kpi",
            div(class = "ga2-kpi-label", rec_row$Test_Name),
            div(class = "ga2-kpi-val", rec_row$Statistic),
            div(class = "ga2-kpi-sub", paste0("df = ", rec_row$df))),
        div(class = "ga2-kpi",
            div(class = "ga2-kpi-label", "p-value / Decision"),
            div(class = "ga2-kpi-val", rec_row$p_value),
            div(class = "ga2-kpi-sub", rec_row$Decision)),
        div(class = "ga2-kpi",
            div(class = "ga2-kpi-label", "Lag-1 ACF (Dependence)"),
            div(class = "ga2-kpi-val", sprintf("%+.3f", r$lag1_acf)),
            div(class = "ga2-kpi-sub", r$effect_summary))
      )
    })
    
    # ---- Tab 1: Native Plotly Violin + Box + Mean/CI ----
    output$dist_plot <- renderPlotly({
      r <- engine_res()
      groups  <- levels(r$data$group)
      pal_use <- ga2_viridis_pal(length(groups))
      
      plt <- plotly::plot_ly()
      for (i in seq_along(groups)) {
        g_name <- groups[i]
        sub_df <- r$data[r$data$group == g_name, , drop = FALSE]
        if (nrow(sub_df) > 0L) {
          plt <- plotly::add_trace(
            plt,
            x = rep(g_name, nrow(sub_df)),
            y = sub_df$value,
            type = "violin",
            name = g_name,
            fillcolor = pal_use[i],
            opacity = 0.65,
            line = list(color = "#1e293b", width = 1),
            box = list(
              visible = TRUE,
              fillcolor = "rgba(255,255,255,0.8)",
              line = list(color = "#1e293b", width = 1.2)
            ),
            meanline = list(visible = FALSE),
            points = FALSE,
            showlegend = FALSE,
            hoverinfo = "y+name"
          )
        }
      }
      
      plt %>%
        plotly::add_trace(
          type = "scatter",
          mode = "markers",
          x = as.character(r$desc_tbl$group),
          y = r$desc_tbl$Mean,
          name = paste0("Mean (", round((1 - r$alpha) * 100), "% CI)"),
          marker = list(
            symbol = "diamond", size = 9, color = "#d97706",
            line = list(color = "#111827", width = 1)
          ),
          error_y = list(
            type = "data",
            symmetric = FALSE,
            array = r$desc_tbl$CI_High - r$desc_tbl$Mean,
            arrayminus = r$desc_tbl$Mean - r$desc_tbl$CI_Low,
            color = "#111827",
            thickness = 1.8,
            width = 6
          ),
          hovertemplate = paste0("<b>%{x}</b><br>Mean: %{y:.3f} ", r$unit, "<extra></extra>"),
          showlegend = TRUE
        ) %>%
        plotly::layout(
          title = list(text = paste0(r$var_label, " by ", r$group_label), x = 0.02),
          xaxis = list(
            title = r$group_label,
            type = "category",
            categoryorder = "array",
            categoryarray = groups,
            tickangle = if (r$k > 3L) -20 else 0
          ),
          yaxis = list(title = r$var_label),
          legend = list(orientation = "h", x = 0, y = -0.22),
          margin = list(t = 50, b = 85),
          plot_bgcolor = "#ffffff",
          paper_bgcolor = "#ffffff"
        )
    })
    
    output$tests_table <- renderDT({
      r <- engine_res()
      disp <- r$tests_tbl %>%
        dplyr::select(Type = Test_Type, Test = Test_Name, Contrast, Estimate, CI,
                      Statistic, df, `p-value` = p_value, `Effect Size` = Effect, Decision)
      DT::datatable(disp, rownames = FALSE, options = list(dom = "t", scrollX = TRUE)) %>%
        DT::formatStyle("Decision",
                        color = DT::styleEqual(c("Reject H0", "Fail to reject H0"),
                                               c("#047857", "#475569")),
                        fontWeight = "bold")
    })
    
    output$desc_table <- renderDT({
      r <- engine_res()
      disp <- r$desc_tbl %>%
        dplyr::mutate(dplyr::across(c(Mean, SD, SE, CI_Low, CI_High, Median, IQR, Min, Max),
                                    ~ round(.x, 4)))
      DT::datatable(disp, rownames = FALSE,
                    options = list(dom = "t", pageLength = 15, scrollX = TRUE))
    })
    
    # ---- Tab 2: Post-Hoc Comparisons (Native Plotly) ----
    output$posthoc_note <- renderUI({
      r <- engine_res()
      if (r$k == 2L) {
        div(class = "ga2-rec-box",
            "Only 2 groups are present (", strong(paste(levels(r$data$group), collapse = " vs. ")),
            "), so no multiple-comparison adjustment is needed. See Tab 1 for the exact two-sample test and CI.")
      } else {
        NULL
      }
    })
    
    active_posthoc <- reactive({
      r <- engine_res()
      req(r$k >= 3L, input$posthoc_method)
      switch(input$posthoc_method,
             gh     = list(tbl = r$posthoc_gh %>% dplyr::mutate(p_formatted = format_pval(Adj_p_value)),
                           label = "Games-Howell (simultaneous CI, Welch-Satterthwaite df)", has_ci = TRUE),
             tukey  = list(tbl = r$posthoc_tukey,
                           label = "Tukey HSD (simultaneous CI, pooled variance)", has_ci = TRUE),
             wilcox = list(tbl = r$posthoc_wilc,
                           label = "Pairwise Wilcoxon Rank-Sum (Holm-adjusted p-value)", has_ci = FALSE))
    })
    
    output$posthoc_plot <- renderPlotly({
      r <- engine_res()
      validate(need(
        r$k >= 3L,
        "Select a grouping factor with 3 or more groups (e.g., Monsoon Regime or Decade) to inspect post-hoc plots."
      ))
      ph <- active_posthoc()
      df_ph <- ph$tbl
      req(nrow(df_ph) > 0L)
      
      if (isTRUE(ph$has_ci)) {
        df_ph <- df_ph %>%
          dplyr::mutate(Sig_Label = ifelse(Significant, "Significant", "Not Significant")) %>%
          dplyr::arrange(Diff)
        comp_order <- df_ph$Comparison
        
        plt <- plotly::plot_ly()
        for (lbl_info in list(
          list(lbl = "Significant", col = "#440154"),
          list(lbl = "Not Significant", col = "#94a3b8")
        )) {
          sub_df <- df_ph[df_ph$Sig_Label == lbl_info$lbl, , drop = FALSE]
          if (nrow(sub_df) > 0L) {
            plt <- plt %>%
              plotly::add_trace(
                type = "scatter",
                mode = "markers",
                x = sub_df$Diff,
                y = sub_df$Comparison,
                name = lbl_info$lbl,
                marker = list(size = 9, color = lbl_info$col),
                error_x = list(
                  type = "data",
                  symmetric = FALSE,
                  array = sub_df$CI_High - sub_df$Diff,
                  arrayminus = sub_df$Diff - sub_df$CI_Low,
                  color = lbl_info$col,
                  thickness = 2,
                  width = 5
                ),
                text = sprintf(
                  "<b>%s</b><br>Diff: %+.4f %s<br>CI: [%.4f, %.4f]<br>Adj. p: %s",
                  sub_df$Comparison, sub_df$Diff, r$unit,
                  sub_df$CI_Low, sub_df$CI_High, sub_df$p_formatted
                ),
                hoverinfo = "text"
              )
          }
        }
        
        plt %>%
          plotly::layout(
            title = list(text = paste0("Pairwise Mean Differences - ", ph$label), x = 0.02),
            xaxis = list(title = paste0("Difference (", r$unit, ")"), zeroline = FALSE),
            yaxis = list(
              title = "",
              type = "category",
              categoryorder = "array",
              categoryarray = comp_order
            ),
            shapes = list(list(
              type = "line", x0 = 0, x1 = 0, y0 = 0, y1 = 1,
              xref = "x", yref = "paper",
              line = list(color = "#334155", width = 1.2, dash = "dash")
            )),
            legend = list(orientation = "h", x = 0, y = -0.22),
            margin = list(l = 220, t = 50, b = 70),
            plot_bgcolor = "#ffffff",
            paper_bgcolor = "#ffffff"
          )
      } else {
        df_ph <- df_ph %>%
          dplyr::mutate(
            neg_log_p = -log10(pmax(Adj_p_value, 1e-300)),
            Sig_Label = ifelse(Significant, "Significant", "Not Significant")
          ) %>%
          dplyr::arrange(neg_log_p)
        comp_order <- df_ph$Comparison
        thr_x <- -log10(r$alpha)
        
        plt <- plotly::plot_ly()
        for (lbl_info in list(
          list(lbl = "Significant", col = "#21918c"),
          list(lbl = "Not Significant", col = "#94a3b8")
        )) {
          sub_df <- df_ph[df_ph$Sig_Label == lbl_info$lbl, , drop = FALSE]
          if (nrow(sub_df) > 0L) {
            plt <- plt %>%
              plotly::add_trace(
                type = "bar",
                orientation = "h",
                x = sub_df$neg_log_p,
                y = sub_df$Comparison,
                name = lbl_info$lbl,
                marker = list(color = lbl_info$col),
                text = sprintf(
                  "<b>%s</b><br>Median diff: %+.4f %s<br>Holm p: %s",
                  sub_df$Comparison, sub_df$Median_Diff, r$unit, sub_df$p_formatted
                ),
                hoverinfo = "text"
              )
          }
        }
        
        plt %>%
          plotly::layout(
            title = list(text = ph$label, x = 0.02),
            xaxis = list(title = "-log10(Holm-adjusted p-value)"),
            yaxis = list(
              title = "",
              type = "category",
              categoryorder = "array",
              categoryarray = comp_order
            ),
            barmode = "overlay",
            shapes = list(list(
              type = "line", x0 = thr_x, x1 = thr_x, y0 = 0, y1 = 1,
              xref = "x", yref = "paper",
              line = list(color = "#334155", width = 1.2, dash = "dash")
            )),
            legend = list(orientation = "h", x = 0, y = -0.22),
            margin = list(l = 220, t = 50, b = 70),
            plot_bgcolor = "#ffffff",
            paper_bgcolor = "#ffffff"
          )
      }
    })
    
    output$posthoc_table <- renderDT({
      r <- engine_res()
      req(r$k >= 3L)
      ph <- active_posthoc()
      disp <- ph$tbl %>%
        dplyr::mutate(dplyr::across(where(is.numeric), ~ round(.x, 4))) %>%
        dplyr::select(-dplyr::any_of("Adj_p_value")) %>%
        dplyr::rename(`Adj. p-value` = p_formatted)
      DT::datatable(disp, rownames = FALSE, options = list(pageLength = 15, scrollX = TRUE)) %>%
        DT::formatStyle("Significant",
                        color = DT::styleEqual(c(TRUE, FALSE), c("#047857", "#64748b")),
                        fontWeight = "bold")
    })
    
    # ---- Tab 3: Assumptions & Diagnostics (Native Plotly Q-Q & ACF) ----
    output$assumptions_table <- renderDT({
      r <- engine_res()
      DT::datatable(r$assumptions_tbl, rownames = FALSE,
                    options = list(dom = "t", scrollX = TRUE))
    })
    
    output$qq_plot <- renderPlotly({
      r <- engine_res()
      res_full <- r$resids
      q_y <- stats::quantile(res_full, probs = c(0.25, 0.75), names = FALSE)
      q_x <- stats::qnorm(c(0.25, 0.75))
      qq_slope <- diff(q_y) / diff(q_x)
      qq_int   <- q_y[1L] - qq_slope * q_x[1L]
      
      if (length(res_full) > 2000L) {
        set.seed(3409L)
        res_plot <- sample(res_full, 2000L)
        sub_note <- " (2,000-pt sample)"
      } else {
        res_plot <- res_full
        sub_note <- ""
      }
      qq_coords <- stats::qqnorm(res_plot, plot.it = FALSE)
      x_rng <- range(qq_coords$x, na.rm = TRUE)
      
      plotly::plot_ly() %>%
        plotly::add_trace(
          type = "scatter",
          mode = "markers",
          x = qq_coords$x,
          y = qq_coords$y,
          name = "Residuals",
          marker = list(size = 4.5, color = "rgba(59, 82, 139, 0.45)"),
          hovertemplate = "Theoretical: %{x:.3f}<br>Residual: %{y:.3f}<extra></extra>"
        ) %>%
        plotly::add_trace(
          type = "scatter",
          mode = "lines",
          x = x_rng,
          y = qq_int + qq_slope * x_rng,
          name = "Normal Q-Q Line",
          line = list(color = "#d97706", width = 2),
          hoverinfo = "skip"
        ) %>%
        plotly::layout(
          title = list(text = paste0("Residual Q-Q Plot", sub_note), x = 0.02),
          xaxis = list(title = "Theoretical Normal Quantiles"),
          yaxis = list(title = "ANOVA Residuals"),
          legend = list(orientation = "h", x = 0, y = -0.22),
          margin = list(t = 45, b = 65),
          plot_bgcolor = "#ffffff",
          paper_bgcolor = "#ffffff"
        )
    })
    
    output$acf_plot <- renderPlotly({
      r <- engine_res()
      max_lag <- min(30L, r$n_total - 1L)
      ac_obj  <- stats::acf(r$data$value, lag.max = max_lag, plot = FALSE)
      lags    <- as.integer(ac_obj$lag[-1L])
      acf_val <- as.numeric(ac_obj$acf[-1L])
      ci_bnd  <- 1.96 / sqrt(r$n_total)
      
      seg_x <- as.numeric(rbind(lags, lags, NA_real_))
      seg_y <- as.numeric(rbind(rep(0, length(lags)), acf_val, NA_real_))
      y_min <- min(-0.2, min(acf_val, na.rm = TRUE) - 0.08, -ci_bnd - 0.05)
      y_max <- max(1.05, max(acf_val, na.rm = TRUE) + 0.05, ci_bnd + 0.05)
      
      plotly::plot_ly() %>%
        plotly::add_trace(
          type = "scatter",
          mode = "lines",
          x = seg_x,
          y = seg_y,
          showlegend = FALSE,
          line = list(color = "#21918c", width = 2.5),
          hoverinfo = "skip"
        ) %>%
        plotly::add_trace(
          type = "scatter",
          mode = "markers",
          x = lags,
          y = acf_val,
          name = "ACF",
          marker = list(color = "#440154", size = 6),
          hovertemplate = "Lag %{x}<br>ACF: %{y:.4f}<extra></extra>"
        ) %>%
        plotly::layout(
          title = list(text = paste0("ACF (", r$resolution, ", 95% white-noise bands)"), x = 0.02),
          xaxis = list(title = "Lag", dtick = if (max_lag > 15L) 5 else 2),
          yaxis = list(title = "Autocorrelation", range = c(y_min, y_max)),
          shapes = list(
            list(type = "line", x0 = 0, x1 = max_lag + 0.5, y0 = 0, y1 = 0,
                 line = list(color = "#334155", width = 1)),
            list(type = "line", x0 = 0, x1 = max_lag + 0.5, y0 = ci_bnd, y1 = ci_bnd,
                 line = list(color = "#d97706", width = 1.2, dash = "dash")),
            list(type = "line", x0 = 0, x1 = max_lag + 0.5, y0 = -ci_bnd, y1 = -ci_bnd,
                 line = list(color = "#d97706", width = 1.2, dash = "dash"))
          ),
          showlegend = FALSE,
          margin = list(t = 45, b = 55),
          plot_bgcolor = "#ffffff",
          paper_bgcolor = "#ffffff"
        )
    })
    
    # ---- Tab 4: Two-Way Interaction (Native Plotly) ----
    twoway_res <- reactive({
      req(input$twoway_season, input$twoway_era, input$year_range, input$alpha)
      var_use <- if (input$resolution == "daily" && input$var_col %in% unname(GA2_DAILY_VARS)) {
        input$var_col
      } else {
        "Tair_C"
      }
      res_tw <- tryCatch(
        run_twoway_interaction(
          daily_df     = daily_r(),
          var_col      = var_use,
          era_col      = input$twoway_era,
          season_col   = input$twoway_season,
          year_range   = input$year_range,
          exclude_2014 = isTRUE(input$exclude_2014),
          alpha        = as.numeric(input$alpha)
        ),
        error = function(e) e
      )
      validate(need(!inherits(res_tw, "error"),
                    if (inherits(res_tw, "error")) conditionMessage(res_tw) else "Invalid selection."))
      res_tw
    })
    
    output$twoway_subtitle <- renderUI({
      tw <- twoway_res()
      div(class = "ga2-rec-box",
          strong("Model: "), tw$var_label, " ~ ", tw$season_col, " * ", tw$era_col,
          " | ", em(tw$ss_type))
    })
    
    output$twoway_plot <- renderPlotly({
      tw <- twoway_res()
      cs <- tw$cell_summary
      era_lvls    <- levels(cs$era)
      season_lvls <- levels(cs$season)
      pal_use     <- ga2_viridis_pal(length(season_lvls))
      
      plt <- plotly::plot_ly()
      for (i in seq_along(season_lvls)) {
        s_name <- season_lvls[i]
        sub_df <- cs %>%
          dplyr::filter(as.character(season) == s_name) %>%
          dplyr::arrange(era)
        if (nrow(sub_df) > 0L) {
          plt <- plt %>%
            plotly::add_trace(
              type = "scatter",
              mode = "lines+markers",
              x = as.character(sub_df$era),
              y = sub_df$Mean,
              name = s_name,
              line = list(color = pal_use[i], width = 2.5),
              marker = list(color = pal_use[i], size = 8),
              error_y = list(
                type = "data",
                symmetric = FALSE,
                array = sub_df$CI_High - sub_df$Mean,
                arrayminus = sub_df$Mean - sub_df$CI_Low,
                color = pal_use[i],
                thickness = 1.6,
                width = 5
              ),
              text = sprintf(
                "<b>%s</b><br>%s<br>Mean: %.3f %s (n = %s)<br>CI: [%.3f, %.3f]",
                s_name, as.character(sub_df$era), sub_df$Mean, tw$unit,
                format(sub_df$n, big.mark = ","), sub_df$CI_Low, sub_df$CI_High
              ),
              hoverinfo = "text"
            )
        }
      }
      
      plt %>%
        plotly::layout(
          title = list(text = paste0("Interaction Plot: ", tw$var_label), x = 0.02),
          xaxis = list(
            title = tw$era_col,
            type = "category",
            categoryorder = "array",
            categoryarray = era_lvls,
            tickangle = if (length(era_lvls) > 2L) -20 else 0
          ),
          yaxis = list(title = paste0("Mean (", tw$unit, ")")),
          legend = list(orientation = "h", x = 0, y = -0.24),
          margin = list(t = 50, b = 85),
          plot_bgcolor = "#ffffff",
          paper_bgcolor = "#ffffff"
        )
    })
    
    output$twoway_table <- renderDT({
      tw <- twoway_res()
      DT::datatable(tw$aov_tbl, rownames = FALSE, options = list(dom = "t", scrollX = TRUE))
    })
    
    # ---- CSV Download ----
    output$dl_results <- downloadHandler(
      filename = function() {
        paste0("GA2_ANOVA_", input$resolution, "_", input$var_col, "_by_", input$group_col, ".csv")
      },
      content = function(file) {
        r <- engine_res()
        out <- r$tests_tbl %>%
          dplyr::mutate(Resolution = r$resolution, Variable = r$var_col,
                        Group = r$group_col, n_total = r$n_total,
                        Lag1_ACF = round(r$lag1_acf, 4), .before = 1L)
        readr::write_csv(out, file)
      }
    )
  })
}
