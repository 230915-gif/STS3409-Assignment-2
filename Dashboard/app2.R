# STS3409 GA2 — Timor-Leste Climate Analytics Dashboard

library(shiny)
library(bslib)
library(dplyr)
library(ggplot2)
library(plotly)
library(DT)
library(car)
library(robustbase)
library(broom)
library(MASS)
library(grid)

# 1. Data Loading & Validation 
DATA_FILE <- "timor_leste_clean.csv"

if (!file.exists(DATA_FILE)) {
  fallback_dir <- file.path(
    Sys.getenv("USERPROFILE"),
    "Downloads",
    "STS3409_TimorLeste_Climate_GA2",
    "STS3409_TimorLeste_Climate_GA2"
  )
  if (dir.exists(fallback_dir) && file.exists(file.path(fallback_dir, DATA_FILE))) {
    setwd(fallback_dir)
  } else if (interactive()) {
    message("Select timor_leste_clean.csv when the file dialog opens...")
    DATA_FILE <- file.choose()
  } else {
    stop(paste0(
      "Dataset '", DATA_FILE, "' not found in working directory: ", getwd(),
      ". Place timor_leste_clean.csv inside the project root and re-run."
    ))
  }
}

climate_raw <- read.csv(DATA_FILE, stringsAsFactors = FALSE)

required_cols <- c("date", "year", "month", "month_name", "day", "day_of_year",
                   "season", "is_wet_day", "temp_c", "rain_mm_day", "evap_mm_day")
missing_cols <- setdiff(required_cols, names(climate_raw))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns in CSV:", paste(missing_cols, collapse = ", ")))
}

# ENSO phase lookup by calendar year (whole-year exploratory approximation;
# cross-reference sub-seasonal cyclone/monsoon records in the scientific report)
EL_NINO_YEARS <- c(1982, 1983, 1987, 1991, 1992, 1997, 1998, 2002, 2009, 2015, 2016)
LA_NINA_YEARS <- c(1974, 1975, 1988, 1989, 1999, 2000, 2007, 2008, 2011)

climate_df <- climate_raw %>%
  dplyr::mutate(
    row_id = dplyr::row_number(),
    date = as.Date(date),
    season = factor(season, levels = c("Dry Season (May-Nov)", "Wet Season (Dec-Apr)")),
    month_name = factor(month_name, levels = month.abb),
    decade = factor(paste0(floor(year / 10) * 10, "s")),
    enso_phase = factor(
      dplyr::case_when(
        year == 2010 ~ "Transition (El Nino/La Nina)",
        year %in% EL_NINO_YEARS ~ "El Nino",
        year %in% LA_NINA_YEARS ~ "La Nina",
        TRUE ~ "Neutral"
      ),
      levels = c("Neutral", "El Nino", "La Nina", "Transition (El Nino/La Nina)")
    )
  ) %>%
  dplyr::arrange(date) %>%
  dplyr::mutate(row_id = dplyr::row_number())

# Pre-aggregated monthly climate dataset for Poisson & Negative Binomial GLMs
monthly_df <- climate_df %>%
  dplyr::group_by(year, month, month_name, season, decade, enso_phase) %>%
  dplyr::summarise(
    extreme_days = sum(rain_mm_day > 30, na.rm = TRUE),
    heavy_days   = sum(rain_mm_day > 20, na.rm = TRUE),
    wet_days     = sum(rain_mm_day > 0, na.rm = TRUE),
    mean_temp    = mean(temp_c, na.rm = TRUE),
    mean_evap    = mean(evap_mm_day, na.rm = TRUE),
    total_rain   = sum(rain_mm_day, na.rm = TRUE),
    .groups = "drop"
  )

# Assignment data-volume benchmarks (enforced in STS3409 GA2 brief)
DATA_MIN_YEARS <- 50L
DATA_MIN_ROWS  <- 18250L
data_n_rows    <- nrow(climate_df)
data_year_min  <- min(climate_df$year, na.rm = TRUE)
data_year_max  <- max(climate_df$year, na.rm = TRUE)
data_n_years   <- data_year_max - data_year_min + 1L
meets_data_req <- (data_n_rows >= DATA_MIN_ROWS) && (data_n_years >= DATA_MIN_YEARS)

# Named choice vectors for UI selectors
var_choices <- c(
  "Temperature (°C)" = "temp_c",
  "Rainfall (mm/day)" = "rain_mm_day",
  "Evaporation (mm/day)" = "evap_mm_day"
)

monthly_resp_choices <- c(
  "Extreme Rain Days (> 30 mm/day)" = "extreme_days",
  "Heavy Rain Days (> 20 mm/day)"   = "heavy_days",
  "Wet Days (rain > 0 mm/day)"      = "wet_days"
)

monthly_pred_choices <- c(
  "Year" = "year",
  "Season" = "season",
  "Decade" = "decade",
  "ENSO Phase" = "enso_phase",
  "Monthly Mean Temp (°C)" = "mean_temp",
  "Monthly Mean Evap (mm/day)" = "mean_evap",
  "Monthly Wet Days" = "wet_days"
)

# --- 2. Statistical, Diagnostic & Plotting Helper Functions (R/helpers.R) -----
fmt_p <- function(p) {
  ifelse(is.na(p), "NA", ifelse(p < 0.0001, "< 0.0001", sprintf("%.4f", p)))
}

calc_mod_z <- function(x) {
  med <- median(x, na.rm = TRUE)
  mad_val <- median(abs(x - med), na.rm = TRUE)
  if (is.na(mad_val) || mad_val == 0) return(rep(0, length(x)))
  0.6745 * (x - med) / mad_val
}

label_cohens_d <- function(d) {
  ad <- abs(d)
  if (is.na(ad)) return("NA")
  if (ad < 0.2) "Negligible"
  else if (ad < 0.5) "Small"
  else if (ad < 0.8) "Medium"
  else "Large"
}

calc_cohens_d <- function(x, g) {
  g_fac <- droplevels(factor(g))
  lvls <- levels(g_fac)
  if (length(lvls) != 2) return(list(value = NA_real_, label = "NA", contrast = ""))
  x1 <- x[g_fac == lvls[1]]
  x2 <- x[g_fac == lvls[2]]
  x1 <- x1[is.finite(x1)]
  x2 <- x2[is.finite(x2)]
  n1 <- length(x1); n2 <- length(x2)
  s1 <- sd(x1); s2 <- sd(x2)
  sp <- sqrt(((n1 - 1) * s1^2 + (n2 - 1) * s2^2) / (n1 + n2 - 2))
  if (is.na(sp) || sp == 0) return(list(value = NA_real_, label = "NA", contrast = ""))
  d_val <- (mean(x2) - mean(x1)) / sp
  list(value = d_val, label = label_cohens_d(d_val), contrast = paste0(lvls[2], " - ", lvls[1]))
}

label_r_effect <- function(r) {
  ar <- abs(r)
  if (is.na(ar)) return("NA")
  if (ar < 0.1) "Negligible"
  else if (ar < 0.3) "Small"
  else if (ar < 0.5) "Medium"
  else "Large"
}

calc_rank_biserial_r <- function(w_stat, x, g) {
  g_fac <- droplevels(factor(g))
  lvls <- levels(g_fac)
  if (length(lvls) != 2) return(list(value = NA_real_, label = "NA", contrast = ""))
  n1 <- sum(g_fac == lvls[1] & is.finite(x))
  n2 <- sum(g_fac == lvls[2] & is.finite(x))
  if (n1 == 0 || n2 == 0) return(list(value = NA_real_, label = "NA", contrast = ""))
  r_rb <- (2 * unname(w_stat)) / (as.numeric(n1) * as.numeric(n2)) - 1
  list(value = r_rb, label = label_r_effect(r_rb), contrast = paste0(lvls[1], " vs. ", lvls[2]))
}

label_eta_sq <- function(e2) {
  if (is.na(e2)) return("NA")
  if (e2 < 0.01) "Negligible"
  else if (e2 < 0.06) "Small"
  else if (e2 < 0.14) "Medium"
  else "Large"
}

calc_anova_effects <- function(aov_mod) {
  s <- summary(aov_mod)[[1]]
  ss_b <- s[["Sum Sq"]][1]
  ss_w <- s[["Sum Sq"]][2]
  df_b <- s[["Df"]][1]
  ms_w <- s[["Mean Sq"]][2]
  ss_t <- ss_b + ss_w
  eta2 <- max(0, ss_b / ss_t)
  omega2 <- max(0, (ss_b - df_b * ms_w) / (ss_t + ms_w))
  list(eta2 = eta2, omega2 = omega2, label = label_eta_sq(eta2))
}

calc_kruskal_effects <- function(kw_res, n_total, k_groups) {
  H <- unname(kw_res$statistic)
  eps2 <- max(0, H / (n_total - 1))
  eta2_h <- max(0, (H - k_groups + 1) / (n_total - k_groups))
  list(eps2 = eps2, eta2_h = eta2_h, label = label_eta_sq(eta2_h))
}

calc_grubbs_test <- function(x, dates = NULL, alpha = 0.05) {
  valid <- is.finite(x)
  xv <- x[valid]
  n <- length(xv)
  if (n < 3 || sd(xv) == 0) {
    return(list(G = NA_real_, G_crit = NA_real_, value = NA_real_,
                date = NA_character_, is_sig = FALSE, n = n))
  }
  abs_dev <- abs(xv - mean(xv))
  idx <- which.max(abs_dev)
  G <- abs_dev[idx] / sd(xv)
  t_crit <- qt(1 - alpha / (2 * n), df = n - 2)
  G_crit <- ((n - 1) / sqrt(n)) * sqrt(t_crit^2 / (n - 2 + t_crit^2))
  dt_label <- if (!is.null(dates)) as.character(dates[valid][idx]) else as.character(idx)
  list(G = G, G_crit = G_crit, value = xv[idx], date = dt_label, is_sig = G > G_crit, n = n)
}

extract_brushed_ids <- function(sel, df_norm, df_out) {
  if (is.null(sel) || !is.data.frame(sel) || nrow(sel) == 0) return(integer(0))
  if ("customdata" %in% names(sel) && any(!is.na(sel$customdata))) {
    ids <- suppressWarnings(as.integer(unlist(sel$customdata)))
    ids <- ids[!is.na(ids)]
    if (length(ids) > 0) return(unique(ids))
  }
  if ("key" %in% names(sel) && any(!is.na(sel$key))) {
    ids <- suppressWarnings(as.integer(unlist(sel$key)))
    ids <- ids[!is.na(ids)]
    if (length(ids) > 0) return(unique(ids))
  }
  ids <- integer(0)
  if (all(c("curveNumber", "pointNumber") %in% names(sel))) {
    for (i in seq_len(nrow(sel))) {
      cn <- sel$curveNumber[i]
      pn <- sel$pointNumber[i] + 1L
      if (nrow(df_norm) == 0L) {
        if (cn == 0L && pn >= 1L && pn <= nrow(df_out)) ids <- c(ids, df_out$row_id[pn])
      } else if (cn == 0L && pn >= 1L && pn <= nrow(df_norm)) {
        ids <- c(ids, df_norm$row_id[pn])
      } else if (cn == 1L && pn >= 1L && pn <= nrow(df_out)) {
        ids <- c(ids, df_out$row_id[pn])
      }
    }
  }
  unique(as.integer(ids))
}

build_glm_diag_plots <- function(mod) {
  df_d <- data.frame(
    idx = seq_len(length(fitted(mod))),
    fitted = as.numeric(fitted(mod)),
    pearson = as.numeric(residuals(mod, type = "pearson")),
    std_dev = as.numeric(rstandard(mod, type = "deviance")),
    hat = as.numeric(hatvalues(mod)),
    cooks = as.numeric(cooks.distance(mod))
  ) %>%
    dplyr::filter(is.finite(fitted), is.finite(pearson), is.finite(std_dev),
                  is.finite(hat), is.finite(cooks)) %>%
    dplyr::mutate(sqrt_abs_dev = sqrt(abs(std_dev)))
  
  p_params <- length(coef(mod))
  n_obs <- nrow(df_d)
  lev_cutoff <- 2 * p_params / max(1, n_obs)
  
  top_pearson <- df_d %>% dplyr::slice_max(order_by = abs(pearson), n = 3, with_ties = FALSE)
  top_dev     <- df_d %>% dplyr::slice_max(order_by = abs(std_dev), n = 3, with_ties = FALSE)
  top_cooks   <- df_d %>% dplyr::slice_max(order_by = cooks, n = 3, with_ties = FALSE)
  
  base_th <- ggplot2::theme_minimal(base_size = 11.5) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", color = "#6A0D3F", size = 12),
      plot.subtitle = ggplot2::element_text(color = "#8E6578", size = 9.5),
      panel.grid.minor = ggplot2::element_blank()
    )
  
  p1 <- ggplot2::ggplot(df_d, ggplot2::aes(x = fitted, y = pearson)) +
    ggplot2::geom_point(alpha = 0.28, color = "#0072B2", size = 1.2) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "#C2185B", linewidth = 0.7) +
    ggplot2::geom_smooth(method = "loess", formula = y ~ x, se = FALSE,
                         color = "#E69F00", linewidth = 0.85, span = 0.8) +
    ggplot2::geom_text(data = top_pearson, ggplot2::aes(label = idx),
                       vjust = -0.7, size = 3, color = "#6A0D3F", fontface = "bold") +
    ggplot2::labs(title = "1. Residuals vs Fitted",
                  subtitle = "Pearson residuals with LOESS trend (top 3 labeled)",
                  x = "Fitted Values", y = "Pearson Residuals") +
    base_th
  
  df_qq <- df_d %>%
    dplyr::arrange(std_dev) %>%
    dplyr::mutate(theo = qnorm(ppoints(dplyr::n())))
  top_qq <- df_qq %>% dplyr::slice_max(order_by = abs(std_dev), n = 3, with_ties = FALSE)
  
  p2 <- ggplot2::ggplot(df_qq, ggplot2::aes(x = theo, y = std_dev)) +
    ggplot2::geom_point(alpha = 0.30, color = "#0072B2", size = 1.2) +
    ggplot2::stat_qq_line(ggplot2::aes(sample = std_dev), inherit.aes = FALSE,
                          color = "#C2185B", linewidth = 0.8) +
    ggplot2::geom_text(data = top_qq, ggplot2::aes(label = idx),
                       vjust = -0.7, size = 3, color = "#6A0D3F", fontface = "bold") +
    ggplot2::labs(title = "2. Normal Q-Q Plot",
                  subtitle = "Standardized deviance residuals vs. Normal quantiles",
                  x = "Theoretical Quantiles", y = "Std. Deviance Residuals") +
    base_th
  
  p3 <- ggplot2::ggplot(df_d, ggplot2::aes(x = fitted, y = sqrt_abs_dev)) +
    ggplot2::geom_point(alpha = 0.28, color = "#0072B2", size = 1.2) +
    ggplot2::geom_smooth(method = "loess", formula = y ~ x, se = FALSE,
                         color = "#C2185B", linewidth = 0.85, span = 0.8) +
    ggplot2::geom_text(data = top_dev, ggplot2::aes(label = idx),
                       vjust = -0.7, size = 3, color = "#6A0D3F", fontface = "bold") +
    ggplot2::labs(title = "3. Scale-Location",
                  subtitle = "Checks homoscedasticity (constant residual spread)",
                  x = "Fitted Values",
                  y = expression(sqrt(abs("Std. Deviance Residuals")))) +
    base_th
  
  p4 <- ggplot2::ggplot(df_d, ggplot2::aes(x = hat, y = std_dev)) +
    ggplot2::geom_point(ggplot2::aes(size = cooks), alpha = 0.35, color = "#0072B2") +
    ggplot2::scale_size_continuous(range = c(1, 5), guide = "none") +
    ggplot2::geom_hline(yintercept = c(-2, 2), linetype = "dotted", color = "#7F8C8D") +
    ggplot2::geom_vline(xintercept = lev_cutoff, linetype = "dashed", color = "#C2185B", linewidth = 0.7) +
    ggplot2::annotate("text", x = lev_cutoff, y = max(df_d$std_dev, na.rm = TRUE),
                      label = paste0("2p/n = ", sprintf("%.4f", lev_cutoff)),
                      hjust = -0.1, vjust = 1, size = 2.9, color = "#C2185B", fontface = "bold") +
    ggplot2::geom_text(data = top_cooks, ggplot2::aes(label = idx),
                       vjust = -0.8, size = 3, color = "#6A0D3F", fontface = "bold") +
    ggplot2::labs(title = "4. Residuals vs Leverage",
                  subtitle = "Point size scaled by Cook's D (top 3 influential labeled)",
                  x = "Leverage (Hat Value)", y = "Std. Deviance Residuals") +
    base_th
  
  list(resid_fitted = p1, qq = p2, scale_loc = p3, resid_lev = p4)
}

build_sensitivity_table <- function(df, target_var, is_outlier, var_label) {
  keep <- !is_outlier
  df_clean <- df[keep, , drop = FALSE]
  if (nrow(df_clean) < 10) {
    return(data.frame(Metric = "Insufficient data", With_Outliers = "—",
                      Without_Outliers = "—", Pct_Change = "—"))
  }
  fmt_pct <- function(a, b) {
    if (is.na(a) || a == 0) return("N/A")
    sprintf("%+.2f%%", 100 * (b - a) / abs(a))
  }
  x_all <- df[[target_var]]
  x_cln <- df_clean[[target_var]]
  fit_all <- lm(df[[target_var]] ~ df$year)
  fit_cln <- lm(df_clean[[target_var]] ~ df_clean$year)
  s_all <- summary(fit_all)
  s_cln <- summary(fit_cln)
  slope_all <- unname(coef(fit_all)[2])
  slope_cln <- unname(coef(fit_cln)[2])
  r2_all <- s_all$r.squared
  r2_cln <- s_cln$r.squared
  p_all <- s_all$coefficients[2, 4]
  p_cln <- s_cln$coefficients[2, 4]
  
  c_tr_all <- cor(df$temp_c, df$rain_mm_day, use = "complete.obs")
  c_tr_cln <- cor(df_clean$temp_c, df_clean$rain_mm_day, use = "complete.obs")
  c_te_all <- cor(df$temp_c, df$evap_mm_day, use = "complete.obs")
  c_te_cln <- cor(df_clean$temp_c, df_clean$evap_mm_day, use = "complete.obs")
  c_re_all <- cor(df$rain_mm_day, df$evap_mm_day, use = "complete.obs")
  c_re_cln <- cor(df_clean$rain_mm_day, df_clean$evap_mm_day, use = "complete.obs")
  
  data.frame(
    Metric = c(
      "Observations (n)",
      paste0("Mean — ", var_label),
      paste0("SD — ", var_label),
      paste0("Median — ", var_label),
      paste0("IQR — ", var_label),
      paste0("OLS Trend Slope (", var_label, "/yr)"),
      "OLS Trend R²",
      "OLS Trend p-value",
      "Corr (Temp vs. Rain)",
      "Corr (Temp vs. Evap)",
      "Corr (Rain vs. Evap)"
    ),
    With_Outliers = c(
      format(nrow(df), big.mark = ","),
      sprintf("%.4f", mean(x_all, na.rm = TRUE)),
      sprintf("%.4f", sd(x_all, na.rm = TRUE)),
      sprintf("%.4f", median(x_all, na.rm = TRUE)),
      sprintf("%.4f", IQR(x_all, na.rm = TRUE)),
      sprintf("%.5f", slope_all),
      sprintf("%.4f", r2_all),
      fmt_p(p_all),
      sprintf("%.4f", c_tr_all),
      sprintf("%.4f", c_te_all),
      sprintf("%.4f", c_re_all)
    ),
    Without_Outliers = c(
      format(nrow(df_clean), big.mark = ","),
      sprintf("%.4f", mean(x_cln, na.rm = TRUE)),
      sprintf("%.4f", sd(x_cln, na.rm = TRUE)),
      sprintf("%.4f", median(x_cln, na.rm = TRUE)),
      sprintf("%.4f", IQR(x_cln, na.rm = TRUE)),
      sprintf("%.5f", slope_cln),
      sprintf("%.4f", r2_cln),
      fmt_p(p_cln),
      sprintf("%.4f", c_tr_cln),
      sprintf("%.4f", c_te_cln),
      sprintf("%.4f", c_re_cln)
    ),
    Pct_Change = c(
      fmt_pct(nrow(df), nrow(df_clean)),
      fmt_pct(mean(x_all, na.rm = TRUE), mean(x_cln, na.rm = TRUE)),
      fmt_pct(sd(x_all, na.rm = TRUE), sd(x_cln, na.rm = TRUE)),
      fmt_pct(median(x_all, na.rm = TRUE), median(x_cln, na.rm = TRUE)),
      fmt_pct(IQR(x_all, na.rm = TRUE), IQR(x_cln, na.rm = TRUE)),
      fmt_pct(slope_all, slope_cln),
      fmt_pct(r2_all, r2_cln),
      "—",
      fmt_pct(c_tr_all, c_tr_cln),
      fmt_pct(c_te_all, c_te_cln),
      fmt_pct(c_re_all, c_re_cln)
    ),
    stringsAsFactors = FALSE
  )
}

# 3. Pink Theme, Palettes & Custom CSS (R/theme.R) 
pink_theme <- bslib::bs_theme(
  version = 5,
  bg = "#FFF5F8",
  fg = "#4A0E2E",
  primary = "#C2185B",
  secondary = "#AD1457",
  info = "#D81B60",
  warning = "#E65100",
  success = "#2E7D32",
  base_font = bslib::font_collection(
    bslib::font_google("Poppins"),
    "Segoe UI", "system-ui", "sans-serif"
  )
)

enso_colors <- c(
  "Neutral" = "#7F8C8D",
  "El Nino" = "#C2185B",
  "La Nina" = "#0072B2",
  "Transition (El Nino/La Nina)" = "#8E24AA"
)

enso_symbols <- c(
  "Neutral" = "circle",
  "El Nino" = "triangle-up",
  "La Nina" = "square",
  "Transition (El Nino/La Nina)" = "diamond"
)

season_colors <- c(
  "Dry Season (May-Nov)" = "#E69F00",
  "Wet Season (Dec-Apr)" = "#C2185B"
)

cb_palette <- c("#C2185B", "#0072B2", "#E69F00", "#009E73", "#8E24AA", "#D55E00")

app_css <- "
  body { background-color: #FFF5F8; color: #4A0E2E; }
  .pinned-header {
    position: sticky; top: 0; z-index: 1030;
    background: linear-gradient(135deg, #6A0D3F 0%, #AD1457 52%, #EC407A 100%);
    color: #FFFFFF; border-radius: 0 0 20px 20px; padding: 14px 24px;
    margin: 0 -12px 16px -12px; box-shadow: 0 6px 20px rgba(136, 14, 79, 0.25);
    display: flex; align-items: center; justify-content: space-between; gap: 16px;
  }
  .header-eyebrow { font-size: 11px; font-weight: 600; letter-spacing: 1.4px; text-transform: uppercase; color: #FCE4EC; margin-bottom: 4px; }
  .header-main-title { font-size: 1.30rem; font-weight: 700; margin: 0 0 3px 0; line-height: 1.25; color: #FFFFFF; }
  .header-subtitle { font-size: 12.5px; color: #FFE4EC; margin: 0; }
  .header-badge-group { display: flex; align-items: center; gap: 10px; flex-shrink: 0; }
  .header-chip {
    background: rgba(255, 255, 255, 0.16); border: 1px solid rgba(255, 255, 255, 0.32);
    color: #FFFFFF; font-size: 11.5px; font-weight: 600; padding: 6px 12px;
    border-radius: 999px; white-space: nowrap;
  }
  @media (max-width: 900px) {
    .header-main-title { font-size: 1.05rem; }
    .header-badge-group { display: none; }
  }
  .nav-pills {
    gap: 8px; background-color: #FFFFFF; padding: 10px 14px; border-radius: 16px;
    border: 1px solid #F8BBD0; box-shadow: 0 4px 12px rgba(194, 24, 91, 0.08); margin-bottom: 18px;
  }
  .nav-pills .nav-link { color: #880E4F; font-weight: 600; font-size: 13.5px; border-radius: 12px; padding: 8px 15px; transition: all 0.2s ease; }
  .nav-pills .nav-link:hover { background-color: #FCE4EC; color: #6A0D3F; }
  .nav-pills .nav-link.active, .nav-pills .show > .nav-link {
    background: linear-gradient(135deg, #AD1457 0%, #E91E63 100%);
    color: #FFFFFF !important; box-shadow: 0 4px 10px rgba(194, 24, 91, 0.30);
  }
  .card {
    border: 1px solid #F8BBD0; border-radius: 14px;
    box-shadow: 0 4px 14px rgba(194, 24, 91, 0.07); margin-bottom: 16px; background-color: #FFFFFF;
  }
  .card-header {
    background-color: #FCE4EC; color: #6A0D3F; font-weight: 600; font-size: 0.94rem;
    border-bottom: 1px solid #F8BBD0; border-radius: 13px 13px 0 0 !important;
  }
  .bslib-sidebar-layout > .sidebar { background-color: #FFFFFF; border-right: 1px solid #F8BBD0; border-radius: 14px; }
  .vb-berry { background: linear-gradient(135deg, #6A0D3F, #880E4F) !important; color: #FFFFFF !important; border: none !important; }
  .vb-rose  { background: linear-gradient(135deg, #AD1457, #D81B60) !important; color: #FFFFFF !important; border: none !important; }
  .vb-pink  { background: linear-gradient(135deg, #C2185B, #EC407A) !important; color: #FFFFFF !important; border: none !important; }
  .vb-plum  { background: linear-gradient(135deg, #8E24AA, #C2185B) !important; color: #FFFFFF !important; border: none !important; }
  .vb-berry *, .vb-rose *, .vb-pink *, .vb-plum * { color: #FFFFFF !important; }
  .status-banner-warn {
    background-color: #FFF8E1; border-left: 4px solid #E69F00;
    border-top: 1px solid #FFE082; border-right: 1px solid #FFE082; border-bottom: 1px solid #FFE082;
    color: #5D4037; padding: 10px 14px; border-radius: 8px; font-size: 0.87rem; margin-bottom: 14px;
  }
  .status-banner-ok {
    background-color: #E8F5E9; border-left: 4px solid #2E7D32;
    border-top: 1px solid #A5D6A7; border-right: 1px solid #A5D6A7; border-bottom: 1px solid #A5D6A7;
    color: #1B5E20; padding: 10px 14px; border-radius: 8px; font-size: 0.87rem; margin-bottom: 14px;
  }
  .status-banner-info {
    background-color: #FCE4EC; border-left: 4px solid #C2185B;
    border-top: 1px solid #F48FB1; border-right: 1px solid #F48FB1; border-bottom: 1px solid #F48FB1;
    color: #6A0D3F; padding: 9px 14px; border-radius: 8px; font-size: 0.86rem; margin-bottom: 12px;
  }
  pre.shiny-text-output {
    white-space: pre-wrap; word-break: break-word; font-size: 12.2px;
    background-color: #FFF5F8; color: #4A0E2E; border: 1px solid #F8BBD0;
    border-radius: 8px; padding: 10px 12px; margin-bottom: 0;
  }
  .dataTables_wrapper { width: 100%; overflow-x: auto; font-size: 12.8px; }
  .btn-outline-pink { border: 1.5px solid #C2185B; color: #AD1457; background-color: #FFFFFF; font-weight: 600; }
  .btn-outline-pink:hover { background-color: #FCE4EC; color: #6A0D3F; }
  .team-wrapper {
    background-color: #FFFFFF; border: 1px solid #F8BBD0; border-radius: 18px;
    padding: 40px 28px 34px 28px; box-shadow: 0 6px 20px rgba(194, 24, 91, 0.08); text-align: center;
  }
  .team-heading { font-size: 2rem; font-weight: 800; color: #6A0D3F; margin-bottom: 6px; }
  .team-subheading { font-size: 1rem; color: #A0647B; margin-bottom: 32px; }
  .team-card {
    background-color: #FFFFFF; border: 1.5px solid #F8BBD0; border-radius: 18px;
    padding: 32px 20px; box-shadow: 0 6px 18px rgba(194, 24, 91, 0.08);
    transition: transform 0.2s ease, box-shadow 0.2s ease; height: 100%;
  }
  .team-card:hover { transform: translateY(-5px); box-shadow: 0 12px 24px rgba(194, 24, 91, 0.16); }
  .team-badge {
    width: 56px; height: 56px; line-height: 52px; border-radius: 50%;
    background-color: #FCE4EC; color: #AD1457; font-weight: 800; font-size: 1.15rem;
    margin: 0 auto 18px auto; border: 2px solid #F48FB1;
  }
  .team-name { font-size: 0.98rem; font-weight: 700; color: #4A0E2E; letter-spacing: 0.3px; margin-bottom: 8px; }
  .team-matric { font-size: 0.92rem; color: #8E6578; margin-bottom: 0; }
  .team-role {
    font-size: 0.80rem; color: #AD1457; background-color: #FCE4EC; display: inline-block;
    padding: 3px 10px; border-radius: 999px; margin-top: 10px; font-weight: 600;
  }
  .team-footer {
    margin-top: 34px; padding-top: 18px; border-top: 1px dashed #F48FB1;
    color: #8E6578; font-size: 0.92rem; line-height: 1.7;
  }
  .global-footer { text-align: center; font-size: 0.85rem; color: #8E6578; padding: 18px 8px 24px 8px; margin-top: 10px; }
"

# --- 4. User Interface (ui.R) -------------------------------------------------
ui <- page_fluid(
  title = "STS3409 | ASEAN Climate Analytics (GA2)",
  theme = pink_theme,
  
  tags$head(tags$style(HTML(app_css))),
  
  tags$header(
    class = "pinned-header",
    div(
      div(class = "header-eyebrow", "STS3409 | Computational Statistics • Group Assignment 2"),
      h1(
        class = "header-main-title",
        "Advanced Statistical Inference and Anomaly Detection in ASEAN Climate Data"
      ),
      p(
        class = "header-subtitle",
        "Timor-Leste Daily Climate Indicators • Hypothesis Testing, GLMs & Multivariate Outlier Detection"
      )
    ),
    div(
      class = "header-badge-group",
      span(class = "header-chip", icon("calendar"), paste0(" ", data_year_min, "–", data_year_max)),
      span(class = "header-chip", icon("database"), paste0(" n = ", format(data_n_rows, big.mark = ",")))
    )
  ),
  
  navset_pill(
    id = "main_tabs",
    
    # TAB 1: Data Explorer & EDA 
    nav_panel(
      title = tagList(icon("chart-line"), " Data Explorer & EDA"),
      value = "tab_eda",
      layout_sidebar(
        fillable = FALSE,
        sidebar = sidebar(
          title = "Data Filters",
          selectInput("eda_var", "Climate Variable:", choices = var_choices, selected = "temp_c"),
          sliderInput(
            "eda_years", "Year Range:",
            min = data_year_min, max = data_year_max,
            value = c(data_year_min, data_year_max), sep = ""
          ),
          checkboxInput("eda_enso", "Highlight El Niño / La Niña Years", value = TRUE),
          checkboxInput("eda_annotate", "Show Peak & Benchmark Annotations", value = TRUE),
          hr(),
          helpText("Distinct marker shapes pair with colorblind-safe colors so ENSO phases remain legible across vision types.")
        ),
        uiOutput("data_coverage_banner"),
        layout_column_wrap(
          width = 1 / 4,
          value_box("Total Observations", textOutput("kpi_n"), class = "vb-berry"),
          value_box("Mean Value", textOutput("kpi_mean"), class = "vb-rose"),
          value_box("Std. Deviation", textOutput("kpi_sd"), class = "vb-pink"),
          value_box("Max Recorded", textOutput("kpi_max"), class = "vb-plum")
        ),
        card(
          full_screen = TRUE,
          card_header("Annual Mean Trend, Historical ENSO Context & Peak Annotations"),
          card_body(fillable = FALSE, plotlyOutput("eda_trend_plot", height = "430px"))
        ),
        layout_column_wrap(
          width = 1 / 2,
          fill = FALSE,
          card(
            full_screen = TRUE,
            card_header("Monthly Climatology (Mean ± 1 SD)"),
            card_body(fillable = FALSE, plotlyOutput("eda_monthly_plot", height = "340px"))
          ),
          card(
            card_header("Seasonal Descriptive Summary"),
            card_body(fillable = FALSE, DTOutput("eda_season_table"))
          )
        )
      )
    ),
    
    # TAB 2: Hypothesis Testing & ANOVA
    nav_panel(
      title = tagList(icon("balance-scale"), " Hypothesis Testing & ANOVA"),
      value = "tab_inf",
      layout_sidebar(
        fillable = FALSE,
        sidebar = sidebar(
          title = "Inference Settings",
          selectInput("inf_var", "Response Variable:", choices = var_choices, selected = "rain_mm_day"),
          selectInput(
            "inf_group", "Grouping Factor:",
            choices = c(
              "Season (Wet vs. Dry)" = "season",
              "Decade (1970s–2010s)" = "decade",
              "ENSO Phase" = "enso_phase"
            )
          ),
          radioButtons(
            "inf_type", "Test Family:",
            choices = c(
              "Parametric (Welch t-test / ANOVA)" = "param",
              "Non-Parametric (Wilcoxon / Kruskal-Wallis)" = "nonparam"
            )
          ),
          sliderInput("inf_alpha", "Significance Level (α):", min = 0.01, max = 0.10, value = 0.05, step = 0.01),
          checkboxInput("inf_show_means", "Annotate Group Means on Plot", value = TRUE),
          hr(),
          helpText(
            "Effect sizes follow Chapter 6 benchmarks: Cohen's d (0.2/0.5/0.8), ",
            "r (0.1/0.3/0.5), and η² (0.01/0.06/0.14)."
          )
        ),
        layout_column_wrap(
          width = 1 / 2,
          fill = FALSE,
          card(
            full_screen = TRUE,
            card_header("Group Distribution Comparison (Violin + Boxplot)"),
            card_body(fillable = FALSE, plotlyOutput("inf_plot", height = "430px"))
          ),
          card(
            card_header("Extracted Decision, Effect Size & Assumptions"),
            card_body(
              fillable = FALSE,
              tags$h6("Statistical Decision & Effect Size Summary", class = "fw-bold mb-2"),
              verbatimTextOutput("inf_decision"),
              tags$h6("Full Test Output", class = "fw-bold mt-3 mb-2"),
              verbatimTextOutput("inf_summary"),
              tags$h6("Assumption Diagnostics (Levene's & Residual Shapiro-Wilk)", class = "fw-bold mt-3 mb-2"),
              verbatimTextOutput("inf_assumptions")
            )
          )
        ),
        layout_column_wrap(
          width = 1 / 2,
          fill = FALSE,
          card(
            card_header("Group Descriptive Summary Table"),
            card_body(fillable = FALSE, DTOutput("inf_group_table"))
          ),
          card(
            full_screen = TRUE,
            card_header("Post-Hoc Pairwise Comparisons"),
            card_body(
              fillable = FALSE,
              verbatimTextOutput("inf_posthoc"),
              div(style = "margin-top: 12px;", uiOutput("inf_tukey_ui"))
            )
          )
        )
      )
    ),
    
    # TAB 3: General Linear Models (GLM) 
    nav_panel(
      title = tagList(icon("calculator"), " GLM Modeling"),
      value = "tab_glm",
      layout_sidebar(
        fillable = FALSE,
        sidebar = sidebar(
          title = "GLM Specification",
          selectInput(
            "glm_model_type", "Model & Link Function:",
            choices = c(
              "Gaussian (Identity) — Temp / Evap" = "gaussian",
              "Gamma (Log-Link) — Positive Rainfall" = "gamma",
              "Poisson (Log-Link) — Monthly Count Data" = "poisson",
              "Neg. Binomial (Log-Link) — Monthly Count Data" = "nb"
            )
          ),
          conditionalPanel(
            condition = "input.glm_model_type == 'gaussian'",
            selectInput(
              "glm_resp_gauss", "Response Variable:",
              choices = c("Temperature (°C)" = "temp_c", "Evaporation (mm/day)" = "evap_mm_day")
            ),
            checkboxGroupInput(
              "glm_preds_gauss", "Predictors:",
              choices = c(
                "Year" = "year",
                "Season" = "season",
                "ENSO Phase" = "enso_phase",
                "Rainfall (mm/day)" = "rain_mm_day",
                "Evaporation (mm/day)" = "evap_mm_day",
                "Temperature (°C)" = "temp_c"
              ),
              selected = c("year", "season", "evap_mm_day")
            )
          ),
          conditionalPanel(
            condition = "input.glm_model_type == 'gamma'",
            selectInput(
              "glm_wet_cutoff", "Wet-Day Threshold (excludes zeros):",
              choices = c(
                "All positive (rain > 0 mm/day)" = "0",
                "Light+ rain (rain ≥ 0.1 mm/day)" = "0.1",
                "WMO wet day (rain ≥ 1.0 mm/day)" = "1.0"
              ),
              selected = "0.1"
            ),
            checkboxGroupInput(
              "glm_preds_gamma", "Predictors:",
              choices = c(
                "Year" = "year",
                "Season" = "season",
                "ENSO Phase" = "enso_phase",
                "Temperature (°C)" = "temp_c",
                "Evaporation (mm/day)" = "evap_mm_day"
              ),
              selected = c("year", "temp_c", "season")
            )
          ),
          conditionalPanel(
            condition = "input.glm_model_type == 'poisson' || input.glm_model_type == 'nb'",
            selectInput(
              "glm_resp_count", "Monthly Count Response:",
              choices = monthly_resp_choices,
              selected = "extreme_days"
            ),
            checkboxGroupInput(
              "glm_preds_count", "Monthly Predictors:",
              choices = monthly_pred_choices,
              selected = c("year", "season", "mean_temp", "mean_evap")
            )
          ),
          hr(),
          checkboxInput("glm_run_sens", "Run Cook's D Sensitivity Check", value = TRUE),
          conditionalPanel(
            condition = "input.glm_run_sens == true",
            selectInput(
              "glm_cooks_mult", "Influence Removal Cutoff:",
              choices = c(
                "Standard (D > 4 / n)" = "1",
                "Conservative (D > 12 / n)" = "3",
                "Extreme Only (D > 40 / n)" = "10"
              ),
              selected = "3"
            )
          ),
          actionButton("run_glm", "Fit GLM Model", icon = icon("play"), class = "btn-primary w-100 mb-2"),
          downloadButton("dl_glm_diag", "Download 4-Panel PNG (300 DPI)", class = "btn-outline-pink w-100")
        ),
        layout_column_wrap(
          width = 1 / 2,
          fill = FALSE,
          card(
            card_header("GLM Coefficient Estimates & Model Fit"),
            card_body(
              fillable = FALSE,
              div(style = "margin-bottom: 14px;", DTOutput("glm_coef_table")),
              tags$h6("Model Fit, Dispersion & Poisson vs. NB Comparison", class = "fw-bold mt-2 mb-2"),
              verbatimTextOutput("glm_fit_stats")
            )
          ),
          card(
            full_screen = TRUE,
            card_header("Influence Diagnostics: Cook's Distance (Top 3 Annotated)"),
            card_body(fillable = FALSE, plotlyOutput("glm_cooks_plot", height = "410px"))
          )
        ),
        conditionalPanel(
          condition = "input.glm_run_sens == true",
          card(
            card_header("GLM Sensitivity Analysis: Full Model vs. High Cook's D Removed"),
            card_body(
              fillable = FALSE,
              div(class = "status-banner-info", textOutput("glm_sens_note")),
              DTOutput("glm_sens_table")
            )
          )
        ),
        layout_column_wrap(
          width = 1 / 2,
          fill = FALSE,
          card(
            full_screen = TRUE,
            card_header("Diagnostic 1: Residuals vs Fitted"),
            card_body(fillable = FALSE, plotOutput("glm_diag_1", height = "310px"))
          ),
          card(
            full_screen = TRUE,
            card_header("Diagnostic 2: Normal Q-Q Plot"),
            card_body(fillable = FALSE, plotOutput("glm_diag_2", height = "310px"))
          )
        ),
        layout_column_wrap(
          width = 1 / 2,
          fill = FALSE,
          card(
            full_screen = TRUE,
            card_header("Diagnostic 3: Scale-Location"),
            card_body(fillable = FALSE, plotOutput("glm_diag_3", height = "310px"))
          ),
          card(
            full_screen = TRUE,
            card_header("Diagnostic 4: Residuals vs Leverage"),
            card_body(fillable = FALSE, plotOutput("glm_diag_4", height = "310px"))
          )
        )
      )
    ),
    
    # TAB 4: Advanced Outlier Detection 
    nav_panel(
      title = tagList(icon("search"), " Anomaly & Outlier Detection"),
      value = "tab_out",
      layout_sidebar(
        fillable = FALSE,
        sidebar = sidebar(
          title = "Detection Engine",
          radioButtons(
            "out_mode", "Detection Approach:",
            choices = c(
              "Univariate Detection" = "uni",
              "Multivariate (Mahalanobis D²)" = "multi"
            ),
            selected = "multi"
          ),
          conditionalPanel(
            condition = "input.out_mode == 'uni'",
            selectInput("out_var", "Variable:", choices = var_choices, selected = "rain_mm_day"),
            selectInput(
              "out_method", "Quantitative Method:",
              choices = c(
                "Z-Score (|z| > threshold)" = "zscore",
                "IQR Rule" = "iqr",
                "Modified Z-Score / MAD (|M| > threshold)" = "modz"
              )
            ),
            conditionalPanel(
              condition = "input.out_method != 'iqr'",
              sliderInput("out_z_thresh", "Z / Mod-Z Threshold:", min = 2.0, max = 4.5, value = 3.0, step = 0.5)
            ),
            conditionalPanel(
              condition = "input.out_method == 'iqr'",
              radioButtons(
                "out_iqr_mult", "IQR Fence Multiplier:",
                choices = c("Mild (1.5 × IQR)" = "1.5", "Extreme (3.0 × IQR)" = "3.0"),
                selected = "1.5"
              )
            ),
            conditionalPanel(
              condition = "input.out_var == 'rain_mm_day'",
              checkboxInput("out_wet_only", "Evaluate wet days only (rain > 0 mm/day)", value = FALSE)
            )
          ),
          conditionalPanel(
            condition = "input.out_mode == 'multi'",
            radioButtons(
              "out_view_dim", "Plot View:",
              choices = c(
                "2D Brushable Scatterplot" = "2d",
                "3D Interactive Scatter (Temp × Rain × Evap)" = "3d"
              ),
              selected = "2d"
            ),
            conditionalPanel(
              condition = "input.out_view_dim == '2d'",
              selectInput("out_x_var", "X-Axis Variable:", choices = var_choices, selected = "temp_c"),
              selectInput("out_y_var", "Y-Axis Variable:", choices = var_choices, selected = "rain_mm_day")
            ),
            checkboxInput("out_robust_mcd", "Use Robust MCD Estimator (outlier-resistant)", value = FALSE),
            conditionalPanel(
              condition = "input.out_robust_mcd == true",
              sliderInput("out_mcd_alpha", "MCD Subset Proportion (alpha):", min = 0.50, max = 0.90, value = 0.75, step = 0.05)
            ),
            sliderInput("out_chisq_prob", "Chi-Square Quantile Threshold:", min = 0.90, max = 0.999, value = 0.975, step = 0.005)
          ),
          checkboxInput("out_annotate", "Annotate Top 3 Extreme Points (2D)", value = TRUE),
          hr(),
          actionButton("run_outlier", "Detect Anomalies", icon = icon("search"), class = "btn-primary w-100 mb-2"),
          actionButton("clear_brush", "Clear Brush Selection", icon = icon("times-circle"), class = "btn-outline-pink w-100 mb-2"),
          downloadButton("dl_out_csv", "Download Table (CSV)", class = "btn-outline-pink w-100")
        ),
        uiOutput("out_warning_banner"),
        layout_column_wrap(
          width = 1 / 2,
          fill = FALSE,
          card(
            full_screen = TRUE,
            card_header("Interactive Anomaly Visualization (Box/Lasso Brush in 2D)"),
            card_body(fillable = FALSE, plotlyOutput("out_main_plot", height = "420px"))
          ),
          card(
            full_screen = TRUE,
            card_header("Distribution / Distance Diagnostic"),
            card_body(fillable = FALSE, plotlyOutput("out_diag_plot", height = "420px"))
          )
        ),
        card(
          card_header("Outlier Sensitivity Analysis: Impact of Removing Flagged Observations"),
          card_body(
            fillable = FALSE,
            fluidRow(
              column(
                width = 4,
                selectInput("sens_target_var", "Target Variable for Trend/Stats:", choices = var_choices, selected = "rain_mm_day")
              ),
              column(
                width = 8,
                div(
                  class = "status-banner-info",
                  style = "margin-top: 24px;",
                  "Genuine climate extremes (e.g., storms, droughts) should not be removed blindly—compare results before and after to report robustness transparently."
                )
              )
            ),
            DTOutput("out_sens_table"),
            conditionalPanel(
              condition = "input.out_mode == 'multi' && input.out_robust_mcd == true",
              tags$h6("Classical vs. Robust MCD Agreement Matrix", class = "fw-bold mt-3 mb-2"),
              verbatimTextOutput("out_mcd_agreement")
            )
          )
        ),
        card(
          card_header("Brushed Selection / Detected Climate Anomalies Cross-Referenced with ENSO"),
          card_body(
            fillable = FALSE,
            uiOutput("brush_status_banner"),
            div(style = "margin-bottom: 12px;", verbatimTextOutput("out_summary_text")),
            DTOutput("out_table")
          )
        )
      )
    ),
    
    # TAB 5: Meet Our Team
    nav_panel(
      title = tagList(icon("users"), " Our Team"),
      value = "tab_team",
      div(
        class = "team-wrapper",
        h2(class = "team-heading", "Meet Our Team"),
        p(class = "team-subheading", "The researchers behind this STS3409 climate analytics project"),
        layout_column_wrap(
          width = 1 / 3,
          div(
            class = "team-card",
            div(class = "team-badge", "01"),
            h4(class = "team-name", "AINA ADYRIANA BINTI ABU BAKAR"),
            p(class = "team-matric", "Matric No: 230915"),
            span(class = "team-role", "Anomaly Detection & Reporting")
          ),
          div(
            class = "team-card",
            div(class = "team-badge", "02"),
            h4(class = "team-name", "MUHAMMAD IMAN FAHMI BIN ZULKIFLI"),
            p(class = "team-matric", "Matric No: 230686"),
            span(class = "team-role", "Hypothesis Testing & GLMs")
          ),
          div(
            class = "team-card",
            div(class = "team-badge", "03"),
            h4(class = "team-name", "NURIN IMANI BINTI NASIR"),
            p(class = "team-matric", "Matric No: 222398"),
            span(class = "team-role", "ShinyR UI/UX & Deployment")
          )
        ),
        div(
          class = "team-footer",
          div(tags$strong("UNIVERSITI PUTRA MALAYSIA")),
          div("Department of Mathematics & Statistics  •  STS3409 | Group Assignment 2")
        )
      )
    )
  ),
  
  tags$footer(
    class = "global-footer",
    "Universiti Putra Malaysia  •  STS3409 Computational Statistics — Group Assignment 2"
  )
)

# 5. Server Logic (server.R) 
server <- function(input, output, session) {
  brushed_ids <- reactiveVal(NULL)
  
  observeEvent(input$glm_resp_gauss, {
    all_gauss_preds <- c(
      "Year" = "year",
      "Season" = "season",
      "ENSO Phase" = "enso_phase",
      "Rainfall (mm/day)" = "rain_mm_day",
      "Evaporation (mm/day)" = "evap_mm_day",
      "Temperature (°C)" = "temp_c"
    )
    allowed <- all_gauss_preds[unname(all_gauss_preds) != input$glm_resp_gauss]
    current_sel <- intersect(input$glm_preds_gauss, unname(allowed))
    if (length(current_sel) == 0) current_sel <- c("year", "season")
    updateCheckboxGroupInput(session, "glm_preds_gauss", choices = allowed, selected = current_sel)
  })
  
  observeEvent(input$glm_resp_count, {
    allowed <- monthly_pred_choices[unname(monthly_pred_choices) != input$glm_resp_count]
    current_sel <- intersect(input$glm_preds_count, unname(allowed))
    if (length(current_sel) == 0) current_sel <- c("year", "season")
    updateCheckboxGroupInput(session, "glm_preds_count", choices = allowed, selected = current_sel)
  })
  
  observeEvent(input$out_var, {
    if (input$out_mode == "uni") {
      updateSelectInput(session, "sens_target_var", selected = input$out_var)
    }
  })
  
  observeEvent(
    list(input$clear_brush, input$run_outlier, input$out_mode, input$out_view_dim,
         input$out_var, input$out_x_var, input$out_y_var),
    { brushed_ids(NULL) },
    ignoreInit = TRUE
  )
  
  observeEvent(suppressWarnings(event_data("plotly_selected", source = "out_main")), {
    req(identical(input$main_tabs, "tab_out"))
    if (identical(input$out_mode, "multi") && identical(input$out_view_dim, "3d")) return(NULL)
    sel <- suppressWarnings(event_data("plotly_selected", source = "out_main"))
    res <- outlier_res()
    req(res)
    if (is.null(sel) || !is.data.frame(sel) || nrow(sel) == 0) {
      brushed_ids(NULL)
    } else {
      df_norm <- res$data %>% dplyr::filter(!Is_Outlier)
      df_out  <- res$data %>% dplyr::filter(Is_Outlier)
      ids <- extract_brushed_ids(sel, df_norm, df_out)
      brushed_ids(if (length(ids) > 0) ids else NULL)
    }
  }, ignoreNULL = FALSE)
  
  # TAB 1: DATA EXPLORER & EDA
  eda_data <- reactive({
    climate_df %>%
      dplyr::filter(year >= input$eda_years[1], year <= input$eda_years[2])
  })
  
  output$kpi_n    <- renderText({ format(nrow(eda_data()), big.mark = ",") })
  output$kpi_mean <- renderText({ sprintf("%.2f", mean(eda_data()[[input$eda_var]], na.rm = TRUE)) })
  output$kpi_sd   <- renderText({ sprintf("%.2f", sd(eda_data()[[input$eda_var]], na.rm = TRUE)) })
  output$kpi_max  <- renderText({ sprintf("%.2f", max(eda_data()[[input$eda_var]], na.rm = TRUE)) })
  
  output$eda_trend_plot <- renderPlotly({
    df_annual <- eda_data() %>%
      dplyr::group_by(year, enso_phase) %>%
      dplyr::summarise(mean_val = mean(.data[[input$eda_var]], na.rm = TRUE), .groups = "drop") %>%
      dplyr::filter(!is.na(mean_val)) %>%
      dplyr::arrange(year)
    
    req(nrow(df_annual) > 0)
    var_label <- names(var_choices)[var_choices == input$eda_var]
    
    p <- plot_ly() %>%
      add_trace(
        data = df_annual, x = ~year, y = ~mean_val,
        type = "scatter", mode = "lines", name = "Annual Mean",
        line = list(color = "#6A0D3F", width = 2),
        hoverinfo = "text",
        text = ~paste0("Year: ", year, "<br>", var_label, ": ", round(mean_val, 2), "<br>ENSO: ", enso_phase)
      )
    
    if (nrow(df_annual) >= 5) {
      trend_vals <- tryCatch(predict(loess(mean_val ~ year, data = df_annual)), error = function(e) NULL)
      if (!is.null(trend_vals)) {
        p <- p %>% add_trace(
          data = df_annual %>% dplyr::mutate(trend = as.numeric(trend_vals)),
          x = ~year, y = ~trend,
          type = "scatter", mode = "lines", name = "LOESS Trend",
          line = list(color = "#EC407A", width = 2.2, dash = "dash"),
          hoverinfo = "none"
        )
      }
    }
    
    if (input$eda_enso) {
      for (ph in levels(climate_df$enso_phase)) {
        df_sub <- df_annual %>% dplyr::filter(enso_phase == ph)
        if (nrow(df_sub) > 0) {
          lbl <- ifelse(ph == "Transition (El Nino/La Nina)", "Transition (2010)", ph)
          p <- p %>% add_trace(
            data = df_sub, x = ~year, y = ~mean_val,
            type = "scatter", mode = "markers", name = lbl,
            marker = list(
              color = unname(enso_colors[ph]),
              symbol = unname(enso_symbols[ph]),
              size = ifelse(ph == "Neutral", 7, 9.5)
            ),
            hoverinfo = "text",
            text = ~paste0("Year: ", year, "<br>", var_label, ": ", round(mean_val, 2), "<br>ENSO: ", lbl)
          )
        }
      }
    } else {
      p <- p %>% add_trace(
        data = df_annual, x = ~year, y = ~mean_val,
        type = "scatter", mode = "markers", name = "Annual Value",
        marker = list(color = "#C2185B", size = 7),
        hoverinfo = "text",
        text = ~paste0("Year: ", year, "<br>", var_label, ": ", round(mean_val, 2))
      )
    }
    
    ann_list <- list()
    if (isTRUE(input$eda_annotate) && nrow(df_annual) >= 2) {
      row_hi <- df_annual[which.max(df_annual$mean_val), ]
      row_lo <- df_annual[which.min(df_annual$mean_val), ]
      ann_list[[1]] <- list(
        x = row_hi$year, y = row_hi$mean_val,
        text = paste0("Peak: ", row_hi$year, " (", sprintf("%.2f", row_hi$mean_val), ")"),
        showarrow = TRUE, arrowhead = 2, ax = 0, ay = -34,
        font = list(size = 11, color = "#6A0D3F"),
        bgcolor = "#FCE4EC", bordercolor = "#C2185B"
      )
      ann_list[[2]] <- list(
        x = row_lo$year, y = row_lo$mean_val,
        text = paste0("Low: ", row_lo$year, " (", sprintf("%.2f", row_lo$mean_val), ")"),
        showarrow = TRUE, arrowhead = 2, ax = 0, ay = 34,
        font = list(size = 11, color = "#0072B2"),
        bgcolor = "#E3F2FD", bordercolor = "#0072B2"
      )
      if (1998 %in% df_annual$year && row_hi$year != 1998 && row_lo$year != 1998) {
        r98 <- df_annual[df_annual$year == 1998, ][1, ]
        ann_list[[3]] <- list(
          x = 1998, y = r98$mean_val,
          text = "1997–98 El Niño",
          showarrow = TRUE, arrowhead = 2, ax = 28, ay = -26,
          font = list(size = 10, color = "#C2185B"),
          bgcolor = "rgba(255,255,255,0.9)", bordercolor = "#C2185B"
        )
      }
    }
    
    p %>% layout(
      title = list(text = paste("Annual Mean:", var_label), font = list(size = 15, color = "#6A0D3F")),
      xaxis = list(title = "Year"),
      yaxis = list(title = var_label),
      legend = list(orientation = "h", y = -0.22),
      annotations = ann_list,
      hovermode = "closest"
    )
  })
  
  output$eda_monthly_plot <- renderPlotly({
    var_label <- names(var_choices)[var_choices == input$eda_var]
    df_m <- eda_data() %>%
      dplyr::group_by(month_name) %>%
      dplyr::summarise(
        mean_val = mean(.data[[input$eda_var]], na.rm = TRUE),
        sd_val   = sd(.data[[input$eda_var]], na.rm = TRUE),
        .groups = "drop"
      )
    
    plot_ly(
      data = df_m, x = ~month_name, y = ~mean_val,
      type = "bar", name = "Monthly Mean",
      marker = list(color = "#EC407A", line = list(color = "#AD1457", width = 1)),
      error_y = list(type = "data", array = ~sd_val, color = "#6A0D3F", thickness = 1.2),
      hoverinfo = "text",
      text = ~paste0(month_name, "<br>Mean: ", round(mean_val, 2), "<br>SD: ", round(sd_val, 2))
    ) %>%
      layout(
        title = list(text = paste("Seasonal Cycle:", var_label), font = list(size = 14, color = "#6A0D3F")),
        xaxis = list(title = "Month"),
        yaxis = list(title = var_label),
        showlegend = FALSE
      )
  })
  
  output$eda_season_table <- renderDT({
    eda_data() %>%
      dplyr::group_by(season) %>%
      dplyr::summarise(
        Days = dplyr::n(),
        Mean = mean(.data[[input$eda_var]], na.rm = TRUE),
        SD = sd(.data[[input$eda_var]], na.rm = TRUE),
        Median = median(.data[[input$eda_var]], na.rm = TRUE),
        IQR = IQR(.data[[input$eda_var]], na.rm = TRUE),
        Min = min(.data[[input$eda_var]], na.rm = TRUE),
        Max = max(.data[[input$eda_var]], na.rm = TRUE),
        .groups = "drop"
      ) %>%
      dplyr::mutate(dplyr::across(c(Mean, SD, Median, IQR, Min, Max), ~ round(.x, 2))) %>%
      datatable(
        colnames = c("Season", "n", "Mean", "SD", "Median", "IQR", "Min", "Max"),
        options = list(dom = "t", scrollX = TRUE),
        rownames = FALSE
      )
  })
  
  # TAB 2: HYPOTHESIS TESTING & ANOVA
  inf_test_obj <- reactive({
    fml <- as.formula(paste(input$inf_var, "~", input$inf_group))
    g_vec <- droplevels(climate_df[[input$inf_group]])
    x_vec <- climate_df[[input$inf_var]]
    n_groups <- length(levels(g_vec))
    n_total <- sum(is.finite(x_vec))
    
    if (n_groups == 2) {
      if (input$inf_type == "param") {
        res <- t.test(fml, data = climate_df, var.equal = FALSE, conf.level = 1 - input$inf_alpha)
        eff <- calc_cohens_d(x_vec, g_vec)
        list(
          kind = "Welch Two-Sample t-test",
          stat = sprintf("t = %.3f", unname(res$statistic)),
          df = sprintf("%.2f", unname(res$parameter)),
          pval = res$p.value,
          effect_str = sprintf("Cohen's d = %.3f (%s; %s)", eff$value, eff$label, eff$contrast),
          effect_short = sprintf("d = %.2f (%s)", eff$value, eff$label),
          obj = res,
          aov_fit = aov(fml, data = climate_df),
          n_groups = n_groups
        )
      } else {
        res <- wilcox.test(fml, data = climate_df, conf.int = TRUE, conf.level = 1 - input$inf_alpha)
        eff <- calc_rank_biserial_r(res$statistic, x_vec, g_vec)
        list(
          kind = "Wilcoxon Rank-Sum (Mann-Whitney U) Test",
          stat = sprintf("W = %.1f", unname(res$statistic)),
          df = "Non-parametric (rank-based)",
          pval = res$p.value,
          effect_str = sprintf("Rank-biserial r = %.3f (%s; %s)", eff$value, eff$label, eff$contrast),
          effect_short = sprintf("r = %.2f (%s)", eff$value, eff$label),
          obj = res,
          aov_fit = aov(fml, data = climate_df),
          n_groups = n_groups
        )
      }
    } else {
      aov_mod <- aov(fml, data = climate_df)
      if (input$inf_type == "param") {
        s <- summary(aov_mod)[[1]]
        eff <- calc_anova_effects(aov_mod)
        list(
          kind = "One-Way ANOVA (Tukey-Kramer for unbalanced groups)",
          stat = sprintf("F = %.3f", s[["F value"]][1]),
          df = sprintf("df1 = %d, df2 = %d", s[["Df"]][1], s[["Df"]][2]),
          pval = s[["Pr(>F)"]][1],
          effect_str = sprintf("η² = %.4f, ω² = %.4f (%s)", eff$eta2, eff$omega2, eff$label),
          effect_short = sprintf("η² = %.3f (%s)", eff$eta2, eff$label),
          obj = aov_mod,
          aov_fit = aov_mod,
          n_groups = n_groups
        )
      } else {
        res <- kruskal.test(fml, data = climate_df)
        eff <- calc_kruskal_effects(res, n_total = n_total, k_groups = n_groups)
        list(
          kind = "Kruskal-Wallis Rank-Sum Test",
          stat = sprintf("chi-squared = %.3f", unname(res$statistic)),
          df = sprintf("%d", unname(res$parameter)),
          pval = res$p.value,
          effect_str = sprintf("ε² = %.4f, η²_H = %.4f (%s)", eff$eps2, eff$eta2_h, eff$label),
          effect_short = sprintf("η²_H = %.3f (%s)", eff$eta2_h, eff$label),
          obj = res,
          aov_fit = aov_mod,
          n_groups = n_groups
        )
      }
    }
  })
  
  output$inf_plot <- renderPlotly({
    var_label <- names(var_choices)[var_choices == input$inf_var]
    info <- inf_test_obj()
    df_p <- data.frame(
      grp = droplevels(climate_df[[input$inf_group]]),
      val = climate_df[[input$inf_var]]
    )
    pal <- if (input$inf_group == "season") {
      season_colors
    } else if (input$inf_group == "enso_phase") {
      enso_colors[levels(df_p$grp)]
    } else {
      rep_len(cb_palette, length(levels(df_p$grp)))
    }
    
    p <- plot_ly(
      data = df_p, x = ~grp, y = ~val,
      color = ~grp, colors = pal,
      type = "violin",
      box = list(visible = TRUE),
      meanline = list(visible = TRUE),
      points = FALSE,
      opacity = 0.80
    )
    
    ann_list <- list()
    if (isTRUE(input$inf_show_means)) {
      grp_stats <- df_p %>%
        dplyr::group_by(grp) %>%
        dplyr::summarise(m = mean(val, na.rm = TRUE), y_top = quantile(val, 0.995, na.rm = TRUE), .groups = "drop")
      for (i in seq_len(nrow(grp_stats))) {
        ann_list[[i]] <- list(
          x = as.character(grp_stats$grp[i]),
          y = grp_stats$y_top[i],
          text = paste0("Mean = ", sprintf("%.2f", grp_stats$m[i])),
          showarrow = FALSE, yshift = 12,
          font = list(size = 10.5, color = "#6A0D3F"),
          bgcolor = "rgba(255,245,248,0.88)", bordercolor = "#F48FB1"
        )
      }
    }
    
    grp_title <- switch(input$inf_group,
                        "season" = "Season",
                        "decade" = "Decade",
                        "enso_phase" = "ENSO Phase")
    
    p %>% layout(
      title = list(
        text = paste0(var_label, " by ", grp_title,
                      "<br><sup>p ", ifelse(info$pval < 0.0001, "< 0.0001", paste0("= ", sprintf("%.4f", info$pval))),
                      "  |  ", info$effect_short, "</sup>"),
        font = list(size = 14, color = "#6A0D3F")
      ),
      xaxis = list(title = grp_title),
      yaxis = list(title = var_label),
      annotations = ann_list,
      showlegend = FALSE
    )
  })
  
  output$inf_decision <- renderPrint({
    info <- inf_test_obj()
    decision <- ifelse(
      info$pval < input$inf_alpha,
      "Reject H0 (statistically significant difference detected)",
      "Fail to reject H0 (insufficient evidence of a difference)"
    )
    cat("Test:            ", info$kind, "\n")
    cat("Test Statistic:  ", info$stat, "\n")
    cat("Degrees Freedom: ", info$df, "\n")
    cat("p-value:         ", fmt_p(info$pval), "\n")
    cat("Effect Size:     ", info$effect_str, "\n")
    cat("Alpha (α):       ", input$inf_alpha, "\n")
    cat("Decision:        ", decision, "\n")
  })
  
  output$inf_summary <- renderPrint({
    info <- inf_test_obj()
    if (inherits(info$obj, "aov")) print(summary(info$obj)) else print(info$obj)
  })
  
  output$inf_assumptions <- renderPrint({
    fml <- as.formula(paste(input$inf_var, "~", input$inf_group))
    info <- inf_test_obj()
    cat("1) Levene's Test for Homogeneity of Variance (center = median):\n")
    print(car::leveneTest(fml, data = climate_df))
    
    resids <- residuals(info$aov_fit)
    set.seed(123)
    n_sub <- min(5000L, length(resids))
    sub_res <- sample(resids, n_sub)
    cat(sprintf("\n2) Shapiro-Wilk Normality Test on MODEL RESIDUALS (n = %s subsample):\n",
                format(n_sub, big.mark = ",")))
    print(shapiro.test(sub_res))
    
    counts <- table(droplevels(climate_df[[input$inf_group]]))
    if (max(counts) / min(counts) > 1.2) {
      cat(sprintf("\n3) Design Balance Note: Group sizes are unbalanced (min = %s, max = %s).\n",
                  format(min(counts), big.mark = ","), format(max(counts), big.mark = ",")))
      cat("   TukeyHSD() automatically applies the Tukey-Kramer adjustment.\n")
    }
    cat("\nTip: With large n, tiny deviations from normality yield small p-values;\n")
    cat("pair formal tests with visual checks and non-parametric robustness.\n")
  })
  
  output$inf_group_table <- renderDT({
    climate_df %>%
      dplyr::group_by(Group = .data[[input$inf_group]]) %>%
      dplyr::summarise(
        n = dplyr::n(),
        Mean = mean(.data[[input$inf_var]], na.rm = TRUE),
        SD = sd(.data[[input$inf_var]], na.rm = TRUE),
        Median = median(.data[[input$inf_var]], na.rm = TRUE),
        IQR = IQR(.data[[input$inf_var]], na.rm = TRUE),
        .groups = "drop"
      ) %>%
      dplyr::mutate(dplyr::across(c(Mean, SD, Median, IQR), ~ round(.x, 3))) %>%
      datatable(options = list(dom = "t", scrollX = TRUE), rownames = FALSE)
  })
  
  output$inf_posthoc <- renderPrint({
    info <- inf_test_obj()
    if (info$n_groups == 2) {
      cat("Only 2 groups selected — post-hoc pairwise adjustment is not required.")
    } else if (input$inf_type == "param") {
      print(TukeyHSD(info$obj, conf.level = 1 - input$inf_alpha))
    } else {
      print(pairwise.wilcox.test(
        climate_df[[input$inf_var]],
        droplevels(climate_df[[input$inf_group]]),
        p.adjust.method = "bonferroni"
      ))
    }
  })
  
  output$inf_tukey_ui <- renderUI({
    info <- inf_test_obj()
    if (info$n_groups > 2 && input$inf_type == "param") {
      plotlyOutput("inf_tukey_plot", height = "270px")
    } else {
      NULL
    }
  })
  
  output$inf_tukey_plot <- renderPlotly({
    info <- inf_test_obj()
    req(info$n_groups > 2, input$inf_type == "param")
    tk <- TukeyHSD(info$obj, conf.level = 1 - input$inf_alpha)[[1]]
    df_tk <- data.frame(
      pair = rownames(tk),
      diff = tk[, "diff"],
      lwr  = tk[, "lwr"],
      upr  = tk[, "upr"],
      padj = tk[, "p adj"],
      stringsAsFactors = FALSE
    ) %>%
      dplyr::mutate(sig = padj < input$inf_alpha)
    
    plot_ly(
      data = df_tk, x = ~diff, y = ~pair,
      color = ~sig, colors = c("FALSE" = "#7F8C8D", "TRUE" = "#C2185B"),
      type = "scatter", mode = "markers",
      marker = list(size = 8),
      error_x = list(type = "data", symmetric = FALSE, array = ~(upr - diff), arrayminus = ~(diff - lwr)),
      hoverinfo = "text",
      text = ~paste0(pair, "<br>Diff: ", round(diff, 3),
                     "<br>CI: [", round(lwr, 3), ", ", round(upr, 3), "]",
                     "<br>p adj: ", fmt_p(padj))
    ) %>%
      layout(
        title = list(text = "Tukey HSD Family-Wise Confidence Intervals", font = list(size = 13, color = "#6A0D3F")),
        xaxis = list(title = "Difference in Group Means"),
        yaxis = list(title = ""),
        legend = list(title = list(text = "Significant")),
        shapes = list(list(
          type = "line", x0 = 0, x1 = 0, y0 = 0, y1 = 1, yref = "paper",
          line = list(color = "#6A0D3F", dash = "dash", width = 1.4)
        ))
      )
  })
  
  # TAB 3: GENERAL LINEAR MODELS 
  glm_bundle <- eventReactive(input$run_glm, {
    if (input$glm_model_type == "gaussian") {
      preds <- setdiff(input$glm_preds_gauss, input$glm_resp_gauss)
      validate(need(length(preds) > 0, "Select at least one predictor different from the response variable."))
      data_used <- climate_df
      fml <- as.formula(paste(input$glm_resp_gauss, "~", paste(preds, collapse = " + ")))
      mod <- tryCatch(
        glm(fml, data = data_used, family = gaussian(link = "identity")),
        error = function(e) { showNotification(paste("GLM Error:", e$message), type = "error"); NULL }
      )
      req(mod)
      list(mod = mod, data = data_used, fml = fml, dropped = 0L,
           family_type = "gaussian", comp_mod = NULL, cutoff_note = "")
    } else if (input$glm_model_type == "gamma") {
      preds <- input$glm_preds_gamma
      validate(need(length(preds) > 0, "Select at least one predictor for the Gamma GLM."))
      cut_val <- as.numeric(input$glm_wet_cutoff)
      data_used <- if (cut_val == 0) {
        climate_df %>% dplyr::filter(rain_mm_day > 0)
      } else {
        climate_df %>% dplyr::filter(rain_mm_day >= cut_val)
      }
      dropped <- nrow(climate_df) - nrow(data_used)
      fml <- as.formula(paste("rain_mm_day ~", paste(preds, collapse = " + ")))
      mod <- tryCatch(
        glm(fml, data = data_used, family = Gamma(link = "log")),
        error = function(e) { showNotification(paste("GLM Error:", e$message), type = "error"); NULL }
      )
      req(mod)
      list(mod = mod, data = data_used, fml = fml, dropped = dropped,
           family_type = "gamma", comp_mod = NULL,
           cutoff_note = sprintf("Retained n = %s wet days (dropped %s dry/trace days)",
                                 format(nrow(data_used), big.mark = ","),
                                 format(dropped, big.mark = ",")))
    } else {
      preds <- setdiff(input$glm_preds_count, input$glm_resp_count)
      validate(need(length(preds) > 0, "Select at least one monthly predictor different from the response."))
      data_used <- monthly_df
      fml <- as.formula(paste(input$glm_resp_count, "~", paste(preds, collapse = " + ")))
      pois_mod <- tryCatch(
        glm(fml, data = data_used, family = poisson(link = "log")),
        error = function(e) { showNotification(paste("Poisson GLM Error:", e$message), type = "error"); NULL }
      )
      nb_mod <- tryCatch(MASS::glm.nb(fml, data = data_used), error = function(e) NULL)
      if (input$glm_model_type == "poisson") {
        req(pois_mod)
        list(mod = pois_mod, data = data_used, fml = fml, dropped = 0L,
             family_type = "poisson", comp_mod = nb_mod, cutoff_note = "")
      } else {
        validate(need(!is.null(nb_mod), "Negative Binomial model did not converge for this specification. Try Poisson or different predictors."))
        list(mod = nb_mod, data = data_used, fml = fml, dropped = 0L,
             family_type = "nb", comp_mod = pois_mod, cutoff_note = "")
      }
    }
  }, ignoreNULL = FALSE)
  
  glm_diag_list <- reactive({
    b <- glm_bundle()
    req(b$mod)
    build_glm_diag_plots(b$mod)
  })
  
  output$glm_coef_table <- renderDT({
    b <- glm_bundle()
    mod <- b$mod
    req(mod)
    is_log <- identical(mod$family$link, "log")
    df_coef <- broom::tidy(mod) %>%
      dplyr::mutate(
        CI_95 = sprintf("[%.4f, %.4f]", estimate - 1.96 * std.error, estimate + 1.96 * std.error),
        exp_beta = if (is_log) sprintf("%.4f", exp(estimate)) else "—",
        p_value = fmt_p(p.value),
        estimate = round(estimate, 4),
        std.error = round(std.error, 4),
        statistic = round(statistic, 3)
      ) %>%
      dplyr::select(term, estimate, std.error, CI_95, exp_beta, statistic, p_value)
    
    datatable(
      df_coef,
      colnames = c("Term", "Estimate (β)", "Std. Error", "95% Wald CI",
                   if (is_log) "exp(β) Ratio" else "exp(β)", "t / z Stat", "p-value"),
      options = list(dom = "t", pageLength = 25, scrollX = TRUE),
      rownames = FALSE
    )
  })
  
  output$glm_fit_stats <- renderPrint({
    b <- glm_bundle()
    mod <- b$mod
    req(mod)
    n_used <- nrow(b$data)
    dev_disp <- mod$deviance / mod$df.residual
    p_chi2 <- sum(residuals(mod, type = "pearson")^2, na.rm = TRUE)
    pearson_disp <- p_chi2 / mod$df.residual
    
    cat("Formula:          ", paste(deparse(b$fml, width.cutoff = 500L), collapse = " "), "\n")
    cat("Model Family:     ", mod$family$family, " | Link: ", mod$family$link, "\n", sep = "")
    cat("Sample Size (n):  ", format(n_used, big.mark = ","),
        if (b$dropped > 0) paste0("  (", format(b$dropped, big.mark = ","), " rows excluded)") else "", "\n", sep = "")
    cat("AIC:              ", sprintf("%.2f", AIC(mod)), " | BIC: ", sprintf("%.2f", BIC(mod)), "\n", sep = "")
    cat("Null Deviance:    ", sprintf("%.2f", mod$null.deviance), " on ", mod$df.null, " df\n", sep = "")
    cat("Residual Deviance:", sprintf("%.2f", mod$deviance), " on ", mod$df.residual, " df\n", sep = "")
    cat("Deviance / df:    ", sprintf("%.3f", dev_disp),
        " | Pearson χ² / df: ", sprintf("%.3f", pearson_disp), "\n", sep = "")
    
    if (b$family_type == "poisson" && (dev_disp > 1.2 || pearson_disp > 1.2)) {
      cat("Overdispersion Alert: Ratio > 1.2 — compare Negative Binomial below.\n")
    }
    if (!is.null(b$comp_mod)) {
      comp_name <- if (b$family_type == "poisson") "Negative Binomial" else "Poisson"
      cat(sprintf("\nModel Comparison: Current AIC = %.2f vs. %s AIC = %.2f\n",
                  AIC(mod), comp_name, AIC(b$comp_mod)))
      if (b$family_type == "nb" && !is.null(mod$theta)) {
        cat(sprintf("NB Dispersion Parameter (theta): %.3f (SE = %.3f)\n", mod$theta, mod$SE.theta))
      } else if (b$family_type == "poisson" && !is.null(b$comp_mod$theta)) {
        cat(sprintf("Alternative NB theta: %.3f (SE = %.3f)\n", b$comp_mod$theta, b$comp_mod$SE.theta))
      }
    }
  })
  
  output$glm_cooks_plot <- renderPlotly({
    b <- glm_bundle()
    mod <- b$mod
    req(mod)
    cd <- cooks.distance(mod)
    n <- length(cd)
    thresh <- 4 / n
    
    df_cd <- data.frame(Index = seq_len(n), CooksD = as.numeric(cd)) %>%
      dplyr::filter(is.finite(CooksD)) %>%
      dplyr::mutate(Influential = CooksD > thresh)
    
    top3 <- df_cd %>% dplyr::slice_max(order_by = CooksD, n = 3, with_ties = FALSE)
    df_infl <- df_cd %>% dplyr::filter(Influential)
    df_norm <- df_cd %>% dplyr::filter(!Influential)
    if (nrow(df_norm) > 2500) {
      set.seed(42)
      df_norm <- df_norm %>% dplyr::slice_sample(n = 2500)
    }
    
    p <- plot_ly() %>%
      add_trace(
        data = df_norm, x = ~Index, y = ~CooksD,
        type = "scattergl", mode = "markers", name = "Normal",
        marker = list(color = "#0072B2", size = 5, opacity = 0.45),
        hoverinfo = "text",
        text = ~paste0("Index: ", Index, "<br>Cook's D: ", sprintf("%.6f", CooksD))
      )
    
    if (nrow(df_infl) > 0) {
      p <- p %>% add_trace(
        data = df_infl, x = ~Index, y = ~CooksD,
        type = "scattergl", mode = "markers",
        name = paste0("Influential (n = ", nrow(df_infl), ")"),
        marker = list(color = "#C2185B", size = 6, opacity = 0.85),
        hoverinfo = "text",
        text = ~paste0("Index: ", Index, "<br>Cook's D: ", sprintf("%.6f", CooksD))
      )
    }
    
    ann_list <- list(
      list(
        x = 0.02, xref = "paper", y = thresh, yref = "y",
        text = paste0("4/n = ", sprintf("%.5f", thresh)),
        showarrow = FALSE, yshift = 10, xanchor = "left",
        font = list(size = 10.5, color = "#C2185B"),
        bgcolor = "rgba(255,245,248,0.9)"
      )
    )
    for (i in seq_len(nrow(top3))) {
      lbl_date <- if ("date" %in% names(b$data) && top3$Index[i] <= nrow(b$data)) {
        as.character(b$data$date[top3$Index[i]])
      } else {
        paste0("Idx ", top3$Index[i])
      }
      ann_list[[i + 1]] <- list(
        x = top3$Index[i], y = top3$CooksD[i],
        text = paste0("#", i, " ", lbl_date),
        showarrow = TRUE, arrowhead = 2, ax = 0, ay = -22 - (i - 1) * 14,
        font = list(size = 9.5, color = "#6A0D3F"),
        bgcolor = "#FCE4EC", bordercolor = "#C2185B"
      )
    }
    
    p %>% layout(
      title = list(text = "Cook's Distance Influence Diagnostics", font = list(size = 14, color = "#6A0D3F")),
      xaxis = list(title = "Observation Index"),
      yaxis = list(title = "Cook's Distance"),
      legend = list(orientation = "h", y = -0.2),
      annotations = ann_list,
      shapes = list(list(
        type = "line", x0 = 0, x1 = 1, xref = "paper",
        y0 = thresh, y1 = thresh,
        line = list(color = "#C2185B", dash = "dash", width = 1.5)
      ))
    )
  })
  
  glm_sens_bundle <- reactive({
    req(isTRUE(input$glm_run_sens))
    b <- glm_bundle()
    mod <- b$mod
    req(mod)
    cd <- cooks.distance(mod)
    mult <- as.numeric(input$glm_cooks_mult)
    thresh <- mult * (4 / length(cd))
    keep <- is.finite(cd) & cd <= thresh
    n_rem <- sum(!keep)
    
    if (sum(keep) < 20 || n_rem == 0) {
      return(list(note = sprintf("Cutoff D > %.5f removed %d observations — no refit needed.", thresh, n_rem),
                  table = NULL))
    }
    
    df_sub <- b$data[keep, , drop = FALSE]
    mod_trim <- tryCatch({
      if (b$family_type == "gaussian") {
        glm(b$fml, data = df_sub, family = gaussian(link = "identity"))
      } else if (b$family_type == "gamma") {
        glm(b$fml, data = df_sub, family = Gamma(link = "log"))
      } else if (b$family_type == "poisson") {
        glm(b$fml, data = df_sub, family = poisson(link = "log"))
      } else {
        MASS::glm.nb(b$fml, data = df_sub)
      }
    }, error = function(e) NULL)
    
    if (is.null(mod_trim)) {
      return(list(note = "Trimmed model failed to converge at this cutoff.", table = NULL))
    }
    
    t1 <- broom::tidy(mod) %>% dplyr::select(term, beta_full = estimate, p_full = p.value)
    t2 <- broom::tidy(mod_trim) %>% dplyr::select(term, beta_trim = estimate, p_trim = p.value)
    
    tbl <- dplyr::left_join(t1, t2, by = "term") %>%
      dplyr::mutate(
        pct_change = ifelse(abs(beta_full) > 1e-12,
                            sprintf("%+.2f%%", 100 * (beta_trim - beta_full) / abs(beta_full)), "N/A"),
        beta_full = round(beta_full, 4),
        beta_trim = round(beta_trim, 4),
        p_full = fmt_p(p_full),
        p_trim = fmt_p(p_trim)
      )
    
    note <- sprintf(
      "Cutoff D > %.5f (%sx × 4/n): removed %s of %s observations (%.2f%%). AIC: %.2f (full) → %.2f (trimmed).",
      thresh, input$glm_cooks_mult, format(n_rem, big.mark = ","),
      format(nrow(b$data), big.mark = ","), 100 * n_rem / nrow(b$data),
      AIC(mod), AIC(mod_trim)
    )
    list(note = note, table = tbl)
  })
  
  output$glm_sens_note <- renderText({ glm_sens_bundle()$note })
  
  output$glm_sens_table <- renderDT({
    tbl <- glm_sens_bundle()$table
    req(tbl)
    datatable(
      tbl,
      colnames = c("Term", "β (Full)", "p (Full)", "β (Trimmed)", "p (Trimmed)", "% Change in β"),
      options = list(dom = "t", pageLength = 20, scrollX = TRUE),
      rownames = FALSE
    )
  })
  
  output$glm_diag_1 <- renderPlot({ glm_diag_list()$resid_fitted })
  output$glm_diag_2 <- renderPlot({ glm_diag_list()$qq })
  output$glm_diag_3 <- renderPlot({ glm_diag_list()$scale_loc })
  output$glm_diag_4 <- renderPlot({ glm_diag_list()$resid_lev })
  
  output$dl_glm_diag <- downloadHandler(
    filename = function() {
      paste0("GLM_4Panel_Diagnostics_", input$glm_model_type, "_", Sys.Date(), ".png")
    },
    content = function(file) {
      plots <- glm_diag_list()
      png(filename = file, width = 3200, height = 2400, res = 300)
      on.exit(dev.off(), add = TRUE)
      grid::grid.newpage()
      grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 2)))
      print(plots$resid_fitted, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
      print(plots$qq,           vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
      print(plots$scale_loc,    vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
      print(plots$resid_lev,    vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 2))
    }
  )
  
  # TAB 4: ADVANCED OUTLIER DETECTION 
  outlier_res <- eventReactive(input$run_outlier, {
    withProgress(message = "Computing anomalies...", value = 0.35, {
      if (input$out_mode == "uni") {
        df <- climate_df
        if (input$out_var == "rain_mm_day" && isTRUE(input$out_wet_only)) {
          df <- df %>% dplyr::filter(rain_mm_day > 0)
        }
        x <- df[[input$out_var]]
        grubbs <- calc_grubbs_test(x, dates = df$date, alpha = 0.05)
        
        if (input$out_method == "zscore") {
          score <- as.numeric(scale(x))
          is_out <- abs(score) > input$out_z_thresh
          metric_name <- paste0("Z-Score (|z| > ", input$out_z_thresh, ")")
          thresh_val <- input$out_z_thresh
        } else if (input$out_method == "iqr") {
          mult <- as.numeric(input$out_iqr_mult)
          q1 <- quantile(x, 0.25, na.rm = TRUE)
          q3 <- quantile(x, 0.75, na.rm = TRUE)
          iqr_v <- q3 - q1
          score <- x
          is_out <- x < (q1 - mult * iqr_v) | x > (q3 + mult * iqr_v)
          metric_name <- paste0("IQR Rule (", mult, " × IQR)")
          thresh_val <- q3 + mult * iqr_v
        } else {
          score <- calc_mod_z(x)
          is_out <- abs(score) > input$out_z_thresh
          metric_name <- paste0("Modified Z-Score / MAD (|M| > ", input$out_z_thresh, ")")
          thresh_val <- input$out_z_thresh
        }
        
        df$Anomaly_Score <- round(score, 3)
        df$Is_Outlier <- is_out
        list(data = df, metric = metric_name, thresh = thresh_val,
             grubbs = grubbs, mcd_conf = NULL, mode = "uni")
      } else {
        df <- climate_df
        X <- as.matrix(df[, c("temp_c", "rain_mm_day", "evap_mm_day")])
        thresh_val <- qchisq(input$out_chisq_prob, df = 3)
        md_class <- mahalanobis(X, center = colMeans(X), cov = cov(X))
        mcd_conf <- NULL
        
        if (isTRUE(input$out_robust_mcd)) {
          mcd_res <- tryCatch(
            robustbase::covMcd(X, alpha = input$out_mcd_alpha, nsamp = 500),
            error = function(e) {
              showNotification(paste("MCD failed, using classical Mahalanobis:", e$message), type = "warning")
              NULL
            }
          )
          if (!is.null(mcd_res)) {
            md <- mahalanobis(X, center = mcd_res$center, cov = mcd_res$cov)
            metric_name <- sprintf("Robust Mahalanobis D² (MCD, α = %.2f)", input$out_mcd_alpha)
            mcd_conf <- table(
              Classical = ifelse(md_class > thresh_val, "Outlier", "Normal"),
              Robust_MCD = ifelse(md > thresh_val, "Outlier", "Normal")
            )
          } else {
            md <- md_class
            metric_name <- "Classical Mahalanobis D²"
          }
        } else {
          md <- md_class
          metric_name <- "Classical Mahalanobis D²"
        }
        
        df$Anomaly_Score <- round(md, 3)
        df$Is_Outlier <- md > thresh_val
        list(data = df, metric = metric_name, thresh = thresh_val,
             grubbs = NULL, mcd_conf = mcd_conf, mode = "multi")
      }
    })
  }, ignoreNULL = FALSE)
  
  output$out_warning_banner <- renderUI({
    res <- outlier_res()
    pct_out <- 100 * mean(res$data$Is_Outlier, na.rm = TRUE)
    if (res$mode == "uni" && input$out_var == "rain_mm_day" && input$out_method == "modz" && pct_out > 10) {
      pct_zero <- 100 * mean(res$data$rain_mm_day == 0, na.rm = TRUE)
      div(
        class = "status-banner-warn",
        icon("exclamation-triangle"),
        sprintf(
          " Zero-Inflation Alert: Evaluated rainfall subset has %.1f%% zeros, causing Modified Z-Score (MAD) to flag %.1f%% of days. Toggle 'Evaluate wet days only' or prefer IQR (3.0×) / Mahalanobis D² for rainfall anomalies.",
          pct_zero, pct_out
        )
      )
    } else if (res$mode == "multi" && input$out_view_dim == "3d") {
      div(
        class = "status-banner-info",
        icon("info-circle"),
        " 3D Interactive Mode: Drag to rotate and scroll to zoom across Temperature, Rainfall, and Evaporation simultaneously. Switch to '2D Brushable Scatterplot' to use box/lasso selection."
      )
    } else {
      NULL
    }
  })
  
  output$out_main_plot <- renderPlotly({
    res <- outlier_res()
    df <- res$data
    df_norm <- df %>% dplyr::filter(!Is_Outlier)
    df_out  <- df %>% dplyr::filter(Is_Outlier)
    
    if (res$mode == "uni") {
      var_col <- input$out_var
      var_label <- names(var_choices)[var_choices == var_col]
      p <- plot_ly(source = "out_main")
      if (nrow(df_norm) > 0) {
        p <- p %>% add_trace(
          data = df_norm, x = ~date, y = df_norm[[var_col]],
          customdata = ~row_id, key = ~row_id,
          type = "scattergl", mode = "markers", name = "Normal",
          marker = list(color = "#5D6D7E", size = 4, opacity = 0.40),
          hoverinfo = "text",
          text = ~paste0("Date: ", date, "<br>", var_label, ": ", round(df_norm[[var_col]], 2),
                         "<br>Score: ", Anomaly_Score)
        )
      }
      if (nrow(df_out) > 0) {
        p <- p %>% add_trace(
          data = df_out, x = ~date, y = df_out[[var_col]],
          customdata = ~row_id, key = ~row_id,
          type = "scattergl", mode = "markers", name = "Outlier",
          marker = list(color = "#C2185B", size = 6, opacity = 0.85),
          hoverinfo = "text",
          text = ~paste0("Date: ", date, "<br>", var_label, ": ", round(df_out[[var_col]], 2),
                         "<br>Score: ", Anomaly_Score, "<br>ENSO: ", enso_phase)
        )
      }
      ann_list <- list()
      if (isTRUE(input$out_annotate) && nrow(df_out) > 0) {
        top3 <- df_out %>% dplyr::slice_max(order_by = abs(Anomaly_Score), n = 3, with_ties = FALSE)
        for (i in seq_len(nrow(top3))) {
          ann_list[[i]] <- list(
            x = as.character(top3$date[i]),
            y = top3[[var_col]][i],
            text = paste0(as.character(top3$date[i]), ": ", sprintf("%.1f", top3[[var_col]][i])),
            showarrow = TRUE, arrowhead = 2, ax = 0, ay = -20 - (i - 1) * 16,
            font = list(size = 9.5, color = "#6A0D3F"),
            bgcolor = "#FCE4EC", bordercolor = "#C2185B"
          )
        }
      }
      p %>%
        event_register("plotly_selected") %>%
        layout(
          title = list(text = paste("Univariate Anomalies:", res$metric), font = list(size = 13.5, color = "#6A0D3F")),
          xaxis = list(title = "Date"),
          yaxis = list(title = var_label),
          dragmode = "select",
          legend = list(orientation = "h", y = -0.2),
          annotations = ann_list
        ) %>%
        config(modeBarButtonsToAdd = list("select2d", "lasso2d"))
    } else if (input$out_view_dim == "3d") {
      p <- plot_ly() %>%
        add_trace(
          data = df_norm, x = ~temp_c, y = ~rain_mm_day, z = ~evap_mm_day,
          type = "scatter3d", mode = "markers", name = "Normal",
          marker = list(color = "#0072B2", size = 2.2, opacity = 0.25),
          hoverinfo = "text",
          text = ~paste0("Date: ", date, "<br>Temp: ", round(temp_c, 2), " °C",
                         "<br>Rain: ", round(rain_mm_day, 2), " mm/day",
                         "<br>Evap: ", round(evap_mm_day, 2), " mm/day",
                         "<br>D²: ", Anomaly_Score)
        )
      if (nrow(df_out) > 0) {
        p <- p %>% add_trace(
          data = df_out, x = ~temp_c, y = ~rain_mm_day, z = ~evap_mm_day,
          type = "scatter3d", mode = "markers", name = "Multivariate Outlier",
          marker = list(color = "#C2185B", size = 3.8, opacity = 0.90),
          hoverinfo = "text",
          text = ~paste0("Date: ", date, "<br>Temp: ", round(temp_c, 2), " °C",
                         "<br>Rain: ", round(rain_mm_day, 2), " mm/day",
                         "<br>Evap: ", round(evap_mm_day, 2), " mm/day",
                         "<br>D²: ", Anomaly_Score, "<br>ENSO: ", enso_phase)
        )
      }
      p %>% layout(
        title = list(text = paste("3D View:", res$metric), font = list(size = 13.5, color = "#6A0D3F")),
        scene = list(
          xaxis = list(title = "Temp (°C)"),
          yaxis = list(title = "Rain (mm/day)"),
          zaxis = list(title = "Evap (mm/day)")
        ),
        legend = list(orientation = "h", y = -0.05)
      )
    } else {
      x_col <- input$out_x_var
      y_col <- input$out_y_var
      x_lbl <- names(var_choices)[var_choices == x_col]
      y_lbl <- names(var_choices)[var_choices == y_col]
      p <- plot_ly(source = "out_main")
      if (nrow(df_norm) > 0) {
        p <- p %>% add_trace(
          data = df_norm, x = df_norm[[x_col]], y = df_norm[[y_col]],
          customdata = ~row_id, key = ~row_id,
          type = "scattergl", mode = "markers", name = "Normal",
          marker = list(color = "#0072B2", size = 4, opacity = 0.35),
          hoverinfo = "text",
          text = ~paste0("Date: ", date, "<br>Temp: ", round(temp_c, 2), " °C",
                         "<br>Rain: ", round(rain_mm_day, 2), " mm/day",
                         "<br>Evap: ", round(evap_mm_day, 2), " mm/day",
                         "<br>D²: ", Anomaly_Score)
        )
      }
      if (nrow(df_out) > 0) {
        p <- p %>% add_trace(
          data = df_out, x = df_out[[x_col]], y = df_out[[y_col]],
          customdata = ~row_id, key = ~row_id,
          type = "scattergl", mode = "markers", name = "Multivariate Outlier",
          marker = list(color = "#C2185B", size = 6, opacity = 0.85),
          hoverinfo = "text",
          text = ~paste0("Date: ", date, "<br>Temp: ", round(temp_c, 2), " °C",
                         "<br>Rain: ", round(rain_mm_day, 2), " mm/day",
                         "<br>Evap: ", round(evap_mm_day, 2), " mm/day",
                         "<br>D²: ", Anomaly_Score, "<br>ENSO: ", enso_phase)
        )
      }
      ann_list <- list()
      if (isTRUE(input$out_annotate) && nrow(df_out) > 0) {
        top3 <- df_out %>% dplyr::slice_max(order_by = Anomaly_Score, n = 3, with_ties = FALSE)
        for (i in seq_len(nrow(top3))) {
          ann_list[[i]] <- list(
            x = top3[[x_col]][i], y = top3[[y_col]][i],
            text = paste0(as.character(top3$date[i]), " (D²=", sprintf("%.0f", top3$Anomaly_Score[i]), ")"),
            showarrow = TRUE, arrowhead = 2, ax = 20, ay = -18 - (i - 1) * 16,
            font = list(size = 9.5, color = "#6A0D3F"),
            bgcolor = "#FCE4EC", bordercolor = "#C2185B"
          )
        }
      }
      p %>%
        event_register("plotly_selected") %>%
        layout(
          title = list(text = paste("2D View:", res$metric), font = list(size = 13.5, color = "#6A0D3F")),
          xaxis = list(title = x_lbl),
          yaxis = list(title = y_lbl),
          dragmode = "select",
          legend = list(orientation = "h", y = -0.2),
          annotations = ann_list
        ) %>%
        config(modeBarButtonsToAdd = list("select2d", "lasso2d"))
    }
  })
  
  output$out_diag_plot <- renderPlotly({
    res <- outlier_res()
    df <- res$data
    if (res$mode == "uni") {
      var_col <- input$out_var
      var_label <- names(var_choices)[var_choices == var_col]
      plot_ly(
        data = df, x = ~season, y = df[[var_col]],
        color = ~season, colors = season_colors, type = "box"
      ) %>%
        layout(
          title = list(text = "Seasonal Boxplot Diagnostic", font = list(size = 13.5, color = "#6A0D3F")),
          xaxis = list(title = "Season"),
          yaxis = list(title = var_label),
          showlegend = FALSE
        )
    } else {
      df_norm <- df %>% dplyr::filter(!Is_Outlier)
      df_out  <- df %>% dplyr::filter(Is_Outlier)
      peak_row <- df %>% dplyr::slice_max(order_by = Anomaly_Score, n = 1, with_ties = FALSE)
      p <- plot_ly() %>%
        add_trace(
          data = df_norm, x = ~date, y = ~Anomaly_Score,
          type = "scattergl", mode = "markers", name = "Normal",
          marker = list(color = "#5D6D7E", size = 4, opacity = 0.40),
          hoverinfo = "text",
          text = ~paste0("Date: ", date, "<br>D²: ", Anomaly_Score)
        )
      if (nrow(df_out) > 0) {
        p <- p %>% add_trace(
          data = df_out, x = ~date, y = ~Anomaly_Score,
          type = "scattergl", mode = "markers", name = "Outlier",
          marker = list(color = "#C2185B", size = 6, opacity = 0.85),
          hoverinfo = "text",
          text = ~paste0("Date: ", date, "<br>D²: ", Anomaly_Score, "<br>ENSO: ", enso_phase)
        )
      }
      ann_list <- list(
        list(
          x = 0.02, xref = "paper", y = res$thresh, yref = "y",
          text = paste0("χ² threshold = ", sprintf("%.2f", res$thresh)),
          showarrow = FALSE, yshift = 11, xanchor = "left",
          font = list(size = 10, color = "#C2185B"),
          bgcolor = "rgba(255,245,248,0.92)"
        )
      )
      if (nrow(peak_row) > 0 && isTRUE(input$out_annotate)) {
        ann_list[[2]] <- list(
          x = as.character(peak_row$date[1]), y = peak_row$Anomaly_Score[1],
          text = paste0("Peak: ", as.character(peak_row$date[1]), " (D²=", sprintf("%.1f", peak_row$Anomaly_Score[1]), ")"),
          showarrow = TRUE, arrowhead = 2, ax = 35, ay = 10,
          font = list(size = 9.5, color = "#6A0D3F"),
          bgcolor = "#FCE4EC", bordercolor = "#C2185B"
        )
      }
      p %>% layout(
        title = list(text = paste0(res$metric, " Over Time"), font = list(size = 13.5, color = "#6A0D3F")),
        xaxis = list(title = "Date"),
        yaxis = list(title = "Mahalanobis D²"),
        legend = list(orientation = "h", y = -0.2),
        annotations = ann_list,
        shapes = list(list(
          type = "line", x0 = 0, x1 = 1, xref = "paper",
          y0 = res$thresh, y1 = res$thresh,
          line = list(color = "#C2185B", dash = "dash", width = 1.5)
        ))
      )
    }
  })
  
  output$out_sens_table <- renderDT({
    res <- outlier_res()
    var_col <- input$sens_target_var
    var_lbl <- names(var_choices)[var_choices == var_col]
    tbl <- build_sensitivity_table(res$data, var_col, res$data$Is_Outlier, var_lbl)
    datatable(
      tbl,
      colnames = c("Metric", "With Outliers", "Without Outliers", "% Change"),
      options = list(dom = "t", pageLength = 15, scrollX = TRUE),
      rownames = FALSE
    )
  })
  
  output$out_mcd_agreement <- renderPrint({
    res <- outlier_res()
    req(!is.null(res$mcd_conf))
    print(res$mcd_conf)
    both <- sum(diag(res$mcd_conf))
    cat(sprintf("Overall agreement: %.2f%%\n", 100 * both / sum(res$mcd_conf)))
  })
  
  table_rows <- reactive({
    res <- outlier_res()
    ids <- brushed_ids()
    if (!is.null(ids) && length(ids) > 0) {
      res$data %>% dplyr::filter(row_id %in% ids) %>% dplyr::arrange(dplyr::desc(abs(Anomaly_Score)))
    } else {
      res$data %>% dplyr::filter(Is_Outlier) %>% dplyr::arrange(dplyr::desc(abs(Anomaly_Score)))
    }
  })
  
  output$brush_status_banner <- renderUI({
    ids <- brushed_ids()
    if (!is.null(ids) && length(ids) > 0) {
      sub <- table_rows()
      n_flagged <- sum(sub$Is_Outlier, na.rm = TRUE)
      div(
        class = "status-banner-ok",
        icon("crosshairs"),
        sprintf(" Active Brush Selection: %s points selected (%s flagged as outliers). Click 'Clear Brush Selection' to return to all detected anomalies.",
                format(nrow(sub), big.mark = ","), format(n_flagged, big.mark = ","))
      )
    } else {
      div(
        class = "status-banner-info",
        icon("info-circle"),
        " Showing all flagged anomalies. Drag a box or lasso on the 2D scatter plot above to brush and inspect any subset of observations."
      )
    }
  })
  
  output$out_summary_text <- renderPrint({
    res <- outlier_res()
    df_out <- res$data %>% dplyr::filter(Is_Outlier)
    pct <- 100 * nrow(df_out) / nrow(res$data)
    cat(sprintf("Method: %s | Flagged %s of %s observations (%.2f%%)\n",
                res$metric, format(nrow(df_out), big.mark = ","),
                format(nrow(res$data), big.mark = ","), pct))
    if (!is.null(res$grubbs) && is.finite(res$grubbs$G)) {
      g <- res$grubbs
      cat(sprintf("Grubbs' Test (single most extreme, assumes normality): value = %.2f on %s | G = %.3f vs. G_crit(0.05) = %.3f (%s)\n",
                  g$value, g$date, g$G, g$G_crit, ifelse(g$is_sig, "Significant", "Not Significant")))
    }
    sub <- table_rows()
    if (nrow(sub) > 0) {
      ec <- table(droplevels(sub$enso_phase))
      cat("ENSO Breakdown (shown rows): ",
          paste(names(ec), as.integer(ec), sep = " = ", collapse = " | "), "\n", sep = "")
    }
  })
  
  output$out_table <- renderDT({
    table_rows() %>%
      dplyr::select(date, year, season, enso_phase, temp_c, rain_mm_day, evap_mm_day, Anomaly_Score, Is_Outlier) %>%
      dplyr::mutate(
        dplyr::across(c(temp_c, rain_mm_day, evap_mm_day), ~ round(.x, 2)),
        Status = ifelse(Is_Outlier, "Outlier", "Normal")
      ) %>%
      dplyr::select(-Is_Outlier) %>%
      datatable(
        colnames = c("Date", "Year", "Season", "ENSO Phase", "Temp (°C)", "Rain (mm/day)", "Evap (mm/day)", "Score / D²", "Status"),
        options = list(pageLength = 10, scrollX = TRUE),
        rownames = FALSE
      )
  })
  
  output$dl_out_csv <- downloadHandler(
    filename = function() {
      tag <- if (!is.null(brushed_ids())) "brushed_selection" else paste0("anomalies_", input$out_mode)
      paste0("timor_leste_", tag, "_", Sys.Date(), ".csv")
    },
    content = function(file) {
      write.csv(
        table_rows() %>% dplyr::select(date, year, season, enso_phase, temp_c, rain_mm_day, evap_mm_day, Anomaly_Score, Is_Outlier),
        file, row.names = FALSE
      )
    }
  )
}
  # 5. Launch Dashboard
  shiny::runApp(shiny::shinyApp(ui = ui, server = server))
  