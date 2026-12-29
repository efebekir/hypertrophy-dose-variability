# Independent R cross-check via metafor::rma.mv and clubSandwich::coef_test(vcov = "CR2").

suppressPackageStartupMessages({
  library(metafor)
  library(clubSandwich)
  library(jsonlite)
})

build_V_coherent <- function(df, metric, rho = 0.6) {
  n <- nrow(df)
  V <- matrix(0, n, n)
  v_col <- paste0("v_", metric)
  vh_col <- paste0("v_hi_", metric)
  vl_col <- paste0("v_lo_", metric)
  studies <- unique(df$study_id)
  for (st in studies) {
    idx <- which(df$study_id == st)
    vi <- df[[v_col]][idx]
    vh <- df[[vh_col]][idx]
    vl <- df[[vl_col]][idx]
    hi <- as.character(df$arm_high_id[idx])
    lo <- as.character(df$arm_low_id[idx])
    ms <- as.character(df$measure[idx])
    m <- length(idx)
    S <- matrix(0, m, m)
    diag(S) <- vi
    if (m > 1) {
      for (a in 1:(m - 1)) {
        for (b in (a + 1):m) {
          c_m <- if (ms[a] == ms[b]) 1.0 else rho
          cab <- 0.0
          if (hi[a] == hi[b]) cab <- cab + sqrt(vh[a] * vh[b])
          if (lo[a] == lo[b]) cab <- cab + sqrt(vl[a] * vl[b])
          if (hi[a] == lo[b]) cab <- cab - sqrt(vh[a] * vl[b])
          if (lo[a] == hi[b]) cab <- cab - sqrt(vl[a] * vh[b])
          val <- c_m * cab
          S[a, b] <- val
          S[b, a] <- val
        }
      }
    }
    e_min <- min(eigen(0.5 * (S + t(S)), symmetric = TRUE, only.values = TRUE)$values)
    if (e_min <= 0) {
      stop(sprintf("Non-PD coherent S block for study=%s (min_eig=%.3e, rho=%.2f)", st, e_min, rho))
    }
    V[idx, idx] <- S
  }
  V
}

build_V_arm <- function(df, v_col, rho = 0.6) {
  n <- nrow(df)
  V <- matrix(0, n, n)
  studies <- unique(df$study_id)
  for (st in studies) {
    idx <- which(df$study_id == st)
    vi <- df[[v_col]][idx]
    sd_i <- sqrt(vi)
    au <- as.character(df$arm_uid[idx])
    m <- length(idx)
    S <- matrix(0, m, m)
    diag(S) <- vi
    if (m > 1) {
      for (a in 1:(m - 1)) {
        for (b in (a + 1):m) {
          if (au[a] == au[b]) {
            val <- rho * sd_i[a] * sd_i[b]
            S[a, b] <- val
            S[b, a] <- val
          }
        }
      }
    }
    V[idx, idx] <- S
  }
  V
}

fit_rma_safe <- function(yi, V, random, data, mods = NULL) {
  args <- list(yi = yi, V = V, random = random, data = data, method = "REML",
               control = list(iter.max = 1000, eval.max = 1000, rel.tol = 1e-10))
  if (!is.null(mods)) args$mods <- mods
  mod <- tryCatch(
    do.call(rma.mv, args),
    error = function(e) {
      args$control <- list(optimizer = "optim", optmethod = "BFGS", maxit = 2000, reltol = 1e-10)
      do.call(rma.mv, args)
    }
  )
  mod
}

fit_r_meta <- function(df, metric, rho = 0.6) {
  df$obs_id <- seq_len(nrow(df))
  V <- build_V_coherent(df, metric, rho = rho)
  mod <- fit_rma_safe(df[[metric]], V, ~ 1 | study_id / obs_id, df)
  ct <- coef_test(mod, vcov = "CR2", cluster = df$study_id)
  list(
    est = as.numeric(ct$beta[1]),
    se = as.numeric(ct$SE[1]),
    df_satt = as.numeric(ct$df_Satt[1]),
    p_value = as.numeric(ct$p_Satt[1]),
    tau2_study = as.numeric(mod$sigma2[1]),
    tau2_within = as.numeric(mod$sigma2[2])
  )
}

fit_r_meta_mod <- function(df, metric, mods_formula, param_idx = 1, rho = 0.6) {
  df$obs_id <- seq_len(nrow(df))
  V <- build_V_coherent(df, metric, rho = rho)
  mod <- fit_rma_safe(df[[metric]], V, ~ 1 | study_id / obs_id, df, mods = mods_formula)
  ct <- coef_test(mod, vcov = "CR2", cluster = df$study_id)
  list(
    est = as.numeric(ct$beta[param_idx]),
    se = as.numeric(ct$SE[param_idx]),
    df_satt = as.numeric(ct$df_Satt[param_idx]),
    p_value = as.numeric(ct$p_Satt[param_idx]),
    tau2_study = as.numeric(mod$sigma2[1]),
    tau2_within = as.numeric(mod$sigma2[2])
  )
}

fit_r_ancova <- function(df, post_col, pre_col, r_val, rho = 0.6) {
  df$obs_id <- seq_len(nrow(df))
  df$x_pre <- df[[pre_col]]
  V <- (1.0 - r_val^4) * build_V_coherent(df, post_col, rho = rho)
  mod <- fit_rma_safe(df[[post_col]], V, ~ 1 | study_id / obs_id, df, mods = ~ x_pre)
  ct <- coef_test(mod, vcov = "CR2", cluster = df$study_id)
  list(
    intercept = list(
      est = as.numeric(ct$beta[1]), se = as.numeric(ct$SE[1]),
      df_satt = as.numeric(ct$df_Satt[1]), p_value = as.numeric(ct$p_Satt[1])
    ),
    beta_pre = list(
      est = as.numeric(ct$beta[2]), se = as.numeric(ct$SE[2]),
      df_satt = as.numeric(ct$df_Satt[2]), p_value = as.numeric(ct$p_Satt[2])
    ),
    tau2_study = as.numeric(mod$sigma2[1]),
    tau2_within = as.numeric(mod$sigma2[2])
  )
}

fit_r_3level_lab <- function(df, metric, rho = 0.6) {
  df$obs_id <- seq_len(nrow(df))
  # V blocked strictly by study_id so distinct UPO trials share zero sampling covariance
  V <- build_V_coherent(df, metric, rho = rho)
  mod <- fit_rma_safe(df[[metric]], V, ~ 1 | lab_id / study_id / obs_id, df)
  ct <- coef_test(mod, vcov = "CR2", cluster = df$lab_id)
  list(
    est = as.numeric(ct$beta[1]),
    se = as.numeric(ct$SE[1]),
    df_satt = as.numeric(ct$df_Satt[1]),
    p_value = as.numeric(ct$p_Satt[1]),
    tau2_lab = as.numeric(mod$sigma2[1]),
    tau2_study = as.numeric(mod$sigma2[2]),
    tau2_within = as.numeric(mod$sigma2[3])
  )
}

fit_r_arm_cont <- function(arms_csv, y_col, v_col, dose_col, dose_scale) {
  d <- read.csv(arms_csv, check.names = FALSE, colClasses = c(study_id = "character"))
  d$obs_id <- seq_len(nrow(d))
  d$x_dose <- d[[dose_col]] / dose_scale
  d$x_weeks <- d$weeks / 10.0
  d$x_trained <- as.numeric(tolower(trimws(d[["train.status"]])) == "trained")
  V <- build_V_arm(d, v_col, rho = 0.6)
  mod <- fit_rma_safe(d[[y_col]], V, ~ 1 | study_id / obs_id, d, mods = ~ x_dose + x_weeks + x_trained)
  ct <- coef_test(mod, vcov = "CR2", cluster = d$study_id)
  list(
    est = as.numeric(ct$beta[2]),
    se = as.numeric(ct$SE[2]),
    df_satt = as.numeric(ct$df_Satt[2]),
    p_value = as.numeric(ct$p_Satt[2]),
    tau2_study = as.numeric(mod$sigma2[1]),
    tau2_within = as.numeric(mod$sigma2[2])
  )
}

fit_r_fe_mv <- function(arms_csv, dose_col, dose_scale) {
  d <- read.csv(arms_csv, check.names = FALSE, colClasses = c(study_id = "character"))
  d$cluster_sm <- paste0(d$study_id, "||", d$measure, "||", d$stratum_id)
  keep <- ave(d[[dose_col]], d$cluster_sm, FUN = function(x) length(unique(x))) >= 2
  d <- d[keep, ]
  bc <- 1 / (2 * (d$n - 1))
  d$y <- log(d[["post.sd"]]) + bc
  d$x_mpost <- log(d[["post.mean"]])
  d$x_spre <- log(d[["pre.sd"]]) + bc
  d$x_mpre <- log(d[["pre.mean"]])
  d$x_dose <- d[[dose_col]] / dose_scale
  d$w <- 2 * (d$n - 1)
  fit <- lm(y ~ x_mpost + x_spre + x_mpre + x_dose + factor(cluster_sm), data = d, weights = w)
  ct <- coef_test(fit, vcov = "CR2", cluster = d$study_id, inverse_var = TRUE)
  list(
    beta_ln_mean_post = list(
      est = as.numeric(ct["x_mpost", "beta"]), se = as.numeric(ct["x_mpost", "SE"]),
      df_satt = as.numeric(ct["x_mpost", "df_Satt"]), p_value = as.numeric(ct["x_mpost", "p_Satt"])
    ),
    beta_dose_per_unit = list(
      est = as.numeric(ct["x_dose", "beta"]), se = as.numeric(ct["x_dose", "SE"]),
      df_satt = as.numeric(ct["x_dose", "df_Satt"]), p_value = as.numeric(ct["x_dose", "p_Satt"])
    )
  )
}

p_c <- read.csv("results/tables/pelland_contrasts.csv", check.names = FALSE, colClasses = c(study_id = "character"))
r_c <- read.csv("results/tables/robinson_contrasts.csv", check.names = FALSE, colClasses = c(study_id = "character"))
h2_df <- read.csv("results/tables/robinson_h2_direct_pairs.csv", check.names = FALSE, colClasses = c(study_id = "character"))
h2_02_df <- read.csv("results/tables/robinson_h2_0_2_pairs.csv", check.names = FALSE, colClasses = c(study_id = "character"))
py_sum <- fromJSON("results/summary.json")
p_r_emp <- as.numeric(py_sum$meta$pelland_r_emp)
r_r_emp <- as.numeric(py_sum$meta$robinson_r_emp)

out <- list(
  primary = list(pelland = list(), robinson = list()),
  additional = list(),
  ancova = list(),
  lab_clustered_3level = list(),
  arm_continuous = list(),
  mean_variance_regression = list()
)

for (m in c("lnVR_post", "lnCVR_post", "d_lnVR", "d_lnCVR", "d_lnRR")) {
  out$primary$pelland[[m]] <- fit_r_meta(p_c, m)
  out$primary$robinson[[m]] <- fit_r_meta(r_c, m)
}

# Log2 dose-ratio, H2 direct (both outcomes, coherent S), Robinson n >= 12
p_c$log2_ratio <- log2(p_c$dose_high / p_c$dose_low)
out$additional$pelland_log2_dose_d_lnVR <- fit_r_meta_mod(p_c, "d_lnVR", ~ 0 + log2_ratio, 1)
out$additional$pelland_log2_dose_d_lnCVR <- fit_r_meta_mod(p_c, "d_lnCVR", ~ 0 + log2_ratio, 1)
out$additional$robinson_h2_direct_d_lnVR <- fit_r_meta(h2_df, "d_lnVR")
out$additional$robinson_h2_direct_d_lnCVR <- fit_r_meta(h2_df, "d_lnCVR")
out$additional$robinson_h2_0_2_d_lnVR <- fit_r_meta(h2_02_df, "d_lnVR")
out$additional$robinson_h2_0_2_d_lnCVR <- fit_r_meta(h2_02_df, "d_lnCVR")

r12 <- r_c[r_c$n_high >= 12 & r_c$n_low >= 12, ]
r_lt12 <- r_c[r_c$n_high < 12 | r_c$n_low < 12, ]
out$additional$robinson_n_ge_12_d_lnVR <- fit_r_meta(r12, "d_lnVR")
out$additional$robinson_n_ge_12_d_lnCVR <- fit_r_meta(r12, "d_lnCVR")

# Conditional ANCOVA models (V_cond = (1 - r^4) * S_post) for both lnVR and lnCVR
out$ancova$pelland_overall_lnVR <- fit_r_ancova(p_c, "lnVR_post", "lnVR_pre", p_r_emp)
out$ancova$pelland_overall_lnCVR <- fit_r_ancova(p_c, "lnCVR_post", "lnCVR_pre", p_r_emp)
out$ancova$robinson_overall_lnVR <- fit_r_ancova(r_c, "lnVR_post", "lnVR_pre", r_r_emp)
out$ancova$robinson_overall_lnCVR <- fit_r_ancova(r_c, "lnCVR_post", "lnCVR_pre", r_r_emp)
out$ancova$robinson_n_ge_12_lnVR <- fit_r_ancova(r12, "lnVR_post", "lnVR_pre", r_r_emp)
out$ancova$robinson_n_ge_12_lnCVR <- fit_r_ancova(r12, "lnCVR_post", "lnCVR_pre", r_r_emp)
out$ancova$robinson_n_lt_12_lnVR <- fit_r_ancova(r_lt12, "lnVR_post", "lnVR_pre", r_r_emp)
out$ancova$robinson_n_lt_12_lnCVR <- fit_r_ancova(r_lt12, "lnCVR_post", "lnCVR_pre", r_r_emp)

# 3-level lab-clustered models
out$lab_clustered_3level$overall_d_lnVR <- fit_r_3level_lab(r_c, "d_lnVR")
out$lab_clustered_3level$overall_d_lnCVR <- fit_r_3level_lab(r_c, "d_lnCVR")
out$lab_clustered_3level$n_ge_12_d_lnVR <- fit_r_3level_lab(r12, "d_lnVR")
out$lab_clustered_3level$n_ge_12_d_lnCVR <- fit_r_3level_lab(r12, "d_lnCVR")

# Arm-level continuous regressions (arm_uid-blocked S)
out$arm_continuous$pelland_lnVR_per_10sets <- fit_r_arm_cont("results/tables/pelland_arms.csv", "lnVR_paired", "v_lnVR_paired", "sets.week.fractional", 10.0)
out$arm_continuous$pelland_lnCVR_per_10sets <- fit_r_arm_cont("results/tables/pelland_arms.csv", "lnCVR_paired", "v_lnCVR_paired", "sets.week.fractional", 10.0)
out$arm_continuous$robinson_lnVR_per_3rir <- fit_r_arm_cont("results/tables/robinson_arms.csv", "lnVR_paired", "v_lnVR_paired", "avg.rir", -3.0)
out$arm_continuous$robinson_lnCVR_per_3rir <- fit_r_arm_cont("results/tables/robinson_arms.csv", "lnCVR_paired", "v_lnCVR_paired", "avg.rir", -3.0)

# FE mean-variance models (symmetric CR2)
out$mean_variance_regression$pelland_per_10sets <- fit_r_fe_mv("results/tables/pelland_arms.csv", "sets.week.fractional", 10.0)
out$mean_variance_regression$robinson_per_3rir <- fit_r_fe_mv("results/tables/robinson_arms.csv", "avg.rir", -3.0)

write_json(out, "results/r_crosscheck.json", auto_unbox = TRUE, pretty = TRUE, digits = 10)
cat("=== R METAFOR + CLUBSANDWICH CROSS-CHECK COMPLETE (34 REML+CR2 + 2 FE-CR2 models) ===\n")
for (ds in c("pelland", "robinson")) {
  for (m in c("d_lnVR", "d_lnCVR", "d_lnRR")) {
    r <- out$primary[[ds]][[m]]
    cat(sprintf("  R %-8s %-8s: est=%+.4f, se=%.4f, df=%.2f, p=%.4f, tau_s2=%.4f, tau_w2=%.4f\n",
                ds, m, r$est, r$se, r$df_satt, r$p_value, r$tau2_study, r$tau2_within))
  }
}
