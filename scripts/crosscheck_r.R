# Independent R cross-check of primary CHE-REML + CR2/Satterthwaite and FE mean-variance models
# using metafor::rma.mv and clubSandwich::coef_test(vcov = "CR2").

suppressPackageStartupMessages({
  library(metafor)
  library(clubSandwich)
  library(jsonlite)
})

build_V <- function(df, v_col, cov_col, rho = 0.6) {
  n <- nrow(df)
  V <- matrix(0, n, n)
  studies <- unique(df$study_id)
  for (st in studies) {
    idx <- which(df$study_id == st)
    vi <- df[[v_col]][idx]
    m <- length(idx)
    sd_i <- sqrt(vi)
    S <- rho * outer(sd_i, sd_i)
    diag(S) <- vi
    if (!is.null(cov_col)) {
      keys <- df$shared_ref_key[idx]
      scov <- df[[cov_col]][idx]
      if (m > 1) {
        for (a in 1:(m - 1)) {
          for (b in (a + 1):m) {
            if (keys[a] == keys[b]) {
              cab <- min(scov[a], scov[b], 0.99 * sqrt(vi[a] * vi[b]))
              S[a, b] <- cab
              S[b, a] <- cab
            }
          }
        }
      }
    }
    V[idx, idx] <- S
  }
  V
}

fit_r_meta <- function(df, y_col, v_col, cov_col) {
  df$obs_id <- seq_len(nrow(df))
  V <- build_V(df, v_col, cov_col, rho = 0.6)
  mod <- rma.mv(
    yi = df[[y_col]],
    V = V,
    random = ~ 1 | study_id / obs_id,
    data = df,
    method = "REML"
  )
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

fit_r_meta_mod <- function(df, y_col, v_col, cov_col, mods_formula, param_idx = 1) {
  df$obs_id <- seq_len(nrow(df))
  V <- build_V(df, v_col, cov_col, rho = 0.6)
  mod <- rma.mv(
    yi = df[[y_col]],
    V = V,
    mods = mods_formula,
    random = ~ 1 | study_id / obs_id,
    data = df,
    method = "REML"
  )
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

fit_r_fe_mv <- function(arms_csv, dose_col, dose_scale) {
  d <- read.csv(arms_csv, check.names = FALSE)
  d$cluster_sm <- paste0(d$study_id, "||", d$measure)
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
    beta_ln_mean_post = list(est = as.numeric(ct["x_mpost", "beta"]), se = as.numeric(ct["x_mpost", "SE"]), df_satt = as.numeric(ct["x_mpost", "df_Satt"]), p_value = as.numeric(ct["x_mpost", "p_Satt"])),
    beta_dose_per_unit = list(est = as.numeric(ct["x_dose", "beta"]), se = as.numeric(ct["x_dose", "SE"]), df_satt = as.numeric(ct["x_dose", "df_Satt"]), p_value = as.numeric(ct["x_dose", "p_Satt"]))
  )
}

p_c <- read.csv("results/tables/pelland_contrasts.csv", check.names = FALSE)
r_c <- read.csv("results/tables/robinson_contrasts.csv", check.names = FALSE)

out <- list(
  primary = list(pelland = list(), robinson = list()),
  additional = list(),
  mean_variance_regression = list()
)

specs <- list(
  c("lnVR_post", "v_lnVR_post", "cov_ref_lnVR_post"),
  c("lnCVR_post", "v_lnCVR_post", "cov_ref_lnCVR_post"),
  c("d_lnVR", "v_d_lnVR", "cov_ref_d_lnVR"),
  c("d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR"),
  c("d_lnRR", "v_d_lnRR", "cov_ref_d_lnRR")
)

for (sp in specs) {
  out$primary$pelland[[sp[1]]] <- fit_r_meta(p_c, sp[1], sp[2], sp[3])
  out$primary$robinson[[sp[1]]] <- fit_r_meta(r_c, sp[1], sp[2], sp[3])
}

out$mean_variance_regression$pelland_per_10sets <- fit_r_fe_mv("results/tables/pelland_arms.csv", "sets.week.fractional", 10.0)
out$mean_variance_regression$robinson_per_3rir <- fit_r_fe_mv("results/tables/robinson_arms.csv", "avg.rir", -3.0)

# Additional models cross-checked in R: log2 dose-ratio, H2 direct pairs, Robinson n >= 12
p_c$log2_ratio <- log2(p_c$dose_high / p_c$dose_low)
out$additional$pelland_log2_dose_d_lnVR <- fit_r_meta_mod(p_c, "d_lnVR", "v_d_lnVR", "cov_ref_d_lnVR", ~ 0 + log2_ratio, 1)
out$additional$pelland_log2_dose_d_lnCVR <- fit_r_meta_mod(p_c, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR", ~ 0 + log2_ratio, 1)

h2_df <- read.csv("results/tables/robinson_h2_direct_pairs.csv", check.names = FALSE)
out$additional$robinson_h2_direct_d_lnCVR <- fit_r_meta(h2_df, "d_lnCVR", "v_d_lnCVR", NULL)

r12 <- r_c[r_c$n_high >= 12 & r_c$n_low >= 12, ]
out$additional$robinson_n_ge_12_d_lnVR <- fit_r_meta(r12, "d_lnVR", "v_d_lnVR", "cov_ref_d_lnVR")
out$additional$robinson_n_ge_12_d_lnCVR <- fit_r_meta(r12, "d_lnCVR", "v_d_lnCVR", "cov_ref_d_lnCVR")

write_json(out, "results/r_crosscheck.json", auto_unbox = TRUE, pretty = TRUE)
cat("=== R METAFOR + CLUBSANDWICH CROSS-CHECK COMPLETE ===\n")
for (ds in c("pelland", "robinson")) {
  for (m in c("d_lnVR", "d_lnCVR", "d_lnRR")) {
    r <- out$primary[[ds]][[m]]
    cat(sprintf("  R %-8s %-8s: est=%+.4f, se=%.4f, df=%.2f, p=%.4f\n", ds, m, r$est, r$se, r$df_satt, r$p_value))
  }
}
