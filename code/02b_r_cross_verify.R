#!/usr/bin/env Rscript
# Article 38 (final) — Independent R 4.5 Cross-Verification of Audited Surrogacy Ledger & Models
suppressPackageStartupMessages({
  library(jsonlite)
  library(sandwich)
  library(lmtest)
  library(MASS)
})

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script_dir <- if (length(file_arg) > 0) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
base_dir <- normalizePath(file.path(script_dir, ".."), mustWork = FALSE)
res_dir  <- file.path(base_dir, "_WORK", "03_results")
ver_dir  <- file.path(base_dir, "_WORK", "06_verification")

df <- read.csv(file.path(res_dir, "master_surrogacy_ledger_v32.csv"), stringsAsFactors = FALSE)
df <- df[df$included_primary_efs == 1, ]
ct <- read.csv(file.path(res_dir, "ctgov_poisson_dataset.csv"), stringsAsFactors = FALSE)
py <- fromJSON(file.path(res_dir, "master_results.json"))
v32_mv <- read.csv(file.path(res_dir, "multiverse_24_specs_v32.csv"), stringsAsFactors = FALSE)
v32_ledger <- fromJSON(file.path(base_dir, "_WORK", "stats_ledger.json"))

fit_wls_r <- function(x, y, se_y, n_eff, mode = "ivw_reml") {
  k <- length(x)
  vy <- se_y^2
  X <- cbind(1, x)
  if (mode == "sample_size") {
    w <- n_eff
    tau2 <- 0
  } else {
    neg_reml <- function(lt2) {
      t2 <- if (lt2 > -30) exp(lt2) else 0
      W <- 1 / (vy + t2)
      XtWX <- t(X) %*% (X * W)
      beta <- solve(XtWX, t(X) %*% (W * y))
      r <- y - as.vector(X %*% beta)
      0.5 * (sum(log(vy + t2)) + as.numeric(determinant(XtWX, logarithm = TRUE)$modulus) + sum(W * r^2))
    }
    opt <- optimize(neg_reml, interval = c(-25, 2))
    t2_opt <- if (opt$minimum > -24.5) exp(opt$minimum) else 0
    tau2 <- if (opt$objective < neg_reml(-35)) t2_opt else 0
    w <- 1 / (vy + tau2)
  }
  fit <- lm(y ~ x, weights = w)
  ybar <- sum(w * y) / sum(w)
  ss_tot <- sum(w * (y - ybar)^2)
  ss_res <- sum(w * resid(fit)^2)
  r2 <- max(0, min(1, 1 - ss_res / ss_tot))
  list(k = k, intercept = unname(coef(fit)[1]), slope = unname(coef(fit)[2]), r2 = r2, tau2 = tau2)
}

fit_biv_reml_r <- function(s, se_s, t, se_t, rho_w = -0.35) {
  neg_ll <- function(par) {
    l11 <- exp(max(min(par[1], 3), -10))
    l21 <- max(min(par[2], 5), -5)
    l22 <- exp(max(min(par[3], 3), -10))
    d11 <- l11^2; d12 <- l11 * l21; d22 <- l21^2 + l22^2
    v11 <- se_s^2 + d11; v22 <- se_t^2 + d22; v12 <- rho_w * se_s * se_t + d12
    detv <- v11 * v22 - v12^2
    if (any(detv <= 1e-14)) return(1e12)
    i11 <- v22 / detv; i22 <- v11 / detv; i12 <- -v12 / detv
    S11 <- sum(i11); S22 <- sum(i22); S12 <- sum(i12)
    detS <- S11 * S22 - S12^2
    if (detS <= 1e-14) return(1e12)
    c11 <- S22 / detS; c22 <- S11 / detS; c12 <- -S12 / detS
    r1 <- sum(i11 * s + i12 * t); r2 <- sum(i12 * s + i22 * t)
    mu1 <- c11 * r1 + c12 * r2; mu2 <- c12 * r1 + c22 * r2
    ds <- s - mu1; dt <- t - mu2
    0.5 * (sum(log(detv)) + log(detS) + sum(i11 * ds^2 + 2 * i12 * ds * dt + i22 * dt^2))
  }
  starts <- list(c(log(0.4), -0.15, log(0.25)), c(log(0.5), -0.30, log(0.15)),
                 c(log(0.2), -0.05, log(0.20)), c(log(0.3), -0.25, log(0.05)))
  best <- NULL
  for (st in starts) {
    o1 <- optim(st, neg_ll, method = "BFGS")
    if (is.null(best) || o1$value < best$value) best <- o1
    o2 <- optim(o1$par, neg_ll, method = "Nelder-Mead")
    if (o2$value < best$value) best <- o2
  }
  p <- best$par
  l11 <- exp(p[1]); l21 <- p[2]; l22 <- exp(p[3])
  d11 <- l11^2; d12 <- l11 * l21; d22 <- l21^2 + l22^2
  list(k = length(s), r2_trial_reml = max(0, min(1, (d12^2) / (d11 * d22))), slope_reml = d12 / d11)
}

# Cross-verify final audited 55-contrast ledger (with KEYNOTE-522 full ITT)
r_pcr_efs_ivw <- fit_wls_r(df$log_or_pcr, df$log_hr_efs, df$se_log_hr_efs, df$n_eff, "ivw_reml")
r_pcr_efs_ss  <- fit_wls_r(df$log_or_pcr, df$log_hr_efs, df$se_log_hr_efs, df$n_eff, "sample_size")
r_pcr_efs_biv <- fit_biv_reml_r(df$log_or_pcr, df$se_log_or_pcr, df$log_hr_efs, df$se_log_hr_efs, -0.35)
df_s18 <- df[df$is_strict18 == 1, ]
r_s18_ivw <- fit_wls_r(df_s18$log_or_pcr, df_s18$log_hr_efs, df_s18$se_log_hr_efs, df_s18$n_eff, "ivw_reml")

df_os <- df[!is.na(df$log_hr_os) & !is.na(df$se_log_hr_os), ]
r_pcr_os_ivw  <- fit_wls_r(df_os$log_or_pcr, df_os$log_hr_os, df_os$se_log_hr_os, df_os$n_eff, "ivw_reml")
r_efs_os_ivw  <- fit_wls_r(df_os$log_hr_efs, df_os$log_hr_os, df_os$se_log_hr_os, df_os$n_eff, "ivw_reml")
r_efs_os_biv  <- fit_biv_reml_r(df_os$log_hr_efs, df_os$se_log_hr_efs, df_os$log_hr_os, df_os$se_log_hr_os, 0.50)

# Purified final subtypes (pure HR+/HER2- k=2 descriptive only)
sub_checks <- list()
for (st in c("HER2+", "TNBC", "HER2-_Mixed", "AllComer_Mixed")) {
  sub <- df[df$subtype == st, ]
  sub_checks[[st]] <- fit_wls_r(sub$log_or_pcr, sub$log_hr_efs, sub$se_log_hr_efs, sub$n_eff, "ivw_reml")
}

# Modified Poisson HC0 cross-check on 449-trial CT.gov census
m_amb <- glm(pcr_ambiguous ~ is_industry + is_phase3 + era_trans + era_modern + is_large,
             data = ct, family = poisson(link = "log"))
ct_amb <- coeftest(m_amb, vcov = vcovHC(m_amb, type = "HC0"))
ct_elig <- ct[ct$is_completed_elig == 1, ]
m_nores <- glm(no_results ~ is_industry + is_phase3 + era_trans + era_modern + is_large,
               data = ct_elig, family = poisson(link = "log"))
ct_nores <- coeftest(m_nores, vcov = vcovHC(m_nores, type = "HC0"))

# Exact comparison against Python final outputs (multiverse_24_specs_v32.csv + stats_ledger.json + master_results.json)
mv_p55_ivw <- v32_mv[v32_mv$spec == "Primary_55_verifiable_SE__logOR__ivw_reml", ]
mv_p55_ss  <- v32_mv[v32_mv$spec == "Primary_55_verifiable_SE__logOR__sample_size", ]
mv_s18_ivw <- v32_mv[v32_mv$spec == "Strict_18_EFS_ypT0isN0__logOR__ivw_reml", ]

deltas <- list(
  v32_p55_ivw_r2_diff     = abs(r_pcr_efs_ivw$r2 - mv_p55_ivw$r2[1]),
  v32_p55_ivw_slope_diff  = abs(r_pcr_efs_ivw$slope - mv_p55_ivw$slope[1]),
  v32_p55_ss_r2_diff      = abs(r_pcr_efs_ss$r2 - mv_p55_ss$r2[1]),
  v32_s18_ivw_r2_diff     = abs(r_s18_ivw$r2 - mv_s18_ivw$r2[1]),
  v32_p55_biv_r2_diff     = abs(r_pcr_efs_biv$r2_trial_reml - v32_ledger$bivariate_me_reml_supp$full_55_pcr_efs$r2_trial_reml),
  v32_efs_os_biv_r2_diff  = abs(r_efs_os_biv$r2_trial_reml - v32_ledger$bivariate_me_reml_supp$full_os_efs$r2_trial_reml),
  pois_amb_ind_aRR_diff   = abs(exp(ct_amb["is_industry", 1]) - py$ctgov_census$modified_poisson_hc3$pcr_definition_ambiguity$terms$is_industry$aRR),
  pois_nores_ind_aRR_diff = abs(exp(ct_nores["is_industry", 1]) - py$ctgov_census$modified_poisson_hc3$non_posting_results_completed$terms$is_industry$aRR)
)
max_delta <- max(unlist(deltas))

out <- list(
  schema_version = "final_audited_k55_48fam",
  r_version = R.version.string,
  k_contrasts = nrow(df),
  n_families = length(unique(df$family_id)),
  n_eff_total = sum(df$n_eff),
  overall_pcr_efs_ivw = r_pcr_efs_ivw,
  overall_pcr_efs_ss  = r_pcr_efs_ss,
  overall_pcr_efs_biv = r_pcr_efs_biv,
  strict18_pcr_efs_ivw = r_s18_ivw,
  overall_pcr_os_ivw  = r_pcr_os_ivw,
  overall_efs_os_ivw  = r_efs_os_ivw,
  overall_efs_os_biv  = r_efs_os_biv,
  purified_subtypes_ivw = sub_checks,
  poisson_pcr_ambig_industry_aRR = exp(ct_amb["is_industry", 1]),
  poisson_pcr_ambig_industry_p   = ct_amb["is_industry", 4],
  poisson_nores_industry_aRR     = exp(ct_nores["is_industry", 1]),
  poisson_nores_industry_p       = ct_nores["is_industry", 4],
  abs_deltas_vs_python           = deltas,
  max_abs_delta                  = max_delta,
  cross_verify_pass              = (max_delta < 1e-3)
)

write_json(out, file.path(res_dir, "r_cross_verification.json"), auto_unbox = TRUE, pretty = TRUE)
capture.output(sessionInfo(), file = file.path(ver_dir, "r_session_info.txt"))
cat("================ R 4.5 final CROSS-VERIFICATION SUMMARY ================
")
for (nm in names(deltas)) cat(sprintf("  %-26s : %.2e
", nm, deltas[[nm]]))
cat(sprintf("MAX ABS DELTA: %.2e | PASS (<1e-3): %s
", max_delta, out$cross_verify_pass))
if (!out$cross_verify_pass) quit(status = 1)
