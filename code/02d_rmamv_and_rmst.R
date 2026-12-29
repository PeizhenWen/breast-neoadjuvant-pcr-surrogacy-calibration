#!/usr/bin/env Rscript
# ==============================================================================
# Neoadjuvant Breast Cancer pCR/RCB Surrogacy & Perioperative ICI RMST Pipeline
# Hierarchical Multivariate REML + ClubSandwich CR2 Pointwise Satterthwaite df(x)
# + Co-Primary NSABP B-59/GeparDouze (k=56) + Reconstructed-IPD EFS & OS RMST
# ==============================================================================
suppressPackageStartupMessages({
  library(metafor)
  library(clubSandwich)
  library(survival)
  library(survRM2)
  library(IPDfromKM)
  library(jsonlite)
})

set.seed(20261225)
ROOT <- "."
RES_DIR <- file.path(ROOT, "results")
KM_DIR  <- file.path(RES_DIR, "ici_km_digitized")

# ------------------------------------------------------------------------------
# 1. LOAD & AUDIT LOCKED 55-CONTRAST LEDGER + CO-PRIMARY NSABP B-59 (k = 56)
# ------------------------------------------------------------------------------
df_all <- read.csv(file.path(RES_DIR, "master_surrogacy_ledger.csv"), stringsAsFactors = FALSE)

# Hard assertions: zero post-neoadjuvant adjuvant rescue trials & zero assumed SEs
banned <- c("KATHERINE", "CREATE-X", "CREATE_X", "OLYMPIA", "OlympiA")
stopifnot(!any(toupper(df_all$trial_id) %in% toupper(banned)))
stopifnot(!any(grepl("KATHERINE|CREATE-X|OLYMPIA", df_all$trial_label, ignore.case = TRUE)))
stopifnot(!any(df_all$efs_se_source %in% c("pval_null_approx", "fallback")))
stopifnot(!any(df_all$os_se_source %in% c("pval_null_approx", "fallback")))

for (i in which(df_all$efs_se_source == "direct_ci")) {
  raw_se <- (log(df_all$efs_hi[i]) - log(df_all$efs_lo[i])) / (2 * qnorm(0.975))
  stopifnot(abs(df_all$se_log_hr_efs[i] - raw_se) < 1e-4)
}
for (i in which(df_all$os_se_source == "direct_ci")) {
  raw_se_o <- (log(df_all$os_hi[i]) - log(df_all$os_lo[i])) / (2 * qnorm(0.975))
  stopifnot(abs(df_all$se_log_hr_os[i] - raw_se_o) < 1e-4)
}

stopifnot(sum(df_all$subtype == "HR+/HER2-") == 2)
stopifnot(all(df_all$contrast_id[df_all$subtype == "HR+/HER2-"] %in% c("NEOPAL", "ddNabHR")))
stopifnot(sum(df_all$subtype == "HER2-_Mixed") == 8)
stopifnot(sum(df_all$subtype == "AllComer_Mixed") == 11)
stopifnot(sum(df_all$subtype == "HER2+") == 23)
stopifnot(sum(df_all$subtype == "TNBC") == 11)

kn_idx <- which(df_all$contrast_id == "KN522")
stopifnot(length(kn_idx) == 1)

df_all$family_id <- ifelse(!is.na(df_all$nct_id) & nzchar(df_all$nct_id) & df_all$nct_id != "NA",
                           df_all$nct_id, df_all$trial_id)
df_all$contrast_num <- seq_len(nrow(df_all))
n_true_nct <- sum(grepl("^NCT", unique(df_all$family_id)))
n_non_nct  <- length(unique(df_all$family_id)) - n_true_nct

# Save KEYNOTE-522 IA2 (n=1,002: 428/669 vs 182/333) copy before aligning to full ITT (N=1,174)
df_all_ia2 <- df_all

apply_kn_counts <- function(d_in, e1, n1, e0, n0, efs_hr=NULL, efs_lo=NULL, efs_hi=NULL, os_hr=NULL, os_lo=NULL, os_hi=NULL) {
  d <- d_in
  d$pcr_e1[kn_idx] <- e1; d$pcr_n1[kn_idx] <- n1; d$pcr_e0[kn_idx] <- e0; d$pcr_n0[kn_idx] <- n0
  d$n_ctrl_part[kn_idx] <- n0; d$n_eff[kn_idx] <- n1 + n0
  d$pcr_rate_exp[kn_idx] <- e1/n1; d$pcr_rate_ctrl[kn_idx] <- e0/n0; d$delta_pcr[kn_idx] <- e1/n1 - e0/n0
  d$log_or_pcr[kn_idx] <- log((e1*(n0-e0))/((n1-e1)*e0))
  d$se_log_or_pcr[kn_idx] <- sqrt(1/e1 + 1/(n1-e1) + 1/e0 + 1/(n0-e0))
  d$or_pcr[kn_idx] <- exp(d$log_or_pcr[kn_idx])
  d$log_rr_pcr[kn_idx] <- log((e1/n1)/(e0/n0))
  d$se_log_rr_pcr[kn_idx] <- sqrt((1-e1/n1)/e1 + (1-e0/n0)/e0)
  d$se_delta_pcr[kn_idx] <- sqrt((e1/n1)*(1-e1/n1)/n1 + (e0/n0)*(1-e0/n0)/n0)
  if (!is.null(efs_hr)) {
    d$efs_hr[kn_idx] <- efs_hr; d$efs_lo[kn_idx] <- efs_lo; d$efs_hi[kn_idx] <- efs_hi
    d$log_hr_efs[kn_idx] <- log(efs_hr)
    d$se_log_hr_efs[kn_idx] <- (log(efs_hi) - log(efs_lo)) / (2 * qnorm(0.975))
    d$se_log_hr_efs_wald_sens[kn_idx] <- d$se_log_hr_efs[kn_idx]
  }
  if (!is.null(os_hr)) {
    d$os_hr[kn_idx] <- os_hr; d$os_lo[kn_idx] <- os_lo; d$os_hi[kn_idx] <- os_hi
    d$log_hr_os[kn_idx] <- log(os_hr)
    d$se_log_hr_os[kn_idx] <- (log(os_hi) - log(os_lo)) / (2 * qnorm(0.975))
    d$se_log_hr_os_wald_sens[kn_idx] <- d$se_log_hr_os[kn_idx]
  }
  d
}

df_all <- apply_kn_counts(df_all, 494, 784, 217, 390)
df_all$fu_months[kn_idx] <- 93.8  # CT.gov NCT03036488 extended update matching EFS HR 0.68 / OS HR 0.64
df_all$pcr_provenance <- "Published_Primary_ITT"
df_all$pcr_provenance[kn_idx] <- "Audited_Full_ITT_N1174_FDA_USPI_CTgov_Extended_93.8m"
df_all$pcr_provenance[df_all$contrast_id == "METIS"]    <- "PMC13724669_Exact_ITT_80v76"
df_all$pcr_provenance[df_all$contrast_id == "Lobaplat"] <- "PMC9234826_Exact_ITT_99v101"
df_all$pcr_provenance[df_all$contrast_id == "B40_Bev"]  <- "PMC3401076_CTgov_Primary_pCR_Evaluable_591v595"
df_all$pcr_provenance[df_all$contrast_id == "NEOPAL"]   <- "PMID30307466_Surgery_Evaluable_52v51_of_106"
df_all$pcr_provenance[df_all$contrast_id == "EribFAC"]  <- "PMID33140515_Surgery_Evaluable_21v26_of_51_Treated"
df_all$pcr_provenance[df_all$contrast_id == "SB3"]      <- "PMID29373094_EMA_EPAR_tpCR_PPS_382v380"
df_all$pcr_provenance[df_all$contrast_id == "NeoSAMBA"] <- "PMC7485342_Exact_ITT_58v60"
df_all$pcr_provenance[df_all$contrast_id == "G4_Cape"]  <- "PMID20308671_24273046_Pooled_Factorial_950v471_DirectCI"
df_all$pcr_provenance[df_all$contrast_id == "G4_36w"]   <- "PMID20308671_24273046_Pooled_Factorial_479v942_DirectCI"
df_all$pcr_provenance[df_all$contrast_id == "G5_Ever"]  <- "PMID23541564_25223482_Exact_197v198_DirectCI"

df_all$is_strict18 <- as.integer(
  df_all$is_primary_contrast == 1 & df_all$efs_se_source == "direct_ci" &
  df_all$efs_endpoint == "EFS" & df_all$pcr_def == "ypT0/is_ypN0"
)
df_all$included_primary_efs <- as.integer(!is.na(df_all$se_log_hr_efs))
stopifnot(sum(df_all$is_strict18) == 18)
stopifnot(length(unique(df_all$family_id)) == 48)
stopifnot(sum(df_all$included_primary_efs) == 55)
stopifnot(sum(df_all$efs_se_source == "direct_ci") == 51)

write.csv(df_all, file.path(RES_DIR, "master_surrogacy_ledger_locked55.csv"), row.names = FALSE)
df <- df_all[df_all$included_primary_efs == 1, ]
stopifnot(nrow(df) == 55 && length(unique(df$family_id)) == 48)

# Co-primary NSABP B-59/GeparDouze (Loibl et al., Nat Med Oct 2026; PMID 42680950; PMC13668648)
# Exact verified ITT: 773 atezolizumab vs 777 placebo (N = 1,550); pCR ypT0/Tis ypN0: 489/773 (63.3%) vs 443/777 (57.0%)
# Median FU: 46.9 months; EFS HR = 0.800 (95% CI 0.621-1.030; P = 0.083); OS HR = 0.86 (95% CI 0.62-1.19)
b59_row <- df[which(df$contrast_id == "KN522"), ]
b59_row$contrast_id <- "NSABP_B59"; b59_row$trial_id <- "NSABP_B59_GeparDouze"
b59_row$trial_label <- "NSABP B-59/GeparDouze (Atezo+Chemo vs Chemo)"
b59_row$nct_id <- "NCT03281954"; b59_row$family_id <- "NCT03281954"
b59_row$pmid_pcr <- "42680950"; b59_row$pmid_surv <- "42680950"; b59_row$pub_year <- 2026
b59_row$subtype <- "TNBC"; b59_row$drug_class <- "ICI"; b59_row$phase <- 3
b59_row$pcr_def <- "ypT0/is_ypN0"; b59_row$shared_ctrl_k <- 1; b59_row$is_primary_contrast <- 1
b59_row$adj_continuation <- 1; b59_row$post2018_rescue_era <- 1; b59_row$fu_months <- 46.9
b59_row$pcr_e1 <- 489; b59_row$pcr_n1 <- 773; b59_row$pcr_e0 <- 443; b59_row$pcr_n0 <- 777
b59_row$n_ctrl_part <- 777; b59_row$n_eff <- 1550
b59_row$pcr_rate_exp <- 489/773; b59_row$pcr_rate_ctrl <- 443/777; b59_row$delta_pcr <- 489/773 - 443/777
b59_row$log_or_pcr <- log((489*(777-443))/((773-489)*443))
b59_row$se_log_or_pcr <- sqrt(1/489 + 1/(773-489) + 1/443 + 1/(777-443))
b59_row$or_pcr <- exp(b59_row$log_or_pcr)
b59_row$log_rr_pcr <- log((489/773)/(443/777))
b59_row$se_log_rr_pcr <- sqrt((1-489/773)/489 + (1-443/777)/443)
b59_row$se_delta_pcr <- sqrt((489/773)*(1-489/773)/773 + (443/777)*(1-443/777)/777)
b59_row$efs_endpoint <- "EFS"; b59_row$efs_hr <- 0.800; b59_row$efs_lo <- 0.621; b59_row$efs_hi <- 1.030; b59_row$efs_p <- 0.083
b59_row$log_hr_efs <- log(0.800); b59_row$se_log_hr_efs <- (log(1.030)-log(0.621))/(2*qnorm(0.975))
b59_row$se_log_hr_efs_wald_sens <- b59_row$se_log_hr_efs; b59_row$efs_se_source <- "direct_ci"
b59_row$os_hr <- 0.86; b59_row$os_lo <- 0.62; b59_row$os_hi <- 1.19; b59_row$os_p <- NA_real_
b59_row$log_hr_os <- log(0.86); b59_row$se_log_hr_os <- (log(1.19)-log(0.62))/(2*qnorm(0.975))
b59_row$se_log_hr_os_wald_sens <- b59_row$se_log_hr_os; b59_row$os_se_source <- "direct_ci"
b59_row$pcr_provenance <- "PMC13668648_Exact_ITT_773v777"
b59_row$is_strict18 <- 1L
b59_row$included_primary_efs <- 1L
b59_row$contrast_num <- 56L

df_56 <- rbind(df, b59_row)
df_56$is_locked55 <- as.integer(df_56$contrast_id != "NSABP_B59")
write.csv(df_56, file.path(RES_DIR, "master_surrogacy_ledger_coprimary56.csv"), row.names = FALSE)

# Sensitivity dataset variants
df_excl_g5ever    <- df[df$contrast_id != "G5_Ever", ]
df_excl_g4        <- df[!(df$contrast_id %in% c("G4_Cape", "G4_36w")), ]
df_excl_gepartrio <- df[!(df$contrast_id %in% c("GTrio_R", "GTrio_NR")), ]
df56_excl_gtrio   <- df_56[!(df_56$contrast_id %in% c("GTrio_R", "GTrio_NR")), ]
df_excl_natt      <- df[df$contrast_id != "NATT", ]
df_s18_excl_natt  <- df[df$is_strict18 == 1 & df$contrast_id != "NATT", ]
df_s18_nge100     <- df[df$is_strict18 == 1 & df$n_eff >= 100, ]

# Eribulin-FAC log-rank P-consistent SE sensitivity:
# Published EFS HR = 1.549 (0.817-2.938), log-rank P = 0.3767 -> z = qnorm(1 - 0.3767/2) = 0.88399
# SE_Pconsistent = |log(1.549)| / z = 0.4376096 / 0.883992 = 0.495038 (vs narrow CI SE = 0.326497 -> 2.30x weight inflation!)
erib_se_pcons <- abs(log(1.549)) / qnorm(1 - 0.3767 / 2)
cat(sprintf("Eribulin-FAC SE audit: published CI SE=%.4f vs P-consistent SE=%.4f (variance ratio=%.2fx)\n",
            df$se_log_hr_efs[df$contrast_id == "EribFAC"], erib_se_pcons,
            (erib_se_pcons / df$se_log_hr_efs[df$contrast_id == "EribFAC"])^2))
df_erib_pcons <- df
df_erib_pcons$se_log_hr_efs[df_erib_pcons$contrast_id == "EribFAC"] <- erib_se_pcons
df56_erib_pcons <- df_56
df56_erib_pcons$se_log_hr_efs[df56_erib_pcons$contrast_id == "EribFAC"] <- erib_se_pcons

df_ia2    <- df_all_ia2[!is.na(df_all_ia2$se_log_hr_efs), ]
df_ia1    <- apply_kn_counts(df_all, 260, 401, 103, 201)[df_all$included_primary_efs == 1, ]
df_kn_75m <- apply_kn_counts(df_all, 494, 784, 217, 390,
                             efs_hr=0.65, efs_lo=0.51, efs_hi=0.83,
                             os_hr=0.66, os_lo=0.50, os_hi=0.87)[df_all$included_primary_efs == 1, ]

# ------------------------------------------------------------------------------
# 2. SHARED-CONTROL V MATRIX + rma.mv + POINTWISE SATTERTHWAITE df(x) CR2 + STE
# ------------------------------------------------------------------------------
build_V_matrix <- function(sub_df, se_col = "se_log_hr_efs", rho_override = NULL) {
  n <- nrow(sub_df)
  se <- sub_df[[se_col]]
  V <- diag(se^2, nrow = n, ncol = n)
  if (n > 1) {
    for (i in 1:(n - 1)) {
      for (j in (i + 1):n) {
        if (isTRUE(sub_df$family_id[i] == sub_df$family_id[j]) &&
            isTRUE(sub_df$shared_ctrl_k[i] > 1) && isTRUE(sub_df$shared_ctrl_k[j] > 1)) {
          if (isTRUE(sub_df$pcr_n0[i] == sub_df$pcr_n0[j])) {
            if (is.null(rho_override)) {
              f1 <- sub_df$pcr_n1[i] / (sub_df$pcr_n1[i] + sub_df$pcr_n0[i])
              f2 <- sub_df$pcr_n1[j] / (sub_df$pcr_n1[j] + sub_df$pcr_n0[j])
              rho_ij <- sqrt(f1 * f2)
            } else {
              rho_ij <- rho_override
            }
            V[i, j] <- rho_ij * se[i] * se[j]
            V[j, i] <- V[i, j]
          } else if (all(c(sub_df$contrast_id[i], sub_df$contrast_id[j]) %in% c("G4_Cape", "G4_36w"))) {
            rho_ij <- if (is.null(rho_override)) (1/942 + 0.5/950) / sqrt((1/950 + 1/471) * (1/479 + 1/942)) else rho_override
            V[i, j] <- rho_ij * se[i] * se[j]
            V[j, i] <- V[i, j]
          }
        }
      }
    }
  }
  ev <- eigen(V, symmetric = TRUE, only.values = TRUE)$values
  stopifnot(all(ev > 0))
  V
}

iqwig_a1005_grade <- function(abs_r_lo, abs_r_hi) {
  if (is.na(abs_r_lo) || is.na(abs_r_hi)) return("Uncertain")
  if (abs_r_lo >= 0.85) return("High (Strong)")
  if (abs_r_hi <= 0.70) return("Low (Weak)")
  return("Medium/Uncertain")
}

# Exact pointwise Bell-McCaffrey / Satterthwaite df(x) for linear contrast c = [1, x]
pointwise_cr2_eval <- function(fit_obj, cluster_vec, x_vec, tau2_val) {
  C_mat <- cbind(1.0, as.numeric(x_vec))
  lc <- linear_contrast(fit_obj, vcov = "CR2", cluster = cluster_vec, contrasts = C_mat)
  est <- as.numeric(lc$Est)
  se_mean <- as.numeric(lc$SE)
  df_x <- as.numeric(lc$df)
  t_x <- qt(0.975, df = df_x)
  se_pred_latent <- sqrt(pmax(0, se_mean^2 + tau2_val))
  data.frame(
    x = as.numeric(x_vec),
    yhat = est,
    se_mean = se_mean,
    df_satt = df_x,
    t_crit = t_x,
    ci_lo = est - t_x * se_mean,
    ci_hi = est + t_x * se_mean,
    pi_latent_lo = est - t_x * se_pred_latent,
    pi_latent_hi = est + t_x * se_pred_latent
  )
}

fit_rmamv_cr2 <- function(sub_df, x_col = "log_or_pcr", y_col = "log_hr_efs",
                          se_col = "se_log_hr_efs", label = "", n_boot = 1500,
                          rho_override = NULL, export_band = FALSE) {
  d <- sub_df[!is.na(sub_df[[x_col]]) & !is.na(sub_df[[y_col]]) & !is.na(sub_df[[se_col]]), ]
  d$row_id <- seq_len(nrow(d))
  k <- nrow(d)
  n_fam <- length(unique(d$family_id))
  n_eff_tot <- sum(d$n_eff, na.rm = TRUE)
  V <- build_V_matrix(d, se_col = se_col, rho_override = rho_override)

  has_multi_fam <- any(table(d$family_id) > 1)
  if (has_multi_fam) {
    fit_null <- rma.mv(yi = d[[y_col]], V = V, random = ~ 1 | family_id / row_id, data = d, method = "REML")
    fit_full <- rma.mv(yi = d[[y_col]], V = V, mods = ~ d[[x_col]], random = ~ 1 | family_id / row_id, data = d, method = "REML")
  } else {
    fit_null <- rma.mv(yi = d[[y_col]], V = V, random = ~ 1 | row_id, data = d, method = "REML")
    fit_full <- rma.mv(yi = d[[y_col]], V = V, mods = ~ d[[x_col]], random = ~ 1 | row_id, data = d, method = "REML")
  }
  tau2_null <- sum(fit_null$sigma2)
  tau2_full <- sum(fit_full$sigma2)

  ct  <- coef_test(fit_full, vcov = "CR2", cluster = d$family_id)
  ci  <- conf_int(fit_full, vcov = "CR2", cluster = d$family_id, level = 0.95)
  Vcr <- as.matrix(vcovCR(fit_full, type = "CR2", cluster = d$family_id))
  stopifnot(all(is.finite(Vcr)))

  b0 <- as.numeric(ct$beta[1]); b1 <- as.numeric(ct$beta[2])
  df_satt_slope <- as.numeric(ct$df_Satt[2])
  slope_ci_lo <- as.numeric(ci$CI_L[2]); slope_ci_hi <- as.numeric(ci$CI_U[2])

  r2_reml <- if (tau2_null > 1e-10) max(0, min(1, 1 - tau2_full / tau2_null)) else NA_real_
  w <- 1 / (d[[se_col]]^2 + tau2_full)
  x <- d[[x_col]]; y <- d[[y_col]]
  mx <- sum(w * x) / sum(w); my <- sum(w * y) / sum(w)
  r_w <- sum(w * (x - mx) * (y - my)) / sqrt(sum(w * (x - mx)^2) * sum(w * (y - my)^2))
  r2_w <- r_w^2

  # Conditional fixed-REML-weight family-cluster bootstrap
  fams <- unique(d$family_id)
  boot_r2 <- numeric(n_boot); boot_absr <- numeric(n_boot)
  fam_rows <- split(seq_len(k), d$family_id)
  for (b_i in seq_len(n_boot)) {
    samp_f <- sample(fams, length(fams), replace = TRUE)
    idx <- unlist(fam_rows[samp_f], use.names = FALSE)
    xb <- x[idx]; yb <- y[idx]; wb <- w[idx]
    mxb <- sum(wb * xb) / sum(wb); myb <- sum(wb * yb) / sum(wb)
    vx <- sum(wb * (xb - mxb)^2); vy <- sum(wb * (yb - myb)^2)
    if (vx > 1e-12 && vy > 1e-12) {
      rb <- sum(wb * (xb - mxb) * (yb - myb)) / sqrt(vx * vy)
      boot_r2[b_i] <- rb^2; boot_absr[b_i] <- abs(rb)
    } else {
      boot_r2[b_i] <- NA_real_; boot_absr[b_i] <- NA_real_
    }
  }
  r2_ci   <- as.numeric(quantile(boot_r2, c(0.025, 0.975), na.rm = TRUE))
  absr_ci <- as.numeric(quantile(boot_absr, c(0.025, 0.975), na.rm = TRUE))

  # RIGOROUS GLOBAL STE WITH POINTWISE BELL-MCCAFFREY SATTERTHWAITE df(x):
  # Condition 1: Asymptotic upper slope must be strictly negative (b1 + t_crit_slope * SE(b1) < 0),
  # otherwise the upper prediction hyperbola curves back above zero as x -> +Inf!
  # Condition 2: Pointwise linear_contrast df(x) for c = [1, x] used to locate permanent crossing
  # x_STE >= 0 where pi_latent_hi(x) < 0 for all x >= x_STE.
  t_crit_slope <- qt(0.975, df = df_satt_slope)
  asymptotic_upper_slope <- b1 + t_crit_slope * as.numeric(ct$SE[2])
  ste_log_or <- NA_real_; ste_or <- NA_real_; ste_df_satt <- NA_real_
  if (b1 < 0 && asymptotic_upper_slope < 0 && x_col == "log_or_pcr") {
    coarse_x <- seq(0, 5.0, by = 0.05)
    ev_c <- pointwise_cr2_eval(fit_full, d$family_id, coarse_x, tau2_full)
    # Require permanent negativity up to x = 5.0 (tail must be < 0)
    if (tail(ev_c$pi_latent_hi, 1) < 0) {
      nonneg_idx <- which(ev_c$pi_latent_hi >= 0)
      if (length(nonneg_idx) == 0) {
        ste_log_or <- 0.0; ste_or <- 1.0; ste_df_satt <- ev_c$df_satt[1]
      } else {
        last_nn <- max(nonneg_idx)
        if (last_nn < length(coarse_x)) {
          fine_x <- seq(coarse_x[last_nn], coarse_x[last_nn + 1], by = 0.002)
          ev_f <- pointwise_cr2_eval(fit_full, d$family_id, fine_x, tau2_full)
          neg_f <- which(ev_f$pi_latent_hi < 0)
          if (length(neg_f) > 0) {
            first_neg <- min(neg_f)
            ste_log_or <- ev_f$x[first_neg]
            ste_or <- exp(ste_log_or)
            ste_df_satt <- ev_f$df_satt[first_neg]
          }
        }
      }
    }
  }

  band_df <- NULL
  if (export_band) {
    gx <- seq(min(x) - 0.18, max(x) + 0.25, length.out = 100)
    band_df <- pointwise_cr2_eval(fit_full, d$family_id, gx, tau2_full)
  }

  W_diag <- diag(1 / diag(V))
  P_mat <- W_diag - W_diag %*% matrix(1, k, 1) %*% solve(t(matrix(1, k, 1)) %*% W_diag %*% matrix(1, k, 1)) %*% t(matrix(1, k, 1)) %*% W_diag
  s2_typ <- (k - 1) / sum(diag(P_mat))
  I2_null <- 100 * tau2_null / (tau2_null + s2_typ)
  I2_resid <- 100 * tau2_full / (tau2_full + s2_typ)

  res_out <- list(
    label = label, k_contrasts = k, n_families = n_fam, n_eff_total = round(n_eff_tot, 1),
    intercept = round(b0, 4), intercept_se_cr2 = round(as.numeric(ct$SE[1]), 4),
    intercept_ci_cr2 = round(c(as.numeric(ci$CI_L[1]), as.numeric(ci$CI_U[1])), 4),
    slope = round(b1, 4), slope_se_cr2 = round(as.numeric(ct$SE[2]), 4),
    slope_df_satt = round(df_satt_slope, 2),
    slope_ci_cr2 = round(c(slope_ci_lo, slope_ci_hi), 4),
    slope_p_cr2 = signif(as.numeric(ct$p_Satt[2]), 4),
    asymptotic_upper_slope = round(asymptotic_upper_slope, 4),
    vcov_cr2 = list(v00 = Vcr[1,1], v01 = Vcr[1,2], v11 = Vcr[2,2], t_crit_slope_95 = t_crit_slope),
    r_weighted = round(r_w, 4), abs_r_weighted = round(abs(r_w), 4),
    abs_r_boot_ci = round(absr_ci, 4),
    r2_weighted = round(r2_w, 4), r2_weighted_boot_ci = round(r2_ci, 4),
    r2_reml_var_reduction = if (is.na(r2_reml)) NA else round(r2_reml, 4),
    tau2_null = round(tau2_null, 5), tau2_full = round(tau2_full, 5),
    I2_null_pct = round(I2_null, 1), I2_resid_pct = round(I2_resid, 1),
    ste_log_or = if (is.na(ste_log_or)) NA else round(ste_log_or, 3),
    ste_or = if (is.na(ste_or)) NA else round(ste_or, 2),
    ste_df_satt = if (is.na(ste_df_satt)) NA else round(ste_df_satt, 2),
    iqwig_a1005_grade = iqwig_a1005_grade(absr_ci[1], absr_ci[2])
  )
  if (!is.null(band_df)) {
    res_out$pointwise_band <- list(
      x = round(band_df$x, 4),
      yhat = round(band_df$yhat, 4),
      ci_lo = round(band_df$ci_lo, 4),
      ci_hi = round(band_df$ci_hi, 4),
      pi_latent_lo = round(band_df$pi_latent_lo, 4),
      pi_latent_hi = round(band_df$pi_latent_hi, 4),
      df_satt = round(band_df$df_satt, 2)
    )
  }
  res_out
}

cat("--- Running 1.0 Pointwise-df(x) CR2 rma.mv Models (Locked k=55 + Co-Primary k=56) ---\n")
res_models <- list(
  # Primary & Co-Primary Core
  full_55_pcr_efs             = fit_rmamv_cr2(df, label = "Primary Locked Corpus (k=55, 48 fam.) pCR->EFS/Related", export_band = TRUE),
  coprimary_56_pcr_efs        = fit_rmamv_cr2(df_56, label = "Co-Primary Corpus + NSABP B-59 (k=56, 49 fam.) pCR->EFS/Related", export_band = TRUE),
  strict_18_pcr_efs           = fit_rmamv_cr2(df[df$is_strict18 == 1, ], label = "Strict-18 Core (EFS + ypT0/is ypN0 + direct CI)", export_band = TRUE),
  coprimary_strict19_b59_efs  = fit_rmamv_cr2(df_56[df_56$is_strict18 == 1, ], label = "Co-Primary Strict-19 (+ NSABP B-59; 19 fam.)", export_band = TRUE),
  # Subtypes
  subtype_her2_efs            = fit_rmamv_cr2(df[df$subtype == "HER2+", ], label = "Pure HER2+ Subtype (k=23, 20 fam.)"),
  subtype_tnbc_efs            = fit_rmamv_cr2(df[df$subtype == "TNBC", ], label = "Pure TNBC Subtype (k=11, 10 fam.)"),
  coprimary_tnbc_12_efs       = fit_rmamv_cr2(df_56[df_56$subtype == "TNBC", ], label = "Co-Primary Pure TNBC + NSABP B-59 (k=12, 11 fam.)"),
  subtype_her2neg_mixed       = fit_rmamv_cr2(df[df$subtype == "HER2-_Mixed", ], label = "HER2-negative Mixed HR+/TNBC (k=8, 8 fam.)"),
  subtype_allcomer_mixed      = fit_rmamv_cr2(df[df$subtype == "AllComer_Mixed", ], label = "All-Comer Mixed HER2+/HER2- (k=11, 9 fam.)"),
  # Clinical Eras
  era_pre2018_efs             = fit_rmamv_cr2(df[df$post2018_rescue_era == 0, ], label = "Pre-2018 Era (k=38)"),
  era_post2018_efs            = fit_rmamv_cr2(df[df$post2018_rescue_era == 1, ], label = "Post-2018 Era (k=17)"),
  coprimary_era_post2018_18   = fit_rmamv_cr2(df_56[df_56$post2018_rescue_era == 1, ], label = "Co-Primary Post-2018 Era + B-59 (k=18)"),
  # Non-ICI Reference
  non_ici_50_efs              = fit_rmamv_cr2(df[df$drug_class != "ICI", ], label = "Non-ICI Reference Corpus (k=50, 43 fam.)"),
  # OS Hierarchy (Locked k=38 + Co-Primary k=39 + EFS-only + True Strict-18 intersect OS!)
  full_os_pcr                 = fit_rmamv_cr2(df_all[!is.na(df_all$log_hr_os) & !is.na(df_all$se_log_hr_os), ],
                                              x_col = "log_or_pcr", y_col = "log_hr_os", se_col = "se_log_hr_os",
                                              label = "pCR->OS Surrogacy (k=38, 34 fam.)"),
  coprimary_os_39_pcr         = fit_rmamv_cr2(df_56[!is.na(df_56$log_hr_os) & !is.na(df_56$se_log_hr_os), ],
                                              x_col = "log_or_pcr", y_col = "log_hr_os", se_col = "se_log_hr_os",
                                              label = "Co-Primary pCR->OS + B-59 (k=39, 35 fam.)"),
  full_os_efs                 = fit_rmamv_cr2(df[!is.na(df$log_hr_os) & !is.na(df$se_log_hr_os), ],
                                              x_col = "log_hr_efs", y_col = "log_hr_os", se_col = "se_log_hr_os",
                                              label = "EFS/Related->OS Surrogacy (k=38, 34 fam.)"),
  coprimary_os_39_efs         = fit_rmamv_cr2(df_56[!is.na(df_56$log_hr_os) & !is.na(df_56$se_log_hr_os), ],
                                              x_col = "log_hr_efs", y_col = "log_hr_os", se_col = "se_log_hr_os",
                                              label = "Co-Primary EFS/Related->OS + B-59 (k=39, 35 fam.)"),
  efs_only_os_14              = fit_rmamv_cr2(df[df$efs_endpoint == "EFS" & !is.na(df$log_hr_os) & !is.na(df$se_log_hr_os), ],
                                              x_col = "log_hr_efs", y_col = "log_hr_os", se_col = "se_log_hr_os",
                                              label = "EFS-only->OS Subset (k=14, 13 fam.)"),
  coprimary_efsonly_os_15     = fit_rmamv_cr2(df_56[df_56$efs_endpoint == "EFS" & !is.na(df_56$log_hr_os) & !is.na(df_56$se_log_hr_os), ],
                                              x_col = "log_hr_efs", y_col = "log_hr_os", se_col = "se_log_hr_os",
                                              label = "Co-Primary EFS-only->OS + B-59 (k=15, 14 fam.)"),
  strict18_intersect_os_11    = fit_rmamv_cr2(df[df$is_strict18 == 1 & !is.na(df$log_hr_os) & !is.na(df$se_log_hr_os), ],
                                              x_col = "log_hr_efs", y_col = "log_hr_os", se_col = "se_log_hr_os",
                                              label = "True Strict-18 intersect OS (k=11, 11 fam.)"),
  coprimary_strict_os_12      = fit_rmamv_cr2(df_56[df_56$is_strict18 == 1 & !is.na(df_56$log_hr_os) & !is.na(df_56$se_log_hr_os), ],
                                              x_col = "log_hr_efs", y_col = "log_hr_os", se_col = "se_log_hr_os",
                                              label = "Co-Primary Strict-19 intersect OS (k=12, 12 fam.)"),
  non_ici_os_pcr              = fit_rmamv_cr2(df_all[df_all$drug_class != "ICI" & !is.na(df_all$log_hr_os) & !is.na(df_all$se_log_hr_os), ],
                                              x_col = "log_or_pcr", y_col = "log_hr_os", se_col = "se_log_hr_os",
                                              label = "Non-ICI Reference pCR->OS"),
  # SENSITIVITY MODELS
  sens_excl_g5ever            = fit_rmamv_cr2(df_excl_g5ever, label = "Excl. GeparQuinto Everolimus (k=54)", n_boot = 1000),
  sens_excl_g4_factorial      = fit_rmamv_cr2(df_excl_g4, label = "Excl. GeparQuattro factorial pair (k=53)", n_boot = 1000),
  sens_direct_ci_only         = fit_rmamv_cr2(df[df$efs_se_source == "direct_ci", ], label = "Direct Published 95% CI Only (k=51)", n_boot = 1000),
  sens_excl_gepartrio_53      = fit_rmamv_cr2(df_excl_gepartrio, label = "Excl. GeparTrio conditional rand. (k=53, 47 fam.)", n_boot = 1000),
  sens_excl_gepartrio_54_b59  = fit_rmamv_cr2(df56_excl_gtrio, label = "Co-Primary Excl. GeparTrio (k=54, 48 fam.)", n_boot = 1000),
  sens_eribfac_pcons_full55   = fit_rmamv_cr2(df_erib_pcons, label = "Eribulin-FAC P-consistent SE=0.4950 (k=55)", n_boot = 1000),
  sens_eribfac_pcons_full56   = fit_rmamv_cr2(df56_erib_pcons, label = "Eribulin-FAC P-consistent SE=0.4950 (k=56)", n_boot = 1000),
  sens_eribfac_pcons_strict18 = fit_rmamv_cr2(df_erib_pcons[df_erib_pcons$is_strict18 == 1, ], label = "Strict-18 Eribulin-FAC P-consistent SE=0.4950 (k=18)", n_boot = 1500),
  sens_excl_natt_full54       = fit_rmamv_cr2(df_excl_natt, label = "Marginal-only excl. NATT adjusted Cox (k=54)", n_boot = 1000),
  sens_excl_natt_strict17     = fit_rmamv_cr2(df_s18_excl_natt, label = "Strict-18 marginal-only excl. NATT (k=17)", n_boot = 1000),
  sens_strict18_n_ge_100      = fit_rmamv_cr2(df_s18_nge100, label = "Strict-18 sample-size floor N>=100 (k=16)", n_boot = 1500),
  sens_rho03_efs              = fit_rmamv_cr2(df, label = "rho_shared=0.30", n_boot = 500, rho_override = 0.30),
  sens_rho07_efs              = fit_rmamv_cr2(df, label = "rho_shared=0.70", n_boot = 500, rho_override = 0.70),
  sens_kn522_ia2_efs          = fit_rmamv_cr2(df_ia2, label = "KN522 IA2 (n=1,002)", n_boot = 500),
  sens_kn522_ia1_efs          = fit_rmamv_cr2(df_ia1, label = "KN522 IA1 (n=602)", n_boot = 500),
  sens_kn522_75m_efs          = fit_rmamv_cr2(df_kn_75m, label = "KN522 NEJM 2024 75.1m (HR 0.65)", n_boot = 500),
  ep_efs_all                  = fit_rmamv_cr2(df[df$efs_endpoint == "EFS", ], label = "All EFS contrasts (k=23)", n_boot = 600),
  ep_efs_all_b59              = fit_rmamv_cr2(df_56[df_56$efs_endpoint == "EFS", ], label = "All EFS contrasts + B-59 (k=24)", n_boot = 600),
  ep_dfs_all                  = fit_rmamv_cr2(df[df$efs_endpoint == "DFS", ], label = "All DFS contrasts (k=17)", n_boot = 600),
  ep_idfs_all                 = fit_rmamv_cr2(df[df$efs_endpoint == "iDFS", ], label = "All iDFS contrasts (k=9)", n_boot = 600),
  ep_non_efs                  = fit_rmamv_cr2(df[df$efs_endpoint != "EFS", ], label = "Non-EFS composite (k=32)", n_boot = 600)
)

# Era interaction (k=55 and k=56)
V_all <- build_V_matrix(df, "se_log_hr_efs"); df$row_id <- seq_len(nrow(df))
fit_era_int <- rma.mv(yi = log_hr_efs, V = V_all, mods = ~ log_or_pcr * post2018_rescue_era,
                      random = ~ 1 | family_id / row_id, data = df, method = "REML")
ct_era <- coef_test(fit_era_int, vcov = "CR2", cluster = df$family_id)

V_all56 <- build_V_matrix(df_56, "se_log_hr_efs"); df_56$row_id <- seq_len(nrow(df_56))
fit_era_int56 <- rma.mv(yi = log_hr_efs, V = V_all56, mods = ~ log_or_pcr * post2018_rescue_era,
                        random = ~ 1 | family_id / row_id, data = df_56, method = "REML")
ct_era56 <- coef_test(fit_era_int56, vcov = "CR2", cluster = df_56$family_id)

era_interaction <- list(
  interaction_beta = round(as.numeric(ct_era$beta[4]), 4),
  interaction_se_cr2 = round(as.numeric(ct_era$SE[4]), 4),
  interaction_df_satt = round(as.numeric(ct_era$df_Satt[4]), 2),
  interaction_p_cr2 = signif(as.numeric(ct_era$p_Satt[4]), 4),
  coprimary56_beta = round(as.numeric(ct_era56$beta[4]), 4),
  coprimary56_se_cr2 = round(as.numeric(ct_era56$SE[4]), 4),
  coprimary56_p_cr2 = signif(as.numeric(ct_era56$p_Satt[4]), 4)
)

for (nm in c("full_55_pcr_efs", "coprimary_56_pcr_efs", "strict_18_pcr_efs", "coprimary_strict19_b59_efs",
             "subtype_her2_efs", "subtype_tnbc_efs", "coprimary_tnbc_12_efs", "subtype_her2neg_mixed", "subtype_allcomer_mixed",
             "era_pre2018_efs", "era_post2018_efs", "coprimary_era_post2018_18",
             "full_os_pcr", "coprimary_os_39_pcr", "full_os_efs", "coprimary_os_39_efs",
             "efs_only_os_14", "coprimary_efsonly_os_15", "strict18_intersect_os_11", "coprimary_strict_os_12",
             "sens_excl_gepartrio_53", "sens_eribfac_pcons_full55", "sens_eribfac_pcons_strict18",
             "sens_excl_natt_full54", "sens_excl_natt_strict17", "sens_strict18_n_ge_100")) {
  m <- res_models[[nm]]
  cat(sprintf("  %-28s | k=%2d (f=%2d) | sl=%7.4f (p=%.4g) | R2=%.3f (%.3f-%.3f) | STE=%s | %s\n",
              nm, m$k_contrasts, m$n_families, m$slope, m$slope_p_cr2,
              m$r2_weighted, m$r2_weighted_boot_ci[1], m$r2_weighted_boot_ci[2],
              ifelse(is.na(m$ste_or), "NR", sprintf("%.2f", m$ste_or)), m$iqwig_a1005_grade))
}

# ------------------------------------------------------------------------------
# 3. LOTO INTERNAL CROSS-VALIDATION (48-FAMILY k=55 & 49-FAMILY k=56)
#    Explicitly uses OBSERVED-EFFECT PI: sqrt(c' V_CR2 c + tau2_tr + se0^2)
# ------------------------------------------------------------------------------
run_loto <- function(d_in, group_col = "family_id") {
  grps <- unique(d_in[[group_col]])
  preds <- vector("list", nrow(d_in))
  for (g in grps) {
    te_idx <- which(d_in[[group_col]] == g)
    tr <- d_in[-te_idx, ]; tr$row_id <- seq_len(nrow(tr))
    V_tr <- build_V_matrix(tr, "se_log_hr_efs")
    fit_tr <- rma.mv(yi = log_hr_efs, V = V_tr, mods = ~ log_or_pcr,
                     random = ~ 1 | family_id / row_id, data = tr, method = "REML")
    Vcr_tr <- as.matrix(vcovCR(fit_tr, type = "CR2", cluster = tr$family_id))
    tau2_tr <- sum(fit_tr$sigma2)
    b <- as.numeric(coef(fit_tr))
    for (idx in te_idx) {
      x0 <- d_in$log_or_pcr[idx]; y0 <- d_in$log_hr_efs[idx]; se0 <- d_in$se_log_hr_efs[idx]
      yhat <- b[1] + b[2] * x0
      pred_sd <- sqrt(max(0, Vcr_tr[1,1] + 2*x0*Vcr_tr[1,2] + x0^2*Vcr_tr[2,2] + tau2_tr + se0^2))
      pi_lo <- yhat - 1.96 * pred_sd; pi_hi <- yhat + 1.96 * pred_sd
      preds[[idx]] <- data.frame(
        contrast_id = d_in$contrast_id[idx], trial_id = d_in$trial_id[idx],
        family_id = d_in$family_id[idx], subtype = d_in$subtype[idx],
        drug_class = d_in$drug_class[idx], is_strict18 = d_in$is_strict18[idx],
        obs_loghr = y0, pred_loghr = yhat, resid = y0 - yhat,
        pi95_lo = pi_lo, pi95_hi = pi_hi, covered = as.integer(y0 >= pi_lo & y0 <= pi_hi),
        stringsAsFactors = FALSE
      )
    }
  }
  p_df <- do.call(rbind, preds)
  cal_fit <- lm(obs_loghr ~ pred_loghr, data = p_df)
  list(table = p_df, summary = list(
    group_col = group_col, n_groups = length(grps), k_contrasts = nrow(p_df),
    rmse_loghr = round(sqrt(mean(p_df$resid^2)), 4),
    mae_loghr = round(mean(abs(p_df$resid)), 4),
    pearson_r = round(cor(p_df$obs_loghr, p_df$pred_loghr), 4),
    cal_slope = round(as.numeric(coef(cal_fit)[2]), 4),
    cal_intercept = round(as.numeric(coef(cal_fit)[1]), 4),
    pi95_coverage_pct = round(mean(p_df$covered) * 100, 1)
  ))
}
loto_fam <- run_loto(df, "family_id")
write.csv(loto_fam$table, file.path(RES_DIR, "loto_family_locked55_predictions.csv"), row.names = FALSE)
loto_fam56 <- run_loto(df_56, "family_id")
write.csv(loto_fam56$table, file.path(RES_DIR, "loto_family_coprimary56_predictions.csv"), row.names = FALSE)
cat(sprintf("LOTO k=55 (48 fam): RMSE=%.4f, MAE=%.4f, r=%.3f, cal_slope=%.3f, PI95=%.1f%%\n",
            loto_fam$summary$rmse_loghr, loto_fam$summary$mae_loghr, loto_fam$summary$pearson_r,
            loto_fam$summary$cal_slope, loto_fam$summary$pi95_coverage_pct))
cat(sprintf("LOTO k=56 (49 fam): RMSE=%.4f, MAE=%.4f, r=%.3f, cal_slope=%.3f, PI95=%.1f%%\n",
            loto_fam56$summary$rmse_loghr, loto_fam56$summary$mae_loghr, loto_fam56$summary$pearson_r,
            loto_fam56$summary$cal_slope, loto_fam56$summary$pi95_coverage_pct))

# ------------------------------------------------------------------------------
# 4. NON-ICI RESIDUALS WITH EXACT POINTWISE df(x0) FOR ALL 4 TNBC ICI RCTs
#    (KEYNOTE-522, IMpassion031, NSABP B-59/GeparDouze, GeparNuevo)
# ------------------------------------------------------------------------------
df_ni <- df[df$drug_class != "ICI", ]; df_ni$row_id <- seq_len(nrow(df_ni))
fit_ni_efs <- rma.mv(yi = log_hr_efs, V = build_V_matrix(df_ni, "se_log_hr_efs"), mods = ~ log_or_pcr,
                     random = ~ 1 | family_id / row_id, data = df_ni, method = "REML")
tau2_ni_efs <- sum(fit_ni_efs$sigma2)

df_ni_os <- df_all[df_all$drug_class != "ICI" & !is.na(df_all$log_hr_os) & !is.na(df_all$se_log_hr_os), ]
df_ni_os$row_id <- seq_len(nrow(df_ni_os))
fit_ni_os <- rma.mv(yi = log_hr_os, V = build_V_matrix(df_ni_os, "se_log_hr_os"), mods = ~ log_or_pcr,
                    random = ~ 1 | family_id / row_id, data = df_ni_os, method = "REML")
tau2_ni_os <- sum(fit_ni_os$sigma2)

ici4_residuals <- list()
for (cid in c("KN522", "IMP031", "NSABP_B59", "GepNuevo")) {
  r <- df_56[df_56$contrast_id == cid, ]
  x0 <- r$log_or_pcr
  ev_e <- pointwise_cr2_eval(fit_ni_efs, df_ni$family_id, x0, tau2_ni_efs)
  ev_o <- pointwise_cr2_eval(fit_ni_os,  df_ni_os$family_id, x0, tau2_ni_os)
  pe <- ev_e$yhat[1]; po <- ev_o$yhat[1]
  ici4_residuals[[cid]] <- list(
    trial_id = r$trial_id, nct_id = r$nct_id, n_total = r$n_eff, fu_months = r$fu_months,
    pcr_exp = sprintf("%d/%d (%.1f%%)", r$pcr_e1, r$pcr_n1, 100*r$pcr_rate_exp),
    pcr_ctrl = sprintf("%d/%d (%.1f%%)", r$pcr_e0, r$pcr_n0, 100*r$pcr_rate_ctrl),
    delta_pcr_pct = round(100 * r$delta_pcr, 1), log_or_pcr = round(r$log_or_pcr, 4), or_pcr = round(r$or_pcr, 2),
    obs_efs_hr = round(r$efs_hr, 3), obs_efs_ci = c(r$efs_lo, r$efs_hi),
    pred_efs_hr_non_ici = round(exp(pe), 3),
    pred_efs_df_satt = round(ev_e$df_satt[1], 2),
    pred_efs_pi95 = round(c(exp(ev_e$pi_latent_lo[1]), exp(ev_e$pi_latent_hi[1])), 3),
    obs_efs_inside_pi95 = (r$efs_hr >= exp(ev_e$pi_latent_lo[1]) && r$efs_hr <= exp(ev_e$pi_latent_hi[1])),
    efs_residual_loghr = round(r$log_hr_efs - pe, 4),
    efs_excess_reduction_pct = round((1 - exp(r$log_hr_efs - pe)) * 100, 1),
    obs_os_hr = round(r$os_hr, 3), obs_os_ci = c(r$os_lo, r$os_hi),
    pred_os_hr_non_ici = round(exp(po), 3),
    pred_os_df_satt = round(ev_o$df_satt[1], 2),
    pred_os_pi95 = round(c(exp(ev_o$pi_latent_lo[1]), exp(ev_o$pi_latent_hi[1])), 3),
    obs_os_inside_pi95 = (r$os_hr >= exp(ev_o$pi_latent_lo[1]) && r$os_hr <= exp(ev_o$pi_latent_hi[1])),
    os_residual_loghr = round(r$log_hr_os - po, 4),
    os_excess_reduction_pct = round((1 - exp(r$log_hr_os - po)) * 100, 1)
  )
  cat(sprintf("  [Non-ICI Pred %s] EFS obs=%.3f vs pred=%.3f (95%% PI %.3f-%.3f, df=%.1f, in=%s) | OS obs=%.3f vs pred=%.3f (95%% PI %.3f-%.3f, df=%.1f, in=%s)\n",
              cid, r$efs_hr, exp(pe), exp(ev_e$pi_latent_lo[1]), exp(ev_e$pi_latent_hi[1]), ev_e$df_satt[1], ici4_residuals[[cid]]$obs_efs_inside_pi95,
              r$os_hr, exp(po), exp(ev_o$pi_latent_lo[1]), exp(ev_o$pi_latent_hi[1]), ev_o$df_satt[1], ici4_residuals[[cid]]$obs_os_inside_pi95))
}
ici_non_ici_reference_meta <- list(
  efs_k = nrow(df_ni), efs_n_families = length(unique(df_ni$family_id)),
  os_k = nrow(df_ni_os), os_n_families = length(unique(df_ni_os$family_id)),
  os_pure_tnbc_k = sum(df_ni_os$subtype == "TNBC"),
  os_pure_tnbc_trials = df_ni_os$trial_id[df_ni_os$subtype == "TNBC"]
)

# ------------------------------------------------------------------------------
# 5. RECONSTRUCTED-IPD PERIOPERATIVE TNBC ICI RMST: EFS (36m; IMP031 60m) + OS (36m & 60m)
#    Includes Fixed-Effect, REML (noting k=2 I2 uninformative), Modified Knapp-Hartung t_1 CI,
#    and Bootstrap Pooled Stress-Test Delta-RMST at delta = 3x and 5x!
# ------------------------------------------------------------------------------
pool_two_trials <- function(est_vec, se_vec, label = "") {
  fe <- rma(yi = est_vec, sei = se_vec, method = "FE")
  re <- rma(yi = est_vec, sei = se_vec, method = "REML")
  # Modified Knapp-Hartung (Sidik-Jonkman / Rover conservative truncation):
  # SE_mKH = max(1, sqrt(Q / (k - 1))) * SE_REML with t_{0.975, df = k - 1 = 1} = 12.706
  k <- length(est_vec)
  q_stat <- as.numeric(re$QE)
  scale_mkh <- max(1.0, sqrt(q_stat / (k - 1)))
  se_mkh <- scale_mkh * as.numeric(re$se)
  t_df1 <- qt(0.975, df = k - 1)
  mu_re <- as.numeric(re$b[1])
  ci_mkh <- c(mu_re - t_df1 * se_mkh, mu_re + t_df1 * se_mkh)
  p_mkh <- 2 * pt(-abs(mu_re / se_mkh), df = k - 1)
  list(
    label = label,
    fe_delta_mo = round(as.numeric(fe$b[1]), 3),
    fe_se = round(as.numeric(fe$se), 4),
    fe_ci95 = round(c(fe$ci.lb, fe$ci.ub), 3),
    fe_p_value = signif(as.numeric(fe$pval), 4),
    reml_delta_mo = round(mu_re, 3),
    reml_se = round(as.numeric(re$se), 4),
    reml_wald_ci95 = round(c(re$ci.lb, re$ci.ub), 3),
    reml_wald_p = signif(as.numeric(re$pval), 4),
    reml_I2_pct = round(as.numeric(re$I2), 1),
    reml_I2_note = "Uninformative with k = 2 trials",
    mkh_t1_ci95 = round(ci_mkh, 3),
    mkh_t1_p = signif(p_mkh, 4)
  )
}

reconstruct_efs_guyot <- function(exp_csv, ctrl_csv, nrisk_csv, exp_col, ctrl_col,
                                  tot_ev_exp, tot_ev_ctrl, trial_name,
                                  also_tau60 = FALSE, n_stress_boot = 400) {
  d_exp <- read.csv(exp_csv); d_ctrl <- read.csv(ctrl_csv); nr <- read.csv(nrisk_csv)
  nr_e <- nr[nr$time <= max(d_exp$time) + 0.1 & nr[[exp_col]] > 0, ]
  nr_c <- nr[nr$time <= max(d_ctrl$time) + 0.1 & nr[[ctrl_col]] > 0, ]
  ipd_e <- getIPD(preprocess(d_exp[, c("time", "survival")], trisk = nr_e$time, nrisk = nr_e[[exp_col]], totalpts = nr_e[[exp_col]][1], maxy = 1), armID = 1, tot.events = tot_ev_exp)
  ipd_c <- getIPD(preprocess(d_ctrl[, c("time", "survival")], trisk = nr_c$time, nrisk = nr_c[[ctrl_col]], totalpts = nr_c[[ctrl_col]][1], maxy = 1), armID = 0, tot.events = tot_ev_ctrl)
  ipd <- rbind(ipd_e$IPD, ipd_c$IPD); names(ipd) <- c("time", "status", "arm")

  cox_fit <- summary(coxph(Surv(time, status) ~ arm, data = ipd))
  sf_e <- survfit(Surv(time, status) ~ 1, data = ipd[ipd$arm == 1, ])
  sf_c <- survfit(Surv(time, status) ~ 1, data = ipd[ipd$arm == 0, ])
  rm36 <- rmst2(time = ipd$time, status = ipd$status, arm = ipd$arm, tau = 36)
  rm_exp  <- as.numeric(rm36$RMST.arm1$rmst[c("Est.", "lower .95", "upper .95")])
  rm_ctrl <- as.numeric(rm36$RMST.arm0$rmst[c("Est.", "lower .95", "upper .95")])
  diff_row <- rm36$unadjusted.result["RMST (arm=1)-(arm=0)", ]
  delta_rmst <- as.numeric(diff_row[c("Est.", "lower .95", "upper .95", "p")])
  se_rmst36 <- (delta_rmst[3] - delta_rmst[2]) / (2 * qnorm(0.975))
  gamma_e <- 1 / survreg(Surv(pmax(time, 0.05), status) ~ 1, data = ipd[ipd$arm == 1, ], dist = "weibull")$scale
  gamma_c <- 1 / survreg(Surv(pmax(time, 0.05), status) ~ 1, data = ipd[ipd$arm == 0, ], dist = "weibull")$scale

  rm60_res <- NULL
  if (also_tau60) {
    rm60 <- rmst2(time = ipd$time, status = ipd$status, arm = ipd$arm, tau = 60)
    dr60 <- rm60$unadjusted.result["RMST (arm=1)-(arm=0)", ]
    rm60_res <- list(
      rmst60_exp = round(as.numeric(rm60$RMST.arm1$rmst[c("Est.", "lower .95", "upper .95")]), 3),
      rmst60_ctrl = round(as.numeric(rm60$RMST.arm0$rmst[c("Est.", "lower .95", "upper .95")]), 3),
      delta_rmst60_mo = round(as.numeric(dr60["Est."]), 3),
      delta_rmst60_ci = round(as.numeric(dr60[c("lower .95", "upper .95")]), 3),
      delta_rmst60_p = signif(as.numeric(dr60["p"]), 4)
    )
  }

  cens_e_36 <- sum(ipd$arm == 1 & ipd$status == 0 & ipd$time < 36)
  cens_c_36 <- sum(ipd$arm == 0 & ipd$status == 0 & ipd$time < 36)
  cens_e_30 <- sum(ipd$arm == 1 & ipd$status == 0 & ipd$time < 30)
  cens_c_30 <- sum(ipd$arm == 0 & ipd$status == 0 & ipd$time < 30)

  eval_grid <- seq(0, 36, by = 0.25)
  calc_delta_on_ipd <- function(ipd_cur, delta_exp, delta_ctrl = 1.0, cutoff_t = 36.0) {
    sfe <- survfit(Surv(time, status) ~ 1, data = ipd_cur[ipd_cur$arm == 1, ])
    sfc <- survfit(Surv(time, status) ~ 1, data = ipd_cur[ipd_cur$arm == 0, ])
    Se_g <- summary(sfe, times = eval_grid, extend = TRUE)$surv
    Sc_g <- summary(sfc, times = eval_grid, extend = TRUE)$surv
    arm_mean <- function(arm_val, S_grid, delta_val) {
      sub <- ipd_cur[ipd_cur$arm == arm_val, ]; ti <- numeric(nrow(sub))
      for (ii in seq_len(nrow(sub))) {
        t0 <- sub$time[ii]; st0 <- sub$status[ii]
        if (t0 >= 36) { ti[ii] <- 36.0
        } else if (st0 == 1) { ti[ii] <- t0
        } else {
          d_use <- if (t0 < cutoff_t) delta_val else 1.0
          if (is.infinite(d_use) && d_use > 0) { ti[ii] <- t0
          } else if (d_use == 0) { ti[ii] <- 36.0
          } else {
            s_at_t0 <- approx(eval_grid, S_grid, xout = t0, rule = 2)$y
            idx_u <- which(eval_grid >= t0)
            u_vec <- c(t0, eval_grid[idx_u]); s_vec <- c(s_at_t0, S_grid[idx_u])
            cond_s <- pmin(1.0, pmax(0.0, s_vec / max(s_at_t0, 1e-6)))^d_use
            ti[ii] <- t0 + sum(0.5 * (cond_s[-1] + cond_s[-length(cond_s)]) * diff(u_vec))
          }
        }
      }
      mean(ti)
    }
    m1 <- arm_mean(1, Se_g, delta_exp); m0 <- arm_mean(0, Sc_g, delta_ctrl)
    c(rmst_exp = m1, rmst_ctrl = m0, delta_rmst = m1 - m0)
  }

  deltas <- c(0.5, 1.0, 1.5, 2.0, 3.0, 5.0)
  stress_all36 <- lapply(deltas, function(dv) {
    v <- calc_delta_on_ipd(ipd, dv, 1.0, 36.0)
    list(delta = dv, rmst_exp = round(v["rmst_exp"], 3), rmst_ctrl = round(v["rmst_ctrl"], 3), delta_rmst = round(v["delta_rmst"], 3))
  })
  tip_36 <- tryCatch(uniroot(function(dv) calc_delta_on_ipd(ipd, dv, 1.0, 36.0)["delta_rmst"], c(1.0, 50.0))$root, error = function(e) NA_real_)
  v_manski_lo_30 <- calc_delta_on_ipd(ipd, delta_exp = Inf, delta_ctrl = 0.0, cutoff_t = 30.0)
  v_manski_hi_30 <- calc_delta_on_ipd(ipd, delta_exp = 0.0, delta_ctrl = Inf, cutoff_t = 30.0)

  # Stratified bootstrap SEs at delta = 3.0 and 5.0 (conditional on digitized curve IPD)
  idx1 <- which(ipd$arm == 1); idx0 <- which(ipd$arm == 0)
  b_d3 <- numeric(n_stress_boot); b_d5 <- numeric(n_stress_boot)
  for (bi in seq_len(n_stress_boot)) {
    ipd_b <- ipd[c(sample(idx1, length(idx1), replace = TRUE), sample(idx0, length(idx0), replace = TRUE)), ]
    b_d3[bi] <- calc_delta_on_ipd(ipd_b, 3.0, 1.0, 36.0)["delta_rmst"]
    b_d5[bi] <- calc_delta_on_ipd(ipd_b, 5.0, 1.0, 36.0)["delta_rmst"]
  }
  d3_est <- stress_all36[[5]]$delta_rmst; d5_est <- stress_all36[[6]]$delta_rmst
  d3_se <- sd(b_d3); d5_se <- sd(b_d5)

  cat(sprintf("  [EFS %s] recHR=%.3f | DeltaRMST36=%+.3f (%.3f..%.3f, p=%.4g) | d3=%+.3f(SE %.3f) d5=%+.3f(SE %.3f) | Manski=[%+.3f,%+.3f]\n",
              trial_name, as.numeric(cox_fit$conf.int[1, 1]), delta_rmst[1], delta_rmst[2], delta_rmst[3], delta_rmst[4],
              d3_est, d3_se, d5_est, d5_se, v_manski_lo_30["delta_rmst"], v_manski_hi_30["delta_rmst"]))

  list(
    trial = trial_name, method = "Full_Pixel_Digitized_Guyot_IPDfromKM",
    n_exp = sum(ipd$arm == 1), n_ctrl = sum(ipd$arm == 0),
    reconstructed_events = c(sum(ipd$status[ipd$arm == 1]), sum(ipd$status[ipd$arm == 0])),
    reconstructed_cox_hr = round(as.numeric(cox_fit$conf.int[1, 1]), 3),
    reconstructed_cox_ci = round(as.numeric(cox_fit$conf.int[1, c(3, 4)]), 3),
    s24_pct = round(c(100*summary(sf_e, times=24, extend=TRUE)$surv, 100*summary(sf_c, times=24, extend=TRUE)$surv), 1),
    s36_pct = round(c(100*summary(sf_e, times=36, extend=TRUE)$surv, 100*summary(sf_c, times=36, extend=TRUE)$surv), 1),
    weibull_shape_gamma = round(c(gamma_e, gamma_c), 3),
    rmst36_exp = round(rm_exp, 3), rmst36_ctrl = round(rm_ctrl, 3),
    delta_rmst36_mo = round(delta_rmst[1], 3), delta_rmst36_se = round(se_rmst36, 4),
    delta_rmst36_ci = round(delta_rmst[2:3], 3), delta_rmst36_p = signif(delta_rmst[4], 4),
    rmst60 = rm60_res,
    early_cens_lt30m = c(cens_e_30, cens_c_30), early_cens_lt36m = c(cens_e_36, cens_c_36),
    stress_delta_all_lt36m = stress_all36,
    stress_delta3_boot = list(est = d3_est, se = round(d3_se, 4), ci95 = round(c(d3_est - 1.96*d3_se, d3_est + 1.96*d3_se), 3)),
    stress_delta5_boot = list(est = d5_est, se = round(d5_se, 4), ci95 = round(c(d5_est - 1.96*d5_se, d5_est + 1.96*d5_se), 3)),
    tipping_delta_lt36m = if (is.na(tip_36)) ">50" else round(tip_36, 2),
    manski_nonadmin_lt30m_bounds = round(c(v_manski_lo_30["delta_rmst"], v_manski_hi_30["delta_rmst"]), 3)
  )
}

reconstruct_os_guyot <- function(exp_csv, ctrl_csv, nrisk_csv, exp_col, ctrl_col,
                                 tot_ev_exp, tot_ev_ctrl, trial_name, out_ipd_csv) {
  d_exp <- read.csv(exp_csv); d_ctrl <- read.csv(ctrl_csv); nr <- read.csv(nrisk_csv)
  nr_e <- nr[nr$time <= max(d_exp$time) + 0.1 & nr[[exp_col]] > 0, ]
  nr_c <- nr[nr$time <= max(d_ctrl$time) + 0.1 & nr[[ctrl_col]] > 0, ]
  ipd_e <- getIPD(preprocess(d_exp[, c("time", "survival")], trisk = nr_e$time, nrisk = nr_e[[exp_col]], totalpts = nr_e[[exp_col]][1], maxy = 1), armID = 1, tot.events = tot_ev_exp)
  ipd_c <- getIPD(preprocess(d_ctrl[, c("time", "survival")], trisk = nr_c$time, nrisk = nr_c[[ctrl_col]], totalpts = nr_c[[ctrl_col]][1], maxy = 1), armID = 0, tot.events = tot_ev_ctrl)
  ipd <- rbind(ipd_e$IPD, ipd_c$IPD); names(ipd) <- c("time", "status", "arm")
  write.csv(ipd, out_ipd_csv, row.names = FALSE)

  cox_fit <- summary(coxph(Surv(time, status) ~ arm, data = ipd))
  sf_e <- survfit(Surv(time, status) ~ 1, data = ipd[ipd$arm == 1, ])
  sf_c <- survfit(Surv(time, status) ~ 1, data = ipd[ipd$arm == 0, ])

  rm36 <- rmst2(time = ipd$time, status = ipd$status, arm = ipd$arm, tau = 36)
  dr36 <- rm36$unadjusted.result["RMST (arm=1)-(arm=0)", ]
  se36 <- (as.numeric(dr36["upper .95"]) - as.numeric(dr36["lower .95"])) / (2 * qnorm(0.975))

  rm60 <- rmst2(time = ipd$time, status = ipd$status, arm = ipd$arm, tau = 60)
  dr60 <- rm60$unadjusted.result["RMST (arm=1)-(arm=0)", ]
  se60 <- (as.numeric(dr60["upper .95"]) - as.numeric(dr60["lower .95"])) / (2 * qnorm(0.975))

  cat(sprintf("  [OS  %s] recHR=%.3f (%.3f-%.3f) | S36=%.1f%%/%.1f%% S60=%.1f%%/%.1f%% | dRMST36=%+.3f (%.3f..%.3f, p=%.4g) | dRMST60=%+.3f (%.3f..%.3f, p=%.4g)\n",
              trial_name, as.numeric(cox_fit$conf.int[1, 1]), as.numeric(cox_fit$conf.int[1, 3]), as.numeric(cox_fit$conf.int[1, 4]),
              100*summary(sf_e, times=36, extend=TRUE)$surv, 100*summary(sf_c, times=36, extend=TRUE)$surv,
              100*summary(sf_e, times=60, extend=TRUE)$surv, 100*summary(sf_c, times=60, extend=TRUE)$surv,
              as.numeric(dr36["Est."]), as.numeric(dr36["lower .95"]), as.numeric(dr36["upper .95"]), as.numeric(dr36["p"]),
              as.numeric(dr60["Est."]), as.numeric(dr60["lower .95"]), as.numeric(dr60["upper .95"]), as.numeric(dr60["p"])))

  list(
    trial = trial_name, method = "Full_Pixel_Digitized_Guyot_IPDfromKM_OS",
    n_exp = sum(ipd$arm == 1), n_ctrl = sum(ipd$arm == 0),
    reconstructed_events = c(sum(ipd$status[ipd$arm == 1]), sum(ipd$status[ipd$arm == 0])),
    reconstructed_cox_hr = round(as.numeric(cox_fit$conf.int[1, 1]), 3),
    reconstructed_cox_ci = round(as.numeric(cox_fit$conf.int[1, c(3, 4)]), 3),
    s36_pct = round(c(100*summary(sf_e, times=36, extend=TRUE)$surv, 100*summary(sf_c, times=36, extend=TRUE)$surv), 1),
    s60_pct = round(c(100*summary(sf_e, times=60, extend=TRUE)$surv, 100*summary(sf_c, times=60, extend=TRUE)$surv), 1),
    rmst36_exp = round(as.numeric(rm36$RMST.arm1$rmst[c("Est.", "lower .95", "upper .95")]), 3),
    rmst36_ctrl = round(as.numeric(rm36$RMST.arm0$rmst[c("Est.", "lower .95", "upper .95")]), 3),
    delta_rmst36_mo = round(as.numeric(dr36["Est."]), 3),
    delta_rmst36_se = round(se36, 4),
    delta_rmst36_ci = round(as.numeric(dr36[c("lower .95", "upper .95")]), 3),
    delta_rmst36_p = signif(as.numeric(dr36["p"]), 4),
    rmst60_exp = round(as.numeric(rm60$RMST.arm1$rmst[c("Est.", "lower .95", "upper .95")]), 3),
    rmst60_ctrl = round(as.numeric(rm60$RMST.arm0$rmst[c("Est.", "lower .95", "upper .95")]), 3),
    delta_rmst60_mo = round(as.numeric(dr60["Est."]), 3),
    delta_rmst60_se = round(se60, 4),
    delta_rmst60_ci = round(as.numeric(dr60[c("lower .95", "upper .95")]), 3),
    delta_rmst60_p = signif(as.numeric(dr60["p"]), 4)
  )
}

cat("--- Running Reconstructed-IPD Perioperative EFS & OS RMST ---\n")
rmst_kn522_efs  <- reconstruct_efs_guyot(file.path(KM_DIR, "KEYNOTE522_EFS_pembro_coords.csv"), file.path(KM_DIR, "KEYNOTE522_EFS_placebo_coords.csv"), file.path(KM_DIR, "KEYNOTE522_EFS_nrisk.csv"), "pembro_nrisk", "placebo_nrisk", 123, 93, "KEYNOTE-522", also_tau60 = FALSE)
rmst_imp031_efs <- reconstruct_efs_guyot(file.path(KM_DIR, "IMpassion031_EFS_atezo_coords.csv"), file.path(KM_DIR, "IMpassion031_EFS_placebo_coords.csv"), file.path(KM_DIR, "IMpassion031_EFS_nrisk.csv"), "atezo_nrisk", "placebo_nrisk", 31, 41, "IMpassion031", also_tau60 = TRUE)

pool_efs_36 <- pool_two_trials(
  c(rmst_kn522_efs$delta_rmst36_mo, rmst_imp031_efs$delta_rmst36_mo),
  c(rmst_kn522_efs$delta_rmst36_se, rmst_imp031_efs$delta_rmst36_se),
  label = "2-RCT Perioperative EFS-RMST36m"
)
pool_efs_stress_d3 <- pool_two_trials(
  c(rmst_kn522_efs$stress_delta3_boot$est, rmst_imp031_efs$stress_delta3_boot$est),
  c(rmst_kn522_efs$stress_delta3_boot$se,  rmst_imp031_efs$stress_delta3_boot$se),
  label = "2-RCT Pooled Stress EFS-RMST36m (delta=3x)"
)
pool_efs_stress_d5 <- pool_two_trials(
  c(rmst_kn522_efs$stress_delta5_boot$est, rmst_imp031_efs$stress_delta5_boot$est),
  c(rmst_kn522_efs$stress_delta5_boot$se,  rmst_imp031_efs$stress_delta5_boot$se),
  label = "2-RCT Pooled Stress EFS-RMST36m (delta=5x)"
)

rmst_kn522_os  <- reconstruct_os_guyot(file.path(KM_DIR, "KEYNOTE522_OS_pembro_coords.csv"), file.path(KM_DIR, "KEYNOTE522_OS_placebo_coords.csv"), file.path(KM_DIR, "KEYNOTE522_OS_nrisk.csv"), "pembro_nrisk", "placebo_nrisk", 115, 85, "KEYNOTE-522", file.path(KM_DIR, "KEYNOTE-522_OS_guyot_ipd.csv"))
rmst_imp031_os <- reconstruct_os_guyot(file.path(KM_DIR, "IMpassion031_OS_atezo_coords.csv"), file.path(KM_DIR, "IMpassion031_OS_placebo_coords.csv"), file.path(KM_DIR, "IMpassion031_OS_nrisk.csv"), "atezo_nrisk", "placebo_nrisk", 16, 28, "IMpassion031", file.path(KM_DIR, "IMpassion031_OS_guyot_ipd.csv"))

pool_os_36 <- pool_two_trials(
  c(rmst_kn522_os$delta_rmst36_mo, rmst_imp031_os$delta_rmst36_mo),
  c(rmst_kn522_os$delta_rmst36_se, rmst_imp031_os$delta_rmst36_se),
  label = "2-RCT Perioperative OS-RMST36m"
)
pool_os_60 <- pool_two_trials(
  c(rmst_kn522_os$delta_rmst60_mo, rmst_imp031_os$delta_rmst60_mo),
  c(rmst_kn522_os$delta_rmst60_se, rmst_imp031_os$delta_rmst60_se),
  label = "2-RCT Perioperative OS-RMST60m"
)

cat(sprintf("  [POOL EFS 36m] FE=%+.3f (%.3f..%.3f, p=%.4g) | mKH_t1=(%.3f..%.3f)\n",
            pool_efs_36$fe_delta_mo, pool_efs_36$fe_ci95[1], pool_efs_36$fe_ci95[2], pool_efs_36$fe_p_value,
            pool_efs_36$mkh_t1_ci95[1], pool_efs_36$mkh_t1_ci95[2]))
cat(sprintf("  [POOL EFS d3 ] FE=%+.3f (%.3f..%.3f) | [POOL EFS d5] FE=%+.3f (%.3f..%.3f)\n",
            pool_efs_stress_d3$fe_delta_mo, pool_efs_stress_d3$fe_ci95[1], pool_efs_stress_d3$fe_ci95[2],
            pool_efs_stress_d5$fe_delta_mo, pool_efs_stress_d5$fe_ci95[1], pool_efs_stress_d5$fe_ci95[2]))
cat(sprintf("  [POOL OS  36m] FE=%+.3f (%.3f..%.3f, p=%.4g) | mKH_t1=(%.3f..%.3f)\n",
            pool_os_36$fe_delta_mo, pool_os_36$fe_ci95[1], pool_os_36$fe_ci95[2], pool_os_36$fe_p_value,
            pool_os_36$mkh_t1_ci95[1], pool_os_36$mkh_t1_ci95[2]))
cat(sprintf("  [POOL OS  60m] FE=%+.3f (%.3f..%.3f, p=%.4g) | mKH_t1=(%.3f..%.3f)\n",
            pool_os_60$fe_delta_mo, pool_os_60$fe_ci95[1], pool_os_60$fe_ci95[2], pool_os_60$fe_p_value,
            pool_os_60$mkh_t1_ci95[1], pool_os_60$mkh_t1_ci95[2]))

# Exploratory non-IPD GeparNuevo Weibull EFS-RMST (neoadjuvant-only; no adjuvant ICI)
gamma_emp <- mean(c(rmst_kn522_efs$weibull_shape_gamma, rmst_imp031_efs$weibull_shape_gamma))
weibull_rmst <- function(s36, g, tau=36.0) { lam <- (-log(s36))/(tau^g); integrate(function(t) exp(-lam*(t^g)), 0, tau)$value }
gep_s1 <- 0.856; gep_s0 <- 0.772
gep_rm1 <- weibull_rmst(gep_s1, gamma_emp); gep_rm0 <- weibull_rmst(gep_s0, gamma_emp)
gep_delta <- gep_rm1 - gep_rm0
shape_sweep <- lapply(c(0.6, 0.8, 1.0, round(gamma_emp, 3), 1.25, 1.5), function(g) {
  r1 <- weibull_rmst(gep_s1, g); r0 <- weibull_rmst(gep_s0, g)
  list(gamma = g, rmst_exp = round(r1, 3), rmst_ctrl = round(r0, 3), delta_rmst = round(r1 - r0, 3))
})
gep_stress <- lapply(c(0.5, 1.0, 1.5, 2.0, 3.0, 5.0), function(dv) {
  lam1 <- (-log(gep_s1))/(36^gamma_emp); tcs <- seq(6, 30, by = 2)
  sh <- mean(sapply(tcs, function(tc) integrate(function(u) { cs <- exp(-lam1*(u^gamma_emp - tc^gamma_emp)); (cs^dv) - cs }, tc, 36)$value))
  rm1_a <- gep_rm1 + 0.10 * sh
  list(delta = dv, assumed_early_cens_pct = 10, rmst_exp = round(rm1_a, 3), rmst_ctrl = round(gep_rm0, 3), delta_rmst = round(rm1_a - gep_rm0, 3))
})
rmst_gep <- list(
  trial = "GeparNuevo",
  role = "Exploratory_Non_IPD_Landmark_Sensitivity_Neoadjuvant_Only_No_Adjuvant_ICI",
  method = "Landmark_Constrained_Weibull_Analytical_RMST",
  n_exp = 88, n_ctrl = 86, published_s36_pct = c(85.6, 77.2),
  empirical_tnbc_weibull_gamma = round(gamma_emp, 3),
  rmst36_exp = round(gep_rm1, 3), rmst36_ctrl = round(gep_rm0, 3),
  delta_rmst36_mo = round(gep_delta, 3),
  shape_envelope_gamma_06_15 = c(round(shape_sweep[[length(shape_sweep)]]$delta_rmst, 3), round(shape_sweep[[1]]$delta_rmst, 3)),
  shape_sensitivity_bounds = shape_sweep,
  stress_delta_10pct_early_cens = gep_stress
)

# ------------------------------------------------------------------------------
# 6. SUBTYPE INTERACTIONS (EXPLICIT 4-SUBTYPE MODEL) & STRICT-18 DIAGNOSTICS
# ------------------------------------------------------------------------------
d_ht <- df[df$subtype %in% c("HER2+", "TNBC"), ]; d_ht$row_id <- seq_len(nrow(d_ht))
d_ht$is_tnbc <- as.integer(d_ht$subtype == "TNBC")
fit_ht <- rma.mv(yi = log_hr_efs, V = build_V_matrix(d_ht, "se_log_hr_efs"),
                 mods = ~ log_or_pcr * is_tnbc, random = ~ 1 | family_id / row_id, data = d_ht, method = "REML")
ct_ht <- coef_test(fit_ht, vcov = "CR2", cluster = d_ht$family_id)

d_4st <- df[df$subtype != "HR+/HER2-", ]; d_4st$row_id <- seq_len(nrow(d_4st))
d_4st$subtype <- factor(d_4st$subtype, levels = c("HER2+", "TNBC", "HER2-_Mixed", "AllComer_Mixed"))
fit_4st <- rma.mv(yi = log_hr_efs, V = build_V_matrix(d_4st, "se_log_hr_efs"),
                  mods = ~ log_or_pcr * subtype, random = ~ 1 | family_id / row_id, data = d_4st, method = "REML")
w_4st <- Wald_test(fit_4st, constraints = constrain_zero(6:8), vcov = "CR2", cluster = d_4st$family_id)

d_4st56 <- df_56[df_56$subtype != "HR+/HER2-", ]; d_4st56$row_id <- seq_len(nrow(d_4st56))
d_4st56$subtype <- factor(d_4st56$subtype, levels = c("HER2+", "TNBC", "HER2-_Mixed", "AllComer_Mixed"))
fit_4st56 <- rma.mv(yi = log_hr_efs, V = build_V_matrix(d_4st56, "se_log_hr_efs"),
                    mods = ~ log_or_pcr * subtype, random = ~ 1 | family_id / row_id, data = d_4st56, method = "REML")
w_4st56 <- Wald_test(fit_4st56, constraints = constrain_zero(6:8), vcov = "CR2", cluster = d_4st56$family_id)

subtype_interaction <- list(
  model_definition = "Joint 4-subtype interaction model excluding pure HR+/HER2- (k=2), testing 3 slope interaction contrasts (TNBC, HER2- Mixed, All-Comer Mixed vs Pure HER2+ reference) under a shared REML tau2; HER2+ vs TNBC pairwise model fits shared tau2 across k=34 contrasts (explaining why pooled-tau2 interaction beta=+0.129 differs slightly from stratified slope difference +0.082).",
  her2_vs_tnbc_beta = round(as.numeric(ct_ht$beta[4]), 4),
  her2_vs_tnbc_se_cr2 = round(as.numeric(ct_ht$SE[4]), 4),
  her2_vs_tnbc_df_satt = round(as.numeric(ct_ht$df_Satt[4]), 2),
  her2_vs_tnbc_p_cr2 = signif(as.numeric(ct_ht$p_Satt[4]), 4),
  her2_vs_tnbc_shared_tau2 = round(sum(fit_ht$sigma2), 5),
  omnibus_4subtype_F = round(as.numeric(w_4st$Fstat), 3),
  omnibus_4subtype_df_num = as.numeric(w_4st$df_num),
  omnibus_4subtype_df_denom = round(as.numeric(w_4st$df_denom), 2),
  omnibus_4subtype_p_htz = signif(as.numeric(w_4st$p_val), 4),
  coprimary56_omnibus_4subtype_F = round(as.numeric(w_4st56$Fstat), 3),
  coprimary56_omnibus_4subtype_p_htz = signif(as.numeric(w_4st56$p_val), 4)
)

# Strict-18 leverage, residual diagnostics, P-consistent Eribulin-FAC leverage, LOO CR2 models
s18_diag_df <- df[df$is_strict18 == 1, ]; s18_diag_df$row_id <- seq_len(nrow(s18_diag_df))
calc_hat <- function(d_sub) {
  fit_d <- rma.mv(yi = log_hr_efs, V = diag(d_sub$se_log_hr_efs^2),
                  mods = ~ log_or_pcr, random = ~ 1 | row_id, data = d_sub, method = "REML")
  w_d <- 1 / (d_sub$se_log_hr_efs^2 + sum(fit_d$sigma2))
  X_d <- cbind(1, d_sub$log_or_pcr)
  H_d <- sqrt(diag(w_d)) %*% X_d %*% solve(t(X_d) %*% diag(w_d) %*% X_d) %*% t(X_d) %*% sqrt(diag(w_d))
  h <- diag(H_d); names(h) <- d_sub$contrast_id
  r <- d_sub$log_hr_efs - (as.numeric(coef(fit_d)[1]) + as.numeric(coef(fit_d)[2]) * d_sub$log_or_pcr)
  names(r) <- d_sub$contrast_id
  list(hat = h, resid = r)
}
d18_orig <- calc_hat(s18_diag_df)
s18_pcons <- df_erib_pcons[df_erib_pcons$is_strict18 == 1, ]; s18_pcons$row_id <- seq_len(nrow(s18_pcons))
d18_pcons <- calc_hat(s18_pcons)

set.seed(20261226)
strict18_diagnostics <- list(
  arm_participants_n = sum(s18_diag_df$pcr_n1 + s18_diag_df$pcr_n0),
  allocated_effective_n = sum(s18_diag_df$n_eff),
  leverages = as.list(round(d18_orig$hat, 4)),
  residuals = as.list(round(d18_orig$resid, 4)),
  eribfac_pconsistent_se = round(erib_se_pcons, 4),
  eribfac_leverage_pconsistent = round(as.numeric(d18_pcons$hat["EribFAC"]), 4),
  loo_excl_eribfac = fit_rmamv_cr2(s18_diag_df[s18_diag_df$contrast_id != "EribFAC", ], label = "Strict-18 LOO excl. Eribulin-FAC (k=17)", n_boot = 1500),
  loo_excl_kristine = fit_rmamv_cr2(s18_diag_df[s18_diag_df$contrast_id != "KRISTINE", ], label = "Strict-18 LOO excl. KRISTINE (k=17)", n_boot = 1500),
  loo_excl_db11 = fit_rmamv_cr2(s18_diag_df[s18_diag_df$contrast_id != "DB11", ], label = "Strict-18 LOO excl. DESTINY-Breast11 (k=17)", n_boot = 1500),
  strict_19_incl_brightb = fit_rmamv_cr2(df[df$efs_se_source == "direct_ci" & df$efs_endpoint == "EFS" & df$pcr_def == "ypT0/is_ypN0", ],
                                         label = "Strict-19 incl. BrighTNess Arm B (k=19, 18 fam.)", n_boot = 1000)
)
cat(sprintf("Strict-18 LOO STEs (pointwise df): excl EribFAC=%s (p=%.4g), excl KRISTINE=%s (p=%.4g), P-cons SE=%s (h=%.3f, p=%.4g), N>=100=%s (p=%.4g)\n",
            ifelse(is.na(strict18_diagnostics$loo_excl_eribfac$ste_or), "NR", sprintf("%.2f", strict18_diagnostics$loo_excl_eribfac$ste_or)),
            strict18_diagnostics$loo_excl_eribfac$slope_p_cr2,
            ifelse(is.na(strict18_diagnostics$loo_excl_kristine$ste_or), "NR", sprintf("%.2f", strict18_diagnostics$loo_excl_kristine$ste_or)),
            strict18_diagnostics$loo_excl_kristine$slope_p_cr2,
            ifelse(is.na(res_models$sens_eribfac_pcons_strict18$ste_or), "NR", sprintf("%.2f", res_models$sens_eribfac_pcons_strict18$ste_or)),
            strict18_diagnostics$eribfac_leverage_pconsistent,
            res_models$sens_eribfac_pcons_strict18$slope_p_cr2,
            ifelse(is.na(res_models$sens_strict18_n_ge_100$ste_or), "NR", sprintf("%.2f", res_models$sens_strict18_n_ge_100$ste_or)),
            res_models$sens_strict18_n_ge_100$slope_p_cr2))

out_obj <- list(
  version = "1.0_published",
  generated_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  causal_purge_verified = list(banned_adjuvant_trials = banned, count_in_surrogacy_ledger = 0, count_in_ici_rmst = 0),
  corpus_integrity = list(
    k_contrasts_cataloged = nrow(df_all),
    k_contrasts_primary_efs = nrow(df),
    k_contrasts_coprimary_b59 = nrow(df_56),
    n_trial_families_locked55 = length(unique(df$family_id)),
    n_trial_families_coprimary56 = length(unique(df_56$family_id)),
    n_true_nct_families = n_true_nct,
    n_non_nct_families = n_non_nct,
    n_eff_primary_efs = round(sum(df$n_eff, na.rm = TRUE), 1),
    n_eff_coprimary_b59 = round(sum(df_56$n_eff, na.rm = TRUE), 1),
    strict18_core_n = sum(df$is_strict18),
    strict18_arm_participants_n = sum(s18_diag_df$pcr_n1 + s18_diag_df$pcr_n0),
    strict18_allocated_effective_n = round(sum(s18_diag_df$n_eff), 1),
    coprimary_strict19_arm_participants_n = sum(df_56$pcr_n1[df_56$is_strict18 == 1] + df_56$pcr_n0[df_56$is_strict18 == 1]),
    coprimary_strict19_allocated_effective_n = round(sum(df_56$n_eff[df_56$is_strict18 == 1]), 1),
    rcb_non_null_n = sum(!is.na(df_all$rcb01_exp_pct)),
    rcb_populated_trials = df_all$trial_id[!is.na(df_all$rcb01_exp_pct)],
    pure_hrpos_her2neg_descriptive_only = list(
      k_contrasts = 2, n_families = 2,
      n_eff_total = round(sum(df$n_eff[df$subtype == "HR+/HER2-"]), 1),
      trials = df$trial_id[df$subtype == "HR+/HER2-"]
    ),
    subtype_counts_locked55 = as.list(table(df$subtype)),
    subtype_counts_coprimary56 = as.list(table(df_56$subtype)),
    zero_assumed_event_se_verified = TRUE,
    shared_control_double_adjustment_removed = TRUE,
    b59_coprimary_inputs_verified = list(
      n_exp = 773, n_ctrl = 777, pcr_e1 = 489, pcr_e0 = 443,
      pcr_rate_exp_pct = round(100 * 489 / 773, 1),
      pcr_rate_ctrl_pct = round(100 * 443 / 777, 1),
      efs_hr = 0.800, efs_ci = c(0.621, 1.030), efs_p = 0.083,
      os_hr = 0.86, os_ci = c(0.62, 1.19), fu_months = 46.9,
      source = "PMC13668648 (Loibl et al., Nat Med 2026; PMID 42680950)"
    )
  ),
  rmamv_cr2_models = res_models,
  era_interaction_cr2 = era_interaction,
  subtype_interaction_cr2 = subtype_interaction,
  strict18_diagnostics_cr2 = strict18_diagnostics,
  loto_family_cv = loto_fam$summary,
  loto_family_cv_coprimary56 = loto_fam56$summary,
  ici_non_ici_reference_meta = ici_non_ici_reference_meta,
  ici_4rct_non_ici_residuals = ici4_residuals,
  ici_perioperative_rmst = list(
    efs_KEYNOTE522 = rmst_kn522_efs,
    efs_IMpassion031 = rmst_imp031_efs,
    efs_GeparNuevo_neoadj_only = rmst_gep,
    efs_2rct_pool_36m = pool_efs_36,
    efs_2rct_pool_stress_d3 = pool_efs_stress_d3,
    efs_2rct_pool_stress_d5 = pool_efs_stress_d5,
    os_KEYNOTE522 = rmst_kn522_os,
    os_IMpassion031 = rmst_imp031_os,
    os_2rct_pool_36m = pool_os_36,
    os_2rct_pool_60m = pool_os_60
  )
)

write_json(out_obj, file.path(RES_DIR, "rmamv_rmst_results.json"), pretty = TRUE, auto_unbox = TRUE)
cat("Saved 1.0 rmamv_rmst_results.json cleanly!\n")
