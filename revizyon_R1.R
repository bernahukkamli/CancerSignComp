# ==============================================================================
# revizyon_R1.R  —  SoftwareX SOFTX-D-26-01303, Reviewer 2 icin ek analizler
#
# Ne yapar (her imza x kohort cifti icin):
#   [Madde 3] Imza ve evre C-index'i AYNI hastalarda (skor+evre+sagkalim tam)
#             hesaplanir. dC icin iki SE verilir:
#               - eski  : sqrt(var1 + var2)  (kovaryans yok, eski kod)
#               - paired: survival::concordance() kovaryans matrisi
#             + hasta duzeyinde paired bootstrap (B tekrar), %95 CI.
#   [Madde 4] dC icin %95 CI ve dC'nin kendi p degeri; log-rank p ayri sutunda.
#   [Madde 1] Artimsal deger: Cox(TNM) vs Cox(TNM + imza) — C, dC, LR testi.
#   [Madde 2] Her kohortta evre: 4 kategori (I-IV) vs erken/gec C-index,
#             log-rank p, evre dagilimi.
#
# Yonler SABIT: yuksek imza skoru = yuksek risk, yuksek evre = yuksek risk.
# Eski koddaki max(C, 1-C) cevirmesi KULLANILMAZ (C < 0.5 ise oyle raporlanir).
#
# Kullanim (proje klasorunde, RStudio):
#   source("dev/revizyon_R1.R")
# Onbellek .rds dosyalari varsa veri indirilmez. Sure: ~10-20 dk (bootstrap).
# Ciktilar: revizyon_R1_karsilastirma.csv, revizyon_R1_artimsal.csv,
#           revizyon_R1_evre.csv, revizyon_R1_log.txt
# ==============================================================================

B_BOOT <- 1000          # bootstrap tekrar sayisi
SEED   <- 20261121
KAPSAMA_ESIGI <- 0.80

suppressPackageStartupMessages(library(survival))

# ------------------------------------------------------------------------------
# 1) Yardimci fonksiyonlar
# ------------------------------------------------------------------------------

# Sabit yonlu C-index: x buyudukce risk artar
c_fixed <- function(t, e, x) {
  concordance(Surv(t, e) ~ x, reverse = TRUE)$concordance
}

# Iki ongorucunun ayni hastalarda paired C-index karsilastirmasi
paired_c <- function(t, e, score, stage) {
  d  <- data.frame(t = t, e = e, score = score, stage = stage)
  f1 <- coxph(Surv(t, e) ~ score, data = d, init = 1,
              control = coxph.control(iter.max = 0))
  f2 <- coxph(Surv(t, e) ~ stage, data = d, init = 1,
              control = coxph.control(iter.max = 0))
  cc <- concordance(f1, f2)
  v  <- cc$var
  dC <- unname(cc$concordance[1] - cc$concordance[2])
  se_paired <- sqrt(v[1, 1] + v[2, 2] - 2 * v[1, 2])
  se_old    <- sqrt(v[1, 1] + v[2, 2])
  list(c_sig = unname(cc$concordance[1]), c_stage = unname(cc$concordance[2]),
       se_sig = sqrt(v[1, 1]), se_stage = sqrt(v[2, 2]),
       cov = v[1, 2], dC = dC,
       se_paired = se_paired, p_paired = 2 * pnorm(-abs(dC / se_paired)),
       se_old = se_old,       p_old    = 2 * pnorm(-abs(dC / se_old)))
}

# Hasta duzeyinde paired bootstrap: ayni yeniden ornek iki C'de de kullanilir
boot_dC <- function(t, e, score, stage, B) {
  n <- length(t)
  out <- numeric(B)
  for (b in seq_len(B)) {
    i <- sample.int(n, n, replace = TRUE)
    out[b] <- tryCatch(
      c_fixed(t[i], e[i], score[i]) - c_fixed(t[i], e[i], stage[i]),
      error = function(err) NA_real_)
  }
  out <- out[!is.na(out)]
  list(se = sd(out),
       lo = unname(quantile(out, 0.025)),
       hi = unname(quantile(out, 0.975)),
       p  = min(1, 2 * min(mean(out <= 0), mean(out >= 0))),
       B  = length(out))
}

# Artimsal deger: TNM-only vs TNM + imza (ayni hastalar, evre faktor olarak)
incremental <- function(t, e, score, stage) {
  d <- data.frame(t = t, e = e, score = score,
                  stage_f = factor(stage, levels = sort(unique(stage))))
  fA <- coxph(Surv(t, e) ~ stage_f,         data = d)
  fB <- coxph(Surv(t, e) ~ stage_f + score, data = d)
  cc <- concordance(fB, fA)
  v  <- cc$var
  dC <- unname(cc$concordance[1] - cc$concordance[2])
  se <- sqrt(v[1, 1] + v[2, 2] - 2 * v[1, 2])
  lr <- anova(fA, fB)
  list(c_tnm = unname(cc$concordance[2]), c_tnm_sig = unname(cc$concordance[1]),
       dC = dC, lo = dC - 1.96 * se, hi = dC + 1.96 * se,
       lr_chisq = lr$Chisq[2], lr_p = lr$`Pr(>|Chi|)`[2],
       hr_sig = unname(exp(coef(fB)["score"])),
       p_sig_adj = unname(summary(fB)$coefficients["score", "Pr(>|z|)"]))
}

# Evre analizi: 4 kategori vs erken/gec
stage_report <- function(t, e, stage) {
  early_late <- ifelse(stage <= 2, 1, 2)
  tab <- table(factor(stage, levels = 1:4))
  lr4 <- survdiff(Surv(t, e) ~ stage)
  lr2 <- survdiff(Surv(t, e) ~ early_late)
  data.frame(
    n = length(t), events = sum(e),
    n_I = tab[["1"]], n_II = tab[["2"]], n_III = tab[["3"]], n_IV = tab[["4"]],
    C_4cat      = c_fixed(t, e, stage),
    C_earlylate = c_fixed(t, e, early_late),
    logrank_p_4cat      = 1 - pchisq(lr4$chisq, length(lr4$n) - 1),
    logrank_p_earlylate = 1 - pchisq(lr2$chisq, 1))
}

# Tek imza x kohort analizi
analyze_pair <- function(sig_name, sig_obj, cohort, B) {
  scored <- score_signature(sig_obj, cohort$expr, method = "weighted_sum",
                            cutoff = "median")
  sc <- scored$risk_scores

  # Hastalari isimle eslestir (isim yoksa sira esit kabul edilir)
  if (!is.null(cohort$ids)) {
    m <- match(cohort$ids, names(sc))
    if (anyNA(m)) stop(cohort$name, ": skor ve klinik veri isimleri eslesmiyor")
    sc <- sc[m]
  } else if (length(sc) != length(cohort$time)) {
    stop(cohort$name, ": skor ve klinik veri uzunlugu farkli")
  }

  ok <- !is.na(sc) & !is.na(cohort$time) & cohort$time > 0 &
        !is.na(cohort$event) & cohort$stage %in% 1:4
  t <- cohort$time[ok]; e <- cohort$event[ok]
  x <- unname(sc[ok]);  s <- cohort$stage[ok]

  grp <- factor(ifelse(x > median(x), "High", "Low"))
  lr  <- survdiff(Surv(t, e) ~ grp)

  pc <- paired_c(t, e, x, s)
  bt <- boot_dC(t, e, x, s, B)
  inc <- incremental(t, e, x, s)

  list(
    main = data.frame(
      Cancer = cohort$cancer, Signature = sig_name, Cohort = cohort$name,
      N_total = sum(!is.na(cohort$time)), N_used = length(t), Events = sum(e),
      C_sig = pc$c_sig, SE_sig = pc$se_sig,
      C_TNM = pc$c_stage, SE_TNM = pc$se_stage,
      Cov = pc$cov, Corr = pc$cov / (pc$se_sig * pc$se_stage),
      dC = pc$dC,
      SE_old_unpaired = pc$se_old, p_old_unpaired = pc$p_old,
      SE_paired = pc$se_paired,
      CI_paired_lo = pc$dC - 1.96 * pc$se_paired,
      CI_paired_hi = pc$dC + 1.96 * pc$se_paired,
      p_paired = pc$p_paired,
      SE_boot = bt$se, CI_boot_lo = bt$lo, CI_boot_hi = bt$hi,
      p_boot = bt$p, B_ok = bt$B,
      logrank_p_sig = 1 - pchisq(lr$chisq, 1),
      C_sig_old_flipped = max(c_fixed(t, e, x), 1 - c_fixed(t, e, x)),
      stringsAsFactors = FALSE),
    inc = data.frame(
      Cancer = cohort$cancer, Signature = sig_name, Cohort = cohort$name,
      N_used = length(t),
      C_TNM_model = inc$c_tnm, C_TNM_plus_sig = inc$c_tnm_sig,
      dC_incremental = inc$dC, CI_lo = inc$lo, CI_hi = inc$hi,
      LR_chisq = inc$lr_chisq, LR_p = inc$lr_p,
      HR_sig_adj_TNM = inc$hr_sig, p_sig_adj_TNM = inc$p_sig_adj,
      stringsAsFactors = FALSE))
}

run_all <- function(cohorts, signatures, sig_names, B) {
  main <- list(); inc <- list(); st <- list()
  for (ch in cohorts) {
    st[[ch$name]] <- cbind(Cancer = ch$cancer, Cohort = ch$name,
                           stage_report(ch$time[!is.na(ch$time) & ch$stage %in% 1:4],
                                        ch$event[!is.na(ch$time) & ch$stage %in% 1:4],
                                        ch$stage[!is.na(ch$time) & ch$stage %in% 1:4]))
    for (nm in sig_names) {
      s <- signatures[[nm]]
      if (s$cancer != ch$cancer) next
      cov_ok <- mean(s$genes %in% rownames(ch$expr)) >= KAPSAMA_ESIGI
      if (!cov_ok) { cat("ATLANDI (kapsama):", nm, ch$name, "\n"); next }
      sig <- load_signature(genes = s$genes, name = nm, cancer_type = s$cancer,
                            weights = setNames(s$beta, s$genes))
      cat(sprintf("  %-16s %-10s ...", nm, ch$name))
      r <- suppressWarnings(analyze_pair(nm, sig, ch, B))
      cat(sprintf(" dC = %+.4f  [%+.4f, %+.4f]\n",
                  r$main$dC, r$main$CI_boot_lo, r$main$CI_boot_hi))
      main[[length(main) + 1]] <- r$main
      inc[[length(inc) + 1]]   <- r$inc
    }
  }
  list(main = do.call(rbind, main), inc = do.call(rbind, inc),
       stage = do.call(rbind, st))
}

# ------------------------------------------------------------------------------
# 2) Veri yukleme (mevcut betikler; onbellek varsa indirme yapmaz)
#    TEST_MODU tanimliysa bu bolum atlanir.
# ------------------------------------------------------------------------------
if (!exists("TEST_MODU")) {

  sessiz <- function(f) { cat("  ->", f, "\n"); source(f) }
  cat("Veriler yukleniyor (mevcut dev/ betikleri)...\n")
  sessiz("dev/load_tcga_coad.R"); sessiz("dev/load_GSE17536.R"); sessiz("dev/run_coad.R")
  sessiz("dev/load_tcga_paad.R"); sessiz("dev/load_GSE62452.R"); sessiz("dev/run_paad.R")
  sessiz("dev/load_tcga_luad.R"); sessiz("dev/load_GSE72094.R"); sessiz("dev/run_luad.R")
  # run_* betikleri devtools::load_all() ve R/03_signatures.R'yi zaten yukler;
  # TCGA tekrar-hasta temizligi de run_* icinde yapilir.

  kohort <- function(cancer, name, expr, cl) {
    list(cancer = cancer, name = name, expr = expr,
         time = cl$os_time, event = cl$os_event,
         stage = as.integer(cl$stage_num), ids = NULL)
  }
  cohorts <- list(
    kohort("COAD", "TCGA-COAD", expr_tcga_coad, clin_df),
    kohort("COAD", "GSE17536",  expr_mat2,      pdata_c),
    kohort("PAAD", "TCGA-PAAD", expr_tcga_paad, clin_paad),
    kohort("PAAD", "GSE62452",  expr_gse62452,  pdata_p),
    kohort("LUAD", "TCGA-LUAD", expr_tcga_luad, clin_luad),
    kohort("LUAD", "GSE72094",  expr_luad_geo,  pdata_l)
  )

  sig_names <- setdiff(names(signatures), EXCLUDED_SIGNATURES)

  set.seed(SEED)
  sink("revizyon_R1_log.txt", split = TRUE)
  cat("Analiz:", format(Sys.time()), " B =", B_BOOT, "\n\n")
  res <- run_all(cohorts, signatures, sig_names, B_BOOT)

  write.csv(res$main,  "revizyon_R1_karsilastirma.csv", row.names = FALSE)
  write.csv(res$inc,   "revizyon_R1_artimsal.csv",      row.names = FALSE)
  write.csv(res$stage, "revizyon_R1_evre.csv",          row.names = FALSE)

  cat("\n=== Ozet: Xie 2019 / GSE72094 (Madde 4) ===\n")
  print(t(res$main[res$main$Signature == "Xie_2019" &
                   res$main$Cohort == "GSE72094", ]))
  cat("\n=== Evre (Madde 2) ===\n"); print(res$stage, row.names = FALSE)
  cat("\nBitti. Ciktilar: revizyon_R1_*.csv ve revizyon_R1_log.txt\n")
  sink()
}
