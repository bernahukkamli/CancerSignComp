# PAAD kosumu - imzalar x kohortlar
# Girdi: R/03_signatures.R, dev/load_tcga_paad.R, dev/load_GSE62452.R
# Cikti: results_paad_v10.RData, kapsama_paad.RData
#
# KURAL 1: bir imza-kohort cifti ancak genlerin >= %80'i matriste varsa raporlanir.
# KURAL 2: TCGA'da ayni hastadan gelen tekrar ornekler cikarilir (ilki tutulur).
# Her iki kural da uc kanser turunde ayni sekilde uygulanir (makale Bolum 3).

KAPSAMA_ESIGI <- 0.80

devtools::load_all(".")
source("R/03_signatures.R")

method_map <- function(m) {
  switch(m,
    weighted_cox = "weighted_sum",
    z_sum        = "weighted_sum",
    weighted_sum = "weighted_sum",
    stop("bilinmeyen method etiketi: ", m))
}

as_sig <- function(s, nm) {
  load_signature(
    genes       = s$genes,
    name        = nm,
    cancer_type = s$cancer,
    weights     = setNames(s$beta, s$genes),
    source      = if (is.null(s$citation)) "" else s$citation
  )
}

# --- KURAL 2: tekrarlayan hasta ---
hasta <- substr(colnames(expr_tcga_paad), 1, 12)
if (any(duplicated(hasta))) {
  cat(sum(duplicated(hasta)), "tekrarlayan hasta ornegi cikarildi.\n")
  ilk <- !duplicated(hasta)
  expr_tcga_paad <- expr_tcga_paad[, ilk]
  clin_paad <- clin_paad[ilk, ]
}
cat("TCGA-PAAD n =", ncol(expr_tcga_paad), "  |  GSE62452 n =", ncol(expr_gse62452), "\n\n")

sigs <- names(signatures)[sapply(signatures, function(s) s$cancer == "PAAD")]
if (exists("EXCLUDED_SIGNATURES")) sigs <- setdiff(sigs, EXCLUDED_SIGNATURES)
cat("PAAD imzalari:", paste(sigs, collapse = ", "), "\n\n")

# --- KURAL 1: kapsama tablosu ---
kap_rows <- list()
for (nm in sigs) {
  g <- signatures[[nm]]$genes
  for (kh in c("TCGA-PAAD", "GSE62452")) {
    mat <- if (kh == "TCGA-PAAD") expr_tcga_paad else expr_gse62452
    bulunan <- sum(g %in% rownames(mat))
    kap_rows[[length(kap_rows) + 1]] <- data.frame(
      Imza = nm, Cohort = kh, Bulunan = bulunan, Toplam = length(g),
      Kapsama = bulunan / length(g),
      Eksik = paste(setdiff(g, rownames(mat)), collapse = ", "),
      stringsAsFactors = FALSE)
  }
}
kapsama_paad <- do.call(rbind, kap_rows)
cat("--- Gen kapsamasi ---\n")
print(kapsama_paad, row.names = FALSE)

yeterli <- function(nm, kh) {
  v <- kapsama_paad$Kapsama[kapsama_paad$Imza == nm & kapsama_paad$Cohort == kh]
  length(v) == 1 && v >= KAPSAMA_ESIGI
}
cat("\nEsik:", KAPSAMA_ESIGI, "- altinda kalan cift raporlanmaz.\n\n")

rows <- list()
tnm_done <- FALSE

for (nm in sigs) {
  s   <- signatures[[nm]]
  sig <- as_sig(s, nm)
  mth <- method_map(s$method)

  if (yeterli(nm, "TCGA-PAAD")) {
    scored <- score_signature(sig, expr_tcga_paad, method = mth, cutoff = "median")
    cmp <- compare_to_staging(
      scored     = scored,
      surv_time  = clin_paad$os_time,
      surv_event = clin_paad$os_event,
      stage      = clin_paad$stage_num
    )

    if (!tnm_done) {
      rows[[length(rows) + 1]] <- data.frame(
        Kanser = "PAAD", Imza = "TNM_Staging", Cohort = "TCGA-PAAD",
        N = cmp$n_patients_staged, C_index = cmp$stage_c_index,
        TNM_C = NA_real_, vs_TNM = 0, logrank_p = cmp$stage_logrank_p,
        stringsAsFactors = FALSE)
      tnm_done <- TRUE
    }

    rows[[length(rows) + 1]] <- data.frame(
      Kanser = "PAAD", Imza = nm, Cohort = "TCGA-PAAD",
      N = cmp$n_patients_total, C_index = cmp$sig_c_index,
      TNM_C = cmp$stage_c_index, vs_TNM = cmp$c_index_diff,
      logrank_p = cmp$sig_logrank_p, stringsAsFactors = FALSE)
  } else {
    cat("ATLANDI (kapsama):", nm, "TCGA-PAAD\n")
  }

  if (yeterli(nm, "GSE62452")) {
    val <- validate_external(
      signature   = sig,
      expr_matrix = expr_gse62452,
      surv_time   = pdata_p$os_time,
      surv_event  = pdata_p$os_event,
      stage       = pdata_p$stage_num,
      cohort_name = "GSE62452"
    )

    rows[[length(rows) + 1]] <- data.frame(
      Kanser = "PAAD", Imza = nm, Cohort = "GSE62452",
      N = val$n_patients, C_index = val$c_index,
      TNM_C = val$tnm_cindex, vs_TNM = val$delta_c,
      logrank_p = val$logrank_p, stringsAsFactors = FALSE)
  } else {
    cat("ATLANDI (kapsama):", nm, "GSE62452\n")
  }
}

results_paad_v10 <- do.call(rbind, rows)
save(results_paad_v10, file = "results_paad_v10.RData")
save(kapsama_paad,     file = "kapsama_paad.RData")

cat("\n")
print(results_paad_v10, row.names = FALSE)
cat("\nKosum bitti. Satir sayisi:", nrow(results_paad_v10), "\n")
