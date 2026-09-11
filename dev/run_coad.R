# COAD kosumu - imzalar x kohortlar
# Girdi: R/03_signatures.R, dev/load_tcga_coad.R, dev/load_GSE17536.R
# Cikti: results_coad_v10.RData, kapsama_coad.RData
#
# KURAL 1: bir imza-kohort cifti ancak genlerin >= %80'i matriste varsa raporlanir.
# KURAL 2: TCGA'da ayni hastadan gelen tekrar ornekler cikarilir (ilki tutulur).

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
hasta <- substr(colnames(expr_tcga_coad), 1, 12)
if (any(duplicated(hasta))) {
  cat(sum(duplicated(hasta)), "tekrarlayan hasta ornegi cikarildi.\n")
  ilk <- !duplicated(hasta)
  expr_tcga_coad <- expr_tcga_coad[, ilk]
  clin_df <- clin_df[ilk, ]
}
cat("TCGA-COAD n =", ncol(expr_tcga_coad), "  |  GSE17536 n =", ncol(expr_mat2), "\n\n")

sigs <- names(signatures)[sapply(signatures, function(s) s$cancer == "COAD")]
if (exists("EXCLUDED_SIGNATURES")) sigs <- setdiff(sigs, EXCLUDED_SIGNATURES)
cat("COAD imzalari:", paste(sigs, collapse = ", "), "\n\n")

# --- KURAL 1: kapsama tablosu ---
kap_rows <- list()
for (nm in sigs) {
  g <- signatures[[nm]]$genes
  for (kh in c("TCGA-COAD", "GSE17536")) {
    mat <- if (kh == "TCGA-COAD") expr_tcga_coad else expr_mat2
    bulunan <- sum(g %in% rownames(mat))
    kap_rows[[length(kap_rows) + 1]] <- data.frame(
      Imza = nm, Cohort = kh, Bulunan = bulunan, Toplam = length(g),
      Kapsama = bulunan / length(g),
      Eksik = paste(setdiff(g, rownames(mat)), collapse = ", "),
      stringsAsFactors = FALSE)
  }
}
kapsama_coad <- do.call(rbind, kap_rows)
cat("--- Gen kapsamasi ---\n")
print(kapsama_coad, row.names = FALSE)

yeterli <- function(nm, kh) {
  v <- kapsama_coad$Kapsama[kapsama_coad$Imza == nm & kapsama_coad$Cohort == kh]
  length(v) == 1 && v >= KAPSAMA_ESIGI
}
cat("\nEsik:", KAPSAMA_ESIGI, "- altinda kalan cift raporlanmaz.\n\n")

rows <- list()
tnm_done <- FALSE

for (nm in sigs) {
  s   <- signatures[[nm]]
  sig <- as_sig(s, nm)
  mth <- method_map(s$method)

  if (yeterli(nm, "TCGA-COAD")) {
    scored <- score_signature(sig, expr_tcga_coad, method = mth, cutoff = "median")
    cmp <- compare_to_staging(
      scored     = scored,
      surv_time  = clin_df$os_time,
      surv_event = clin_df$os_event,
      stage      = clin_df$stage_num
    )

    if (!tnm_done) {
      rows[[length(rows) + 1]] <- data.frame(
        Kanser = "COAD", Imza = "TNM_Staging", Cohort = "TCGA-COAD",
        N = cmp$n_patients_staged, C_index = cmp$stage_c_index,
        TNM_C = NA_real_, vs_TNM = 0, logrank_p = cmp$stage_logrank_p,
        stringsAsFactors = FALSE)
      tnm_done <- TRUE
    }

    rows[[length(rows) + 1]] <- data.frame(
      Kanser = "COAD", Imza = nm, Cohort = "TCGA-COAD",
      N = cmp$n_patients_total, C_index = cmp$sig_c_index,
      TNM_C = cmp$stage_c_index, vs_TNM = cmp$c_index_diff,
      logrank_p = cmp$sig_logrank_p, stringsAsFactors = FALSE)
  } else {
    cat("ATLANDI (kapsama):", nm, "TCGA-COAD\n")
  }

  if (yeterli(nm, "GSE17536")) {
    val <- validate_external(
      signature   = sig,
      expr_matrix = expr_mat2,
      surv_time   = pdata_c$os_time,
      surv_event  = pdata_c$os_event,
      stage       = pdata_c$stage_num,
      cohort_name = "GSE17536"
    )

    rows[[length(rows) + 1]] <- data.frame(
      Kanser = "COAD", Imza = nm, Cohort = "GSE17536",
      N = val$n_patients, C_index = val$c_index,
      TNM_C = val$tnm_cindex, vs_TNM = val$delta_c,
      logrank_p = val$logrank_p, stringsAsFactors = FALSE)
  } else {
    cat("ATLANDI (kapsama):", nm, "GSE17536\n")
  }
}

results_coad_v10 <- do.call(rbind, rows)
save(results_coad_v10, file = "results_coad_v10.RData")
save(kapsama_coad,     file = "kapsama_coad.RData")

cat("\n")
print(results_coad_v10, row.names = FALSE)
cat("\nKosum bitti. Satir sayisi:", nrow(results_coad_v10), "\n")
