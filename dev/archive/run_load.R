# LUAD kosumu - imzalar x kohortlar
# Girdi: R/03_signatures.R, dev/load_tcga_luad.R, dev/load_GSE68465.R
# Cikti: results_luad_v10.RData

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

luad_sigs <- names(signatures)[sapply(signatures, function(s) s$cancer == "LUAD")]
if (exists("EXCLUDED_SIGNATURES")) {
  luad_sigs <- setdiff(luad_sigs, EXCLUDED_SIGNATURES)
}
cat("LUAD imzalari:", paste(luad_sigs, collapse = ", "), "\n\n")

# Gen kapsamasi
for (nm in luad_sigs) {
  g <- signatures[[nm]]$genes
  cat(sprintf("%-16s TCGA: %d/%d  |  GEO: %d/%d\n", nm,
      sum(g %in% rownames(expr_tcga_luad)), length(g),
      sum(g %in% rownames(expr_luad_geo)), length(g)))
  eksik <- setdiff(g, intersect(rownames(expr_tcga_luad), rownames(expr_luad_geo)))
  if (length(eksik)) cat("    eksik:", paste(eksik, collapse = ", "), "\n")
}
cat("\n")

rows <- list()
tnm_done <- FALSE

for (nm in luad_sigs) {
  s   <- signatures[[nm]]
  sig <- as_sig(s, nm)
  mth <- method_map(s$method)

  scored <- score_signature(sig, expr_tcga_luad, method = mth, cutoff = "median")
  cmp <- compare_to_staging(
    scored     = scored,
    surv_time  = clin_luad$os_time,
    surv_event = clin_luad$os_event,
    stage      = clin_luad$stage_num
  )

  if (!tnm_done) {
    rows[[length(rows) + 1]] <- data.frame(
      Kanser = "LUAD", Imza = "TNM_Staging", Cohort = "TCGA-LUAD",
      N = cmp$n_patients_staged, C_index = cmp$stage_c_index,
      TNM_C = NA_real_, vs_TNM = 0, logrank_p = cmp$stage_logrank_p,
      stringsAsFactors = FALSE)
    tnm_done <- TRUE
  }

  rows[[length(rows) + 1]] <- data.frame(
    Kanser = "LUAD", Imza = nm, Cohort = "TCGA-LUAD",
    N = cmp$n_patients_total, C_index = cmp$sig_c_index,
    TNM_C = cmp$stage_c_index, vs_TNM = cmp$c_index_diff,
    logrank_p = cmp$sig_logrank_p, stringsAsFactors = FALSE)

  val <- validate_external(
    signature   = sig,
    expr_matrix = expr_luad_geo,
    surv_time   = pdata_l$os_time,
    surv_event  = pdata_l$os_event,
    stage       = pdata_l$stage_num,
    cohort_name = LUAD_GEO_ADI
  )

  rows[[length(rows) + 1]] <- data.frame(
    Kanser = "LUAD", Imza = nm, Cohort = LUAD_GEO_ADI,
    N = val$n_patients, C_index = val$c_index,
    TNM_C = val$tnm_cindex, vs_TNM = val$delta_c,
    logrank_p = val$logrank_p, stringsAsFactors = FALSE)
}

results_luad_v10 <- do.call(rbind, rows)
save(results_luad_v10, file = "results_luad_v10.RData")

print(results_luad_v10)
cat("\nKosum bitti. Satir sayisi:", nrow(results_luad_v10), "\n")
