# Ek tablolar - tek xlsx (revizyon v0.3.0)
# Girdi: revizyon_R2_tablo.csv, revizyon_R2_evre.csv (dev/revizyon_R2.R),
#        kapsama_coad/paad/luad.RData (dev/run_*.R)
# Cikti: CancerSignComp_Supplementary.xlsx
#
# Sayfalar:
#   S1-S3  Kanser turu basina sonuclar: C-index'ler, (i) difference in
#          discrimination (Delta C, paired SE, 95% CI, p, bootstrap CI),
#          (ii) incremental value (TNM vs TNM + imza; LR p; iyimserlik duzeltmeli)
#   S4     Evre dagilimi ve evre C-index'i (4 kategori vs erken/gec)
#   S5-S7  Gen kapsamasi

library(openxlsx)

for (f in c("revizyon_R2_tablo.csv", "revizyon_R2_evre.csv",
            "kapsama_coad.RData", "kapsama_paad.RData", "kapsama_luad.RData")) {
  if (!file.exists(f)) stop("Bulunamadi: ", f, " - once dev/revizyon_R2.R calistirin.")
}
tab  <- read.csv("revizyon_R2_tablo.csv", stringsAsFactors = FALSE)
evre <- read.csv("revizyon_R2_evre.csv",  stringsAsFactors = FALSE)
for (f in c("kapsama_coad.RData", "kapsama_paad.RData", "kapsama_luad.RData")) load(f)

sonuc <- function(kanser) {
  d <- tab[tab$Cancer == kanser, ]
  data.frame(
    Cancer                 = d$Cancer,
    Signature              = gsub("_", " ", d$Signature),
    Cohort                 = d$Cohort,
    N                      = d$N,
    Events                 = d$Events,
    C_signature            = d$C_sig,
    C_TNM                  = d$C_TNM,
    logrank_p_signature    = d$logrank_p_sig,
    delta_C                = d$dC,
    delta_C_SE_paired      = d$dC_SE,
    delta_C_95CI_lower     = d$dC_CI_lo,
    delta_C_95CI_upper     = d$dC_CI_hi,
    delta_C_p_paired       = d$dC_p,
    delta_C_boot_95CI_lower = d$dC_boot_lo,
    delta_C_boot_95CI_upper = d$dC_boot_hi,
    C_TNM_model            = d$C_TNM_model,
    C_TNM_plus_signature   = d$C_TNM_sig_model,
    incremental_delta_C    = d$inc_dC,
    incremental_95CI_lower = d$inc_CI_lo,
    incremental_95CI_upper = d$inc_CI_hi,
    incremental_LR_p       = d$inc_LR_p,
    HR_signature_adj_TNM   = d$inc_HR_sig,
    incremental_delta_C_optimism_corrected = d$inc_dC_corrected,
    stringsAsFactors = FALSE)
}

evre_s <- data.frame(
  Cancer = evre$Cancer, Cohort = evre$Cohort, N = evre$N, Events = evre$Events,
  Stage_I = evre$n_I, Stage_II = evre$n_II, Stage_III = evre$n_III, Stage_IV = evre$n_IV,
  C_TNM_four_categories = evre$C_TNM_4cat,
  C_TNM_early_vs_late   = evre$C_TNM_earlylate,
  stringsAsFactors = FALSE)

kap <- function(d) {
  names(d) <- c("Signature", "Cohort", "Found", "Total", "Coverage", "Missing")
  d$Signature <- gsub("_", " ", d$Signature)
  d
}

yuvarla <- function(d) {
  for (nm in names(d)) {
    if (!is.numeric(d[[nm]]) || all(d[[nm]] == round(d[[nm]]), na.rm = TRUE)) next
    d[[nm]] <- if (grepl("_p", nm)) signif(d[[nm]], 3) else round(d[[nm]], 4)
  }
  d
}

sayfalar <- list(
  "S1_COAD_results"  = yuvarla(sonuc("COAD")),
  "S2_LUAD_results"  = yuvarla(sonuc("LUAD")),
  "S3_PAAD_results"  = yuvarla(sonuc("PAAD")),
  "S4_Stage"         = yuvarla(evre_s),
  "S5_COAD_coverage" = yuvarla(kap(kapsama_coad)),
  "S6_LUAD_coverage" = yuvarla(kap(kapsama_luad)),
  "S7_PAAD_coverage" = yuvarla(kap(kapsama_paad))
)

notlar <- data.frame(Note = c(
  "CancerSignComp v0.3.0. All quantities for a signature-cohort pair are computed in the same patients (complete score, stage I-IV and survival).",
  "C-indices use fixed directions (higher score / higher stage = higher risk) and are not reflected to max(C, 1 - C); values < 0.5 indicate ranking opposite to the expected direction.",
  "C_TNM uses the ordinal four-category stage. Signature scores: weighted sum of published Cox coefficients.",
  "delta_C = C_signature - C_TNM (difference in discrimination). SE_paired = sqrt(Var1 + Var2 - 2 Cov) from survival::concordance(); Wald 95% CI and p.",
  "Bootstrap CI: 1,000 patient-level paired resamples (percentile).",
  "Incremental value: Cox(stage as factor) vs Cox(stage + signature score); LR = likelihood-ratio test; optimism correction by Harrell's bootstrap (500 resamples; resamples lacking a stage category discarded).",
  "logrank_p_signature: log-rank test of the signature median split (high vs low risk); it does not test delta_C."
))

wb  <- createWorkbook()
bas <- createStyle(textDecoration = "bold", fgFill = "#EDEDED", border = "bottom")
addWorksheet(wb, "Notes")
writeData(wb, "Notes", notlar, headerStyle = bas)
setColWidths(wb, "Notes", cols = 1, widths = 140)
for (nm in names(sayfalar)) {
  addWorksheet(wb, nm)
  writeData(wb, nm, sayfalar[[nm]], headerStyle = bas)
  freezePane(wb, nm, firstRow = TRUE)
  setColWidths(wb, nm, cols = seq_len(ncol(sayfalar[[nm]])), widths = "auto")
}
saveWorkbook(wb, "CancerSignComp_Supplementary.xlsx", overwrite = TRUE)

cat("CancerSignComp_Supplementary.xlsx yazildi -", length(sayfalar) + 1, "sayfa\n")
for (nm in names(sayfalar)) cat(" ", nm, ":", nrow(sayfalar[[nm]]), "satir\n")
