# Ek tablolar - tek xlsx, alti sayfa
# Girdi: results_*_v10.RData, kapsama_*.RData
# Cikti: CancerSignComp_Supplementary.xlsx

library(openxlsx)

dosyalar <- c("results_coad_v10.RData", "results_paad_v10.RData", "results_luad_v10.RData",
              "kapsama_coad.RData", "kapsama_paad.RData", "kapsama_luad.RData")
for (f in dosyalar) {
  if (!file.exists(f)) stop("Bulunamadi: ", f, " - ilgili kosum betigini calistirin.")
  load(f)
}

duzelt <- function(d) {
  names(d)[names(d) == "Kanser"]    <- "Cancer"
  names(d)[names(d) == "Imza"]      <- "Signature"
  names(d)[names(d) == "vs_TNM"]    <- "delta_C"
  names(d)[names(d) == "logrank_p"] <- "logrank_p"
  d$Signature <- gsub("_", " ", d$Signature)
  num <- sapply(d, is.numeric)
  d[num] <- lapply(d[num], function(v) round(v, 4))
  d
}

kap <- function(d) {
  names(d) <- c("Signature", "Cohort", "Found", "Total", "Coverage", "Missing")
  d$Signature <- gsub("_", " ", d$Signature)
  d$Coverage  <- round(d$Coverage, 3)
  d
}

sayfalar <- list(
  "S1_COAD_results" = duzelt(results_coad_v10),
  "S2_LUAD_results" = duzelt(results_luad_v10),
  "S3_PAAD_results" = duzelt(results_paad_v10),
  "S4_COAD_coverage" = kap(kapsama_coad),
  "S5_LUAD_coverage" = kap(kapsama_luad),
  "S6_PAAD_coverage" = kap(kapsama_paad)
)

wb <- createWorkbook()
bas <- createStyle(textDecoration = "bold", fgFill = "#EDEDED", border = "bottom")
for (nm in names(sayfalar)) {
  addWorksheet(wb, nm)
  writeData(wb, nm, sayfalar[[nm]], headerStyle = bas)
  freezePane(wb, nm, firstRow = TRUE)
  setColWidths(wb, nm, cols = 1:ncol(sayfalar[[nm]]), widths = "auto")
}
saveWorkbook(wb, "CancerSignComp_Supplementary.xlsx", overwrite = TRUE)

cat("CancerSignComp_Supplementary.xlsx yazildi -", length(sayfalar), "sayfa\n")
for (nm in names(sayfalar)) cat(" ", nm, ":", nrow(sayfalar[[nm]]), "satir\n")
