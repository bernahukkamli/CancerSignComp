# GSE68465 veri hazirligi (LUAD dis kohort)
# Platform: GPL96 (hgu133a.db)
# Evre: pT/pN -> AJCC 6. baski (M0 varsayimi, hepsi rezeksiyon)

LUAD_GEO_ADI <- "GSE68465"

if (file.exists("expr_gse68465.rds") && file.exists("pdata_gse68465.rds")) {

  expr_luad_geo <- readRDS("expr_gse68465.rds")
  pdata_l       <- readRDS("pdata_gse68465.rds")
  cat("Onbellekten okundu\n")

} else {

  library(GEOquery)
  library(hgu133a.db)
  options(timeout = 600)

  g <- getGEO("GSE68465", GSEMatrix = TRUE)[[1]]
  pd <- pData(g)

  # Sadece tumor
  is_tumor <- grepl("Lung Adenocarcinoma", pd$characteristics_ch1)

  # Sagkalim: ay -> gun
  os_m <- suppressWarnings(as.numeric(
    gsub("months_to_last_contact_or_death: ", "", pd$characteristics_ch1.11)))
  vs   <- gsub("vital_status: ", "", pd$characteristics_ch1.4)
  os_e <- ifelse(vs == "Dead", 1L, ifelse(vs == "Alive", 0L, NA_integer_))

  # pT / pN ayikla
  ds <- gsub("disease_stage: ", "", pd$characteristics_ch1.7)
  tt <- suppressWarnings(as.integer(sub(".*pT([0-9]).*", "\\1", ds)))
  nn <- suppressWarnings(as.integer(sub(".*pN([0-9]).*", "\\1", ds)))
  tt[!grepl("pT[0-9]", ds)] <- NA_integer_
  nn[!grepl("pN[0-9]", ds)] <- NA_integer_

  # AJCC 6 (M0): N0 -> T1/T2=I, T3=II, T4=III | N1 -> T1/T2=II, T3/T4=III | N2+ -> III
  stage_num <- rep(NA_integer_, length(tt))
  ok_tn <- !is.na(tt) & !is.na(nn)
  stage_num[ok_tn & nn == 0 & tt %in% 1:2] <- 1L
  stage_num[ok_tn & nn == 0 & tt == 3]     <- 2L
  stage_num[ok_tn & nn == 0 & tt >= 4]     <- 3L
  stage_num[ok_tn & nn == 1 & tt %in% 1:2] <- 2L
  stage_num[ok_tn & nn == 1 & tt >= 3]     <- 3L
  stage_num[ok_tn & nn >= 2]               <- 3L

  pdata_l <- data.frame(
    os_time   = os_m * 30.44,
    os_event  = os_e,
    stage_num = stage_num,
    pT = tt, pN = nn,
    row.names = rownames(pd)
  )

  # Probe -> gen sembolu
  expr_raw <- exprs(g)
  sym <- mapIds(hgu133a.db, keys = rownames(expr_raw),
                column = "SYMBOL", keytype = "PROBEID", multiVals = "first")
  ok_s <- !is.na(sym)
  edf <- as.data.frame(expr_raw[ok_s, ])
  edf$symbol <- sym[ok_s]
  edf <- aggregate(. ~ symbol, data = edf, FUN = mean)
  rownames(edf) <- edf$symbol
  edf$symbol <- NULL
  expr_luad_geo <- as.matrix(edf)

  # Olcek kontrolu: log2 degilse cevir (TCGA/COAD/PAAD ile ayni olcek)
  cat("Ham ifade araligi:", round(range(expr_luad_geo, na.rm = TRUE), 2), "\n")
  if (max(expr_luad_geo, na.rm = TRUE) > 100) {
    expr_luad_geo <- log2(expr_luad_geo + 1)
    cat("log2 uygulandi\n")
  }

  # Filtrele
  keep <- is_tumor & !is.na(pdata_l$os_time) & pdata_l$os_time > 0 &
          !is.na(pdata_l$os_event) & !is.na(pdata_l$stage_num)
  expr_luad_geo <- expr_luad_geo[, keep]
  pdata_l       <- pdata_l[keep, ]

  saveRDS(expr_luad_geo, "expr_gse68465.rds")
  saveRDS(pdata_l,       "pdata_gse68465.rds")
  cat("Hazirlandi ve onbellege yazildi.\n")
}

cat("\nGSE68465 hazir: n =", ncol(expr_luad_geo), "\n")
cat("Boyut:", dim(expr_luad_geo), "\n")

cat("\n--- pT / pN capraz tablosu ---\n")
print(table(pdata_l$pT, pdata_l$pN, dnn = c("pT", "pN")))

cat("\n--- Turetilmis evre ---\n")
print(table(pdata_l$stage_num, useNA = "ifany"))
cat("Erken (I+II):", sum(pdata_l$stage_num <= 2),
    " Gec (III+):", sum(pdata_l$stage_num >= 3), "\n")

cat("\nIfade araligi:", round(range(expr_luad_geo), 2), "\n")
cat("Olum olayi:", sum(pdata_l$os_event), "/", nrow(pdata_l), "\n")
