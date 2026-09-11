# GSE72094 veri hazirligi (LUAD dis kohort)
# Platform: GPL15048 (Rosetta/Merck) - anotasyon paketi yok, semboller GPL tablosundan
# Alanlar :ch1 sutunlarindan okunuyor (indeks kaymasina karsi)

LUAD_GEO_ADI <- "GSE72094"

if (file.exists("expr_gse72094.rds") && file.exists("pdata_gse72094.rds")) {

  expr_luad_geo <- readRDS("expr_gse72094.rds")
  pdata_l       <- readRDS("pdata_gse72094.rds")
  cat("Onbellekten okundu\n")

} else {

  library(GEOquery)
  options(timeout = 900)

  g <- getGEO("GSE72094", GSEMatrix = TRUE, getGPL = TRUE, destdir = "geo_cache")[[1]]
  pd <- pData(g)

  al <- function(ad) {
    if (!ad %in% colnames(pd)) stop("Alan bulunamadi: ", ad)
    x <- as.character(pd[[ad]])
    x[x %in% c("NA", "na", "--", "")] <- NA
    x
  }

  os_gun <- suppressWarnings(as.numeric(al("survival_time_in_days:ch1")))
  vs     <- al("vital_status:ch1")
  os_e   <- ifelse(vs == "Dead", 1L, ifelse(vs == "Alive", 0L, NA_integer_))

  # Evre: "1A","1B","2A","2B","3A","3B","4" -> ilk rakam
  st <- al("Stage:ch1")
  stage_num <- suppressWarnings(as.integer(sub("^([1-4]).*$", "\\1", st)))
  stage_num[!grepl("^[1-4]", st)] <- NA_integer_

  pdata_l <- data.frame(
    os_time   = os_gun,
    os_event  = os_e,
    stage_num = stage_num,
    hasta     = al("patient_id:ch1"),
    row.names = rownames(pd),
    stringsAsFactors = FALSE
  )

  # --- probe -> sembol (GPL tablosundan) ---
  ft <- fData(g)
  aday <- grep("^(gene.?symbol|symbol|gene)$", colnames(ft),
               ignore.case = TRUE, value = TRUE)
  if (!length(aday)) stop("GPL tablosunda sembol sutunu bulunamadi. Sutunlar: ",
                          paste(colnames(ft), collapse = ", "))
  cat("Sembol sutunu:", aday[1], "\n")

  sym <- as.character(ft[[aday[1]]])
  sym[!nzchar(sym) | sym %in% c("NA", "---")] <- NA

  expr_raw <- exprs(g)
  ok_s <- !is.na(sym)
  edf <- as.data.frame(expr_raw[ok_s, ])
  edf$symbol <- sym[ok_s]
  edf <- aggregate(. ~ symbol, data = edf, FUN = mean)
  rownames(edf) <- edf$symbol
  edf$symbol <- NULL
  expr_luad_geo <- as.matrix(edf)

  # Olcek: COAD/PAAD/TCGA-LUAD ile ayni (log2) olsun
  cat("Ham ifade araligi:", round(range(expr_luad_geo, na.rm = TRUE), 2), "\n")
  if (max(expr_luad_geo, na.rm = TRUE) > 100) {
    expr_luad_geo <- log2(expr_luad_geo + 1)
    cat("log2 uygulandi\n")
  }

  # --- filtrele ---
  keep <- !is.na(pdata_l$os_time) & pdata_l$os_time > 0 &
          !is.na(pdata_l$os_event) & !is.na(pdata_l$stage_num)
  cat("Filtre oncesi:", nrow(pdata_l), " sonrasi:", sum(keep), "\n")

  expr_luad_geo <- expr_luad_geo[, keep]
  pdata_l       <- pdata_l[keep, ]

  # Ayni hastadan birden fazla ornek: ilkini tut
  if (any(duplicated(pdata_l$hasta))) {
    cat(sum(duplicated(pdata_l$hasta)), "tekrarlayan hasta ornegi cikarildi.\n")
    ilk <- !duplicated(pdata_l$hasta)
    expr_luad_geo <- expr_luad_geo[, ilk]
    pdata_l       <- pdata_l[ilk, ]
  }

  saveRDS(expr_luad_geo, "expr_gse72094.rds")
  saveRDS(pdata_l,       "pdata_gse72094.rds")
  cat("Hazirlandi ve onbellege yazildi.\n")
}

cat("\nGSE72094 hazir: n =", ncol(expr_luad_geo), "\n")
cat("Boyut:", dim(expr_luad_geo), "\n")

cat("\n--- Evre dagilimi ---\n")
print(table(pdata_l$stage_num, useNA = "ifany"))
cat("Erken (I+II):", sum(pdata_l$stage_num <= 2),
    " Gec (III+IV):", sum(pdata_l$stage_num >= 3), "\n")

cat("\nIfade araligi:", round(range(expr_luad_geo), 2), "\n")
cat("Olum olayi:", sum(pdata_l$os_event), "/", nrow(pdata_l), "\n")
cat("Takip (gun) medyan:", median(pdata_l$os_time), "\n")
