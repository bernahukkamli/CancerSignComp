# LUAD dis kohort adaylarini tarama
# Amac: secmeden once her aday icin platform, n, evre alani ve gen kapsamasini gormek.
# Bu betik veri hazirlamaz, karar da vermez - sadece tablo basar.
#
# Kullanim:
#   source("R/03_signatures.R")
#   source("dev/tara_luad_geo.R")
#
# Cikti: tarama_luad (data.frame) + tarama_luad.rds

library(GEOquery)
options(timeout = 900)

ADAYLAR <- c("GSE37745", "GSE30219", "GSE72094", "GSE41271", "GSE50081", "GSE31210")

CACHE <- "geo_cache"
dir.create(CACHE, showWarnings = FALSE)

if (!exists("signatures")) stop("Once source(\"R/03_signatures.R\") calistirin.")
IMZALAR <- c("AlDherasi_2021", "Xie_2019")
IMZALAR <- IMZALAR[IMZALAR %in% names(signatures)]

# --- platform -> anotasyon paketi (bilinenler) ---
ANOT <- c(
  GPL96    = "hgu133a.db",
  GPL570   = "hgu133plus2.db",
  GPL571   = "hgu133a2.db",
  GPL6244  = "hugene10sttranscriptcluster.db",
  GPL6884  = "illuminaHumanv3.db",
  GPL10558 = "illuminaHumanv4.db"
)

# Probe -> sembol. Once anotasyon paketi, olmazsa GPL tablosu.
semboller <- function(gse, gpl) {
  pkg <- ANOT[gpl]
  if (!is.na(pkg) && requireNamespace(pkg, quietly = TRUE)) {
    s <- AnnotationDbi::mapIds(get(pkg, asNamespace(pkg)),
           keys = featureNames(gse), column = "SYMBOL",
           keytype = "PROBEID", multiVals = "first")
    return(unique(stats::na.omit(as.character(s))))
  }
  ft <- fData(gse)
  if (ncol(ft) == 0) return(character(0))
  aday <- grep("^(gene.?symbol|symbol|ilmn_gene|gene)$",
               colnames(ft), ignore.case = TRUE, value = TRUE)
  if (!length(aday)) return(character(0))
  s <- as.character(ft[[aday[1]]])
  s <- unlist(strsplit(s, "\\s*///\\s*"))
  unique(s[nzchar(s) & !is.na(s)])
}

satirlar <- list()

for (acc in ADAYLAR) {
  cat("\n\n==================== ", acc, " ====================\n", sep = "")

  gse <- tryCatch(
    getGEO(acc, GSEMatrix = TRUE, getGPL = TRUE, destdir = CACHE)[[1]],
    error = function(e) { cat("INDIRILEMEDI:", conditionMessage(e), "\n"); NULL })
  if (is.null(gse)) next

  gpl <- annotation(gse)
  pd  <- pData(gse)
  cat("Platform:", gpl, "  |  toplam ornek:", nrow(pd), "\n")

  ch <- grep("characteristics_ch1|:ch1$", colnames(pd), value = TRUE)
  cat("\n--- karakteristik alanlari (ilk 4 benzersiz deger) ---\n")
  for (k in ch) {
    u <- unique(as.character(pd[[k]]))
    u <- u[nzchar(u)]
    cat(sprintf("%-34s | %s\n", substr(k, 1, 34),
                paste(substr(head(u, 4), 1, 42), collapse = " ; ")))
  }

  hepsi <- apply(pd[, ch, drop = FALSE], 1, paste, collapse = " | ")
  n_adeno <- sum(grepl("adeno", hepsi, ignore.case = TRUE))
  cat("\n'adeno' gecen ornek sayisi:", n_adeno, "\n")

  sym <- semboller(gse, gpl)
  cat("Platformda eslesen benzersiz sembol:", length(sym), "\n")
  kap <- c()
  for (nm in IMZALAR) {
    g <- signatures[[nm]]$genes
    v <- sum(g %in% sym)
    kap[nm] <- v / length(g)
    cat(sprintf("  %-16s %d/%d  (%.0f%%)", nm, v, length(g), 100 * v / length(g)))
    eksik <- setdiff(g, sym)
    if (length(eksik)) cat("   eksik: ", paste(eksik, collapse = ", "))
    cat("\n")
  }

  satirlar[[length(satirlar) + 1]] <- data.frame(
    GSE = acc, Platform = gpl, N_toplam = nrow(pd), N_adeno = n_adeno,
    Sembol = length(sym),
    AlDherasi = if ("AlDherasi_2021" %in% names(kap)) round(kap[["AlDherasi_2021"]], 3) else NA,
    Xie = if ("Xie_2019" %in% names(kap)) round(kap[["Xie_2019"]], 3) else NA,
    stringsAsFactors = FALSE)

  rm(gse); gc(verbose = FALSE)
}

tarama_luad <- do.call(rbind, satirlar)
saveRDS(tarama_luad, "tarama_luad.rds")

cat("\n\n==================== OZET ====================\n")
print(tarama_luad, row.names = FALSE)
cat("\nSecim olcutu: iki imzada da kapsama >= 0.80, evre III+ hasta sayisi yeterli,\n")
cat("adeno alt kumesi n >= 150 civari.\n")
