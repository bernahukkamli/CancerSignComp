# ==============================================================================
# kurulum_R1.R — CancerSignComp guncel surumunu bu bilgisayara kurar
#
# Ne yapar:
#   1. GitHub'daki guncel kodu yeni bir klasore indirir:
#        C:/Users/berna/CancerSignComp_v2   (eski klasore DOKUNMAZ)
#   2. Eski klasorde hazir olan verileri yeni klasore kopyalar
#        (TCGA-PAAD .rds dosyalari, GSE62452, TCGA-LUAD ham dosyalari)
#   3. Gerekli R paketlerini kurar (eksik olanlari)
#   4. TCGA-COAD ve eksik TCGA-LUAD dosyalarini GDC'den indirir
#   5. revizyon_R1.R dosyasini bulup yeni klasorun dev/ klasorune koyar
#
# Kullanim: RStudio'da bu dosyayi acip "Source" dugmesine basin.
# Sure: internet hizina gore 1-3 saat (en uzun kisim TCGA indirmesi).
# Yarida kesilirse tekrar calistirin; inenler tekrar inmez.
# ==============================================================================

ESKI <- "C:/Users/berna/CancerSignComp"
YENI <- "C:/Users/berna/CancerSignComp_v2"
GDC  <- "C:/Users/berna/GDCdata"       # dev/load_tcga_*.R bu yolu kullaniyor
options(timeout = 3600)

adim <- function(...) cat("\n==== ", ..., " ====\n")

# ---- 1. Guncel kod -----------------------------------------------------------
adim("1/5 GitHub'dan guncel kod indiriliyor")
if (!file.exists(file.path(YENI, "dev", "run_luad.R"))) {
  z <- file.path(tempdir(), "csc.zip")
  download.file("https://github.com/bernahukkamli/cancersigncomp/archive/refs/heads/master.zip",
                z, mode = "wb")
  unzip(z, exdir = tempdir())
  kaynak <- file.path(tempdir(), "cancersigncomp-master")
  dir.create(YENI, showWarnings = FALSE)
  file.copy(list.files(kaynak, full.names = TRUE, all.files = TRUE, no.. = TRUE),
            YENI, recursive = TRUE)
}
stopifnot(file.exists(file.path(YENI, "dev", "run_luad.R")))
dir.create(file.path(YENI, "geo_cache"), showWarnings = FALSE)
cat("Kod hazir:", YENI, "\n")

# ---- 2. Eski klasordeki hazir veriler ----------------------------------------
adim("2/5 Hazir veriler kopyalaniyor")
for (f in c("expr_final_paad.rds", "surv_paad.rds", "GSE62452_series_matrix.txt.gz")) {
  if (file.exists(file.path(ESKI, f)) && !file.exists(file.path(YENI, f))) {
    file.copy(file.path(ESKI, f), file.path(YENI, f))
  }
  cat(sprintf("  %-32s %s\n", f, ifelse(file.exists(file.path(YENI, f)), "OK", "YOK!")))
}
if (!file.exists(file.path(YENI, "expr_final_paad.rds")))
  stop("expr_final_paad.rds bulunamadi; TCGA-PAAD icin bu dosya gerekli.")

eski_luad <- file.path(ESKI, "GDCdata", "TCGA-LUAD")
if (dir.exists(eski_luad) && !dir.exists(file.path(GDC, "TCGA-LUAD"))) {
  dir.create(GDC, showWarnings = FALSE)
  file.copy(eski_luad, GDC, recursive = TRUE)
  cat("  TCGA-LUAD ham dosyalari", GDC, "altina kopyalandi\n")
}

# ---- 3. Paketler -------------------------------------------------------------
adim("3/5 Paketler kontrol ediliyor")
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
cran <- c("devtools", "survival", "survminer", "ggplot2", "nricens",
          "openxlsx", "rlang")
bioc <- c("TCGAbiolinks", "SummarizedExperiment", "org.Hs.eg.db",
          "AnnotationDbi", "GEOquery", "Biobase", "GSVA",
          "hgu133plus2.db", "hugene10sttranscriptcluster.db")
eksik_c <- cran[!sapply(cran, requireNamespace, quietly = TRUE)]
eksik_b <- bioc[!sapply(bioc, requireNamespace, quietly = TRUE)]
if (length(eksik_c)) install.packages(eksik_c)
if (length(eksik_b)) BiocManager::install(eksik_b, update = FALSE, ask = FALSE)
hala <- c(cran, bioc)[!sapply(c(cran, bioc), requireNamespace, quietly = TRUE)]
if (length(hala)) stop("Kurulamayan paket(ler): ", paste(hala, collapse = ", "))
cat("Tum paketler hazir\n")

# ---- 4. TCGA indirme (COAD + eksik LUAD) ---------------------------------------
adim("4/5 TCGA verileri indiriliyor (uzun surebilir)")
suppressPackageStartupMessages(library(TCGAbiolinks))
for (p in c("TCGA-LUAD", "TCGA-COAD")) {
  cat("\n--", p, "--\n")
  q <- GDCquery(project = p,
                data.category = "Transcriptome Profiling",
                data.type     = "Gene Expression Quantification",
                workflow.type = "STAR - Counts",
                sample.type   = "Primary Tumor")
  GDCdownload(q, directory = GDC, method = "api", files.per.chunk = 20)
}

# ---- 5. Revizyon betigi ------------------------------------------------------
adim("5/5 revizyon_R1.R yerlestiriliyor")
hedef <- file.path(YENI, "dev", "revizyon_R1.R")
if (!file.exists(hedef)) {
  aday <- list.files("C:/Users/berna", pattern = "^revizyon_R1.*\\.R$",
                     recursive = TRUE, full.names = TRUE)
  aday <- aday[!grepl("CancerSignComp_v2", aday)]
  if (length(aday)) {
    aday <- aday[order(file.mtime(aday), decreasing = TRUE)]
    file.copy(aday[1], hedef)
  }
}
cat("revizyon_R1.R:", ifelse(file.exists(hedef), "OK", "BULUNAMADI - elle dev/ icine koyun"), "\n")

adim("KURULUM BITTI")
cat("Simdi konsola sunlari yazin:\n",
    '  setwd("', YENI, '")\n',
    '  source("dev/revizyon_R1.R")\n', sep = "")
