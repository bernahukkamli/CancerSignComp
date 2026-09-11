# TCGA-LUAD veri hazirligi
# Kaynak: dev/LUAD.R (calisan kod) PAAD kalibina uyarlandi
# Cikti: expr_tcga_luad, clin_luad  (+ expr_final_luad.rds / surv_luad.rds onbellegi)

if (file.exists("expr_final_luad.rds") && file.exists("surv_luad.rds")) {

  expr_tcga_luad <- readRDS("expr_final_luad.rds")
  surv_luad      <- readRDS("surv_luad.rds")
  cat("Onbellekten okundu\n")

} else {

  library(TCGAbiolinks)
  library(SummarizedExperiment)
  library(org.Hs.eg.db)
  library(AnnotationDbi)

  query_luad <- GDCquery(
    project       = "TCGA-LUAD",
    data.category = "Transcriptome Profiling",
    data.type     = "Gene Expression Quantification",
    workflow.type = "STAR - Counts",
    sample.type   = "Primary Tumor"
  )
  luad_data <- GDCprepare(query_luad, directory = "C:/Users/berna/GDCdata")

  expr_luad <- assay(luad_data, "tpm_unstrand")
  ens_ids <- gsub("\\..*", "", rownames(expr_luad))
  symbols <- mapIds(org.Hs.eg.db, keys = ens_ids, column = "SYMBOL",
                    keytype = "ENSEMBL", multiVals = "first")
  valid <- !is.na(symbols) & !duplicated(symbols)
  expr_sym_luad <- expr_luad[valid, ]
  rownames(expr_sym_luad) <- symbols[valid]

  # COAD/PAAD matrisleri log2 olceginde; ayni olcege getiriyoruz
  expr_sym_luad <- log2(expr_sym_luad + 1)

  cd_luad <- as.data.frame(colData(luad_data))
  surv_luad <- data.frame(
    t     = ifelse(!is.na(cd_luad$days_to_death),
                   cd_luad$days_to_death, cd_luad$days_to_last_follow_up),
    e     = ifelse(cd_luad$vital_status == "Dead", 1, 0),
    stage = cd_luad$ajcc_pathologic_stage,
    row.names = rownames(cd_luad),
    stringsAsFactors = FALSE
  )

  ortak <- intersect(colnames(expr_sym_luad), rownames(surv_luad))
  expr_tcga_luad <- expr_sym_luad[, ortak]
  surv_luad      <- surv_luad[ortak, ]

  saveRDS(expr_tcga_luad, "expr_final_luad.rds")
  saveRDS(surv_luad,      "surv_luad.rds")
  cat("Hazirlandi ve onbellege yazildi.\n")
}

clin_luad <- data.frame(
  os_time   = surv_luad$t,
  os_event  = surv_luad$e,
  stage_chr = surv_luad$stage,
  row.names = colnames(expr_tcga_luad),
  stringsAsFactors = FALSE
)

clin_luad$stage_num <- NA_integer_
clin_luad$stage_num[grepl("Stage IV",  clin_luad$stage_chr)] <- 4L
clin_luad$stage_num[grepl("Stage III", clin_luad$stage_chr)] <- 3L
clin_luad$stage_num[grepl("Stage II",  clin_luad$stage_chr) &
                    !grepl("Stage III", clin_luad$stage_chr)] <- 2L
clin_luad$stage_num[grepl("Stage I",   clin_luad$stage_chr) &
                    !grepl("Stage II|Stage III|Stage IV", clin_luad$stage_chr)] <- 1L

ok <- !is.na(clin_luad$os_time) & clin_luad$os_time > 0 & !is.na(clin_luad$stage_num)
expr_tcga_luad <- expr_tcga_luad[, ok]
clin_luad <- clin_luad[ok, ]

cat("\nLUAD hazir: n =", ncol(expr_tcga_luad), "\n")
cat("Boyut:", dim(expr_tcga_luad), "\n")

cat("\n--- Evre dagilimi ---\n")
print(table(clin_luad$stage_num, useNA = "ifany"))
cat("Erken (I+II):", sum(clin_luad$stage_num <= 2),
    " Gec (III+IV):", sum(clin_luad$stage_num >= 3), "\n")

# Ayni hastadan birden fazla ornek: ilkini tut
hasta <- substr(colnames(expr_tcga_luad), 1, 12)
if (any(duplicated(hasta))) {
  cat("\n", sum(duplicated(hasta)), "tekrarlayan hasta ornegi cikarildi.\n")
  ilk <- !duplicated(hasta)
  expr_tcga_luad <- expr_tcga_luad[, ilk]
  clin_luad      <- clin_luad[ilk, ]
}
cat("Nihai n =", ncol(expr_tcga_luad), "\n")
print(table(clin_luad$stage_num))
cat("Ifade araligi:", round(range(expr_tcga_luad), 2), "\n")
