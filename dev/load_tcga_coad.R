# TCGA-COAD veri hazirligi
# dev/LUAD.R sablonuna paralel

library(TCGAbiolinks)
library(SummarizedExperiment)
library(org.Hs.eg.db)

query_coad <- GDCquery(
  project       = "TCGA-COAD",
  data.category = "Transcriptome Profiling",
  data.type     = "Gene Expression Quantification",
  workflow.type = "STAR - Counts",
  sample.type   = "Primary Tumor"
)
coad_data <- GDCprepare(query_coad, directory = "C:/Users/berna/GDCdata")

# TPM matrisi, ENSEMBL -> SYMBOL
expr_coad_raw <- assay(coad_data, "tpm_unstrand")
ens_ids <- gsub("\\..*", "", rownames(expr_coad_raw))
symbols <- mapIds(org.Hs.eg.db, keys = ens_ids, column = "SYMBOL",
                  keytype = "ENSEMBL", multiVals = "first")
valid <- !is.na(symbols) & !duplicated(symbols)
expr_tcga_coad <- expr_coad_raw[valid, ]
rownames(expr_tcga_coad) <- symbols[valid]

# COAD/PAAD/LUAD ortak log2 olcegi
expr_tcga_coad <- log2(expr_tcga_coad + 1)

# Klinik veri
clin_coad <- as.data.frame(colData(coad_data))
os_time  <- ifelse(!is.na(clin_coad$days_to_death),
                   clin_coad$days_to_death,
                   clin_coad$days_to_last_follow_up)
os_event <- ifelse(clin_coad$vital_status == "Dead", 1, 0)
stage_chr <- clin_coad$ajcc_pathologic_stage

clin_df <- data.frame(os_time = os_time, os_event = os_event,
                      stage_chr = stage_chr,
                      row.names = rownames(clin_coad))

# Evre -> sayi (I=1, II=2, III=3, IV=4)
clin_df$stage_num <- NA_integer_
clin_df$stage_num[grepl("Stage IV",  clin_df$stage_chr)] <- 4L
clin_df$stage_num[grepl("Stage III", clin_df$stage_chr)] <- 3L
clin_df$stage_num[grepl("Stage II",  clin_df$stage_chr) &
                  !grepl("Stage III", clin_df$stage_chr)] <- 2L
clin_df$stage_num[grepl("Stage I",   clin_df$stage_chr) &
                  !grepl("Stage II|Stage III|Stage IV", clin_df$stage_chr)] <- 1L

# Filtrele
ok <- !is.na(clin_df$os_time) & clin_df$os_time > 0
common_tcga <- intersect(colnames(expr_tcga_coad), rownames(clin_df)[ok])
expr_tcga_coad <- expr_tcga_coad[, common_tcga]
clin_df <- clin_df[common_tcga, ]

cat("COAD hazir: n =", length(common_tcga), "\n")
cat("Evre dagilimi:\n"); print(table(clin_df$stage_num, useNA = "ifany"))

# Evresi kayitli olmayan hastalari cikar (tek kume yaklasimi)
has_stage <- !is.na(clin_df$stage_num)
expr_tcga_coad <- expr_tcga_coad[, has_stage]
clin_df <- clin_df[has_stage, ]
common_tcga <- colnames(expr_tcga_coad)

cat("Evre filtresi sonrasi n =", length(common_tcga), "\n")
cat("Ifade araligi:", round(range(expr_tcga_coad), 2), "\n")
