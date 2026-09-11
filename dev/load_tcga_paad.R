# TCGA-PAAD veri hazirligi
# Kaynak: expr_final_paad.rds, surv_paad.rds
# NOT: bu .rds dosyalarinin uretim kodu kayitli degil (bkz. acik isler)

expr_tcga_paad <- readRDS("expr_final_paad.rds")
surv_paad      <- readRDS("surv_paad.rds")

# COAD/PAAD/LUAD ortak log2 olcegi (.rds ham TPM tutuyor)
if (max(expr_tcga_paad) > 100) expr_tcga_paad <- log2(expr_tcga_paad + 1)

clin_paad <- data.frame(
  os_time   = surv_paad$t,
  os_event  = surv_paad$e,
  stage_chr = surv_paad$stage,
  row.names = colnames(expr_tcga_paad),
  stringsAsFactors = FALSE
)

# Evre -> sayi
clin_paad$stage_num <- NA_integer_
clin_paad$stage_num[grepl("Stage IV",  clin_paad$stage_chr)] <- 4L
clin_paad$stage_num[grepl("Stage III", clin_paad$stage_chr)] <- 3L
clin_paad$stage_num[grepl("Stage II",  clin_paad$stage_chr) &
                    !grepl("Stage III", clin_paad$stage_chr)] <- 2L
clin_paad$stage_num[grepl("Stage I",   clin_paad$stage_chr) &
                    !grepl("Stage II|Stage III|Stage IV", clin_paad$stage_chr)] <- 1L

# Filtrele: sagkalim ve evre kayitli olanlar (tek kume yaklasimi)
ok <- !is.na(clin_paad$os_time) & clin_paad$os_time > 0 & !is.na(clin_paad$stage_num)
expr_tcga_paad <- expr_tcga_paad[, ok]
clin_paad <- clin_paad[ok, ]

cat("PAAD hazir: n =", ncol(expr_tcga_paad), "\n")
print(table(clin_paad$stage_num, useNA = "ifany"))
cat("Ifade araligi:", round(range(expr_tcga_paad), 2), "\n")
