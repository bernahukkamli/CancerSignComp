# GSE62452 veri hazirligi (PAAD dis kohort)
# Platform: GPL6244 (hugene10sttranscriptcluster.db)

library(GEOquery)
library(hugene10sttranscriptcluster.db)
options(timeout = 300)

gse62452 <- getGEO(filename = "GSE62452_series_matrix.txt.gz", getGPL = FALSE)
pd_p <- pData(gse62452)

# Sadece tumor dokusu
is_tumor <- pd_p$characteristics_ch1 == "tissue: Pancreatic tumor"

# Sagkalim
os_m <- suppressWarnings(as.numeric(gsub("survival months: ", "", pd_p$characteristics_ch1.3)))
os_s <- suppressWarnings(as.numeric(gsub("survival status: ", "", pd_p$characteristics_ch1.4)))

# Evre -> sayi (IIA/IIB -> 2, III -> 3, IVA/IVB -> 4, I/IA/IB -> 1)
st <- gsub("Stage: ", "", pd_p$characteristics_ch1.2)
stage_num <- NA_integer_
stage_num <- ifelse(grepl("^IV", st), 4L,
             ifelse(grepl("^III", st), 3L,
             ifelse(grepl("^II", st), 2L,
             ifelse(grepl("^I", st), 1L, NA_integer_))))

pdata_p <- data.frame(
  os_time   = os_m * 30.44,   # ay -> gun
  os_event  = os_s,
  stage_num = stage_num,
  row.names = rownames(pd_p)
)

# Ekspresyon: probe -> gene symbol
expr_raw_p <- exprs(gse62452)
sym_p <- mapIds(hugene10sttranscriptcluster.db, keys = rownames(expr_raw_p),
                column = "SYMBOL", keytype = "PROBEID", multiVals = "first")
ok_p <- !is.na(sym_p)
expr_df_p <- as.data.frame(expr_raw_p[ok_p, ])
expr_df_p$symbol <- sym_p[ok_p]
expr_df_p <- aggregate(. ~ symbol, data = expr_df_p, FUN = mean)
rownames(expr_df_p) <- expr_df_p$symbol
expr_df_p$symbol <- NULL
expr_gse62452 <- as.matrix(expr_df_p)

# Filtrele: tumor + sagkalim + evre tam olanlar
keep_p <- is_tumor & !is.na(pdata_p$os_time) & pdata_p$os_time > 0 &
          !is.na(pdata_p$os_event) & !is.na(pdata_p$stage_num)

expr_gse62452 <- expr_gse62452[, keep_p]
pdata_p <- pdata_p[keep_p, ]

cat("GSE62452 hazir: n =", ncol(expr_gse62452), "\n")
cat("Boyut:", dim(expr_gse62452), "\n")
print(table(pdata_p$stage_num, useNA = "ifany"))
