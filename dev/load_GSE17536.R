# GSE17536 yeniden yükle
library(GEOquery)
library(hgu133plus2.db)
options(timeout = 300)

gse17536 <- getGEO("GSE17536", GSEMatrix = TRUE, AnnotGPL = FALSE)
eset_coad <- gse17536[[1]]

# Klinik veri
pdata_c <- pData(eset_coad)
pdata_c$os_time  <- as.numeric(gsub("overall survival follow-up time: ", "", pdata_c$characteristics_ch1.8))
pdata_c$os_event <- ifelse(pdata_c$characteristics_ch1.5 == "overall_event (death from any cause): death", 1, 0)
pdata_c$stage_num <- as.numeric(gsub("ajcc_stage: ", "", pdata_c$characteristics_ch1.3))

# Ekspresyon matrisi — probe → gene symbol
expr_raw <- exprs(eset_coad)
probe_ids <- rownames(expr_raw)
gene_symbols <- mapIds(hgu133plus2.db, keys=probe_ids, column="SYMBOL", keytype="PROBEID", multiVals="first")

expr_df <- as.data.frame(expr_raw)
expr_df$symbol <- gene_symbols
expr_df <- expr_df[!is.na(expr_df$symbol), ]
expr_df <- aggregate(. ~ symbol, data=expr_df, FUN=mean)
rownames(expr_df) <- expr_df$symbol
expr_df$symbol <- NULL
expr_mat2 <- as.matrix(expr_df)

cat("Boyut:", dim(expr_mat2), "\n")

# Oncotype DX genleri mevcut mu?
odx_genes <- c("BGN", "FAP", "INHBA", "MKI67", "MYBL2", "MYC", "GADD45B")
cat("Mevcut:", intersect(odx_genes, rownames(expr_mat2)), "\n")
cat("Eksik:", setdiff(odx_genes, rownames(expr_mat2)), "\n")
