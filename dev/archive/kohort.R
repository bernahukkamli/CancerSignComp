library(GEOquery)
library(survival)

# ── GSE68465 indir (LUAD dış kohort) ─────────────────────────────────────
cat("GSE68465 indiriliyor...\n")
gse68465 <- getGEO("GSE68465", GSEMatrix=TRUE, AnnotGPL=TRUE)
eset <- gse68465[[1]]

# Ekspresyon matrisi
expr_gse68465 <- exprs(eset)
cat("Boyut:", dim(expr_gse68465), "\n")

# Platform annotation — probe → gene sembolü
fdata <- fData(eset)
cat("fData kolonları:", colnames(fdata)[1:10], "\n")

# Klinik veri
pdata <- pData(eset)
cat("pData kolonları:", colnames(pdata)[1:15], "\n")
cat("Hasta sayısı:", nrow(pdata), "\n")
