# Liang et al. 2021 — 4-gen COAD inflamasyon imzası
liang2021_genes <- c("TIMP1", "SLC4A4", "NMUR1", "TACR3")

liang2021_coef <- c(TIMP1  =  0.498,
                    SLC4A4 = -0.188,
                    NMUR1  =  0.350,
                    TACR3  =  1.339)

# Genler mevcut mu?
cat("TCGA-COAD'da mevcut:\n")
cat(intersect(liang2021_genes, rownames(expr_tcga_coad)), "\n")
cat("Eksik:", setdiff(liang2021_genes, rownames(expr_tcga_coad)), "\n")

cat("\nGSE17536'da mevcut:\n")
cat(intersect(liang2021_genes, rownames(expr_mat2)), "\n")
cat("Eksik:", setdiff(liang2021_genes, rownames(expr_mat2)), "\n")
