# ── Chen_2019 imzasını tanımla (Cox katsayılarıyla) ──────────
chen_sig <- load_signature(
  genes   = c("SLC4A4", "NFE2L3", "GLDN", "PCOLCE2", "TIMP1",
              "CCL28", "SCGB2A1", "AXIN2", "MMP1"),
  name    = "Chen_2019",
  source  = "Gene",
  cancer  = "COAD",
  weights = c(SLC4A4  = -0.1068,
              NFE2L3  = -0.2564,
              GLDN    =  0.2082,
              PCOLCE2 =  0.0834,
              TIMP1   =  0.3424,
              CCL28   =  0.1149,
              SCGB2A1 = -0.0991,
              AXIN2   = -0.1080,
              MMP1    = -0.1516)
)

print(chen_sig)

# Genleri kontrol et
target <- c("SLC4A4", "NFE2L3", "GLDN", "PCOLCE2", "TIMP1",
            "CCL28", "SCGB2A1", "AXIN2", "MMP1")
cat("Bulunan:", paste(target[target %in% rownames(expr_coad)], collapse=", "), "\n")
cat("Eksik  :", paste(target[!target %in% rownames(expr_coad)], collapse=", "), "\n")
