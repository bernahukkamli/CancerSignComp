# ── Dai_2020 imzasını tanımla ─────────────────────────────────
dai_sig <- load_signature(
  genes   = c("TIMP1", "SLC4A4", "AKR1B10", "ABCE1"),
  name    = "Dai_2020",
  source  = "Oncol Lett",
  cancer  = "COAD",
  weights = c(TIMP1   =  1,   # upregulated = kötü prognoz
              SLC4A4  = -1,   # downregulated = kötü prognoz
              AKR1B10 = -1,
              ABCE1   = -1)
)

print(dai_sig)

# Genleri kontrol et
target <- c("TIMP1", "SLC4A4", "AKR1B10", "ABCE1")
cat("Bulunan:", paste(target[target %in% rownames(expr_coad)], collapse=", "), "\n")
cat("Eksik  :", paste(target[!target %in% rownames(expr_coad)], collapse=", "), "\n")
