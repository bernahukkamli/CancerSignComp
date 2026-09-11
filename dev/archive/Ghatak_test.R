# ── Ghatak_2022 imzasını tanımla ─────────────────────────────
ghatak_sig <- load_signature(
  genes   = c("BDNF", "PTGS2", "GSK3B", "CTNNB1", "HPGD"),
  name    = "Ghatak_2022",
  source  = "Int J Mol Sci",
  cancer  = "COAD",
  weights = c(BDNF   =  1,
              PTGS2  =  1,
              GSK3B  =  1,
              CTNNB1 =  1,
              HPGD   = -1)
)

print(ghatak_sig)

# Hedef genleri kontrol et
target <- c("BDNF", "PTGS2", "GSK3B", "CTNNB1", "HPGD")
cat("Bulunan genler:", paste(target[target %in% rownames(expr_coad)], collapse=", "), "\n")
cat("Eksik genler  :", paste(target[!target %in% rownames(expr_coad)], collapse=", "), "\n")
