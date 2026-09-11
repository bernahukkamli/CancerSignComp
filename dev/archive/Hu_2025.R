# Hu_2025 MAPK İmzası (9 gen, RSF modeli)
hu2025_mapk <- load_signature(
  genes = c("LOXL2", "BANK1", "RUNX2", "CCDC50", "TCF4",
            "SPTBN1", "PTGFR", "WFS1", "GSN"),
  name        = "Hu_2025_MAPK",
  cancer_type = "LUAD"
)

print(hu2025_mapk)
