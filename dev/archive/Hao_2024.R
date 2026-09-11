# Hao_2024 COM İmzası (7 gen, Figure 2A)
hao2024_com <- load_signature(
  genes = c("APOD", "HIST1H3I", "FUT2", "COX6B2",
            "TUBE1", "C1orf105", "OPALIN"),
  name        = "Hao_2024_COM",
  cancer_type = "LUAD"
)

print(hao2024_com)
