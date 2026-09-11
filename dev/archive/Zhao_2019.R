library(CancerSignComp)

# Zhao_2019 Hub Gene İmzası (Top15)
zhao2019_hub <- load_signature(
  genes = c("MYC", "CXCR1", "TOP2A", "CXCL12", "SST",
            "TIMP1", "SPP1", "PPBP", "CDK1", "THBS1",
            "CXCL1", "PYY", "LPAR1", "BMP2", "MMP3"),
  name        = "Zhao_2019_Hub",
  cancer_type = "COAD"
)

print(zhao2019_hub)
