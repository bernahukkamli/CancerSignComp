# Young_2025 8-gen İmzası (tüm genler birlikte)
young2025_8gene <- load_signature(
  genes = c("ATP6V0E1", "SVBP", "HSDL1", "UBTD1",
            "GNPNAT1", "XRCC2", "TFAP2A", "PPP1R13L"),
  name        = "Young_2025_8gene",
  cancer_type = "LUAD"
)

print(young2025_8gene)
