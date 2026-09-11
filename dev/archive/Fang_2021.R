# Kullandığımız CancerSignComp fonksiyonları:

# 1. load_signature() — imzayı yayımlanmış katsayılarla yükledik
sig_fang2021 <- load_signature(
  genes       = fang2021_genes_avail,
  name        = "Fang2021_COAD_12gen",
  cancer_type = "COAD"
)

# 2. score_signature() — hastaları skorladık
scored_fang_tcga <- score_signature(
  signature   = sig_fang2021,
  expr_matrix = expr_tcga_coad[, common_tcga],
  weights     = fang2021_coef_avail,  # Table 2'den LASSO katsayıları
  cutoff      = "median"
)

# 3. compare_to_staging() — TCGA'da TNM ile karşılaştırdık
result_fang_tcga <- compare_to_staging(
  scored     = scored_fang_tcga,
  surv_time  = clin_df[common_tcga, "os_time"],
  surv_event = clin_df[common_tcga, "os_event"],
  stage      = clin_df[common_tcga, "stage_num"]
)

# 4. validate_external() — GSE17536'da dış kohort validasyonu
val_fang_gse17536 <- validate_external(
  signature   = sig_fang2021,
  expr_matrix = expr_mat2,
  surv_time   = pdata_c$os_time,
  surv_event  = pdata_c$os_event,
  stage       = pdata_c$stage_num,
  cohort_name = "GSE17536"
)
