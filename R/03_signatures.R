# ==============================================================================
# 03_signatures.R
# CancerSignComp — yayınlanmış prognostik imzaların gen listeleri ve ağırlıkları
#
# Dahil etme kriteri: yayınlanmış, yeniden uygulanabilir bir skorlama
# algoritması olan imzalar. Iki tip:
#   (a) weighted_cox — yayınlanmış Cox/Lasso beta katsayıları var
#   (b) z_sum        — katsayı yok; standartlaştırılmış ifadelerin ağırlıksız
#                      toplamı. Kodda beta = 1 olarak temsil edilir.
#
# Dışarıda kalanlar:
#   - Alt tip sınıflandırıcıları (Puleo_2018, Moffitt_2015, Winter_2012):
#     skorlama algoritması yok
#   - RSF / makine öğrenmesi tabanlı modeller (Hu_2025): model nesnesi
#     olmadan yeniden uygulanamaz
# ==============================================================================

signatures <- list()

# ------------------------------------------------------------------------------
# Wu et al. 2019 — PAAD, 9 gen
# Front Oncol 9:996. Katsayilar: Results, Formul (1), s.5
# ------------------------------------------------------------------------------
signatures$Wu_2019 <- list(
  genes = c("MCOLN3", "SLC25A45", "COL17A1", "CEP55",
            "KLK10", "MET", "ITGB6", "ANKRD22", "ARNTL2"),
  beta  = c(-0.00758, -0.03974, 0.00658, 0.11878,
            0.02763, 0.12604, 0.04788, 0.00409, 0.09912),
  beta_published = TRUE,
  cancer = "PAAD",
  method = "weighted_cox",
  # TCGA icin log2(TPM), GEO icin log2(RMA).
  scale  = "log2",
  cutoff = 2.33,
  reported = list(
    TCGA_PAAD = list(cindex_sig = 0.673, cindex_ajcc = 0.562, logrank_p = 1e-4),
    GSE62452  = list(cindex_sig = 0.582, cindex_ajcc = 0.603, logrank_p = 0.00088),
    GSE57495  = list(cindex_sig = 0.612, cindex_ajcc = 0.600)
  ),
  citation = "Wu M, Li X, Zhang T, Liu Z, Zhao Y. Front Oncol. 2019;9:996."
)

# ------------------------------------------------------------------------------
# Raman et al. 2018 — PAAD, 5 gen
# PLoS ONE 13(8):e0201751.
#
# DIKKAT: Cox katsayisi YOK. Skorlama = standartlastirilmis ifadelerin
# agirliksiz toplami; ornekler once housekeeping genlerine normalize edilmis.
# C-index bildirilmemis, AJCC ile dogrudan karsilastirma yapilmamis.
# ------------------------------------------------------------------------------
signatures$Raman_2018 <- list(
  genes = c("ADM", "ASPM", "DCBLD2", "E2F7", "KRT6A"),
  beta  = c(1, 1, 1, 1, 1),
  beta_published = FALSE,
  cancer = "PAAD",
  method = "z_sum",
  scale  = "z_score",
  cutoff = NA,
  # Yayinda "TBB" yaziyor; muhtemelen TUBB yazim hatasi.
  housekeeping = c("ACTB", "UBC", "PPIA", "GUSB", "TBB"),
  reported = list(
    ICGC     = list(auc = 0.838, km_p_adj = 3.18e-09),
    GSE57495 = list(auc = 0.789, km_p_adj = 2.84e-06),
    GSE71729 = list(auc = 0.829, km_p_adj = 2.52e-06)
  ),
  citation = "Raman P, Maddipati R, Lim KH, Tozeren A. PLoS ONE. 2018;13(8):e0201751."
)

# ------------------------------------------------------------------------------
# Chen et al. 2019 — COAD, 9 gen
# TEYIT EDILECEK: kunye ve MMP1 katsayisinin isareti (-0.1516 beklenmedik)
# ------------------------------------------------------------------------------
signatures$Chen_2019 <- list(
  genes = c("SLC4A4", "NFE2L3", "GLDN", "PCOLCE2", "TIMP1",
            "CCL28", "SCGB2A1", "AXIN2", "MMP1"),
  beta  = c(-0.1068, -0.2564, 0.2082, 0.0834, 0.3424,
            0.1149, -0.0991, -0.1080, -0.1516),
  beta_published = TRUE,
  cancer = "COAD",
  method = "weighted_cox",
  scale  = "log2",
  cutoff = NA,
  reported = list(),
  citation = "Chen 2019 — kunye teyit edilecek"
)

# ------------------------------------------------------------------------------
# Liang et al. 2021 — COAD, 4 gen (inflamasyon imzasi)
# TEYIT EDILECEK: kunye
# ------------------------------------------------------------------------------
signatures$Liang_2021 <- list(
  genes = c("TIMP1", "SLC4A4", "NMUR1", "TACR3"),
  beta  = c(0.498, -0.188, 0.350, 1.339),
  beta_published = TRUE,
  cancer = "COAD",
  method = "weighted_cox",
  scale  = "log2",
  cutoff = NA,
  reported = list(),
  citation = "Liang 2021 — kunye teyit edilecek"
)

# TODO: Zhu_2023, Fang_2021 (COAD); Du_2023, Deng_2022 (PAAD);
#       Zheng_2021, Xia_2023, Li_2023, Zhang_2025 (LUAD)

# ==============================================================================
# Yardimci fonksiyonlar
# ==============================================================================

validate_signature <- function(sig, name = "signature") {
  stopifnot(length(sig$genes) == length(sig$beta))
  if (any(duplicated(sig$genes)))
    stop(name, ": tekrar eden gen sembolu var")
  if (any(is.na(sig$beta)))
    stop(name, ": eksik (NA) agirlik var")
  if (is.null(sig$beta_published))
    stop(name, ": beta_published alani eksik")
  if (!sig$beta_published && !all(sig$beta == 1))
    stop(name, ": yayinlanmis katsayi yokken beta 1 disi olamaz")
  invisible(TRUE)
}

signature_table <- function(sigs = signatures) {
  data.frame(
    signature = names(sigs),
    cancer    = vapply(sigs, function(s) s$cancer, character(1)),
    n_genes   = vapply(sigs, function(s) length(s$genes), integer(1)),
    scoring   = vapply(sigs, function(s)
      if (s$beta_published) "weighted Cox" else "unweighted z-sum",
      character(1)),
    row.names = NULL, stringsAsFactors = FALSE
  )
}

signature_coverage <- function(sig, expr) {
  present <- sig$genes %in% rownames(expr)
  list(n_total   = length(sig$genes),
       n_present = sum(present),
       missing   = sig$genes[!present],
       fraction  = sum(present) / length(sig$genes))
}

compute_risk_score <- function(sig, expr) {
  present <- sig$genes %in% rownames(expr)
  if (!any(present)) stop("Imzanin hicbir geni ifade matrisinde yok")
  g <- sig$genes[present]
  b <- sig$beta[present]
  score <- as.numeric(b %*% expr[g, , drop = FALSE])
  names(score) <- colnames(expr)
  attr(score, "n_genes_used")    <- length(g)
  attr(score, "n_genes_missing") <- sum(!present)
  score
}

invisible(lapply(names(signatures), function(n)
  validate_signature(signatures[[n]], n)))

signatures$Fang_2021 <- list(
    genes = c("ADORA3","CPA3","CPM","EDN3","FCRL2","MFNG",
              "NAT1","PCSK5","PPARGC1A","PRRX2","TNFRSF17","WDR78"),
    beta  = c(0.44262, -0.35894, -0.26349, -0.12557, 1.38523, 0.35734,
              -0.42755, 0.30206, -0.34355, 0.04376, -0.21594, -0.07166),
    beta_published = TRUE, cancer = "COAD",
    method = "weighted_cox", scale = "log2", cutoff = "median",
    reported = list(TCGA_AUC = 0.922, GSE17538_AUC = 0.841, GSE38832_AUC = 0.824),
    citation = "Fang Z, Xu S, Xie Y, Yan W. World J Surg Oncol. 2021;19:13. doi:10.1186/s12957-020-02116-y"
)

# Makalede raporlanan imza kü(11 imza + TNM)
# Dışlananlar:
#   Puleo_2018, Moffitt_2015, Winter_2012 — skorlama algoritması yok (alt tip sınጟlandırጜısı)
#   Zhao2020, FattyAcid_LUAD — gerekç TAMAMLANACAK
EXCLUDED_SIGNATURES <- c("Zhao2020", "FattyAcid_LUAD",
                         "Puleo_2018", "Moffitt_2015", "Winter_2012")

signatures$Du_2023 <- list(
    genes = c("AKR1B10","KLHL29","PROM2","PIP5K1C",
              "KIF18B","AMIGO2","MRPL3","PI4KB"),
    beta  = c(0.205, -0.994, 0.272, -1.192, 1.169, 0.498, 1.439, -2.012),
    beta_published = TRUE, cancer = "PAAD",
    method = "weighted_cox", scale = "log2", cutoff = "median",
    reported = list(TCGA_AUC_1y = 0.756, TCGA_AUC_3y = 0.843, TCGA_AUC_5y = 0.861),
    citation = "Du Y, Jiang W, Hou S, Chen Z, Zhou W. Biomed Res Int. 2023;2023:3419401. doi:10.1155/2023/3419401"
)

signatures$Deng_2022 <- list(
    genes = c("CXCL11","CXCL9","GP1BA","LAMP3","SERPINE1"),
    beta  = c(0.132, 0.038, -0.258, 0.071, 0.040),
    beta_published = TRUE, cancer = "PAAD",
    method = "weighted_cox", scale = "log2", cutoff = "median",
    reported = list(TCGA_AUC_1y = 0.724, TCGA_AUC_2y = 0.703, TCGA_AUC_3y = 0.732,
                    ICGC_AUC_1y = 0.573, ICGC_AUC_2y = 0.620, ICGC_AUC_3y = 0.667),
    citation = "Deng ZL, Zhou DZ, Cao SJ, Li Q, Zhang JF, Xie H. Inflammation. 2022;45(4):1732-1751. doi:10.1007/s10753-022-01657-6"
)

signatures$AlDherasi_2021 <- list(
    genes = c("GRIA1","UCN2","PKHD1L1","RIMS2","PGM5","CLIC6","CAVIN2"),
    beta  = c(-0.3658, 0.5701, -0.601, 0.2192, -0.3617, -0.6036, 1.1686),
    beta_published = TRUE, cancer = "LUAD",
    method = "weighted_cox", scale = "log2", cutoff = "median",
    reported = list(Fudan_AUC5y = 0.91, TCGA_AUC5y = 0.70),
    citation = "Al-Dherasi A, Huang QT, Liao Y, et al. Cancer Cell Int. 2021;21:294. doi:10.1186/s12935-021-01975-z"
)

signatures$Xie_2019 <- list(
    genes = c("RRAGB","RSPH9","RPS6KL1","RXFP1","RRM2","RTL1"),
    beta  = c(-0.2491, -0.0679, -0.2317, -0.1035, 0.1571, 0.1104),
    beta_published = TRUE, cancer = "LUAD",
    method = "weighted_cox", scale = "FPKM", cutoff = "median",
    reported = list(TCGA_AUC_1_3y = 0.994, TCGA_AUC_4_10y = 0.776,
                    GSE11969_AUC_range = "0.755-0.822", median_score = 0.972),
    citation = "Xie H, Xie C. Biomed Res Int. 2019;2019:4250613. doi:10.1155/2019/4250613"
)

# Diao_2023 (LUAD, 16 gen, Thorac Cancer 2023;14:320-330) DISLANDI:
#   Tablo 1 katsayilari ile HR degerleri tutarsiz (or. ITGA8 kats +0.0577 ama HR 0.8844;
#   PPARG 0.0018 -> exp=1.0018 ama HR 1.0341). Yeniden uygulanabilir algoritma yok.
EXCLUDED_SIGNATURES <- c(EXCLUDED_SIGNATURES, "Diao_2023")
