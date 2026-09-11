# ── 5. Klinik veri eşleştir ───────────────────────────────────────────────────
common_ids <- intersect(colnames(expr_final_luad), clin_luad$submitter_id)
cat("Eşleşen hasta sayısı:", length(common_ids), "\n")

expr_final_luad <- expr_final_luad[, common_ids]
clin_matched    <- clin_luad[match(common_ids, clin_luad$submitter_id), ]

surv_t_luad <- ifelse(
  !is.na(clin_matched$days_to_death),
  clin_matched$days_to_death,
  clin_matched$days_to_last_follow_up
)
surv_e_luad <- ifelse(!is.na(clin_matched$days_to_death), 1, 0)

# NA survival kaldır
keep        <- !is.na(surv_t_luad) & surv_t_luad > 0
expr_final_luad <- expr_final_luad[, keep]
surv_t_luad     <- surv_t_luad[keep]
surv_e_luad     <- surv_e_luad[keep]
stage_luad      <- clin_matched$ajcc_pathologic_stage[keep]

cat("Analize hazır hasta:", ncol(expr_final_luad), "\n")
cat("Ölüm olayı:", sum(surv_e_luad), "\n")

# ── 6. Zheng_2021 — her gen ayrı ayrı test ───────────────────────────────────
library(CancerSignComp)
library(survival)

surv_obj_luad <- Surv(surv_t_luad, surv_e_luad)

genes_zheng <- c("ADCY8", "ADRB2", "CALCA", "GCG", "GNGT1", "NPSR1")
direction   <- c("protective", "protective", "risk", "risk", "risk", "risk")

results_zheng <- data.frame(
  Gene      = character(),
  C_index   = numeric(),
  P_value   = numeric(),
  Direction = character(),
  In_data   = logical(),
  stringsAsFactors = FALSE
)

for (i in seq_along(genes_zheng)) {
  gene <- genes_zheng[i]

  if (!gene %in% rownames(expr_final_luad)) {
    cat(gene, "-> veri yok, atlanıyor\n")
    results_zheng <- rbind(results_zheng, data.frame(
      Gene=gene, C_index=NA, P_value=NA,
      Direction=direction[i], In_data=FALSE
    ))
    next
  }

  sig_single <- load_signature(
    genes       = gene,
    name        = gene,
    cancer_type = "LUAD"
  )

  scored <- score_signature(sig_single, expr_final_luad, method = "mean")

  ci_raw <- concordance(surv_obj_luad ~ scored$risk_scores)$concordance
  ci     <- max(ci_raw, 1 - ci_raw)

  med  <- median(scored$risk_scores, na.rm = TRUE)
  grp  <- ifelse(scored$risk_scores > med, "High", "Low")
  lr   <- survdiff(surv_obj_luad ~ grp)
  pval <- 1 - pchisq(lr$chisq, df = 1)

  results_zheng <- rbind(results_zheng, data.frame(
    Gene=gene, C_index=round(ci,4), P_value=round(pval,4),
    Direction=direction[i], In_data=TRUE
  ))

  cat(gene, "(", direction[i], ") -> C-index:", round(ci,4),
      "| p:", round(pval,4), "\n")
}

# ── 7. TNM staging karşılaştırması ───────────────────────────────────────────
stage_num <- as.numeric(factor(stage_luad,
                               levels = c("Stage I","Stage IA","Stage IB",
                                          "Stage II","Stage IIA","Stage IIB",
                                          "Stage III","Stage IIIA","Stage IIIB",
                                          "Stage IV")))

ci_stage <- concordance(surv_obj_luad ~ stage_num)$concordance
ci_stage <- max(ci_stage, 1 - ci_stage)

cat("\n=== ÖZET ===\n")
print(results_zheng)
cat("\nTNM Staging C-index:", round(ci_stage, 4), "\n")
