# ── Zhu_2023 skorla ve karşılaştır ───────────────────────────
zhu_scored <- score_signature(
  signature   = zhu_sig,
  expr_matrix = expr_coad
)

print(zhu_scored)

# ── TNM ile karşılaştır ───────────────────────────────────────
stage_matched_c <- stage_num_c[names(zhu_scored$risk_scores)]

zhu_comparison <- compare_to_staging(
  scored     = zhu_scored,
  surv_time  = os_time_c[names(zhu_scored$risk_scores)],
  surv_event = os_status_c[names(zhu_scored$risk_scores)],
  stage      = stage_matched_c
)

print(zhu_comparison)

# ── KM Plot ───────────────────────────────────────────────────
plot_kaplan_meier(
  scored     = zhu_scored,
  surv_time  = os_time_c[names(zhu_scored$risk_scores)],
  surv_event = os_status_c[names(zhu_scored$risk_scores)],
  title      = "Zhu_2023 - TCGA-COAD"
)
