# ==============================================================================
# revizyon_R2.R — SoftwareX revizyonu icin NIHAI tablolar (paketin kendisiyle)
#
# revizyon_R1.R ayni hesaplari ayri yardimci fonksiyonlarla yapmisti.
# Bu betik ayni sonuclari guncellenmis paket fonksiyonlariyla uretir:
#   compare_to_staging()  — ayni hastalar, sabit yon, paired SE/CI,
#                           bootstrap CI, TNM vs TNM+imza (iyimserlik duzeltmeli)
#   validate_external()   — dis kohortlar icin ayni fonksiyonu cagirir
#
# Kullanim (C:/Users/berna/CancerSignComp_v2 klasorunde):
#   source("dev/revizyon_R2.R")
# Cikti: revizyon_R2_tablo.csv, revizyon_R2_evre.csv, revizyon_R2_log.txt
# Sure: ~20-30 dk
# ==============================================================================

B_DIFF <- 1000   # Delta C icin paired bootstrap
B_INC  <- 500    # artimsal Delta C iyimserlik duzeltmesi
SEED   <- 20261121
KAPSAMA_ESIGI <- 0.80

yukle <- function(f) { cat("  ->", f, "\n"); source(f) }
cat("Veriler yukleniyor...\n")
yukle("dev/load_tcga_coad.R"); yukle("dev/load_GSE17536.R"); yukle("dev/run_coad.R")
yukle("dev/load_tcga_paad.R"); yukle("dev/load_GSE62452.R"); yukle("dev/run_paad.R")
yukle("dev/load_tcga_luad.R"); yukle("dev/load_GSE72094.R"); yukle("dev/run_luad.R")
devtools::load_all(".")   # guncel R/ dosyalarini yukle

kohort <- function(cancer, name, expr, cl, tcga) {
  list(cancer = cancer, name = name, expr = expr, tcga = tcga,
       time = cl$os_time, event = cl$os_event, stage = cl$stage_num)
}
cohorts <- list(
  kohort("COAD", "TCGA-COAD", expr_tcga_coad, clin_df,   TRUE),
  kohort("COAD", "GSE17536",  expr_mat2,      pdata_c,   FALSE),
  kohort("PAAD", "TCGA-PAAD", expr_tcga_paad, clin_paad, TRUE),
  kohort("PAAD", "GSE62452",  expr_gse62452,  pdata_p,   FALSE),
  kohort("LUAD", "TCGA-LUAD", expr_tcga_luad, clin_luad, TRUE),
  kohort("LUAD", "GSE72094",  expr_luad_geo,  pdata_l,   FALSE)
)
sig_names <- setdiff(names(signatures), EXCLUDED_SIGNATURES)

satir <- function(r, cancer, sig, cohort) {
  i <- r$incremental
  data.frame(
    Cancer = cancer, Signature = sig, Cohort = cohort,
    N = r$n_patients_staged, Events = r$n_events,
    C_sig = r$sig_c_index, C_TNM = r$stage_c_index,
    dC = r$c_index_diff, dC_SE = r$c_index_diff_se,
    dC_CI_lo = r$c_index_diff_ci[1], dC_CI_hi = r$c_index_diff_ci[2],
    dC_p = r$p_value_diff,
    dC_boot_lo = r$boot_ci[1], dC_boot_hi = r$boot_ci[2],
    logrank_p_sig = r$sig_logrank_p,
    C_TNM_model = i$c_stage_model, C_TNM_sig_model = i$c_stage_sig_model,
    inc_dC = i$delta_c, inc_CI_lo = i$delta_c_ci[1], inc_CI_hi = i$delta_c_ci[2],
    inc_LR_p = i$lr_p, inc_HR_sig = i$hr_sig_adj,
    inc_dC_corrected = i$delta_c_corrected,
    stringsAsFactors = FALSE)
}

set.seed(SEED)
sink("revizyon_R2_log.txt", split = TRUE)
cat("Analiz:", format(Sys.time()), " B_DIFF =", B_DIFF, " B_INC =", B_INC, "\n\n")

rows <- list(); evre <- list()
for (ch in cohorts) {
  for (nm in sig_names) {
    s <- signatures[[nm]]
    if (s$cancer != ch$cancer) next
    if (mean(s$genes %in% rownames(ch$expr)) < KAPSAMA_ESIGI) {
      cat("ATLANDI (kapsama):", nm, ch$name, "\n"); next
    }
    sig <- load_signature(genes = s$genes, name = nm, cancer_type = s$cancer,
                          weights = setNames(s$beta, s$genes))
    cat("\n####", nm, "/", ch$name, "\n")
    r <- if (ch$tcga) {
      sc <- suppressWarnings(score_signature(sig, ch$expr, method = "weighted_sum"))
      compare_to_staging(sc, ch$time, ch$event, ch$stage,
                         n_boot = B_DIFF, n_boot_incremental = B_INC)
    } else {
      v <- suppressWarnings(validate_external(sig, ch$expr, ch$time, ch$event,
                            stage = ch$stage, cohort_name = ch$name,
                            n_boot = B_DIFF, n_boot_incremental = B_INC))
      v$staging
    }
    print(r)
    rows[[length(rows) + 1]] <- satir(r, ch$cancer, nm, ch$name)
    if (is.null(evre[[ch$name]])) {
      d <- r$stage_distribution
      evre[[ch$name]] <- data.frame(
        Cancer = ch$cancer, Cohort = ch$name, N = r$n_patients_staged,
        Events = r$n_events, n_I = d[["I"]], n_II = d[["II"]],
        n_III = d[["III"]], n_IV = d[["IV"]],
        C_TNM_4cat = r$stage_c_index, C_TNM_earlylate = r$stage_c_index_early_late)
    }
  }
}

tablo <- do.call(rbind, rows)
evre  <- do.call(rbind, evre)
write.csv(tablo, "revizyon_R2_tablo.csv", row.names = FALSE)
write.csv(evre,  "revizyon_R2_evre.csv",  row.names = FALSE)

cat("\n=== Ozet ===\n")
print(tablo[, c("Signature", "Cohort", "N", "C_sig", "C_TNM", "dC",
                "dC_CI_lo", "dC_CI_hi", "inc_dC", "inc_LR_p", "inc_dC_corrected")],
      digits = 3, row.names = FALSE)
cat("\nBitti. Ciktilar: revizyon_R2_tablo.csv, revizyon_R2_evre.csv\n")
sink()
