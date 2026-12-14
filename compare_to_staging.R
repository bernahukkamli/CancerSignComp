#' Compare a gene signature against clinical staging (TNM/AJCC)
#'
#' Answers two separate questions in the same patients:
#' \enumerate{
#'   \item \strong{Difference in discrimination} (head-to-head): is the
#'     signature alone more or less discriminative than stage alone?
#'     \eqn{\Delta C = C_{sig} - C_{stage}}.
#'   \item \strong{Incremental value}: does adding the signature to a
#'     stage-only Cox model improve discrimination?
#'     \eqn{\Delta C_{inc} = C_{stage+sig} - C_{stage}}, with a
#'     likelihood-ratio test.
#' }
#'
#' @section Analysis set:
#' Both C-indices (and both models) are computed on the same patients:
#' those with a non-missing risk score, survival time > 0, event status,
#' and a recognised stage (I-IV). Patients failing any of these are
#' excluded from every quantity reported.
#'
#' @section Direction:
#' Directions are fixed a priori: a higher signature risk score and a
#' higher stage both denote higher risk. C-indices are \emph{not} flipped
#' to \code{max(C, 1 - C)}; a value below 0.5 means the predictor ranks
#' patients in the opposite direction to that expected.
#'
#' @section Uncertainty of Delta C:
#' Harrell's C for each predictor and their 2 x 2 covariance matrix are
#' obtained jointly from \code{survival::concordance()} (infinitesimal
#' jackknife variance). The paired standard error is
#' \deqn{SE(\Delta C) = \sqrt{Var(C_{sig}) + Var(C_{stage}) - 2\,Cov(C_{sig}, C_{stage})}}
#' and a Wald z-test (\eqn{H_0: \Delta C = 0}) and 95\% CI
#' (\eqn{\Delta C \pm 1.96\,SE}) are reported. Optionally, a patient-level
#' paired bootstrap (\code{n_boot > 0}) resamples patients and recomputes
#' both C-indices on each resample, giving a percentile 95\% CI.
#'
#' @section Incremental value:
#' Stage enters both Cox models as a categorical factor. The apparent
#' \eqn{\Delta C_{inc}} is reported with a paired CI (as above) and the
#' likelihood-ratio test of the signature term. Because the signature
#' coefficient is estimated in the same data, the apparent gain is
#' optimistic; with \code{n_boot_incremental > 0} an optimism-corrected
#' \eqn{\Delta C_{inc}} is computed by Harrell's bootstrap
#' (both models refitted on each resample and evaluated on the original data).
#'
#' @param scored A \code{ScoredSignature} object from \code{score_signature()}
#' @param surv_time Numeric vector of survival times
#' @param surv_event Numeric vector: 1 = event, 0 = censored
#' @param stage Clinical stage per patient. Accepted formats: "I"-"IV",
#'   "Stage I", "Stage IIA", etc., or numeric 1-4.
#' @param stage_grouping Grouping used for the stage \emph{log-rank test}
#'   only: \code{"auto"} (default) = I+II vs III+IV; \code{"each"} = I, II,
#'   III, IV. The stage C-index always uses the ordinal four-category stage.
#'   The early-versus-late C-index is also returned for reference.
#' @param n_boot Number of paired bootstrap resamples for Delta C
#'   (0 = analytic only; default 0).
#' @param incremental Logical: fit the stage vs stage + signature models
#'   (default TRUE).
#' @param n_boot_incremental Number of bootstrap resamples for the
#'   optimism correction of the incremental Delta C (0 = none; default 0).
#'
#' @return A list of class \code{StagingComparison}
#' @export
#'
#' @examples
#' set.seed(42)
#' mat <- matrix(rnorm(500), nrow = 5,
#'               dimnames = list(c("TP53","KRAS","MYC","CDKN2A","SMAD4"),
#'                               paste0("Patient_", 1:100)))
#' sig    <- load_signature(c("TP53","KRAS","MYC"), "TestSig", "PAAD")
#' scored <- score_signature(sig, mat)
#' surv_t <- rexp(100, rate = 0.05)
#' surv_e <- rbinom(100, 1, 0.7)
#' stages <- sample(c("I","II","III","IV"), 100, replace = TRUE)
#' result <- compare_to_staging(scored, surv_t, surv_e, stages)
#' print(result)
compare_to_staging <- function(scored,
                               surv_time,
                               surv_event,
                               stage,
                               stage_grouping     = "auto",
                               n_boot             = 0,
                               incremental        = TRUE,
                               n_boot_incremental = 0) {

  if (!inherits(scored, "ScoredSignature")) {
    stop("`scored` must be a ScoredSignature object from score_signature()")
  }
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required.")
  }
  if (!stage_grouping %in% c("auto", "each")) {
    stop("`stage_grouping` must be 'auto' or 'each'")
  }

  scores <- scored$risk_scores
  n_in   <- length(scores)

  # --- Hasta eslestirme (isimli vektorler) ---
  align <- function(v, nm) {
    if (!is.null(names(v)) && !is.null(names(scores))) {
      common <- intersect(names(scores), names(v))
      if (length(common) < 10) stop("Fewer than 10 common samples between scored and ", nm)
      return(v[names(scores)])     # skor sirasina diz; eksikler NA olur
    }
    if (length(v) != n_in) stop("`", nm, "` length must equal n_patients")
    v
  }
  surv_time  <- align(surv_time,  "surv_time")
  surv_event <- align(surv_event, "surv_event")
  stage      <- align(stage,      "stage")

  if (!all(surv_event %in% c(0, 1, NA))) stop("`surv_event` must contain only 0 and 1")

  # --- Evre temizle ---
  stage_clean <- toupper(trimws(as.character(stage)))
  stage_clean <- gsub("STAGE\\s*", "", stage_clean)
  stage_clean <- gsub("^1$", "I",   stage_clean)
  stage_clean <- gsub("^2$", "II",  stage_clean)
  stage_clean <- gsub("^3$", "III", stage_clean)
  stage_clean <- gsub("^4$", "IV",  stage_clean)
  stage_clean <- gsub("^(IV|I{1,3}).*", "\\1", stage_clean)

  valid_stages <- c("I", "II", "III", "IV")
  unknown <- !is.na(stage_clean) & !stage_clean %in% valid_stages
  if (any(unknown)) {
    warning(sum(unknown), " patient(s) have unrecognized stage values: ",
            paste(unique(stage_clean[unknown]), collapse = ", "),
            ". These will be excluded from the analysis.")
  }

  # --- Ortak analiz kumesi: her sey tam olan hastalar ---
  keep <- !is.na(scores) & !is.na(surv_time) & surv_time > 0 &
          !is.na(surv_event) & stage_clean %in% valid_stages
  if (sum(keep) < 10) stop("Fewer than 10 patients with complete score, survival and stage")

  t  <- as.numeric(surv_time[keep])
  e  <- as.numeric(surv_event[keep])
  x  <- as.numeric(scores[keep])
  st <- as.numeric(factor(stage_clean[keep], levels = valid_stages))
  grp_sig <- factor(ifelse(x > stats::median(x), "High", "Low"))

  # --- Fark (head-to-head): sabit yonlu, eslestirilmis C ---
  pc <- .paired_cindex(t, e, x, st)

  c_diff    <- pc$c1 - pc$c2
  se_paired <- pc$se_diff
  z_score   <- c_diff / se_paired
  p_diff    <- 2 * stats::pnorm(-abs(z_score))
  ci_lo     <- c_diff - 1.96 * se_paired
  ci_hi     <- c_diff + 1.96 * se_paired

  boot <- list(se = NA_real_, lo = NA_real_, hi = NA_real_, B = 0L)
  if (n_boot > 0) boot <- .boot_delta_c(t, e, x, st, n_boot)

  # --- Log-rank testleri ---
  km_sig <- survival::survdiff(survival::Surv(t, e) ~ grp_sig)
  p_sig  <- 1 - stats::pchisq(km_sig$chisq, df = 1)

  early_late  <- ifelse(st <= 2, 1, 2)
  stage_group <- if (stage_grouping == "auto") early_late else st
  km_stage <- survival::survdiff(survival::Surv(t, e) ~ stage_group)
  p_stage  <- 1 - stats::pchisq(km_stage$chisq, df = length(km_stage$n) - 1)
  c_stage_el <- .cfix(t, e, early_late)

  # --- Artimsal deger: Cox(evre) vs Cox(evre + imza) ---
  inc <- NULL
  if (isTRUE(incremental)) {
    inc <- tryCatch(.incremental(t, e, x, st, n_boot_incremental),
                    error = function(err) {
                      warning("Incremental analysis failed: ", conditionMessage(err))
                      NULL
                    })
  }

  verdict <- if (ci_lo > 0) {
    "Signature is MORE discriminative than staging (95% CI of Delta C excludes 0)"
  } else if (ci_hi < 0) {
    "Signature is LESS discriminative than staging (95% CI of Delta C excludes 0)"
  } else {
    "No significant difference in discrimination (95% CI of Delta C includes 0)"
  }

  result <- list(
    signature_name     = scored$signature_name,
    cancer_type        = scored$cancer_type,
    n_patients_total   = n_in,
    n_patients_staged  = sum(keep),
    n_events           = sum(e),
    stage_grouping     = stage_grouping,
    # imza
    sig_c_index        = pc$c1,
    sig_c_index_se     = pc$se1,
    sig_logrank_p      = p_sig,
    # evre
    stage_c_index      = pc$c2,
    stage_c_index_se   = pc$se2,
    stage_c_index_early_late = c_stage_el,
    stage_logrank_p    = p_stage,
    # fark
    c_index_cov        = pc$cov,
    c_index_diff       = c_diff,
    c_index_diff_se    = se_paired,
    c_index_diff_ci    = c(ci_lo, ci_hi),
    z_score            = z_score,
    p_value_diff       = p_diff,
    boot_n             = boot$B,
    boot_se            = boot$se,
    boot_ci            = c(boot$lo, boot$hi),
    verdict            = verdict,
    # artimsal
    incremental        = inc,
    stage_distribution = table(factor(stage_clean[keep], levels = valid_stages))
  )

  class(result) <- "StagingComparison"
  result
}


# ---- ic yardimcilar ---------------------------------------------------------

# Sabit yonlu C: x buyudukce risk artar
.cfix <- function(t, e, x) {
  survival::concordance(survival::Surv(t, e) ~ x, reverse = TRUE)$concordance
}

# Iki ongorucunun ayni hastalarda C'si ve kovaryansi
.paired_cindex <- function(t, e, x1, x2) {
  d  <- data.frame(t = t, e = e, x1 = x1, x2 = x2)
  ctl <- survival::coxph.control(iter.max = 0)
  f1 <- survival::coxph(survival::Surv(t, e) ~ x1, data = d, init = 1, control = ctl)
  f2 <- survival::coxph(survival::Surv(t, e) ~ x2, data = d, init = 1, control = ctl)
  cc <- survival::concordance(f1, f2)
  v  <- cc$var
  list(c1 = unname(cc$concordance[1]), c2 = unname(cc$concordance[2]),
       se1 = sqrt(v[1, 1]), se2 = sqrt(v[2, 2]), cov = v[1, 2],
       se_diff = sqrt(v[1, 1] + v[2, 2] - 2 * v[1, 2]))
}

# Hasta duzeyinde paired bootstrap (yuzdelik CI)
.boot_delta_c <- function(t, e, x, st, B) {
  n <- length(t)
  d <- vapply(seq_len(B), function(b) {
    i <- sample.int(n, n, replace = TRUE)
    tryCatch(.cfix(t[i], e[i], x[i]) - .cfix(t[i], e[i], st[i]),
             error = function(err) NA_real_)
  }, numeric(1))
  d <- d[!is.na(d)]
  list(se = stats::sd(d),
       lo = unname(stats::quantile(d, 0.025)),
       hi = unname(stats::quantile(d, 0.975)),
       B  = length(d))
}

# Ic ice Cox modelleri: evre vs evre + imza
.incremental <- function(t, e, x, st, B) {
  lev <- sort(unique(st))
  mk  <- function(i) data.frame(t = t[i], e = e[i], x = x[i],
                                stage = factor(st[i], levels = lev))
  d0  <- mk(seq_along(t))
  fA  <- survival::coxph(survival::Surv(t, e) ~ stage,     data = d0)
  fB  <- survival::coxph(survival::Surv(t, e) ~ stage + x, data = d0)

  cc <- survival::concordance(fB, fA)
  v  <- cc$var
  dC <- unname(cc$concordance[1] - cc$concordance[2])
  se <- sqrt(v[1, 1] + v[2, 2] - 2 * v[1, 2])
  lr <- stats::anova(fA, fB)

  # Harrell iyimserlik duzeltmesi
  opt <- NA_real_; B_ok <- 0L
  if (B > 0) {
    cfit <- function(f, d) {
      lp <- stats::predict(f, newdata = d, type = "lp")
      survival::concordance(survival::Surv(d$t, d$e) ~ lp, reverse = TRUE)$concordance
    }
    o <- vapply(seq_len(B), function(b) {
      i  <- sample.int(length(t), length(t), replace = TRUE)
      db <- mk(i)
      if (length(unique(db$stage)) < length(lev)) return(NA_real_)
      tryCatch({
        a <- survival::coxph(survival::Surv(t, e) ~ stage,     data = db)
        m <- survival::coxph(survival::Surv(t, e) ~ stage + x, data = db)
        (cfit(m, db) - cfit(a, db)) - (cfit(m, d0) - cfit(a, d0))
      }, error = function(err) NA_real_)
    }, numeric(1))
    o <- o[!is.na(o)]
    B_ok <- length(o)
    if (B_ok > 0) opt <- mean(o)
  }

  sm <- summary(fB)$coefficients
  list(
    c_stage_model     = unname(cc$concordance[2]),
    c_stage_sig_model = unname(cc$concordance[1]),
    delta_c           = dC,
    delta_c_se        = se,
    delta_c_ci        = c(dC - 1.96 * se, dC + 1.96 * se),
    lr_chisq          = lr$Chisq[2],
    lr_p              = lr$`Pr(>|Chi|)`[2],
    hr_sig_adj        = unname(sm["x", "exp(coef)"]),
    p_sig_adj         = unname(sm["x", "Pr(>|z|)"]),
    optimism          = opt,
    delta_c_corrected = dC - opt,
    boot_n            = B_ok
  )
}


#' Print method for StagingComparison objects
#'
#' @param x A \code{StagingComparison} object
#' @param ... Further arguments (ignored)
#' @export
print.StagingComparison <- function(x, ...) {
  cat("== StagingComparison ========================\n")
  cat("  Signature   :", x$signature_name, "\n")
  cat("  Cancer type :", x$cancer_type, "\n")
  cat("  Patients    :", x$n_patients_staged, "analysed of",
      x$n_patients_total, "(events:", x$n_events, ")\n\n")
  cat(sprintf("  Signature C : %.4f (SE %.4f)   log-rank p = %.4g\n",
              x$sig_c_index, x$sig_c_index_se, x$sig_logrank_p))
  cat(sprintf("  Stage C     : %.4f (SE %.4f)   [early/late: %.4f]\n",
              x$stage_c_index, x$stage_c_index_se, x$stage_c_index_early_late))
  cat("\n  1) Difference in discrimination (signature alone vs stage alone)\n")
  cat(sprintf("    Delta C   : %+.4f  95%% CI [%+.4f, %+.4f]  p = %.4g (paired)\n",
              x$c_index_diff, x$c_index_diff_ci[1], x$c_index_diff_ci[2],
              x$p_value_diff))
  if (x$boot_n > 0)
    cat(sprintf("    Bootstrap : 95%% CI [%+.4f, %+.4f]  (B = %d)\n",
                x$boot_ci[1], x$boot_ci[2], x$boot_n))
  cat("   ", x$verdict, "\n")
  if (!is.null(x$incremental)) {
    i <- x$incremental
    cat("\n  2) Incremental value (stage model vs stage + signature)\n")
    cat(sprintf("    C stage   : %.4f   C stage+sig: %.4f\n",
                i$c_stage_model, i$c_stage_sig_model))
    cat(sprintf("    Delta C   : %+.4f  95%% CI [%+.4f, %+.4f]  LR p = %.4g\n",
                i$delta_c, i$delta_c_ci[1], i$delta_c_ci[2], i$lr_p))
    if (i$boot_n > 0)
      cat(sprintf("    Optimism-corrected Delta C: %+.4f  (B = %d)\n",
                  i$delta_c_corrected, i$boot_n))
  }
  cat("\n  Stage distribution:\n  ")
  print(x$stage_distribution)
  cat("=============================================\n")
  invisible(x)
}
