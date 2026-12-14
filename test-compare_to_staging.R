set.seed(42)
mat <- matrix(
  rnorm(500), nrow = 5,
  dimnames = list(c("TP53","KRAS","MYC","CDKN2A","SMAD4"),
                  paste0("Patient_", 1:100))
)
sig    <- load_signature(c("TP53","KRAS","MYC"), "TestSig", "PAAD")
scored <- score_signature(sig, mat)
surv_t <- rexp(100, rate = 0.05)
surv_e <- rbinom(100, 1, 0.7)
stages <- sample(c("I","II","III","IV"), 100, replace = TRUE)

test_that("compare_to_staging returns StagingComparison object", {
  result <- compare_to_staging(scored, surv_t, surv_e, stages)
  expect_s3_class(result, "StagingComparison")
})

test_that("compare_to_staging has required fields", {
  result <- compare_to_staging(scored, surv_t, surv_e, stages)
  expect_true("sig_c_index"   %in% names(result))
  expect_true("stage_c_index" %in% names(result))
  expect_true("c_index_diff"  %in% names(result))
  expect_true("verdict"       %in% names(result))
})

test_that("compare_to_staging normalizes stage formats", {
  stages2 <- sample(c("Stage I","Stage II","stage iii","4"), 100, replace = TRUE)
  result  <- compare_to_staging(scored, surv_t, surv_e, stages2)
  expect_s3_class(result, "StagingComparison")
})

test_that("compare_to_staging warns on unknown stages", {
  stages3 <- c(stages[1:95], rep("Unknown", 5))
  expect_warning(
    compare_to_staging(scored, surv_t, surv_e, stages3),
    "unrecognized"
  )
})

test_that("compare_to_staging C-indices are in [0, 1] and not flipped", {
  result <- compare_to_staging(scored, surv_t, surv_e, stages)
  for (v in c(result$sig_c_index, result$stage_c_index)) {
    expect_gte(v, 0); expect_lte(v, 1)
  }
  # yon sabit: skoru ters cevirmek C'yi 1 - C yapar
  neg <- scored; neg$risk_scores <- -scored$risk_scores
  r2  <- compare_to_staging(neg, surv_t, surv_e, stages)
  expect_equal(r2$sig_c_index, 1 - result$sig_c_index, tolerance = 1e-8)
})

test_that("both C-indices use the same patients", {
  st <- stages; st[1:7] <- NA
  t2 <- surv_t; t2[8:10] <- NA
  result <- compare_to_staging(scored, t2, surv_e, st)
  expect_equal(result$n_patients_staged, 90)
  expect_equal(sum(result$stage_distribution), 90)
})

test_that("paired SE uses the covariance term", {
  r <- compare_to_staging(scored, surv_t, surv_e, stages)
  se_manual <- sqrt(r$sig_c_index_se^2 + r$stage_c_index_se^2 - 2 * r$c_index_cov)
  expect_equal(r$c_index_diff_se, se_manual, tolerance = 1e-10)
  expect_equal(r$c_index_diff_ci,
               r$c_index_diff + c(-1.96, 1.96) * r$c_index_diff_se,
               tolerance = 1e-10)
})

test_that("bootstrap and incremental outputs are returned", {
  set.seed(1)
  r <- compare_to_staging(scored, surv_t, surv_e, stages,
                          n_boot = 50, n_boot_incremental = 20)
  expect_equal(r$boot_n, 50)
  expect_true(all(is.finite(r$boot_ci)))
  expect_true(is.list(r$incremental))
  expect_true(is.finite(r$incremental$lr_p))
  expect_true(is.finite(r$incremental$delta_c_corrected))
})

test_that("compare_to_staging verdict is one of three options", {
  result <- compare_to_staging(scored, surv_t, surv_e, stages)
  expect_true(grepl("^(Signature is MORE|Signature is LESS|No significant difference)",
                    result$verdict))
})
