# CancerSignComp 0.3.0

Changes made in response to peer review (SoftwareX, SOFTX-D-26-01303).

## compare_to_staging()

* Both C-indices are now computed in the same patients (complete risk score,
  stage I-IV and survival data).
* Directions are fixed in advance (higher score / higher stage = higher risk);
  C-indices are no longer reflected to `max(C, 1 - C)`.
* Delta C now uses a paired standard error,
  `sqrt(Var(C_sig) + Var(C_stage) - 2 Cov(C_sig, C_stage))`, from the joint
  `survival::concordance()` covariance matrix, with a Wald test and 95% CI.
  The previous version ignored the covariance.
* New `n_boot` argument: patient-level paired bootstrap CI for Delta C.
* New incremental-value analysis (`incremental = TRUE`): Cox(stage) vs
  Cox(stage + signature), with paired 95% CI for the gain in C-index, a
  likelihood-ratio test and an optional optimism-corrected gain
  (`n_boot_incremental`).
* The stage C-index always uses the ordinal four-category stage;
  `stage_grouping` affects only the stage log-rank test. The early-vs-late
  C-index is returned for reference.
* NRI/IDI output removed (it compared non-nested models); `nricens` is no
  longer a dependency.

## Other

* `score_signature(method = "weighted_mean")` now divides by `sum(|w|)`,
  preserving the published direction when coefficients sum to a negative value.
* `validate_external()` defaults to `method = "weighted_sum"` and passes extra
  arguments to `compare_to_staging()`.
* `save_results()` exports the new columns.
* Revision analyses: `dev/revizyon_R1.R`, `dev/revizyon_R2.R`; Figure 1 and
  supplementary tables regenerated from them.
