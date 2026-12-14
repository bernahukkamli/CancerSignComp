# CancerSignComp

An R package for benchmarking published cancer prognostic gene signatures
against TNM/AJCC clinical staging.

## Purpose

Prognostic gene expression signatures are rarely compared against the clinical
standard they are intended to improve upon. Existing tools provide concordance
estimation, enrichment-based scoring, or signature-quality diagnostics, but none
implements clinical staging as an explicit comparator.

CancerSignComp scores a published signature in a patient cohort and, in the
same patients, answers two questions:

1. **Difference in discrimination** - is the signature alone more or less
   discriminative than stage alone? Harrell's C-index is computed for both, and
   delta-C = C(signature) - C(stage) is reported with a paired standard error
   (covariance from `survival::concordance()`), a 95% CI and, optionally, a
   patient-level paired bootstrap CI.
2. **Incremental value** - does adding the signature to a stage-only Cox model
   improve discrimination? The gain in C-index is reported with a paired 95% CI,
   a likelihood-ratio test, and an optimism-corrected estimate (Harrell's
   bootstrap).

Because the staging C-index is reported alongside every delta-C, the user can
see whether the comparison is interpretable before interpreting it.

## Installation

```r
# install.packages("devtools")
devtools::install_github("bernahukkamli/CancerSignComp")
```

Dependencies: `survival`, `GSVA`, `survminer`, `ggplot2`, `openxlsx`.

## Quick start

```r
library(CancerSignComp)

# 1. Define a published signature with its Cox coefficients
sig <- load_signature(
  genes       = c("TIMP1", "SLC4A4", "NMUR1", "TACR3"),
  name        = "Liang_2021",
  cancer_type = "COAD",
  weights     = c(TIMP1 = 0.498, SLC4A4 = -0.188,
                  NMUR1 = 0.350, TACR3 = 1.339),
  source      = "J Inflamm Res 2021;14:3809-3821"
)

# 2. Score patients (methods: weighted_sum, weighted_mean, ssgsea, gsva)
scored <- score_signature(sig, expr_matrix,
                          method = "weighted_sum", cutoff = "median")

# 3. Benchmark against TNM staging
cmp <- compare_to_staging(
  scored     = scored,
  surv_time  = clin$os_time,
  surv_event = clin$os_event,
  stage      = clin$stage_num
)

# 4. Validate in an independent cohort
val <- validate_external(
  signature   = sig,
  expr_matrix = external_expr,
  surv_time   = external_clin$os_time,
  surv_event  = external_clin$os_event,
  stage       = external_clin$stage_num,
  cohort_name = "GSE17536"
)
```

`compare_to_staging()` returns the signature and staging C-indices (with
standard errors and log-rank p-values), the paired delta-C with its 95% CI, and
the incremental-value statistics (stage vs stage + signature). Reporting delta-C
without the staging C-index that generated it is not recommended: where the stage
distribution is unbalanced, staging approaches C = 0.5 and delta-C becomes an
artifact of the degraded comparator rather than a property of the signature.

## Main functions

| Function | Purpose |
|---|---|
| `load_signature()` | Define a signature: genes, coefficients, citation |
| `score_signature()` | Patient-level risk scores, four scoring algorithms |
| `compare_to_staging()` | Signature vs TNM staging in the same patients: paired delta-C (95% CI) and incremental value |
| `validate_external()` | Apply a signature to an independent cohort |

## Reproducing the published benchmark

The accompanying SoftwareX paper benchmarks nine published signatures across
three cancer types, each in one TCGA discovery cohort and one independent GEO
cohort. All scripts are in `dev/`:

```r
source("dev/load_tcga_coad.R"); source("dev/load_GSE17536.R"); source("dev/run_coad.R")
source("dev/load_tcga_paad.R"); source("dev/load_GSE62452.R"); source("dev/run_paad.R")
source("dev/load_tcga_luad.R"); source("dev/load_GSE72094.R"); source("dev/run_luad.R")
source("dev/revizyon_R2.R")   # paired delta-C, bootstrap CIs, incremental value
source("dev/fig1.R"); source("dev/supplementary.R")
```

Signature definitions and published coefficients are in `R/03_signatures.R`.
`dev/tara_luad_geo.R` documents the external-cohort selection.
Earlier exploratory scripts are kept in `dev/archive/`.

Two rules are applied identically across all three cancer types: a
signature-cohort pair is reported only when at least 80% of the signature genes
are present in the expression matrix, and duplicate samples from the same patient
are removed from TCGA cohorts. All expression matrices are placed on a common
log2 scale and all risk scores are dichotomised at the cohort median for Kaplan-Meier curves
and log-rank tests (C-indices use the continuous score). C-indices use fixed
directions (higher score / higher stage = higher risk) and are not reflected
to max(C, 1 - C). The revision analyses are reproduced by `dev/revizyon_R2.R`;
Figure 1 and the supplementary tables by `dev/fig1.R` and `dev/supplementary.R`.

## Data sources

- TCGA expression and clinical data: Genomic Data Commons
  (https://portal.gdc.cancer.gov)
- Validation cohorts: GEO accessions GSE17536, GSE62452, GSE72094

Raw data files are not distributed with the package; the scripts in `dev/`
download and prepare them.

## Citation

If you use this package, please cite the archived release:

> Hukkamlı B. CancerSignComp. Version v0.3.0 [software]. Zenodo; 2026.
> (version DOI listed on the Zenodo record below)

All versions: https://doi.org/10.5281/zenodo.22681928

## License

MIT
