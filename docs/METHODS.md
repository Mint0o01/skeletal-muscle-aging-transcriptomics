# Methods and audit trail

## 1. Design and estimand

The question is whether resting muscle expression varies by age group. The [GSE25941 study description](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE25941) gives group means of approximately 25 and 78 years and describes healthy volunteers with no formal training. The assay is an Affymetrix HG-U133 Plus 2.0 microarray. Restricting the comparison to vastus lateralis reduces tissue heterogeneity. The design cannot estimate a slope per year.

| Group | Female | Male | Total |
|---|---:|---:|---:|
| Young | 8 | 7 | 15 |
| Older | 11 | 10 | 21 |

The sample roster was transcribed programmatically from GEO titles before fitting. The parser joins the matrix to the roster by GSM, checks column order, platform, sex, age label and uniqueness of participant number, and rejects inconsistencies. The sex covariate follows the binary classification supplied by the study.

## 2. Measurement and transformation

[Example sample GSM637517](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM637517) documents MAS 5.0 global scaling with a target trimmed mean of 1,500. The series matrix contains processed, nonnegative linear intensities. The model uses log₂(intensity + 1). The added constant permits zeros. This is a difference on the transformed scale. It need not equal the log ratio of arithmetic means.

1. Verify both gzip CRCs and the [two SHA-256 values](../data/sha256.json) before parsing. Changes to upstream data require review.
2. Check all 54,675 probe sets for missing or invalid values. Reject an implausibly small 99th percentile to avoid logging twice.
3. Use the GPL570 annotation snapshot dated 2016-08-09. Remove controls, missing symbols, multi-target annotations and invalid symbols. The sole GLB1 probe set 201576_s_at maps to TMPPE and GLB1, so its absence is a mapping issue.
4. Group the remaining 42,891 probe sets by uppercase symbol. Take the median log signal per participant and gene. Drop constant rows. The resulting matrix contains 20,843 genes. Legacy aliases may persist. See [mapping](../results/probe_map.csv).
5. Check per-sample medians, interquartile ranges, median correlations and PCA scores in [samples.csv](../results/samples.csv). PCA centers each gene without dividing by its standard deviation. No samples were excluded based on separation or effect direction.

There is no detection-call filter in the series-matrix analysis. Low-abundance signals, outdated annotations and cross-hybridization warrant special scrutiny when selecting genes for follow-up. Raw CEL reprocessing would be a useful sensitivity study.

## 3. Differential expression

For participant i and gene g, fit

```text
log2 signal summary(i,g) = intercept(g) + beta(g) × older(i) + gamma(g) × male(i) + error(i,g)
```

The design is full rank with 33 residual degrees of freedom. Each coefficient beta compares older with young at fixed sex under a common age contrast. The fit uses an ordinary least squares pseudoinverse. Two-sided Student t tests and 95% intervals assume independent errors with common variance and adequate normal approximation. Apply Benjamini–Hochberg (BH) across all 20,843 p values. A q value here is a BH-adjusted p value. The cutoff is strictly below 0.05 with no minimum effect threshold.

The classical and HC3 tests target the same coefficient. HC3 scales each squared residual by the inverse squared complement of leverage. It allows heterogeneous variance and still uses the t reference with 33 degrees of freedom. Correct its p values across the full gene family separately. The reduction from 877 to 518 discoveries cautions against relying on either count alone. Other columns compare the unadjusted group difference and the highest-mean probe summary, chosen without group labels.

## 4. Panel scores and enrichment

The [marker lists](../data/panels.json) were set before examining the coefficients for this analysis. They are exploratory selections, with no formal preregistration. Senescence markers cover cell-cycle arrest, stress and secretory factors. Inflammation markers span cytokines, complement and related signaling. Respiratory-chain genes represent complexes I–IV. These sets do not constitute validated pathway activity scores. All genes have equal positive weights. Members can have distinct, even opposing biology.

Standardize each gene across 36 donors with the sample standard deviation. Compute the donor mean over available members. Fail below 60% coverage. Fit the same sex-adjusted model on each score. Estimate a two-sided permutation p by shuffling group labels within sex 9,999 times (seed 25941). Reusing the shuffles across panels preserves observed within-person correlations. Because counts within sex are fixed, the denominator of the residualized age coefficient is invariant. Compare the absolute numerator to its permutation distribution using (exceedances + 1) / 10,000. Exchangeability within sex is an assumption. Correct the three p values by BH. Small differences across seeds are expected.

Define hits in each direction from the primary gene analysis. For each panel and direction, use the upper hypergeometric tail against all tested genes. Adjust across six tests. Three respiratory genes (COX5A, CYC1 and UQCRC1) overlapped the 345 lower-expression hits, q = 0.00531. Gene correlation limits the calibration of this exploratory enrichment test. It reuses the same dataset.

## 5. Checks and boundaries

- Cross-check effect, standard error, nominal p, confidence limits and HC3 p for all 31 measured markers against statsmodels. Stop on mismatch. The maximum absolute discrepancy in the reference run was 1.32 × 10⁻¹⁴.
- Omit each person and refit all marker and panel models. Scores use the initial standardization. Sign stability is a low bar, especially for small effects. It does not imply statistical significance.
- [Base R implementation](../validation/crosscheck.R) reads the original matrix, reuses the accepted probe list, rebuilds median summaries and uses QR regression and p.adjust. This checks computation downstream of the mapping decision.
- Remaining uncertainty includes fiber type, immune infiltration, activity and unmeasured technical effects. Additional validation should use a nonoverlapping cohort with activity, muscle composition and functional outcomes. Generalization outside the sampled tissue and groups remains unknown.
