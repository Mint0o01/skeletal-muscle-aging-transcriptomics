# Age-associated expression in human vastus lateralis

GSE25941 · 36 independent biopsies · 15 young and 21 older adults

Of 20,843 tested genes, **877** met BH q < 0.05. 532 had higher and 345 lower adjusted expression in older adults.

![Expression distributions and PCA](figures/qc_pca.png)

## Three preselected marker panels

The effect is the adjusted difference in mean within-gene z scores. Intervals use the linear model. The primary panel q values use 9,999 permutations within sex.

| Panel | Genes | Effect | 95% CI | Permutation q | Same sign after omitting one donor |
|---|---:|---:|---:|---:|---:|
| senescence | 9 | +0.397 | 0.014 to 0.781 | 0.0633 | 36/36 |
| inflammation | 10 | +0.213 | -0.187 to 0.613 | 0.2904 | 36/36 |
| respiratory_chain | 12 | -0.703 | -1.129 to -0.278 | 0.0063 | 36/36 |

![Panel scores](figures/panels.png)

## Gene-level contrasts

The top ten are ranked by raw p value for follow-up, including any that missed the FDR cutoff.

| Gene | Adjusted log2 difference | 95% CI | BH q | HC3 q |
|---|---:|---:|---:|---:|
| SKAP2 | +1.038 | 0.810 to 1.266 | 1.91e-06 | 9.31e-06 |
| PRL | +2.540 | 1.962 to 3.118 | 1.91e-06 | 9.31e-06 |
| ADAMTSL4 | +1.319 | 1.017 to 1.620 | 1.91e-06 | 9.31e-06 |
| LOC401220 | +3.504 | 2.666 to 4.343 | 4.14e-06 | 2.39e-05 |
| CXORF57 | +1.079 | 0.817 to 1.340 | 4.56e-06 | 9.64e-06 |
| FEZ2 | +0.993 | 0.747 to 1.239 | 5.46e-06 | 2.39e-05 |
| DNAJC5B | +2.664 | 2.003 to 3.326 | 5.46e-06 | 1.53e-05 |
| KRTAP19-3 | +2.094 | 1.566 to 2.622 | 6.84e-06 | 6.31e-05 |
| C12ORF75 | +2.069 | 1.520 to 2.618 | 1.86e-05 | 0.000182 |
| DMRT2 | -1.405 | -1.788 to -1.021 | 3.02e-05 | 0.000184 |

![Differential expression](figures/volcano.png)

![Selected genes](figures/markers.png)

## Diagnostics and interpretation

PC1 and PC2 explain 7.9% and 6.0% of centered gene-expression variance. No donors were removed.

Independent statsmodels fits agreed on 31 measured markers. The largest absolute discrepancy was 1.32e-14. 1 of six directional over-representation tests passed q < 0.05.

Interpret the effects as age-group associations in bulk tissue. Differences in cell composition, activity, health or processing can contribute. The assay does not establish cell-level senescence, cytokine secretion, mitochondrial flux, individual aging trajectories or causation.

See [methods](../docs/METHODS.md), [input hashes](run.json), [all tests](genes.csv) and [coverage](coverage.csv).
