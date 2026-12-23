# Age-Associated Gene Expression in Human Skeletal Muscle

*A sex-adjusted transcriptomic analysis of 36 vastus lateralis biopsies from GSE25941*

**Independent research project · Fall 2026 · Yumin Min**

[Analysis notebook](aging_analysis.ipynb) · [Statistical report](results/REPORT.md) · [Methods](docs/METHODS.md) · [Evidence review](docs/EVIDENCE.md) · [API](docs/API.md) · [中文复现指南](docs/GUIDE_ZH.md)

Does gene expression in resting skeletal muscle differ between younger and older adults after adjustment for sex? I used [GEO GSE25941](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE25941), which contains one vastus lateralis biopsy from each of 36 people. This design permits a comparison of age groups, with no repeated measurements or pooled samples.

**The clearest panel signal was lower respiratory-chain expression in the older group.** The result persisted in direction across all 36 leave-one-out refits. The other two panels did not meet the 5% false discovery rate threshold. These are tissue-level associations. The study did not measure respiratory activity or count senescent cells.

![Donor-level expression scores for three preselected panels](results/figures/panels.png)

Each point is one participant. Horizontal bars show group means. Labels give sex-adjusted contrasts and q values from 9,999 within-sex permutations.

| Marker panel | Measured | Older − young | Model 95% CI | Permutation q |
|---|---:|---:|---:|---:|
| Senescence-associated genes | 9/10 | +0.397 | +0.014 to +0.781 | 0.0633 |
| Inflammatory signaling | 10/10 | +0.213 | −0.187 to +0.613 | 0.2904 |
| Mitochondrial respiratory chain | 12/12 | −0.703 | −1.129 to −0.278 | **0.0063** |

The panel effects are differences in averages of within-gene z scores. Intervals are unadjusted model intervals. Inference for these panels uses a separate permutation test with correction across three panels.

## What changed at the gene level?

Of **20,843 genes**, 877 met BH q < 0.05 in the primary model. Expression was higher for 532 and lower for 345 in the older group. HC3 robust standard errors yielded 518 discoveries, with **517 shared**. The count depends on the error model. See [all estimates](results/genes.csv) and the [31 measurable markers](results/markers.csv).

| Candidate | Older − young in log₂(signal + 1) | BH q | HC3 q | Interpretation |
|---|---:|---:|---:|---|
| CDKN1A | +1.768 | 0.0118 | 0.0429 | Cell-cycle arrest marker, association in both fits |
| C1QB | +1.256 | 0.0154 | 0.0207 | Complement-related signal, sensitive to tissue composition |
| UQCRC1 | −0.340 | 0.0076 | 0.0279 | Respiratory complex III transcript, association in both fits |
| CYC1 | −0.249 | 0.0493 | 0.1085 | Sensitive to the error model |
| COX5A | −0.263 | 0.0395 | 0.0975 | Sensitive to probe choice and error model |

## Validation

- Recomputed all 20,843 gene contrasts in base R, reusing the accepted probe map. All 877 discovery calls agreed with Python. Maximum absolute differences in the effect, p and q were below 1.3 × 10⁻¹³. [R comparison](results/r_crosscheck.csv)
- Cross-checked all 31 measured markers against statsmodels, including HC3 p values. [Numerical checks](results/statsmodels_check.csv)
- Executed all nine Python cells and 17 offline tests, including comparisons of the gene API to the marker CSV, missing symbols, malformed requests and simulated model responses. [Test suite](tests/test_project.py)

## Reproduce

Use Python 3.12 on a machine with internet access for the initial package and GEO downloads. The analysis uses public data and needs no credentials.

```bash
git clone https://github.com/Mint0o01/skeletal-muscle-aging-transcriptomics.git
cd skeletal-muscle-aging-transcriptomics
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m aging.run
python -m unittest discover -s tests -v
```

For subsequent runs, use `python -m aging.run --offline`. The two NCBI files must be in `data/raw/`. Their content hashes are checked against [the manifest](data/sha256.json). To refresh the notebook with plain Python, run `python scripts/render_notebook.py`. For an interactive session, install JupyterLab in the virtual environment and run `jupyter lab aging_analysis.ipynb`. An additional base R check is available with `Rscript --vanilla validation/crosscheck.R`.

## Explore the data

```bash
python -m uvicorn aging.api:app --host 127.0.0.1 --port 8000
```

Open [Swagger UI](http://127.0.0.1:8000/docs) or send a query in another terminal.

```bash
curl -s http://127.0.0.1:8000/v1/genes \
  -H 'Content-Type: application/json' \
  -d '{"genes":["CDKN1A","UQCRC1","GLB1"],"fdr":0.05}'
```

The service returns gene effects, intervals, nominal p, primary and HC3 q, panel membership and missing symbols. GLB1 maps ambiguously in this annotation and is reported as missing.

## Literature workflow

`python -m aging.literature CDKN1A` prints the exact evidence packet. An optional `--live` flag sends it to the OpenAI Responses API using an environment key. The [evidence review](docs/EVIDENCE.md) separates curated notes from model output. HTTP contract tests use a simulated model response. No live model output underlies the reported estimates or interpretations.

## Scope and reproducibility

The main limitations are a small cross-sectional cohort, unknown cell mixture, unmeasured activity and batch effects, older probe annotations and exploratory panel definitions. Review the [sample QC](results/figures/qc_pca.png), [volcano plot](results/figures/volcano.png) and [marker heatmap](results/figures/markers.png). Re-fitting the same data checks numerical consistency. External biological replication is still needed.

Public data were deposited by Raue and colleagues under [GSE25941](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE25941) on [GPL570](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570). This is a secondary analysis. Code and documentation were developed with AI assistance.
