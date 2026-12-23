# Linking the expression results to published evidence

The literature input is a curated set of four PubMed records. The compact notes in [evidence.json](../data/evidence.json) are paraphrases. No raw abstract text is redistributed. This is a focused review with selective coverage. None of these studies is an independent statistical rerun of this analysis.

| Observation in GSE25941 | Relevant study | What the comparison supports | What remains uncertain |
|---|---|---|---|
| CDKN1A was higher in the older group, while CDKN2A was inconclusive. | [PMID 36147777](https://pubmed.ncbi.nlm.nih.gov/36147777/) | Mouse and human muscle data support the idea that different cell compartments can exhibit different arrest-associated markers. | The experimental intervention involved mice. Bulk tissue cannot identify a senescent cell, and CDKN2A isoforms require care. |
| A CDKN1A signal survived both error models. | [PMID 36516485](https://pubmed.ncbi.nlm.nih.gov/36516485/) | Human bulk and single-nucleus analyses provide context for the p21-related result. | Frailty was part of the published comparison. The current contrast is only age group adjusted for sex. |
| The inflammation panel did not pass correction despite a higher C1QB signal. | [PMID 38379415](https://pubmed.ncbi.nlm.nih.gov/38379415/) | Inactivity and inflammation may contribute to differences in muscle expression. | Joint disease, physical activity, cell composition and circulating cytokines were not modeled here. |
| The respiratory-chain panel was lower in older participants. | [PMID 16789832](https://pubmed.ncbi.nlm.nih.gov/16789832/) | Earlier work reports a concordant direction for electron transport transcripts in human muscle and mentions complement-related expression. | The study's gene sets and design differ. Transcript abundance cannot quantify ATP production or oxygen consumption. |

## How to audit one result

1. Run `python -m aging.literature CDKN1A` and compare the numbers to [markers.csv](../results/markers.csv).
2. Read the linked studies. Separate which organism, cell type and assay contributed each observation. Check that the same marker or pathway was assessed.
3. If a live note is generated, review every statement for direction, unsupported causality, species extrapolation and unmentioned uncertainty. The parser checks fields and PMIDs. It cannot prove that a sentence is supported by an article.
4. Record the disposition and source location in [the review template](review_template.csv). Reject unsupported statements. Keep numeric results from the analysis itself.

## Example interpretation written from the evidence

CDKN1A expression was higher in the older group after sex adjustment. The broader marker panel was inconclusive after correction. Cell-type heterogeneity, reported in the studies above, is a possible explanation. A useful next analysis would test whether the signal remains within matched muscle cell types in an independent single-nucleus dataset.
