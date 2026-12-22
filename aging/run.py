"""Run the full analysis from one pinned cohort. No API key required."""
import argparse
import json
import platform
from importlib.metadata import version
from pathlib import Path
import tempfile

import numpy as np
import pandas as pd
import statsmodels.api as sm

from .geo import (DATA, PANELS, RESULTS, URLS, acquire, annotation, read_matrix,
                  sha256, summarize_probes)
from .plots import plot_all
from .stats import (bh, design, fit, jackknife, overrepresentation, panel_scores,
                    pca, permutation_test)


def audit(expr, samples, de):
    """Cross-check independent fitting code on every preselected, measured marker."""
    checks = []
    for gene in sorted(set(sum(PANELS.values(), [])) & set(expr.index)):
        ref = sm.OLS(expr.loc[gene].to_numpy(), design(samples)).fit()
        hc = ref.get_robustcov_results(cov_type="HC3", use_t=True)
        target = [ref.params[1], ref.bse[1], ref.pvalues[1], *ref.conf_int()[1], hc.pvalues[1]]
        found = de.loc[gene, ["effect","se","p","ci_low","ci_high","hc3_p"]].to_numpy(float)
        np.testing.assert_allclose(found, target, rtol=1e-7, atol=1e-11)
        checks.append({"gene":gene,"max_abs_error":float(np.max(np.abs(found-target)))})
    return pd.DataFrame(checks)


def report(info, de, panel, checks, ora):
    sig = de[de.q < .05]
    lines = [
        "# Age-associated expression in human vastus lateralis",
        "", "GSE25941 · 36 independent biopsies · 15 young and 21 older adults",
        "", f"Of {len(de):,} tested genes, **{len(sig):,}** met BH q < 0.05. "
            f"{sum(sig.effect>0):,} had higher and {sum(sig.effect<0):,} lower adjusted expression in older adults.",
        "", "![Expression distributions and PCA](figures/qc_pca.png)",
        "", "## Three preselected marker panels", "",
        "The effect is the adjusted difference in mean within-gene z scores. "
        "Intervals use the linear model. The primary panel q values use 9,999 permutations within sex.",
        "", "| Panel | Genes | Effect | 95% CI | Permutation q | Same sign after omitting one donor |",
        "|---|---:|---:|---:|---:|---:|"
    ]
    for name, r in panel.iterrows():
        lines.append(f"| {name} | {int(r.n_genes)} | {r.effect:+.3f} | {r.ci_low:.3f} to "
                     f"{r.ci_high:.3f} | {r.perm_q:.4g} | {int(r.loo_same_sign)}/36 |")
    lines += ["", "![Panel scores](figures/panels.png)", "",
              "## Gene-level contrasts", "",
              "The top ten are ranked by raw p value for follow-up, including any that missed the FDR cutoff.",
              "", "| Gene | Adjusted log2 difference | 95% CI | BH q | HC3 q |", "|---|---:|---:|---:|---:|"]
    for g,r in de.head(10).iterrows():
        lines.append(f"| {g} | {r.effect:+.3f} | {r.ci_low:.3f} to {r.ci_high:.3f} "
                     f"| {r.q:.3g} | {r.hc3_q:.3g} |")
    lines += ["", "![Differential expression](figures/volcano.png)", "",
              "![Selected genes](figures/markers.png)", "",
              "## Diagnostics and interpretation", "",
              f"PC1 and PC2 explain {info['variance'][0]:.1%} and {info['variance'][1]:.1%} "
              "of centered gene-expression variance. No donors were removed.", "",
              f"Independent statsmodels fits agreed on {len(checks)} measured markers. "
              f"The largest absolute discrepancy was {checks.max_abs_error.max():.3g}. "
              f"{int((ora.q<.05).sum())} of six directional over-representation tests passed q < 0.05.", "",
              "Interpret the effects as age-group associations in bulk tissue. Differences in cell composition, "
              "activity, health or processing can contribute. The assay does not establish cell-level senescence, "
              "cytokine secretion, mitochondrial flux, individual aging trajectories or causation.", "",
              "See [methods](../docs/METHODS.md), [input hashes](run.json), [all tests](genes.csv) "
              "and [coverage](coverage.csv)."]
    return "\n".join(lines) + "\n"


def run(offline=False, out=RESULTS):
    paths, hashes = acquire(offline)
    samples, log_signal = read_matrix(paths["matrix"])
    expr, alt, mapping = summarize_probes(log_signal, annotation(paths["annotation"]))
    if len(expr) < 10000:
        raise ValueError("Unexpectedly few mapped genes. Inspect platform annotation.")
    pcs, variance = pca(expr)
    qc = samples.join(pcs)
    qc["median_log2"] = expr.median(axis=0)
    qc["iqr"] = expr.quantile(.75)-expr.quantile(.25)
    corr = expr.corr().to_numpy()
    np.fill_diagonal(corr, np.nan)
    qc["median_r"] = np.nanmedian(corr, axis=0)
    de = fit(expr, samples)
    checks = audit(expr, samples, de)
    de["n_probes"] = mapping.value_counts()
    de["alt_effect"] = (np.linalg.pinv(design(samples))[1] @ alt.to_numpy().T)
    de["unadjusted"] = (expr.loc[:, samples.age_group.eq("Old")].mean(axis=1)
                        - expr.loc[:, samples.age_group.eq("Young")].mean(axis=1))
    de = de.sort_values("p", kind="stable")
    scores, coverage = panel_scores(expr)
    panel = fit(scores, samples).join(jackknife(scores,samples))
    panel["n_genes"] = coverage.groupby("panel").measured.sum()
    panel["perm_p"] = permutation_test(scores, samples)
    panel["perm_q"] = bh(panel.perm_p)
    ora = overrepresentation(de)
    markers = coverage.loc[coverage.measured].set_index("gene")
    marker_stats = markers.join(de).join(jackknife(expr.loc[markers.index],samples))
    info = {"accession":"GSE25941", "platform":"GPL570", "inputs":URLS, "sha256":hashes,
            "panel_sha256":sha256(DATA/"panels.json"), "cohort_sha256":sha256(DATA/"cohort.csv"),
            "python":platform.python_version(),
            "packages":{p:version(p) for p in ["numpy","scipy","pandas","statsmodels","matplotlib"]},
            "n_samples":len(samples), "probes":len(log_signal), "mapped_probes":len(mapping),
            "tested_genes":len(de), "q_lt_0_05":int((de.q<.05).sum()),
            "variance":variance[:2].tolist(), "seed":25941, "permutations":9999,
            "contrast":"Older minus young, adjusted for sex", "scale":"log2(MAS5 signal + 1)"}
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        stage = Path(tmp)
        for name,table in {"samples":qc, "genes":de, "markers":marker_stats, "panels":panel,
                           "scores":scores.T, "coverage":coverage, "enrichment":ora,
                           "statsmodels_check":checks, "probe_map":mapping}.items():
            table.to_csv(stage/f"{name}.csv", index=name not in {"coverage","enrichment","statsmodels_check"})
        plot_all(stage/"figures",samples,expr,pcs,variance,de,panel,scores)
        (stage/"run.json").write_text(json.dumps(info, indent=2, allow_nan=False)+"\n")
        (stage/"REPORT.md").write_text(report(info, de, panel, checks, ora))
        for source in stage.rglob("*"):
            if source.is_file():
                dest = out/source.relative_to(stage)
                dest.parent.mkdir(parents=True, exist_ok=True)
                source.replace(dest)
    print((out/"REPORT.md").read_text())
    return info


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offline", action="store_true", help="Use existing gzip files only")
    run(parser.parse_args().offline)
