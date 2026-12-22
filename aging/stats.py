"""Model rows as outcomes and donors as independent observations."""
import numpy as np
import pandas as pd
from scipy import stats

from .geo import PANELS


def bh(p):
    p = np.asarray(p, dtype=float)
    if not np.isfinite(p).all() or (p < 0).any() or (p > 1).any():
        raise ValueError("Invalid p-values")
    return stats.false_discovery_control(p, method="bh")


def design(samples):
    x = np.column_stack([np.ones(len(samples)),
                         samples.age_group.eq("Old"), samples.sex.eq("M")]).astype(float)
    if np.linalg.matrix_rank(x) != 3 or len(x) <= 3:
        raise ValueError("Design is rank deficient")
    return x


def fit(features, samples):
    """Sex-adjusted old minus young contrast, classical SE and HC3 sensitivity."""
    if not features.columns.equals(samples.index):
        raise ValueError("Sample order mismatch")
    y = features.to_numpy(float).T
    x = design(samples)
    df = len(x) - x.shape[1]
    projection = np.linalg.pinv(x)
    beta = projection @ y
    residual = y - x @ beta
    scale = (residual**2).sum(axis=0) / df
    se = np.sqrt(scale * (projection[1] @ projection[1]))
    if np.any(se <= 1e-12) or not np.isfinite(se).all():
        raise ValueError("Degenerate outcome or missing values")
    t = beta[1] / se
    p = 2 * stats.t.sf(abs(t), df)
    margin = stats.t.ppf(.975, df) * se
    leverage = np.sum(x * projection.T, axis=1)
    robust_se = np.sqrt((projection[1] / (1 - leverage))**2 @ residual**2)
    robust_p = 2 * stats.t.sf(abs(beta[1] / robust_se), df)
    return pd.DataFrame(dict(effect=beta[1], se=se, ci_low=beta[1]-margin,
                             ci_high=beta[1]+margin, t=t, p=p, q=bh(p),
                             hc3_p=robust_p, hc3_q=bh(robust_p)), index=features.index)


def pca(expr):
    """Center each log-expression feature without variance scaling."""
    centered = expr.to_numpy().T
    centered = centered - centered.mean(axis=0)
    ev, vec = np.linalg.eigh(centered @ centered.T)
    ev, vec = np.maximum(ev[::-1], 0), vec[:, ::-1]
    # Orient signs deterministically for display.
    signs = np.sign(vec[np.abs(vec).argmax(axis=0), np.arange(len(ev))])
    scores = vec[:, :2] * signs[:2] * np.sqrt(ev[:2])
    return pd.DataFrame(scores, index=expr.columns, columns=["PC1","PC2"]), ev / ev.sum()


def panel_scores(expr, panels=PANELS):
    z = expr.sub(expr.mean(axis=1), axis=0).div(expr.std(axis=1), axis=0)
    scores, coverage = {}, []
    for name, members in panels.items():
        used = [g for g in members if g in expr.index]
        coverage.extend((name, g, g in used) for g in members)
        if len(used) < 0.6 * len(members):
            raise ValueError(f"Insufficient coverage for {name}: {used}")
        scores[name] = z.loc[used].mean(axis=0)
    table = pd.DataFrame(coverage, columns=["panel","gene","measured"])
    return pd.DataFrame(scores).T.rename_axis("panel"), table


def permutation_test(scores, samples, n=9999, seed=25941):
    """Shuffle age within sex, preserving group sizes and within-person correlation."""
    if not scores.columns.equals(samples.index):
        raise ValueError("Sample order mismatch")
    rng = np.random.default_rng(seed)
    x = design(samples)
    # Residualize the group indicator on intercept and sex (Frisch-Waugh-Lovell).
    r = x[:, 1].copy()
    strata = [np.flatnonzero(x[:, 2] == s) for s in (0, 1)]
    permuted = np.empty((n, len(r)))
    for idx in strata:
        r[idx] -= r[idx].mean()
        permuted[:, idx] = rng.permuted(np.tile(r[idx], (n, 1)), axis=1)
    y = scores.to_numpy().T
    observed = np.abs(r @ y)
    null = np.abs(permuted @ y)
    return (1 + (null >= observed - 1e-12).sum(axis=0)) / (n + 1)


def jackknife(features, samples):
    if not features.columns.equals(samples.index):
        raise ValueError("Sample order mismatch")
    x, y = design(samples), features.to_numpy().T
    estimates = []
    for i in range(len(x)):
        keep = np.arange(len(x)) != i
        estimates.append(np.linalg.lstsq(x[keep], y[keep], rcond=None)[0][1])
    betas = np.array(estimates)
    ref = np.linalg.lstsq(x, y, rcond=None)[0][1]
    return pd.DataFrame({"loo_min":betas.min(axis=0), "loo_max":betas.max(axis=0),
                         "loo_same_sign":(np.sign(betas) == np.sign(ref)).sum(axis=0)},
                        index=features.index)


def overrepresentation(de, panels=PANELS):
    """One-sided Fisher tests for hits by direction, with the tested genes as universe."""
    universe = set(de.index)
    rows = []
    for sign, direction in [(1, "higher"), (-1, "lower")]:
        hits = set(de.index[(de.q < .05) & (de.effect * sign > 0)])
        for name, genes in panels.items():
            pool = set(genes) & universe
            overlap = hits & pool
            p = stats.hypergeom.sf(len(overlap)-1, len(universe), len(pool), len(hits))
            rows.append(dict(panel=name, direction=direction, overlap=len(overlap),
                             members=len(pool), hits=len(hits), universe=len(universe),
                             genes=",".join(sorted(overlap)), p=p))
    result = pd.DataFrame(rows)
    result["q"] = bh(result.p)
    return result
