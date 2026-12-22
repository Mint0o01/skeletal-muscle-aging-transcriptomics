"""Publication-oriented figures. No remote calls or manual editing."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
from .geo import PANELS

TEAL, RUST, INK, GREY = "#00796E", "#C24D27", "#183043", "#90A5B6"
PALETTE = {"Young":TEAL, "Old":RUST}
LABELS = {"senescence":"Senescence markers", "inflammation":"Inflammatory signaling",
          "respiratory_chain":"Respiratory chain"}
plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":10,
                     "axes.spines.top":False, "axes.spines.right":False,
                     "axes.labelcolor":INK, "text.color":INK, "axes.titleweight":"bold",
                     "axes.titlecolor":INK, "axes.edgecolor":"#BAC8CF", "axes.titlepad":12})


def save(fig, path):
    fig.savefig(path, dpi=165, bbox_inches="tight", facecolor="white", pad_inches=.24)
    plt.close(fig)


def plot_all(out, samples, expr, pcs, variance, de, panels, scores):
    out.mkdir(parents=True, exist_ok=True)
    order = samples.sort_values(["age_group","sex","participant"], ascending=[False,True,True])
    fig, (a,b) = plt.subplots(1, 2, figsize=(11,4.3), layout="constrained")
    boxes = a.boxplot(expr[order.index].to_numpy(), patch_artist=True,
                      showfliers=False, widths=.68, medianprops={"color":INK},
                      whiskerprops={"color":GREY}, capprops={"color":GREY})
    for box, group in zip(boxes["boxes"], order.age_group):
        box.set(facecolor=PALETTE[group], edgecolor="none", alpha=.8)
    a.set(xticks=[8,26], xticklabels=["Young (15)","Older (21)"],
          ylabel="Gene-level log2(signal + 1)")
    a.set_title("A   Expression distributions", loc="left")
    for (age,sex), group in samples.groupby(["age_group","sex"]):
        v = pcs.loc[group.index]
        b.scatter(v.PC1, v.PC2, marker="o" if sex=="F" else "^", s=54,
                  color=PALETTE[age], ec="white", lw=.7, label=f"{age} · {sex}")
    b.set(xlabel=f"PC1 ({variance[0]:.1%})", ylabel=f"PC2 ({variance[1]:.1%})")
    b.set_title("B   Variation across biopsies", loc="left")
    b.legend(frameon=False, fontsize=8, ncol=2, loc="best")
    save(fig, out/"qc_pca.png")

    fig, ax = plt.subplots(figsize=(8,5))
    for color, m, label in [(GREY,de.q>=.05,"q ≥ 0.05"),(TEAL,(de.q<.05)&(de.effect<0),"Lower in older"),
                             (RUST,(de.q<.05)&(de.effect>=0),"Higher in older")]:
        v = de.loc[m]
        ax.scatter(v.effect, -np.log10(v.q.clip(lower=1e-300)), s=9, lw=0,
                   alpha=.52, color=color, label=f"{label}  ({len(v):,})")
    ax.axhline(-np.log10(.05), ls="--", lw=1, c=INK)
    ax.axvline(0, lw=.65, c=GREY)
    ax.legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(1,1))
    ax.set(xlabel="Sex-adjusted difference in log2(signal + 1)  ·  older minus young",
           ylabel="−log10(BH-adjusted p)")
    ax.set_title("Age-group associations across measured genes", loc="left")
    save(fig, out/"volcano.png")

    fig, ax = plt.subplots(figsize=(9,8))
    genes = [g for names in PANELS.values() for g in names if g in expr.index]
    mat = expr.loc[genes,order.index]
    z = mat.sub(mat.mean(axis=1),axis=0).div(mat.std(axis=1),axis=0)
    cmap = LinearSegmentedColormap.from_list("contrast",[TEAL,"#F7F7F2",RUST])
    h = ax.imshow(z, cmap=cmap, aspect="auto", vmin=-2.5,vmax=2.5, interpolation="nearest")
    ax.set(yticks=np.arange(len(z)), yticklabels=genes, xticks=[3.5,11,20,30.5],
           xticklabels=["Young · F","Young · M","Older · F","Older · M"])
    ax.tick_params(axis="y", labelsize=8, length=0)
    for x in (7.5,14.5,25.5):
        ax.axvline(x, c="white",lw=2)
    j=0
    for name, members in PANELS.items():
        j += sum(g in genes for g in members)
        ax.axhline(j-.5,c="white",lw=2)
    ax.set_title("Selected transcripts across 36 participants", loc="left")
    fig.colorbar(h, ax=ax, fraction=.035, pad=.03, label="Within-gene z score (clipped at ±2.5)")
    save(fig, out/"markers.png")

    fig, axes = plt.subplots(1,3,figsize=(11,4.1), sharey=True, layout="constrained")
    for ax, (name, row) in zip(axes, panels.iterrows()):
        for i, age in enumerate(["Young","Old"]):
            vals = scores.loc[name, samples.index[samples.age_group==age]].sort_values()
            jitter = np.random.default_rng(42+i).uniform(-.14,.14,len(vals))
            ax.scatter(i+jitter, vals, color=PALETTE[age], s=30, alpha=.85, lw=0)
            ax.hlines(vals.mean(),i-.22,i+.22,color=INK,lw=2)
        ax.set(xticks=[0,1], xticklabels=["Young","Older"], xlim=(-.48,1.48))
        ax.set_title(LABELS[name], loc="left", fontsize=11)
        ax.set_xlabel(f"Adjusted Δ {row.effect:+.2f}   ·   permutation q {row.perm_q:.3g}", fontsize=9)
        ax.axhline(0, c=GREY, zorder=0, lw=.6,ls="--")
    axes[0].set_ylabel("Mean of within-gene z scores")
    save(fig, out/"panels.png")
