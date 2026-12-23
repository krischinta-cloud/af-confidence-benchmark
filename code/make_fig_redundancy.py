#!/usr/bin/env python3
"""
Why pose convergence fails: it carries no information the PAE-based metrics
do not already have, and the decoys it admits are the ones AlphaFold places
reproducibly.

  python3 code/make_fig_redundancy.py

Reads results/holdout_jobs.csv, writes results/redundancy_cv.csv and
figures/why_pose_fails.png.  Needs numpy, pandas, scipy, matplotlib and
scikit-learn.

Note on interpretation: the covariate comparison in panel b was not
pre-registered.  It is descriptive.  The cross-validation in panel a asks a
single pre-specified question -- does adding pose convergence to an existing
metric improve classification -- and is the stronger of the two.
"""
import pathlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline

ROOT = pathlib.Path(__file__).resolve().parent.parent
POSE_CUTOFF = 2.59          # the frozen threshold, from frozen_thresholds.json
SEED = 2026
ORANGE, GREY, DARK = "#C2410C", "#9CA3AF", "#374151"

FEATURE_SETS = {
    "interface PAE":        ["ipae"],
    "interface PAE + pose": ["ipae", "pose"],
    "ipSAE":                ["ipsae"],
    "ipSAE + pose":         ["ipsae", "pose"],
    "iPAE + iface pLDDT":   ["ipae", "iface_plddt"],
    "iPAE + pLDDT + pose":  ["ipae", "iface_plddt", "pose"],
    "pose alone":           ["pose"],
}


def cross_validated(H):
    y = (H.kind == "real").values.astype(int)
    cv = StratifiedKFold(5, shuffle=True, random_state=SEED)
    rows = []
    for name, cols in FEATURE_SETS.items():
        X = H[cols].astype(float).values
        aucs = []
        for tr, te in cv.split(X, y):
            m = make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000))
            m.fit(X[tr], y[tr])
            aucs.append(roc_auc_score(y[te], m.predict_proba(X[te])[:, 1]))
        rows.append({"features": name, "auc": float(np.mean(aucs)),
                     "sd": float(np.std(aucs)),
                     "has_pose": "pose" in cols and len(cols) > 1})
    return pd.DataFrame(rows)


def style():
    plt.rcParams.update({
        "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
        "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
        "axes.titlelocation": "left", "axes.titleweight": "normal",
        "axes.spines.top": False, "axes.spines.right": False,
        "savefig.dpi": 400, "savefig.bbox": "tight",
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def main():
    H = pd.read_csv(ROOT / "results" / "holdout_jobs.csv")
    R = cross_validated(H)
    R.to_csv(ROOT / "results" / "redundancy_cv.csv", index=False)
    print(R.to_string(index=False))

    dec = H[H.kind == "decoy"]
    fp = dec[dec.pose <= POSE_CUTOFF]["iface_consistency"].astype(float).values
    tn = dec[dec.pose > POSE_CUTOFF]["iface_consistency"].astype(float).values
    _, p = mannwhitneyu(fp, tn, alternative="two-sided")
    print(f"\ninterface consistency, decoys admitted (n={len(fp)}) "
          f"median {np.median(fp):.3f} vs rejected (n={len(tn)}) "
          f"median {np.median(tn):.3f}, p = {p:.4f}")

    style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 3.1),
                                   gridspec_kw={"width_ratios": [1.45, 1]})

    # panel a -- points, not bars, because the axis does not start at zero
    Rr = R.iloc[::-1].reset_index(drop=True)
    for i, r in Rr.iterrows():
        col = ORANGE if r.has_pose else GREY
        ax1.plot([r.auc - r.sd, r.auc + r.sd], [i, i], "-", color=col,
                 lw=1.4, alpha=0.55, solid_capstyle="butt", zorder=2)
        ax1.plot(r.auc, i, "o", color=col, ms=5.5, zorder=3)
    ax1.set_yticks(np.arange(len(Rr)))
    ax1.set_yticklabels(Rr.features)
    for t, h in zip(ax1.get_yticklabels(), Rr.has_pose):
        if h:
            t.set_color(ORANGE)
            t.set_fontweight("bold")
    ax1.set_xlabel("cross-validated AUC")
    ax1.set_xlim(0.60, 0.95)
    ax1.set_xticks([0.65, 0.75, 0.85, 0.95])
    ax1.set_title("Adding pose convergence\ndoes not help")
    ax1.margins(y=0.07)

    # panel b
    rng = np.random.default_rng(7)
    for i, vals, col in ((0, tn, GREY), (1, fp, ORANGE)):
        ax2.plot(i + rng.uniform(-0.11, 0.11, len(vals)), vals, "o",
                 color=col, ms=3.4, alpha=0.6, mew=0)
        ax2.plot([i - 0.22, i + 0.22], [np.median(vals)] * 2, "-",
                 color=DARK, lw=2.0, solid_capstyle="butt", zorder=4)
    ax2.set_xticks([0, 1])
    ax2.set_xticklabels([f"rejected\n(n={len(tn)})", f"admitted\n(n={len(fp)})"])
    ax2.set_xlim(-0.5, 1.5)
    ax2.set_ylim(-0.06, 1.12)
    ax2.set_ylabel("interface consistency")
    ax2.set_title("Decoys it admits are the ones\nplaced reproducibly")
    ax2.text(0.5, 1.07, f"p = {p:.4f}", fontsize=7, ha="center", color="0.3")

    for ax, letter, dx in ((ax1, "a", -0.34), (ax2, "b", -0.22)):
        ax.text(dx, 1.02, letter, transform=ax.transAxes, fontsize=10,
                fontweight="bold", va="bottom", ha="left")

    fig.tight_layout(w_pad=2.2)
    out = ROOT / "figures" / "why_pose_fails.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"\n-> {out.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
