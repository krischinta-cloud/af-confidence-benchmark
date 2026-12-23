#!/usr/bin/env python3
"""
Regenerate the paper's figures from the result tables in results/.

  python3 code/make_figures.py

Writes figures/overfitting_holdout.png.  Needs numpy, pandas, matplotlib
and scipy.  Uses no data beyond what is committed here, so the figures can
be rebuilt without re-running any prediction.
"""
import pathlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu

ROOT = pathlib.Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"
FIGURES.mkdir(exist_ok=True)

# metric key -> (higher score means more likely a real complex, display name)
METRICS = {
    "pose":          (False, "pose convergence"),
    "ipae":          (False, "interface PAE"),
    "ipsae":         (True,  "ipSAE"),
    "pdockq2":       (True,  "pDockQ2"),
    "pae_min":       (False, "pair PAE min"),
    "iface_plddt":   (True,  "interface pLDDT"),
    "iptm":          (True,  "ipTM"),
    "ranking_score": (True,  "ranking score"),
    "pdockq":        (True,  "pDockQ"),
    "n_contacts":    (True,  "contact count"),
}
FOCAL, ORANGE, GREY = "pose convergence", "#C2410C", "#9CA3AF"


def load():
    hold = pd.read_csv(RESULTS / "holdout_jobs.csv")
    fit = pd.read_csv(RESULTS / "fitting_all_metrics.csv").merge(
        pd.read_csv(RESULTS / "fitting_pose_ipsae.csv")[["job", "ipsae", "pose"]],
        on="job")
    return fit, hold


def auc(df, col, higher_is_better):
    y = (df.kind == "real").values.astype(int)
    s = df[col].values.astype(float)
    s = s if higher_is_better else -s
    U, _ = mannwhitneyu(s[y == 1], s[y == 0], alternative="two-sided")
    return U / ((y == 1).sum() * (y == 0).sum())


def recall_at_fp(df, col, higher_is_better, max_fp):
    """Highest recall reachable while admitting at most max_fp decoys."""
    y = (df.kind == "real").values.astype(int)
    s = df[col].values.astype(float)
    s = s if higher_is_better else -s
    best = 0.0
    for t in np.unique(s):
        pred = s >= t
        if int((pred & (y == 0)).sum()) > max_fp:
            continue
        best = max(best, int((pred & (y == 1)).sum()) / y.sum())
    return best


def rank_table(fit, hold):
    rows = []
    for key, (hib, label) in METRICS.items():
        rows.append({"key": key, "metric": label,
                     "fit_recall0": recall_at_fp(fit, key, hib, 0),
                     "holdout_auc": auc(hold, key, hib)})
    D = pd.DataFrame(rows)
    D["fit_rank"] = D.fit_recall0.rank(ascending=False, method="min").astype(int)
    D["holdout_rank"] = D.holdout_auc.rank(ascending=False, method="min").astype(int)
    # metrics tied on a rank share its number but need their own row, or the
    # labels collide
    D = D.sort_values(["fit_rank", "holdout_auc"], ascending=[True, False])
    D["y_left"] = np.arange(1, len(D) + 1)
    D = D.sort_values(["holdout_rank", "fit_recall0"], ascending=[True, False])
    D["y_right"] = np.arange(1, len(D) + 1)
    return D.reset_index(drop=True)


def style():
    plt.rcParams.update({
        "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
        "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
        "axes.titlelocation": "left", "axes.titleweight": "normal",
        "axes.spines.top": False, "axes.spines.right": False,
        "xtick.direction": "out", "ytick.direction": "out",
        "savefig.dpi": 400, "savefig.bbox": "tight",
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def main():
    fit, hold = load()
    D = rank_table(fit, hold)
    D.to_csv(RESULTS / "rank_shift.csv", index=False)
    print(D[["metric", "fit_recall0", "fit_rank",
             "holdout_auc", "holdout_rank"]].to_string(index=False))

    style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 3.6),
                                   gridspec_kw={"width_ratios": [1.25, 1]})

    # panel a: rank when the thresholds were fitted vs rank on held-out data
    for _, r in D.iterrows():
        foc = r.metric == FOCAL
        col = ORANGE if foc else GREY
        ax1.plot([0, 1], [r.y_left, r.y_right], color=col, lw=2.4 if foc else 1.0,
                 zorder=3 if foc else 1, solid_capstyle="round")
        ax1.plot([0, 1], [r.y_left, r.y_right], "o", color=col,
                 ms=4.5 if foc else 3, zorder=3 if foc else 1)
        ax1.text(-0.04, r.y_left, f"{r.metric}  {r.fit_rank}", ha="right",
                 va="center", fontsize=7, color=ORANGE if foc else "0.35",
                 fontweight="bold" if foc else "normal")
        ax1.text(1.04, r.y_right, f"{r.holdout_rank}  {r.metric}", ha="left",
                 va="center", fontsize=7, color=ORANGE if foc else "0.35",
                 fontweight="bold" if foc else "normal")
    ax1.set_ylim(len(D) + 0.8, 0.2)
    ax1.set_xlim(0, 1)
    ax1.set_yticks([])
    ax1.set_xticks([0, 1])
    ax1.set_xticklabels(["28 pairs\nthreshold fitting", "71 pairs\nheld out"])
    ax1.set_title("Best on the fitting set,\nsecond worst held out")
    for s in ("top", "right", "bottom", "left"):
        ax1.spines[s].set_visible(False)
    ax1.tick_params(axis="x", length=0, pad=6)

    # panel b: each metric given its own best threshold in the held-out data
    budgets = [0, 3, 7, 10]
    for _, r in D.sort_values("holdout_auc", ascending=False).iterrows():
        foc = r.metric == FOCAL
        hib = METRICS[r.key][0]
        vals = [recall_at_fp(hold, r.key, hib, b) for b in budgets]
        ax2.plot(budgets, vals, "-o", color=ORANGE if foc else GREY,
                 lw=2.4 if foc else 1.0, ms=4.5 if foc else 3,
                 zorder=3 if foc else 1)
    ax2.text(0.45, 0.235, FOCAL, fontsize=7, color=ORANGE,
             fontweight="bold", ha="left", va="center")
    ax2.set_xlabel("decoys admitted (of 71)")
    ax2.set_ylabel("true binders found (of 71)")
    ax2.set_xticks(budgets)
    ax2.set_ylim(-0.02, 0.76)
    ax2.set_title("Lowest at every\noperating point")
    ax2.margins(x=0.08)

    for ax, letter, dx in ((ax1, "a", -0.30), (ax2, "b", -0.18)):
        ax.text(dx, 1.02, letter, transform=ax.transAxes, fontsize=10,
                fontweight="bold", va="bottom", ha="left")

    fig.tight_layout(w_pad=2.5)
    out = FIGURES / "overfitting_holdout.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"\n-> {out.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
