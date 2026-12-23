# Commit order

The point of the sequence below is that `benchmark/frozen_thresholds.json`
is committed before any file derived from the held-out complexes. That is
the evidence the thresholds were fixed in advance; one big initial commit
destroys it.

Run these from the repository root, in order.

```bash
git init
git add README.md LICENSE LICENSE-DATA .gitignore COMMITS.md
git commit -m "Benchmark of AlphaFold confidence metrics: readme and licenses"

git add code/find_complexes.py code/find_complexes2.py
git commit -m "PDB search used to build the benchmark"

git add benchmark/complexes_fitting28.csv benchmark/benchmark_pairs.csv \
        benchmark/holdout_pairs.csv jobs/
git commit -m "Benchmark complexes and AlphaFold Server job definitions"

git add code/bench_score.py code/metrics.py code/af_submit_drafts.js
git commit -m "Scoring code: pose convergence, ipSAE and the competing metrics"

git add results/fitting_pose_ipsae.csv results/fitting_all_metrics.csv \
        results/fitting_metric_comparison.csv \
        results/fitting_recall_at_precision1.csv \
        figures/fig1_fitting_scatter.png figures/fig_fitting_recall.png
git commit -m "Scores on the 28 fitting complexes"

git add benchmark/frozen_thresholds.json
git commit -m "Freeze each metric's threshold on the 28 fitting complexes

Fixed before any held-out complex was scored. Each cutoff is the one
giving the highest recall while admitting no decoy. run_holdout.py reads
this file and does not refit."

git add code/run_holdout.py
git commit -m "Held-out scoring: applies the frozen thresholds unchanged"

git add results/holdout_jobs.csv results/holdout_summary.csv \
        results/holdout_verdict.csv
git commit -m "Scores on the 71 held-out complexes"

git add code/make_figures.py figures/overfitting_holdout.png
git commit -m "Figures: fitting rank against held-out rank"
```

Then create an empty repository on GitHub and push:

```bash
git branch -M main
git remote add origin https://github.com/<you>/<repo>.git
git push -u origin main
```

Commit dates can be altered, so this is evidence rather than proof. A
Zenodo deposit of the same files gives a timestamp you do not control,
and a DOI to cite. Do that once the paper is drafted.
