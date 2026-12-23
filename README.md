[![DOI](https://zenodo.org/badge/github/1509319779.svg)](https://doi.org/10.5281/zenodo.25583262)

# Confidence metrics for AlphaFold peptide–protein complexes: a held-out benchmark

A benchmark of 99 peptide–protein complexes, each paired with a
composition-matched scrambled decoy, used to test how well ten confidence
metrics separate real complexes from decoys — and whether the thresholds
people use for this transfer to complexes they were not chosen on.

Every complex was released after AlphaFold 3's training cutoff
(2021-09-30), so none of them could have been memorised.

## What it found

**Replicate pose agreement is a weak signal.** The spread between the five
models AlphaFold returns is widely used as an informal confidence check and is
recommended as one by Rennie and Oliver (2025,
https://doi.org/10.1098/rsif.2024.0886), who list replicates among their
confidence metrics and state that the RMSD between them can be used to
assess confidence. On held-out data it ranks 9th of
10 metrics (AUC 0.727, against 0.805 for interface PAE). A paired bootstrap
over the 71 held-out complexes puts it significantly below ipSAE
(p = 0.007), interface PAE (p = 0.006), pDockQ2 (p = 0.008) and ipTM
(p = 0.038).

This is not a badly placed threshold. Given its own best cutoff *inside*
the held-out data, pose convergence is still last at every false-positive
budget: 0.155 recall at zero decoys admitted, where interface PAE reaches
0.451.

**Thresholds do not transfer.** Each metric's cutoff was fixed on 28
complexes at the point where it admitted no decoy, then applied unchanged
to 71 new ones. Every one degraded. ipSAE's recall fell from 0.321 to
0.099; pose convergence went from admitting no decoys to admitting 10.

**It is redundant, not merely weak.** Pose convergence tracks the PAE
signal rather than adding to it: Spearman rho +0.71 with interface PAE and
-0.68 with interface pLDDT across all 142 jobs. In five-fold
cross-validation, interface PAE alone reaches AUC 0.803 and interface PAE
plus pose 0.798; ipSAE alone 0.799 and ipSAE plus pose 0.793. Adding it
makes both slightly worse, as a redundant noisy feature does. The spread
across folds is about 0.09, so the claim is that it shows no improvement,
not that it is proven useless.

**Its failure mode is reproducible placement, not correct placement.** Of
the 10 decoys it wrongly admits, what separates them from the 61 it rejects
is interface consistency: median 0.678 against 0.500, p = 0.0001. A groove
that grips any peptide of roughly the right size yields five converged
models whatever the sequence. That also explains why a single buried
substitution is invisible to it: the substitution does not change whether
the groove grips.

**Twenty-eight pairs cannot rank metrics.** The fitting set ranked pose
convergence 1st and interface PAE 6th. Held out, that order is almost
exactly reversed. Selecting a winner on a benchmark of this size recovers
noise.

## Layout

```
benchmark/   frozen_thresholds.json   cutoffs fixed before the held-out set was scored
             benchmark_pairs.csv      all 99 complexes and which split each is in
             complexes_fitting28.csv  the fitting candidates, with sequences
             holdout_pairs.csv        the 71 held-out complexes
code/        find_complexes.py        PDB search: post-cutoff two-chain complexes
             find_complexes2.py       the search as used, with the peptide-length filter
             bench_score.py           ipSAE, pose convergence, interface residues
             metrics.py               ipTM, pDockQ, pDockQ2, interface PAE, and the rest
             run_holdout.py           scores a folder of result archives, applies the
                                      frozen thresholds, writes the summary
             make_figures.py          rebuilds the rank figure from results/ alone
             make_fig_redundancy.py   the cross-validation and failure-mode figure
             af_submit_drafts.js      browser helper for submitting AlphaFold Server jobs
jobs/        *.json                   AlphaFold Server job definitions
results/     fitting_*.csv            per-job scores and comparisons, 28 pairs
             holdout_*.csv            per-job scores and the held-out verdict, 71 pairs
figures/     *.png
```

## Reproducing

The result tables and figures rebuild from what is committed here:

```bash
python3 -m pip install numpy pandas scipy matplotlib scikit-learn biopython
python3 code/make_figures.py
python3 code/make_fig_redundancy.py
```

Rebuilding from raw predictions needs the AlphaFold Server output archives,
which are too large for this repository. With those in a folder:

```bash
python3 code/run_holdout.py --zips /path/to/archives
```

Regenerating the benchmark from scratch queries the PDB:

```bash
python3 code/find_complexes2.py
```

Criteria: released after 2021-09-30, exactly two protein entities and two
chains, no nucleic acids, resolution ≤ 3.0 Å, peptide 8–30 residues,
receptor 50–450, no non-standard residues, no unknown residues, and one
complex per receptor UniProt accession.

Decoys are the peptide's own amino acids shuffled with a seeded generator,
keeping length and composition identical, rejected and redrawn until
sequence identity to the wild type is ≤ 34%. One candidate (7UE2, a
polyproline repeat) could not meet that bound under any shuffle and was
replaced; the exclusion rule was fixed before the set was built.

## How the thresholds were fixed

`benchmark/frozen_thresholds.json` holds, for every metric, the cutoff that
gave the highest recall while admitting no decoy on the 28 fitting
complexes. It was written before any held-out job was scored, and it is
committed here on its own, ahead of anything derived from the held-out
data, so the order is checkable in the commit history.

`run_holdout.py` reads that file and never refits. The held-out numbers are
what those cutoffs do on complexes they were not chosen on.

## Notes on the data

Two complexes in `complexes_fitting28.csv` (7DDM, 7RAF) appear in the
candidate list but were never scored, leaving 28 fitting pairs.

7DDM was later selected again for the held-out set. It was excluded from
the held-out analysis because it appeared in the fitting candidate list,
which is conservative: it never contributed to a threshold, so it could
have been kept. The analysis reports 71 held-out pairs rather than 72 for
that reason.

Job definitions for held-out parts 1, 2, 4 and 5 are not yet in `jobs/`;
`benchmark/holdout_pairs.csv` lists every held-out complex, and the
sequences can be recovered from the PDB with `find_complexes2.py`.

## Limitations

Scrambled sequences are an easy negative. A shuffled peptide is implausible
in ways beyond not binding, so these numbers are an upper bound on what any
of these metrics would achieve against plausible non-binders.

The analysis behind `why_pose_fails.png` panel b was not pre-registered and
is descriptive. The cross-validation in panel a asks one pre-specified
question and is the stronger result.

There is no experimental validation. Labels come from whether a complex was
solved and deposited, not from measured affinity.

One predictor. Everything here is AlphaFold Server output; Boltz, Chai and
AlphaFold2-Multimer may behave differently.

## License

Code under MIT (`LICENSE`). Benchmark tables and results under CC BY 4.0
(`LICENSE-DATA`). Structures are from the RCSB PDB and carry their own
terms.
