# Pre-registration: swapped-receptor decoy arm

Written and committed **before any swapped-receptor job was scored**. The
thresholds used here are the ones already in `benchmark/frozen_thresholds.json`,
fitted on the 28-complex set and frozen before the held-out set was scored. They
are **not** refitted for this arm.

## Why this arm exists

The held-out benchmark reported in `paper/results.md` pairs each real
peptide–receptor complex with a decoy whose peptide is a composition-matched
shuffle of the real peptide. A shuffled peptide is a weak negative: it usually
has no binding partner anywhere. The reported AUCs therefore answer a narrow
question — can a confidence metric tell a real peptide from a nonsense string?

The question that matters for screening is harder: can a metric tell a peptide
that belongs at this site from a peptide that binds somewhere else? This arm
asks that.

## Design

The arm covers the **136 non-redundant complexes** of the pooled benchmark: the
50 held-out complexes that survive the redundancy audit in
`benchmark/redundancy.json`, plus the 86 of the expansion set.

Each receptor is paired with a peptide taken from a *different* complex in the
same set. Real and swapped jobs therefore differ only in the identity of the
peptide chain, exactly as real and scrambled jobs do.

Assignment is a seeded perfect matching on the graph of permitted pairs,
subject to these constraints:

1. No receptor keeps its own peptide.
2. The donor complex's receptor and the recipient receptor share no UniProt
   accession.
3. The donor complex's receptor and the recipient receptor share no Pfam or
   InterPro family annotation.
4. Peptide lengths within a pair differ by at most 5 residues, so that any
   difference between the real and swapped arms cannot be attributed to
   peptide length.
5. The swapped peptide is at most 34% identical to the real one — the same
   bound the scrambled decoys had to clear.

Constraint 3 is satisfied automatically for every possible pairing here, since
all 136 receptors were selected to be mutually non-redundant at a 4-mer
containment below 0.05 (the observed worst pair is 0.0492). That is a stronger
guard than the family annotation alone, and it is why no pairing had to be
relaxed: every receptor had at least 28 permitted donors.

The assignment is produced by `code/make_swap_set.py` with seed 2026 and is
recorded in `benchmark/swap_pairs.csv` before any job is submitted.

Prediction settings match the rest of the benchmark: AlphaFold Server, model
seed 2026, structure templates disabled, five models per job.

## Analysis plan

Scoring uses `code/metrics.py` unchanged — the same eleven metrics plus the
pose-convergence measure and the composite gate.

**Primary outcome.** Area under the ROC curve for real versus swapped, per
metric, with 95% confidence intervals from a 4,000-resample bootstrap paired
over complexes (a complex contributes its real and its swapped job together).

**Secondary outcomes.**

- Recall at matched false-positive budgets of 0, 3 and 7 admitted swapped
  decoys, with the threshold chosen inside this arm.
- Transfer of the frozen thresholds: recall and number of swapped decoys
  admitted at each cutoff in `frozen_thresholds.json`, reported in the same form
  as Table 1.
- Paired difference in AUC between the swapped arm and the scrambled arm, per
  metric, over the complexes present in both, with a bootstrap confidence
  interval and a McNemar exact test on the matched-specificity calls.

## Prediction, stated in advance

Recorded so that the result cannot be narrated after the fact:

- Metric AUCs will fall relative to the scrambled arm. On the pooled 136 the
  strongest metrics (ipTM, ranking score, ipSAE) sit at 0.75 against scrambled
  decoys; the expected landing range against swapped decoys is **0.62 to
  0.70**.
- A fall to near 0.55 — metrics unable to distinguish a peptide that belongs
  from one that binds elsewhere — is considered possible and would be reported
  as the headline.
- No meaningful change (AUC within the scrambled arm's confidence interval)
  would be reported as a robustness check and nothing more.

The ranking of metrics is expected to be broadly preserved, with interface PAE,
ipSAE and pDockQ2 near the top. Pose convergence is expected to remain near the
bottom and to degrade at least as much as the others, since the mechanism
established in `paper/discussion.md` — that it measures whether a site
accommodates a peptide reproducibly, not whether the peptide belongs — predicts
that a well-accommodated foreign peptide will converge just as tightly.

## Known limitation, acknowledged in advance

Short peptide motifs are promiscuous. Excluding shared receptor families lowers
the chance that a swapped pair binds for real, but it cannot rule it out. Any
swapped pair scoring above the frozen high-confidence cutoffs will be reported
individually rather than quietly counted as a false positive, and the
possibility that it is a genuine interaction will be stated.

## What is fixed at the time of writing

- `benchmark/frozen_thresholds.json` — unchanged, no refitting.
- `benchmark/swap_pairs.csv` — the assignment, fixed before submission.
- `code/metrics.py` — unchanged.
- The outcomes and the prediction above.
