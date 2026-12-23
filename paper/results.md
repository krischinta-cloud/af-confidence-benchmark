# Results

## Thresholds fitted on 28 complexes do not transfer

Each metric's cutoff was placed on the 28 fitting complexes at the point
admitting the most real complexes while admitting no decoy, and applied
unchanged to the 71 held-out complexes (Table 1). Every metric lost ground.

Pose convergence, fitted at 2.59 Å, had admitted no decoy among the 28; on
the held-out complexes it admitted 10 of 71, and its precision fell from
1.00 to 0.79. ipSAE fell furthest in recall, from 0.321 to 0.099, retaining
perfect precision but finding only 7 of 71 real complexes. The chain-pair
minimum PAE threshold, fitted at 0.782 Å, admitted nothing at all on the
held-out set.

The ranking score, ipTM and chain-pair ipTM kept perfect precision, but
their recall fell by between 0.08 and 0.17. No metric transferred without
loss in at least one direction.

The pre-registered two-condition rule, ipSAE ≥ 0.50 and pose convergence
≤ 1.85 Å, admitted 26 of 71 real complexes and 3 decoys, for a precision of
0.897 against the 1.00 it achieved during fitting.

## Twenty-eight complexes rank metrics almost backwards

Ranking the ten metrics by their fitting recall and again by threshold-free
AUC on the held-out complexes reverses most of the order (Figure 1a). Pose
convergence ranks first during fitting and ninth of ten held out. Interface
PAE moves the other way, sixth to first. pDockQ2 and chain-pair PAE min,
which during fitting admitted only 3 and 2 real complexes respectively and
looked close to useless, rank third and fourth.

Selecting a best metric on a benchmark of this size therefore recovers
noise. The fitting set is not small by the standards of this literature,
which makes the result worth stating plainly.

## Pose convergence is the weakest of the confidence metrics

On the held-out complexes, pose convergence reaches an AUC of 0.727
(95% CI 0.665 to 0.794), ahead only of raw contact count. Interface PAE
leads at 0.805 (0.736 to 0.866), followed by ipSAE at 0.802, pDockQ2 at
0.802 and chain-pair PAE min at 0.800 (Table 2).

Because every metric scores the same 99 complexes, differences were
assessed by a bootstrap resampling complexes rather than jobs. Pose
convergence is significantly below interface PAE (difference −0.077, 95% CI
−0.129 to −0.021, p = 0.006), ipSAE (−0.075, p = 0.007), pDockQ2 (−0.074,
p = 0.008), chain-pair PAE min (−0.073, p = 0.009), interface pLDDT
(−0.069, p = 0.025) and ipTM (−0.057, p = 0.038). It is above contact count
(+0.219, p < 0.001). The difference from pDockQ and the ranking score does
not reach significance at this sample size.

This is not an artefact of a badly placed threshold. Allowing every metric
its own best cutoff chosen within the held-out data, pose convergence is
lowest at every false-positive budget examined (Figure 1b): 0.155 recall
when no decoy may be admitted, against 0.451 for interface PAE and 0.479
for the ranking score; 0.380 at three decoys and 0.507 at seven, lowest in
both cases.

With both metrics allowed exactly ten decoys, interface PAE recovers 48 of
71 real complexes and pose convergence 39. Fourteen complexes are found by
interface PAE alone and five by pose convergence alone (McNemar exact
p = 0.064).

## Pose convergence carries no information the PAE metrics lack

Across all 142 jobs, pose convergence correlates with interface PAE at
Spearman rho +0.706 (p = 1.1 × 10⁻²²), with interface pLDDT at −0.679 and
with ipSAE at −0.684. It is tracking the same signal.

Adding it to an existing metric does not improve classification
(Figure 2a). In five-fold stratified cross-validation, interface PAE alone
reaches a mean held-out AUC of 0.803 and interface PAE with pose
convergence 0.798; ipSAE alone 0.799 and ipSAE with pose convergence 0.793;
interface PAE with interface pLDDT 0.804, and 0.802 with pose convergence
added. Pose convergence alone reaches 0.717. The spread across folds is
approximately 0.09, so the result is that pose convergence shows no
improvement over the metrics already available, not that its contribution
is demonstrably zero.

## What it measures is reproducible placement, not correct placement

The ten decoys admitted at the frozen pose threshold are distinguished from
the 61 rejected by how consistently AlphaFold places them. Interface
consistency, the fraction of interface residues present in all five models,
has a median of 0.678 among the admitted decoys against 0.500 among the
rejected (Mann-Whitney p = 0.0001, Figure 2b). ipTM is also higher among
the admitted decoys, 0.638 against 0.460 (p = 0.003). Of eleven covariates
examined, these two remain significant after accounting for the number of
comparisons; interface pLDDT (p = 0.025) does not.

A binding groove that accommodates a peptide of roughly the right size
yields five converged models whether or not the sequence is the one that
belongs there. Pose convergence registers that the site holds a peptide
reproducibly; it does not register whether the peptide is correct.

This analysis was carried out after the held-out results were known and is
descriptive. The cross-validation of the preceding section tests a single
pre-specified question and is the stronger of the two results.
