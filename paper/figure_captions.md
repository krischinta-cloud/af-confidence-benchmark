# Figure captions

**Figure 1. A 28-complex benchmark ranks the confidence measures almost
backwards.** (a) Each measure's rank among ten, by the recall it reaches on
the 28 fitting complexes while admitting no decoy (left) and by
threshold-free AUC on the 71 held-out complexes (right). Pose convergence,
highlighted, ranks first on the fitting set and ninth held out; interface
PAE moves from sixth to first. Measures tied on a rank share its number and
are drawn on separate rows. The two sides rank by different quantities —
recall at the operating point the thresholds were fitted to, and
threshold-free discrimination — because those are the quantity used for
selection and the quantity that tests it; panel b compares the same
quantity in both regimes. (b) Recall on the held-out complexes when every
measure is given its own best threshold chosen within those complexes, at
false-positive budgets of 0, 3, 7 and 10 decoys. Pose convergence is lowest
at every budget, so its ranking is not an artefact of a badly placed
threshold.

**Figure 2. Pose convergence duplicates the PAE signal, and what it detects
is reproducible placement.** (a) Mean area under the curve from five-fold
stratified cross-validation of logistic regression on the named measures,
over the 142 held-out jobs; the bar spans one standard deviation across
folds. Adding pose convergence to interface PAE, to ipSAE, or to interface
PAE with interface pLDDT does not raise the mean, and the fold-to-fold
spread is larger than any of the differences. Points rather than bars
because the axis does not start at zero. (b) Interface consistency — the
fraction of interface residues present in all five models — for the decoys
admitted at the frozen pose convergence threshold of 2.59 Å against those
rejected. Horizontal bars mark medians. Decoys that pass are those
AlphaFold places consistently, not those it places correctly
(Mann-Whitney p = 0.0001). This comparison was made after the held-out
results were known and is descriptive.

---

# Table captions

**Table 1. No frozen threshold transferred intact.** Each measure's cutoff
was placed on the 28 fitting complexes at the point admitting no decoy,
recorded before the held-out complexes were scored, and applied unchanged
to them. Recall on the fitting set is shown for comparison; precision and
the count of decoys admitted are on the 71 held-out complexes. The
ipSAE + pose gate is the two-condition rule registered in advance. Chain-pair
PAE min admitted nothing on the held-out set, so its precision is undefined.

**Table 2. Held-out discrimination, 71 complexes and their matched decoys.**
AUC is threshold-free, computed from the Mann-Whitney U statistic with real
complexes as positives. Confidence intervals come from 4,000 bootstrap
resamples drawn over complexes, so that a complex and its decoy are always
drawn together. The recall columns give the highest recall each measure
reaches on these complexes while admitting at most 0, 3 or 7 decoys, with
the threshold chosen within the held-out data; those columns are therefore
optimistic for every measure equally and are shown to compare measures at
matched specificity, not to estimate performance on new data.
