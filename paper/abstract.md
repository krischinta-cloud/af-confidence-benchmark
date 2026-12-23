# Abstract

Deciding which predicted peptide–protein complexes are worth believing rests
on confidence measures derived from the predictor's own output. Alongside
ipTM, pDockQ, pDockQ2 and ipSAE, a common informal check is whether the
models returned from repeated runs agree with one another, a practice also
recommended in the recent literature. We tested it.

We assembled 99 peptide–protein complexes released after AlphaFold 3's
training cutoff, paired each with a decoy formed by shuffling its own
peptide sequence so that length and composition were preserved, and computed
ten confidence measures from identical AlphaFold Server output. Thresholds
were fitted on 28 complexes at the point admitting no decoy, recorded before
the remaining 71 were scored, and applied without modification.

No threshold transferred intact. ipSAE retained perfect precision while its
recall fell from 0.321 to 0.099; pose convergence held its recall and
admitted 10 decoys having admitted none. The ranking of measures obtained on
28 complexes was close to reversed on the held-out 71, placing pose
convergence first on the fitting set and ninth of ten held out.

Pose convergence reached an area under the curve of 0.727 on held-out
complexes, below interface PAE at 0.805, ipSAE at 0.802 and ipTM at 0.784,
and it remained lowest when each measure was given its own best threshold at
matched false-positive budgets. It correlated with interface PAE at Spearman
rho +0.71 and did not improve classification when added to it. The decoys it
admitted were those AlphaFold placed most consistently, indicating that
replicate agreement reports whether a site accommodates a peptide
reproducibly rather than whether the peptide belongs there.

Confidence thresholds should be calibrated on the system at hand against
matched decoys rather than inherited from published values, and comparisons
of this kind need a held-out set: a 28-complex benchmark ranked the weakest
measure first.
