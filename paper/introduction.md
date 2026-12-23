# Introduction

Structure prediction now produces models of peptide–protein complexes faster
than anyone can test them. The limiting step is no longer generating a model
but deciding which models mean anything, and that decision rests on
confidence measures derived from the predictor's own output.

Several are in use. AlphaFold reports ipTM, an interface form of the
predicted TM-score. [Bryant 2022](https://doi.org/10.1038/s41467-022-28865-w)
introduced pDockQ, a logistic function of the mean interface pLDDT scaled by
the logarithm of the contact count, fitted to predict DockQ; the fitted
constants were corrected shortly after publication
([Bryant 2022 correction](https://doi.org/10.1038/s41467-022-29480-5)).
[Zhu 2023](https://doi.org/10.1093/bioinformatics/btad424) extended it to
pDockQ2, replacing the contact-count term with a TM-style transform of the
interface predicted aligned error.
[Dunbrack 2025](https://doi.org/10.1101/2025.02.10.637595) (not read in full)
introduced ipSAE, which restricts the interface score to residue pairs whose
predicted aligned error passes a cutoff and recomputes the TM-score scaling
parameter from the number of pairs that pass, so that disordered regions and
accessory domains no longer depress the score.

Alongside these there is a practice rather than a metric: running the
predictor several times and asking whether the models agree. AlphaFold
Server returns five models per job, and their mutual spread is widely used
as an informal check. It is also a published recommendation.
[Rennie and Oliver 2025](https://doi.org/10.1098/rsif.2024.0886) list
replicates in their table of confidence metrics, alongside pLDDT, PAE and
pTM, describing them as "repeated computations of the predicted model
(typically 1−5)" and giving the criterion that "replicates should
superimpose". They state that "the RMSD of these computational replicates
can be used to provide additional assessment of the confidence", applied
either locally, between domains, or across whole models. The same review
notes that a metric based on agreement in predicted contacts between
replicate models has been developed.

The appeal is obvious. Agreement between runs needs no fitted constants, no
reference structure and no assumption about what a good interface looks
like. It is also, unlike the scores above, not something the predictor
reports about itself.

Whether it works has not been established. Two gaps stand out.

First, these measures have not been compared against each other on peptide
complexes the predictor could not have memorised, with matched negative
controls. Work on discriminating genuine complexes from decoys has
concentrated on protein–protein pairs
([Mischley 2026](https://doi.org/10.7554/eLife.98179)) (not read in full),
and work on peptide complexes specifically has addressed the false-positive
rate in model selection without including replicate agreement among the
measures tested
([Dai 2025](https://doi.org/10.1038/s42004-025-01727-4)) (not read in full).
Ensemble agreement has been examined for peptides, but as a different
quantity. [Vosbein 2024](https://doi.org/10.1021/acschembio.4c00418)
generated 100 models of two peptides competing for one ubiquitin site and
counted how many placed each peptide in the groove; that count reproduced
an experimental alanine scan exactly and resolved differences below
1 kJ/mol. The readout is occupancy in a competition between candidates, not
the spread among models of a single complex, and no replicate RMSD was
computed. The measure recommended for confidence assessment has therefore
not itself been tested.

Second, the thresholds attached to these measures travel between papers
without being checked. A cutoff is fitted on one set of complexes and
quoted, then applied elsewhere to systems it was never calibrated on. How
much is lost in that move has not been quantified for any of them.

We address both. We assembled 99 peptide–protein complexes released after
AlphaFold 3's training cutoff, paired each with a decoy formed by shuffling
its own peptide sequence so that length and composition are preserved, and
computed ten confidence measures from identical output. Twenty-eight
complexes were used to place a threshold for every measure at the point
admitting no decoy; those thresholds were recorded before the remaining 71
complexes were scored, and applied to them without modification.

Three results follow. No threshold transferred intact. The ranking of
measures obtained on 28 complexes is close to reversed on the held-out 71,
placing the weakest measure first. And replicate pose agreement is the
weakest of the confidence measures tested, carrying no information that the
PAE-derived scores do not already hold, because what it detects is whether
a site accommodates a peptide reproducibly rather than whether the peptide
belongs there.
