# Methods

## Benchmark construction

Complexes were drawn from the RCSB Protein Data Bank through its search and
data APIs. A structure was eligible if it was released after 2021-09-30,
the training cutoff for AlphaFold 3, so that no complex in the benchmark
could have been present in the model's training data. Further criteria:
exactly two protein polymer entities and exactly two deposited polymer
chains, no nucleic acid entities, and resolution 3.0 Å or better.

Of the two chains, the shorter was taken as the peptide and the longer as
the receptor. A complex was kept only if the peptide was 8 to 30 residues
and the receptor 50 to 450. Entries containing unknown residues (X) in
either chain, or non-standard residues as indicated by parenthesised codes
in the deposited one-letter sequence, were excluded. Where several entries
shared a receptor UniProt accession, only the first encountered was kept,
so that no protein contributes more than one complex.

Candidates were drawn in a seeded random order so the set is not biased
toward any region of the search results. The search returning the held-out
candidates additionally applied a server-side entity length filter of 8 to
30 residues, which narrowed 4,056 entries to 896 before the criteria above
were applied; this is a speed optimisation and does not change which
complexes qualify.

Ninety-nine complexes passed. Twenty-eight were used to fit thresholds and
seventy-one were held out. The split was decided by which search produced
the complex and was fixed before any held-out job was scored.

## Decoy construction

Each complex was paired with a sequence decoy: the same receptor, and a
peptide formed by shuffling the wild-type peptide's own residues. Length
and amino-acid composition are therefore identical, and only the order
differs. Shuffles were drawn from a seeded generator and redrawn until the
sequence shared at most 34% identity with the wild type at matching
positions. Across the benchmark the mean identity achieved was 0.150 and
the maximum 0.333.

One candidate, 7UE2, has the peptide PLPPLPPLPPLPPLPPLPP; no permutation of
a repeat of this kind can fall below the identity bound, and it was replaced
by the next qualifying complex from the same search. The identity rule and
the replacement procedure were fixed before the set was built.

Decoys serve as negative controls under the assumption that a scrambled
sequence does not bind the receptor. This is an easy negative, and the
limitation is discussed below.

## Structure prediction

All complexes and decoys were predicted with AlphaFold Server
(alphafoldserver.com), which returns five models per job. Every job
specified the receptor as the first protein chain and the peptide as the
second, one copy of each, with structure templates disabled and the model
seed fixed at 2026. No other settings were varied. Two hundred and
ninety-eight jobs were submitted in total; the analysis uses the 198 that
make up the 99 complete real/decoy pairs.

## Metrics

All metrics were computed from the files AlphaFold Server returns, and each
was averaged over the five models of a job before any comparison.

**ipSAE** follows Dunbrack (2025,
https://doi.org/10.1101/2025.02.10.637595). For each residue i of one chain,
the residues j of the other chain whose predicted aligned error PAE(i,j)
falls below a 10 Å cutoff are selected; the score for i is the mean of
1/(1 + (PAE(i,j)/d0)^2) over that selection, with the TM-score scaling
parameter d0 computed from the number of residues selected for that i rather
than from the chain lengths. Scores are computed in both directions and the
larger is taken, which is the symmetric "max" variant of the reference
implementation using its default per-residue d0; the variants normalising by
summed chain length or by the union of confident residues were not used. The
pairwise terms are formed from the PAE values themselves rather than from the
predicted error distributions, so only the standard AlphaFold Server output
files are required. The implementation here was written independently and its
definitions checked against those documented for the reference program at
https://github.com/dunbracklab/IPSAE.

**Pose convergence** is the mean pairwise root-mean-square deviation of the
peptide Cα atoms across the five models, after each model is superposed on
the receptor. It is the quantity meant when model agreement is used
informally as a confidence check. The worst pair is recorded separately.

**Interface residues** are receptor residues with any heavy atom within
5 Å of the peptide. **Interface consistency** is the number of residues at
the interface in all five models divided by the number at the interface in
at least one, so it is 1.0 when the five models agree on the contact set
and falls as they disagree.

**Contacts** are receptor-peptide residue pairs whose Cβ atoms, or Cα for
glycine, lie within 8 Å. **Interface pLDDT** is the mean pLDDT over
residues of either chain that take part in a contact. **Interface PAE** is
the mean predicted aligned error over contacting pairs, taken in both
directions.

**pDockQ** follows Bryant, Pozzati and Elofsson (2022,
https://doi.org/10.1038/s41467-022-28865-w): a logistic function of the mean
interface pLDDT multiplied by the logarithm of the contact count. The
constants used are L = 0.724, x0 = 152.611, k = 0.052 and b = 0.018, which
are those of the published correction
(https://doi.org/10.1038/s41467-022-29480-5), not the values printed in the
original methods section. **pDockQ2** follows Zhu et al. (2023,
https://doi.org/10.1093/bioinformatics/btad424), replacing the contact-count
term with the mean over contacts of 1/(1 + (PAE/d0)²) with d0 = 10 Å, and
using L = 1.31, x0 = 84.733, k = 0.075 and b = 0.005.

**ipTM**, **pTM**, the **ranking score**, **chain-pair ipTM** and
**chain-pair minimum PAE** are read directly from the summary confidence
files. For a two-chain job the chain-pair quantities are the off-diagonal
entry of the respective matrix.

## Threshold fitting and the held-out test

For every metric, a threshold was chosen on the 28 fitting complexes as the
value admitting the largest number of real complexes while admitting no
decoy. These thresholds, together with the pre-registered two-condition
rule ipSAE ≥ 0.50 and pose convergence ≤ 1.85 Å, were written to
`benchmark/frozen_thresholds.json` before any held-out complex was scored,
and were applied to the held-out set without modification. The analysis
code reads that file and does not refit.

## Exclusions

Two complexes in the fitting candidate list, 7DDM and 7RAF, were never
scored, leaving 28 fitting complexes.

7DDM was subsequently selected again by the held-out search. It was removed
from the held-out analysis because it had appeared in the fitting candidate
list. This is conservative: because it was never scored, it never
contributed to any threshold, and it could have been retained. The held-out
set is therefore reported as 71 complexes rather than 72.

Pairs missing either the real or the decoy job were excluded. Jobs with
duplicate names, which arise when a job is submitted twice, were counted
once.

## Statistics

Discrimination is reported as the area under the receiver operating
characteristic curve, computed from the Mann-Whitney U statistic, with real
complexes as positives and their matched decoys as negatives. Confidence
intervals and differences between metrics come from a bootstrap resampling
complexes rather than jobs, so that a complex and its decoy are always
drawn together; 4,000 resamples were used. A difference is reported as
significant when the 95% interval of the paired difference excludes zero.

Agreement between two metrics at a fixed operating point is compared with
McNemar's exact test on the complexes where their decisions differ. Because
two metrics at their own frozen thresholds may admit very different numbers
of decoys, such comparisons are made at matched false-positive budgets: the
threshold sweep reports, for each metric, the highest recall reachable while
admitting at most a given number of decoys.

Whether pose convergence adds information to an existing metric was assessed
by five-fold stratified cross-validation of a logistic regression on
standardised features, comparing the mean held-out AUC of a metric alone
against the same metric with pose convergence included.

## Pre-registration status

The split, the thresholds, the decoy rule and the exclusion rules were fixed
in advance. The comparison of covariates between the decoys that pose
convergence admits and those it rejects was carried out after the held-out
results were known; it is descriptive and is reported as such. Eleven
covariates were examined, and p-values should be read against that number.

## Data and code availability

All code, the benchmark definitions, the frozen thresholds and the result
tables are at https://github.com/krischinta-cloud/af-confidence-benchmark. The released version of that repository is archived at https://doi.org/10.5281/zenodo.25583263. The raw AlphaFold Server output archives
are deposited at https://doi.org/10.5281/zenodo.25583763. Figures regenerate from the committed result
tables with `code/make_figures.py` and `code/make_fig_redundancy.py`.
