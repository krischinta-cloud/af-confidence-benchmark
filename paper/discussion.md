# Discussion

## Replicate agreement is not an independent check

The appeal of model agreement is that it appears to come from outside the
predictor's own self-assessment. Five runs either converge or they do not,
and no fitted constant is involved. That intuition is wrong here. Pose
convergence correlates with interface predicted aligned error at Spearman
rho +0.71 and adds nothing to it in cross-validation. It is a second
reading of the same signal, taken with more noise.

Why it should be noisier is not mysterious. Interface PAE is an estimate the
network makes across every residue pair at the interface; pose convergence
summarises five sampled outcomes into one number. The sample is small, and
the quantity it estimates is one the network already reports more directly.

The failure mode is more interesting than the ranking. The decoys that slip
through are the ones AlphaFold places consistently, with a median interface
consistency of 0.678 against 0.500 for those it rejects. Convergence
therefore reports that a site accommodates a peptide of roughly the right
size in a reproducible way. Whether the peptide is the one that belongs
there is a different question, and not the one being answered.

This reading also accounts for an observation that otherwise sits awkwardly.
In a separate experiment on the same system, a single buried aspartate
substitution — a change that abolishes binding — left pose convergence
unmoved while ipSAE registered it. A point substitution does not alter
whether the groove grips a peptide, so a measure sensitive only to
reproducible placement cannot see it.

Our result stands against the recommendation in
[Rennie and Oliver 2025](https://doi.org/10.1098/rsif.2024.0886), who list
replicates among confidence metrics and propose the RMSD between them as a
further assessment. We do not dispute that converged models are more
trustworthy than divergent ones; pose convergence does separate real
complexes from decoys well above chance. The claim we make is narrower and
practical: when the PAE-derived scores are already in hand, replicate
agreement adds nothing, and on its own it is the weakest of the measures
tested.

It does not, we think, conflict with
[Vosbein 2024](https://doi.org/10.1021/acschembio.4c00418), although the two
are easily read as opposed. That work reports that large AlphaFold ensembles
resolve single-residue changes, which is the opposite of what we find for
point substitutions. The quantities differ. Vosbein and colleagues generate
100 models of two peptides competing for one site and count how many place
each peptide in the groove, a readout that required a decoy binding site —
a second ubiquitin carrying an Ile44 to Ser substitution — to stop the
displaced peptide from occupying a secondary hydrophobic patch. Their
measure is occupancy under competition, scored against a rival candidate.
Ours is the spread among models of a single complex, scored against a
threshold. They compute no replicate RMSD anywhere.

The two results are consistent with a single reading: AlphaFold's sampling
carries fine-grained information about relative affinity, recoverable when
two candidates are made to compete for one site, and not recoverable from
how tightly the models of one complex agree. If so, the useful experiment is
competition rather than convergence, and our result bounds what convergence
alone can deliver rather than contradicting theirs.

## Thresholds should be recalibrated, not inherited

Every threshold we fixed lost ground when moved to new complexes, in recall,
in precision, or both. ipSAE kept perfect precision while finding 7 of 71
real complexes, down from a fitted recall of 0.321. Pose convergence held
its recall and lost its precision, admitting 10 decoys where it had admitted
none.

The practical consequence is that a cutoff quoted in a paper describes that
paper's complexes. Applying it to a new receptor family, a different peptide
length range, or output from a different predictor gives performance nobody
has measured. Where a decision depends on a threshold, it should be placed
on the system at hand, against matched negative controls, and the cost of
doing so is modest: a scrambled-sequence decoy for each complex doubles the
prediction budget and requires no additional experimental information.

## Small benchmarks select noise

Twenty-eight complexes ranked pose convergence first of ten and interface
PAE sixth. Seventy-one complexes reverse that almost exactly. The fitting
set was not unusually small by the standards of this literature, which is
the uncomfortable part: a benchmark large enough to look respectable was not
large enough to order the measures it contained.

The mechanism is ordinary. Each measure received its own threshold,
optimised on the same 28 complexes, and the winner was whichever measure's
optimisation happened to fit that sample best. Reporting the winner of such
a procedure without a held-out test reports the sample, not the measures.
We would not have discovered this without committing the thresholds to a
file before scoring the held-out set, and we recommend that step to anyone
making the same kind of comparison.

## Limitations

Scrambled sequences are an easy negative. A shuffled peptide may fail to
bind for reasons beyond sequence identity — it may be unable to adopt the
required secondary structure at all. The discrimination reported here is
therefore an upper bound on what these measures would achieve against
plausible non-binders, such as peptides that bind a different receptor. The
ordering of the measures might change against harder negatives, and we
cannot rule that out.

Labels come from deposition, not measurement. A complex counts as real
because someone solved it; no affinity was determined here, and no decoy was
tested for binding.

All predictions come from AlphaFold Server. Boltz, Chai-1 and
AlphaFold2-Multimer sample differently, and replicate agreement may behave
differently in them.

Seventy-one complexes is enough to separate pose convergence from the
leading measures but not from pDockQ or the ranking score, and the
cross-validation differences are smaller than the spread across folds. The
claim that pose convergence adds nothing is supported by the absence of
improvement, not by a demonstration that its contribution is zero.

The comparison of covariates between admitted and rejected decoys was
carried out after the held-out results were known, examined eleven
covariates, and is reported as descriptive.
