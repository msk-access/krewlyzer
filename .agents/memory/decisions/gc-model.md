# One GC model, by exact length and GC count, fitted against its own territory

**Decided 2026-11-20, in use since 2026-12-31.** Applies to `rust/src/gc_model.rs`, to the territory
counts in `rust/src/gc_reference.rs` and to the lookup in `rust/src/gc_models.rs` (#92). Every feature
that corrects for GC uses it. "The old fit" below is the LOESS factors it replaced.

## The question

The old fit binned length by 5 bp and GC by whole percent, fitted each length bin alone, and
gave a cell without a factor the weight 1. Repair that fit, or replace it?

## The numbers that drove it

**It did not keep a length bin's total.** A factor was the bin's unweighted mean ratio over the
smoothed ratio, so the GC bias moved the bin's total. Measured on one bin with genome-shaped
expected counts (GC 43% ± 8%) and a bias of `exp(slope * GC)`:

| slope | weighted total / fragments, old fit | the model |
|---:|---:|---:|
| 0 | 0.999 | 1 |
| 4 | 1.33 | 1 |
| 8 | 2.73 | 1 |

The bin holds 1.4 to 2.0 million fragments. The size of the shift depends on that number: from 100,000 to
10,000,000 fragments it runs from 1.21 to 1.39 at slope 4 and from 2.10 to 2.87 at slope 8.

A size distribution weighted this way carries the GC bias it was meant to lose. The model divides
each length's weights by their fragment-weighted mean, so a length with enough fragments keeps its
total (to 1e-9 in its test). One with few keeps it roughly (see "The scale of a thin length").

**It left holes.** One midpoint length stood for each 5 bp bin, so some GC percents could not occur
at short lengths, and a cell with 50 fragments or fewer weighed 1, as did every fragment of 400 bp or
more. A weight of 1 reads as "no bias here".

## What was decided

- **One key**, for the observed counts, the expected counts and the lookup: the exact length, and the
  number of G and C bases once `k` bp are trimmed from each end. A base other than A, C, G or T in
  the trimmed window means no key. This is GC definition version 1.
- **Expected counts** are every window of every length in the territory the fragments were counted
  over, not a sample of positions. **One rule** says what is in it, for a window and for a fragment
  (`gc_reference.rs`, `Territory`): on an autosome, touching no excluded interval and, on target,
  touching a target. X and Y are left out, for a sample's copies of them would read as GC bias.
- **What is excluded off target** (`gc_assets.py`, `resolve_off_target_territory`): the blacklist; for
  a panel, 1,000 bp round each target (see "How far from a target") and the repeats its probes also
  capture (see "Captured repeats"); for a whole genome, the places a 100-base read cannot be placed in (see "Places no read can be placed in").
- **A model names the reference it was fitted against** by a checksum of its autosomes' bases
  (`gc_reference.rs`, `ModelReference`), not by their names and lengths, which a masked or patched
  copy shares. Every letter but A, C, G and T is hashed as N, the way the key reads it.
- **The support comes from the reference**, not from donors: at each length, the fewest GC cells that
  hold 99.5% of the expected windows. It needs no PON and does not move with depth.
- **Neighbouring lengths share information**: a Gaussian local-linear smoother over length and GC,
  weighted by the expected counts.
- **Raw weights are capped at 10-fold** either way, before each length is normalised.
- **What the model cannot place has no weight.** An unresolved GC, or a cell outside the model, gives
  no value, never 1: the fragment is left out of weighted values, kept in mFSD's raw counts and counted
  in the record.
- **A model needs 25,000 fragments off target and for a whole genome, 100,000 on target** (see "Fragments
  for a fit").
- **The territory decides what is fitted, not what is weighted.** A fragment on X, or within 1,000 bp of
  a target, takes its weight from its population's model. A population without one is not corrected, and
  never takes the other's. One exception: off target, a fragment on a captured repeat counts as 1.
- **The trim and the bandwidths** (10 bp; 5 bp and 0.02) were compared with others on the held-out
  chromosomes of XS1 and XS2 samples (December 2026). None gained the 1% asked for in both panels.
- **A length with few fragments borrows**, and the model covers 40-1,000 bp (see "Lengths with few
  fragments"). So every length has a weight, or the fit is refused.
- **A model names what it was fitted with** (genome, reference checksum, territory, support, trim,
  definition version, fit version, fit settings), and the loader refuses a table that does not. Two
  models are comparable when
  the hash of these is equal; a contig hashes the same with or without `chr`.

## Lengths with few fragments

The number a fit needs is for all lengths together, so a length can have a handful. A length with fewer than 2,512
fragments behind it, its neighbours' counted by the kernel, is smoothed over more of them (fit version
2). On donors of both panels a length's weights are within 10% from 2,512 on (90th percentile, odd
chromosomes against even).

The rules were written before the run (30 December 2026: XS1 and XS2 samples, off target, without the
captured repeats). Medians on healthy samples, at 5 bp everywhere and with borrowing:

| | XS1 | XS2 |
|---|---|---|
| Error of a weight at the lengths that borrow, odd chromosomes against even | 22.6% → 9.4% | 24.5% → 12.7% |
| Their log-likelihood gain per fragment on the chromosomes left out | 0.0672 → 0.0717 | 0.2134 → 0.2156 |
| 65-600 bp: fragments within 10% of the expected GC, on the chromosomes left out | 94.3% → 94.3% | 93.8% → 93.9% |

The second row is there because two smoother fits always agree better, however wrong. In clinical and IGO samples borrowing lowers the first row by 26% to 47%. In XS2 IGO only 71% of the
fragments come within 10%, with borrowing or without (7% without a weight), and 2.9% of their weight is
at the cap.

A fit that borrows took 10 to 20 s on two threads, against 1.2 s.

## The scale of a thin length

A length's only fragment, divided by its own weight, weighs 1 whatever its GC. So a length that borrows
is divided by the mean weight of the fragments behind it, the ones its curve was smoothed over. The
measurements above could not show this, for they fit on some chromosomes and score the others; a run
weighs the fragments it fitted. As a run, the distance of the observed from the expected GC at
601-1,000 bp, per 0.04 of GC, over a group's samples together:

| | XS1 healthy | XS1 clinical | XS1 IGO | XS2 healthy | XS2 clinical | XS2 IGO |
|---|---|---|---|---|---|---|
| No weight | 48.7% | 53.5% | 89.0% | 53.6% | 69.0% | 113.8% |
| Divided by its own mean | 7.2% | 14.0% | 37.9% | 6.0% | 9.8% | 16.1% |
| By that of the fragments behind it | 2.1% | 3.2% | 9.4% | 1.3% | 1.3% | 8.0% |

What it costs is the exact total of those lengths. The class of 601-1,000 bp moves by 0.8% in the median
healthy sample and by 8.5% in the median XS1 IGO one, which has under one fragment a length there. A
whole sample's total moves by at most 0.13% (95% of a group's samples). The November rule, within 1% at
each length, holds from now on for the lengths that do not borrow.

The rules were written before the run (30 December 2026): nearer to the expected GC at 601-1,000 bp as a
run, the share of fragments within 10% on the chromosomes left out no more than 0.001 lower, and totals
within 0.5% of a sample's and within 1% of a length's with 10,000 fragments, in every group. Three other
scales failed one: the mean the model itself expects, for every length or for those that borrow, and the
mean of the fragments behind for every length.

## Places no read can be placed in

Extraction drops reads that match several places, so a window there can be expected and never seen.
UCSC's tracks give the places: CRG for hg19, Umap for hg38. They are 2.66% of a panel's territory. The
rule for panels was written before the run (30 December 2026): leave them out if the share of fragments
within 10% falls by no more than 0.001 in any group of samples.

| | XS1 healthy | XS1 clinical | XS1 IGO | XS2 healthy | XS2 clinical | XS2 IGO |
|---|---|---|---|---|---|---|
| Share within 10%, places kept | 0.9431 | 0.9487 | 0.8961 | 0.9394 | 0.9130 | 0.7146 |
| Places left out | 0.9443 | 0.9483 | 0.8975 | 0.9395 | **0.9082** | 0.7150 |
| Depth in the places, against the usual | 0.06 | 0.08 | 0.11 | 0.91 | 1.03 | 0.70 |

It fell by 0.0048 in one group, so **only a whole genome leaves them out**. No whole-genome sample was
measured. There the reason decides: whether the places are nearly empty, as in XS1, or not, as in XS2,
leaving them out takes the same places from the observed and the expected counts.

## How far from a target

The model left out 20,000 bp round each target until 1 January 2027; nobody had measured that number.
Capture reaches past a target's end, but not that far. Depth by distance from a target, against DNA far
from any, captured repeats left out (medians of clinical samples):

| Distance (bp) | 0-200 | 200-500 | 500-1,000 | 1,000-5,000 | 5,000-20,000 |
|---|---|---|---|---|---|
| XS1 | 10.9 | 2.9 | 1.41 | 1.045 | 1.016 |
| XS2 | 8.4 | 6.6 | 3.05 | 1.067 | 1.010 |

The rule was written before the run: 1,000 bp is taken if, in the clinical samples of both assays, it moves
no feature family by more than chance does. Chance is how far the values move when the model is fitted on a
random half of the fragments. Each value was computed with both models from the same BED; the median
change, as a share of the spread between samples:

| | XS1 clinical | XS2 clinical |
|---|---|---|
| 1,000 bp in place of 20,000: range over the families | 0.08-0.18% | 0.08-0.28% |
| A random half of the fragments | 0.37-1.45% | 0.47-2.26% |

WPS comes nearest to chance: 0.22% against 0.47% in XS2. In XS2 IGO samples, which do not decide, it is past it
(0.37% against 0.31%). The spread between samples does not change (0.996 to 1.003 of what it was). So the values
are no better and no worse. What changed is that the distance is measured, and that 0.9-1.3% more fragments
are fitted. 200 bp moves the values as little, but the DNA between 200 and 1,000 bp is still captured.

## Fragments for a fit

100,000 was the limit for both populations until 1 January 2027, and nobody had measured it. Each sample's
fragments were thinned to 25,000 and fitted, and its curve compared with the one its own full count gives.
Beside it stands what a sample without a model could take instead: the healthy donors' curve. Median error
of a weight (log2), own thin fit against the donors' curve; the rule, written first, asked the thin fit to be
the nearer one in every group:

| | XS1 healthy | XS1 clinical | XS1 IGO | XS2 healthy | XS2 clinical | XS2 IGO |
|---|---|---|---|---|---|---|
| Off target | .100 / .121 | .098 / .147 | .094 / .591 | .107 / .139 | .104 / .175 | .082 / .673 |
| On target | **.101 / .054** | .096 / .108 | .093 / .130 | **.092 / .050** | **.094 / .073** | .096 / .155 |

Off target it holds in all six, so the limit is 25,000; no sample had fewer. On target it fails in three, so the
limit stays at 100,000, which no sample there comes near.

## Captured repeats

The probes of XS1 and XS2 also pull in repeats all over the genome: 87% and 98% of the off-target fragments
of clinical samples lie on one. How many of a family a sample holds follows its capture: the same family
differs 4.5- to 9.2-fold between XS1 samples and 1.9- to 2.7-fold between XS2 ones. That is not GC bias, so
the off-target model is fitted without them, and its weight does not describe them.

What to count them as was decided by a planted signal: a share of a place's own fragments was counted twice,
each model fitted again, and the share of the signal left divided by the spread between samples. Counting
as 1 is 1.00. The rule was written before the second half of the clinical samples was opened (1 January
2027); median and 95% interval over 5 Mb windows, first half and second:

| | XS1 | XS2 |
|---|---|---|
| The off-target model's weight | 1.10 [0.92, 1.34], 1.08 [0.94, 1.27] | 0.86 [0.71, 1.12], 0.75 [0.57, 1.00] |
| Each family's own level, and GC | 1.22 [1.07, 1.56], 1.20 [1.02, 1.43] | 1.24 [1.03, 1.48], 1.31 [1.12, 1.54] |

**They count as 1 in every weighted value**: the model's weight is not better in XS1, and worse in XS2 if
anything. The depth of these repeats against their families' levels beats both, in both halves. It needs an
index of each panel's families that is not shipped yet, and will be a column of its own beside the plain
count, with the levels, for a family's own change in a cancer is divided away with its level. No other feature
is better off with the model's weight either (see "What it does to the features").

Extraction writes the mark into the BED, once, so that no tool decides it again. mFSD reads the BAM and asks the
same list. The list covers X and Y by the same families; the fit does not use them there.

## What it does to the features

Measured on 1 January 2027 on XS1 and XS2 samples, by rules written before the run. In one window of 5 Mb in
ten, each tenth fragment under 150 bp was counted twice: more depth and shorter fragments, as from a tumour. Each
model was fitted again. The score is the change of a feature's values over their spread between samples, and a
difference counts when the 95% interval is on one side of 1 in both halves of an assay's clinical samples. Of 35
comparisons of a feature in an assay:

- Against no correction, none is weaker and 4 are better.
- With captured repeats weighted by the model instead of counted as 1, none is better.
- Against the old fit 4 are better, 5 are weaker and 26 are undecided:

| The model over the old fit | First half | Second half |
|---|---|---|
| XS1 FSC bins | 1.15 | 1.14 |
| XS1 FSC windows, on target | 1.24 | 1.10 |
| XS1 WPS | 1.25 | 1.40 |
| XS2 FSC exons | 1.08 | 1.19 |
| **XS2 FSC bins** | 0.88 | 0.91 |
| **XS2 FSC windows** | 0.82 | 0.79 |
| **XS2 ATAC entropy** | 0.40 | 0.64 |
| **XS2 ATAC entropy, on target** | 0.70 | 0.73 |
| **XS1 FSD, on target** | 0.86 | 0.85 |

**The five were accepted.** The spread between samples is the same with both, within 10%; the old fit's values move
further, for two reasons. It changed the mix of lengths: off target in XS2 a fragment under 100 bp counted about 3
times, so a total answered more to the short fragments planted. And its curve followed the planted fragments: held
still, the old fit has no lead in XS1 FSD. For the entropies and FSD the planted change is under 0.5% of the spread,
so neither could see it. What is given up: the off-target depth of XS2 answers less to short fragments. That was
never a GC correction, and the size classes of FSC hold those fragments. For the XS2 bins the mix explains only a
part. mFSD reads the BAM and was not measured.

The GC bias left, as the share of clinical samples below 0.1 log2 (100 kb bins off target, pieces of targets on
target): XS1 10% → 92% and 78% → 82%, XS2 35% → 82% and 100% → 100%.

## Why not the alternatives

**Repair the scale only.** It fixes the totals and keeps the holes, the weights of 1 and the bins.

**A LOESS per exact length.** Not tried: the per-length cfDNA methods reviewed (Griffin, GCfix,
GCparagon) all share information between neighbouring lengths.

**A kernel average in place of the local-linear fit.** Biased wherever the expected counts slope and
at the edge of the support; put in place of the local-linear fit, it fails the tests that recover an
injected bias.

**Weight 0 outside the support**, as GCfix gives. It removes GC-rich promoters and exons from every
feature.

## The bar

Accepted on 2026-11-20:

1. Held-out chromosomes: observed over expected within 0.9-1.1 in the cells holding 98% of fragments.
2. Totals: within 0.5% overall and 1% at each length.
3. A bias injected into a donor is recovered within 5%, and an untouched donor stays within 5% of 1.
4. Depth: 10%, 25% and 50% of the fragments give a table correlated above 0.98 with the full one.
5. Donor spread: at least 75% of regions improve, and no feature family worsens by more than 5%.
6. Residual GC dependence below 0.1 log2 in 95% of donors, off-target and per bait.
7. On-target: donor spread does not worsen, and the off-target curve agrees with the on-target one.
8. Signal: no loss of more than 0.01 AUC on a cancer-into-donor dilution.
9. A rerun gives a bit-identical table.

The Rust tests check 2, 3, 4 (at 10%) and 9 on synthetic data. That is evidence about the arithmetic,
not about donors. On samples:

- **6 holds** but for one XS2 donor off target, at 0.12.
- **5 and 8 could not be used** and gave way to the planted signal above, before its run. Even a donor's own GC
  curve taken out makes only 54-63% of the regions vary less, not 75%; and the score of 8 did not rise when a
  clinical sample was mixed in.
- **7 failed in both panels** (December 2026): on target the off-target model widened the spread between donors, and
  its curve was not the on-target one (correlation -0.13 in XS1 and 0.63 in XS2). So each population has its own model.

## What is open

- **Depth.** Over a synthetic 600 kb reference the injected bias is recovered within 5% in cells
  holding 99.2% of 2,000,000 fragments, but 97.9% of about 200,000, short of the 98% asked for. A test
  pins the shortfall. A fixed-size subsample would make the table independent of depth, at the cost of
  noise in every table; it was not decided.

## What would reopen this

A donor check above that fails, or a correction for panels shown to beat this one on the same donors.
