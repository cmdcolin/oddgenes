# chrY reads in XX samples

The long version of the chrY entries in the
[main README](../README.md#sex-chromosomes). The composite, family and
similarity figures, their input tables and the counts they quote are
reproducible from [`scripts/chry_composite`](../scripts/chry_composite). The
reference-swap figure depends on CHM13 alignments that are not committed.

## XX samples still have hundreds of thousands of reads on chrY

**TL;DR** — every XX sample carries reads on chrY. NA12878, a karyotypically XX
female, has 884,578 of them against an XY sample's 6,118,277: 14% of a real Y
rather than zero, and 190,158 of hers survive a `MAPQ >= 30` filter. They come
from sequence chrY shares with the rest of the genome — pseudoautosomal regions
byte-identical to chrX, the X-transposed region at ~99% identity to Xq21, and
beta satellite arrays. The measurement that does separate the two is depth
across the male-specific region: 0.48x the autosomal mean for XY against 0.015x
for XX.

Reads mapped to chrY are not evidence of a Y chromosome. NA12878 is a
karyotypically XX female sequenced to ~35x in the 1000 Genomes 30x collection,
aligned against an analysis-set GRCh38 that already hard-masks PAR on chrY.

Pick the wrong window and she is still indistinguishable from an XY sample. Give
both samples a reference that keeps chrY PAR and their PAR1 depth lands on top
of itself at one copy; inside a beta satellite array both pile up past 100x the
autosomal mean. Only sequence unique to a real Y pulls them apart.

![Per-base chrY depth in three windows, XX vs XY](../img/chry_windows.png)

Three separate things put reads on chrY in an XX sample, and panels A and B of
the composite figure in the "99.9%" section below show where each of them sits.

**The pseudoautosomal regions are the same sequence twice.** PAR1 and PAR2 sit
on both chrX and chrY, and in hg38 they are not merely similar, they are
byte-identical — 2,771,479 bp of PAR1 and 329,513 bp of PAR2 compared, zero
mismatching bases.

```bash
samtools faidx hg38.fa chrX:10001-2781479 | tail -n+2 | tr -d '\n' > parX
samtools faidx hg38.fa chrY:10001-2781479 | tail -n+2 | tr -d '\n' > parY
cmp parX parY   # identical
```

No aligner can split that. Pulling NA12878's PAR1 reads back out and remapping
them to an hg38 that keeps both copies, bwa-mem puts 286,511 on chrX and 284,437
on chrY and gives 99.93% of them MAPQ 0. The XY sample splits the same way,
362,977 and 361,699 with 99.92% at MAPQ 0. Half of either sample's PAR reads
land on chrY at full single-copy depth, so in PAR the two are the same picture.

Analysis-set references dodge this by hard-masking PAR on chrY. Uppercase the
UCSC hg38 chrY, N out chrY:10,001-2,781,479 and chrY:56,887,903-57,217,415, and
you reproduce the 1000 Genomes chrY byte for byte (md5
`ce3e31103314a704255f3cd90369ecce`). A pipeline pointed at a plain `hg38.fa`
gets no such protection.

**The X-transposed region is ~99% identical to Xq21.** Mapping hg38 chrY back
onto chrX in 1 kb windows finds it as a single block, chrY:3,050,000-6,234,000
against chrX around 89.4 Mb, left by a human-specific transposition of Xq21 to
Yp11.2. Masking PAR does nothing here.

**Satellite arrays collect strays from the whole genome.** 90% of NA12878's chrY
reads (797,492 of 884,578) sit in two blocks — chrY:10.0-12.5 Mb around the
centromere and chrY:56.67-56.89 Mb just proximal to PAR2 — both beta satellite
and `(ATTCC)n` arrays. The mates of those reads point at acrocentric satellite
contigs such as `chr14_GL000225v1_random` and `chrUn_GL000216v2`. A MAPQ filter
does not clean this up, because the array the reads came from is not in the
reference at all and bwa scores the surviving copy confidently: 96% of her
`MAPQ >= 30` chrY reads are in these same two blocks.

What separates XX from XY is depth across the male-specific region, not the
presence of chrY reads. Outside the satellite blocks NA12889 (XY) holds 0.48x
the autosomal mean flat across the whole MSY, while NA12878 sits at 0.015x, and
0.0014x once low-quality alignments are dropped. Artifact coverage is spiky and
local; a real Y is a continuous single-copy plateau.

https://academic.oup.com/gigascience/article/8/7/giz074/5530326

https://lh3.github.io/2017/11/13/which-human-reference-genome-to-use

## A mother's chrY reads look like her daughter's, not her son's

NA12878 has sons, and the Platinum Pedigree Consortium released DRAGEN
alignments of all of CEPH pedigree 1463 against GRCh38 and T2T-CHM13v2, so one
pipeline covers the whole family. A boy inherits his Y from his father, so
NA12878 and her sons share no Y sequence at all: her chrY reads are artifacts
and theirs are a real chromosome. Comparing the two read sets measures how
convincingly an artifact impersonates a Y — and kinship contributes nothing to
the answer.

![chrY read depth for an XX mother, her XX daughter, her XY son and her XY father-in-law](../img/chry_family.png)

Three blocks hold 88% of NA12878's 156,293 chrY reads: the X-transposed region
(28,298 reads), the centromeric satellite at 10.0-12.5 Mb (61,572), and the 220
kb satellite block just proximal to PAR2 (48,351). Her sons pile into the same
three blocks, on top of a Y. Depth divided by the autosomal mean:

| region                     | NA12878 mother | NA12879 daughter | NA12882 son | NA12886 son | NA12889 father-in-law |
| -------------------------- | -------------- | ---------------- | ----------- | ----------- | --------------------- |
| X-transposed region        | 0.037          | 0.032            | 0.462       | 0.471       | 0.459                 |
| MSY, unique sequence       | 0.0039         | 0.0031           | 0.487       | 0.497       | 0.491                 |
| centromeric satellite      | 0.081          | 0.073            | 0.721       | 0.739       | 0.716                 |
| satellite proximal to PAR2 | 1.14           | 0.96             | 37.5        | 38.6        | 37.4                  |

NA12889 is NA12877's father, so he is no blood relation to NA12878 but carries
the very Y her sons inherited — a useful pair of properties. The figures in this
section call him her father-in-law, and the composite further down calls him the
sons' paternal grandfather. Her own father NA12891 carries an unrelated Y and
sits at 0.353x across the MSY, low enough for an aged cell line to raise the
question of mosaic loss of Y, and still two orders of magnitude above the XX
floor.

Correlating 10 kb window profiles across chrY erases the family tree. Against
NA12878, Pearson r runs 0.25 for her son NA12882, 0.25 for her son NA12886, 0.24
for her husband NA12877 and 0.25 for NA12889 — and 0.99 for her daughter
NA12879. Sex fixes the profile; relatedness does not move it.

![Window-by-window comparison of the XX mother against XX and XY relatives, and X-allele sharing](../img/chry_similarity.png)

The alleles say where her reads came from. Inside the X-transposed region her
chrY reads disagree with the chrY reference at 1,003 positions covered at least
3x, and another XX individual — her daughter — carries 97.7% of those same
alleles. Her sons carry 21.6% and 18.3%, NA12889 15.2%, and her father NA12891
39.0%. Those positions are largely fixed X-versus-Y differences, so a son's real
Y lacks them while any second X reproduces them — and the spread across the four
men, 15% to 39%, is itself a warning that a shared-allele percentage moves with
whichever man you compare against.

Read for read the sequences are still nearly the same. Her chrY reads mismatch
the chrY reference at 0.95% of aligned bases in the X-transposed region and
0.91% across the MSY; her son's mismatch at 0.41% in both. One base in a hundred
separates an X-derived read from a Y-derived one, which is why no per-read
quality filter removes hers.

https://github.com/Platinum-Pedigree-Consortium/Platinum-Pedigree-Datasets

## "My Y matches my son's Y 99.9%" is what an XX sample gives

A percent-identity figure between two chrY read sets carries almost no
information, because every comparison of that kind starts at 99.8%. Take
chrY:13-20 Mb, call a consensus base wherever a sample has reads, and score
every pair over the 546,490 positions the XX sample covers, less the few where a
man has fewer than five reads:

| comparison                                                 | % identical | differing positions |
| ---------------------------------------------------------- | ----------- | ------------------- |
| NA12882 and his grandfather NA12889 — genuinely the same Y | 99.9989%    | 6                   |
| NA12882 and NA12891 — two unrelated Ys                     | 99.9864%    | 72                  |
| NA12878 (XX) and her son NA12882                           | 99.8375%    | 887                 |
| NA12878 (XX) and NA12891, an unrelated Y                   | 99.8317%    | 893                 |

Two people who really do share a Y differ at six positions. NA12878 differs from
her son at 887 — and from an unrelated man's Y at 893, which is the same number.
Her chrY reads are no closer to her son's Y than to a stranger's, and they are
148 times further from it than a genuinely shared Y would be.

![Where an XX sample's chrY reads come from, and why her 99.8% match to her son's Y means nothing](../img/chry_composite.png)

Panel B of that figure puts her track directly under her son's, which is the
comparison the claim is about. The inheritance is the part people find least
intuitive: a Y descends father to son, so her son is her closest relative in the
comparison and shares none of his Y with her, while his grandfather is two
generations further away and shares all of it. Panels C to E say what a percent
match measures once you know that, and the box at the foot lists the four ways
the comparison misleads.

Conditioning is what inflates the number. NA12878 has at least one read at
546,490 of the 7,000,000 positions in that window — 7.8% — and a percent
identity can only be computed where both samples have data, so the 92% of the Y
she has no reads for never enters the calculation. Her missing coverage is the
entire signal, and the statistic discards it by construction.

Which sample defines the site list matters just as much. Among positions where
her chrY reads disagree with the reference in the X-transposed region, her son
shares 21.6%. Turn it around, start from the positions where _his_ reads
disagree, and she shares 96.2% of those. Same two samples, same reads, same
region, a 4.5-fold swing from the direction of the comparison alone.

Depth is what separates a real Y from an artifact, and it separates them
cleanly. Across unique MSY sequence NA12878 sits at 0.0039x the autosomal mean
and her daughter at 0.0031x, while the XY samples land between 0.353x and 0.497x
— one copy of a haploid chromosome, flat, with nothing in the hundred-fold gap
between the two groups. A 47,XXY sample would sit with the men at 0.5x, and at
30x sequencing that is roughly 15x of coverage on the Y, which no analysis could
miss.

Fetal microchimerism does not reach that floor. At a typical 1 in 10^5 cells,
Y-bearing DNA would contribute on the order of ten reads across 7 Mb of MSY at
30x, against the ~6,600 artifact reads the same window already holds in an XX
sample — a few hundred to one against, which is why the assay for microchimerism
is ddPCR against Y-specific loci rather than WGS. NA12878 bore four sons before
her cell line was drawn and her chrY profile is indistinguishable from her
daughter's.

Everything in this entry is reproducible from `scripts/chry_composite`:
`make_inputs.sh` pulls the chrY slices out of the public BAMs and builds the
window tables, `analysis.py` prints the counts the panels quote, and
`chry_composite.R` and `chry_family.R` draw the figures from the small tables
committed alongside them.

The failure mode generalises past chromosomes. "Humans and chimpanzees are 98.8%
identical" is the same construction: the figure counts substitutions in the
sequence that aligns, and everything that could not be aligned — indels,
segmental duplications, lineage-specific gene families — sits outside the
denominator. Add indels and the divergence roughly quadruples, and on the Y
specifically the two species are not comparable at all, with large parts of each
male-specific region having no counterpart in the other. Any percent identity is
a statement about the positions someone chose to compare, and the interesting
biology usually lives in the positions they could not.

https://www.nature.com/articles/nature08700

## A complete Y takes chrY reads away from an XX sample and gives them to an XY one

Same sample, same DRAGEN pipeline, different reference: NA12878 has 156,293 chrY
reads against the alt-masked GRCh38DH graph and 71,519 against T2T-CHM13v2. Her
son NA12882 goes the other way, 4,941,948 on GRCh38 against 5,906,736 on CHM13,
because a complete Y is 5 Mb longer than one with a gap in it. Her count as a
share of his falls from 3.2% to 1.2%.

The pipeline matters as much as the reference. bwa-mem against the 1000 Genomes
GRCh38 analysis set gives her 884,578 chrY reads, more than five times what
DRAGEN finds on its own GRCh38.

![chrY depth for NA12878, an XX sample, on GRCh38 and on T2T-CHM13v2](../img/chry_reference.png)

T2T removes the artifact by supplying the sequence the reads actually came from.
GRCh38 spells 30 Mb of Yq12 as N and has no beta satellite array long enough to
hold the reads that belong there, so they stack onto whatever short stub of
array the reference does contain — the 1.14x spike proximal to PAR2. CHM13v2
assembles those arrays in full, and her depth across the 38 Mb of Yq12 satellite
settles at 0.0027x the autosomal mean against her son's 0.368x. In euchromatic
MSY she sits at 0.0079x against his 0.51x. No window on the T2T chrY makes her
look male. These windows are not the "unique sequence" set used for GRCh38
above, so the two XX floors are not directly comparable.

The pseudoautosomal regions get worse, not better, under a real reference. Both
the GRCh38 analysis set and the DRAGEN CHM13 reference hard-mask PAR on chrY, so
the question only arises once a reference keeps both copies. Take NA12878's
564,633 chrX PAR1 reads and map them to hg38 chrX+chrY: 282,259 land on chrX and
279,165 on chrY, and fewer than 0.02% clear MAPQ 30, because the two copies are
byte-identical and the aligner reports the coin flip honestly. Map the same
reads to chrX_MATERNAL + chrY_PATERNAL from the HG002 v1.2 diploid assembly,
where both PARs are real, unmasked and genuinely different haplotypes: 267,848
go to chrX and 293,756 to chrY, but now 17.5% and 18.9% clear MAPQ 30. A
finished reference does not resolve where an XX sample's PAR reads belong. They
still split about evenly between X and Y, and the aligner is now confident about
a fifth of them.

https://github.com/marbl/HG002
