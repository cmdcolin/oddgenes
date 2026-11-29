# chrY reads in XX samples

This page expands the chrY entries in the
[main README](../README.md#sex-chromosomes). The composite, family and
similarity figures, their input tables and the counts they quote are
reproducible from [`scripts/chry_composite`](../scripts/chry_composite). The
reference-swap figure depends on CHM13 alignments that are not committed.

## Terms

- **Depth** is the average number of reads covering a base. This page gives it
  relative to the autosomal mean, so one copy of a chromosome has 0.5x.
- **MAPQ** is mapping quality, the aligner's confidence that a read is placed
  correctly. MAPQ 0 means the read fits equally well in more than one place.
- **Pseudoautosomal regions (PAR1 and PAR2)** are the two ends of the X and Y
  that have the same sequence on both, where X and Y pair and recombine in male
  meiosis.
- **The male-specific region (MSY)** is the rest of the Y, which does not
  recombine with the X.
- **The X-transposed region** is a block of the MSY that was copied from the X
  in the human lineage.
- **Satellite arrays** are long runs of a short sequence repeated head to tail.

## XX samples have hundreds of thousands of reads on chrY

NA12878, a karyotypically XX female, has 884,578 reads on chrY, 14% as many as
an XY sample's 6,118,277, and 190,158 of hers pass a `MAPQ >= 30` filter. They
map to sequence that chrY shares with the rest of the genome: the
pseudoautosomal regions, which are byte-identical to chrX, the X-transposed
region at ~99% identity to Xq21, and beta satellite arrays. Depth across the
male-specific region (MSY) separates XX from XY, at 0.48x the autosomal mean for
XY against 0.015x for XX.

NA12878 was sequenced to ~35x in the 1000 Genomes 30x collection and aligned
against an analysis-set GRCh38 that hard-masks PAR on chrY.

In some windows her depth matches an XY sample's. On a reference that keeps chrY
PAR, both samples have the same single-copy PAR1 depth, and inside a beta
satellite array both exceed 100x the autosomal mean. Their depth differs in
sequence unique to the Y.

![Per-base chrY depth in three windows, XX vs XY](../img/chry_windows.png)

Panels A and B of the composite figure further down mark where each of the three
sources of these reads sits on chrY.

**The pseudoautosomal regions are byte-identical on chrX and chrY.** In hg38,
2,771,479 bp of PAR1 and 329,513 bp of PAR2 compare with zero mismatching bases.

```bash
samtools faidx hg38.fa chrX:10001-2781479 | tail -n+2 | tr -d '\n' > parX
samtools faidx hg38.fa chrY:10001-2781479 | tail -n+2 | tr -d '\n' > parY
cmp parX parY   # identical
```

An aligner has no way to place reads from these regions. Remapped to an hg38
that keeps both copies, NA12878's PAR1 reads split 286,511 to chrX and 284,437
to chrY, with 99.93% at MAPQ 0. The XY sample splits the same way, 362,977 and
361,699 with 99.92% at MAPQ 0, so in PAR half of each sample's reads sit on chrY
at single-copy depth and the two samples look the same.

Analysis-set references avoid this by hard-masking PAR on chrY. Uppercasing the
UCSC hg38 chrY and replacing chrY:10,001-2,781,479 and
chrY:56,887,903-57,217,415 with N reproduces the 1000 Genomes chrY byte for byte
(md5 `ce3e31103314a704255f3cd90369ecce`). A plain `hg38.fa` has both copies.

**The X-transposed region is ~99% identical to Xq21.** Mapping hg38 chrY back
onto chrX in 1 kb windows finds it as one block, chrY:3,050,000-6,234,000
against chrX around 89.4 Mb, the result of a human-specific transposition of
Xq21 to Yp11.2. Masking PAR leaves this region in place.

**Satellite arrays on chrY attract reads from satellites elsewhere in the
genome.** Two blocks hold 90% of NA12878's chrY reads (797,492 of 884,578):
chrY:10.0-12.5 Mb around the centromere and chrY:56.67-56.89 Mb just proximal to
PAR2, both beta satellite and `(ATTCC)n` arrays. The mates of those reads map to
acrocentric satellite contigs such as `chr14_GL000225v1_random` and
`chrUn_GL000216v2`. The arrays the reads came from are missing from the
reference, so bwa gives the chrY copy a high MAPQ, and 96% of her `MAPQ >= 30`
chrY reads are in these two blocks.

Outside the satellite blocks, NA12889 (XY) has a flat 0.48x the autosomal mean
across the MSY, and NA12878 has 0.015x, or 0.0014x after dropping low-quality
alignments. Her coverage comes in short local spikes, while a Y gives a
continuous single-copy plateau.

[(Webster et al. 2019)](https://academic.oup.com/gigascience/article/8/7/giz074/5530326)

[(Heng Li)](https://lh3.github.io/2017/11/13/which-human-reference-genome-to-use)

## A mother's chrY reads look like her daughter's, not her son's

The Platinum Pedigree Consortium released DRAGEN alignments of CEPH pedigree
1463, NA12878's family, against GRCh38 and T2T-CHM13v2, so one pipeline covers
her, her daughter and her sons. Her sons inherited their Y from their father.
Her chrY reads are artifacts and theirs come from a Y chromosome, so a
comparison of the two read sets measures how closely the artifact reads resemble
a Y, and kinship has no effect on it.

![chrY read depth for an XX mother, her XX daughter, her XY son and her XY father-in-law](../img/chry_family.png)

Three blocks hold 88% of NA12878's 156,293 chrY reads in this pipeline: the
X-transposed region (28,298 reads), the centromeric satellite at 10.0-12.5 Mb
(61,572), and the 220 kb satellite block just proximal to PAR2 (48,351). Her
sons have reads in the same three blocks in addition to a full-depth Y. Depth
divided by the autosomal mean:

| region                     | NA12878 mother | NA12879 daughter | NA12882 son | NA12886 son | NA12889 father-in-law |
| -------------------------- | -------------- | ---------------- | ----------- | ----------- | --------------------- |
| X-transposed region        | 0.037          | 0.032            | 0.462       | 0.471       | 0.459                 |
| MSY, unique sequence       | 0.0039         | 0.0031           | 0.487       | 0.497       | 0.491                 |
| centromeric satellite      | 0.081          | 0.073            | 0.721       | 0.739       | 0.716                 |
| satellite proximal to PAR2 | 1.14           | 0.96             | 37.5        | 38.6        | 37.4                  |

NA12889 is NA12877's father, so he is unrelated to NA12878 by blood and has the
Y her sons inherited. The figures in this section call him her father-in-law,
and the composite figure calls him the sons' paternal grandfather. Her own
father NA12891 has an unrelated Y at 0.353x across the MSY. That is low enough
to raise the question of mosaic loss of Y in an aged cell line, and two orders
of magnitude above the XX samples.

Correlating 10 kb window profiles across chrY groups the samples by sex. Against
NA12878, Pearson r is 0.25 for her son NA12882, 0.25 for her son NA12886, 0.24
for her husband NA12877, 0.25 for NA12889 and 0.99 for her daughter NA12879.

![Window-by-window comparison of the XX mother against XX and XY relatives, and X-allele sharing](../img/chry_similarity.png)

The alleles in her reads show where the reads came from. Inside the X-transposed
region her chrY reads differ from the chrY reference at 1,003 positions covered
at least 3x, and her daughter has 97.7% of those alleles. Her sons have 21.6%
and 18.3%, NA12889 has 15.2%, and her father NA12891 has 39.0%. Most of these
positions are fixed differences between X and Y, so a son's Y lacks them and any
X has them. The four men range from 15% to 39%, so a shared-allele percentage
also depends on which man is compared.

Per read, the sequences are nearly the same. Her chrY reads mismatch the chrY
reference at 0.95% of aligned bases in the X-transposed region and 0.91% across
the MSY, and her son's mismatch at 0.41% in both. An X-derived read differs from
a Y-derived one at about one base in a hundred, which is why no per-read quality
filter removes hers.

[(Platinum Pedigree Consortium)](https://github.com/Platinum-Pedigree-Consortium/Platinum-Pedigree-Datasets)

## An XX sample's chrY reads match her son's Y at 99.8%

Every pairwise percent identity between these chrY read sets is at least 99.8%.
For chrY:13-20 Mb, the analysis calls a consensus base wherever a sample has
reads and scores every pair over the 546,490 positions the XX sample covers,
excluding the few where a man has fewer than five reads:

| comparison                                  | % identical | differing positions |
| ------------------------------------------- | ----------- | ------------------- |
| NA12882 and his grandfather NA12889, same Y | 99.9989%    | 6                   |
| NA12882 and NA12891, two unrelated Ys       | 99.9864%    | 72                  |
| NA12878 (XX) and her son NA12882            | 99.8375%    | 887                 |
| NA12878 (XX) and NA12891, an unrelated Y    | 99.8317%    | 893                 |

NA12882 and his grandfather, who have the same Y, differ at 6 positions. NA12878
differs from her son at 887 and from an unrelated man at 893. Her reads are as
close to a stranger's Y as to her son's, and 148 times further from her son's Y
than his grandfather's Y is.

![Sources of an XX sample's chrY reads, and her 99.8% match to her son's Y](../img/chry_composite.png)

Panel B of the composite figure draws her track directly under her son's. A Y
passes from father to son, so her son is her closest relative in the comparison
and has none of his Y from her, while his grandfather, two generations away, has
the same Y. Panels C to E show what a percent match measures, and the box at the
foot lists four ways the comparison misleads.

The calculation uses only positions where both samples have reads. NA12878 has
at least one read at 546,490 of the 7,000,000 positions in the window, 7.8%, so
the 92% of the Y where she has no reads is left out, though those missing reads
are the evidence that she has no Y.

The sample that defines the sites changes the result 4.5-fold. Among positions
where her chrY reads differ from the reference in the X-transposed region, her
son has 21.6% of her alleles. Among positions where his reads differ, she has
96.2% of his.

Across unique MSY sequence, NA12878 has 0.0039x the autosomal mean and her
daughter 0.0031x, and the XY samples have between 0.353x and 0.497x, flat across
the region, as one copy of a haploid chromosome gives. No sample falls in the
hundred-fold gap between the groups. A 47,XXY sample would have 0.5x, the same
as the men, which at 30x sequencing is roughly 15x coverage of the Y.

Fetal microchimerism adds too few reads to detect. At a typical 1 in 10^5 cells,
Y-bearing DNA would add about ten reads across 7 Mb of MSY at 30x, against about
6,600 artifact reads in the same window in an XX sample. Microchimerism is
therefore assayed by ddPCR against Y-specific loci, not by WGS. NA12878 had four
sons before her cell line was drawn, and her chrY profile matches her
daughter's.

Everything in this entry is reproducible from `scripts/chry_composite`:
`make_inputs.sh` pulls the chrY slices out of the public BAMs and builds the
window tables, `analysis.py` prints the counts the panels quote, and
`chry_composite.R` and `chry_family.R` draw the figures from the small tables
committed alongside them.

The 98.8% identity between humans and chimpanzees is computed the same way. It
counts substitutions in sequence that aligns and leaves out indels, segmental
duplications and lineage-specific gene families. Including indels roughly
quadruples the divergence, and on the Y the two species cannot be compared this
way, because large parts of each male-specific region have no counterpart in the
other. A percent identity depends on which positions were compared.

[(Hughes et al. 2010)](https://www.nature.com/articles/nature08700)

## On a complete Y, an XX sample has fewer chrY reads and an XY sample more

With the same DRAGEN pipeline, NA12878 has 156,293 chrY reads against the
alt-masked GRCh38DH graph and 71,519 against T2T-CHM13v2. Her son NA12882 goes
up, from 4,941,948 on GRCh38 to 5,906,736 on CHM13, because the complete Y is 5
Mb longer than the one with a gap. Her count as a share of his drops from 3.2%
to 1.2%.

The aligner and reference build also change her count. bwa-mem against the 1000
Genomes GRCh38 analysis set gives her 884,578 chrY reads, more than five times
what DRAGEN finds against its own GRCh38.

![chrY depth for NA12878, an XX sample, on GRCh38 and on T2T-CHM13v2](../img/chry_reference.png)

CHM13 contains the sequence these reads came from. GRCh38 writes 30 Mb of Yq12
as N and has no beta satellite array long enough for the reads from those
arrays, so they pile onto the short stretch of array it does contain, which is
the 1.14x spike proximal to PAR2. CHM13v2 assembles the arrays in full, and her
depth across the 38 Mb of Yq12 satellite is 0.0027x the autosomal mean against
her son's 0.368x. In euchromatic MSY she has 0.0079x against his 0.51x, and no
window on the CHM13 chrY puts her in the male range. These windows differ from
the "unique sequence" set used for GRCh38 above, so the two XX values cannot be
compared directly.

PAR reads stay unplaced on a complete reference. Both the GRCh38 analysis set
and the DRAGEN CHM13 reference hard-mask PAR on chrY, so the problem appears
only with a reference that keeps both copies. NA12878's 564,633 chrX PAR1 reads,
mapped to hg38 chrX+chrY, split 282,259 to chrX and 279,165 to chrY, and fewer
than 0.02% reach MAPQ 30, because the two copies are byte-identical. Mapped to
chrX_MATERNAL + chrY_PATERNAL from the HG002 v1.2 diploid assembly, where the
two PARs are unmasked and come from different haplotypes, 267,848 go to chrX and
293,756 to chrY, and 17.5% and 18.9% reach MAPQ 30. The reads still split about
evenly between X and Y, and the aligner is confident about a fifth of them.

[(marbl/HG002)](https://github.com/marbl/HG002)
