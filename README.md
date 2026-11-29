# oddgenes

A list of weird gene annotations and other biology that breaks the assumptions
built into bioinformatics software: genome browsers, annotation pipelines,
aligners, variant callers and file formats

See also [oddbiology](https://github.com/cmdcolin/oddbiology/) for more weird
bio

Figures are reproduced from their original sources with attribution and keep
their original licenses; the text of this repo is CC0

## Gene structures

### 1bp length exon

An exon is usually tens to hundreds of bases long. This paper gives evidence for
an exon of a single base in Arabidopsis, and discusses competing splicing models

[(Guo & Liu 2015)](http://www.nature.com/articles/srep18087)

Another 1bp exon is discussed here
[(Osigus et al. 2017)](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0177959)

Very short exons, called microexons, are "involved in important biological
processes in brain development and human cancers"
[(Koh et al. 2023)](<https://www.cell.com/molecular-therapy-family/nucleic-acids/fulltext/S2162-2531(23)00013-6>)
yet are commonly misannotated (e.g. in plants
[(Yu et al. 2022)](https://www.nature.com/articles/s41467-022-28449-8))

See also cryptic splice sites and exons, poison exons

### 0bp length exon

Recursive splicing removes a long intron in several steps. Each step splices the
upstream exon to a "ratchet point" inside the intron, where an acceptor site
(AG) sits directly against a donor site (GT). The ratchet point behaves like an
exon of zero length: it is joined to the upstream exon and then used as the
donor for the next step, so it adds no bases to the mRNA.

"To identify potential zero nucleotide exon-type ratchet points, we parsed the
RNA-Seq alignments to identify novel splice junctions where the reads mapped to
an annotated 5' splice site and an unannotated 3' splice site, and the genomic
sequence at the 3' splice site junction was AG/GT"

[(Duff et al. 2015)](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4529404/)

Aberrant recursive splicing may contribute to disease
[(Boone et al. 2025)](https://www.biorxiv.org/content/10.1101/2025.08.14.666599v1)

### Very large introns

Satellite DNA study uncovers megabase scale introns
[(Fingerhut et al. 2018)](https://www.biorxiv.org/content/early/2018/12/11/493254)

An example in this paper, the Drosophila gene kl-3, spans 4.3 million bp

In human, an example is Dystrophin. "Dystrophin is coded for by the DMD gene –
the largest known human gene, covering 2.4 megabases (0.08% of the human genome)
at locus Xp21. The primary transcript in muscle measures about 2,100 kilobases
and takes 16 hours to transcribe; the mature mRNA measures 14.0 kilobases"
[(Dystrophin)](https://en.wikipedia.org/wiki/Dystrophin)

"Largest" here means genomic span, and even then some gene tables rank PTPRD
slightly longer
[(Genomes, Genes and Genetics, CSHL)](https://www.cshlp.org/ghg5_all/section/gene.shtml).
Measured by exon count or by amino acid length the largest human gene is TTN
(see the next section and very large proteins)

Transcribing introns this large is wasteful: the cell synthesizes megabases of
RNA and then splices nearly all of it back out. Dystrophin's 16-hour
transcription time also means a rapidly dividing cell cannot finish one
transcript before the next division interrupts it
[(O'Farrell 1992)](https://pmc.ncbi.nlm.nih.gov/articles/PMC2754300/)

### Large number of exons

Human TTN (titin) has ~364 exons, nearly double the runner-up NEB (nebulin) at
~184

[(NCBI Gene)](https://www.ncbi.nlm.nih.gov/gene?Db=gene&Cmd=DetailsSearch&Term=7273)

### Small introns

The shortest known intron in an animal is 30 bp, in the human MST1L gene
[(Piovesan et al. 2015)](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4675715/)

The shortest known introns of all are in heterotrich ciliates such as Stentor
coeruleus, where more than 95% of introns are 15 or 16 bp long
[(Slabodnick et al. 2017)](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5659724/)

Both from [(Intron)](https://en.wikipedia.org/wiki/Intron#Distribution)

A novel splicing factor may be involved in small introns
[(News-Medical)](https://www.news-medical.net/news/20240215/Novel-splicing-mechanism-for-short-introns-discovered.aspx)

### Nuclear mitochondrial (NUMT) insertions

Pieces of the mitochondrial genome can be inserted into nuclear chromosomes in
eukaryotes. The human genome contains over 700 NUMTs. They confound
mitochondrial studies because PCR primers for mtDNA can accidentally amplify
NUMTs, and new insertions continue to occur — some are pathogenic.

[(Nuclear mitochondrial DNA segment)](https://en.wikipedia.org/wiki/Nuclear_mitochondrial_DNA_segment)
[(de Koning et al. 2011)](https://pmc.ncbi.nlm.nih.gov/articles/PMC3228813/)

### Untranslated regions

The 5' and 3' UTR (untranslated region) are parts of the mature mRNA that are
not translated into protein — the 5' UTR is before the start codon, the 3' UTR
is after the stop codon. Unlike introns, UTRs are retained in the final mRNA.
MicroRNAs (miRNAs), short RNAs that regulate genes, often bind the 3' UTR and
cause the mRNA to be degraded.

This blog post by Ensembl shows how they annotate UTR and a 19kb 3' UTR in
Grin2b
[(Ensembl blog)](http://www.ensembl.info/2018/08/17/ensembl-insights-how-are-utrs-annotated/)

### Polyadenylation

A poly-A signal (typically AAUAAA) directs cleavage of the pre-mRNA and addition
of ~200 adenines that are not encoded in the genome
[(Polyadenylation)](https://en.wikipedia.org/wiki/Polyadenylation)

A survey of poly-A using Oxford Nanopore found a transcript isoform with a 450bp
poly-A tail (ENST00000581230), with intron retention being a possible correlate
of longer poly-A tails
[(Workman et al. 2018)](https://www.biorxiv.org/content/early/2018/11/09/459529.article-info)

Polyadenylation normally happens after the last exon, but a poly-A signal
sitting inside an intron can be used instead — "intronic polyadenylation" (IpA).
That intronic position becomes the end of the transcript and everything
downstream, including the remaining exons, is lost, giving a shorter mRNA that
often encodes a truncated or nonfunctional protein. The name misleads: nothing
gets spliced away here, the intron is simply where transcription stops. The
classic example is immunoglobulin M — naive B cells use a downstream poly-A site
and make membrane-bound IgM, while activated B cells switch to an intronic site
and make the secreted form, a key step in the immune response
[(Tang & Zhou 2022)](https://pmc.ncbi.nlm.nih.gov/articles/PMC9715272/)
[(Takagaki & Manley 1998)](https://pubmed.ncbi.nlm.nih.gov/9885564/).

![Intronic polyadenylation producing a shorter isoform](img/ipa.png)

Figure showing "intronic polyadenylation" (IpA) creating a different isoform
from [(Singh et al. 2018)](https://www.nature.com/articles/s41467-018-04112-z)

In mammalian mitochondria, some mRNAs are polyadenylated immediately after a
genomically encoded U — the poly-A tail supplies the two A's needed to complete
a UAA stop codon. Without polyadenylation, these transcripts would lack a stop
codon entirely (noted in
[(NCBI genetic codes)](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi#SG2)).

### Circular chromosomes

Circular chromosomes are routine for plasmids and prokaryotic genomes, but
annotation formats use linear coordinates, so anything wrapping past the origin
is awkward to represent.

While mitochondrial genomes are often assumed to be circular, some eukaryotes
have linear mitochondrial DNA — including certain yeasts (Candida) and some
plants and protists
[(Burger et al. 2003)](https://www.sciencedirect.com/science/article/abs/pii/S0168952503003044)

Most genome viewers handle this poorly. GFF represents it by letting a feature
end past the end of the sequence. Below the genome is 6407 bp long, but the CDS
runs past that and sets Is_circular=true

```
##gff-version 3.2.1
# organism Enterobacteria phage f1
# Note Bacteriophage f1, complete genome.
J02448  GenBank region  1      6407    .       +       .       ID=J02448;Name=J02448;Is_circular=true;
J02448  GenBank CDS     6006   7238    .       +       0       ID=geneII;Name=II;Note=protein II;
```

GFF3 specification:
[(GFF3 spec)](https://github.com/the-sequence-ontology/specifications/blob/master/gff3.md)

### Overlapping genes

Genes can overlap, either on opposite strands (sense-antisense) or on the same
strand in a different reading frame

[(Overlapping gene)](https://en.wikipedia.org/wiki/Overlapping_gene)

Some articles

- The novel EHEC gene asa overlaps the TEGT transporter gene in antisense and is
  regulated by NaCl and growth phase
  [(Vanderhaeghen et al. 2018)](https://www.ncbi.nlm.nih.gov/m/pubmed/30552341/)
- Overlapping genes in natural and engineered genomes
  [(Wright et al. 2022)](https://www.nature.com/articles/s41576-021-00417-w)
- Uncovering de novo gene birth in yeast using deep transcriptomics
  [(Blevins et al. 2021)](https://www.nature.com/articles/s41467-021-20911-3)

Hepatitis B is an extreme example of overlapping genes — its ~3.2 kb genome
packs 4 overlapping reading frames, with every nucleotide belonging to at least
one gene
[(Maman et al. 2011)](https://pmc.ncbi.nlm.nih.gov/articles/PMC3126273/)

![HBV genome showing overlapping ORFs](img/hbv_genome.svg)

Figure from
[(Wikimedia Commons)](https://commons.wikimedia.org/wiki/File:HBV_Genome.svg)

### Antisense transcription

Many genes produce transcripts from both strands of DNA at the same locus. Up to
70% of mammalian genes show evidence of antisense transcription. These natural
antisense transcripts (NATs) can regulate the sense gene through various
mechanisms
[(Faghihi & Wahlestedt 2009)](https://www.nature.com/articles/nrm2738)

The Xist/Tsix pair (see X chromosome inactivation section) is a well-known
example — Tsix is an antisense transcript that represses Xist on the active X

### Nested genes (genes within introns)

Entirely distinct genes can reside within the introns of larger genes,
transcribed independently and often from the opposite strand. The NF1 gene (~350
kb, 60 exons) has three genes inside its largest intron (intron 27b, ~60 kb),
all on the opposite strand:

- **OMGP** — oligodendrocyte-myelin glycoprotein, inhibits neurite outgrowth
- **EVI2B** — transmembrane glycoprotein required for granulocytic
  differentiation
- **EVI2A** — putative transmembrane protein involved in hematopoietic
  specification

None of them carry neurofibromatosis-causing mutations, and all are regulated
independently of NF1.

[(Viskochil et al. 1991)](https://pmc.ncbi.nlm.nih.gov/articles/PMC359746/)

GAS5 has a cluster of snoRNAs in its introns. snoRNAs (small nucleolar RNAs) are
short RNAs that guide chemical modification of ribosomal RNA. Its spliced mRNA
has only a short ORF and is degraded by nonsense-mediated decay, so the lasting
products of the gene are the snoRNAs cut out of its introns
[(GAS5)](https://en.wikipedia.org/wiki/GAS5)

### Readthrough transcription

Transcription normally stops at the end of a gene. Sometimes RNA polymerase
continues into the next gene, and splicing joins exons of both genes into one
transcript.

See also this Ensembl blog on annotating readthrough transcription which joins
multiple genes
[(Ensembl blog)](http://www.ensembl.info/2019/02/11/annotating-readthrough-transcription-in-ensembl/)

RNA-seq often makes a compelling case that two or more genes are joined by
splicing

Tools like mikado
[(Venturini et al. 2018)](https://academic.oup.com/gigascience/article/7/8/giy093/5057872)
treat these as artifactual fusions or chimeras, sometimes traceable to tandem
duplication, but they are very common in real data

## Splicing

### Non-canonical splice sites

Almost every intron begins with GT (the donor site, at its 5' end) and ends with
AG (the acceptor site, at its 3' end). The major, or U2-type, spliceosome
removes these introns. About 1% of introns begin with GC instead of GT, and the
major spliceosome removes those too.

Cells also have a second, minor (U12-type) spliceosome, which removes a rare
class of introns (fewer than 0.5% of human introns). The first of these to be
found began with AT and ended with AC, but most begin with GT and end with AG
like ordinary introns. The class is defined by longer conserved sequences at the
5' splice site and at the branch point, the A inside the intron that the cut 5'
end attaches to. A few AT-AC introns are removed by the major spliceosome.

[(Minor spliceosome)](https://en.wikipedia.org/wiki/Minor_spliceosome)

### Cryptic splice sites and cryptic exons

A cryptic splice site is a sequence that looks like a splice site but is
normally not used. It becomes active when a mutation damages the normal site
nearby or when the levels of splicing factors change. Variants deep inside
introns are a major source and account for a large fraction of splice-disrupting
events in genetic disease.

![Cryptic exons, poison exons, exitrons, intron retention and wobble splicing on the same three-exon gene](img/splicing_outcomes.svg)

The figure draws the splicing patterns from this section and the next four on
the same three-exon gene. A premature termination codon (PTC) is a stop codon
that comes too early in the mRNA. The cell detects such mRNAs and destroys them,
a process called nonsense-mediated decay (NMD)

When two cryptic sites on either side of a stretch of intron are used together,
that stretch is included in the mRNA as a cryptic exon. A cryptic exon usually
contains a PTC, so NMD destroys the transcript, which makes cryptic exons hard
to detect in RNA-seq.

TDP-43 is an RNA-binding protein that normally blocks inclusion of nonconserved
cryptic exons. In the neurodegenerative diseases ALS and FTD, TDP-43 is depleted
from the nucleus, and cryptic exons appear in neuronal mRNAs like STMN2 and
UNC13A [(Ling et al. 2015)](https://www.science.org/doi/10.1126/science.aab0983)
[(Ma et al. 2022)](https://www.nature.com/articles/s41586-022-04424-7)

Review article
[(Kapustin et al. 2011)](https://academic.oup.com/nar/article/39/14/5837/1382796)
and one on the cryptic exon side
[(Mehta et al. 2023)](https://link.springer.com/article/10.1186/s13024-023-00608-5)

Snaptron, from Ben Langmead's group, indexes huge amounts of public RNA-seq and
surfaces many kinds of cryptic splicing
[(Snaptron)](http://snaptron.cs.jhu.edu/), and SpliceVault re-analyzes public
RNA-seq to predict cryptic activation empirically
[(Dawes et al. 2023)](https://www.nature.com/articles/s41588-022-01293-8)

See also poison exons

### Poison exons

Poison exons are conserved alternative exons that contain a premature
termination codon (PTC). When included via alternative splicing, the PTC
triggers NMD, degrading the transcript. Unlike cryptic exons which are
aberrantly activated, poison exons are a deliberate gene regulation mechanism:
cells fine-tune protein levels by adjusting the ratio of productive
(poison-exon-skipped) vs. NMD-targeted (poison-exon-included) transcripts.

Splicing factors like SR proteins and hnRNPs autoregulate their own levels via
poison exon inclusion.

Antisense oligonucleotides (ASOs) are short synthetic nucleic acids that bind a
chosen RNA. An ASO that blocks inclusion of a poison exon raises the amount of
protein made from that gene, which can be used as a therapy.

Review
[(Neil et al. 2025)](https://www.sciencedirect.com/science/article/pii/S0165614725000021)

Poison exons in neurodevelopment and disease
[(Carvill & Mefford 2020)](https://pmc.ncbi.nlm.nih.gov/articles/PMC8042789/)

### Exitrons

Exitrons (exonic introns) are internal regions within protein-coding exons that
can be spliced out like introns. When an exitron is retained it is translated as
part of the protein. When it is spliced out, the protein loses those amino acids
(if the exitron length is a multiple of 3) or the reading frame shifts.

Exitron splicing is dramatically elevated in cancer: one study found 63% of
human coding genes are affected in tumors vs. 17% in normal tissue, and they can
generate tumor-specific neoepitopes, new peptides that the immune system can
recognize
[(Wang et al. 2021)](<https://www.cell.com/molecular-cell/fulltext/S1097-2765(21)00223-9>)

Original paper defining exitrons
[(Marquez et al. 2015)](https://genome.cshlp.org/content/25/7/995.full)

### Wobble splicing

When a splice signal is repeated, as in NAGNAG at an acceptor or GYNGYN at a
donor, the spliceosome can use either copy. The two choices are 3 bases apart,
so the resulting proteins differ by one amino acid

"Another mechanism introducing small variations to protein isoforms is wobble
splicing. Here, a GYN repeat at the donor splice site (5’ splice site; Y stands
for C or T and N stands for A, C, G, or T) or an NAG repeat at the acceptor
splice site (3’ splice site) leads to subtle length variations in the spliced
transcripts and finally to alternative isoforms differing in few amino acids."
[(Hatje et al. 2019)](https://onlinelibrary.wiley.com/doi/full/10.1002/bies.201900066)

### Intron retention

Intron retention (IR) leaves intron sequence unspliced in the mature RNA. It
happens in both normal and disease conditions, and retained-intron transcripts
often undergo nonsense-mediated decay.

[(Alternative splicing)](https://en.wikipedia.org/wiki/Alternative_splicing)

Review:
[(Porras-Tobias et al. 2025)](https://pmc.ncbi.nlm.nih.gov/articles/PMC12385487/)

### Loop-out exon skipping via inverted Alu repeats

Alu elements are short repeats, about 300 bp long, with over a million copies in
the human genome. When two Alus sit on either side of an exon in opposite
orientations, their RNA copies can base-pair with each other. The pairing folds
the RNA into a hairpin with the exon in the loop, and the spliceosome skips that
exon. The RNA structure causes the skipping, with no splicing factor involved.
~707 human exons are affected, including one in TBXT (linked to tail loss in
hominoids).

[(Denisko et al. 2026)](https://academic.oup.com/nar/article/54/6/gkag196/8539533)

### Backsplicing and circRNAs

Ordinary splicing joins the end of an exon to the start of an exon downstream of
it. Backsplicing joins the end of an exon to the start of an exon upstream of
it, which closes the RNA into a circle called a circRNA. A gene can make several
different circles by backsplicing between different pairs of exons

![Circular RNA biogenesis](img/circrna_biogenesis.jpg)

Figure from Dawoud et al.
[(Dawoud et al. 2023)](https://doi.org/10.1016/j.ncrna.2022.09.011)

See
[(Zhang et al. 2020)](https://academic.oup.com/nar/article/48/4/1779/5715065)

### Very large number of isoforms in Dscam

Dscam is a Drosophila gene in which several exons each come in many alternative
versions, and each mRNA includes one version of each

Dscam has 24 exons. Exon 4 has 12 alternative versions, exon 6 has 48, exon 9
has 33 and exon 17 has two. Exons 4, 6 and 9 give 12 × 48 × 33 = 19,008
different extracellular domains, and the two versions of exon 17 double that to
38,016 possible proteins from one gene.

[(DSCAM)](https://en.wikipedia.org/wiki/DSCAM)
[(WikiGenes)](https://web.archive.org/web/2023/https://www.wikigenes.org/e/gene/e/35652.html)

### Self-splicing RNA

Normally RNA is spliced by the spliceosome, a complex of proteins and small
nuclear RNAs (snRNAs) in which the snRNAs perform the chemical reaction. Some
introns need no spliceosome: the intron RNA folds into a shape that cuts itself
out and joins the exons

Group I introns use a free guanosine as a cofactor to catalyze their own
excision
[(Group I catalytic intron)](https://en.wikipedia.org/wiki/Group_I_catalytic_intron)

Group II introns use a different mechanism (the intron is released as a lariat,
a loop with a tail, as spliceosomal introns are) and are thought to be
evolutionary ancestors of the spliceosome
[(Group II intron)](https://en.wikipedia.org/wiki/Group_II_intron)

### Bulge helix bulge introns (archaeal tRNA)

Archaea (and some other organisms) splice tRNA introns whose ends fold into a
"bulge-helix-bulge" motif, cut by a tRNA splicing endonuclease rather than the
spliceosome

![Bulge-helix-bulge tRNA intron](img/bhb.jpg)

From
[(Randau & Söll 2008)](https://www.embopress.org/doi/full/10.1038/embor.2008.101)

The figure above shows that the orange part is excised as an intron for the tRNA

### Twintron

A twintron is an intron-within-an-intron. The internal intron must be spliced
first before the outer one can be recognized and spliced (if the internal one
does not need to be spliced first, it is simply called a nested intron).

See [(Twintron)](https://en.wikipedia.org/wiki/Twintron)

![Twintron conformations](img/twintron.png)

Figure from
[(Hafez & Hausner 2015)](https://doi.org/10.1080/15476286.2015.1103427) showing
twintron conformations with a) spliceosomal introns b) group I/II self-splicing
introns and c) tRNA/bulge helix bulge type introns

### Introns in viruses

Introns were first discovered in adenovirus transcripts (1977), not in a
cellular gene — a finding that won Roberts and Sharp the Nobel Prize

[(Intron)](https://en.wikipedia.org/wiki/Intron#Discovery_and_etymology)
[(T-even intron thesis, ProQuest)](https://www.proquest.com/docview/303935681/)

### Post-Transcriptional Exon Shuffling (PTES)

While the exon structure of most mRNAs follows the linear sequence of the
transcribed DNA, there are a few cases where mature mRNAs contain exons in a
non-linear order, with an exon placed before one that precedes it in the gene.
non-linear order.

Al-Balool et al. (2011) validated several cases of PTES in human genes that are
evolutionarily conserved, including _MAN1A2_, _PHC3_, _TLE4_, and _CDK13_:
[(Al-Balool et al. 2011)](https://genome.cshlp.org/content/21/11/1788.short)

## Trans-splicing, operons, and shared exons

### Adding leader sequence to mRNA

Ordinary splicing joins exons of one RNA molecule (cis-splicing). Trans-splicing
joins pieces of two separate RNA molecules. In spliced leader trans-splicing, a
short leader sequence from a small RNA is attached to the 5' end of many
different mRNAs.

"About 70% of C. elegans mRNAs are trans-spliced to one of two 22 nucleotide
spliced leaders. SL1 is used to trim off the 5' ends of pre-mRNAs and replace
them with the SL1 sequence. This processing event is very closely related to
cis-splicing, or intron removal."

The region that is spliced out is called an outron

[(Blumenthal, WormBook)](http://www.wormbook.org/chapters/www_transsplicingoperons/transsplicingoperons.html)

![Spliced leader trans-splicing mechanism](img/spliced_leader.jpg)

Figure from Lasda & Bhatt (2013)
[(Bitar et al. 2013)](https://pmc.ncbi.nlm.nih.gov/articles/PMC3795323/)

The leader sequence only affects the untranslated region of the mRNA, so it does
not change the resulting protein.

This mechanism has evolved independently 10+ times across very different
organisms. In trypanosomes, 100% of mRNAs get a spliced leader added — it is the
only way to produce individual mRNAs from their polycistronic transcripts
[(Clayton 2019)](https://royalsocietypublishing.org/doi/10.1098/rsob.190072)

In dinoflagellates, all mRNAs also get a spliced leader
[(Zhang et al. 2007)](https://www.pnas.org/doi/10.1073/pnas.0700258104)

Tunicates are the only chordates known to use it, first the ascidian Ciona
intestinalis
[(Vandenberghe et al. 2001)](https://genesdev.cshlp.org/content/15/3/294.abstract)
and then Oikopleura dioica
[(Ganot et al. 2004)](https://pmc.ncbi.nlm.nih.gov/articles/PMC507004/)

Copepod crustaceans use it too (discovered 2015), even though insects and most
other arthropods do not
[(Yang et al. 2015)](https://www.nature.com/articles/srep17411)

Also found in flatworms, rotifers, ctenophores, glass sponges, chaetognaths,
euglenids, and cryptomonads
[(Douris et al. 2010)](https://academic.oup.com/mbe/article/27/3/684/1002183)

The leader sequences are very similar within a phylum but totally different
between phyla, suggesting many independent origins
[(Bitar et al. 2013)](https://www.frontiersin.org/journals/genetics/articles/10.3389/fgene.2013.00199/full)

The basal nematode Trichinella spiralis is an outlier — instead of the standard
SL1, it has at least 15 diverse non-canonical spliced leaders
[(Pettitt et al. 2008)](https://pmc.ncbi.nlm.nih.gov/articles/PMC2271357/)

### Polycistronic transcripts/operons

An operon is a group of neighbouring genes transcribed together as one RNA,
called a polycistronic transcript. Operons are prevalent in bacteria but not
common in eukaryotes. They are common in C. elegans, where an operon holds two
or more closely spaced genes that point the same way. The operon is transcribed
as one RNA, and trans-splicing cuts it into individual mRNAs

[(WormBook)](http://www.wormbook.org/chapters/www_overviewgenestructure.2/genestructure.html)

Polycistronic transcripts have also been found in kinetoplastids, green algae,
red algae, certain fungi and the apicomplexan parasite Cryptosporidium parvum

[(Xiao et al. 2025)](https://www.biorxiv.org/content/10.1101/2025.01.17.633476v1.full.pdf)

### Trans-splicing of exons on different strands

In C. elegans, transcripts from opposite strands, eri-6 and eri-7, are joined in
trans to make the eri-6/7 mRNA

[(Fischer et al. 2008)](https://pmc.ncbi.nlm.nih.gov/articles/PMC2756026/)

In land plant chloroplasts, exon 1 of the ribosomal protein gene rps12 sits far
from exons 2 and 3, and trans-splicing joins the separate transcripts. Genome
annotation tools regularly get the gene model wrong
[(Schmitz-Linneweber et al. 2006)](https://doi.org/10.1105/tpc.106.046110)
[(Chakraborty 2016)](https://doi.org/10.1101/094441)

### Exon shared across different genes

An example from drosophila, C. elegans, and rat shows a gene with a 5' exon
being shared between two genes

![A 5' exon shared between two genes](img/twosplice.png)

[(Rand et al. 2000)](https://www.fasebj.org/doi/full/10.1096/fj.00-0313rev)

An example here shows 5'UTR exons shared across different olfactory receptor
genes ("Some OR genes share 5'UTR exons")

[(Barnes et al. 2019)](https://www.biorxiv.org/content/biorxiv/early/2019/09/19/774612.full.pdf)

**ANG** (angiogenin/RNASE5) and **RNASE4** share a non-coding first exon on
chr14q11.2, then diverge via alternative splicing into separate coding
sequences. Both are RNase A superfamily members; ANG is an angiogenic
ribonuclease with ALS-associated mutations. The shared-exon arrangement is
conserved in mouse.

![ANG and RNASE4 sharing a non-coding first exon](img/ang.png)

[(Dyer & Rosenberg 2005)](https://academic.oup.com/nar/article/33/3/1077/1064173)
(Dyer & Rosenberg 2005)

The UGT1A locus has thirteen alternative first exons, four of them pseudogenes,
each with a separate promoter and each spliced to the same four downstream
exons. The result is nine proteins with nine gene symbols, UGT1A1 to UGT1A10,
that share most of their sequence
[(UGT1A1)](https://en.wikipedia.org/wiki/UGT1A1)

The clustered protocadherins are built the same way. In the α and γ clusters,
each large variable exon has a separate promoter and is spliced to a shared set
of constant exons [(Protocadherin)](https://en.wikipedia.org/wiki/Protocadherin)

## Translation

### Translational frameshift/Ribosomal frameshift/Programmed ribosomal frameshift

A ribosome reads mRNA three bases at a time. In a programmed frameshift, the
ribosome slips one base backward (-1) or forward (+1) at a specific site and
continues reading in the new frame, so one mRNA can make two different proteins.

[(Translational frameshift)](https://en.wikipedia.org/wiki/Translational_frameshift)

[(ScienceDirect Topics)](https://www.sciencedirect.com/topics/neuroscience/ribosomal-frameshifting)

SARS-CoV-2 uses ribosomal frameshifting and this video shows a 3D animation of
the process, showing a 'pseudoknot' in the RNA contributes to it
[(SciTech Daily)](https://www.youtube.com/watch?v=gLcueW61QMU)

Another lecture explaining frameshift in viruses
[(MicrobeTV)](https://youtu.be/b5BX5A3dGUQ?t=2980)

In retroviruses like HIV, the gag and pol genes overlap in different reading
frames. A -1 ribosomal frameshift at a "slippery sequence" between them produces
the Gag-Pol fusion polyprotein at ~5% efficiency, while the other 95% of
ribosomes terminate at the gag stop codon and produce only Gag. This ratio is
critical — altering it is lethal to the virus. The Gag-Pol polyprotein is then
cleaved by the viral protease (which is itself part of the polyprotein) to
produce reverse transcriptase, integrase, and protease.

[(Pol (HIV))](<https://en.wikipedia.org/wiki/Pol_(HIV)>)

![Ribosomal frameshift](img/ribosomal_frameshift.jpg)

Figure from Atkins et al. (2016) showing the ribosome encountering a slippery
sequence (X XXY YYZ) and downstream RNA stimulatory element (pseudoknot) that
together promote -1 programmed ribosomal frameshifting
[(Hill & Brierley 2023)](https://pmc.ncbi.nlm.nih.gov/articles/PMC7618472/)

### Ribosome hopping

"Ribosome hopping involves ribosomes skipping over large portions of an mRNA
without translating them"
[(Lang et al. 2014)](https://pubmed.ncbi.nlm.nih.gov/24711422/)

The classic example is bacteriophage T4 gene 60, where the ribosome bypasses a
50-nucleotide coding gap — about half of ribosomes successfully make the hop
[(Maldonado & Herr 1998)](https://pmc.ncbi.nlm.nih.gov/articles/PMC107096/)

### Internal Ribosome Entry Sites (IRES)

A ribosome normally attaches at the cap on the 5' end of an mRNA and scans along
it to the start codon. An IRES is a folded stretch of RNA that lets a ribosome
attach in the middle of the mRNA and start translating there, with no cap
needed. Many viruses use an IRES to get their RNA translated by host ribosomes.
Some cellular mRNAs also contain IRES elements, allowing them to be translated
under stress conditions when cap-dependent translation is shut down.

[(Internal ribosome entry site)](https://en.wikipedia.org/wiki/Internal_ribosome_entry_site)

### Upstream ORFs (uORFs)

Many mRNAs contain small open reading frames in their 5' UTR, upstream of the
main protein-coding ORF. These uORFs are translated by ribosomes before they
reach the main start codon, and can regulate translation of the downstream
protein — often by reducing its translation efficiency, but sometimes by
producing small functional peptides. About 50% of human mRNAs contain uORFs, yet
they are routinely ignored by gene annotation pipelines.

[(Upstream open reading frame)](https://en.wikipedia.org/wiki/Upstream_open_reading_frame)

### Stop codon readthrough/translational readthrough

In translational readthrough, the ribosome reads a stop codon as an amino acid
and continues translating, which adds extra amino acids to the end of the
protein. A mutated tRNA can cause it, and so can particular sequences next to
the stop codon.

Readthrough is very common in viruses and bacteria, and humans, yeast and
Drosophila use it to regulate genes. In human malate dehydrogenase, about 4% of
ribosomes read through the stop codon. The amino acid inserted depends on the
stop codon: Gln, Tyr and Lys have been found at UAA and UAG, and Cys, Trp and
Arg at UGA.

[(Stop codon)](https://en.wikipedia.org/wiki/Stop_codon#Translational_readthrough)

## Codons

### Codon tables

Most organisms use the "standard genetic code", but alternative codes are common
across the tree of life — especially in mitochondria, ciliates, and mycoplasma.
The NCBI genetic code table lists these variants

[(NCBI genetic codes)](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi#SG31)

One article explains how alternative genetic codes work
[(Ma et al. 2018)](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6207430/)

In vertebrate mitochondria, UGA codes for tryptophan instead of stop, and
AGA/AGG code for stop instead of arginine — a direct reversal of the standard
code
[(NCBI genetic codes)](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi#SG2)

The number of known alternative codes keeps growing — NCBI is currently up to
table 33, and computational screening of 250,000+ genomes (including
metagenome-assembled genomes) has found additional codes not yet officially
adopted [(Shulgina & Eddy 2021)](https://elifesciences.org/articles/71402)

### Alternative start codons

Not every gene starts with AUG. Among known E. coli genes the start codon is AUG
in 83%, GUG in 14% and UUG in 3%. One study measured how well translation starts
in E. coli at each of the 64 codons, using GFP as the reporter

[(ScienceDaily)](https://www.sciencedaily.com/releases/2017/02/170221080506.htm)

Testing in eukaryotes has also revealed alternative starts being viable
[(Start codon)](https://en.wikipedia.org/wiki/Start_codon#Eukaryotes)

### 4-base/quaternary/quadruplet codons

Codons are three bases long, but engineered tRNAs with a four-base anticodon can
decode 4-base codons, which could be used to add amino acids outside the 20
canonical ones

review [(Siddika et al. 2022)](https://elifesciences.org/articles/78869)

evolving improved 4-base efficiency
[(DeBenedictis et al. 2021)](https://www.nature.com/articles/s41467-021-25948-y)

### Stop codon re-assignment

Two amino acids are encoded by codons that normally stop translation. The "opal"
(UGA) codon encodes selenocysteine
[(Selenocysteine)](https://en.wikipedia.org/wiki/Selenocysteine) in all domains
of life, humans included: a stem-loop in the mRNA called a SECIS element
[(SECIS element)](https://en.wikipedia.org/wiki/SECIS_element) tells the
ribosome to read that UGA through, and the products are
[selenoproteins][(Selenoprotein)](https://en.wikipedia.org/wiki/Selenoprotein),
of which the human selenoproteome has 25
[(Kryukov et al. 2003)](https://www.science.org/doi/10.1126/science.1083516)

The "amber" (UAG) codon encodes pyrrolysine
[(Pyrrolysine)](https://en.wikipedia.org/wiki/Pyrrolysine) in some archaea and
bacteria but not in humans, and needs only two genes to decode it: pylT, an
unusual tRNA with a CUA anticodon, and pylS, the synthetase that charges it.
Three more, pylB, pylC and pylD, make the amino acid from lysine.

Several other stop codon modifications are described here
[(Baranov et al. 2015)](https://www.nature.com/articles/nrg3963)

### Stop codons can be created by RNA editing

In mammalian apolipoprotein B, RNA editing introduces a premature stop codon
rather than removing one. The default unedited mRNA encodes the full-length B100
isoform (550 kDa). In the intestine, C-to-U editing at nucleotide 6666 converts
a glutamine codon (CAA) into a stop codon (UAA), producing the truncated B48
isoform (265 kDa). This is one of the best-characterized examples of RNA editing
altering protein output.

[(Greeve et al. 1993)](https://pubmed.ncbi.nlm.nih.gov/8409768/)

### Ciliates with "No stop codons"

Some ciliates have reassigned stop codons to amino acids. In two species all 64
codons can encode an amino acid, and one or all three of the usual stop codons
also still end translation. Whether such a codon stops translation depends on
the sequence around it and not only on its three letters
[(Swart et al. 2016)](https://pubmed.ncbi.nlm.nih.gov/27426948/)

See also how Ciliates perform programmed DNA elimination (see that section) and
have some of the smallest known introns (see small introns section)

## New genes

### Chimeric genes

Chimeric genes (also called gene fusions) are formed when parts of two or more
previously separate genes combine into a single new gene. This can happen
through several mechanisms: retrotransposition of an mRNA into or near another
gene (the mRNA is copied back into DNA and inserted in the genome), tandem
duplication followed by fusion, unequal crossing-over between paralogs,
transposon-mediated capture of gene fragments, or even readthrough transcription
followed by retroposition. While many chimeric genes are nonfunctional, some
acquire novel functions and are positively selected.

The gene Jingwei is a chimera (or fusion) of two genes, alcohol dehydrogenase
and yellow emperor in Drosophila. Many chimeras are damaging but this has been
selected for. Remarkably, two other chimeric genes (Adh-Finnegan and Adh-Twain)
also independently derived from Adh via retroposition in different Drosophila
lineages -- parallel chimeric gene evolution from the same parent gene
[(Zhang et al. 2004)](http://www.pnas.org/content/101/46/16246)
[(Jones & Begun 2005)](https://www.pnas.org/doi/10.1073/pnas.0503528102)

Two Cytochrome P450 genes that don't confer any insecticide resistance on their
own but a chimeric P450 does
[(Joußen et al. 2012)](https://pubmed.ncbi.nlm.nih.gov/22949643/)

SDIC in Drosophila melanogaster is a chimera of annexin X and cytoplasmic dynein
intermediate chain that converted a cytoplasmic motor protein into a sperm-tail
motor protein by replacing the original functional domain. Present in ~10 tandem
copies on the X chromosome, it boosts sperm competition
[(Nurminsky et al. 1998)](https://www.nature.com/articles/25126)

Sphinx is a chimeric gene formed by retroposition of an ATP synthase gene that
accumulated nonsense mutations and became a noncoding RNA. Despite losing all
coding potential, it regulates male courtship behavior in Drosophila -- knockout
causes increased male-male courtship
[(Wang et al. 2002)](https://www.pnas.org/doi/10.1073/pnas.072066399)

TRIMCyp is a fusion of TRIM5 and cyclophilin A created when L1
retrotransposition inserted CypA cDNA into TRIM5. The fusion protein restricts
HIV-1 infection. The same chimeric gene arose independently in both owl monkeys
and pigtailed macaques via separate retrotransposition events -- convergent
evolution at the gene-structure level
[(Nisole et al. 2004)](https://www.pnas.org/doi/10.1073/pnas.0404640101)

The antifreeze glycoprotein (AFGP) gene in Antarctic notothenioid fish evolved
from a trypsinogen gene. The entire protein core was replaced by de novo
amplification of a 9-nucleotide repeat from a tiny element at the boundary of
trypsinogen's first intron. The resulting protein has zero sequence homology to
its parent gene
[(Chen et al. 1997)](https://www.pnas.org/doi/10.1073/pnas.94.8.3811)

### Transposon-mediated chimeric genes

Transposons can capture fragments of host genes during excision or replication
and carry them to new genomic locations, creating chimeric genes. This
"transduplication" occurs across multiple transposon superfamilies and is a
major source of new genes, especially in plants.

Pack-MULEs in rice carry fragments from >1,000 genes, with ~23% fusing fragments
from multiple loci into chimeric ORFs. Also found in maize and the dicot Lotus
japonicus, suggesting this predates the monocot-dicot split
[(Jiang et al. 2004)](https://www.nature.com/articles/nature02953)

Helitrons (rolling-circle transposons) capture genes too, and are found in
maize, bats, fungi, insects, and nematodes
[(Grabundzija et al. 2016)](https://www.nature.com/articles/ncomms10716)

Gene capture has been observed in real time with Pack-CACTA elements in
Arabidopsis
[(Catoni et al. 2019)](https://academic.oup.com/nar/article/47/3/1311/5198529)

A broad survey found gene-capturing "Pack-TYPE" elements across all major DNA
transposon superfamilies (MULEs, CACTAs, Harbingers, hATs)
[(Gisby & Catoni 2022)](https://journals.plos.org/plosgenetics/article?id=10.1371/journal.pgen.1010078)

### Retrogenes (processed pseudogenes that came back)

When a retrotransposon reverse-transcribes an mRNA and pastes the copy back into
the genome, that copy has no introns and usually lands nowhere useful — a
processed pseudogene. Some pick up a promoter and become functional retrogenes
with an expression pattern of their own. GLUD2 is an intronless retrocopy of
GLUD1 that landed on the X chromosome in the hominoid lineage and is now
expressed in brain and testis. Paralogs, in other words, need not share an
intron-exon structure.

[(Kaessmann et al. 2009)](https://doi.org/10.1038/nrg2487)
[(Burki & Kaessmann 2004)](https://doi.org/10.1038/ng1431) (GLUD2)

## DNA structure and genome organization

### Complex DNA structures

The standard right-handed double helix is B-DNA, but A-DNA and left-handed Z-DNA
also form. There are also triple-stranded forms and four-stranded forms such as
the G-quadruplex, which G-rich sequence folds into, and the i-motif. as the
G-quadruplex and the i-motif."
[(Nucleic acid double helix)](https://en.wikipedia.org/wiki/Nucleic_acid_double_helix)
[(Triple-stranded DNA)](https://en.wikipedia.org/wiki/Triple-stranded_DNA)

### Maxicircle architecture

Trypanosomes are single-celled parasites. Their mitochondrial DNA, called
kinetoplast DNA, is a network of interlocked circles of two types. Maxicircles
(~20-40 kb) encode the mitochondrial genes, but many of their transcripts are
"cryptogenes" that cannot be translated until RNA editing inserts and deletes
many U's. The guide RNAs that direct this editing are encoded on thousands of
minicircles (~1 kb each) in the same network. See also the RNA editing section.

![Kinetoplast DNA network](img/maxicircle.png)

Figure from
[(ScienceDirect Topics)](https://www.sciencedirect.com/topics/agricultural-and-biological-sciences/kinetoplast-dna)

[(Read et al. 2016)](https://pmc.ncbi.nlm.nih.gov/articles/PMC4835692/)

### Fragmented mitochondrial genomes

Mitochondrial genomes are usually a single circular (or linear) molecule, but in
dinoflagellates they are broken into multiple small linear chromosomes (~6-10 kb
each). Only 3 protein-coding genes remain (cox1, cox3, cob), and even those are
split into fragments that must be separately transcribed and pieced together
[(Nash et al. 2007)](https://academic.oup.com/mbe/article/24/7/1528/987488)

### Polytene chromosomes and endoreplication

Some cells — famously insect salivary glands — copy their chromosomes through
repeated rounds of replication without cell division, giving giant banded
chromosomes
[(Polytene chromosome)](https://en.wikipedia.org/wiki/Polytene_chromosome)

![Polytene chromosome banding](img/polytene.png)

Figure source
[(Stormo & Fox 2017)](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5768140/)

Each round of replication without division doubles the number of DNA strands, so
ten rounds give 2^10 = 1,024 strands lying side by side, and their alignment
produces the banding pattern. Polytene chromosomes occur in the larval salivary
glands of many flies (Diptera), where the extra copies increase production of
mRNA for the glue protein that larvae use to attach themselves to a surface
[(Steven M. Carr)](https://www.mun.ca/biology/scarr/Polytene_Chromosomes.html)

Endoreplication is not confined to salivary glands. Human liver and placenta
carry polyploid cells in an otherwise diploid organism, which is called
endopolyploidy
[(Schoenfelder & Fox 2015)](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4442802/)

It also shows up as a genome assembly problem: a PAG talk on the vanilla bean
genome reported heavy endoreplication driving very uneven sequencing coverage,
so the team picked the tissue samples with the least of it
[(PAG 30 abstract)](https://plan.core-apps.com/pag_2023/abstract/e26dbeb1-df8f-4c57-a062-dcaf881b79f4)

### Programmed DNA elimination

"While we commonly assume the genome to be largely identical across different
cells of a multicellular organism, a number of species undergo a developmental
regulated elimination process by which the genome in somatic cells is reduced,
while the germline genome remains intact. This process, called Programmed DNA
Elimination (PDE), affects a number of species including copepod crustaceans,
lamprey fish, single-celled ciliates and nematode worms (though not C.
elegans!)."

From ISMB2023 video "Deciphering developmentally programmed DNA elimination in
Mesorhabditis nematodes" [(ISCB)](https://www.youtube.com/watch?v=2x6ElKeISRY)

Ciliates are the most extreme case. A ciliate cell has two nuclei: a germline
micronucleus that is passed to offspring, and a somatic macronucleus that is
built from a copy of it and used for gene expression. Spirotrich ciliates like
Oxytricha eliminate over 95% of the germline genome when building the
macronucleus, including virtually all transposons. Even in Tetrahymena and
Paramecium, 20-30% of the germline genome is discarded
[(Chalker et al. 2013)](https://pmc.ncbi.nlm.nih.gov/articles/PMC3839606/)

![Programmed DNA elimination in Tetrahymena](img/pde_tetrahymena.jpg)

Figure from Noto & Mochizuki (2017)
[(Noto & Mochizuki 2017)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5666084/)

See also the term "internal eliminated sequences" (IES)

Germline-restricted chromosomes (GRCs) are the same trick applied to a whole
chromosome: accessory chromosomes that occur only in germ cells and are
eliminated from somatic cells during embryo development, seen in several
unrelated animal taxa and inherited in strikingly non-Mendelian ways
[(Borodin et al. 2022)](https://pmc.ncbi.nlm.nih.gov/articles/PMC9508068/)

PDE, GRCs, VDJ recombination and bacterial CRISPR spacer acquisition are all
cases of organisms editing their own genomes, reviewed in "How and when
organisms edit their own genomes"
[(Hanlon et al. 2025)](https://www.nature.com/articles/s41588-025-02230-1)

## Genome size and karyotype

### Microchromosomes

Birds and most reptiles have chromosomes of two size classes: a handful of large
macrochromosomes plus 20-30 tiny microchromosomes. Chicken is 2n=78, roughly 10
macro and 28 micro pairs. Microchromosomes are gene dense and GC rich, and they
recombine and evolve faster than the macrochromosomes. They look like the
ancestral vertebrate state, with mammalian lineages having fused most of them
into larger chromosomes.

[(Waters et al. 2021)](https://www.pnas.org/doi/10.1073/pnas.2112494118)

Short-read bird assemblies long left many microchromosomes fragmented or missing
entirely, so a "complete" genome could quietly omit a chunk of the gene catalog.

### B chromosomes

B chromosomes are extra chromosomes that some individuals of a species have and
others do not, known from thousands of plants, animals, and fungi. Most are
heterochromatic (tightly packed and mostly silent) and gene poor, and many are
inherited by more than the 50% of offspring that Mendel's laws predict, which is
called drive.

Variable B counts inside a species are a practical trap for assembly: sequence
present in one individual and absent in another inflates apparent heterozygosity
and leaves regions collapsed or duplicated.

[(B chromosome)](https://en.wikipedia.org/wiki/B_chromosome)
[(Houben et al. 2014)](https://doi.org/10.1007/s00018-013-1437-7)

### Holocentric chromosomes

C. elegans, many insects including butterflies and moths, and some plants have
no single centromere. The kinetochore, the structure that spindle fibres attach
to during cell division, forms along the whole length of the chromosome. A
broken fragment still segregates normally, so fissions and fusions survive and
karyotypes within a genus can vary wildly
[(Holocentric chromosome)](https://en.wikipedia.org/wiki/Holocentric_chromosome)

### Largest genomes

![Genome sizes from 112 kb to about 1 Tb on a log scale](img/genome_sizes.png)

[scripts/genome_sizes/genome_sizes.R](scripts/genome_sizes/genome_sizes.R) draws
the plot from the two lists below, plus human and E. coli for scale

Just some honorable mentions for largest genome

- Polychaos dubium (formerly Amoeba dubia) - ~600-1300Gbp (unsequenced, 1968
  back of envelope measurement, needs confirmation)
  [(Polychaos dubium)](https://en.wikipedia.org/wiki/Polychaos_dubium)
  [(BioNumbers)](https://bionumbers.hms.harvard.edu/bionumber.aspx?&id=117342)
- Dinoflagellates - up to 250Gbp (unsequenced, 1987 book referenced in this
  paper, needs confirmation, has weird chromosome "rod-like" structures)
  [(Nand et al. 2021)](https://www.nature.com/articles/s41588-021-00841-y)
- Tmesipteris oblanceolata (fork fern) - ~160Gbp (unsequenced)
  [(Kozlov 2024)](https://www.nature.com/articles/d41586-024-01567-7)
- Paris japonica (Japanese woodland herb) - ~149Gbp (unsequenced)
  [(Paris japonica)](https://en.wikipedia.org/wiki/Paris_japonica)
- Tmesipteris obliqua (fern) - ~147Gbp (unsequenced) -
  [(Tmesipteris obliqua)](https://en.wikipedia.org/wiki/Tmesipteris_obliqua)
- South American lungfishes (Lepidosiren paradoxa) - ~91Gbp (sequenced)
  [(Schartl et al. 2024)](https://www.nature.com/articles/s41586-024-07830-1)
- European mistletoe - ~90Gbp (sequenced)
  [(Darwin Tree of Life)](https://www.darwintreeoflife.org/news_item/2022-the-year-we-built-the-biggest-genome-in-britain-and-ireland/)
- Antarctic krill - ~48Gbp (sequenced)
  [(Shao et al. 2023)](<https://www.cell.com/cell/pdf/S0092-8674(23)00107-1.pdf>)
- Neoceratodus forsteri (Australian lungfish) - ~43Gbp (sequenced)
  [(Fox, Smithsonian)](https://www.smithsonianmag.com/smart-news/australian-lungfish-has-biggest-genome-ever-sequenced-180976837/)
  [(NCBI Genome)](https://www.ncbi.nlm.nih.gov/genome/?term=Neoceratodus+forsteri)
- Ambystoma mexicanum (axolotl) - ~32Gbp (sequenced)
  [(Axolotl)](https://en.wikipedia.org/wiki/Axolotl)
  [(NCBI Genome)](https://www.ncbi.nlm.nih.gov/genome/?term=axolotl)
- Allium ursinum (wild garlic) - ~30Gbp (unsequenced, a low-coverage survey of
  its repeats is at [(Peška et al. 2019)](https://doi.org/10.3390/ijms20030733))
  [(Onion Test)](https://en.wikipedia.org/wiki/Onion_Test)

Inspired by twitter thread
[(@PetrovADmitri)](https://twitter.com/PetrovADmitri/status/1506824610360168455)

Also see
[(Animal Genome Size Database)](http://www.genomesize.com/statistics.php?stats=entire#stats_top)

See also the plant C-value database, which is a measurement you will sometimes
see instead of base pair length
[(Kew Plant C-values)](https://cvalues.science.kew.org/) ("C-value is the
amount, in picograms, of DNA contained within a haploid nucleus")

### Smallest genomes

On the other end of the scale, some obligate endosymbionts have extremely
reduced genomes:

- Nasuia deltocephalinicola — ~112 kb, the smallest known cellular genome
  [(Bennett & Moran 2013)](https://academic.oup.com/gbe/article/5/9/1675/555845)
- Carsonella ruddii — ~160 kb
  [(Nakabachi et al. 2006)](https://www.science.org/doi/10.1126/science.1134196)
- Mycoplasma genitalium — ~580 kb, used as the basis for "minimal genome"
  studies
  [(Fraser et al. 1995)](https://www.science.org/doi/10.1126/science.270.5235.397)

Meanwhile, some giant viruses have genomes larger than these bacteria —
Pandoraviruses reach ~2.5 Mb, blurring the line between viruses and cellular
life
[(Philippe et al. 2013)](https://www.science.org/doi/10.1126/science.1239181)

## DNA modifications

There are many chemical modifications that can happen to DNA, leading to an
"extended alphabet" with functional changes.

The most common is 5mC, a methylated cytosine, usually in a CpG (a C followed by
a G). Others include 6mA and oxidized derivatives of 5mC such as 5hmC

Many other modifications exist, see [(DNAmod)](https://dnamod.hoffmanlab.org/)

## RNA

### RNA editing

RNA editing changes the mRNA after transcription, so the sequenced RNA can
disagree with the genome. A-to-I editing, in which an enzyme converts adenosine
to inosine, is common in some species. Sequencers read inosine as G, so RNA-seq
shows an A->G difference with no corresponding SNP in the genome.

Editing can also be conditional and tissue specific — see apolipoprotein B in
the stop codons created by RNA editing section

Other editing also occurs
[(RNA editing)](https://en.wikipedia.org/wiki/RNA_editing)

In trypanosome mitochondria, extensive U-insertion/deletion editing can more
than double the length of some transcripts — the genomic sequence is essentially
a compressed template that is "decoded" by editing. The instructions for editing
come from guide RNAs encoded on minicircles in the kinetoplast DNA (see
maxicircle architecture section).
[(RNA editing)](https://en.wikipedia.org/wiki/RNA_editing#Kinetoplastids)

### tmRNA (transfer-messenger RNA)

tmRNA rescues bacterial ribosomes stalled on a truncated mRNA. One molecule
carries both a tRNA-like and an mRNA-like domain: it enters the ribosome as a
tRNA charged with alanine, and then the ribosome switches templates onto tmRNA's
own short ORF, which tags the stuck protein for degradation and supplies the
stop codon the broken message was missing. A single feature that is a tRNA and
an mRNA at once is not what most annotation formats expect.

[(Transfer-messenger RNA)](https://en.wikipedia.org/wiki/Transfer-messenger_RNA)

## Proteins

### Very large proteins

An alga described in 2024 encodes PKZILLA-1, a 4.7 megadalton protein of 45,212
amino acids with 140 enzyme domains
[(C&EN)](https://cen.acs.org/biological-chemistry/PKZILLA-proteins-smash-protein-size/102/web/2024/08)

Human titin, the TTN product in muscle, is almost 4 megadaltons and about 35,000
amino acids

![Size comparison of titin and
PKZILLA-1][(C&EN)](https://s7d1.scene7.com/is/image/CENODS/20240808lnp2-titinpkzilla?$responsive$&wid=700&qlt=90,0&resMode=sharp2)

The DMD gene (see very large introns), despite being one of the largest human
genes by genomic span (2.4 Mb), encodes a ~427 kDa protein of 3,685 amino acids
— large, but nowhere near megadalton scale. A shorter isoform Dp71 (~71 kDa) is
expressed in non-muscle tissues.
[(Lederfein et al. 1992)](https://pmc.ncbi.nlm.nih.gov/articles/PMC49288/)

### Removal of start amino acid in proteins

Nearly every gene starts with a codon for methionine, but methionyl
aminopeptidase often removes that methionine after translation
[(Methionyl aminopeptidase)](https://en.m.wikipedia.org/wiki/Methionyl_aminopeptidase)

### Micropeptides and small ORF-encoded peptides

Plenty of transcripts annotated as long non-coding RNAs (lncRNAs) encode
functional peptides under 100 amino acids, missed because annotation pipelines
discard ORFs below an arbitrary length cutoff. MOTS-c is stranger still: it is
encoded inside the mitochondrial 12S rRNA gene but translated in the cytoplasm,
because the mitochondrial genetic code reads its ORF as a start codon followed
directly by a stop. It then acts in the nucleus to regulate the metabolic stress
response.

[(Lee et al. 2015)](https://doi.org/10.1016/j.cmet.2015.02.009) (MOTS-c)
[(Couso & Patraquim 2017)](https://doi.org/10.1038/nrm.2017.58) (review)

### Inteins

An intein is a segment of a protein that catalyzes its own excision after
translation, joining the flanking segments (exteins) together. Like introns for
RNA, but at the protein level. [(Intein)](https://en.wikipedia.org/wiki/Intein)

The GFF3 specification lists inteins among its pathological cases
[(GFF3 spec)](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md#pathological-cases)

### Polyprotein

Many viruses translate one long polyprotein and then cut it into pieces with a
protease. Coronaviruses reach the second half of theirs by ribosomal
frameshifting. Dengue and HIV use the same strategy

[(Reginald et al. 2018)](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6040172/)
[(Crépin et al. 2015)](https://www.sciencedirect.com/science/article/abs/pii/S0959440X15000597)

Some viruses use an alternative mechanism: 2A peptides cause the ribosome to
skip forming a peptide bond during translation, effectively splitting the
polyprotein without a protease. These are now widely used as a biotechnology
tool for expressing multiple proteins from one mRNA
[(Liu et al. 2017)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5438344/)

## Transposons

Transposable elements (transposons) are DNA sequences that can copy or move
themselves to new places in the genome. They make up ~45% of the human genome
[(Mouse Genome Sequencing Consortium 2002)](https://www.nature.com/articles/nature01262)
and up to 85% of some plant genomes like maize
[(Schnable et al. 2009)](https://www.science.org/doi/10.1126/science.1178534).

### Transposon-derived genes

The RAG1/RAG2 recombinase behind V(D)J recombination (see Immunity) derives from
an ancient Transib transposon, which makes the vertebrate adaptive immune system
a domesticated transposon
[(Kapitonov & Jurka 2005)](https://doi.org/10.1371/journal.pbio.0030181)

CENPB, which binds centromeric DNA, derives from a pogo-like transposase
[(Smit & Riggs 1996)](https://doi.org/10.1073/pnas.93.4.1443)

See also [oddbiology](https://github.com/cmdcolin/oddbiology/) for syncytins and
Arc (retroviral elements co-opted for placental development and neuronal
communication)

## Immunity

### VDJ Recombination

VDJ recombination is a process of somatic DNA recombination in immune cells.

In bio 101 you learn: a gene is made of exons separated by introns, the cell
transcribes the gene into RNA, introns are spliced out, and the exons are joined
together in the mRNA. The DNA itself is never changed — every cell in your body
has the same genome.

VDJ recombination breaks this rule. The genome contains arrays of V (variable),
D (diversity), and J (joining) gene segments — many copies of each type,
arranged in tandem. Instead of just transcribing and splicing RNA, immune cells
physically cut the chromosomal DNA, join one V to one D to one J segment, and
delete the intervening DNA. Which segments end up joined is essentially random.
This is a permanent, irreversible change to the genome of that cell. The result
is a brand-new exon that didn't exist in the germline genome. Only then does
normal RNA splicing happen to join this newly assembled VDJ exon to the constant
region exons downstream — as Janeway's Immunobiology puts it: "To make a
complete immunoglobulin light-chain messenger RNA, the V-region exon is joined
to the C-region sequence by RNA splicing after transcription."

![V(D)J recombination](img/vdj_recombination.png)

Figure from
[(Wikimedia Commons)](https://commons.wikimedia.org/wiki/File:VDJ_recombination.png)

This is why V, D, and J are called "gene segments" rather than "exons" — they
are raw parts that must be assembled at the DNA level first, before the normal
exon-intron splicing machinery can do its job.

Flanking "recombination signal sequences" guide the joining, which is
deliberately imprecise — terminal transferase adds random nucleotides at the
junctions. A few dozen V, roughly two dozen D, and a handful of J segments per
locus therefore generate billions of different antibodies.

The rearrangement is called "somatic" because it happens in developing B and T
cells rather than the germline, so it is never passed to offspring. Elsewhere in
biology, recombination is a meiotic affair between homologous chromosomes. Here
a dedicated RAG1/RAG2 complex, itself derived from an ancient transposon (see
Transib above), cuts at the recombination signal sequences and leaves the broken
ends to the cell's general-purpose NHEJ (non-homologous end joining) repair
pathway — RAG supplies the targeted double-strand breaks and existing repair
machinery does the rest. Only lymphocytes express RAG, which is why only they
rearrange.

[(V(D)J recombination)](<https://en.wikipedia.org/wiki/V(D)J_recombination>)
[(Janeway's Immunobiology)](https://www.ncbi.nlm.nih.gov/books/NBK27140/)

### Class switch recombination

After VDJ recombination, an activated B cell edits its genome again to change
antibody class from IgM to IgG, IgA or IgE. It cuts at repetitive "switch"
regions upstream of each constant-region gene and deletes everything in between,
so a B cell making IgE has permanently lost its IgM constant region and every
other one that sat in front of it
[(Immunoglobulin class switching)](https://en.wikipedia.org/wiki/Immunoglobulin_class_switching)

### MHC region

The MHC (major histocompatibility complex) on chr6 holds the genes for the
proteins that present peptide fragments to T cells. It is the most polymorphic
region of the human genome — diverse enough that hg38 ships extra alternative
loci/contigs just to represent it

- [(Major histocompatibility complex)](https://en.wikipedia.org/wiki/Major_histocompatibility_complex)

- [(Human leukocyte antigen)](https://en.wikipedia.org/wiki/Human_leukocyte_antigen)

## Repeats

The "T2T" assembly of the maize Mo17 genome contains 235kb of nothing but TAG,
called out in the abstract because it is that silly

[(Chen et al. 2023)](https://www.nature.com/articles/s41588-023-01419-6)

## Structural variations

### Tandem duplication

A tandem duplication is a stretch of DNA copied immediately next to itself.
Where does it come from?

Mechanisms include

- replication slippage
- retrotransposition
- unequal crossing over (UCO)
- imperfect repair of double-strand breaks by nonhomologous end joining (NHEJ)
  (specifically generates 1-100bp range indels according to article)

[(Messer & Arndt 2007)](https://academic.oup.com/mbe/article/24/5/1190/1038942)

### Segmental duplications

Segmental duplications (SDs) are blocks of DNA (1 kb to hundreds of kb) present
in two or more copies with >90% sequence identity. About 5-7% of the human
genome is segmentally duplicated. They are a major headache for genome assembly
— high identity causes collapsed or missing regions. T2T-CHM13 increased known
SD content from 167 Mbp (5.4%) to 218 Mbp (7.0%), accounting for nearly
one-third of newly assembled sequence.

[(Vollger et al. 2022)](https://www.science.org/doi/10.1126/science.abj6965)

SDs cause copy number variants (CNVs), which are deletions or duplications of a
stretch of DNA. During meiosis, a chromosome can recombine with the wrong copy
of a duplicated block instead of the matching position on its partner
chromosome. This non-allelic homologous recombination (NAHR) deletes, duplicates
or inverts the DNA between the two copies. Other CNV mechanisms include NHEJ,
FoSTeS/MMBIR (replication-based template switching), and BFB cycles.

[(Hastings et al. 2009)](https://www.nature.com/articles/nrg2593)

Medically important examples of NAHR between flanking SDs:

- **22q11.2 deletion** (DiGeorge) — most common human microdeletion (~1:3,000)
  [(Pavlicek et al. 2005)](https://pmc.ncbi.nlm.nih.gov/articles/PMC1310636/)
- **CMT1A / HNPP at 17p12** — 1.5 Mb duplication (CMT1A) or reciprocal deletion
  (HNPP) affecting PMP22 dosage [(OMIM)](https://omim.org/entry/118220)
- **SMA** — SMN1 loss in one of the most complex SD regions; most assemblies
  still don't correctly resolve SMN1/SMN2
  [(Ogino et al. 2004)](https://pubmed.ncbi.nlm.nih.gov/15470363/)
- **Prader-Willi / Angelman at 15q11-q13** — same deletion, different syndrome
  depending on parent-of-origin (imprinting)
  [(Kalsner & Chamberlain 2015)](https://pmc.ncbi.nlm.nih.gov/articles/PMC4449422/)

### Complex structural variations in cancer

Cancer genomes harbor catastrophic rearrangements beyond simple deletions and
duplications:

- **Chromothripsis** — one chromosome shatters into many pieces in a single
  event and is rejoined in random order, in >50% of some cancer types
  [(Cortés-Ciriano et al. 2020)](https://www.nature.com/articles/s41588-019-0576-7)
- **Chromoplexy** — several chromosomes break at once and rejoin with each
  other's pieces, forming chains of balanced translocations (no DNA gained or
  lost) across up to eight chromosomes, prevalent in prostate cancer (>60%)
  [(Shen 2013)](https://pmc.ncbi.nlm.nih.gov/articles/PMC3673705/)
- **Chromoanasynthesis** — DNA replication stalls and restarts on a nearby
  template several times, producing localized duplications/triplications
  [(Holland & Cleveland 2012)](https://www.nature.com/articles/nm.2988)
- **Extrachromosomal DNA (ecDNA)** — circles of DNA (~1-5 Mb) outside the
  chromosomes that replicate on their own, driving oncogene amplification (EGFR,
  MYC) in ~17% of cancers. They lack centromeres, so daughter cells inherit
  unequal numbers of them
  [(Yi et al. 2022)](https://www.nature.com/articles/s41576-022-00521-5)
- **Breakage-fusion-bridge (BFB) cycles** — a chromosome that loses its telomere
  fuses its two sister chromatids end to end. The fused chromosome is pulled
  toward both poles at cell division and breaks, and the cycle repeats,
  producing staircase amplification. Can trigger chromothripsis and ecDNA
  [(Li et al. 2023)](https://www.nature.com/articles/s41467-023-41259-w)
- **Kataegis** — clusters of many point mutations in a small region, caused by
  APOBEC enzymes that deaminate cytosines on single-stranded DNA at break sites
  [(Taylor et al. 2013)](https://elifesciences.org/articles/00534)
- **Tyfonas, Pyrgo, Rigma** — novel complex SV classes: tyfonas (fold-back
  inversions, acral melanoma), pyrgo (tandem duplications, breast/ovarian),
  rigma (deletions at fragile sites, GI cancers)
  [(Hadi et al. 2020)](<https://www.cell.com/cell/fulltext/S0092-8674(20)30997-1>)

## Regulation

### Intron mediated enhancement (IME)

Some intron sequences boost expression much the way promoters do
[(Intron-mediated enhancement)](https://en.wikipedia.org/wiki/Intron-mediated_enhancement)

The first intron of the UBQ10 gene in Arabidopsis exhibits IME, and "the
sequences responsible for increasing mRNA accumulation are redundant and
dispersed throughout the UBQ10 intron"
[(Gallegos & Rose 2017)](http://www.plantcell.org/content/early/2017/04/03/tpc.17.00020.full.pdf+html)

### Genomic imprinting

Imprinted genes are expressed from only one parental allele. In humans, ~100-200
genes are imprinted. Classic examples: IGF2 (paternal only) and H19 (maternal
only) share a regulatory region on chr11. The same chromosomal deletion at
15q11-q13 causes Prader-Willi syndrome if inherited from dad, or Angelman
syndrome if from mom.

[(Genomic imprinting)](https://en.wikipedia.org/wiki/Genomic_imprinting)

### Bidirectional promoters

A bidirectional promoter sits between two genes on opposite strands that point
away from each other, and drives transcription of both. About 11% of human genes
are paired this way. The two genes are often functionally related, and the
shared promoter lets the cell switch them on together
[(Promoter (genetics))](<https://en.wikipedia.org/wiki/Promoter_(genetics)#Bidirectional_(mammalian)>)

See also 'divergently paired genes'
[(Duan et al. 2025)](https://academic.oup.com/gpb/article/23/4/qzaf058/8174973)

## Sex chromosomes

### X chromosome inactivation

X inactivation is a form of dosage compensation — equalizing X-linked gene
expression between XX and XY individuals. In mammals, one X in each female cell
is silenced early in development by Xist, a long non-coding RNA that coats the
chromosome it was transcribed from and recruits protein complexes that silence
it. An antisense transcript Tsix represses Xist on the active X.

Not all genes on the inactive X are silenced — about 15-25% of human X-linked
genes "escape" inactivation and are expressed from both copies. This is relevant
to bioinformatics because these escapee genes show biallelic expression in
females where you might expect monoallelic.

[(X-inactivation)](https://en.wikipedia.org/wiki/X-inactivation)

[(Science Communication Lab)](https://www.youtube.com/watch?v=y3ST0whbA4k)
(great series from iBiology on X chromosome inactivation)

See [oddbiology](https://github.com/cmdcolin/oddbiology/) for calico cats,
mosaicism, and how different organisms solve dosage compensation in completely
different ways

### XX samples have hundreds of thousands of reads on chrY

An XX genome aligned to GRCh38 has reads on chrY, because chrY shares sequence
with the rest of the genome: the pseudoautosomal regions are identical on chrX
and chrY, the X-transposed region is ~99% identical to Xq21, and satellite
arrays resemble arrays on other chromosomes. NA12878, a karyotypically XX
female, has 14% as many chrY reads as an XY sample. To tell XX from XY, measure
depth across the male-specific region instead of counting reads.
[docs/chrY.md](docs/chrY.md) has the numbers, figures and commands

[(Webster et al. 2019)](https://academic.oup.com/gigascience/article/8/7/giz074/5530326)

[(Heng Li)](https://lh3.github.io/2017/11/13/which-human-reference-genome-to-use)

### Karyotype, SRY and chrY reads can disagree

SRY is the gene on the Y chromosome that starts male development. Most 46,XX
males have SRY on an X, moved there by an aberrant crossover in the father's
meiosis. Their reads cover SRY and some of Yp but nothing of the rest of the
male-specific region, so a classifier built on MSY depth calls them XX. A 46,XY
female with Swyer syndrome has a whole Y at full depth, with SRY deleted or
mutated in only 10-20% of cases, so the same classifier calls her XY.

[(XX male syndrome)](https://en.wikipedia.org/wiki/XX_male_syndrome)
[(Swyer syndrome)](https://en.wikipedia.org/wiki/Swyer_syndrome)

### Mosaic loss of sex chromosomes

Older men can have a mosaic loss of the Y chromosome, meaning some of their
cells have lost the Y and others have kept it
[(Mosaic loss of chromosome Y)](https://en.wikipedia.org/wiki/Mosaic_loss_of_chromosome_Y)

[(Barros et al. 2020)](https://www.karger.com/Article/FullText/508564) (found
from [(Biostars)](https://www.biostars.org/p/9482437/))

may be associated with cardiac issues
[(Sano et al. 2022)](https://www.science.org/doi/10.1126/science.abn3100)

The same happens with the X in older women
[(NCI)](https://www.cancer.gov/news-events/press-releases/2024/genetic-factors-predict-x-chromosome-loss)

See [oddbiology](https://github.com/cmdcolin/oddbiology/) for sex chromosome
systems that are not XY, such as the ten sex chromosomes of the platypus and a
mole vole with no Y

## Chromosomal abnormalities

### Uniparental disomy (UPD)

A child can inherit both copies of a particular chromosome from one parent,
instead of the "usual" one copy from mom, one from dad

UPD usually starts with nondisjunction: a chromosome pair fails to separate
during meiosis in a parent, so an egg or sperm ends up with two copies of that
chromosome or none. The embryo then has three copies (trisomy) or one
(monosomy). If a cell later loses the extra copy, or duplicates the single one,
it has the normal two copies and can outgrow the abnormal cells. This is called
rescue, and when the two remaining copies came from the same parent the result
is UPD.

[(Shaffer et al. 2001)](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3111049/)

### Ring chromosome

In organisms with normally linear chromosomes, circular or "ring" chromosomes
can form from aberrant processes
[(Ring chromosome)](https://en.wikipedia.org/wiki/Ring_chromosome)

![Ring chromosome](img/ring_chromosome.jpg)

Figure from the National Library of Medicine
[(Wikimedia Commons)](https://commons.wikimedia.org/wiki/File:NLM_ring_chromosome.jpg)

There are also smaller fragments that can be circularized called "supernumerary
small ring chromosomes" (sSRC) or their linear counterparts, "supernumerary
small marker chromosomes" (sSMC)
[(Small supernumerary marker chromosome)](https://en.wikipedia.org/wiki/Small_supernumerary_marker_chromosome)

## File formats

### 0-based vs 1-based coordinates

Half the formats in bioinformatics count positions from 0 and half count from 1,
and they also disagree about whether the end coordinate belongs to the feature.

- 0-based, half-open: BED, BAM, BCF, 2bit, and the htslib/pysam APIs
- 1-based, closed: GFF3, GTF, SAM, VCF, wig, and the locstrings people type into
  genome browsers

![The same four bases as BED 2-6 and as GFF 3-6](img/coordinates.svg)

The same feature is `chr1 100 200` in BED and `chr1 101 200` in GFF. Half-open
arithmetic is the nicer one to compute with — length is just end - start, and
abutting features share a number — but write it out as though it were 1-based
and every start shifts by one, an error small enough to survive review and large
enough to change a codon. samtools hands you both conventions at once: the
region strings on its command line are 1-based and closed, while the C API
underneath is 0-based and half-open.

[(UCSC Genome Browser blog)](https://genome-blog.gi.ucsc.edu/blog/2016/12/12/the-ucsc-genome-browser-coordinate-counting-systems/)

R makes it funnier. R indexes vectors from 1, so Bioconductor's GRanges is
1-based closed throughout and lines up with GFF rather than BED. rtracklayer's
import() quietly adds 1 to every BED start and export() takes it back off again,
so the conversion is invisible right until you combine an imported GRanges with
coordinates you parsed yourself. Python, indexing from 0 and slicing half-open,
agrees with BED instead — so the same logic ported between the two languages
ends up off by one in whichever direction nobody checked.

[(rtracklayer)](https://bioconductor.org/packages/release/bioc/html/rtracklayer.html)

### chr1 or 1, chrM or MT

The same chromosome has a different name in each source: UCSC calls it `chr1`,
Ensembl and the GRCh37 "b37" reference call it `1`, and NCBI RefSeq calls it
`NC_000001.11`. The mitochondrion is `chrM` at UCSC and `MT` at Ensembl. A tool
that intersects a `chr1` BED file with a `1` BAM file finds no overlaps and
usually reports zero results with no error.

Tables for converting between the naming schemes
[(Devon Ryan)](https://github.com/dpryan79/ChromosomeMappings)

### GFF phase is not reading frame

Column 8 of a GFF3 CDS line is the phase: the number of bases to skip at the
start of that CDS segment to reach the first complete codon. Phase 0 means the
segment starts on the first base of a codon, phase 1 means one base is left over
from the previous codon, and phase 2 means two are.

"Frame" in other tools often means the opposite count, the position of the
segment's first base inside its codon. The two agree at 0 and swap 1 and 2, so a
converter that copies the number across shifts the translation of every exon
whose value is not 0.

[(GFF3 spec)](https://github.com/the-sequence-ontology/specifications/blob/master/gff3.md)

### Non-ACGT letters in fasta files

The human genome as distributed by NCBI contains IUPAC ambiguity codes beyond
ACGTN [(Paul Stothard)](https://www.bioinformatics.org/sms/iupac.html)

Here is the incidence of non-ACGTN IUPAC letters in the entire human genome
GRCh38.p14 from
[(NCBI RefSeq)](https://ftp.ncbi.nlm.nih.gov/refseq/H_sapiens/annotation/GRCh38_latest/refseq_identifiers/GRCh38_latest_genomic.fna.gz)
(same for the "analysis set" files in
[(NCBI FTP)](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/))

```
{
  'B' => 2,
  'K' => 8,
  'Y' => 36,
  'M' => 8,
  'R' => 29,
  'W' => 15,
  'S' => 5
};
```

Did you expect that in your bioinformatics software? Note that the mouse genome
(GRCm38.p5) as far as I could tell does not contain any non-ACGT IUPAC letters

See [count_fasta_letters.pl](count_fasta_letters.pl) for a script to count this.
The UCSC hg38.fa.gz does not have any non-ACGTN letters.

### rs SNP identifiers occurring in multiple places

dbSNP places a variant on the genome by aligning the sequence around it. When
that sequence matches more than one place, as in a repeat or a duplicated gene,
one rs ID maps to several positions
[(Biostars)](https://www.biostars.org/p/2323/)

### Weird characters in FASTA sequence names

In response to hg38 including a colon in sequence names, which conflicts with
commonly used representation of a range as chr1:1-100 for example (note:
SAMv1.pdf contains a regex to help resolve this), people analyzed meta-character
frequencies in sequence names
[(hts-specs #291)](https://github.com/samtools/hts-specs/issues/291)

```
ENA
#   16927
*   1
,   231
-   122563947
.   521540419
/   236951
\   0
:   30181
;   72892
=   186611
@   3713
|   949

Reference sequences
 # 203
 % 203
 * 525
 + 1
 , 496
 - 154226
 . 1826561
 : 1577
 = 26
 _ 4961932
 | 1098333
```

The SAM specification now forbids commas, backslashes, quotes and brackets in
reference names. Commas clash with the supplementary alignment tag (SA), which
is itself comma separated. For names with colons, the specification recommends
wrapping the name in curly braces in a region string, as in
`{HLA-A*01:01:01:01}:1-100`
[(SAM spec)](https://samtools.github.io/hts-specs/SAMv1.pdf)

### Lowercase means repeat

UCSC and Ensembl reference FASTA files are soft-masked: bases that RepeatMasker
and Tandem Repeats Finder flag are written in lowercase, about half the human
genome. A tool that uppercases its input discards the repeat annotation without
a warning, and a tool that treats lowercase as masked skips those bases
[(UCSC FAQ)](https://genome.ucsc.edu/FAQ/FAQdownloads.html)

### The `*` allele in VCF

An ALT allele of `*` is not a base and not a variant of its own. It means "on
this haplotype, this position does not exist, because a deletion recorded
earlier in the file removed it". It appears in multi-sample VCFs when one
sample's deletion spans another sample's SNP.

Sample A is heterozygous for a 3 bp deletion of chr1:101-103, and sample B is
heterozygous for a G>T SNP at chr1:102, inside that deletion:

```
#CHROM  POS  REF   ALT   FORMAT  A    B
chr1    100  ACGT  A     GT      0/1  0/0
chr1    102  G     T,*   GT      0/2  0/1
```

Read sample A's `0/2` at position 102 as: one copy of chromosome 1 has the
reference G here, and on the other copy position 102 is gone, deleted by the
variant at position 100. Before `*` existed, A's genotype at 102 had to be
written `0/0`, which claims two copies of G, or `./.`, which throws away the
fact that one copy was confidently called.

The deletion is described once, at position 100. The `*` at 102 points back at
it, so a tool that counts every ALT allele as a variant counts sample A's
deletion twice, and an allele frequency computed for `*` repeats the deletion's.
A parser that expects ALT to be bases fails on it, and an annotation tool has no
consequence to report for it. Split the multiallelic record with
`bcftools norm -m-` and the `*` becomes a separate record, `chr1 102 G *`, which
looks like a variant and is not one.

`<*>`, with angle brackets, is a different allele: a symbolic allele meaning
"any alternate allele not listed", which gVCF records use to hold the likelihood
of the reference against everything else. GATK writes it as `<NON_REF>`.

[(VCF spec)](https://samtools.github.io/hts-specs/VCFv4.3.pdf)

### Humongous chromosomes

Chromosomes keep outgrowing the formats built to hold them. Wheat chromosomes
average 806Mbp, past the 2^29-1 (~536Mbp) ceiling that the BAI/TBI binning
strategy imposes, which is why the CSI index format exists.

The axolotl goes further: individual chromosomes of 3.14 Gbp
[(Smith et al. 2019)](https://genome.cshlp.org/content/29/2/317.long) (2019),
almost the size of the whole human genome, and past the 2^31-1 (~2.15Gbp) limit
on chromosome length in BAM and CRAM, so bgzip/tabix SAM gets used instead
(discussion
[(hts-specs #655)](https://github.com/samtools/hts-specs/issues/655))

Bonus: I made a web tool to visualize BAI files and show how the binning index
works [(BAM index visualizer)](https://cmdcolin.github.io/bam_index_visualizer/)

### Humongous CIGAR strings

BAM holds the number of CIGAR operations in 16 bits, so an alignment with more
than 65,535 of them, which ultra-long reads can reach, cannot store its CIGAR in
the CIGAR field. Instead the record holds a placeholder CIGAR of the form `kSmN`
(k = read length, m = reference span) and the real one goes in a `CG:B,I` tag. A
tool that ignores `CG` sees every such read as entirely soft-clipped. CRAM
stores alignments as a list of differences from the reference, so it needs no
such workaround.

[(SAM spec)](https://samtools.github.io/hts-specs/SAMv1.pdf)

## Reference genome quirks

### PAR genes are annotated twice

The pseudoautosomal regions are the same sequence on chrX and chrY (see sex
chromosomes), and GENCODE annotates the genes in them on both. In releases 25 to
43 the chrY copy has the chrX gene ID with `_PAR_Y` appended, so a script that
strips everything after the dot to remove the version number gets the same gene
ID twice. From release 44 the chrY copies have separate IDs, so one gene has two
unrelated IDs. In both cases a quantifier given both copies splits the reads
between them.

[(GENCODE)](https://www.gencodegenes.org/pages/faq.html)

### RefSeq and Ensembl disagree about transcripts

RefSeq and Ensembl annotate the same genes independently, so the same gene can
have different transcripts, different exon boundaries and a different
"canonical" transcript in each. A variant can be missense in one annotation and
intronic in the other. Some RefSeq transcripts also differ in sequence from the
reference genome, because RefSeq transcripts are built from mRNA sequences and
not from the assembly.

MANE Select fixes this for human protein-coding genes: one transcript per gene
that is identical in RefSeq and Ensembl and matches GRCh38 exactly
[(Morales et al. 2022)](https://www.nature.com/articles/s41586-022-04558-8)

### Transcripts with an incomplete CDS

Some annotated transcripts are known to be partial. GENCODE marks them with the
tags `cds_start_NF` and `cds_end_NF` ("not found"), with `mRNA_start_NF` and
`mRNA_end_NF` for the transcript ends. A CDS tagged `cds_start_NF` need not
begin with ATG or at the start of a codon, so translating it from its first base
gives the wrong protein unless the tool reads the phase column (see GFF phase).

[(GENCODE)](https://www.gencodegenes.org/pages/tags.html)

### GRCh38 has false duplications

GRCh38 contains about 1.2 Mbp of falsely duplicated sequence, including regions
on chr21. Reads from a real single-copy gene split between the true copy and the
false one, both get MAPQ 0, and variant callers skip the gene; medically
relevant genes such as KCNE1 and U2AF1 are affected. T2T-CHM13 fixes this, and
for GRCh38 the FixItFelix reference masks the false copies while keeping the
coordinates

[(Aganezov et al. 2022)](https://doi.org/10.1126/science.abl3533)
[(Behera et al. 2023)](https://doi.org/10.1186/s13059-023-02863-7)

### The mitochondrial reference keeps an N for numbering

The revised Cambridge Reference Sequence (rCRS) for human mtDNA corrected an
extra base in the 1981 original, but deleting it would have shifted every
position after it, so the rCRS keeps an `N` at position 3107 as a placeholder
[(Andrews et al. 1999)](https://doi.org/10.1038/13779)

UCSC hg19 did not use the rCRS at all. Its chrM is an older sequence, NC_001807,
16,571 bp against the rCRS's 16,569, so mitochondrial coordinates and variants
differ between hg19 and GRCh37/b37 even though their nuclear chromosomes match.
hg38 switched chrM to the rCRS
[(NCBI)](https://www.ncbi.nlm.nih.gov/nuccore/NC_012920)

## Interesting gene names

As of Dec 2023 I extracted all the genes from a number of model organism
databases here [(gene nomenclature)](https://cmdcolin.github.io/genes/)

Some highlights from earlier work

- Tinman - "In mutant or knockout organisms, the loss of tinman results in the
  lack of heart formation"
  [(Tinman gene)](https://en.wikipedia.org/wiki/Tinman_gene)
- Sonic hedgehog (SHH) - named after the video game character; hedgehog mutants
  have 'spiky' fruit fly embryos
  [(Sonic hedgehog)](https://en.wikipedia.org/wiki/Sonic_hedgehog)
- Robotnikin - a small molecule that blocks Shh signaling, so not a gene at all,
  named for Dr. Robotnik, the villain of the Sonic the Hedgehog franchise
  [(Stanton et al. 2009)](https://pmc.ncbi.nlm.nih.gov/articles/PMC2770933/)
- Heart of glass (heg) - a zebrafish gene with mutant phenotype "Individual heg
  myocardial cells are also thinner than wild-type"
  [(Mably et al. 2003)](https://www.ncbi.nlm.nih.gov/pubmed/14680629)
- Dracula (drc) - "we isolated a mutation, dracula (drc), which manifested as a
  light-dependent lysis of red blood cells"
  [(Childs et al. 2000)](https://www.ncbi.nlm.nih.gov/pubmed/10985389) (now
  renamed [(ZFIN)](https://zfin.org/ZDB-GENE-000928-1))
- Sleeping Beauty transposon system -
  [(Sleeping Beauty transposon system)](https://en.wikipedia.org/wiki/Sleeping_Beauty_transposon_system)
- Skywalker (sky) -
  [(NCBI Gene)](https://www.ncbi.nlm.nih.gov/gene?Db=gene&Cmd=DetailsSearch&Term=35359)
- TIME FOR COFFEE (TIC) - "We characterize the time for coffee (tic) mutant that
  disrupts circadian gating, photoperiodism, and multiple circadian rhythms,
  with differential effects among rhythms"
  [(NCBI Gene)](https://www.ncbi.nlm.nih.gov/gene?Db=gene&Cmd=DetailsSearch&Term=821807)
- WTF - "Some alleles of the wtf gene family can increase their chances of
  spreading by using poisons to kill other alleles, and antidotes to save
  themselves." - [(InterPro)](https://www.ebi.ac.uk/interpro/entry/IPR004982)
  [(ScienceDaily)](https://www.sciencedaily.com/releases/2017/06/170620093209.htm)
- Mothers against decapentaplegic - "it was found that a mutation in the gene in
  the mother repressed the gene decapentaplegic in the embryo. The phrase
  "Mothers against" was added as a humorous take-off"
  [(Mothers against decapentaplegic)](https://en.wikipedia.org/wiki/Mothers_against_decapentaplegic)
- Saxophone (sax) -
  [(The Interactive Fly)](http://www.sdbonline.org/sites/fly/gene/saxophon.htm)
- Beethoven (btv) - [(UniProt)](http://www.uniprot.org/uniprot/Q0E8P6)
- Superman+kryptonite -
  [(Superman (gene))](<https://en.wikipedia.org/wiki/Superman_(gene)>)
- Supervillin (SVIL) - [(UniProt)](https://www.uniprot.org/uniprot/O95425)
- Wishful thinking (wit) -
  [(WikiGenes)](https://web.archive.org/web/2023/https://www.wikigenes.org/e/gene/e/44096.html)
- Doublesex (dsx) - "The gene is expressed in both male and female flies and is
  subject to alternative splicing, producing the protein isoforms dsx_f in
  females and the longer dsx_m in males."
  [(Doublesex)](https://en.wikipedia.org/wiki/Doublesex)
- Fruitless (fru) - "Early work refers to the gene as fruity, an apparent pun on
  both the common name of D. melanogaster, the fruit fly, as well as a slang
  word for homosexual. As social attitudes towards homosexuality changed, fruity
  came to be regarded as offensive, or at best, not politically correct. Thus,
  the gene was re-dubbed fruitless, alluding to the lack of offspring produced
  by flies with the mutation.[10] However, despite the original name and a
  continuing history of misleading inferences by the popular media, fruitless
  mutants primarily show defects in male-female courtship, though certain
  mutants cause male-male or female-female courtship.[11]"
  [(Fruitless (gene))](<https://en.wikipedia.org/wiki/Fruitless_(gene)>)
- Transformer (tra) -
  [(Transformer (gene))](<https://en.wikipedia.org/wiki/Transformer_(gene)>)
- Gypsy+Flamenco -
  [(Prud'homme et al. 1995)](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC1206375/)
  also described in wiki
  [(Piwi-interacting RNA)](https://en.wikipedia.org/wiki/Piwi-interacting_RNA#History_and_loci)
- Jockey - [(FlyBase)](http://flybase.org/reports/FBgn0015952.html)
- Tigger - [(OMIM)](https://www.omim.org/entry/612972)
- Nanog - named for Tír na nÓg, the land of the ever-young in Irish legend
  [(ScienceDaily)](https://www.sciencedaily.com/releases/2003/06/030602024530.htm)
  [(@EpgntxEinstein)](https://twitter.com/EpgntxEinstein/status/1057359656220348417)
- Jerky (jrk) - "A deficit in the Jerky protein in mice causes recurrent
  seizures"
  [(GeneCards)](https://www.genecards.org/cgi-bin/carddisp.pl?gene=JRK)
- Hippo (Hpo) -
  [(WikiGenes)](https://web.archive.org/web/2023/https://www.wikigenes.org/e/gene/e/37247.html)
- Dishevelled (Dsh) - [(Dishevelled)](https://en.wikipedia.org/wiki/Dishevelled)
- Glass bottom boat (gbb) - "fruit fly larvae with a faulty glass bottom boat
  gene are transparent"
  [(Naked Scientists)](https://www.thenakedscientists.com/articles/interviews/gene-month-glass-bottom-boat)
  [(The Interactive Fly)](http://www.sdbonline.org/sites/fly/dbzhnsky/60a-1.htm)
- Makes caterpillars floppy (mcf) -
  [(Daborn et al. 2002)](https://www.pnas.org/content/99/16/10742)
  [(@JUNIUS_64)](https://twitter.com/JUNIUS_64/status/1081007886560608256)
- Eyeless [(FlyBase)](http://flybase.org/reports/FBgn0005558.html)
- Straightjacket (stj) -
  [(FlyBase)](http://flybase.org/reports/FBgn0261041.html)
- Huluwa
  [(Yan et al. 2018)](http://science.sciencemag.org/content/362/6417/eaat1045)
  [(@zhouwanding)](https://twitter.com/zhouwanding/status/1065960714978897921)
- Bad response to refrigeration (BRR2) - a yeast cold-sensitive mutant whose
  gene turned out to encode a core spliceosomal RNA helicase
  [(SGD)](https://www.yeastgenome.org/locus/BRR2)
- Mindbomb (mib1) -
  [(The Interactive Fly)](https://www.sdbonline.org/sites/fly/hjmuller/mindbomb1.htm)
- β'COP [(FlyBase)](http://flybase.org/reports/FBgn0025724.html)
  [(@DarrenObbard)](https://twitter.com/DarrenObbard/status/1260613447198412800)
- King-tubby [(UniProt)](https://www.uniprot.org/uniprot/B0XFQ9) see also tubby
  [(UniProt)](https://www.uniprot.org/uniprot/P50586)
- fucK [(UniProt)](https://www.uniprot.org/uniprot/?query=fuck&sort=score)
- scarecrow
  [(Jeong et al. 2025)](https://academic.oup.com/g3journal/article/15/5/jkaf055/8071394)
- Halloween genes (spook, disembodied, phantom, shadow, shade)
  [(Halloween genes)](https://en.wikipedia.org/wiki/Halloween_genes)
- VANDAL21
  [(TAIR)](https://www.arabidopsis.org/servlets/TairObject?type=transposon_family&id=139)
- HotDog domain - superfamily of genes/proteins
  [(Wikidata)](https://www.wikidata.org/wiki/Q24785143)
  [(InterPro)](https://www.ebi.ac.uk/interpro/entry/IPR029069)
- Flower/fwe - [(FlyBase)](https://flybase.org/reports/FBgn0261722.html)
- Brahma
  [(The Interactive Fly)](https://www.sdbonline.org/sites/fly/polycomb/brahma.htm)
- Pokemon gene - "The Pokémon Company threatened MSKCC with legal action in
  December 2005 for creating an association between cancer and the media
  franchise, and as a consequence MSKCC is now referring to it by its gene name
  Zbtb7" - Pokemon/pikachu/zubat (story
  [(@c0nc0rdance)](https://bsky.app/profile/c0nc0rdance.bsky.social/post/3k6w3gwtell2j))
- Bring lots of money (blom7α)
  [(Grillari et al. 2009)](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC2781463/)
  [(UniProt)](https://www.uniprot.org/uniprotkb/Q7Z7F0/entry)
- MAGOH - Drosophila flies produce unfit progeny when they have mutations in
  their mago nashi (Japanese: 孫なし, Hepburn: mago nashi,
  lit. 'grandchildless') gene. The progeny have defects in germplasm assembly
  and germline development
  [(UniProt)](https://www.uniprot.org/uniprotkb/P61326/entry)
- IGL@ - a locus containing many immunoglobulin genes, but why the @ sign?
  [(IGL@)](https://en.wikipedia.org/wiki/IGL@)
- Spooky toxin -
  [(Ssm spooky toxin)](https://en.wikipedia.org/wiki/Ssm_spooky_toxin)
  [(@depthsofwiki)](https://twitter.com/depthsofwiki/status/1712555421918245242)
- Always early (aly) - [(FlyBase)](http://flybase.org/reports/FBgn0004372.html)
- Lonely guy (LOG) -
  [(Chen et al. 2022)](https://onlinelibrary.wiley.com/doi/full/10.1111/pbi.13783)
- PKZILLA (very large gene) -
  [(Fallon et al. 2024)](https://www.science.org/doi/10.1126/science.ado3290)
- Dachshund (dac) "plays a role in leg development" (in flies)
  [(Dachshund (gene))](<https://en.wikipedia.org/wiki/Dachshund_(gene)>)
- Blanks ("Loss of Blanks causes complete male sterility")
  [(Gerbasi et al. 2011)](https://www.pnas.org/doi/10.1073/pnas.1009781108)
- LUMP (and with a p-element insertion p-lump)
  [(Sanders & Smith 2011)](https://pmc.ncbi.nlm.nih.gov/articles/PMC3166160/)
- loquacious
  [(NCBI Gene)](https://www.ncbi.nlm.nih.gov/gene?Db=gene&Cmd=DetailsSearch&Term=34751)
- TOPLESS
  [(Osmont & Hardtke 2008)](https://pmc.ncbi.nlm.nih.gov/articles/PMC2643930/)
- hemingway [(NCBI Gene)](https://www.ncbi.nlm.nih.gov/gene/42207)
- RAVER2
  [(NCBI Gene)](https://www.ncbi.nlm.nih.gov/gene/?term=Homo+sapiens+RAVER2)
- ARSE [(NCBI Gene)](https://www.ncbi.nlm.nih.gov/gene/100627778)
- XXX [(NCBI Gene)](https://www.ncbi.nlm.nih.gov/gene/1260943)
- LAZY
  [(Jiao et al. 2021)](https://www.frontiersin.org/journals/plant-science/articles/10.3389/fpls.2020.606241/full)
- BABY BOOM [(Jha & Kumar 2018)](https://pubmed.ncbi.nlm.nih.gov/30298388/)
- fiz/fezzik - "embryos and adult flies completely lacking CG9509 are unusually
  large - hence renaming it after the gentle giant Fezzik" (from the movie The
  Princess Bride) [(FlyBase)](https://flybase.org/reports/FBgn0030594.html)
  [(Naked Scientists)](https://www.thenakedscientists.com/articles/science-features/gene-month-fezzik)
- Shavenbaby [(Shavenbaby)](https://en.wikipedia.org/wiki/Shavenbaby) see also
  polished rice (pri)
- DAD - defender against death
  [(NCBI Gene)](https://www.ncbi.nlm.nih.gov/gene/1603)
- Hang (hangover) -
  [(Alliance of Genome Resources)](https://www.alliancegenome.org/gene/FB:FBgn0026575)
- pickpocket (ppk) - [(FlyBase)](https://flybase.org/reports/FBgn0020258.html)

### Genes renamed because of Excel

Excel converts gene symbols such as SEPT1, MARCH1 and DEC1 into dates when it
opens a file, and a 2016 survey found converted symbols in about a fifth of
papers with supplementary gene lists. In 2020 HGNC renamed the genes instead:
SEPT1 is now SEPTIN1 and MARCH1 is MARCHF1, so older datasets and newer ones use
different symbols for the same genes

[(Ziemann et al. 2016)](https://doi.org/10.1186/s13059-016-1044-7)
[(Bruford et al. 2020)](https://doi.org/10.1038/s41588-020-0669-3)

### Allele names

Sometimes it is not the gene, but the allele that is named

- Bad hair day [(MGI)](http://www.informatics.jax.org/allele/MGI:3764934)
- Samba, chacha, bossa nova
  [(MGI)](http://www.informatics.jax.org/allele/MGI:3708457)
- Yoda [(MGI)](http://www.informatics.jax.org/allele/MGI:3797584)

[(@hmdc_mgi)](https://twitter.com/hmdc_mgi/status/1242893531779391496)

## More reading

A long list of RNA types
[(List of RNAs)](https://en.wikipedia.org/wiki/List_of_RNAs), and circular RNA
in particular [(Circular RNA)](https://en.wikipedia.org/wiki/Circular_RNA)

Tables of RNA modifications, whose links keep rotting:
[(Behm-Ansmant et al. 2011)](https://www.hindawi.com/journals/jna/2011/408053/tab1/)
used to point at
[(RNA Modification Database)](http://mods.rna.albany.edu/mods/), which is also
dead, so try [(MODOMICS)](http://genesilico.pl/modomics/modifications)

Maternal RNAs deposited in the egg stay active in the zygote and can have
transgenerational effects
[(Maternal to zygotic transition)](https://en.wikipedia.org/wiki/Maternal_to_zygotic_transition)

Interesting PDB entries, from the molstar repo
[(Mol* docs)](https://molstar.org/docs/v5/misc/interesting-pdb-entries/)

Great illustrations of interesting biology, including information about gene
names [(@vividbiology)](https://twitter.com/vividbiology)

Many of the stories behind fly gene nomenclature are collected at
[(FlyNome)](https://web.archive.org/web/20110716201703/http://www.flynome.com/cgi-bin/search?source=browse)
including the famous ForRentApartments dot com gene (just kidding but lol
[(FlyNome)](https://web.archive.org/web/20110716202150/http://www.flynome.com/cgi-bin/search?storyID=180))

Musing article: "What is in a (gene) name?"
[(Tooth and Claw, PLOS Blogs)](https://web.archive.org/web/20180731060319/https://blogs.plos.org/toothandclaw/2012/06/17/whats-in-a-gene-name/)

## Send PRs for more things!
