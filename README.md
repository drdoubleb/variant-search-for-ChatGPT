# Variant Search (Beta)

## Variant identity and transcript consistency

Exact genomic alleles are preserved through annotation fallback. A missing
MyVariant record is not evidence of a different genome assembly, and free-text
search hits are accepted only after matching the requested HGVS change and
gene/accession. Transcript fallback hits must also match the resolved genomic
allele. Candidate recoder alleles are filtered against the query, and a final
identity check rejects inconsistent coordinates or annotations — by exact
spelling for substitutions, and by allele for everything else (see
[Indels: one allele, several spellings](#indels-one-allele-several-spellings)).

The Variant card displays the selected transcript accession and keeps its
cDNA, protein and effect together. Ensembl recoder and dbNSFP arrays are not
paired by index. VEP and snpEff provide transcript-specific pairs; unavailable
protein annotations remain blank. Explicit transcript/cDNA queries are honored.
For genomic queries, MANE Select is preferred using a cached, bounded Ensembl
gene lookup. That lookup supplies transcript metadata only, never GRCh38 variant
coordinates. If MANE metadata is unavailable, the RefSeq accession fallback
includes UTR transcripts rather than preferring the longest coding isoform.
Ensembl's GRCh37 canonical flag is not treated as equivalent to MANE Select.

Regression example: both `PTEN c.-8T>G` and `10 89624219 PTEN T G` resolve to
`chr10:g.89624219T>G`, `NM_000314.8:c.-8T>G` (5′ UTR), and ClinVar 4757098.
The alternative `NM_001304717.5:c.512T>G / NP_001291646.4:p.Leu171Arg` is
shown with its own transcript. Missing annotation must never select ClinVar
189414, 1750073, or the same-position T>C allele 631126.

### Indels: one allele, several spellings

A substitution has exactly one spelling. An indel has several: HGVS shifts it
to the 3′-most position it can occupy and calls an insertion that repeats its
neighbour a duplication, VCF left-aligns, and Ensembl answers in whichever form
it was not asked in. A pasted row and Ensembl's answer for it routinely differ
as text while being the same variant:

```
X 20156693 EIF1AX C CAGATTCATTCTCATTCTTACCCCTGCGTCT
  queried as   chrX:g.20156693_20156694insAGATTCATTCTCATTCTTACCCCTGCGTCT
  resolved as  chrX:g.20156694_20156723dup   NM_001412.4:c.34_63dup   p.Arg12_Ser21dup
```

So spellings cannot decide identity for indels in either direction. Comparing
them as strings refused that lookup outright ("Variant identity mismatch:
annotation belongs to a different genomic allele") along with every other indel
that Ensembl re-spells and MyVariant does not index — while two insertions one
base apart, which *are* different alleles, passed.

`compareGenomicAlleles` settles it against the sequence instead: whenever a
genomic input comes back spelled differently, both descriptions are applied to
the same stretch of GRCh37 reference (Ensembl `/sequence/region` — or UCSC's
copy of the assembly when Ensembl's does not answer, see *The reference bases
have a second source* — one small request, started as soon as the recoder
answers) and the results compared. No
shifting or alignment heuristics are involved. The outcome is a row in the
lookup progress panel, **Confirm allele · GRCh37 reference**:

| Outcome | Panel | Effect |
| --- | --- | --- |
| same sequence | `●` "… is the same allele as the input" | lookup proceeds |
| different sequence | `✕` "… is not the allele entered" | hard error — never rendered |
| reference unreachable, or event wider than 10 kb | `▲` "not confirmed — …" | lookup proceeds on the GRCh37 mirror's mapping, without claiming a confirmation |

The identity checks read a few dozen bases and normally have them in well under
a second. They sit in front of the result, so they run on a 5-second leash
(`API_TIMEOUT_MS.identityReference`) and report "not checked" rather than hold
the page behind a hung Ensembl.

The recoder's SPDI output is part of the same story. An SPDI position is a
0-based *interbase* coordinate, so an insertion at `p` lies between 1-based
bases `p` and `p+1`. `convertSpdiToMyVariant` used to read it as `p+1`/`p+2`,
one base too far 3′ — a different allele unless the inserted bases repeat the
base they hop over. That candidate was then looked up, and adopted whenever
MyVariant happened to hold it.

Regression examples (live responses recorded in
`tests/fixtures/indel-identity.json`):

- The row above, and the documented `X 20148674 EIF1AX T TG` →
  `chrX:g.20148675dup` / `NM_001412.4:c.388dup`, resolve instead of failing.
- `13 32906698 BRCA2 T TCA` resolves to its own allele,
  `chr13:g.32906698_32906699insCA` / `NM_000059.4:c.1083_1084insCA` /
  `p.Asp362GlnfsTer6`. It must never again be answered with the neighbouring
  `g.32906699_32906700insCA` (`c.1084_1085insCA`, ClinVar 2505518).
- `chr7:g.117199645_117199647del` and `…646_…648del` are both CFTR F508del;
  `…644_…646del`, one base 5′, is I507del.
- `M 8993 T G` resolves to `chrMT:g.8993T>G` (ClinVar 9641). How a chromosome
  is *named* is not part of the allele either: `7:g.` is `chr7:g.`, and UCSC's
  `chrM` is the `chrMT` of Ensembl and MyVariant. Identity comparisons
  normalise both, so the hg19 spelling is no longer refused as a mismatch.
  (`chrM` is read as rCRS, NC_012920 — what MyVariant and Ensembl hold. The
  `chrM` of UCSC's *original* hg19 is the older NC_001807, numbered 1–2 bp
  differently in places.) Ensembl writes mitochondrial answers `m.` rather
  than `g.`; `M 16300 A C`, which MyVariant does not hold, resolves too.

### Reference bases the input states

A pasted row has a REF column and HGVS can spell its bases out (`delAAT`).
Neither used to reach the lookup: the row is reduced to its minimal event, and
Ensembl ignores spelled-out bases on anything but a substitution — it answers
`chr7:g.117199645_117199647delAAA` as F508del although GRCh37 has `TCT` there.
An indel entered in the wrong build therefore resolved to whatever sits at those
numbers in GRCh37: a GRCh38 TP53 deletion pasted without the GRCh38 box
(`17 7675087 TP53 GCGC G`) landed 97 kb away.

`statedReferenceBases` / `verifyStatedReference` read those bases off GRCh37
alongside the lookup. A mismatch is a hard error that names the position, both
sequences and the GRCh38 box:

> Reference mismatch: the input gives GCGC at chr17:7675087-7675090, but
> GRCh37/hg19 has TGCA there. If these coordinates are GRCh38/hg38, tick the
> GRCh38 box and look it up again; otherwise check the position and the
> reference allele.

Substitutions are left out: their REF is part of the MyVariant id, Ensembl
rejects a wrong one itself, and checking them would put an Ensembl request on
the commonest lookup there is. If the reference cannot be read, nothing is
refused on this ground.

### MyVariant's id is not always the allele ClinVar describes

`_id` is MyVariant's own construction, and for the records it builds from
ClinVar it is often not the allele ClinVar describes. Comparing the id with the
GRCh37 genomic HGVS in the *same record's* ClinVar block, over 200 ClinVar
records of each kind (BRCA1, BRCA2, TP53, MLH1, APC):

| ClinVar type | id names a different allele |
| --- | --- |
| insertion | 49 / 200 — position from one normalisation, inserted bases from another |
| duplication | 199 / 200 — written `g.A_Bdup` with the insertion *flanks*, which as HGVS duplicates those two bases instead |
| deletion, delins | 0 / 200 each |

The site read the id as genomic HGVS. BRCA1 c.5266dupC (5382insC, ClinVar 17677)
is filed under `chr17:g.41209079_41209080dup` while its ClinVar block says
`NC_000017.10:g.41209082dup`, so the page showed the right ClinVar record beside
**VCF `17-41209078-C-CTG`** — a 2-bp insertion — and asked gnomAD and SpliceAI
about that allele rather than `17-41209079-T-TG`.

`reconcileClinvarAllele` compares the two against the reference whenever an
insertion or duplication id is spelled differently from its ClinVar HGVS, and
puts the record right for whatever the lookup was for:

- **Found by name through its ClinVar entry** (a c., p. or gene-symbol query):
  re-keyed to ClinVar's allele, keeping only the ClinVar block. Everything else
  in the record — vcf, snpEff, population frequencies, dbSNP — was merged in by
  id and describes the other allele. The progress panel says so: *"allele
  chr17:g.41209082dup from ClinVar's own HGVS (MyVariant files it under
  chr17:g.41209079_41209080dup)"*, and the raw-JSON panel keeps the original id
  as `_myvariant_id`.
- **Fetched as the id's own allele** (a genomic query, or a recoder candidate):
  the ClinVar block belongs to another variant and is removed.
  `13 32906699 BRCA2 G GCA` is literally the allele MyVariant files ClinVar
  2505518 under, and is not that variant.
- **Reference unreachable**: Ensembl's sequence endpoint is the one this
  comparison depends on, and it does go down (it returned HTTP 500 for part of a
  live run of these very cases). "Cannot tell" used to be the answer for every
  pair, so `13 32906699 BRCA2 G GCA` was shown ClinVar 2505518 — *Likely
  pathogenic* — after all, and `BRCA1 c.5266dup` came out as
  `g.41209079_41209080dup`. Two things need no reference
  (`provablyDifferentAlleles`), and between them they cover both ways MyVariant
  mis-files a record:
  - alleles that change the sequence length by different amounts differ — a
    2-bp duplication is not a 1-bp one;
  - an insertion slid *k* positions along a repeat has its bases rotated by *k*,
    so `insCA` one position on is `insAC` if it is anything, never `insCA`.

  Anything else — an insertion against the duplication it may be, two deletions
  of one length — is still left as it was, and the panel says the id could not be
  checked. The proof only ever says "different": on random repetitive sequence it
  is checked never to fire for two spellings the reference calls one allele.

A re-keyed record also takes its gene from ClinVar's preferred name. MyVariant
keeps one of the genes ClinVar lists, and for EGFR exon 20 that is the antisense
gene: `NM_005228.5:c.2300_2308dup` was labelled `EGFR-AS1` and sent to CIViC,
PubMed and the other gene cards as that.

### One allele, several MyVariant records

MyVariant keys a record by the spelling its source used, and its sources spell
an indel in a repeat differently. One allele is therefore several records, each
holding only what one family of sources knew:

| | id | holds |
| --- | --- | --- |
| BRCA1 c.5266dup (5382insC) | `chr17:g.41209082dup` — 3′-most, HGVS | dbSNP: rs80357906 |
| | `chr17:g.41209079_41209080insG` — left-aligned, VCF | gnomAD, ExAC, snpEff, vcf |
| | `chr17:g.41209079_41209080dup` — MyVariant's own | ClinVar: 17677 |
| CFTR F508del | `chr7:g.117199645_117199647del` — left-aligned | ClinVar, gnomAD, ExAC, snpEff |
| | `chr7:g.117199646_117199648del` — 3′-most | dbSNP: rs113993960 |

A lookup showed whichever record it landed on:

| Input | was missing | now |
| --- | --- | --- |
| `rs80357906` | ClinVar ("Clinical significance: N/A"), gnomAD | ClinVar 17677 · Pathogenic (14) · gnomAD exome AF 0.0183% |
| `BRCA1 c.5266dup` | gnomAD, rsID | both |
| `17 7578474 TP53 C CG` | ClinVar, rsID | ClinVar 182958 · rs730882019 |
| `7 117199644 CFTR ATCT A` (F508del) | rsID | rs113993960 |
| `chr13:g.32906700_32906701insCA` | everything — no record under either real spelling | ClinVar 2505518 |

`gatherAlleleRecords` collects the rest. The other ids are **derived, not
guessed**: the reference says how far the indel slides, and the two ends of
that stretch are the left-aligned and the 3′-most placement
(`indelPlacements`). On top of those come the two ids MyVariant makes up for
ClinVar records, both measured — over ClinVar records in BRCA1, BRCA2, TP53,
MLH1 and APC, 80 of 80 duplications are filed as `g.<left>_<left+1>dup` and 49
of 49 mis-filed insertions as `g.<left>_<left+1>ins<3′-most bases>`. All the
candidates go to MyVariant in one batch request.

**Nothing is merged on the strength of a spelling.** Each record that comes back
is applied to the reference and must come out as the allele being looked up
(`blocksForAllele`). The ids MyVariant makes up read, literally, as *other*
alleles, so from those only the ClinVar block is taken, and only when ClinVar's
own HGVS inside it is this allele — the dbSNP block beside ClinVar 17677 is
rs2051500205, the 2-bp duplication its id spells, and is left where it is.
The same rule keeps `13 32906699 BRCA2 G GCA` from inheriting ClinVar 2505518,
which MyVariant files under exactly that id. A block the lookup already has is
never replaced; what was borrowed, and from where, is listed in the progress
panel (`also filed under chr17:g.41209079_41209080insG (gnomAD, ExAC, snpEff,
vcf), chr17:g.41209079_41209080dup (ClinVar)`) and in the raw JSON under
`_also_filed_under`.

Without the reference nothing can be derived or proven, so nothing is merged and
the panel says `its other ids for this allele were not checked`. The step runs
alongside the wait for Ensembl and is given 6 s; a substitution has one id and
costs nothing.

A related slip, fixed with it: links that took REF/ALT from the record's `vcf`
block paired them with the first base of the HGVS event rather than the position
that block is anchored at — F508del typed as HGVS went to gnomAD as
`7-117199645-ATCT-A` (it is at 117199644).

**The VCF alleles are left-aligned whichever record the lookup landed on.**
MyVariant writes a record's `vcf` block for the id it sits under, so the record
under the 3′-most id is anchored there, and that is not the spelling
VCF-derived resources use:

| Reached through | VCF alleles were | gnomAD v4.1 said | now |
| --- | --- | --- | --- |
| `chr7:g.117199646_117199648del`, `rs113993960` (F508del) | `7-117199645-TCTT-T` | Not found | `7-117199644-ATCT-A` — 18,037 / 1,460,114 |
| `BRCA1 185delAG`, `NM_007294.4:c.68_69del` | `17-41276046-TCT-T` | Not found | `17-41276044-ACT-A` — 169 / 1,459,934 |

(The gnomAD v2 link opened a "variant not found" page for the same reason.) The
reference is already in hand when the records are gathered, so the block is
re-anchored there (`leftAlignedVcfBlock`) — only if, left-aligned, it is the
allele being looked up — and every consumer sees the one spelling: the VCF line,
both gnomAD halves, SpliceAI and the AI review. What MyVariant has is kept in the
raw JSON as `_vcf_as_filed`.

**...and whichever way a pasted row spells them.** A row's own alleles were the
one source that fix did not reach: they were passed on as typed, and not every
row is left-aligned.

| Row | was sent to gnomAD and SpliceAI as | now |
| --- | --- | --- |
| `7 117199645 CFTR TCTT T` (F508del) | `7-117199645-TCTT-T` — "Not found" in gnomAD v4.1 | `7-117199644-ATCT-A` |
| `1 115258748 C CACC` (NRAS codon 12 duplication) | `1-115258748-C-CACC` | `1-115258741-A-ACAC` |

The variant itself was resolved correctly either way (ClinVar 7105, rs113993960);
it was the frequency lookup that came back empty for an allele gnomAD holds
18,037 times. An insertion or deletion in a row is now left-aligned against the
reference (`leftAlignedRowAlleles`) — only when the row's REF is what the
reference holds there — and stripped of shared leading bases beyond the one that
anchors it (`CATCT > CA` is `ATCT > A`). The reference is the window the lookup
has already read around the indel, so it costs no request. The Variant card
shows the left-aligned alleles with *(left-aligned)*, the row as entered is in
the line's tooltip, and without the reference the row is passed on as typed, as
before. A substitution has one spelling and is left alone.

See `tests/sibling-records.test.js`.

### One allele, one protein name

Ensembl's VEP supplies the protein change shown for each transcript, and its
answer for an insertion or deletion depends on how the allele is spelled. To see
how much, VEP was asked about the equivalent spellings of 50 indels that can be
written more than one way — some 500 requests, every spelling of each (a spread
of them for the longest repeats):

| | indels | named the same at every spelling |
| --- | --- | --- |
| coding name (c.) | 50 | 49 (not HTT's CAG repeat, where RefSeq's transcript is not the genome's) |
| protein name of a frameshift | 9 | 9 |
| protein name, in-frame, gene on the forward strand | 14 | 14 |
| protein name, in-frame, gene on the reverse strand | 27 | **14** |

The 13 that are misnamed are not corner cases:

| Allele | right name | what VEP also calls it |
| --- | --- | --- |
| BRAF `c.1794_1796dup` | p.Thr599dup | `p.Thr599_Val600insTer` — an inserted stop — at the 3′-most genomic spelling |
| NRAS `c.34_36dup` | p.Gly13dup | `p.Val14delinsGlyPhe` at three of its nine spellings, among them `g.115258746_115258748dup` — the one Ensembl's own recoder gives; `p.Val14dup` at another |
| KRAS `c.34_36dup` | p.Gly13dup | `p.Val14dup`, also when asked by that very name; `p.Gly13_Val14insCys` |
| FLT3 `c.1780_1800dup` | p.Phe594_Asp600dup | `p.Asp600_Leu601insTer` |
| PHOX2B `c.721_780dup` | p.Ala241_Ala260dup | an insertion of 19 other residues and a stop, when asked by that very name |
| CDKN2A `c.9_32dup` | p.Ala4_Pro11dup | eight other insertions; no protein name at all at 16 of its 50 spellings |

and CEBPA `c.937_939dup`, HRAS `c.34_36dup`, KRAS `c.37_39dup`, TP53
`c.522_524dup`, FOXL2 `c.672_701dup`, ARX `c.304_327dup` and the deletion CDKN2A
`c.9_32del`. The page asked VEP by whatever spelling the lookup had arrived at —
normally the recoder's, so **`NRAS c.34_36dup` was shown as
p.Val14delinsGlyPhe with every service answering**, and `KRAS c.34_36dup` as
p.Val14dup when neither Ensembl's recoder nor NCBI had placed the name.
(`shift_3prime` and `shift_genomic`, VEP's own options, change none of these.)

**On the reverse strand the left-aligned spelling was named right in all 27** —
and in 25 exon-edge indels asked about afterwards, where another spelling was
misnamed in six (TP53 `c.783_785dup`, p.Gly262dup, is `p.Gly262_Asn263insTrp`
when asked by that very name). There it is where HGVS itself puts the change on
the transcript, so VEP has nothing to shift. It is not the spelling to ask about
everything by, though, because VEP works out the effect — and whether there is a
protein name at all — from the bases it is given:

| Allele | as the lookup spells it | left-aligned |
| --- | --- | --- |
| BRCA2 `c.6842_6844dup` — forward strand, first bases of exon 12 | p.Gly2281dup · inframe_insertion, splice_region_variant | no protein name · splice_region_variant, splice_polypyrimidine_tract_variant, intron_variant |
| KRAS `c.109_111dup` — reverse strand, last bases of exon 2, one more Glu37 in front of an untouched `gt` (`c.110_111+1dup` to VEP, which has no protein name for it at any spelling) | inframe_insertion, splice_region_variant | splice_donor_variant |

So:

- VEP is asked about the allele **as the lookup spells it**, as it always was,
  and — an in-frame insertion, duplication or deletion only — **a second time,
  left-aligned**, alongside the first (`vepSpellingFor`, `leftAlignedSpelling`).
  The spelling comes from the reference window the lookup reads anyway for the
  allele's other MyVariant records: one request serves both.
- **A reverse-strand transcript's row is replaced by the left-aligned answer's
  row when that names the protein change** (`reverseStrandRowsFrom`). The `g.`
  shown is unchanged; the panel says `reverse-strand transcripts asked as
  chr1:g.115258741_115258742insCAC — the same allele, left-aligned`.
- Forward-strand rows, and reverse-strand rows the left-aligned answer has no
  protein name for, are VEP's for the spelling in hand — the two rows of the
  table above.
- **A reverse-strand protein name that could not be confirmed that way is not
  shown**: the reference could not be read, or VEP did not answer for the
  left-aligned spelling in time. The card reads `p.: N/A`, the coding name and
  effect stay, and the panel flags the line: `▲ … protein change not shown:
  Ensembl names an in-frame insertion or deletion on the reverse strand reliably
  only when it is written left-aligned, and no name could be had for it written
  that way`. The same goes for rows VEP gave for a *name* (the last-resort
  route) when it then does not answer for the allele.
- An insertion or deletion written as a replacement — `g.140453142delinsGTAG`
  keeps the G it "deletes" and inserts TAG after it — is put in its own notation
  first. An insertion that names no place between two neighbouring bases
  (`g.25398280_25398285insCCA`, `g.25398280insCCA`) is not made into one:
  Ensembl refuses it, and so does the lookup.
- A frameshift, a substitution and anything else is asked about once, as
  before: their names did not depend on the spelling in any measurement.

| Input | was | now |
| --- | --- | --- |
| `NRAS c.34_36dup` | p.Val14delinsGlyPhe | p.Gly13dup |
| `KRAS c.34_36dup`, Ensembl's recoder and NCBI silent | p.Val14dup | p.Gly13dup |
| `chr7:g.140453142_140453143insTAG`, `chr7:g.140453142delinsGTAG` (BRAF), recoder silent | p.Thr599_Val600insTer | p.Thr599dup |
| `chr12:g.25398285_25398286insACC`, `12 25398285 C CACC` (KRAS) | p.Val14dup | p.Gly13dup |

What this does not cover:

- A name VEP gets wrong at *every* spelling. HTT `c.52_54dup`, one more CAG in
  the repeat, is "p.Pro39del" however it is written, because RefSeq's HTT
  transcript carries a different number of repeats than GRCh37 does.
- A forward-strand indel at the start of an exon, typed left-aligned (a VCF row)
  while Ensembl's recoder does not answer: it is then asked about by those bases
  only, as it always was, and `13 32918692 T TAGG` — the BRCA2 duplication of
  the table — comes without a protein name.

See `tests/indel-protein-name.test.js`.

### Which variant a gene-symbol name means

A gene symbol does not choose a transcript, and c./p. numbering differs between
transcripts. `BRCA1 c.5266dup` is c.5266dup on *some* RefSeq transcript for six
different ClinVar variants. MyVariant's search ranks 5382insC (ClinVar 17677,
`NM_007294.4:c.5266dup`) fourth; the first hit — ClinVar 266551, which on the
standard transcript is `c.5389dup` — used to be presented as the answer.

`selectMyVariantHit` ranks the matching hits by name (`variantNameRank`): a hit
whose ClinVar *preferred name* carries the queried change first (ClinVar writes
that name on the MANE Select transcript), then the lowest-numbered `NM_` the
change matched on, then the existing ClinVar-presence tie-break. It is a
preference rather than a filter, an explicit accession is honoured as before,
and protein names are ranked the same way.

**A coding name on a gene symbol is read on a transcript the gene is reported
on: MANE Select, or — where the gene has one — MANE Plus Clinical.**
When ClinVar itself names a hit `GENE c.X` that is the end of it, and Ensembl's
recoder is not asked at all (it does not answer `BRCA1:c.5266dup` within a
minute). Otherwise the ranking above was only a fallback — and with no hit at
all the name went to Ensembl, which picks a transcript of its own:

| `PTEN c.512T>G` | |
| --- | --- |
| before | `chr10:g.89720934T>G`, which is **c.1026+59T>G — an intron** — on every RefSeq transcript of PTEN, presented as the answer |
| now | *PTEN c.512T>G is not a change on NM_000314.8, the MANE Select transcript of PTEN: the reference base at that position is A, not T. The name may be counted on another transcript — enter it with that transcript's accession (NM_001304717.5:c.512T>G — the base there is T).* |

So the lookup first settles which transcripts the gene is reported on
(`standardTranscriptForGene`) and from there on is for `NM_…:c.X`, which every
later step treats exactly; the progress panel says `read as
BRCA2:c.1083_1084insCA · on NM_000059.4, the MANE Select transcript of BRCA2`.
Three sources answer that question:

- **NCBI's list of the gene's MANE transcripts** (`fetchClinicalTranscripts`,
  the Datasets API): MANE Select *and* MANE Plus Clinical in one request of a
  few tenths of a second, 39 KB compressed for BRCA1.
- **Ensembl's MANE record**, the other authority for MANE Select. It is now
  fetched as two small requests — the gene, for its canonical transcript, then
  that one transcript. The single "expanded" request used before is 236 KB for
  BRCA1 and 818 KB for TTN, took 18 s and 13 s when measured, and so missed its
  4 s deadline for exactly the large, much-studied genes: that is also why
  "(MANE Select)" was so often missing from the Variant card.
- **The transcript ClinVar names the gene's variants on**
  (`fetchClinvarNamingTranscript`, a 0.3 s MyVariant query), used when neither
  has named MANE Select in 3 s. Checked against MANE for 20 genes — BRCA1/2,
  TP53, PTEN, EGFR, KRAS, CDKN2A, MUTYH, TTN and others — it was the MANE
  Select, version included, in all 20.

The **"(MANE Select)" label** on the Variant card — for every lookup, not only
gene-symbol names — is taken from whichever of the first two names the
transcript first (`maneSelectForLabel`; NCBI's list gives it under both its
names, RefSeq's and Ensembl's). Every result is held up to 4 s for that label,
and it used to rest on Ensembl's record alone: during the final live run for
this change Ensembl's gene lookup was taking 29 s, so each of 52 lookups sat
those four seconds out and then came without the label, while NCBI's list
answered in 0.3 s.

**MANE Select alone is not enough**, which this rule got wrong at first (found in
review, before it was released). For some sixty genes clinical reports count on
a second transcript, and for exactly those MANE names it: MANE Plus Clinical.
MECP2 is reported on NM_004992, NF1 on NM_000267, MUTYH on NM_001128425 — and
the names in every clinic letter are in that numbering:

| Typed | read on MANE Select alone | now (`chooseNameReading`) |
| --- | --- | --- |
| `MECP2 c.473C>T` (T158M, ClinVar 11811) | refused — *"the reference base at that position is G"* — with a hint that led to a benign variant on a third transcript | NM_004992.4 · p.Thr158Met · ClinVar 11811 |
| `NF1 c.6789_6792del` (ClinVar 216866, Pathogenic) | `chr17:g.29665127_29665130del` — four other bases nobody has reported — "Clinical significance: N/A", *Variant resolved* | `chr17:g.29665752_29665755del` · ClinVar 216866 |
| `MUTYH c.536A>G` (Y179C) | refused; before that, shown as p.Glu179Gly (ClinVar 533304), the same name on the lowest-numbered transcript | NM_001128425.2 · p.Tyr179Cys · ClinVar 5293 |

A deletion or duplication names no bases, so it "fits" on any transcript: only
a record can say which one is meant. The rule is therefore:

1. A record that carries the name on **MANE Select** is the variant.
2. Failing that, a record that carries it on a **MANE Plus Clinical**
   transcript is.
3. With no record on either, the name is read on MANE Select — and if it turns
   out not to be a change there (a substitution naming a base that is not
   there), on the Plus Clinical transcript: `MECP2 c.474G>C`, which no record
   carries, is `p.Thr158=` on NM_004992.4.

Whenever that leaves something to choose, the Variant card says which
transcript the name was read on and links the other reading:

> MECP2 c.473C>T is read on NM_004992.4, a MANE Plus Clinical transcript of
> MECP2. If the MANE Select transcript was meant, look up
> NM_001110792.2:c.473C>T.

A second review found three places where there was something to choose and the
card said nothing:

- **One name, two known variants.** `MECP2 c.916C>T` is ClinVar's name for
  p.Arg306Ter on MANE Select, so rule 1 settles it at once — and on the Plus
  Clinical transcript, the numbering the clinic uses, the same name is R306C
  (ClinVar 11824). The card now adds: *Counted on the MANE Plus Clinical
  transcript the same name is another variant, which ClinVar lists:
  NM_004992.4:c.916C>T* (`settledNameAlternatives`).
- **No record to decide.** Under rule 3 a deletion "fits" MANE Select whatever
  was meant. `NF1 c.6789_6792del` with MyVariant's name search not answering
  came out as four other bases on MANE Select, *Variant resolved* — the
  "before" row of the table above. It is still read there, there being nothing
  to say otherwise, but the card now reads: *NF1 c.6789_6792del is read on
  NM_001042492.3, the MANE Select transcript of NF1. MyVariant could not be
  searched for the name, so no record decided this. If the MANE Plus Clinical
  transcript was meant, look up NM_000267.4:c.6789_6792del.* The same offer is
  made, without the middle sentence, for a name no record carries.
- **RefSeq Select is not MANE Select.** Where a gene has no MANE Select in
  NCBI's list (CDKN2A, whose RefSeq record has moved a version on), RefSeq's own
  pick stands in — and was introduced as "the MANE Select transcript". It is
  called what it is, and so is ClinVar's naming transcript where that is the
  stand-in: *If the transcript ClinVar names MECP2 variants on was meant, look
  up …*.

**Only a reading that is another variant is offered.** A gene's two clinical
transcripts number most of it alike — every KRAS name up to exon 4, every NF1
name before the one exon only NM_001042492 has. There the name is the same
variant whichever transcript was meant, and the offer made for a name no record
carries suggested a choice where there is none:

> KRAS c.34_36dup is read on NM_004985.5, the MANE Select transcript of KRAS.
> If the MANE Plus Clinical transcript was meant, look up
> NM_033360.4:c.34_36dup.

Once the variant is resolved its name on every transcript is known, and those
rows decide (`namesakesGivenRows`): where the variant carries the same name on
both transcripts nothing is offered, and nothing is said. Where it does not —
`NF1 c.7846C>T` is c.7783C>T on NM_000267.4 — the other reading stands. Two
smaller points of the same kind: *"…is another variant, which ClinVar lists"*
is said of a record that has a ClinVar entry, not of any record that carries
the name; and when the rows cannot say (one of the two transcripts has none)
*"is another variant"* is kept only for two substitutions — under two ids those
are two variants, while an indel is filed under whatever spelling its source
used and can be two records. And a namesake on some further, minor transcript
is mentioned only while the name is not a known variant where it was read:
`BRCA1 c.5265_5266insC` is on no record as typed, because HGVS writes it
c.5266dup — and once it has resolved to that (5382insC, ClinVar 17677), the
record that carries "c.5265_5266insC" on NM_001407610.1 is no longer offered as
what might have been meant.

The same note appears when ClinVar's own name for a variant is on a transcript
other than MANE Select — `CDKN2A c.3G>C` is ClinVar's name for a p14ARF variant
on NM_058195.4, and on NM_000077 it is p16's start codon. The row shown on the
card is the transcript the name was read on, in whichever version GRCh37's
annotation carries (`NM_000267.3` for a name read on `NM_000267.4`).

The lookup runs itself again to read a name on another transcript, and a lookup
that has been overtaken must not: `MECP2 c.474G>C`, with `BRAF V600E` submitted
while its last fallback was out, went on to its second pass and took the page —
MECP2's result under a box that said BRAF V600E. A lookup now stops as soon as
it is no longer the current one: before any second pass, when the answer it was
waiting on from Ensembl arrives (it used to go on and look up the alleles in
it), and before it writes a failure of its own onto the panel of the lookup
that overtook it.

**A name Ensembl re-spells.** HGVS places an indel in a repeat at its 3′-most
position, and Ensembl answers in that form: asked for `NM_004985.5:c.34_36dup`
— the duplication of KRAS codon 12 — it gives `c.36_38dup`, the same
duplication written two bases along. Two things went wrong with that, on a
gene-symbol name and on an accession alike:

| `KRAS c.34_36dup` | |
| --- | --- |
| before | `chr12:g.25398285_25398286insGGT` · c.33_34insACC · **p.Ala11_Gly12insThr** — another variant |
| now | `chr12:g.25398284_25398286dup` · c.36_38dup · p.Gly13dup, and the panel says *Ensembl gives this change as c.36_38dup — the same variant, written where HGVS places it* |

- The answer was discarded for not carrying the name as typed ("no transcript
  match"). It is now taken (`recoderRespelling`) where nothing is left to
  chance: the answer is to this very query, the name is on an accession (a gene
  symbol would leave Ensembl to pick the transcript), the answer names that
  same transcript, and both are indels of the same size. A substitution is
  never re-spelled.
- The name then went to VEP as a last resort, and **VEP answers a name on a
  transcript in that transcript's strand**: `-/GGT` with `strand: -1`. The
  coordinates are the genome's; the bases are not until they are
  reverse-complemented. They were taken as they stood (`buildGenomicHgvsFromVep`)
  — for an insertion on a minus-strand gene that is another variant, and for a
  substitution a reference base the genome does not hold there:
  `NM_004333.4:c.1799T>A`, BRAF V600E on an older version of its transcript,
  came out as `chr7:g.140453136T>A` whenever Ensembl answered before NCBI did —
  no ClinVar record, no rsID, and gnomAD and SpliceAI asked about an allele
  that does not exist. Whichever of Ensembl's recoder, NCBI's placement and
  VEP now answers, the result is the same allele (`12-25398280-G-GCCA` for the
  duplication, `7-140453136-A-T` for V600E).
- That last route also never asked MyVariant for the allele it had arrived at:
  the result was VEP's rows and nothing else. The record is now fetched, so
  V600E reached this way has its ClinVar entry (13961), rsID and frequencies
  like any other.

(One thing is Ensembl's and is shown as given: its protein name for an
insertion depends on how the insertion is spelled. The duplication above is
p.Gly13dup when VEP is asked by `g.25398284_25398286dup`, and p.Val14dup when
asked by `g.25398285_25398286insACC` — which is only what the page has when the
recoder and NCBI are both down.)

If NCBI's list cannot be had, whether the gene has a second clinical transcript
is *unknown*, which is not the same as none: a record that carries the name on
another transcript is then taken, the oldest transcript first, as before this
rule existed — and the card says how little that rests on.

When a service *rejects* the name (HTTP 400: it read it and said no) that is
reported as what it is. A reference base that is not there used to come out as
"Ensembl failed. Please retry in a moment."; it now names the base that is
there, for a gene-symbol name and for an accession typed with the wrong base
alike, and suggests transcripts on which MyVariant's other records show the
stated base to be right — the oldest accession first, since where a gene's
variants were long counted on one transcript it is the low-numbered one.

A failed MyVariant name search no longer skips any of this: the name used to be
handed to Ensembl as typed in that case, and came back as the intron variant
above with no warning.

One more rejection is not the name's fault at all: **a transcript version newer
than GRCh37's annotation.** That annotation is frozen and RefSeq is not —
`NM_000077.6:c.3G>C` (CDKN2A's current record) answers *"Could not get a
Transcript object for 'NM_000077.6'"*, NCBI has no GRCh37 placement for it yet,
and the page said "Lookup could not complete … Please retry in a moment."
Ensembl reads the accession without its version as the one it has, so that is
looked up instead, and the panel says so: *"NM_000077.6 is a newer version than
GRCh37's annotation has — read on the version it does have"* (`NM_000077.5`).

**Every other refusal** got the words of a failure to answer — *"Lookup could
not complete: Resolve nomenclature · Ensembl, Consequences · Ensembl VEP failed.
Please retry in a moment."* — for a name no second try will make readable. It
is now told as a refusal, with what Ensembl says is wrong (`nomenclatureRefusal`,
`refusedNameError`), and the panel shows *refused the name — …* where it showed
*HTTP 400*:

| Input | now |
| --- | --- |
| `chr12:g.25398280_25398285insCCA` — an insertion between positions five apart | *is not a readable insertion: an insertion is written between two neighbouring positions, and these have 4 bases between them. To insert CCA after 25398280, write chr12:g.25398280_25398281insCCA; if the bases in between are replaced, write a deletion-insertion: chr12:g.25398281_25398284delinsCCA. (Ensembl: "Start (25398285) must be less than or equal to end+1 (25398281)")* |
| `NM_004985.5:c.99999A>T` | *could not be read as a variant: Ensembl refuses the name — "Unable to map the cDNA coordinates 99999-99999 to genomic coordinates for Transcript rna-NM_004985.5". That is an answer about the name, not an outage, and a second try will give the same one.* |
| `KRAS2 c.35G>A` | *could not be read as a variant: Ensembl has no gene or transcript named KRAS2 on GRCh37. … NCBI lists KRAS2 as another name for KRAS: a gene has to be given by its current symbol — enter KRAS:c.35G>A.* |
| `NOTAGENE c.35G>A` | the same, ending *Check the symbol or accession — a gene has to be given by its current symbol.* — as for any name NCBI knows for no gene, or does not answer about |

One refusal is enough, the recoder's or VEP's: they read names the same way. A
service that does not answer is still an outage, and still says so.

If neither source can say which transcript is standard, the old behaviour is all
that is left — and is said: the panel warns that the name was read on whichever
transcript matched first, and a typed substitution that is on none of the
transcripts shown gets a note beside the `c.` line.

See `tests/gene-symbol-name.test.js`.

### A genomic query names no gene

What precedes `:g.` is a chromosome or an accession. Reading it as a symbol
rendered `Gene: CHR16` for `chr16:g.2122948_2122950del`, filtered VEP's
transcript rows on "CHR16" — losing the protein change and the effect — and sent
"CHR16" to every gene-level source. When no gene column was pasted the gene now
comes from VEP.

For a variant that lies between genes VEP lists every gene within 5 kb, in
transcript order, and the first used to be taken: `m.16300A>C`, 277 bp upstream
of MT-TP, was labelled **MT-ND4** — 4 kb away, and a gene it lies *downstream*
of — beside the effect `upstream_gene_variant`. The gene named is now one the
reported effect is about, and of several, the nearest
(`resolveGeneSymbolFromVep`). A gene the variant is actually in still comes
before any neighbour.

### A gene given beside coordinates

A pasted row usually has a gene column, and `ATP6 m.8993T>G` names a gene too.
The coordinates place the allele; the gene is a label that came with them. It
chooses among the transcripts VEP gives where two genes overlap (a row that says
`EGFR-AS1` is shown on EGFR-AS1's transcript) — and where it matched none of
VEP's transcripts, all of them used to be dropped:

| Input | was | now |
| --- | --- | --- |
| `12 25398285 KRAS2 C CACC` | Gene: KRAS2 · c.36_38dup · p.: N/A · Effect: N/A; CIViC and the rest asked about "KRAS2" | Gene: KRAS · p.Gly13dup · inframe_insertion · *Given as KRAS2, which is another name for KRAS.* |
| `12 25398284 KRAS2 C T` (KRAS G12D) | p.: N/A · Effect: N/A | p.Gly12Asp · missense_variant, the same note |
| `ATP6 m.8993T>G` | no transcript · c.: N/A · p.: N/A · Effect: NON_SYNONYMOUS | ENST00000361899.2 · c.467T>G · p.Leu156Arg · *Given as ATP6, which is another name for MT-ATP6.* |
| `12 25398284 TP53 C T` | Gene: KRAS · p.: N/A · Effect: N/A | p.Gly12Asp · *The gene given with these coordinates is TP53, but the allele lies in KRAS (Ensembl), which is what is shown. Check the row.* |

Where the gene given is not one VEP places the allele in, the allele's own gene
takes its place — for the transcripts, for the card and for every gene-level
source (`geneGivenBesideCoordinates`). Which of the two cases it is, NCBI's gene
records say: asked for a name that is no gene's symbol, they answer with the
genes it is another name for (KRAS2 → KRAS, ABCC7 → CFTR, P53 → TP53; a
mitochondrial gene without its `MT-` is recognised without asking). When NCBI
does not answer, the allele is shown all the same, as a gene that differs from
the one given, which is all that is then known.

Nothing changes where the gene given is one the allele lies in, where none was
given, or where VEP places the allele in no transcript at all (a variant between
genes keeps the gene it came with). See `tests/gene-beside-coordinates.test.js`.

### Mitochondrial variants

`m.8993T>G` — MT-ATP6 p.Leu156Arg, NARP/Leigh syndrome — was shown as
`Gene: MT-ATP6, MT-ATP8, RNR2-END · Transcript: RNR2-END · c.: n.8993T>G ·
Effect: intergenic_region`. Each source the page read is wrong about the
mitochondrial genome in its own way, and each needed its own answer:

| Source | What it says | What the page does |
| --- | --- | --- |
| snpEff (in MyVariant) | No gene models beyond the two rRNAs: everything else is `intergenic_region` against a made-up feature, `RNR2-END` (nine of nine well-known variants checked) | The block is set aside for `chrMT` records (`withoutUnusableBlocks`); the reason is left in the raw JSON under `_not_used` |
| ClinVar's gene (in MyVariant) | ClinVar's list is whatever submitters sent — 26 genes for m.8993T>G — and MyVariant keeps one: MT-ATP8 for that variant, MT-ND1 for m.1555A>G in MT-RNR1 | Used for the gene line only when CADD, which works from the position, names none |
| VEP, RefSeq transcripts | RefSeq has no accessions for the 37 mitochondrial genes; VEP invents them — gene `ATP6`, transcript `ATP6.1` | VEP is asked for Ensembl's own set on `MT`: `MT-ATP6`, `ENST00000361899` |
| Ensembl recoder | Answers `NC_012920.1:m.8993T>G`; cannot parse MyVariant's `chrMT:g.…` | Asked as `MT:g.…`; `m.` on NC_012920 is read as the same allele (the sequence is identical in both assemblies, so it is never lifted) |

The result is `Gene: MT-ATP6 · ENST00000361899.2 · c.467T>G · p.Leu156Arg ·
missense_variant`; m.1555A>G is `MT-RNR1 n.908A>G` and m.3243A>G `MT-TL1
n.14A>G`. With Ensembl down nothing has computed a coding change, so none is
shown — and CADD still names the gene.

Every common spelling reads as the same query, `chrMT:g.8993T>G`:

```
M 8993 T G        NC_012920.1:m.8993T>G        m.8993T>G        MT-ATP6 m.8993T>G
chrM:g.8993T>G    chrMT:g.8993T>G              MT:g.8993T>G
```

Only the bare `m.` form and the rows used to work. ClinVar's own name for the
variant, `NC_012920.1:m.8993T>G`, was read as the protein change `p.M.8993T>G`,
and `chrM` — the hg19 name — was asked of MyVariant as such, a guaranteed miss
that was recovered only when Ensembl answered and re-spelled it.

The GRCh38 box makes no difference to a mitochondrial variant — the sequence is
the same in both assemblies — and none is asked for: it used to be sent to
Ensembl's assembly map all the same, which failed the lookup (*"could not map
chrMT:g.8993T>G (GRCh38) to GRCh37"*) whenever that service was down.

**gnomAD.** gnomAD keeps mitochondrial variants in a call set of their own,
counted by heteroplasmy, which neither half of the gnomAD card read. v2 has
none, and the v4 proxy looks up nuclear variants only: asked about one on `M` it
attempted a liftover, Ensembl rejected the chromosome name, and the card said

> gnomAD v4.1 unavailable: the Ensembl liftover service is not responding, so
> M:8993 could not be converted to GRCh38. This is usually temporary — try again
> shortly.

for every mitochondrial variant, every time (typed as `chrMT:g.…` the name was
accepted and the answer was *"Not found in gnomAD v4.1"*, for m.1555A>G with its
63 homoplasmic carriers) — beside a "View on gnomAD (v2.1.1)" link to a page
reading *"Mitochondrial variants are not available in gnomAD v2"*. The card now
reads the call set from gnomAD's own CORS-open API, the one gene constraint
already comes from (`fetchGnomadMitochondrial`; no liftover — the sequence is the
same in both builds):

```
Mitochondrial call set (gnomAD API)
Homoplasmic AF: 0.1117%  AC/AN: 63/56401
Heteroplasmic AF: 0.0195%  AC/AN: 11/56401
Homoplasmic: in at least 95% of a carrier's mitochondrial copies; heteroplasmic: in 10–95%. Highest level seen: 100%.
View on gnomAD (mitochondrial)
▸ Population details
▸ Haplogroup details
```

gnomAD not answering is reported as *could not be read*, never as *not in
gnomAD*, and the AI review receives the same counts with what they mean.

**Who the carriers are.** The totals were all that was read. gnomAD also counts
the carriers per genetic-ancestry group and per mitochondrial haplogroup — its
own page tabulates both — and for a mitochondrial variant that is much of what
a frequency means: one that defines a haplogroup is common in it and absent
elsewhere. The same request now asks for both (`populations`, `haplogroups`),
and they are folded under the link the way the population tables of the nuclear
data sets are:

| Population | Homoplasmic | Heteroplasmic | AN |
| --- | --- | --- | --- |
| AFR | 21 (0.1465%) | 1 (0.0070%) | 14339 |
| ASJ | 0 (0.0000%) | 0 (0.0000%) | 1415 |
| EAS | 3 (0.2024%) | 1 (0.0675%) | 1482 |
| NFE | 25 (0.0968%) | 5 (0.0194%) | 25837 |
| … | | | |

(m.1555A>G: ten ancestry groups, then gnomAD's 29 haplogroups — `H` 19 of
14,773, `L2` 12 of 4,721, … — each count with its share of the group, and the
group's size.) A variant nobody carries gets no tables; m.3243A>G's six
heteroplasmic carriers are three in AFR and three in NFE. The AI review
receives both lists with the shares worked out. Should gnomAD refuse the
longer query (HTTP 400 — a field it no longer has), the totals are asked for
alone rather than lost.

Four columns are a tight fit: at the size of the card's other tables they ran
24 px past the card's edge, which cuts off what crosses it (the AN column,
measured in Chromium). They are set a size down — they then need 324 to 328 px
of a 336 px card — and sit in a box that scrolls sideways where the card is
narrower still.

**Tables wider than their card scroll; they are no longer cut off.** The same
measurement showed the population tables of the nuclear data sets doing what
the new ones would have. A card's width follows the window — three columns of
cards, two below 980 px, one below 640 px — and the card cuts off whatever runs
past its edge:

| window | card | v4.1 population table (351 px) was |
| --- | --- | --- |
| 1180 px | 372 px | whole (reaching into the card's padding) |
| 1000 px | 312 px | cut off by 39 px: no AN column |
| 390 px (a phone) | 358 px | cut off by 11 px: AN without its last digits |
| 320 px | 288 px | cut off by 81 px: no AN, AC without its last digits |

A number that has lost its last digits still reads as a number. Each of these
tables now sits in a box that scrolls sideways (`scrollableTable`); for the
nuclear ones the box reaches into the card's padding as the tables always did,
so nothing changes where they fit. A phone or a Mac shows no scrollbar until
the box is scrolled, and a table that scrolls then looks exactly like one that
is cut off — so the side with more to show is shaded.

Two things found here apply to every chromosome:

- **A genomic query's transcripts survive a re-spelling.** The record for
  m.3271del is filed as `g.3271del`; Ensembl answers `g.3273del`, the same
  deletion at the other end of a run of T's. The recoder's transcript rows were
  matched to the allele by spelling, found no match and were discarded. A
  genomic query has exactly one allele in the recoder's answer — its own — so
  the rows are kept; a name (`c.`, `p.`) can still come back as several alleles
  and is still matched by id.
- **snpEff's protein-structure contacts are not transcripts.** TP53 R213*
  carries 762 `structural_interaction_variant` rows
  (`4QO1:B_169-B_213:NM_001126114.2`), each of which was listed under "Other
  transcripts".

See `tests/mitochondrial.test.js`.

### rsID lookups

An rsID used to be handed to Ensembl's variant recoder and waited for. Measured
live, with this page's own timeouts:

| rsID | before | now |
| --- | --- | --- |
| `rs80357906` (BRCA1 5382insC) | 49.5 s, then `c.: N/A · p.: N/A · Effect: delins` | 6.5 s · NM_007294.4 c.5266dup · p.Gln1756ProfsTer74 |
| `rs113488022` (BRAF V600E) | **p.Val600Ala** | p.Val600Glu, and a note naming the other two alleles |
| `rs28934578` (TP53 R175H) | 51.8 s, then `p.: N/A · Effect: N/A` | 8.9 s · p.Arg175His |
| `rs1042522` (TP53 P72R) | 52.1 s, then `p.: N/A · Effect: N/A` | 6.1 s · p.Pro72Arg |

Three separate things were wrong.

**The wait.** Ensembl takes 5 to 50 s over an rsID. The page allows 12 s, tried
four times, and then fell back to the MyVariant search it could have started
with. MyVariant is now asked first: it says at once which alleles it files under
the rsID. The recoder keeps running in the background and is no longer needed.

**Which allele.** An rsID names a site, not an allele, and rs113488022 has
three. The one shown was the first that Ensembl listed — and Ensembl lists them
in a different order from one call to the next (`T, G, C` in one recording of
this very query, `G, T, C` in another), so the rsID everyone uses for V600E came
back as V600A or V600E at random. The alleles MyVariant holds are now ordered by
how well documented each is — ClinVar submissions, then population frequency
(`rankRsidAlleles`) — and because that is a choice made on the user's behalf,
the Variant card says so and links the others:
`rs113488022 names 3 alleles. This is the best documented one; the others are
chr7:g.140453136A>C, chr7:g.140453136A>G.`

**No transcript.** The record an rsID lands on can be one of MyVariant's
dbSNP-only ones (an rsID and a gene, nothing else), and VEP was only asked when
the recoder had supplied transcripts to pair — which, having timed out, it had
not. VEP works from the allele alone and answers in a second or two, so it is
now asked as soon as the allele is known, for every lookup; once it has
answered, the recoder is not waited for. When the recoder contributed nothing,
VEP is given 8 s from when it was asked (`API_TIMEOUT_MS.vepUnprompted`) and the
result is shown without it after that. VEP answers from Ensembl's own transcript
set when its RefSeq one fails; asked unprompted, such an answer does not
displace RefSeq rows the record already has (during an Ensembl blip
`13 32906699 BRCA2 G GCA` came out on `ENST00000544455.1` while the record's
`NM_000059.3` row went unused), and the panel says *"RefSeq transcripts
unavailable — the record's own are shown"*.

Not waiting for the recoder means it answers later — typically a second or two
after VEP, in the middle of what remains of the lookup. Its rows carry no protein
change, and arriving then they replaced VEP's: in a real browser F508del by its
g. name came out `c.1521_1523del · p.: N/A · Effect: N/A` whenever Ensembl's
recoder took 3 s rather than 1 (and a late *failure* emptied the rows
altogether). Once the rows a result is built from have been decided, the
recoder's outcome is only reported: *"answered after the result was ready — not
needed: the variant was resolved without it"*.

Two more of the same kind, found in review. The recoder's rows are at first
those of the first allele in its answer, and they were put right for the allele
the lookup chose at one point only — before the wait for VEP. Answering *during*
that wait, with VEP then giving up, it left V600A's row on V600E's page
(`g.140453136A>T`, ClinVar 13961, `c.1799T>C`) and PubMed was asked about that.
Rows are now taken for the chosen allele whenever they arrive
(`rowsForChosenAllele`), and when VEP gives up the record's own rows, which say
what the change does, are preferred to recoder rows that arrived meanwhile. And
a recoder that outlives its lookup — it can take a minute — used to write its
failure onto whichever lookup was running by then: `rs80357906`, then
`BRCA1 c.5382insC`, ended in *"Lookup could not complete … upstream outage"* for
a name that resolves, because the first lookup's recoder had just given up. A
lookup's recoder now touches nothing once another lookup has begun.

One more, from a second review: VEP answering after all in that window, from
Ensembl's own transcript set because its RefSeq one failed. Such an answer is
not allowed to displace the record's RefSeq row, and the panel says *"RefSeq
transcripts unavailable — the record's own are shown"* — but the recoder's
rows, arrived meanwhile, were what was shown: `p.: N/A · Effect: N/A` under
that sentence. They are set aside there too.

Without VEP the record's own rows are used, and there a bare `c.` from ClinVar's
list no longer displaces snpEff's row for the same transcript: ClinVar lists the
current version (NM_000546.6) beside snpEff's older one (.5), the bare row was
selected for being the MANE version, and that is where `p.: N/A, Effect: N/A`
came from.

See `tests/rsid-lookup.test.js`. Its recordings were made with the page's real
timeouts, so a request Ensembl did not answer in time replays as a timeout.

`npm test` includes real-response identity fixtures and full form/card regression
checks using LinkeDOM, with external requests mocked. It covers both PTEN input
paths, explicit transcript selection, VEP/MANE outages, BRAF V600E while the
recoder is unavailable, and every case in the sections above
(`tests/indel-identity.test.js`: thirteen end-to-end scenarios, each of which
fails on the code before its fix). LinkeDOM is a development-only test
dependency.

Deployment for this frontend fix: upload **`script.js` and `index.html` together**
to the Hostinger `/variant/` directory after merging. The HTML contains the
matching script content hash to invalidate caches. No API-handler changes or
stylesheet upload are required.

## Accepted input formats

Coordinates are interpreted as **GRCh37/hg19 by default** — that is the assembly
every resolution endpoint in this app targets (`grch37.rest.ensembl.org`), so an
hg38 position passed through unconverted would either miss or silently resolve
to the wrong locus. GRCh38 input is supported through an explicit toggle — see
[GRCh38 input toggle](#grch38-input-toggle).

HGVS is accepted in genomic, coding and protein form:

```
chrX:g.20148675dup      NM_001412.4:c.388dup      EIF1AX:p.Gln130ProfsTer3
```

So are an rsID (`rs113488022` — see [rsID lookups](#rsid-lookups) for a site
with several alleles), mitochondrial `m.` notation (`m.8993T>G`,
`NC_012920.1:m.8993T>G`), a stop written the short way (`TP53 R213*`,
`R213X`), any amino acid at a residue (`KRAS G12X`, `KRAS p.Gly12Xaa` — the
codon), and the older names ClinVar lists a variant under (`BRCA1 5382insC`,
`BRCA1 185delAG` — see [Names that are not HGVS](#names-that-are-not-hgvs)).

Pasted coordinate rows are also accepted, in the shapes people actually paste
out of VCFs, MAFs, spreadsheets and pipeline reports:

| Input | Notes |
| --- | --- |
| `X  20148674  EIF1AX  T  TG` | chrom, pos, gene, ref, alt — tabs or spaces |
| `X  20148674  T  TG` | gene column optional |
| `EIF1AX  X  20148674  T  TG` | MAF column order (Hugo_Symbol first) |
| `X,20148674,EIF1AX,T,TG` | CSV/semicolon/pipe separated, quoted cells fine |
| `X  20,148,674  EIF1AX  T  TG` | thousands separators in the coordinate |
| `X  20148674  EIF1AX  T  TG  hg19` | trailing build/zygosity columns ignored |
| `X  20148674  EIF1AX  -  G` | MAF-style `-` for an absent allele |

Parsing anchors on the chromosome/position pair wherever it sits in the row and
reads the alleles from the columns that follow. When more than two DNA-like
columns follow the position, the **last two** are the alleles — a gene symbol
that happens to spell DNA (`TTN`, `CAT`, `TAT`) is always written before them.

A row that looks like coordinates but cannot be parsed is rejected with a
message naming the expected layout. It is deliberately **not** passed through to
the `GENE p.Change` interpretation: doing so used to turn
`EIF1AX X 20148674 T TG` into the query `EIF1AX:p.X` and then report it back as
a variant that could not be found.

VCF-anchored indels are reduced to the minimal HGVS event before lookup, so
`X 20148674 EIF1AX T TG` is queried as `chrX:g.20148674_20148675insG` and
resolves to `chrX:g.20148675dup` / `NM_001412.4:c.388dup`.

See `tests/coordinate-row.test.js`.

## GRCh38 input toggle

A checkbox under the search box — **"My coordinates are GRCh38/hg38"** — lets
genomic-coordinate input (chr:g. HGVS, pasted VCF/MAF rows) be entered in
GRCh38. Unchecked is the long-standing GRCh37/hg19 default. The choice is kept
in the shareable URL as `?assembly=grch38` (also accepted: `hg38`, `38`).

How it works:

- When checked, the normalised genomic query is mapped **once, up front**
  through Ensembl's `/map/human/GRCh38/…/GRCh37` endpoint (with the GRCh37
  mirror as a failover host), and the entire pipeline then runs on the GRCh37
  coordinate exactly as if it had been typed. The mapping appears as its own
  step in the lookup progress panel.
- The mapping is **strict**: it refuses coordinates that land on a different
  chromosome (patch/scaffold), change span length, flip strand, or split into
  multiple segments — and a refused or failed mapping is a hard error, not a
  silent fall-through. An hg38 position labelled hg19 would confidently
  annotate the wrong locus, which is worse than no answer.
- An `NC_` accession declares its own assembly through its version
  (`NC_000007.13` = GRCh37, `.14` = GRCh38) and **overrides the checkbox in
  both directions** — the accession is unambiguous, the checkbox can be stale.
  `NC_` genomic HGVS of either build is converted to the chr form and, when
  GRCh38, lifted the same way.
- Transcript- and protein-level input (`NM_…:c.…`, `GENE:p.…`, gene-only) has
  no assembly and is untouched by the checkbox.
- Because the lifted input pins down both builds' positions, the GRCh38 start
  is handed to the gnomAD v4 proxy as its `pos38` hint, skipping the
  server-side liftover round-trip for that variant.

Only positions are remapped; the event description (`A>T`, `del`, `insG`, …)
is carried over byte-for-byte. Helpers: `splitGenomicHgvsPositions`,
`ncGenomicToChr`, `mapGrch38GenomicToGrch37` in `script.js`; unit tests in
`tests/genomic-coordinates.test.js`, browser coverage in
`tests/browser-smoke.js`.

## Gene map

The top of the results shows an Ensembl exon map in 5′ to 3′ transcript order. Variant queries use the resolved GRCh37 coordinate. Gene-only queries show Ensembl's current GRCh38 canonical transcript. The map uses the selected Ensembl transcript when that version is available and labels the canonical model when it is used. [Ensembl transcript lookup](https://rest.ensembl.org/documentation/info/lookup)

If the primary GRCh37 lookup fails, the map tries the Ensembl GRCh37 archive for the transcript and protein domains. The transcript label identifies the archive when it is used. [Ensembl GRCh37 archive](https://grch37-archive.rest.ensembl.org/)

The protein track shows Pfam, SMART, and PROSITE domains for the mapped translation. A solid arrow marks residues mapped from coding exons. Inline exon and domain labels prioritize features at the query when space is tight. The legend below the track lists the annotated domains, residue ranges, and source links. The map loads alongside the existing results. [Ensembl protein features](https://rest.ensembl.org/documentation/info/overlap_translation)

For a query entirely within an intron between coding exons, a dashed line and open diamond mark where the exons join. The label names the two flanking amino acids or, when the junction splits a codon, the amino acid that codon encodes. This marker shows the reference transcript's structure. It makes no prediction about splicing or protein changes and does not count as a domain overlap. Untranslated positions still appear on the genomic track alone.

## Upstream reliability and the lookup progress panel

Every nomenclature lookup depends on `grch37.rest.ensembl.org`. That host
intermittently returns 500/503 and has been measured taking **20-40 seconds** to
answer a cold `variant_recoder` or `vep` query.

The variant recoder now **fails over to `rest.ensembl.org`** when the GRCh37
mirror is unwell (transport errors and retryable 5xx only — a 4xx is a real
answer and is not shopped around). The main host's coordinates are GRCh38, so
candidate conversion reads the assembly off the RefSeq chromosome accession
version (`NC_000007.13` = GRCh37, `.14` = GRCh38) and lifts **only** GRCh38
candidates back to hg19. This assembly check also fixed a latent bug: the
GRCh37 mirror's substitution candidates were previously *always* passed through
the hg38→hg19 liftover, and Ensembl's `/map` does not error when handed a
coordinate from the wrong assembly — it silently returns a position hundreds of
kb away. A GRCh38 candidate the client-side helper cannot lift (indels; the
helper handles substitutions only) is dropped rather than carried forward
mislabelled as hg19.

The failover is for **transcript-level queries only** (`recoderHostsFor`). A
chromosomal coordinate means nothing without its assembly, every genomic query
that reaches the recoder is GRCh37, and the main host reads the same numbers as
GRCh38 — another locus — without complaint: asked for `chr9:g.21971058del` it
returns SPDI `NC_000009.12:21971057:C:`, which the candidate conversion would
then "lift back" to `chr9:g.21971057C>-`, the deletion of a different base. So
a genomic query fails over to nobody, and with the mirror down the lookup
reports an outage. The mitochondrion, whose sequence is the same in both
assemblies, still fails over.

Nor does a name on one of **Ensembl's own transcripts or proteins** fail over
to the main host. Those have another version on each assembly, and the host
reads a name on the version it has, whatever version the name gives:
`ENST00000288602.6:c.1799T>A` — BRAF V600E on GRCh37's version 6 — is read
there on version 12, where that position is another base, and with the mirror
down the lookup said *"names a reference base that is not there:
ENST00000288602.6 has C at that position, not T"*. (Where the base happened to
agree it would have been another variant.) RefSeq accessions name the same
sequence under the same version on both hosts and fail over as before.

When Ensembl has not answered an accessioned name within 2.5 s — or has failed
outright — the recoder also asks **NCBI Variation Services**
(`api.ncbi.nlm.nih.gov/variation/v0`, CORS-open, independent infrastructure), and
the first usable answer is taken. It used to be asked only after both Ensembl
hosts had failed, four 12 s attempts later: `NM_007294.4:c.68_69del` (BRCA1
185delAG) waited 53 s for an answer NCBI gives in one. Ensembl still goes first
and is preferred when it is prompt, because its answer carries transcript rows.
`/hgvs/{query}/contextuals` places the variant as a SPDI, and
`/spdi/{spdi}/all_equivalent_contextual` remaps it to the GRCh37 `NC_`
chromosome placement. The scope is deliberately narrow — accessioned nucleotide
HGVS only (`NM_/NC_/NG_/NR_` with `c./g./n.`); gene-symbol and protein queries
still need Ensembl. NCBI's contextual SPDIs are VCF-anchored ("TAAT→T" for a
deletion), so they are trimmed to the minimal event in **both** trim orders
(`minimalSpdiForms`) — in a repeat region the order decides which flank
survives, and MyVariant indexes only its normalised form — and fed into the
existing candidate-conversion path as a recoder-shaped response with no
transcript nomenclature. The progress panel says "variant placed by NCBI
Variation Services — Ensembl had not answered" rather than pretending Ensembl
did. Once NCBI's answer has been taken, Ensembl's remaining attempts are called
off (`shouldStop` in `fetchWithRetry`): nothing reads their answer, and a
service slow enough to be overtaken should not be asked three more times.

### The reference bases have a second source

Whatever reads the GRCh37 reference — confirming an allele, left-aligning a
row's alleles, finding the allele's other MyVariant records, and deciding
whether a spelling is left-aligned before Ensembl's protein name for a
reverse-strand in-frame indel is shown — read it from one place, Ensembl's
`/sequence/region`. That service fails on its own at times: HTTP 500 for every
region, or answers that take 4 to 8 s (longer than an identity check waits),
while the recoder and VEP go on answering. Everything above then went without:

| `X 20156693 EIF1AX C CAGATTCATTCTCATTCTTACCCCTGCGTCT` | with the reference | without it |
| --- | --- | --- |
| Confirm allele | "chrX:g.20156694_20156723dup is the same allele as the input" | "not confirmed — reference sequence unavailable" |
| p. | p.Arg12_Ser21dup | N/A — "protein change not shown: … no name could be had for it written that way" |

`fetchGrch37ReferenceSequence` now has a second source: the UCSC Genome
Browser's API (`api.genome.ucsc.edu/getData/sequence?genome=hg19`, CORS-open,
independent infrastructure). hg19 is GRCh37's primary assembly base for base;
the one difference is in naming the mitochondrial genome, where GRCh37's (the
rCRS) is UCSC's `chrMT`, not its `chrM`. Ensembl goes first; UCSC is asked when
Ensembl fails or has not answered after 1.5 s, and the first of the two to give
the bases is taken — the same arrangement as the recoder's with NCBI. What UCSC
sends is checked to be the stretch asked for (assembly, chromosome, start, end,
length) before it is used, and both share the one deadline the read had before.

With no reference from either, nothing changes: the allele is "not confirmed",
and a reverse-strand protein name that could not be checked is still not shown.
That is deliberate — Ensembl's name for a spelling that is not left-aligned is
wrong often enough (`KRAS c.34_36dup` came out as another variant) that a
missing name is the better answer. See `tests/reference-source.test.js`.

### When Ensembl's GRCh37 service is down: its archive

Every lookup needs Ensembl's VEP for what a variant does on each transcript,
and a variant nobody else holds a record of cannot be shown without it. VEP was
asked of one host. On a day `grch37.rest.ensembl.org` answered HTTP 500 from
every endpoint — `/info/ping` included; a browser reports that as a *network
error*, because the error page carries no CORS header — `17 7576910 TP53 G GGT`
ended in *"Lookup could not complete: Resolve nomenclature · Ensembl,
Consequences · Ensembl VEP did not respond"*.

Ensembl keeps an archive of the same services for the same assembly,
`grch37-archive.rest.ensembl.org` (release 99, of January 2020), on other
machines. It went on answering, and the gene map already falls back to it. For
a **genomic allele**, `fetchVepHgvsHg19` now asks it when the current service
fails (a transport error or a 5xx, after its retries), or has not answered
after 10 s, and takes the first of the two to answer (`answerFromEither`). The
row above comes back as `NM_000546.5:c.934_935dup`, `p.Ser313ProfsTer33`,
`frameshift_variant`.

What the archive names is said to be the archive's:

- Its transcripts are in the versions of 2020, and none is flagged MANE Select.
  A row that is another version of the MANE Select transcript (`NM_000546.5`,
  where MANE Select is `NM_000546.6`) is **not** labelled "(MANE Select)". It is
  the row shown, though — the latest version first, where the archive has
  several — rather than whichever RefSeq accession is lowest
  (`markManeTranscripts`, `maneSelectVersion`).
- The card says so under the transcript: *"Named by Ensembl's GRCh37 archive
  (release 99, 2020): the current Ensembl service did not answer. NM_000546.5
  is another version of the MANE Select transcript, NM_000546.6: where the two
  versions differ, so does the numbering."*
- The panel's VEP step is `▲`: *"answered by Ensembl's GRCh37 archive (release
  99) — the current service did not answer; transcript versions are the
  archive's"*.

How far the archive's names agree with the current service's was measured: the
49 questions about an allele that the test recordings hold the current
service's answer to were put to the archive, and its rows compared with the
current ones on the same accession, versions aside. Of 145 RefSeq rows, 143
give the same coding position. The two that do not are the two ways an older
annotation can differ:

- **A transcript the archive counts a base off.** PTEN's `NM_000314.6` differs
  from GRCh37 by one base in its 5′ UTR, and the VEP of that release names
  `chr10:g.89725116del` `c.1101del` on it — `c.1100del` on `NM_000314.4`, on
  Ensembl's own transcript, and (NCBI, the current service) on `NM_000314.8`.
  VEP flags such a row itself (`refseq_match`: `rseq_5p_mismatch`,
  `rseq_cds_mismatch`), and a row so flagged is **left out** of the archive's
  answer (`archiveRowReliable`); if none that names a coding change is left,
  Ensembl's own transcripts are asked for instead. A mismatch after the coding
  sequence — most are the poly-A tail — moves no coding position and is kept.
- **A version that is numbered differently.** MUTYH's `NM_001048171.1` starts
  its coding sequence elsewhere than `.2` does: `c.494A>G`, `p.Tyr165Cys` there
  is `c.452A>G`, `p.Tyr151Cys` on the later version. That is right for the
  version named, which is why the card names the version and says the
  numbering can differ.

The effect is the archive's too: at the end of an exon its VEP says
`inframe_insertion` where the current one says `inframe_insertion,
splice_region_variant`. (And on a reverse-strand transcript it names an
in-frame insertion the same however it is written, where the current one does
not — see *One allele, one protein name*; the left-aligned question is still
put, to both.)

What is and is not put to the archive:

| | asked of the archive? |
| --- | --- |
| a genomic allele (`17:g.7576910_7576911insGT`, `MT:g.8993T>G`) | yes — a chromosomal position means the same in both |
| a name on an Ensembl transcript (`ENST00000288602.6:c.1799T>A`) | yes — GRCh37's Ensembl transcripts are the same in both, version for version |
| a name on a RefSeq transcript, a gene symbol or a protein | no — the archive has none of the newer RefSeq versions and would refuse names the current service reads. These are placed by NCBI Variation Services or MyVariant as before, and the *allele* they come to is then put to the archive |

A **refusal** by the current service (HTTP 400: a wrong reference base, an
unreadable insertion) is its answer, and the archive is not asked. A refusal by
the archive is not taken for an answer: with the current service down it is
still reported as the outage it is.

Ensembl's variant recoder is not asked of the archive (release 99 answers in
another shape, and reads names on older versions). For a genomic input that
costs only the re-spelling — a duplication stays written as the insertion that
was entered. The GRCh38 box's coordinate mapping tries the archive as a third
host (`ENSEMBL_MAP_HOSTS`). With the archive down as well, a lookup that needs
VEP ends in the outage message it always did. See
`tests/ensembl-archive.test.js`.

The app previously made a single attempt behind a 6-7 second deadline, so a
slow or unwell upstream produced:

> Variant not found. Please verify the genomic coordinate and reference allele.

— which blames the user's input for an outage, and sends them to re-check a
coordinate that was never wrong.

Two changes address this:

- **`fetchWithRetry`** wraps `fetchWithTimeout` with bounded retries and
  exponential backoff plus jitter. Transport errors and retryable statuses
  (408, 425, 429, 500, 502, 503, 504) are retried; 4xx is not, because a 404
  from MyVariant.info is a real answer — it holds no record for many indels.
  Per-attempt deadlines were raised to match measured latency (recoder 12 s,
  VEP 20 s, MyVariant 10 s). See `tests/fetch-retry.test.js`.

- **The lookup progress panel** (`LookupProgress` in `script.js`, `.lookup-progress`
  in `style.css`) replaces the single mutable status line. It shows what the
  input resolved to — gene, genomic/coding/protein HGVS, effect, assembly — and
  one row per upstream source with its state, timing and retry count.

The panel distinguishes three outcomes that used to look identical:

| Glyph | State | Meaning |
| --- | --- | --- |
| `●` | ok | the source answered and had data |
| `◍` | empty | the source answered and holds no record — routine for indels |
| `✕` | fail | the source did not answer (status, timeout or network error) |

The final error message is derived from that record, so an Ensembl outage now
reads "…did not respond. This is an upstream outage, not necessarily a problem
with your variant — please retry in a moment" rather than blaming the
coordinate.

## ClinVar submissions and cited literature

`GET /api/clinvar-variant?id=2774649` returns the existing germline, somatic clinical-impact, oncogenicity, and per-condition somatic fields. It also returns the VCV accession and retrieval metadata under `record` and individual SCVs under `submissions`. Each SCV retains its submitter, classification type, condition, criteria, evaluation date, and comments. PubMed IDs retain the SCV and XML location that supplied them. Citations from the classification or observation can contribute to the variant literature lookup. The assertion-method and general citations remain available with the submission. [ClinVar VCV schema](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/xsd_public/ClinVar_VCV_2.6.xsd)

The ClinVar card groups SCVs by assertion type and submitted condition set under **Submission evidence**. It displays ClinVar’s aggregate participation flag on each SCV when available. The PubMed card adds cited papers in its variant panel. `GET /api/pubmed?pmids=12826609,30224644` accepts up to 20 comma-separated PMIDs in a separate lookup mode. The card reuses variant-search records and requests missing metadata for up to 40 distinct cited PMIDs per lookup. It reports unavailable or omitted metadata and retains the original citation links. Both AI actions reuse the same data regardless of which sections are open.

The regression case is TP53 `NM_000546.6:c.709A>T` (p.Met237Leu), VCV002774649. The Color Health submission describes different results from yeast transactivation, human-cell growth suppression, and proliferation assays. Its wording and citations are preserved as a submitter interpretation. [ClinVar record](https://www.ncbi.nlm.nih.gov/clinvar/variation/2774649/)

## TP53 backend (Vercel)

`POST /api/tp53` accepts a versioned transcript change and a genomic allele with an assembly. This example queries M237L in GRCh37.

```json
{
  "gene": "TP53",
  "protein": "p.Met237Leu",
  "cdna": "NM_000546.6:c.709A>T",
  "genomic_allele": { "assembly": "GRCh37", "chrom": "17", "pos": 7577572, "ref": "T", "alt": "A" }
}
```

A versioned genomic HGVS such as `NC_000017.10:g.7577572T>A` also carries the assembly. A chromosome-based HGVS requires the separate `assembly` field. MutationView often omits reference bases for indels. Those rows can match through an exact versioned cDNA change. The coding sequences of NM_000546.5 and NM_000546.6 are identical across 1,182 bases, so those versions are compatible for coding SNVs. Other transcript versions require exact agreement. [NM_000546.5](https://www.ncbi.nlm.nih.gov/nuccore/NM_000546.5), [NM_000546.6](https://www.ncbi.nlm.nih.gov/nuccore/NM_000546.6)

The response reports `selection`, `matches` with match types, and `omitted_match_count`. A unique exact record supplies the allele-specific summary, including occurrence counts and splice predictions. Same-protein, same-codon and coordinate matches provide context. Multiple exact candidates produce an ambiguous selection. The card separately labels the Mathe structure-based computational prediction, which was trained on Kato's assay data. [Structure-based method](https://tp53.cancer.gov/dt_method)

### TP53 assay comparison

When MutationView has assay evidence for a matched protein change, the collapsed **Assay comparison** shows the available Kato yeast reporter values, Kakudo Saos-2 reporter and apoptosis values, and NCI cellular functional classifications. Each study lists its endpoint and units. Identical observations across alleles that encode the same protein change appear once. If records disagree, the table retains each value and its source records. Both AI paths receive the comparison even when the section is closed. [MutationView r21](https://tp53.cancer.gov/static/data/MutationView_r21.csv), [NCI TP53 data dictionary](https://tp53.cancer.gov/help)

The published index contains all three Giacomelli Z-scores for 7,840 protein changes. The card retrieves them when MutationView identifies the matching protein change. The assays use an Arg72 backbone. RefSeq NM_000546.5 and NM_000546.6 encode Pro72, so the index excludes residue 72. The Kotler lookup covers 1,312 nonsynonymous single-base constructs on a wild-type backbone in residues 102–292. A Kotler score requires a unique exact allele match and agreement on the protein change. [Giacomelli et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC6168352/), [Kotler correction](https://pubmed.ncbi.nlm.nih.gov/30193102/)

The panel shows text labels, colors, and reference ranges for the Kato eight-promoter median, the WT nutlin-3 and null etoposide screens used by NCI, and the corrected Kotler H1299 relative fitness score. The labels describe activity in each assay. Individual promoter measurements, Kakudo results, and the p53-null nutlin-3 score appear as raw values. [NCI TP53 data dictionary](https://tp53.cancer.gov/help), [ClinGen TP53 rules v2.4](https://erepo.clinicalgenome.org/cspec/ui/svi/doc/135637581?version=2.4.0)

| Study | Source |
| --- | --- |
| Kato 2003 | The NCI TP53 Database r21 yeast dataset is curated into MutationView. For `M237L`, the eight reporter values run from 6.6% to 78.2% of wild type, with a median of 40.6%. [NCI data](https://tp53.cancer.gov/static/data/FunctionIshiokaDownload_r21.csv) |
| Kakudo 2005 | NCI curates the human Saos-2 reporter measurements and sub-G1 apoptosis readout as percentages of wild-type p53 activity. [Article](https://pubmed.ncbi.nlm.nih.gov/15781620/) · [NCI TP53 data dictionary](https://tp53.cancer.gov/help) |
| Giacomelli 2018 | The three screen scores in Supplementary Table 3 agree with their CC0 MaveDB records. [Publisher table](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41588-018-0204-y/MediaObjects/41588_2018_204_MOESM6_ESM.xlsx), [WT nutlin-3](https://mavedb.org/score-sets/urn%3Amavedb%3A00000068-a-1), [null nutlin-3](https://mavedb.org/score-sets/urn%3Amavedb%3A00000068-b-1), [null etoposide](https://mavedb.org/score-sets/urn%3Amavedb%3A00000068-c-1) |
| Kotler 2018 | The corrected GEO Table S3 supplies the original construct numbers and the exact coding changes. The builder checks each construct against the RefSeq coding sequence and confirms the corrected score against the CC0 MaveDB record using the documented 101-residue offset. [GEO data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE115072), [MaveDB score set](https://mavedb.org/score-sets/urn%3Amavedb%3A00000059-a-1), [Correction](https://pubmed.ncbi.nlm.nih.gov/30193102/) |

Sources checked November 24, 2026.

To regenerate the bundled index, run `python3 scripts/build-tp53-assay-scores.py /path/to/input-cache` with Python 3.10+ and `openpyxl`. The builder downloads missing inputs, checks the source licenses and sequence mappings, and compares each retained value with MaveDB before writing `api/_tp53-published-scores.js`. The deployed API reads the bundled index.

### Dataset source links

The backend loads the dataset directly from the NCI TP53 database's CSV files under
`https://tp53.cancer.gov/static/data/` (e.g. `MutationView_r21.csv`). It does **not**
use the `view_data?bq_view_name=*` URLs, which render HTML pages rather than CSV.

To survive release bumps (r21 → r22 → …), the proxy first scrapes the current-release
CSV links from the download page `https://tp53.cancer.gov/get_tp53data`; if that can't
be reached it falls back to the hard-coded r21 URLs. If a refresh fails but a dataset
was previously loaded, the last-good copy keeps being served instead of erroring.

### Optional env var override

Set this in Vercel Project Settings → Environment Variables:

- `TP53_MUTATION_DATASET_URL` = a direct CSV URL that takes priority over discovery and the built-in list.

If not set, the function discovers the current release and falls back to the built-in URLs.

### Troubleshooting mode

Pass `debug: true` in the POST body to receive:
- normalized protein query value used for matching
- dataset fetch/download attempt log (`dataset_attempts`)
- sample protein values parsed from rows

## Release smoke check

After the Vercel update and the Hostinger copy of `index.html`, `script.js`, and `style.css`, run the command below from the release checkout. It uses the same Playwright and Chromium setup as `tests/browser-smoke.js`.

```sh
CHROMIUM_PATH=/path/to/chromium npm run test:release
```

To check a different deployment, pass its URL after `--`. The check verifies the hosted asset references and bytes, searches the rendered site for `NM_000546.6:c.709A>T`, and requires MutationView record 3082 and the expected TP53 and ClinVar evidence sections.

## Optional OpenRouter AI review

This repo includes an optional AI interpretation endpoint at `api/ai-review.js`. The webpage adds a bottom "Optional AI Review" card after a variant lookup. The card does not send data automatically; users choose a model and click **Run AI review** to send the retrieved annotation, transcript, FDA companion-diagnostic, and clinical-trial context to the backend proxy.

### Endpoint

- `POST /api/ai-review`
- Requires the Vercel environment variable `OPENROUTER_API_KEY` (unless the caller supplies their own key — see BYO-key below).
- Available model choices are kept in sync between the frontend selector and backend allowlist: `openai/gpt-6-luna` (default), `openai/gpt-5-mini`, `openai/gpt-5-nano`, `openai/gpt-oss-120b`, `anthropic/claude-haiku-5.5`, `google/gemini-2.5-flash-lite`, `google/gemini-3.1-flash-lite`, `deepseek/deepseek-v4-flash`, `deepseek/deepseek-v4-pro`, `qwen/qwen3.7-flash`, `minimax/minimax-m2.7`, and `nvidia/nemotron-3-super-120b-a12b:free`. The list favors cheap models with a 1M-token window because review contexts are input-heavy (hundreds of thousands of tokens for rich genes); `gpt-oss-120b` has a 131k window and cannot take the largest payloads. The `:free` Nemotron route costs nothing but is served by third-party free-tier providers whose data-use terms differ from paid routes — check OpenRouter's provider policy before relying on it for sensitive context.
- JSON payload:

```json
{
  "model": "openai/gpt-6-luna",
  "context": {
    "submitted_variant": "BRAF V600E",
    "tumor_type": "melanoma",
    "gene": "BRAF"
  }
}
```

The endpoint prompts OpenRouter for three independent assessments in strict JSON. These are germline pathogenicity with the relevant condition, somatic oncogenicity with the ClinGen/CGC/VICC evidence criteria applied (see the evidence table below), and tumor-specific clinical significance. Clinical significance uses AMP/ASCO/CAP Tier I through IV and levels A through D where applicable. A missing tumor type returns insufficient disease context with the tier unassigned. The site displays resistance and lack-of-benefit findings with their biomarker, disease and evidence alongside therapies, trial leads, and limitations. Older clients receive the flat pathogenicity and AMP tier fields derived from the structured assessment. [AMP/ASCO/CAP clinical significance guidance](https://pubmed.ncbi.nlm.nih.gov/27993330/) · [ClinGen somatic oncogenicity guidance](https://pubmed.ncbi.nlm.nih.gov/35101336/)

AI output is intended for research and education only and must be verified against current FDA labeling, guidelines, curated databases, and trial eligibility criteria before clinical use.

### ClinGen/CGC/VICC oncogenicity evidence table

Under the summary, the review card shows the evidence behind the somatic classification: the SOP's table of criteria with the ones the review applied highlighted, and the point total marked on the scale of classification ranges (Benign ≤ −7, Likely benign −6 to −1, Uncertain significance 0 to 5, Likely oncogenic 6 to 9, Oncogenic ≥ 10). The source is Horak et al., *Genet Med* 2022;24:986-998 ([PMID 35101336](https://pubmed.ncbi.nlm.nih.gov/35101336/)).

The work is split three ways, so that nothing on screen rests on the model's arithmetic:

1. **The model names the criteria.** `somatic_oncogenicity.evidence_codes` in the JSON schema is a list of `{ code, strength, evidence }`: one entry for each criterion the queried variant meets, `strength` only where a criterion is applied below its listed strength, and `evidence` the finding that meets it. The prompt lists all seventeen criteria with their definitions, their points and the rules for combining them.
2. **The backend scores them.** `normalizeReview()` replaces the model's list with `somatic_oncogenicity.scoring`:

   ```json
   {
     "criteria": [
       { "code": "OS2", "strength": "Moderate", "points": 2, "downgraded_from": "Strong", "evidence": "…" },
       { "code": "OS3", "strength": "Strong", "points": 4, "downgraded_from": null, "evidence": "…" }
     ],
     "not_counted": [
       { "code": "OM1", "reason": "OM1 cannot be applied together with OS3.", "evidence": "…" }
     ],
     "total_points": 6,
     "classification": "Likely oncogenic",
     "agrees_with_classification": true
   }
   ```

3. **The page draws it.** `buildOncogenicityEvidence()` in `script.js` builds the scale, the table and a list of the applied criteria with the model's evidence for each. The table's HTML lives in the page; the response only says which cells to mark and where the total sits.

What the backend decides (`scoreOncogenicityEvidence()` in `api/_oncogenicity-criteria.js`):

- **Points.** Very Strong 8, Strong 4, Moderate 2, Supporting 1, negative for a benign criterion. A criterion counts once, however often the model lists it.
- **Strength.** The SOP lets a curator apply six criteria at a lower strength — OVS1, OS2, OM1, OM2, OM4 and SBS2 — and those take the points of the strength the model states. A lower strength on any other criterion means the criterion is not fully met, so it is not counted. A strength above the criterion's own is read as the criterion being met, at its listed strength.
- **Combinations the SOP rules out.** OM1 with OS1 or OS3; OM2 with OVS1; OM3 with OM1 or OM4; OM4 with OS1, OS3 or OM1. The hotspot criteria (OS3, OM3, OP3) and the frequency criteria (SBVS1, SBS1) are tiers of one measurement, so only the strongest listed counts, and OP4 (absent from controls) is not counted beside SBVS1 or SBS1. A criterion is ruled out by anything the review lists as met, including a criterion that is itself ruled out, because the SOP's wording is "cannot be used if OM1 is applicable".
- **Codes that are not criteria.** An ACMG/AMP germline code such as PM2, or a misspelling, is listed as not counted.
- **Left to the model.** The SOP allows OS3 or OS2 beside OS1 only for evidence about the particular nucleotide change. That cannot be checked from the codes alone, so the prompt states the rule and the combination is counted as given.

Everything that is not counted is returned with its reason and shown under the table as "Listed by the review but not counted", so a dropped criterion is visible instead of silently missing from the total.

Design decisions worth knowing before changing this:

- **The SOP's overview figure is not the full list.** That figure (the table most people know) is captioned "not all criteria are listed": it leaves out OM1, OM2 and OP2. The page shows all seventeen, so the marked cells always add up to the marked total. OM1 sits in Functional Data and OM2 in Predictive Data, where the ACMG/AMP table puts their germline counterparts, and OP2 has an added "Tumor Type" row.
- **The model's classification is not overwritten.** When the points give a different classification, `agrees_with_classification` is `false` and the page shows a note with both, since the disagreement is what a reader most needs to see. "Insufficient evidence" is this site's label and not an SOP class, so it counts as agreeing with a total in the Uncertain significance range.
- **`scoring` can be `null`,** and then nothing is drawn: a reply with no `evidence_codes` list (a model that ignored the field), or a review that reports Insufficient evidence and listed no criterion. A review of Uncertain significance with an empty list is drawn, at 0 points.
- **The scale is drawn from −12 to +14.** A total beyond either end is pinned to that end with its real number on the label.
- **A criterion counts even when the model gives no finding for it.** The scoring cannot judge evidence, only combinations, so the list under the table prints each applied criterion beside the finding the model gave, and says so where it gave none.
- **Colour is never the only signal.** Applied cells carry a tick and their signed points, the bands are labelled with their names and ranges, the total is written out, and the scale has a text alternative. On a narrow screen the table scrolls sideways inside its own box, with the row labels kept in place and a line above the table saying that it scrolls.

`script.js` is a classic script and cannot import the backend table, so it repeats each criterion's row and column. `tests/ai-review-oncogenicity.test.js` fails when the two copies disagree. It also checks the scoring against the paper's own worked examples (BRAF p.Gly469Glu: OS2 + OP1 + OP3 + OP4 = 7 points, Likely oncogenic; KRAS p.Arg164Gln: SBS2 at Supporting strength + OP1 = 0 points, Uncertain significance), every exclusion above, and the rendered markup.

Copy-the-prompt mode carries the same criteria and asks for the codes, strengths, points and total in its somatic section. No table is drawn there, because the answer is read in the user's own chat.

### Abuse protection for the owner's key

The proxy protects the owner's `OPENROUTER_API_KEY` from being drained by anonymous callers. Every layer is **graceful** — it stays off until its environment variables are set, so the site keeps working before you provision anything:

- **Function duration:** `vercel.json` sets `maxDuration` 300s for `api/ai-review.js` (the Hobby-plan ceiling with Fluid Compute enabled) and the handler stops waiting for the model at 290s, so slow models on large contexts return this handler's own error rather than a platform timeout. See [How long a review may take](#how-long-a-review-may-take).
- **Per-request caps (always on):** the completion is capped at `max_tokens` 8000, the serialized context is capped at 1,500,000 characters, user notes to 4,000 chars, and request bodies over ~4 MB (just under Vercel's serverless request-body ceiling) are rejected with `413`. These bound the cost of any single call. The context clamp is generous because rich genes assemble very large payloads (e.g. HER2/ERBB2 amplification ≈ 957 KB, almost all openFDA label text). To keep such payloads under the ceiling, the frontend caps the openFDA **record count** (first 40) for the AI query while keeping each record's **full** `indications_and_usage` text; when records are dropped, an `openfda_records_truncated` note is added to the context so the model knows the list was capped. If the serialized context still exceeds the cap, the proxy first removes whole openFDA label records and reports the number omitted. It returns a size error if the remaining context is too large to include intact. Large contexts may still exceed some models' windows.
- **Origin allowlist:** browser requests are restricted to the live site plus test hosts. Defaults: `https://drdoubleb.com`, `https://www.drdoubleb.com`, `https://variant-search-for-chat-gpt.vercel.app`, and this project's own previews (`variant-search-for-chat-gpt-*.vercel.app`) — a bare `*.vercel.app` was previously allowed, which admitted *anyone's* Vercel deployment. Override with `AI_ALLOWED_ORIGINS` (comma-separated; entries may embed `*` wildcards that match within one DNS label; a bare `*` disables the check). Requests with no `Origin` header (curl, server-to-server) are allowed through to the other layers.
- **Cloudflare Turnstile:** set `TURNSTILE_SECRET_KEY` to require a bot-challenge token (`turnstile_token` in the body) on owner-key requests. Unset → skipped.
- **Rate limiting (Upstash Redis):** set `UPSTASH_REDIS_REST_URL` and `UPSTASH_REDIS_REST_TOKEN` to enable per-IP and a global daily circuit breaker. Defaults: `AI_RL_IP_PER_MIN` 12, `AI_RL_IP_PER_DAY` 120, `AI_RL_GLOBAL_PER_DAY` 1500. On limit, returns `429` (per-IP) or `503` (global daily) with a `Retry-After` header. Unset → skipped.

### How long a review may take

A review waits on a language model, and a reasoning model reading a large context can need minutes. Three limits bound that wait, and they have to stay in this order:

| Limit | Value | Where |
| --- | --- | --- |
| The model's budget: how long the handler waits for OpenRouter, counted from the start of the invocation | 290 s | `TIMING.upstreamBudgetMs` in `api/ai-review.js` |
| The function's limit: when Vercel stops the function (the Hobby ceiling with Fluid Compute; 800 s on Pro) | 300 s | `maxDuration` in `vercel.json` |
| The page's deadline: how long the browser waits for the whole response | 330 s | `API_TIMEOUT_MS.aiReview` in `script.js` |

The page's deadline used to be 60 s while the other two were raised to 290 s and 300 s. Every review that needed longer than a minute therefore ended as `Request timed out after 60000ms`. That message came from the page's own timer and not from Vercel, and the server went on to finish the review, and to pay for it, with nobody waiting for the answer. `tests/ai-review-request.test.js` now checks the three against each other, so one cannot be changed without the others.

**Keeping the connection alive.** A connection that carries nothing for about a minute is liable to be dropped along the way: proxies commonly close one after 60 s, and WebKit has a history of doing so itself (WebKit bugs [163814](https://bugs.webkit.org/show_bug.cgi?id=163814) and [54755](https://bugs.webkit.org/show_bug.cgi?id=54755)). So when the model has been working for 15 s (`TIMING.heartbeatMs`), the handler starts the response, with status 200 and the headers, and writes one newline every 15 s until the result is ready. JSON may be preceded by whitespace, so the body is still a single JSON document.

Two things follow from starting the response early:

- **A status code is final once sent.** An outcome that arrives after the first heartbeat cannot change it, so a failure is then a `200` whose body is `{ "error": …, "detail": … }`. The page reads the outcome from the body (it always treated a body with `error` as a failure), and the handler logs `[ai-review] 502 reported in a 200 body: …`, because the status in Vercel's logs no longer shows such a failure. Anything decided before the first heartbeat keeps its own status code. OpenRouter works the same way: it answers `200` as soon as a provider accepts the request and reports a later failure in the body, which the handler now reads as a failure (it used to come out as "the model returned an empty response").
- **The headers arrive long before the review.** The page's deadline therefore covers the body as well. `fetchAiReview()` keeps its own timer instead of using `fetchWithTimeout()`, whose timer stops when the headers arrive. A copy of the page from before this change, which still has the 60 s timer, stops timing out for the same reason once the heartbeat reaches it: its timer ends at the first one.

**What the reader sees.** While a review runs, the card shows what it is waiting for, a clock, and a Cancel button. Under a finished review one line says how long the model took and how many tokens it read and wrote (`usage` from OpenRouter), since the size of the context and the amount of reasoning are what decide the duration. Each way of not getting an answer has its own message:

| What happened | Message |
| --- | --- |
| The model was still working at 290 s | this site's time limit for a review ran out — try a faster model, less supporting data, or "Copy prompt" |
| The connection between the server and OpenRouter broke | the connection to OpenRouter was lost after N seconds, with Node's reason code |
| OpenRouter reported an error inside a `200` | OpenRouter request failed, with the provider's message and code |
| The connection between the page and the server broke | the connection to the review service was lost after N s |
| Nothing came back in 330 s | no answer; the connection was probably lost |

**Cancel stops the wait, not the model.** The handler does not learn that the reader has gone, so it waits for the completion as before and the run is billed like any other; the card says so when a run is cancelled after it was sent. Making Cancel stop the charge would take two things: `"supportsCancellation": true` for the function in `vercel.json`, so that the handler is told, and a streamed request to OpenRouter (`stream: true`), the only kind it documents as stopping, bill included, when the connection is aborted, and then only for the providers that support it. Neither is done here.

**If a review still takes too long,** the time goes to the model and not to this site: the cures are a faster model, a smaller context, or less reasoning (OpenRouter's `reasoning.effort` request field, which this proxy does not set, so each model uses its own default).

### Why AI reviews fail, and the token budget

`max_tokens` is shared with the model's **reasoning** tokens on reasoning models (`gpt-*`, `deepseek-v4-*`, `qwen3.7-flash`). A model that thinks for 1,500 tokens has only the remainder left for the answer, so a low cap makes the JSON stop mid-array — or come back empty when reasoning consumes the whole budget. That is why the cap is 8000 rather than 3000, and why the same variant can succeed on one model and fail on another.

The proxy now separates the causes instead of surfacing a raw parser message like `Expected ',' or ']' after array element in JSON at position 4348`:

| Condition | Message |
| --- | --- |
| `finish_reason: 'length'` | ran out of output tokens — try another model or a smaller context |
| empty content | spent its whole budget on internal reasoning |
| no `{` in content | replied with text instead of JSON |
| unbalanced `{...}` | JSON response was incomplete or malformed |

Both prompts also **restate their output format after the context payload**. The payload can be hundreds of thousands of tokens, so a format instruction placed before it is far from the end; restating it last keeps weak models from drifting into prose. `tests/ai-review-response.test.js` covers the failure branches and `tests/ai-review-prompt.test.js` pins the ordering.

### Bring-your-own key (BYO-key)

Callers may supply their own OpenRouter key as `openrouter_api_key` in the POST body (format `sk-...`). BYO-key requests pay their own cost, so they **bypass Turnstile and the rate limiter** (a useful valve when the shared key or a user's own balance runs out). A malformed key returns `400`. The success response includes `used_user_key: true|false`.

### Copy-the-prompt mode

Send `{ "mode": "prompt", "context": { ... } }` to receive the fully assembled prompt (`{ prompt, model }`) without calling any model — this powers the "copy prompt" button so users can paste it into their own LLM. It requires no key and incurs no cost (origin-checked only).

Because a person pasting the prompt into a general chat LLM wants the readable answer (not the strict JSON the site parses into cards), this mode returns a **separate, self-contained prompt** that asks for a Markdown-formatted, human-readable interpretation covering the same fields and tiering rules. It does not mention JSON at all.

#### Prompt file layout

The two prompts share their clinical guidance so they cannot drift apart:

| File | Role |
| --- | --- |
| `api/_ai-review-prompt-core.js` | **Shared clinical guidance** — Independent assessments, AMP/ASCO/CAP tier definitions, evidence guidance, and the self-check. Format-neutral: it never mentions JSON, schemas, or arrays. **Tiering and evidence edits go here** and take effect in both prompts. |
| `api/_oncogenicity-criteria.js` | **The ClinGen/CGC/VICC oncogenicity criteria** — each code's definition, strength, points and exclusions, plus the point ranges. It generates the criteria section of the core and scores the codes a review returns, so the model is told about exactly the criteria its answer is checked with. **Edit a criterion, its points, or a combining rule here.** |
| `api/_ai-review-prompt.js` | Core + a **JSON** output-format section (the schema, field semantics). Used by "Run AI review". |
| `api/_ai-review-prompt-human.js` | Core + a **Markdown** output-format section (numbered sections for a reader). Used by "Copy prompt". |

All four are underscore-prefixed because Vercel turns every non-underscore `.js` file in `api/` into a Serverless Function, and the Hobby plan caps a deployment at **12**. These are imported modules, not endpoints — same convention as `_ncbi.js`, `_ratelimit.js`, and `_turnstile.js`. `tests/vercel-function-count.test.js` enforces the budget and checks that every counted file really does default-export a handler, so a missing underscore fails locally instead of at deploy time.

Earlier versions used one JSON template plus a trailing "disregard the JSON instructions" override for copy-prompt mode. The resulting self-contradiction confused weaker models, so each prompt is now internally consistent end to end. `tests/ai-review-prompt.test.js` enforces both properties: that the clinical core is byte-identical in the two prompts, and that the human prompt contains no JSON/schema instruction or override phrasing.

### Optional dependencies

Rate limiting uses [`@upstash/ratelimit`](https://github.com/upstash/ratelimit-js) and `@upstash/redis` (declared in `package.json`). They are imported lazily and only when the `UPSTASH_*` env vars are present, so deployments that don't enable rate limiting don't need them at runtime.

The AI review payload also includes a `supplemental_card_data` object populated from live card lookups when available, including direct ClinVar VCV and SCV evidence, nearby-variant results, ClinVar-cited PubMed publications, CIViC API assertions, gnomAD v4, SpliceAI Lookup scores, PubMed article previews, COSMIC extended data, and the TP53 mutation database for TP53 variants.


## What a protein change is searched as

The ClinVar search link, the PubMed/LitVar card, the Google links and the AI
review all look the variant up under a short name for its protein change.
`proteinSearchTerm()` is the one place that name is made:

| Protein change | Searched as | |
| --- | --- | --- |
| `p.Val600Glu` | `V600E` | |
| `p.Gln1756ProfsTer74`, `p.Pro153fs` | `Q1756fs`, `P153fs` | ClinVar's own protein-change name for a frameshift, and the form LitVar resolves |
| `p.Arg213Ter`, `p.Arg213*` | `R213X` | one ClinVar record, the LitVar entity that holds the literature, and a term PubMed knows |
| in-frame indels, extensions, synonymous | the full `p.` string | |

A frameshift opens the way a substitution does, and the old shortening read only
that far: `p.Gln1756ProfsTer74` (BRCA1 c.5266dup, 5382insC) was searched as the
missense **Q1756P** — a different variant with its own ClinVar records and its
own paper — and a frameshift written without the new residue, `p.Pro153fs`,
came out as "TP53 **O153F**". The spellings in the table were chosen by asking
the services: `BRCA1 Q1756Pfs*74` finds nothing in LitVar and, the asterisk
being a wildcard, 85,659 records in ClinVar; `TP53 p.Arg213*` (snpEff's
spelling of a stop) is 6,089 ClinVar records and no LitVar entity.

Only a substitution — missense or nonsense — gets the ClinVar card's "Same
protein change" list. Two frameshifts at one residue are different proteins
unless they shift the frame the same way, and ClinVar's titles (`p.Gln1756fs`)
do not say which way.

**PubMed drops what it does not know.** Asked for `BRCA2 D362fs`, PubMed finds
no article using "D362fs", silently discards the phrase and answers with the
17,385 papers on BRCA2 — which were listed under "Gene + Variant" and handed to
the AI review as literature on the variant. `esearch` names what it discarded
(`errorlist.phrasesnotfound`); when that is the whole variant, `api/pubmed.js`
returns no articles and the phrase, and the card says
`no article in PubMed uses "D362fs"`. Part of a variant surviving
(`p.Glu746_Ala750del` loses `p.Glu746` and still matches on `Ala750del`) is left
alone, as is any search that names no variant. What has to survive is something
that says which variant it is, though — a position. `PTEN c.1026+59T>G` loses
`c.1026+59T` and PubMed goes on to search PTEN and the letter "G": 1,491 papers
(`CFTR c.489+1G>T`: CFTR and "T", 8,572). A base on its own, or a bare "del",
counts as the variant having been dropped.

**A stop typed by hand.** `TP53 R213*`, `R213X` and `p.Arg213*` are all read as
`TP53:p.Arg213Ter`; the first two used to be passed on as typed and came back
"could not resolve". ("X" is not always a stop — see
[Resolving c. and p. queries](#resolving-c-and-p-queries-to-a-genomic-position).)

See `tests/protein-search-term.test.js`.

## Variant-normalized literature (LitVar2)

A free-text PubMed search for "BRAF V600E" misses papers that write the same
variant as `p.Val600Glu`, `c.1799T>A`, or `rs113488022`. When the lookup has a
specific variant, the PubMed card's variant tabs go through NCBI's **LitVar2**
(PubTator3 API) instead: the query is resolved to a variant entity, and the
entity search returns relevance-ranked articles across every nomenclature
spelling — optionally refined with the tumor type. The card shows a provenance
line naming the matched entity/rsID and deep-links to LitVar2; when no entity
matches (or the service is down) the plain term search runs unchanged. This
lives inside `api/pubmed.js` (`gene`/`variant`/`extra` params), so no extra
serverless function is spent.

## Cancer Prevalence card (cBioPortal)

Answers "how often is this variant seen, and in which tumor types?" from
cBioPortal's public API, which is CORS-open and therefore called directly from
the browser (no serverless function). The card asks two questions, and they
need different data.

**How common is it?** One cohort with a denominator, **MSK-IMPACT 50K**
(`msk_impact_50k_2026`: 54,331 tumors sequenced at one institution, Bandlamudi
et al., Cancer Cell 2026): gene mutation frequency, the exact protein change's
frequency (single-letter-normalized match), the gene's most frequent changes,
and a tumor-type breakdown for the matched variant. The card labels the cohort
explicitly — these are single-institution cohort frequencies, not population
prevalence. Results are included in the AI-review payload under
`supplemental_card_data.cbioportal_prevalence`. (Until December 2026 the cohort
was MSK-IMPACT 2017, 10,945 tumors.)

The cohort's tumors went through four versions of the MSK-IMPACT panel (341,
410, 468 and 505 genes), so **a gene's denominator is the tumors sequenced for
it**, not the cohort: all 54,331 for 341 of the genes, 51,732 or 42,366 for
most of the rest, and 7,817 for the 37 genes only the last version has. The
card takes each version's gene list from cBioPortal (one request a page) and
its size from `CBIOPORTAL_STUDY.panels`; the sums are the numbers cBioPortal
itself reports as "profiled". It then says:

- "162 of 42,366 tumors sequenced for NTHL1", and how many tumors went through
  a version without the gene, where that is not all of them;
- that the cohort did not sequence the gene at all, where no version has it
  (TTN) — rather than "0 of 54,331 tumors" and "not seen in this cohort";
- that the coverage could not be checked, where the gene lists could not be
  had, with the whole cohort standing in as the denominator.

The study's own terms are Creative Commons BY-NC-ND 4.0 (its description on
cBioPortal); the card names the study and its publication.

**Has it been seen at all, and where?** One cohort cannot say. VHL G93R is in
none of the cohort's tumors and in two of the China Pan-cancer (OrigiMed)
study's, and the card used to say only "not seen in this cohort". So a lookup
with a protein change also looks for it in **every study that has mutation
data** (550 in December 2026) and shows, under "All cBioPortal studies":

- how many samples carry it and in how many studies, each study listed with its
  share ("2 of 10,194 samples") and a link to the gene in that study;
- the tumor types of those samples (of 1,000 taken evenly through them where
  there are more, as for BRAF V600E's 4,094 — the card says of how many);
- the other changes recorded at the same residue or residues (for G93R: G93V,
  two frameshifts and three in-frame changes), which is what there is to go on
  when the exact change has not been seen.

How it is counted, and what the count is not:

- **A sample is counted once**, by its ID. Studies share samples — one TCGA
  tumor is in six of them, one MSK tumor in twelve — and summing over studies
  turns TP53 R175H's 3,202 samples into 6,933.
- **It is not a prevalence.** There is no one denominator, not every study
  sequences every gene, and the studies include cell lines, xenografts and
  blood-derived cohorts. The card says "sightings", and shows the samples
  called germline apart.
- **It matches the protein change as each study names it**, after the same
  normalization as above. A variant with no protein change (splice, intronic)
  is not searched for, and a study that annotated another transcript can name
  the same change differently.

The API has no filter by protein change, so the page fetches every mutation of
the gene and reads them itself: about 0.7 kB of JSON a row, which is 3 MB for
VHL (4,650 rows) and over 100 MB for TP53 (150,926 rows; about 9 MB on the
wire). It therefore counts the rows first (`projection=META` answers in a
`total-count` header) and fetches them in as many requests as keep each near
20,000 rows — twelve at most, three at a time — tallying each answer and
dropping it before the next. The prevalence cohort is the largest study there
is (26,720 of TP53's rows), and its rows, which the card has fetched already,
are read from there instead of being downloaded again. In all that is two
downloads of mutations for VHL and eight for TP53. The list of studies is
asked for once a page. A request that fails is retried once; if it fails again
its studies are left out and the card says how many answered, so "not found in
any study" is only ever said of a search that read them all. The result goes
to the AI review as `supplemental_card_data.cbioportal_all_studies` (counts,
studies and tumor types; no sample IDs).

See `tests/cbioportal-all-studies.test.js`, which runs on what cBioPortal
answered for VHL residues 92–94 and on the four panels' gene lists.

## ClinGen expert-panel classifications (eRepo)

When a variant has a ClinGen VCEP (expert panel) classification, the ClinVar
card shows it — classification, panel, publication date, and a link to the
Evidence Repository record. VCEP assertions apply the ACMG criteria via a
gene-specific expert process, so they are higher-confidence than aggregate
ClinVar where they exist (most variants have none; the line only renders on a
hit). The lookup is a single CORS-open GET against
`erepo.clinicalgenome.org` using the GRCh37 `NC_` genomic HGVS built from the
resolved coordinate, so it matches regardless of which transcript version the
panel used. Included in the AI payload as
`supplemental_card_data.clingen_erepo`.

## gnomAD gene constraint

The gnomAD card now ends with a gene-constraint line — pLI, LOEUF
(`oe_lof_upper`), missense Z, and o/e missense from gnomAD v2 — fetched with
one CORS-open GraphQL query. Constraint says how tolerant the gene is to
loss-of-function and missense variation, which is crucial context for
truncating variants. Included in the AI payload as
`supplemental_card_data.gnomad_constraint`.

## DGIdb drug–gene interactions

The FDA drugs card gains a fourth tab, **DGIdb**: aggregated drug–gene
interaction claims (approved *and* investigational compounds) from DGIdb's
CORS-open GraphQL API, sorted by interaction score with approval status,
interaction type, and source counts. Clearly labelled as interaction claims —
not efficacy or approval evidence. Deliberately **excluded from the AI-review
payload**: DGIdb's aggregated investigational/preclinical claims would dilute
the clinical sources the review is meant to weigh — the tab is for human
browsing.

## Proxy origin allowlist

Every serverless proxy (not just `ai-review`) now checks the browser `Origin`
header against a shared allowlist (`api/_origin.js`): the live site, the
production Vercel host, and this project's own `variant-search-for-chat-gpt-*`
previews. Before this, any third-party website's JavaScript could use the
deployment — and its `NCBI_API_KEY` quota and Vercel invocation budget — as its
backend. Requests with **no** `Origin` header (curl, server-to-server
integrations, GPT actions) are deliberately allowed through; only third-party
browser embedding is blocked. Override with `PROXY_ALLOWED_ORIGINS`
(comma-separated; falls back to `AI_ALLOWED_ORIGINS`; `*` disables the check).

## SpliceAI Lookup proxy

The SpliceAI card uses `api/spliceai.js` as a lightweight proxy to the Broad Institute SpliceAI Lookup API. The proxy accepts variants in `chr-pos-ref-alt` format and forwards interactive-use requests with hg, distance, mask, and Gencode (`bc`) parameters. Returned scores are displayed in the SpliceAI card and included in the AI review payload under `supplemental_card_data.spliceai_lookup`.

## Genomic coordinates and VCF alleles

Several cards need more than a gene and a protein change: the UCSC link and the
ClinVar region pull need a genomic position, while gnomAD, SpliceAI and the
gnomAD variant pages need VCF-style `chr-pos-ref-alt` alleles.

Only substitutions carry their alleles in the notation. A multi-base indel comes
back from the Ensembl variant recoder as a bare span — `TSC2 c.2319_2321delAAT`
normalises to `chr16:g.2122948_2122950del`, with no REF or ALT anywhere in the
string — and MyVariant.info does not index every such variant, so its `vcf` block
is often absent too. Coordinates are therefore resolved in two stages:

1. **`parseGenomicHgvs` / `buildVariantCoordinateTuple`** parse every genomic HGVS
   form (`sub`, `del`, `dup`, `ins`, `inv`, `delins`, and the `REF>-` / `->ALT`
   spellings the SPDI converter emits) into a chromosome plus a start/end span.
   Alleles are reported as `null` rather than guessed. Position-only consumers —
   the UCSC hg19 link, the ClinVar region search and nearby-variant plot, the
   gnomAD region view — work off this alone.
2. **`resolveVcfAlleles`** fills in the alleles for allele-dependent consumers,
   preferring what the notation already carries, then MyVariant's `vcf` block, and
   finally reading the bases off the GRCh37 reference (Ensembl
   `/sequence/region`, ±60 bp) and anchoring them VCF-style on the preceding base.
   The result is then **left-aligned**, because HGVS shifts indels 3′ while VCF —
   and therefore gnomAD — indexes the 5′-most representation. CFTR F508del is
   `g.117199646_117199648del` in HGVS but `7-117199644-ATCT-A` in gnomAD; without
   left-alignment the lookup misses. Events wider than 1 kb are skipped, as they
   are not represented as ref/alt strings by those resources anyway.

The resolution runs once per lookup and is shared by the Variant card's
**VCF (hg19)** line, the gnomAD v2 link, the gnomAD v4.1 query, the SpliceAI card
and the AI review context. Cards render immediately and upgrade in place when the
alleles land.

The Variant card shows the resolved `CHROM-POS-REF-ALT` next to the g. notation,
since that is the form gnomAD, SpliceAI and most VCF-derived tools index by. When
left-alignment moved the position it is marked `(left-aligned)` with a tooltip, so
a coordinate that disagrees with the 3'-shifted g. notation above it does not read
as a bug.

`api/gnomad-v4.js` lifts only the anchor position GRCh37→GRCh38 and reuses the
alleles, which is exact for SNVs but can land an indel a few bases off how gnomAD
indexes it. When the constructed ID misses for a non-SNV, the proxy scans a small
region around the lifted position for a record carrying the same alleles before
reporting `not_found`; a match is reported with a `matchedVia` note.

Note that gnomAD reports an absent variant as a GraphQL *error* (`Variant not
found`) rather than a null result, so that particular message is treated as
absence rather than as an API failure — otherwise the region scan above is never
reached and the card shows an error where "not found" belongs.

### Liftover (`api/_liftover.js`)

The GRCh38 coordinate is resolved in this order:

1. **A caller-supplied `pos38`.** myvariant.info returns a GRCh38 start in
   `dbnsfp.hg38` / `dbsnp.hg38` for most indexed variants, and the frontend
   already holds that annotation, so it passes it to the proxy. This skips the
   network round-trip entirely and is the common path.
2. **Ensembl `/map`**, across two hosts — `rest.ensembl.org` and the
   `grch37.rest.ensembl.org` mirror, which serves the same paths from a separate
   deployment. Requests are *hedged*: the mirror starts once the primary has
   failed or gone quiet for ~1.2s, and the first usable answer wins. A healthy
   primary answers well inside that window, so the mirror is normally never hit.
   The whole ladder works to a 6s deadline, below the 15s function budget it
   shares with the gnomAD query.

This replaced a single un-retried call to `rest.ensembl.org`. That host is a real
single point of failure: during one outage it answered HTTP 500 or hung on every
`/map` and `/vep` request for hours while `/info/ping` stayed green, and the card
reported "liftover failed for 4:143094904" — a coordinate that maps fine, to
4:142173751.

Outcomes are also reported distinctly. `liftover_unavailable` means the provider
could not be reached and retrying later will probably work; `liftover_failed`
means Ensembl answered and the coordinate has no unambiguous GRCh38 equivalent.
Collapsing the two blames the variant for someone else's downtime. Mappings are
validated against the requested assembly and chromosome, and several disagreeing
candidates count as no answer — the previous code took `mappings[0]` blind, which
turns a patch/scaffold hit into a confident wrong coordinate.

The client-side hg38→hg19 helper in `script.js` fails over across the same two
hosts. It returns its input unchanged when conversion fails, so an outage there
silently mislabels an hg38 coordinate as hg19 rather than erroring.

ClinVar recovery from the region pull matches SNVs on position plus alleles (with
strand complementation). Indels have no comparable alleles and their coordinates
differ between HGVS and ClinVar's own representation, so they are matched on the
c. notation in the record title instead, normalised so that the user's
`c.2319_2321delAAT` and ClinVar's `c.2319_2321del` compare equal.

## Resolving c. and p. queries to a genomic position

The Ensembl variant recoder is the primary route from a non-genomic query to a
genomic coordinate, but it does not cover everything, and the fallbacks matter.

**cDNA (c.) queries.** When the recoder is unavailable or returns no usable
candidate, the app falls back to Ensembl VEP, which resolves gene-level cDNA HGVS
(`TSC2:c.4952delA`) that the recoder can miss. VEP's response carries the genomic
location, so `buildGenomicHgvsFromVep` turns it into a g. string and the lookup
keeps a real coordinate. Previously only the consequence was read off that
response, so `g.` kept echoing the user's own query and every coordinate-derived
card stayed dark even though the variant had been resolved.

**Protein (p.) queries.** These are fundamentally harder, and for two shapes they
are impossible:

- Frameshifts are rejected outright — *"Frameshifts are not supported for HGVS
  protein input"*. `p.N1651Mfs*21` can arise from many different indels.
- A delins spanning several residues has no unique coding change either
  (`p.L773_I774delinsF` → *"Could not determine nucleotide change from peptide
  change"*), in single- or three-letter form, against a gene or a protein
  accession.

Simple substitutions (`p.Val600Glu`) do resolve, so those are unaffected — where
the name comes to one allele. It need not. Ensembl answers a protein change with
every nucleotide change it knows to produce it, the page took the first, and two
things followed (`proteinNameReading`; measured live, found in review):

| typed | was shown | now |
| --- | --- | --- |
| `KRAS G12X` | `chr12:g.25398283_25398285delinsTTA` · c.34_36delinsTAA · p.Gly12Ter · stop_gained — an allele nobody has reported | the codon, as `p.Gly12Xaa`: *"X" was read as any amino acid, not as a stop: no single-base change turns Gly12 into a stop codon, and no such variant is on record* |
| `BRAF V600X`, `EGFR T790X` | a two-base replacement, stop_gained | the codon, the same way |
| `KRAS Q61X`, `TP53 R213X` | the stop (c.181C>T; c.637C>T, ClinVar 43590) | the same, and *"X" was read as a stop codon (p.Gln61Ter). If it stands for any amino acid, look up KRAS p.Gln61Xaa* |
| `KRAS G12*` | `…delinsTCA` in one run, `…delinsTTA` in the next | the codon: *p.Gly12Ter can be any of 3 nucleotide changes and none of them is on record, so no single one is shown*, with a link to each |
| `KRAS G12K` | one of two replacements, likewise by the order of Ensembl's answer | the codon, with both linked |

(The alleles of such a note are listed in one order — sorted — whatever order
Ensembl gave them in: it changes between calls, and the sentence used to read
differently from one lookup of the same name to the next.)

**"X".** It is the old one-letter code for a stop — `TP53 R213X` is what ClinVar
and the literature call p.Arg213Ter — and in HGVS (`Xaa`) and in oncology
shorthand it is *any* amino acid: "KRAS G12X" is G12C, G12D, G12V and the rest.
It is read as a stop where that is a variant someone could mean: MyVariant
holds a record for it, or one base makes the stop (CGA → TGA, CAA → TAA).
Otherwise X is "any amino acid" and the codon is what the name gives — which
also brings up ClinVar's records at that codon, the thing "G12X" is asking
about. Either way the card says which reading was taken, since it is a choice
made on the user's behalf — also where it is ClinVar that settled it, by
listing several variants with the stop's protein change: the codon is then
shown as the stop, with those variants, and is not re-read as "any amino acid"
on the way. Literature is searched as `G12X`, the way it is written about.

**Several alleles.** `p.Gly12Ter` is GGT → TAA, TAG or TGA, and Ensembl gives
all three (for most missense names it gives one: `BRAF V600E`, `KRAS G12D`,
`EGFR L858R`) — in a different order from one call to the next, so that the
page showed different variants for the same input. What is shown no longer
depends on that order:

- *a record for one of them:* that one is the variant, as before;
- *records for several* (`KRAS Y64*`, TAC → TAG or TAA, both in MyVariant, whose
  name search finds neither): the best documented — ClinVar submissions, then
  frequency, then whether dbSNP has seen it, then simply the id — and the card
  names the others (`rankAllelesOnRecord`): *p.Tyr64Ter is 2 alleles on record.
  This is the best documented one; the other is chr12:g.25380266G>T.* This case
  was found in review: four live calls had listed the alleles as G,A / G,A /
  A,G / A,G, and the page had shown c.192C>G or c.192C>A accordingly;
- *records for none:* nothing distinguishes them, and none is shown; each is
  one click away.

A single allele without a record is still shown — once ClinVar's names have
been asked, since the variant known by a name can be another allele than the
one Ensembl gives.

When MyVariant cannot be asked, there is likewise nothing to choose one of
several alleles by, and none is shown: the codon, with each as a link. (The
first one Ensembl listed used to be shown then — a different variant from one
run to the next, which is what the rule above was written to end.) What is
said differs: a 404 says "no record", an outage says nothing, so the note reads
*p.Gly12Ter can be any of 3 nucleotide changes. MyVariant could not be asked
which of them is on record* and never *"none of them is on record"*. Nor is
that claimed when Ensembl did not answer at all: `KRAS Q61X` with the recoder
down used to read *"No variant is on record for the stop (p.Gln61Ter)"*, a
variant MyVariant holds (its name search just does not find it).

**On a protein accession.** All of this went through the gene symbol, which is
how the codon is found, so `NP_004976.2:p.Gly12Ter` still took the first of
Ensembl's three alleles (and showed "Gene: N/A"); and of two alleles on record,
`NP_004976.2:p.Tyr64Ter` showed whichever Ensembl listed first, because no
record "fitted" the name — outside ClinVar, MyVariant's protein notations
carry no accession to match one against. Both now follow the rules above:

- Ensembl's answer names the change on every protein it is the same change on,
  its own among them (`ENSP00000256078.4:p.Gly12Ter`), and that protein's
  residues map straight onto the genome. So the codon is found on the protein
  that was named (`translationForProteinName`), not on the gene's canonical one;
  the gene comes from NCBI for a RefSeq accession, and from Ensembl for one of
  its own. The card reads *Resolved to residue 12 on NP_004976.2 only*.
- It is likewise Ensembl's answer that says each allele *is* that change on
  that protein, so a record of the allele is a record of the variant named
  (`recoderAlleleNamesProtein`) and the best documented one is shown.

See `tests/protein-name-reading.test.js`.

**Which bases, without waiting for Ensembl.** Only Ensembl's recoder turned a
protein substitution into alleles, and it is the slowest thing this page asks.
Measured over 30 names on one afternoon: 2 to 23 s where it answered, and for
11 of the 30 no answer within 25 s. The page then sat out four attempts, about
50 s, and showed the codon alone — `KRAS Y64*` was 13 s on a good day and 54 s
with no allele on a bad one.

MyVariant carries dbNSFP, which lists every non-synonymous single-base change
in the genome — with the residue it changes on each transcript, the codon it
lies in and which base of that codon it is. Asked for a residue (gene,
reference amino acid, position) it returns every such change there in 0.1 to
0.6 s. Three things are read from those records (`proteinSubstitutionAlleles`):

1. **Which codon the name means.** A record counts where the residue has that
   number on a transcript the name may be counted on: MANE Select or MANE Plus
   Clinical of the gene named (RefSeq Select where the gene has no MANE Select,
   as CDKN2A) — NCBI's list, the one coding names are read by, here by Ensembl's
   ids (`fetchStandardEnsemblTranscripts`). MECP2's T158M and R306C are on its
   Plus Clinical transcript.
2. **Where its bases are.** Each such record places one base of the codon: its
   own position, which base it changes, and — its reference base against the
   codon's — the strand.
3. **Which changes give the amino acid asked for.** That follows from the
   reference codon and the genetic code, not from what happens to be listed.

The first version took the alleles from every record MyVariant returned — every
record in which *some* transcript has the residue under the number typed. An
independent review found what that does, and that main had been right in each
case:

| Input | was shown as | the number typed is |
| --- | --- | --- |
| `TP53 R202X` | p.Arg213Ter, "X read as a stop" | Arg213's on ENST00000615910, a fragment transcript. Arg202 cannot become a stop by one base: the codon, `p.Arg202Xaa` |
| `TP53 W53G` | p.Trp146Gly, "the best documented of 2" | Trp146's on that same transcript |
| `PDGFRA V367A` | p.Val607Ala | Val607's on a transcript of another gene the record is shared with |
| `UGT1A1 K521Q` | p.Lys520Gln | Lys520's in UGT1A3, 4 and 5, which share the exon |
| `MT-ND4 R340H` | `chrMT:g.11779G>A`, p.: N/A — one base off | MyVariant files dbNSFP's chrM records by another reference's positions than the rest of this page uses. Mitochondrial names are not asked of it at all |
| `KRAS G12G` | the codon and *"No single-base change gives p.Gly12Gly"* | three do (GGC, GGA, GGG). dbNSFP holds no silent changes, so "the residue is listed and no record gives this" proved nothing |

Checked afterwards against Ensembl for 50 names over 32 genes: where Ensembl
answered (41), the single-base alleles were the same for 34. For six, Ensembl
adds the same-numbered residue of a further transcript (`GNAS R201H` and
`R201C`, `CDKN2A P114L`, `KIT D816V`, `HRAS G13R`, `PDGFRA V367A`) — the allele
on the standard transcript is the one both give. One name is in no standard
numbering (`MET Y1253D`) and is left to Ensembl, as below. (Ensembl also adds,
for a gene whose transcripts number residues differently, changes of several
bases on the other transcript; those have no record and were never shown.)

So a substitution named on a gene symbol, which the name search has not found,
is put to MyVariant first:

| The records say | then |
| --- | --- |
| these single-base changes give it | they are the candidates — the same ones whatever Ensembl is doing — and Ensembl is not waited for. `KRAS Y64*`: 3 s |
| the residue is there, and by the genetic code no single-base change gives it (`p.Gly12Ter` takes two) | Ensembl may still name the larger changes, and has until its first attempt is over (12 s). After that the codon is shown, with the reason: *No single-base change gives p.Gly12Ter, and which larger changes do could not be looked up* |
| the same, where "X" was typed | that already settles how X is read: any amino acid. Ensembl is not waited for at all. `KRAS G12X`: 3 s, where it was 11 to 55 |
| nothing that can be relied on: the residue has no such number on a standard transcript (`TP53 R72P`: the reference genome has the proline); a change that gives the amino acid lies at a base no record places (every silent change of a third base: `KRAS G12G`); NCBI did not say which transcripts are the gene's standard ones; MyVariant's list was cut short, or it did not answer; the gene is mitochondrial | Ensembl, as before |

A variant that lies in two reading frames comes from MyVariant as two
amino-acid changes — MECP2's R306C is A301V in the other — and the residue has
to be right within one of them: MyVariant's search matches across frames, and
would return that record for "R301C" as well. Such a record names the
transcripts of its first change only; for the other it places a base of a codon
it fits (same strand, same reference codon, next to a base already placed), and
is otherwise left out.

The same records place the codon when Ensembl cannot — **as much of it as they
place**. KRAS Gly12 (GGT, read backwards) has base 1 at 25398285 and base 2 at
25398284; every change of its third base is silent, so no record is at that
base, and it is not assumed to follow the second. PTEN's Leu70 is why: `CT|G`
with an intron after its second base, where the first version gave
`chr10:g.89685313_89685315` — the last of those being the intron's first base.
With Ensembl down, `KRAS G12K` (a change of two bases, which used to end in
*"Could not resolve … to a genomic position"*) is the codon view with *Codon
region (hg19): chr12:g.25398284_25398285* and, on the card, *The region is the 2
bases of the codon that MyVariant's records place: Ensembl, which maps the whole
codon, did not answer.* A codon whose three bases all have records is shown
whole; a number that is two codons (MECP2's 306 on its two transcripts) or a
codon an intron splits is no span at all. Whenever Ensembl does answer, the
codon is Ensembl's.

**When MyVariant answers for some of what it is asked.** A 404 says "no
record"; a failed request says nothing, and the page used to treat the two
alike wherever one of several requests failed:

- `KRAS Y64*` is two alleles, both on record. With the request for one record
  failing, the other was shown as *the* variant — c.192C>A or c.192C>G according
  to which request it was. It is still shown, being on record, and the card
  says *p.Tyr64Ter can be 2 nucleotide changes. This one is on record; MyVariant
  could not be asked about the other, which may be better documented:* with the
  allele as a link.
- `KRAS Q61X`: MyVariant lists the one change that makes Gln61 a stop, then
  does not answer for its record. The allele is known all the same and is shown
  (VEP supplies the transcripts), with *could not be asked for a record of this
  allele — it is shown without one* on the panel. It used to come out as the
  codon and *"Which nucleotide change a stop here would be could not be looked
  up"*.

Three smaller things from the same review. The same name looked up again
waited out Ensembl — 49 s for a second `KRAS Y64*` on a day Ensembl was silent
— because the first lookup's answer, arriving late, was still on the page and
was taken for the second one's own; the recoder's last answer now starts each
lookup empty. An Ensembl protein id typed without its version
(`ENSP00000256078:p.Gly12Ter`) reads like a gene symbol and was shown as the
gene. And *Show Ensembl recoder result*, like the AI review's `ensembl_recoder`
field, held MyVariant's list of alleles in the shape of an Ensembl answer; they
hold Ensembl's own answer, or a line saying what stood in for it.

See `tests/protein-substitution-alleles.test.js`.

What *is* determined by protein notation is the codon. Rather than failing the
whole lookup, `resolveProteinCodonRegion` maps the residue range to GRCh37
coordinates via the gene's canonical translation (Ensembl `/lookup/symbol` then
`/map/translation`), and the lookup continues with `gVariant` set to a bare span
such as `chr16:g.2136834_2136836`. `parseGenomicHgvs` reads that as type `region`:
position-based cards (UCSC, ClinVar region search, nearby variants, gene-level
CIViC/OncoKB/FDA/trials/PubMed) work, while allele-based ones (VCF line, gnomAD
v4.1, SpliceAI) correctly report nothing. The Variant card labels the line
**Codon region (hg19)** and states which residues resolved and why the exact
nucleotide change is unavailable. A residue beyond the end of the canonical
protein is rejected rather than silently mapped to the wrong locus.

Queries that cannot even be resolved to a codon fail with a message naming the
reason and pointing at c./g. notation, instead of the previous bare
"Variant not found via Ensembl Variant Recoder".

Before settling for the codon — or for an allele of Ensembl's that is not a
single-base change on record — the name is looked up among ClinVar's other names
(next section; for a deletion, duplication or frameshift, while Ensembl is still
working): `BRCA1 p.Gln1756ProfsTer74` is one ClinVar variant and nothing
else, so it resolves to that variant, not to a region; `CFTR F508del` is
c.1521_1523del, not the c.1522_1524del Ensembl gives for that protein change. (The region it used to
get was wrong as well: "Ter74", the distance to the new stop, was read as a
residue, giving "residues 74–1756" — 47 kb of BRCA1.)

## Names that are not HGVS

"BRCA1 5382insC", "BRCA1 185delAG", "BRCA2 6174delT", "MTHFR C677T": what these
variants were called before HGVS, counted from a different first base, and still
what a clinic letter says. No nomenclature service resolves them.

| Input | before | now |
| --- | --- | --- |
| `BRCA1 5382insC` | sent on as `BRCA1:p.5382insC`; "could not resolve" | NM_007294.4:c.5266dup · ClinVar 17677 |
| `BRCA1 c.5382insC` | "Lookup could not complete … please retry" | the same |
| `BRCA1 185delAG` | read as a protein change, `p.185delAG` | NM_007294.4:c.68_69del · ClinVar 17662 |
| `BRCA2 6174delT` | `p.6174delT` | NM_000059.4:c.5946del · ClinVar 9325 |
| `MTHFR C677T` | read as p.Cys677Thr; "could not resolve" | NM_005957.5:c.665C>T (p.Ala222Val) · ClinVar 3520 |
| `BRCA1 p.Gln1756ProfsTer74`, `BRCA1 Q1756Pfs*74` | a 47 kb "codon region" | NM_007294.4:c.5266dup · ClinVar 17677 |
| `CFTR 621+1G>T`, `CFTR 1717-1G>A`, `CFTR 3849+10kbC>T` | "could not resolve" | c.489+1G>T · 38799; c.1585-1G>A · 7112; c.3718-2477C>T · 7166 |
| `BRCA1 IVS5+1G>A` | read as a protein change at "residue 5": a codon | NM_007294.4:c.212+1G>A · ClinVar 37446 |
| `CFTR F508del`, `CFTR deltaF508` | **c.1522_1524del**, another allele with the same protein change | NM_000492.3:c.1521_1523del · ClinVar 7105 |

ClinVar lists them: every record carries the other names its variant goes by
(`aliases` — "5382insC", "5385insC", "p.Gln1756ProfsX74", and OMIM-style strings
such as "MTHFR, 677C-T, ALA222VAL (rs1801133)"). When a `GENE name` input will
not resolve, `resolveClinvarOtherName` asks the existing `/api/clinvar-protein`
proxy for `GENE name` (it is a plain ClinVar search; it now returns each
record's `aliases` and `variationCount`) and accepts a record only if

- it is a single variant (not a haplotype) named in that gene, and
- one of its other names **is** the typed name, compared in one spelling
  (`variantNameKeys`: "c." and the sequence dropped, a protein change in
  single-letter codes with one mark for a stop, and `C677T` = `677C>T` =
  `677C-T`), and
- it is the only such record. Two variants under one name are not for the page
  to choose between; they are named, with links, and neither is shown.

Failing that, a record whose own title gives the name as its protein change
(`… (p.Glu746_Ala750del)`) counts if it is the only one. A protein change is a
description that several variants can share, though, not a name for one of
them, so a name always wins over it — see F508del below.

The lookup then runs again for that record's HGVS name, and says so in the
progress panel and on the Variant card: *"5382insC" is another name ClinVar
lists for NM_007294.4(BRCA1):c.5266dup (p.Gln1756fs) (Variation 17677), which
is what is shown here.* What was typed stays in "You entered" and in the URL.

**When it is asked.** Once per lookup, after the ordinary route has failed — a
name that resolves the ordinary way never consults it — and not when the
failure was a service being down. A token that starts with a digit, or with
`IVS` and a digit (the old way of naming an intronic change by its intron), is
not given a `p.`: `BRCA1 9999delT` is refused at once as *not a name this tool
can read … ClinVar lists no BRCA1 variant under that name either*, without a
request to Ensembl or MyVariant.

It is also asked before a protein-level name is settled on an allele that is
not a single-base change MyVariant holds. Ensembl answers `p.Phe508del` with
c.1522_1524del — TTT removed — which is a real variant (rs121909001), so it
was shown, record and all. The variant everyone means by F508del is
c.1521_1523del (CTT): another allele, the same protein. ClinVar lists
"F508del" as a name of that one only. A substitution MyVariant holds
(`BRAF V600E`, `TP53 R213X`) is what a substitution's name means, and ClinVar
is not asked.

For a protein-level name that is not a substitution — a deletion, a
duplication, a frameshift — ClinVar is asked **while Ensembl is still
working**, because those are the names Ensembl takes longest over (a minute
when it does not answer at all) and the ones where what it gives is only its
own allele for the protein change:

| ClinVar says | then | measured on a day Ensembl was slow |
| --- | --- | --- |
| one variant goes by the name, or alone has that protein change | that variant, at once | `CFTR F508del`: 32 s → 5.5 s |
| several do | none of them is Ensembl's to choose either: the codon, with each variant a link, and Ensembl's answer is not waited for | `EGFR p.Glu746_Ala750del` (three variants — Ensembl gives the second most common): 55–59 s → 10–15 s |
| none does, or it cannot say | Ensembl's answer is what there is, and is waited for as before | |

The second row used to show Ensembl's allele as the variant, with nothing to
say there were others; the card now reads *3 EGFR variants in ClinVar have the
protein change "p.Glu746_Ala750del", and the name does not say which:
NM_005228.5:c.2236_2250del, NM_005228.5:c.2235_2249del,
NM_005228.5:c.2232_2249delinsAAA.*

**What ClinVar is asked, and what its answer is taken to show.** Three faults
here were found in review; each had the page say *"ClinVar lists no … variant
under that name either"* on no ground at all.

- *The name as it is written.* It used to be stripped to letters and digits, so
  `CFTR 621+1G>T` was searched as `6211GT` — a word ClinVar has never seen.
  ClinVar matches `621+1G>T` as it stands (2 records); `+`, `-`, `>` and `_`
  now survive, in the page and in the proxy. A protein-level indel over a
  range goes in three-letter codes (`E746_A750del` → `Glu746_Ala750del`), which
  is how ClinVar's records carry it, and so does a stop (`G12*`, `G12X` →
  `Gly12Ter`: with the asterisk merely removed, `KRAS G12*` was searched as
  "G12", which finds other things, and the page then said no variant was listed
  under "G12*"). Single-letter codes are read in either case, and a name
  written as a prediction — `p.(R213X)` — is the same name.
- *Everything it found.* ClinVar returns the newest record first, so the
  variant a long-standing name belongs to comes **last**: of the 96 records
  for `CFTR F508del`, Variation 7105 is the 96th. The first 25 used to be
  asked for; now 200 are (`CLINVAR_NAME_SEARCH_SIZE`), and a list that is still
  cut short, with the name not in the part that came, is reported as *"ClinVar
  returned 200 of N records … and none of those goes by it — not settled"*
  rather than as "none".
- *A word ClinVar drops.* Asked for `BRCA1 9999delT`, ClinVar reports
  `9999delT` as a phrase it does not know (`errorlist.phrasesnotfound`) and
  answers for BRCA1 alone: 85,659 records. Those say nothing about the name —
  and are not variants with the change that was asked for, so the proxy now
  returns none of them, with the dropped word as `notFound`. That is ClinVar's
  own statement that no record goes by the name, and the only other ground on
  which the page says so is a complete list, names included, without it.

If the proxy cannot be reached the panel says "could not be consulted". A
backend deployed before this change sends no `aliases`: nothing resolves,
nothing is wrongly resolved, and the panel says the names were not passed on
rather than that ClinVar has none.

See `tests/other-names.test.js`.

## Test suite imports the real code

`npm test` runs every `tests/*.test.js` with plain Node — no framework. The
tests used to re-declare the helpers they exercised ("copied verbatim — KEEP
IN SYNC" blocks), which drifted from production by design pressure alone.
They now import the real implementations:

- **`script.js`** stays a single classic `<script>` for the browser (no build
  step, one file to copy to Hostinger — `export` statements would be a
  SyntaxError there), but Node imports it fine as a module. A guarded block at
  the bottom stashes the pure helpers on `globalThis.__variantSearchHelpers`
  when running under Node; tests `await import('../script.js')` and destructure
  from there. The `DOMContentLoaded` registration is skipped when `document`
  does not exist, and `fetchWithRetry` is built through a `makeFetchWithRetry`
  factory so the retry loop can be driven with an injected fetch.
- **`api/*.js`** are ES modules already; the handlers now also carry named
  exports for their pure helpers (`export { buildAssertions, … }`), which the
  Vercel runtime ignores. `api/tp53.js` gained `extractDatasetUrls` — the pure
  parsing core of `discoverDatasetUrls` — as a real seam instead of a test-only
  re-implementation.

**Whole lookups are replayed, not mocked by hand.** `tests/support/lookup-harness.js`
runs the real form handler (LinkeDOM + `vm`, no browser) against a *cassette*:
every answer MyVariant and Ensembl gave when the scenario was run live, keyed by
request URL, plus the stretch of GRCh37 reference it read
(`tests/fixtures/lookup-cassettes.json`). A request the recording does not hold
gets what that service says when it has nothing (404, an empty hit list, 503),
and a test can take a service away from a complete recording
(`without: [/ensembl\.org/]`), bring UCSC's copy of the reference up (`ucsc:
true` serves the same recorded stretches; by default it is down, so that taking
Ensembl's reference away leaves none) or answer one of the site's own `/api`
proxies (`backend: { pubmed: () => … }`). Each scenario was confirmed to fail on the
commit before its fix.

The one remaining intentional re-composition is `buildChangeForms` in
`tests/clinvar-match.test.js`, which mirrors logic composed inline in the
ClinVar card rather than a named production function.
