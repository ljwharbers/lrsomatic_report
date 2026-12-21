# lrsomatic_report

Standalone reporting tool for the [LRSomatic](https://github.com/nf-core/lrsomatic) Nextflow
pipeline. It turns one sample's pipeline output directory into a single self-contained HTML
report, plus the full small-variant table as a TSV beside it.

> **Research use only.** This report is not a validated diagnostic product and must not be
> used on its own for clinical decisions. Every call it shows comes from the pipeline's tools,
> filtered and summarised by the rules documented below; confirm anything actionable with a
> validated method. The printed report carries the same statement in its footer.

## What the report contains

In page order:

- **Overview** — the sample band (run mode, reference, sex), the gene-list chips, and:
  - **Key findings**: alterations in the genes of the ticked gene list(s) that carry evidence
    of being drivers — small variants, structural variants and copy-number changes — each with
    a priority (see [Key findings](#key-findings)). **Key findings need a gene list**: with none
    ticked, the table is replaced by a prompt listing how many priority 1–2 findings each embedded
    list has.
  - **Genome-wide biomarkers**: purity / ploidy, whole-genome duplication, LOH fraction, coding
    TMB (non-synonymous SNVs per Mb, with the total including indels; each variant counted once),
    small-variant counts (a variant VEP names only by its rsID carries no reference allele, so
    it is classed by VEP's `VARIANT_CLASS`, else by its location and allele; one that neither
    classes is shown as "unclassified", never counted as an SNV or an indel), SV counts per caller (whitelist-rescued calls apart), chromothripsis,
    ecDNA / focal amplicons and dominant mutational signatures. A biomarker whose tool did not
    run reads "not run".
  - **Sequencing** cards: mean coverage, read N50, error rate, phased germline variants.
- **Circos overview** — ideogram, somatic **SNV density** (per 1 Mb window), non-breakend SVs
  and copy number (the overview's source: Wakhan, else ASCAT, named in the caption), with
  translocation links, and the priority 1–2 key-finding genes of the
  ticked gene list(s) labelled around the outside. Click a chromosome (or drag along it) to
  open it below as linear tracks (see [Genome circos zoom](#genome-circos-zoom)).
- **Copy number profile** — four tabs: **Purity & Ploidy** (a plot of every caller's solutions and
  a table of each caller's top one); ASCAT plots; a static haplotype-resolved **Wakhan** profile of
  the rank-1 solution with the solutions table; a **SAVANA** profile rounded to integer copy number
  and merged by this report, for comparison only; and **gene-level copy number**
  for every gene of the embedded gene lists (see [Copy-number calls](#copy-number-calls)).
- **Genome instability** — chromothripsis (ShatterSeek, per SV/CN caller combination) and
  ecDNA / focal amplicons (CoRAL, AmpliconClassifier). A negative result is one line: no
  chromothripsis in any combination is a single sentence naming them all, and calls are one
  table with a column for the combination; amplicons of which none is ecDNA or BFB are listed
  in a collapsed block under the verdict. Each call names the PCAWG tier(s) it meets (HC1,
  HC2, HC3), and a minimum-tier selector (all tiers, HC1–HC2, HC1 only), shared with the
  overview's chromothripsis card, narrows the calls shown; it opens on HC1 only.
- **Mutational signatures** — SigProfilerAssignment COSMIC fits for SBS96, DBS78 and ID83, with
  the mutational profile and a proposed aetiology per signature (see
  [Mutational signatures](#mutational-signatures)).
- **Small variants** — the VEP-annotated somatic table (VAF, depth, phasing, plugin scores,
  ClinVar), with tickbox column filters and the gene-list filter. By default only the relevant
  rows are shown (see [Report size](#report-size-and---embed)); the full table is always
  written next to the report as `<sample-id>_small_variants.tsv.gz`, and by default also
  embedded in the HTML, so a report shared on its own still holds every row.
- **Structural variants** — one row per rearrangement from **Severus** and, where it ran,
  **SAVANA** (listed side by side, never merged), with VEP breakend genes, **Padfoot**
  annotations, a breakend circos that follows the table filter, and **ReConPlot** figures (in a block that is collapsed until you open it).
- **QC details** — mosdepth coverage, samtools flagstat, cramino read statistics and WhatsHap
  phasing statistics (germline). "% mapped" is the share of reads (primary records) mapped:
  cramino 2.0's own figure, else samtools stats, else flagstat; cramino 1.x's "% from total
  alignments" counts supplementary alignments, so it is shown, under its own name, only when
  neither samtools file is there.

## Quick start

```bash
S=/path/to/sample-dir

Rscript bin/render_report.R \
  --sample-dir  $S \
  --sample-id   SAMPLE_ID \
  --sex         male \
  --reference   auto \
  --gene-panel  lymphoid        # key findings need at least one gene list
```

This writes `SAMPLE_ID_report.html` and `SAMPLE_ID_small_variants.tsv.gz` to the current
directory. Matched and tumour-only runs take the same command: every input file is discovered
from the sample directory, and so is the run mode unless `--run-mode` states it.

## All options

```
--sample-dir      Path to the sample output directory (required)
--sample-id       Sample identifier (default: directory name)
--reference       t2t | hg38 | auto, any case; GRCh38 and CHM13 are accepted for hg38 and
                  t2t  (default: auto — read from the VEP somatic file's header, else the
                  Severus VCF's, else t2t; see Supported references). Anything else is an error
--sex             male | female, or XY / M and XX / F, any case  (required; anything else is
                  an error). Sets the expected chrX/chrY copy number
--gene-panel      none | builtin panel name (lymphoid, sarcoma) | path to a custom TSV
                  (default: none — nothing ticked on load). Repeatable: pass it several
                  times to open with several lists ticked (union). See Gene panels.
--gene-lists-dir  Directory to take the builtin panels from, replacing the bundled
                  assets/gene_lists (default: the bundled set). See Gene panels.
--embed           slim | full  (default: slim). Which small-variant rows and which
                  secondary figures are embedded in the HTML; see Report size.
--embed-full-table yes | no  (default: yes). Also embed the complete small-variant table
                  (the sidecar's gzipped bytes) behind a download button; skipped above
                  --embed-full-table-max-mb. See Report size.
--embed-full-table-max-mb  Largest sidecar, in MB gzipped, that --embed-full-table embeds
                  (default: 5). See Report size.
--png-quantise    yes | no  (default: yes). Palette-quantise the embedded PNG figures
                  (ReConPlot, CoRAL, ASCAT) with pngquant; lossy, see Report size.
--run-mode        paired | tumour_only  (default: inferred — matched when any normal-side QC
                  file is found). Sets the header badge and the tumour-only caveat; the
                  pipeline passes it, since a pair whose QC was skipped has no normal-side file
--purity-spread-warn  Purity difference (max − min over the top solution of ASCAT, Wakhan
                  and SAVANA) at which the report warns that the callers disagree
                  (default: 0.2; a value above 1 never warns). See Copy-number calls.
--hmf-driver-panel  HMF DriverGenePanel.38.tsv (oncoanalyser resource bundle, GRCh38, or a CHM13 copy
                  lifted by the pipeline). Turns on
                  the HMF driver annotation section and adds the panel as the selectable gene
                  list hmf_driver. Needs --hmf-ensembl-data-dir. See HMF driver annotation.
--hmf-ensembl-data-dir  The bundle's common/ensembl_data directory (ensembl_gene_data.csv,
                  ensembl_trans_exon_data.csv): canonical transcripts and gene spans.
--hmf-known-fusions  known_fusion_data.38.csv: known-fusion matching of the SV calls (optional).
--hmf-hotspots    KnownHotspots.somatic.38.vcf.gz: hotspot matching of small variants (optional).
--hmf-actionable-bed  ActionableCodingPanel.38.bed(.gz): a region flag (optional; not in bundle v3).
--fasta           Reference FASTA the reads were aligned to (.fai beside it). Turns on the read
                  views of the small variants. See Read views.
--tumour-bam, --normal-bam  Indexed BAM/CRAM for the read views (default: found under
                  --sample-dir as <sample-id>_{tumor,normal}.{cram,bam}).
--pileup          none | key | slim  (default: slim when --fasta is given, otherwise none).
                  Which small variants get an embedded read view. See Read views.
--pileup-mods     auto | none | a comma list of 5mC, 5hmC, 6mA  (default: auto). Per-read
                  methylation calls (MM/ML tags) in the read views: auto embeds every one of
                  the three the alignments carry, a list only those, none leaves them out.
--pileup-window   Bases shown either side of the variant, 10–500 (default: 50).
--pileup-max-reads  Reads drawn per sample in a read view (default: 150).
--pileup-max-variants  Most variants reads are extracted for (default: 1000).
--pileup-max-mb   Size budget of the embedded read views, MB (default: 2).
--sv-views        auto | none | all  (default: auto). Read views of the structural variants,
                  drawn when a tumour alignment is found; `all` also says why when there are
                  none. See SV read views.
--sv-view-window  Bases shown either side of an SV breakpoint, 200–50000 (default: 2000).
--sv-view-max-reads  Reads listed per sample in an SV view (default: 80; the normal lists half).
--sv-view-max-mb  Size budget of the embedded SV views, MB (default: 3).
--output          Output HTML path  (default: <sample-id>_report.html in current dir); a
                  missing directory is created. The small-variant TSV is written to the same
                  directory; if a render writes none, an older <sample-id>_small_variants.tsv.gz
                  found there is left in place with a warning that it does not belong to this report.
--title           Browser-tab title of the HTML (default: "LRSomatic Report – <sample-id>").
                  The title line on the page itself does not change
--version, -V     Print the version and exit
```

## Key findings

The label was called "Tier" before 2.5.1; it is "Priority" now because in diagnostics "tier"
means the AMP/ASCO/CAP tiers, which these are not.

A **finding** is an event in a gene of a ticked gene list that carries evidence of being a
driver. There is no built-in cancer-gene catalogue, by decision: a gene is only considered when
it is on a list. Findings are computed for every embedded list at render time, and the table
shows the rows of the lists ticked in the report. A gene's `role` column in the list
(oncogene / tumour suppressor, see [Gene roles](#gene-role-role)) adjusts some priorities.

The table has **one row per gene**, listing each of its alterations (for example a homozygous
deletion from copy number and the structural variant that causes it); the priority shown is the
gene's strongest, and genes are ordered by it. A rearrangement with breakpoints in two listed
genes is one row for the pair (`EWSR1–ATF1`; an en dash, because which partner is 5′ is not
established), matched by either gene's list or a Custom… entry for either gene.

**Tumour-only samples.** Without a matched normal, small-variant findings can include germline
variants. The report says so above the table and shows VAF for judgement (a heterozygous
germline variant sits near 0.5, or near 1 under LOH). When the pipeline reports that ClairS-TO's
germline tagging (Verdict) was skipped — it skips above purity 0.6 — a second warning names the
reason and the purity used, here and in the small-variant section: the calls then likely contain
many germline variants.

### Small variants

Considered when the gene is in the list's small-variant scope:

| Priority | Rule |
|---|---|
| 1 | ClinVar pathogenic or likely pathogenic ("Conflicting classifications" never counts). ClinVar classifies the variant, so when VEP lists several genes for it, only the genes where it is coding or at a splice site get the credit (not a gene merely downstream or upstream of it); a variant coding in none of its genes keeps it on all |
| 1 | VEP impact HIGH (truncating: stop gained, frameshift, splice donor/acceptor, start lost, transcript ablation; or another HIGH consequence) |
| 2 | VEP impact MODERATE with a damaging prediction: AlphaMissense *likely pathogenic*; where AlphaMissense gives no call, EVE pathogenic; failing both, SIFT *deleterious* together with PolyPhen *probably damaging* |

Role adjustments: a truncating variant in an **oncogene** drops to priority 2 (unless ClinVar
calls it pathogenic). A qualifying variant in a gene that also shows copy-number loss of
heterozygosity is a likely biallelic loss (see [Second hit: LOH](#second-hit-loh)).

### Structural variants

Both callers are evaluated. Calls of the two callers whose breakpoints both agree within
**1 kb** (and within half the event's size, so neighbouring small deletions stay apart) are one
event: it is listed once, naming both callers, and typed by whichever caller typed it — a
Severus "intra-chr breakend" matching a SAVANA deletion reads as a deletion. Within a gene,
events are listed per event class.

| Priority | Rule |
|---|---|
| 1 | A breakpoint lies inside the gene |
| 1 | A deletion or duplication of **at most 3 Mb** covers the gene |
| 1 | Padfoot rates the event `HIGH*` and names the gene |
| 2 | One of the first two, but Padfoot annotated the call and rated it below HIGH |
| 2 | A deletion/duplication/insertion with a breakpoint in the gene and neither a VEP nor a Padfoot annotation (exon effect unknown) |
| 3 | A deletion/duplication/insertion with a breakpoint in the gene that VEP annotated without a HIGH (exon) effect and Padfoot did not rate HIGH — mostly small intronic deletions. Translocations and other junctions are exempt: an intronic breakpoint is how a fusion looks |
| 3 | A non-translocation event of at most 3 Mb at an immunoglobulin / T-cell receptor locus (`IGH`, `IGK`, `IGL`, `TRA/D`, `TRB`, `TRG`, …): physiological V(D)J recombination |
| 3 | "Near": a breakend within 1 Mb of the gene (100 kb for other event types) without touching it; at most 3 such rows per gene, and none for an event already listed with stronger evidence for the gene |

A gene that merely lies inside a larger event (for example a 40 Mb inversion or deletion) is
not an SV finding; it is left to the copy-number rows. That includes a gene VEP names on a
breakend record (VEP lists every gene a same-chromosome breakend spans): wherever a list gives
the gene coordinates, "breakpoint in" needs the breakpoint inside it, and "focal deletion /
duplication covers" needs the event's span to overlap it (VEP also names genes up to 5 kb
up- or downstream).

**Whitelist-rescued SVs.** With `--severus_whitelist`, Severus keeps calls that failed its own
filters when they lie in the whitelist regions, and tags them `INFO/WL_RESCUE` (most have one or
two supporting reads; on a 30x sample with `--whitelist-single-read any` they were 9,388 of
9,711 records). Such a finding gets its own label, **Rescued**, below priority 3: it is hidden until
"Show whitelist-rescued SVs" is pressed, and its evidence names the rescue reason, any filter
the call failed and its read support. A rescued call whose evidence would only be priority 3 is not
listed; one that SAVANA also made is not rescued (the event stands with SAVANA's call). The
same choice shows or hides rescued rows in the SV table and their circos labels; the SV card
counts them apart ("Severus 323 (+9,388 whitelist-rescued)"), and the genome circos does not
draw them. ShatterSeek and ReConPlot were given every call. A non-PASS record that was not
rescued is not shown at all, as for small variants; this applies to both callers, but SAVANA's
somatic VCF holds PASS records only (its noise calls stay in `classified.vcf`), so in practice
it drops Severus records.

### Copy number

From the gene-level calls of the copy-number section:

| Priority | Rule |
|---|---|
| 1 | Amplification — not listed at all for a tumour suppressor |
| 1 | Homozygous deletion, or loss to N copies below the high-ploidy threshold — either one priority 2 for an oncogene ("deletion of an oncogene" / "loss of an oncogene") |
| 3 | Either call in a **pseudoautosomal region** (reads from the chrX and chrY copies map to one of them, so a PAR gene can read CN 0 with nothing deleted) or at an **IG/TR locus** (physiologically rearranged and deleted in lymphocytes) |
| 3 | Either call resting on **short or low-confidence segments**: the segments carrying the gene's call total less than **50 kb** (one bin at Wakhan's default bin size, which the pipeline keeps), or the lowest Wakhan confidence among them is below **0.4**. A gene placed by Wakhan's per-gene file is judged on the profile segments under it. ASCAT segments have no confidence and are judged on length only |

Loss of heterozygosity is not a finding on its own; it is noted on the gene ("LOH in gene").
Priority 3 alterations are hidden until "Show lower-confidence findings" is clicked, and
whitelist-rescued SVs until "Show whitelist-rescued SVs" is.

### Second hit: LOH

A listed gene with a qualifying small variant, or a structural variant that disrupts it
(breakpoint in the gene, a focal deletion covering it, or Padfoot `HIGH*`; not a "near",
V(D)J or whitelist-rescued call, not a deletion/duplication/insertion whose exon effect VEP or
Padfoot rates below HIGH or that neither annotated, and not a duplication that contains the whole gene
and so leaves it intact), that also has copy-number **LOH** (no minor
allele over the gene, as in the copy-number table) is a likely biallelic loss. The line's
alteration reads "… + LOH" (`p.Gly266Val + LOH`; a rearrangement joining two listed genes names
the one with LOH), its evidence "possible biallelic (LOH)", and priority 2 is lifted to 1. The
same holds for the small variants of the HMF driver list. It applies to every gene but an
**oncogene** (tumour suppressors, genes of both roles, and genes no list gives a role), since LOH
of a mutant oncogene allele is no dropout. The role is read as the variant tables show it: the
curated lists decide (two that disagree make "both", which is marked), and the HMF list's role
counts only for a gene none of them gives one; it applies to a list's own line and the HMF line
alike.

An SV can make its own LOH: a heterozygous deletion is LOH, and an unbalanced rearrangement (a
lost derivative, a terminal loss) leaves LOH from its breakpoint onwards. So an SV counts as a
second hit only when the run of LOH segments over the gene reaches more than **1 Mb** beyond the
event — beyond a deletion on either side, beyond the breakpoints inside the gene on **both** sides
for any other call. The run is followed from segment to segment, across the gaps between ASCAT's
segments and through any piece at CN 0, and stops at the first segment with a minor allele;
without copy-number segments an SV is never marked.

**Custom… lists.** A list typed into the report matches by gene symbol among the findings of the
embedded lists and among up to 500 small variants outside them that are ClinVar (likely)
pathogenic or HIGH impact (the strongest first). SV and copy-number findings exist only for
genes on an embedded list.

## Copy-number calls

Segments come from Wakhan's rank-1 `integer_profile.bed` (haplotype-resolved) — or, for Wakhan
builds that write none, its `bed_output/*_copynumbers_segments_HP_{1,2}.bed` pair — else ASCAT's
`segments_raw.txt`. The best-ranked Wakhan solution with a readable profile is used, and the
section names its rank. The purity and ploidy used are those of the same source, so the thresholds
and the segments share one ploidy scale; every source found (Wakhan cell purity, ASCAT, SAVANA)
is listed, because they can disagree.

**Wakhan segments without copy-number support are masked** (ASCAT segments never are). A masked
segment has no copy number at all — not in the gene calls, the genome-level WGD / LOH fractions,
the estimated ploidy, the circos ring, the profile plot or the HMF calls — so a gene on masked
segments only reads **no segment**, never a homozygous deletion:

- **No reads on either haplotype** (median coverage 0 on both) is no data, wherever it is. These
  are mostly centromeres, heterochromatin and acrocentric arms, where Wakhan writes state 0 for
  lack of reads; a real clonal deletion cannot be told apart from them without reads either.
- **State 0 with more coverage than a deletion can leave.** At purity *p* and ploidy *P*, a clonal
  homozygous deletion keeps only the normal cells' reads: 2(1 − *p*) / (*p* × *P* + 2(1 − *p*)) of
  the autosomal median total coverage (HP1 + HP2, length-weighted, over segments with reads), half
  that on chrX/chrY in a male — except in the pseudoautosomal regions, where a male has two copies
  (a segment counts as pseudoautosomal when at least half of it lies in PAR1 or PAR2 of the
  report's reference). A state-0 segment is masked when its total coverage is more than
  **1.5×** that **and** more than **10 %** of the median. The 10 % floor keeps a real deletion's
  few residual (mismapped) reads from masking it where the expected coverage is near 0, at purity
  close to 1. The check needs Wakhan's coverage columns, a purity, a ploidy and an autosomal median;
  without any of them it is not applied, state-0 segments are called as before, and the footnote
  under the gene-level table says so. Without coverage columns neither rule can run, and the
  footnote says that instead of counting zero segments without reads.

A row of Wakhan's per-gene file is masked the same way. Wakhan copies each row's state from the
segment holding the row's start, so the row is masked when that segment is; a row that only runs
on into a masked segment keeps its call, as a gene with coordinates over the same span does. A
state-0 row is also held to the coverage rule on its own coverage (`actual_coverage_hp1` +
`actual_coverage_hp2`, Wakhan's mean allele depth at the phased heterozygous SNPs in the gene).
That coverage is 0 where the gene has no phased heterozygous SNP, not where it has no reads, so a
0 there masks nothing.

The footnote also counts the segments masked each way. The 1.5× tolerance comes from the twelve
COLO829 / CCS15 / HG008 cell-line runs (ONT and PacBio, paired and tumour-only): the CDKN2A/B
deletion of CCS15 sits at 0.3–1.1× the expected coverage in all four of its runs, and state-0
segments with plainly too much coverage sit higher — a 21 Mb chr4 "deletion" at 69 % of the median
(1.7×), and HG008 segments at 18–59 % of the median (5.9–8.8×). The cut is not clean: among
segments above the floor the highest kept is at 1.48× and the lowest masked at 1.55×, and segments
of unknown truth fall on both sides. The 10 % floor lets three small segments of the two
near-purity-1 COLO829 runs stay state 0 (the CT47A tandem array on chrX at 2–7 % of the median, a
chrY pericentromeric segment at 5 %); none overlaps a listed gene, and no floor low enough to mask
them would leave room for residual reads. It cannot help on a low-purity solution, where a deletion
and a single-copy loss leave similar coverage.

**Purity disagreement warning.** Only each caller's top solution is compared — Wakhan's rank used
for the segments, normally rank 1 (`solutions_ranks.tsv`, cell purity), ASCAT's fit (`purityploidy.txt`) and SAVANA's rank 1
(`*_fitted_purity_ploidy.tsv`); a caller that was skipped, failed or wrote no purity drops out,
and with fewer than two left there is nothing to compare. When the highest and lowest purity
differ by **0.2 or more** (`--purity-spread-warn`), a warning box opens the overview and the
copy-number section, naming every caller's purity and ploidy, and the purity biomarker is
marked "check". When the ploidies also differ **1.6-fold or more** (e.g. 1.92 vs 4.02), it adds
that the callers disagree about whole-genome doubling; a ploidy difference alone does not warn
(the whole-genome duplication biomarker already flags an ASCAT/segment disagreement). The 0.2
default comes from the 22 renders with two or more estimates in the November 2026 test
campaign: callers on the same sample routinely differ by 0.07–0.18, and the five at 0.21–0.32
were the samples whose solutions genuinely conflict (e.g. CLL4: Wakhan 0.50 tetraploid vs ASCAT
0.82 diploid).

**Purity × ploidy plot.** The first copy-number tab, **Purity & Ploidy**, draws every caller's solutions as purity
against ploidy: each caller's top solution — the same one the warning above and the "Purity /
ploidy" line of the gene-level section compare — as a large filled point, Wakhan's other ranked
solutions (`solutions_ranks.tsv`) and SAVANA's (`*_ranked_solutions.tsv`) as small hollow points
in the caller's colour, and the solution whose purity and ploidy the copy-number calls use ringed.
Wakhan's top solution is the rank its copy-number profile came from — normally 1, but rank 1 is
then one of the hollow points when its profile could not be read — hence "other ranked solutions",
not "lower-ranked".
A solution without both a purity and a ploidy is left out; with none left the tab says so instead
of drawing a plot. Under the plot a table lists each caller's top solution — caller, rank, purity
and ploidy to two decimals, as the gene-level "Purity / ploidy" line prints them — and which one
the copy-number calls use ("comparison only" for the others; with no segments at all nothing is
called, and the reported purity's row says so). The purity-disagreement warning stays above the tabs.

**SAVANA's copy number is shown, never used.** SAVANA writes only fractional copy number per
segment, and many short segments (hundreds below 1 Mb on a real sample), so the **SAVANA** tab
draws a profile this report derives from its `*_segmented_absolute_copy_number.tsv`, not one
SAVANA wrote:

- each segment's total is rounded to the nearest integer (floored at 0), and its minor-allele copy
  number too, clamped to at most half the total so the major allele is never below it; a segment
  without a minor-allele estimate keeps none;
- neighbouring segments on one chromosome are merged when their rounded totals are equal, they are
  at most **1 Mb** apart, and their minors agree — a segment without a minor joins the run before
  it (or the one after, at the start of a run) and takes its minor;
- the two tracks are total and minor allele, each drawn 0.09 above or below its value (like the
  Wakhan profile's) so equal values stay apart;
- only focal events are widened to the visible minimum (0.1 % of the genome drawn): a rounded
  total of **0**, or of **5** or more (the amplification threshold). Other short segments are
  drawn at their true width, so leftover fragments at ordinary copy numbers do not dominate.

The caption says the rounding and merging are the report's, gives SAVANA's rank-1 purity and
ploidy, the number of SAVANA segments before and after (on the chromosomes drawn), the share of
the genome drawn (length-weighted) whose SAVANA total is more than **0.25** from an integer — a
high share means the integer states fit SAVANA's values poorly — the segments without a
minor-allele estimate, and the cap. SAVANA's unrounded segments are drawn only with
`--embed full`, in a collapsed "SAVANA's unrounded segments" box under the rounded profile: two
tracks, total and minor, so a segment SAVANA gave no minor-allele estimate still shows its total,
on the same capped, focal-widened axis as the Wakhan profile (every segment shorter than the
minimum widened). Where total and minor coincide (both 0 in a homozygous
deletion) the two lines are nudged 0.07 apart so neither hides the other; a value above the cap is
marked with one decimal below 10 and as an integer from 10 up. A slim report says the box exists
and names the file. None of SAVANA's segments enter the gene-level calls, the genome-level WGD / LOH, the
circos, the HMF calls or the key findings; SAVANA's purity and ploidy only take part in the
comparison above. With a SAVANA purity fit but no segments file the tab says so and names the file.
SAVANA writes none of its copy-number files when it finds no fit — only `No_fit_found_PARAMS.tsv`,
which the tab reports when it is in `variants/savana/`; without any SAVANA file the tab says that no
SAVANA copy-number output was found (not run, or no fit), since the two cannot be told apart.

Calls follow the COSMIC Cancer Gene Census CNA definition, on the total copy number of the
segments overlapping each gene:

| Ploidy | Amplification | Homozygous deletion / loss to N copies |
|---|---|---|
| ≤ 2.7 | total CN ≥ 5 | total CN = 0 |
| > 2.7 | total CN ≥ 9 | total CN < ploidy − 2.7 |

Above ploidy 2.7 the deletion threshold can be met with copies left (CN 1 at ploidy ≥ 3.71,
CN 2 from 4.71): such a call reads **loss to N copies** (`loss to 1 copy`, `loss to 2 copies`;
key findings add the expected CN, `loss to 1 copy (CN 1 of 4)`), and only a total CN of 0 reads
homozygous deletion. Both are priority 1 key findings. It is not called a deletion because
cBioPortal's "deep deletion" means CN 0, and no source uses "deletion" while a copy remains.
(Internally the call is `deep loss`.)

On chrX/chrY **in a male**, which carry one copy where an autosome carries two, the deletion
column is applied to **half the ploidy**: at ploidy 4 a male's X is expected at two copies, so
it is deleted only at CN 0 (half the ploidy, 2, is ≤ 2.7), and CN 1 there is called `loss`,
not the priority-1 "loss to 1 copy". The amplification cut-offs (5 and 9) are absolute and the same
on every chromosome. The pseudoautosomal regions (PAR1 and PAR2, per reference) carry two copies
in a male and are called like an autosome, except that LOH is not called there in a male (reads
from the X and Y copies map to one of them, so the allele ratio is as unreliable as the copy
number); a gene counts as pseudoautosomal when at least half of its span lies in one.

Otherwise a gene is a **gain** or a **loss** against the expected copy number,
round(ploidy) — and on chrX/chrY in a male, outside the pseudoautosomal regions,
max(1, round(ploidy / 2)). Loss means a total CN below the expected one with at least one copy
left; above ploidy 2.7 that can be more than one copy lost, and need not be heterozygous (2:0 at
ploidy 4 is a loss).

A gene is listed when it is on an embedded gene list and has coordinates: its own, borrowed
from another list, or the segment Wakhan's per-gene file places it in. It takes its call from
every segment overlapping its span by at least 1 bp — no minimum fraction of the gene is
required, and a part of the gene that no segment covers is ignored. With several segments the
most severe call wins (amplified on its highest segment, deleted on its lowest), and the gene
is marked *partial* when its segments disagree. A gene that no segment overlaps has no call and
reads **no segment**. The same explanation is printed under the table. **LOH** means no minor
allele on a non-zero segment where two alleles are expected, and is not called in a male's
pseudoautosomal regions. If ASCAT
inferred a different sex from the one passed with `--sex`, the section warns that the chrX/chrY
calls may be wrong.

Whole-genome duplication is called when the major allele is ≥ 2 over more than half of the
autosomal length; the LOH fraction is the autosomal fraction with no minor allele. ASCAT's own
WGD / LOH / GI metrics are shown alongside when present.

Gene positions come from the gene list's coordinates. A gene without coordinates is called
only where Wakhan's own per-gene file lists it (rows with a haplotype state above 100 are
dropped as implausible).

## HMF driver annotation

An optional section, on only when `--hmf-driver-panel` and `--hmf-ensembl-data-dir` are given:
it applies the [Hartwig Medical Foundation](https://github.com/hartwigmedical/hmftools)
(WiGiTS / [oncoanalyser](https://github.com/nf-core/oncoanalyser)) driver catalogue to this
sample's long-read calls. Without those flags the report is unchanged. The resource files are
the user's own copy of the oncoanalyser resource bundle — nothing from it ships here. The bundle
is GRCh38. **On CHM13** the resources must be a copy lifted over by LRSomatic's `HMF_LIFTOVER`,
which declares its build in a one-line `REFERENCE` file (`t2t`) inside the Ensembl data cache
directory, and `##assembly=` in the hotspot VCF. Undeclared resources are GRCh38: on a CHM13
report they are skipped with a warning, and resources declaring another build than the report's
are an error. Bundles v2.x and
v3.x are both read (columns by name; v2's `IG_*` fusion types and `IG_RANGE` are v3's
`ENHANCER_*` and `ENHANCER_RANGE`). It is a re-implementation of HMF's *reporting rules* on other
callers' output, not PURPLE or LINX, and the section says so.

The driver panel is also added to the gene lists as **`hmf_driver`** (gene spans from the
Ensembl cache, role ONCO → oncogene, TSG → tsg), together with the partner genes of the
known-fusion file for structural variants only (EWSR1, ATF1 and the like are seldom driver-panel
genes). Its roles fill the `role` columns of the variant tables only for genes no other list
gives a role (see [Gene roles](#gene-role-role)). It is not ticked on load unless `--gene-panel hmf_driver` is given. Ticking it filters the gene-level copy number and SV tables to
those genes, and fills the overview's **key findings with this section's own calls** rather than
the generic rules: every reported small variant (priority 1); AMP and DEL from ASCAT or Wakhan
(priority 1), PARTIAL_AMP (priority 2) — either one priority 3 under the same demotions as the generic
copy-number rules (pseudoautosomal region, IG/TR locus, or segments behind the call under 50 kb
or below Wakhan confidence 0.4; see [Copy number](#copy-number)); a DEL called only by an SV caller (priority 2 up to 3 Mb, priority 3
above it, since it may be heterozygous); every reported fusion (priority 1 at HMF likelihood HIGH,
priority 2 otherwise), as one row per gene pair (`EWSR1–ATF1`) naming the callers. If the HMF step
fails to load, the list falls back to the generic rules. With HMF and another list both ticked,
an alteration both report — the same small variant, or a loss (homozygous deletion / loss to N
copies vs DEL) or gain (amplification vs AMP / PARTIAL_AMP) of the same gene — is one line
carrying both lists' evidence and lists (`TP53 p.Gly266Val + LOH`, "AlphaMissense likely
pathogenic … · HMF: hotspot …"), when both lines have the same priority; lines of different
priorities stay apart (a priority-3 HMF "DEL (SV deletion)" is not folded into a priority-1
homozygous deletion). With one of them ticked it shows that list's own line. Fusions and the
generic SV rows are never merged.

**Small variants.** A somatic variant in a DriverGenePanel gene is classified on that gene's HMF
canonical transcript (VEP rows annotated on any other transcript are ignored). When VEP's
transcript ids are not HMF's Ensembl GRCh38 ones at all — CHM13's rapid-release cache
(`ENST0522…`), or a `--refseq` run — none could match, so VEP's own canonical transcript
(`CANONICAL=YES`) stands in, the gene matched by symbol; the footnote says which rule applied. It is classified as
NONSENSE_OR_FRAMESHIFT (frameshift, stop gained, stop lost, start lost), SPLICE (splice donor,
splice acceptor, splice donor 5th base) or MISSENSE (missense, inframe insertion/deletion,
protein altering), first match in that order. It is **reported** when the gene's
`reportMissense` / `reportNonsense` / `reportSplice` flag for that class is true, or when it is a
known hotspot and `reportSomaticHotspot` is true. A hotspot (`--hmf-hotspots`) matches on exact
alleles, or on the same gene and protein change with other alleles (an MNV hotspot called as
separate SNVs; VEP's 3-letter `p.Val600Glu` is compared to the file's 1-letter `p.V600E`). Hotspots in genes outside the panel (and non-coding ones outside it) are listed,
not reported; a non-coding hotspot of a panel gene — the TERT promoter — is reported.
`--hmf-actionable-bed` only marks variants inside ActionableCodingPanel: HMF uses that file for
SAGE's more sensitive calling tier, and it says nothing about actionability.

**Copy number.** ASCAT and Wakhan are called **separately**, each on its own segments and ploidy,
over the gene's canonical exons, for genes with `reportDeletion` or `reportAmplification`:
DEL = minimum total CN **< 0.5**; AMP = minimum total CN **> amplificationRatio × ploidy**
(amplificationRatio from the panel, default **3**; halved on chrX in a male); PARTIAL_AMP = only
the maximum exceeds it. Wakhan's masked segments (no reads, or state 0 with more coverage than a
deletion leaves; see Copy-number calls above) are left out, so a gene there is "uncovered" rather than deleted; the footnote lists uncovered genes per source, because an ASCAT
gap can hide a homozygous deletion. In addition, every **deletion called by an SV caller**
(Severus DEL, SAVANA `+-` pair) that removes canonical exons of a `reportDeletion` gene is listed
— whatever the copy number says, and possibly heterozygous, and however large (SAVANA's typed `+-`
pairs can span tens of Mb). A gene called by several sources has one row per source, side by side.
No call is dropped: a **Show** switch above the copy-number and fusion tables turns each source
(ASCAT, Wakhan, Severus SV, SAVANA SV; Severus, SAVANA) off and on in the browser.

**Fusions** (`--hmf-known-fusions`). Each SV — Severus and SAVANA separately — is placed on
canonical transcripts using its breakend orientation (Severus: from `INFO/STRANDS`, see "SV read
views"; SAVANA: from the VCF bracket notation): a gene is
the 5′ partner when its strand equals the orientation; a 5′ breakend must lie inside its gene, a
3′ one inside or upstream of a coding gene with at least two exons, and not in its 3′UTR. As in
LINX: breakend in intron *k* → fused exon *k* on the 5′ side, *k* + 1 on the 3′ side; a 3′
breakend upstream of its gene fuses to exon 2 (exon 1 has no splice acceptor); an exonic
breakend joined to an intronic one is spliced round its exon (*k* − 1 on the 5′ side, *k* + 1 on
the 3′ side). Classified in LINX's order: KNOWN_PAIR; EXON_DEL_DUP (same gene,
both fused exons within the listed ranges); PROMISCUOUS_3 / PROMISCUOUS_5 / PROMISCUOUS_BOTH,
whose listed exon ranges set "known exons" and gate the high-impact flag; IG/enhancer known
pairs (one breakend in the enhancer range with the listed orientation, the partner gene within
**1 Mb** upstream or the listed downstream distance); promiscuous IG/enhancer partners (one
breakend in the range, the other inside or within **1 Mb** upstream of a coding gene, placed as
a 3′ partner; never reported); PROMISCUOUS_ENHANCER_TARGET (a breakend in the listed range). An
SV with both breakends inside one IG/enhancer range is a rearrangement within the locus (V(D)J
recombination) and is never an enhancer fusion. A 3′ breakend may lie up to **100 kb** upstream of a known-pair or high-impact
gene, **10 kb** otherwise. **Frame**, LINX's rules: the 5′ fused exon's end phase against the
3′ fused exon's start phase; exon to exon, the exact phase of the two breakend bases. A 5′UTR or
non-coding 5′ breakend joined to a 5′UTR 3′ exon is in frame (the 3′ partner's own start codon is
used). 5′UTR → coding and coding → 5′UTR are fusions only for a known pair. Skipping exons can
restore the frame. Likelihood HIGH for known pairs, exon deletions/duplications, enhancer known
pairs and fusions within known exons, LOW otherwise. **Reported:** a promiscuous fusion only in
frame, and through skipped exons only for a high-impact or known-exon partner; a known pair in
frame, or out of frame only from a 5′UTR/non-coding 5′ breakend more than **1 Mb** away (or on
another chromosome); an exon deletion/duplication in frame, or with both breakends in exons.
A matching step that fails is shown as a warning in its tab, never as "none found".

**Not reproduced:** dNdS driver likelihood, biallelic status and germline reporting (PURPLE);
SV chaining, protein-domain and NMD checks, alternative (non-canonical) transcripts (LINX); PURPLE's splice
definition (VEP's consequences stand in); effects seen only on a non-canonical transcript under
VEP `--per_gene` (e.g. CDKN2A p14ARF); PURPLE's purity-adjusted copy number. Segmental-duplication
genes can still be called deleted where a caller writes CN 0 with reads present.

## Mutational signatures

COSMIC signatures (v3.6 when the pipeline used it) as fitted by SigProfilerAssignment. Per
context:

- **Few mutations** is flagged below 200 SBS, 50 DBS or 100 ID mutations; **poor fit** when the
  cosine similarity of the reconstruction is below 0.90.
- Signatures contributing **at least 5%** in an *unflagged* context are carried to the
  overview's "Dominant signatures". A flagged context is still shown in its section, but never
  reaches the overview.
- ID83 signatures are fitted against COSMIC's GRCh37 set whatever the alignment reference, and
  long-read indel calls in homopolymers can inflate replication-slippage and mismatch-repair
  indel signatures. On the long-read samples checked, the ID fit fell just below the cosine
  threshold.
- Aetiologies come from a bundled, deliberately conservative lookup
  (`assets/signatures/cosmic_v3.6_aetiology.tsv`): where COSMIC's proposed aetiology is not
  certain it reads *Unknown*, and a signature absent from the lookup reads *not in lookup*.
  Possible sequencing artefacts are marked.

## Report size and `--embed`

With the default `--embed slim`, reports measured **4.5–6.4 MB** on five real samples (v1.x
reports that embedded Wakhan's interactive plots ran to 30–90 MB); `--embed full` was 15 MB on
one of them. Slim mode embeds:

- small-variant rows that are VEP impact HIGH or MODERATE, ClinVar pathogenic / likely
  pathogenic, or in an embedded gene list's small-variant genes — the table says how many of
  the total are shown, and the full table is always in `<sample-id>_small_variants.tsv.gz`;
- the rank-1 Wakhan profile only, and SAVANA's rounded profile but not its unrounded segments (the
  rounded SAVANA profile and the purity × ploidy plot are one small SVG each, about 47 kB and
  7 kB on CCS15-ONT, and always embedded);
- no genome-wide ReConPlot figure (at page width it is unreadable), and per-chromosome
  figures only for chromosomes with a high-impact call: a ShatterSeek chromothripsis call or
  an SV with a Padfoot cancer-gene rating, `HIGH_ONCO` or `HIGH_TSG`, or a
  priority 1–2 SV or copy-number key finding of a gene list (shown while that list is ticked).
  Padfoot's plain `HIGH` does not count: it is common in large fragile-site genes, and neither
  does a whitelist-rescued SV (hidden by default everywhere else). All of these are embedded,
  but only the chromothripsis figures are shown on opening: tickboxes above the figures
  ("Show figures for") add the Padfoot and key-finding figures, and a chromothripsis reason
  follows the ShatterSeek tier selector. A combination with no chromothripsis figure shows a
  note naming what hides the figures and what shows them — an unticked reason, an unticked
  gene list (key-finding figures need their list ticked too) or the ShatterSeek tier — not an
  empty block. At most 12 chromosomes are embedded per combination, best reason first
  (chromothripsis, Padfoot, priority-1 then priority-2 findings); the footnote names the rest;
- every ReConPlot **focus** figure (`reconplot/<combination>/focus/`, the regions and genes the
  pipeline was asked to draw), as a "Your regions" block that opens the ReConPlot section; the
  automatic per-chromosome figures then follow under their own heading. The whole ReConPlot
  section is collapsed by default (click its title to expand it), so none of its figures
  print unless it is open;
- the first six CoRAL amplicon plots;
- no ASCAT diagnostic plots (GC correction, tumour separation).

`--embed full` embeds all of the above. Every count in the report (TMB, small-variant counts,
key findings) is computed from the full table in either mode.

**The complete small-variant table travels inside the report too** (`--embed-full-table yes`,
the default): the exact bytes of `<sample-id>_small_variants.tsv.gz`, base64-encoded in an
inert element that nothing reads on load. The notice above a slim table offers **Download full
table** — which saves that file, offline and from `file://`, with no decompression — and **Show
all variants in the table**, which unpacks it in the browser (`DecompressionStream`, in current
Chrome, Edge, Firefox and Safari; the button is not offered where it is missing) and loads
every row into the table, gene-list chips and column filters included. With `--embed full` the
rows are already in the table, so only the download is offered. The payload costs about 4/3 of
the sidecar's size: measured +0.13 MB on a matched sample with 4,473 variants (88 KB sidecar),
+1.2 MB with 51,692 (865 KB) and +2.2 MB with 94,738 (1.6 MB). The sidecar takes 17-20 bytes per
variant, so the default 5 MB cap (`--embed-full-table-max-mb`) holds roughly 250,000-300,000
variants and adds at most about 6.7 MB to the report. Above the cap the table is not embedded and
the notice points at the file next to the report, as with `--embed-full-table no`.
The sidecar is always written either way.

**Embedded PNG figures are palette-quantised** (`--png-quantise yes`, the default): every
ReConPlot, CoRAL and ASCAT PNG goes through `pngquant --quality=95-100 --nofs --strip
--skip-if-larger` and the smaller result is embedded. This is lossy: the figures in the report are
**not pixel-identical** to the pipeline's files. On a tumour-only sarcoma sample with 43 embedded
PNGs it took them from 8.19 MB to 3.07 MB, with pngquant's own quality score 97-100 on every
image and a worst-case PSNR of 48 dB (under 0.5 % of pixels more than 8 levels off in any
image). A figure keeps its original bytes whenever pngquant's score falls below 95, the result
would not be smaller, pngquant fails, or it is not installed (the render log says so); the
render never fails because of it. Dithering is off: the figures are mostly flat colour, where it
costs bytes and leaves specks along colour edges. The one gradient figure, ASCAT's sunrise plot,
loses some of its colour steps, visible only when zoomed in. `--png-quantise no` embeds the files
as they are.

**Wakhan's interactive Plotly plots are no longer embedded.** They remain in the pipeline's
output, under `wakhan/solution_rank_<N>/integer_profile.html` and
`wakhan/*_heatmap_ploidy_purity.html`; the report names them.

> **Changed in 2.5.3:**
> - **A variant or SV plus copy-number LOH reads as a likely biallelic loss.** A qualifying small
>   variant, or an SV that disrupts the gene, in a listed gene with LOH reads "… + LOH" and
>   "possible biallelic (LOH)", and priority 2 is lifted to 1. This now applies to every gene but
>   an oncogene (it was tumour suppressors only, so lists without roles never got it), to SVs, and
>   to the HMF driver list's small variants. An SV must have LOH reaching more than 1 Mb beyond it,
>   since a deletion or an unbalanced rearrangement makes its own LOH (see
>   [Second hit: LOH](#second-hit-loh)).
> - **One line per alteration across a list and the HMF driver list.** With both ticked, a small
>   variant or a copy-number loss/gain both report at the same priority is one line carrying both
>   lists' evidence; with one ticked, that list's own line shows.
> - "LOH in gene" is decided per line, so it no longer disappears depending on the ticked lists.

> **Changed in 2.5.2:**
> - **Dark mode is readable throughout.** Links, the active contents entry, footnote file paths,
>   the table "Search:" label, the read-view and SV-view drop-downs and panel titles no longer
>   render light-theme ink or paper on the dark page.
> - **Table cell tints survive dark mode** (impact, pathogenic class, SV type, Padfoot HIGH,
>   multi-caller) as dark washes; they were removed there before. The circos legend swatches sit
>   on a chip of the plate's paper so every colour shows.
> - **Amber and green text meets WCAG AA in light mode** ("Priority 2", the tumour-only badge,
>   "check", "Reliable fit").
> - **A selected SV row is marked once**, not at the edge of every cell.
> - **Very wide CoRAL amplicon figures take the full row**, and every amplicon figure opens at
>   full size on click (Enter or Space from the keyboard, Esc to close).

> **Changed in 2.5.1:**
> - **"Priority" replaces "Tier"** for the key findings, everywhere the report says it: in
>   diagnostics "tier" means the AMP/ASCO/CAP tiers, which these are not. The rules are unchanged.
>   ShatterSeek's PCAWG tiers (HC1–HC3) keep their name.
> - **Shorter key-findings table**: denser rows, and a long table scrolls inside a box (60% of the
>   window height, header kept in view) so the next section stays close. Print lists every row.
> - **The chromothripsis selector opens on HC1 only** (was all tiers), in the overview card, the
>   Chromothripsis section and ReConPlot alike.
> - **dbSNP and COSMIC ids in the small-variant table are links**, as ClinVar variation ids were.

> **Changed in 2.5.0:**
> - **SAVANA copy number and a purity × ploidy plot.** The copy-number section gains a **SAVANA**
>   tab (its fractional total and minor-allele profile, for comparison only — the calls still come
>   from Wakhan, else ASCAT) and a plot of every caller's top and other ranked
>   purity/ploidy solutions. Pipeline reports show the tab only once the pipeline stages SAVANA's
>   segments and ranked solutions under `variants/savana/`. See [Copy-number calls](#copy-number-calls).
> - **SAVANA's profile is rounded and merged, and purity/ploidy has its own tab.** SAVANA's
>   fractional, heavily over-segmented copy number is drawn as integer states, with equal
>   neighbours up to 1 Mb apart merged and only total-0 or total ≥ 5 events widened; the caption
>   says this is the report's doing, counts the segments before and after, and gives the share of
>   the genome more than 0.25 from an integer. SAVANA's unrounded segments are drawn only with
>   `--embed full`. The copy-number tabs are now **Purity & Ploidy** (the purity × ploidy plot,
>   moved from above the tabs, and a per-caller table of top solutions), ASCAT, Wakhan, SAVANA; the
>   purity-disagreement warning stays above them. See [Copy-number calls](#copy-number-calls).
> - **Wakhan copy number needs coverage support** (#39). A Wakhan segment with no reads on either
>   haplotype is no data everywhere — before, only over a reference gap band, and only in the
>   `bed_output/` HP-pair layout: from `integer_profile.bed` it was always read as CN 0, which called
>   NBEAP1, NOTCH2 and other pericentromeric genes homozygously deleted in every paired run. A
>   state-0 segment with more than 1.5× the coverage a clonal deletion leaves at the solution's
>   purity and ploidy, and more than 10 % of the median, is masked too. An amplification or deletion key finding on segments shorter
>   than 50 kb or below Wakhan confidence 0.4 is tier 3. The gene-level footnote counts the masked
>   segments and names the Wakhan rank used, as does the genome zoom's note. A row of Wakhan's per-gene
>   file is masked with the segment at its start, or on its own coverage. See [Copy-number calls](#copy-number-calls).
> - The small-variant and SV tables open **sorted by predicted pathogenicity** (see
>   [Small-variant table](#small-variant-table) and [SV table](#sv-table)); they used to open in
>   file order. The sidecar `*_small_variants.tsv.gz` has the same row order.
> - **Read views follow the table order.** Both kinds are extracted for the key findings first
>   and then from the top of the sorted table; before, SV views went to the calls with the most
>   supporting reads, and a top-ranked row could be without one while a bottom-ranked row had
>   one.
> - **Long cells no longer set a column's width** in either table (`consequence`, `clinvar`,
>   `ref`/`alt`; SV `genes`, `role`, `panel_hit`, `consequence`, `padfoot_genes`): the cell is
>   cut with an ellipsis and its full value is the hover text, the details panel and the export.
>   The SV `reads` column is headed `reads sup/inf`.
> - **Breakend circos gene labels** are placed next to their genes or not at all: a gene whose
>   label does not fit keeps its marker (hover it for the name). Before, a crowded plot pushed
>   labels round the circle and drew their connector lines through the arcs.
> - **ReConPlot opens on the chromothripsis figures only.** The Padfoot and key-finding
>   figures are still embedded; tick their reasons above the figures to show them. When nothing
>   is shown, a note says how many figures an unticked reason, an unticked gene list or the
>   ShatterSeek tier hides, and what shows them.
> - **Column order** of the small-variant table puts the gene, the change, its effect and the
>   evidence first. The SV table leads with the locus, SV type, panel hit, VEP impact, Padfoot
>   impact, VAF and Padfoot role and type, then the genes, consequence, evidence, class and size.
>   The sidecar's and the SV CSV export's columns moved with it; their names did not.
> - **Read views open from the row's read-view button only.** Clicking a row no longer opens
>   one; in the SV table a row click still selects its arc in the breakend circos.
> - Each row of both tables starts with a **details** button that lists every field of the row
>   in a panel under the table; rows with a read view (small variants
>   and SVs) also get a read-view button.
>   CSV/copy export of the small-variant table now writes unrounded scores and leaves the
>   button column out.
> - Gene-level copy number: a note under the table says how a gene gets its call (any segment
>   overlapping its span by at least 1 bp).
> - **Copy-number call wording.** A call below the high-ploidy threshold with copies left reads
>   **loss to N copies** (key findings: `loss to 1 copy (CN 1 of 4)`), not "deep deletion", which
>   cBioPortal uses for CN 0; the call `loss` reads **loss**, not "heterozygous loss". Thresholds,
>   tiers and colours are unchanged.
> - Small variants: a germline or rejected record at the same position as a somatic call no
>   longer supplies its **VAF, depth, genotype or phase set** (see
>   [Expected input layout](#expected-input-layout)); on the cell-line test runs that was up to
>   2,058 calls per sample. Reading only those records also makes the render about a minute
>   and a half faster on a merged VCF. A VCF sample named like `P1_normal` is now recognised
>   as the normal, and a sample chosen by anything but the report's own name always warns.
>
> **Changed in 2.3.0:**
> - Optional **HMF driver annotation** section (`--hmf-driver-panel`, `--hmf-ensembl-data-dir`,
>   `--hmf-known-fusions`, `--hmf-hotspots`, `--hmf-actionable-bed`): Hartwig's driver panel,
>   hotspots and known fusions applied to the small variants, ASCAT and Wakhan copy number,
>   SV-caller deletions and SV breakends; the driver panel is also a selectable gene list
>   (`hmf_driver`). Off, and the report unchanged, without the flags. GRCh38, or on CHM13 a copy
>   lifted over by the pipeline that declares its build (`REFERENCE` in the Ensembl cache). See
>   HMF driver annotation.
> - Wakhan builds that write `bed_output/*_copynumbers_segments_HP_{1,2}.bed` instead of
>   `integer_profile.bed` are read. Before, the copy-number section fell back to ASCAT. Their zero-coverage segments
>   (no reads on either haplotype) over reference gaps are left out as no data, not read as CN 0;
>   off the gaps they stay, as homozygous deletions.
> - The SV table carries each breakend's orientation (`orient_a`, `orient_b`; hidden, exported).

> **Changed in 2.2.0:**
> - A **purity disagreement warning** opens the overview and the copy-number section when the
>   callers' top-solution purities differ by `--purity-spread-warn` (default 0.2) or more,
>   naming each caller's purity and ploidy; the purity biomarker's "check" now uses the same
>   threshold (it was a fixed 0.15, which flagged 14 of 22 campaign renders).
> - The **complete small-variant table is embedded** in the report by default
>   (`--embed-full-table yes`, capped by `--embed-full-table-max-mb`, default 5 MB gzipped):
>   the slim table's notice offers **Download full table** and **Show all variants in the
>   table**, so a report shared on its own still holds every row.

> **Changed in 2.1.1:** the ecDNA section's "N more CoRAL plots not embedded" footnote names
> the plot folder relative to `--sample-dir`, like every other provenance line, instead of the
> absolute (pipeline work-directory) path.

> **Changed in 2.1.0:**
> - New `--run-mode paired|tumour_only` states the run mode instead of inferring it from
>   normal-side QC files (the pipeline passes it; without it the report infers as before).
> - A **Verdict status** warning: when the pipeline's `verdict_status.tsv` says ClairS-TO's
>   germline tagging was skipped (or did not run), the tumour-only caveat and the small-variant
>   section say so, with the reason and the purity used.
> - **Whitelist-rescued Severus SVs** get their own tier, **Rescued**, hidden until "Show
>   whitelist-rescued SVs" is pressed; the SV table, circos labels and SV card follow the same
>   choice. Non-PASS SV records that were not rescued are no longer shown (in practice
>   Severus': SAVANA's somatic VCF is PASS-only).
> - **ShatterSeek** calls name their PCAWG tier(s) and a minimum-tier selector, shared with the
>   overview's chromothripsis card, narrows them.
> - **ReConPlot**: the pipeline's focus figures open the section as "Your regions"; the
>   automatic per-chromosome figures follow, collapsed, with tickboxes by reason and at most
>   12 chromosomes embedded per combination in slim mode.
> - Copy number: CN >= 1 below the high-ploidy threshold reads **deep deletion** (tier 1; since
>   renamed **loss to N copies**);
>   symbol-only list genes take their span from another list; the circos draws the copy number
>   the overview uses and names it; no ASCAT output reads "skipped".
> - Key findings: ClinVar is credited only to the gene the variant is coding in; "breakpoint in"
>   needs the breakpoint inside the gene on breakend records too.
> - TMB counts each variant once and gives non-synonymous SNVs apart from indels; the phased-
>   variants card's percentage is of heterozygous variants; DeepSomatic's conventional `1/1`
>   genotype is blanked; provenance lines give paths relative to `--sample-dir`; wording fixes.

> **Changed in 2.0.0** (tested in the pipeline first through the pre-releases `2.0.0rc1` and
> `2.0.0rc2`; the release itself changes only `VERSION`, `recipe/meta.yaml` and this note):
> - The genome circos **labels the key findings**: the tier 1–2 genes of the ticked gene
>   list(s), outside the ideogram, bold for tier 1. They follow the chips, like the overview;
>   with no list ticked there are none.
> - **ReConPlot**: slim mode drops the genome-wide figure and embeds per-chromosome figures for
>   chromosomes with a high-impact call (see [Report size](#report-size-and---embed)).
> - A **light / dark mode toggle** in the header. The choice is remembered by the browser; a
>   printout is always light.
> - New **clinical overview** at the top: key findings by gene list, genome-wide biomarkers
>   and a print layout that puts the overview on the first page(s). It replaces the summary
>   cards. The old **"SNVs" card counted SNVs and indels together**; its successor is the
>   "Small variants" biomarker, which splits the two.
> - **Key findings need a gene list.** With none ticked the overview lists no findings. The
>   default is still `--gene-panel none`, so pass a list (or tick one in the report).
> - **SAVANA** is read as a second SV caller, next to Severus. SV counts are given **per
>   caller and never summed** (two callers report the same rearrangements); the genome-wide
>   circos draws one caller — Severus when it has calls, else SAVANA. With both, one
>   rearrangement can appear twice in the SV table; filter on `caller`.
> - SAVANA's same-chromosome breakend pairs are typed DEL / DUP / INV from `BP_NOTATION` and
>   treated like Severus' own spans (size, 100 kb panel window, no breakend arc); the hidden
>   `svtype_raw` column keeps `BND`.
> - **Padfoot** SV annotations (`padfoot_*` columns) and **ReConPlot** figures are shown.
> - New sections: **Mutational signatures**, **Genome instability** (ShatterSeek, ecDNA) and
>   **gene-level copy number**.
> - **Wakhan's interactive plots are gone from the report**, replaced by a static
>   haplotype-resolved profile; the originals are in the pipeline's `wakhan/` output. Reports
>   shrink from tens of MB to about 5 MB.
> - The genome circos shows **SNV density per 1 Mb** instead of one point per SNV coloured by
>   substitution class; the substitution classes are in the signatures section.
> - `--embed slim|full` (default `slim`) and the `<sample-id>_small_variants.tsv.gz` sidecar.
>   A slim report's small-variant table holds only the relevant rows (see above).
> - **samtools flagstat "mapped" now counts every mapped record**, secondary and
>   supplementary included — what samtools means by it. It previously showed the *primary*
>   mapped count under that name; that figure is now its own row, "Primary mapped reads".
> - cramino 2.0 is read by exact key: "Read N50" is the full-read-length N50, and the aligned-
>   portion N50 is shown beside it.
> - The `lymphoid` list has 234 genes (was 235): `FAM46C` dropped as a duplicate of `TENT5C`,
>   `PRKBC`/`RCK` renamed `PRKCB`/`DDX6`, and three hg38 rows that carried CHM13 coordinates
>   fixed. Every row now has coordinates (for gene-level copy number) and the small-variant
>   rows carry a `role`. See [`assets/gene_lists/README.md`](assets/gene_lists/README.md).
> - Gene lists may carry a `role` column (oncogene / tumour suppressor), used by the key-finding
>   tiers.

> **Changed in v1.1.0:**
> - `--mode` and `--somatic-vcf` were removed. Run mode is derived from whether normal-side
>   QC is present, and the VCF supplying VAF is now discovered (see below), so neither needs
>   to be declared. Scripts passing them will fail on an unknown option.
> - `--gene-panel` now defaults to `none` instead of `lymphoid`: reports open unfiltered
>   unless a panel is asked for. Pass `--gene-panel lymphoid` to restore the old default.

> **Changed in v1.2.1:**
> - The SV table is **one row per rearrangement**, not one per breakend record: Severus's
>   `_1`/`_2` mate records are collapsed, and each row carries both loci
>   (`chrom_a`/`pos_a`, `chrom_b`/`pos_b`) plus a `svclass` separating interchromosomal
>   translocations from intra-chromosomal breakends. The SV count and the circos links
>   halve accordingly — they were double-counting. The single `gene_hits` column is
>   replaced by per-breakend `gene_a`/`gene_b`, and a `panel_hit` column names which panel
>   gene matched, on which side, and how: each entry reads `GENE (side, how)` — for
>   example `RB1 (span, direct)` when the span overlaps the gene, or `RB1 (B, 188.5 kb)`
>   when breakend B only fell inside the search window. The windows are wide (1 Mb around a
>   BND), so that second token is what separates a disrupted gene from a nearby one.
> - SVs are matched against a gene panel by **coordinate**, not gene symbol, whenever the
>   panel carries `chrom`/`start`/`end` — see [Gene panels](#gene-panels). The bundled
>   `lymphoid.tsv` is replaced by `lymphoid.hg38.tsv` and `lymphoid.t2t.tsv`; a custom
>   symbol-only TSV still works and still matches on symbols.

> **Changed in v1.3.0:**
> - The categorical columns of both variant tables now filter by **tickbox dropdown**
>   instead of a free-text box: `consequence`, `impact` and `callers` on the small-variant
>   table, `svclass`, `svtype`, `impact`, `consequence` and `caller` on the SV table. Each
>   dropdown lists the values actually present in that sample with a row count, so it also
>   answers "what is even in this column?". Every other column keeps its text box, and the
>   table's own search box still does substring across all columns.
> - Ticking several values in one column is **OR**; ticking values in two columns is
>   **AND**. A ticked term matches a cell holding several — ticking `missense_variant` also
>   shows a row whose consequence is `missense_variant,splice_region_variant`. Counts are
>   over all rows and do not change as you filter, and `(none)` selects the rows with no
>   value in that column.
> - A column with fewer than two distinct values keeps its plain text box rather than
>   offering an empty dropdown. That is expected for `callers` when VEP produced its default
>   text output (which carries no per-variant caller).
> - Ticks survive changing the gene panel, are reflected in the "N shown" count, and are
>   honoured by the copy/CSV buttons. **Clear value filters** in the panel bar resets them —
>   it appears only while something is ticked, since a filter set on a header that has been
>   scrolled past is otherwise easy to lose track of.
> - Fixed: the "N small variants · N SVs shown" line went stale when a per-column filter was
>   used, having only followed the gene-panel selector.
> - `--gene-panel` is now **repeatable**, and the report's panel selector is a row of
>   checkboxes rather than a dropdown: tick any number and a row is kept if it hits **any**
>   of them. No box ticked is the unfiltered state, so the "All genes" entry is gone. With
>   two or more ticked, each `panel_hit` entry ends with the panel it matched in square
>   brackets — with one, the labels read exactly as before. `--gene-panel none` combined
>   with a real panel is now an error rather than a case where one quietly wins.
> - The SV table's footnote about how the panel matches now follows the ticked boxes; it
>   previously described the load-time panel and went stale the moment a reader switched.

> **Changed in v1.3.1:**
> - A calmer look. The page texture, gradients, card animations and shadows are gone;
>   every card, table and plot frame shares one flat surface. The circos drops the
>   per-chromosome Mb axes and the alternating track bands, and its legend sits beside the
>   plate. ASCAT plots are framed and captioned, and the QC tables match the variant tables.
>   Nothing about the data, filters or exports changed.
> - The tickbox dropdown counts are now **live**: each value's count is measured over the
>   rows passing every *other* filter (gene panel, text boxes, the other dropdowns), so it
>   says how many rows ticking it would leave. Values with no rows left grey out in place;
>   the unfiltered count moves into the tooltip.
> - Fixed: opening a dropdown on a right-hand column of a wide table no longer snaps the
>   table back to its first column.

> **Changed in v1.4.0:**
> - The small-variant table now shows the VEP plugin annotations LRSomatic adds:
>   AlphaMissense (`am_class`, `am_score`), ClinVar (`clinvar`, `clinvar_id`, linked to
>   the ClinVar record), CADD, REVEL and EVE where the run had them. SIFT and PolyPhen
>   are read from the `PolyPhen_SIFT` plugin on T2T, whose VEP cache carries neither — those
>   two columns were empty on every T2T report — and each predictor's class and score are
>   separate columns, so the class has a tickbox filter and the score sorts numerically.
>   Pathogenic-class calls are tinted.
> - A column appears only when the VEP run declared its source: a plugin that was not on
>   gives no column rather than an empty one, and `cosmic`/`dbsnp` are gone on T2T, whose
>   cache has no variation data. A new **Annotation sources** footnote under the table
>   names what was present and what was not.

## Small-variant table

Each row is one variant in one gene, annotated on **one transcript**: the annotation with the
highest VEP impact and, among equals, the MANE Select transcript, then a MANE Plus Clinical
one, then the Ensembl canonical one, then VEP's own order. The pipeline runs VEP with
`--per_gene`, which normally leaves one candidate per gene, so the row is usually VEP's own
pick; the tie-break decides for a VEP file written without it. The columns put what a
clinician reads first on the left; a column appears only when the VEP run carried its source,
and the *Annotation sources* footnote under the table names what was absent.

| Group | Columns |
|---|---|
| The call at a glance | `symbol`, `role`, `hgvsp` (p. notation), `hgvsc` (c. notation), `consequence`, `impact`, `VAF%`, `dp`, `reads` (with read views), `clinvar`, `am_class`, `cosmic` |
| Locus | `chrom`, `pos`, `ref`, `alt` |
| Transcript | `exon` (`exon 5/11` or `intron 9/62`), `transcript`, `mane` |
| Call details | `gt`, `ps`, `callers` |
| Identifiers | `clinvar_id`, `dbsnp` |
| Predictors | `am_score`, `sift`, `sift_score`, `polyphen`, `polyphen_score`, `cadd`, `revel`, `eve_class`, `eve_score` |

**Row order.** The table opens sorted by predicted pathogenicity, strongest first; clicking a
column header re-sorts as usual. The sidecar and "Show all" use the same order.

| Rank | Rows |
|---|---|
| 1 | ClinVar pathogenic or likely pathogenic (on the variant's coding/splice row, as in the key findings) |
| 2 | VEP impact HIGH |
| 3 | MODERATE with a damaging predictor: AlphaMissense likely pathogenic, else EVE pathogenic, else SIFT and PolyPhen both damaging |
| 4 | other MODERATE |
| 5 | LOW |
| 6 | MODIFIER or no impact |

Within a rank, genes with a role (oncogene / TSG) come first, then higher VAF, then genomic
position. The order does not depend on which gene lists are ticked, and a rule whose column is
absent from the run (no ClinVar, no AlphaMissense) simply does not apply.

**Row buttons.** Each row starts with a *details* button, which opens a panel under the table
listing every field of that variant in groups — the way to read one variant without scrolling
the table sideways. With read views a second button opens the read view (clicking the row
itself does not); it is greyed out for a variant without an embedded view. The buttons are not exported
to CSV and not printed; an open details panel is.

`hgvsc` and `hgvsp` are shown without their `ENST…:` / `ENSP…:` prefix, because the
transcript has a column of its own, and with VEP's `%3D` written as `=`. `hgvsc` needs VEP's
`--hgvs`, `exon` its `--numbers`, and `mane` and the MANE tie-break its `--mane` (all on in
the pipeline's GRCh38 runs). The sidecar `<sample-id>_small_variants.tsv.gz` has the same
columns in the same order, with `vaf` as a fraction.

`mane` says whether the row's transcript is MANE **Select** or MANE **Plus Clinical**; blank
means neither. It is a label on the transcript shown, read from VEP's `MANE` field (or, from an
older VEP without it, from which of `MANE_SELECT` / `MANE_PLUS_CLINICAL` is set). MANE is
defined on GRCh38 only: a CHM13 run declares the fields but fills none, so it has no `mane`
column, and the footnote says the canonical flag chose the transcript. The MANE RefSeq id
(`NM_…`) is not shown, nor written to the sidecar; it is in the VEP file.

`role` is the gene's role from the `role` column of the embedded gene lists — `oncogene`,
`TSG` or `oncogene/TSG`, blank where no list gives one (see [Gene roles](#gene-role-role) for
where it comes from). The column is absent when no embedded list carries roles.

Both columns are tickbox-filter columns when present (a column with fewer than two distinct
values keeps its text box) and are drawn as a small label; sorting, filtering and the CSV see
the bare value.

> **Changed:**
> - The tie-break is new. Before it, a variant with several equal-impact annotations in one
>   gene showed whichever transcript VEP listed first, so the `consequence` and `hgvsp` of
>   some rows now come from a different (the MANE or canonical) transcript, and a key
>   finding's evidence text can change with them. `hgvsp` no longer carries its `ENSP…:`
>   prefix in the table or the sidecar.
> - New `role` and `mane` columns in the small-variant table and the sidecar, and a MANE Plus
>   Clinical step in the tie-break, between MANE Select and canonical.
> - The SV table has a `role` column, and each `panel_hit` entry shows its gene's role (see
>   [Gene roles](#gene-role-role)).
> - The gene-level copy-number and HMF tables show **Role** directly after **Gene**, printed
>   as `TSG` / `oncogene/TSG` rather than the raw `tsg` / `both`.

## Genome circos zoom

The genome circos stays a static picture; a click opens a **linear view** of one chromosome in a
panel under the figure, drawn in the browser from data embedded in the report.

- **Click a chromosome** on the ring (anywhere on its sector, from the copy-number ring out to its
  name) to show the whole chromosome. On a touch screen a tap does the same; touch scrolls and
  pinches the page as usual, and dragging is left to a mouse (a pen may scroll the page instead,
  depending on the browser; the zoom buttons work everywhere).
- **Drag along a sector** with a mouse to open just that range: a press that moves less than
  4 px is a click. The chosen range is outlined on the ring for as long as the panel is open.
- **Drag across the panel's tracks** with a mouse to zoom into the dragged range.
- **Buttons:** *previous* / *next* chromosome, *zoom in* and *zoom out* (×2 around the centre),
  *whole chromosome*, *close*. The narrowest view is **10 kb**.
- A stub naming another chromosome (and an arc whose other end is out of view) is clickable, and
  keyboard-focusable: it opens the partner locus at the current span, marked.
- The ring's sectors are keyboard targets too (Tab, then Enter or Space). Closing the panel returns
  focus to the chromosome it showed.

The tracks, top to bottom:

| Track | What it shows | Data |
|---|---|---|
| Ideogram and ruler | Cytobands, positions in Mb | The reference's bundled cytobands |
| Genes | The genes of the ticked gene lists, or of every embedded list when none is ticked, plus genes typed under Custom… that an embedded list places (a typed gene on no list has no position in the report, and the notes under the panel name it); **bold** for a priority 1–2 key finding of the ticked lists (none is bold with no list ticked). A name that does not fit keeps its box | The lists' own coordinates (every row, whatever `applies_to`), and the circos label positions for key-finding genes on no list |
| SNV density | Somatic single-nucleotide variants per **100 kb** bin, shown per Mb, the axis scaled to the densest bin in view; below a 2 Mb view the note calls the bins coarse | The same SNVs as the ring's 1 Mb density |
| SVs | One lane per type (INS, DEL, INV, DUP), then a junction lane: a breakend pair on this chromosome is an arc, one to another chromosome a stub naming it; a stub to a contig the circos does not plot is dashed and not clickable. Each junction is listed under both of its chromosomes | The same SV caller and calls as the circos SV ring and links (Severus when it has calls, else SAVANA; whitelist-rescued calls are left out, as on the ring) |
| Copy number | Total, major and minor copy number per segment | The ring's source, the copy-number section's segments (the Wakhan rank used, normally 1, else ASCAT; the note names the source and the Wakhan rank), **uncapped**: the axis is scaled to the segments in view up to a ceiling of **10**, and higher values are drawn at 10 and marked. Only when there is no copy-number section and the ring falls back to ASCAT's raw segments are the values the ring's own, capped at 4 (axis `4+`) |

Notes under the panel say which tracks are absent and why. The zoom needs a browser with
`DecompressionStream` (current Chrome, Edge, Firefox and Safari); an older one shows a message in
the panel instead. It adds about 100 kB to a report.

`bin/genome_zoom_png.js` draws the zoom of a rendered report as PNG files, with the same drawing
code (needs `node` and `rsvg-convert`, neither of which the report itself needs):

```bash
node bin/genome_zoom_png.js report.html --list
node bin/genome_zoom_png.js report.html --region chr8:120000000-135000000 --out png/
node bin/genome_zoom_png.js report.html --region chr14 --lists lymphoid --out png/   # as if lymphoid were ticked
```

## SV table

One row per rearrangement and caller. Columns, left to right: `locus`, `svtype`, `panel_hit`,
VEP `impact`, `padfoot_impact`, `vaf`, `padfoot_role`, `padfoot_type`, then `genes`, `role`,
`consequence`, `support`, `reads` (with SV read views), `svclass`, `size`, the other Padfoot
columns, `filter` / `wl_rescue` (when a call was whitelist-rescued), `caller` and `id`. A column
a run does not produce (the Padfoot ones without Padfoot, `role` when no gene has a role) is left
out; the CSV export has the same order. The raw breakend columns (`chrom_a`,
`pos_a`, `gene_a`, …, orientations) are hidden in the table and present in the CSV export and
the details panel.

**Row order.** The table opens sorted by predicted pathogenicity, strongest first:

| Rank | Rows |
|---|---|
| 1 | Padfoot cancer-gene rating (`HIGH_ONCO`, `HIGH_TSG`, any `HIGH_…`) |
| 2 | Padfoot `HIGH`, or VEP impact HIGH |
| 3 | MODERATE (Padfoot or VEP) |
| 4 | LOW |
| 5 | everything else |

Within a rank: rows that are a priority 1, then priority 2, SV key finding (see
[Key findings](#key-findings); only with a gene list embedded), then higher Padfoot score, then
more supporting reads, then genomic position. A
Padfoot score of 0 means Padfoot saw the call and did not rate it, and counts as no score.
Without Padfoot output the order rests on VEP's impact alone, and VEP leaves many breakends
unannotated — the gene-list filter and the key findings, which match by position, remain the
way to find rearrangements of listed genes. The order is of the table only: the key findings
and the circos are unaffected.

**Long cells.** `genes`, `role`, `panel_hit`, `consequence` and `padfoot_genes` are cut to the
column's width with an ellipsis; hover a cell for its full value, or open the row's details.
Sorting, filtering and export use the full value.

**Breakend circos.** Above the table, one arc per breakend pair, over only the chromosomes the
visible rows touch; clicking a row selects its arc. The markers on the ring are the gene-list
genes the visible rows name in `panel_hit`. A marker is labelled only when its label fits
within 15° of the gene: genes of a selected row first, then those nearest a breakend. The
caption says how many of the genes are labelled; hover an unlabelled marker for its name.

**Row buttons.** Each row starts with a *details* button listing every field of the
rearrangement — both breakends, genes, evidence, VEP and Padfoot annotation — in a panel under
the table. With SV read views (see [SV read views](#sv-read-views)), a second button opens the
reads behind the row under the table, and clicking it again closes them. It is disabled, with the
reason as its tooltip, when the row has no embedded view (not extracted, extraction failed, or
left out to keep the report small). Clicking the row itself does not open the reads; it only
selects its arc in the breakend circos.

## Read views

With `--fasta`, the report can show the reads behind a small variant, the way a genome
browser would: click a row's read-view button in the small-variant table and a panel under it draws the
tumour reads (and the normal's, in a matched run) around the site.

```bash
Rscript bin/render_report.R --sample-dir $S --sample-id SAMPLE_ID --sex male \
  --fasta /path/to/reference.fa
```

It needs three things, and is left out (with a notice in the report, never a failed
render) when one is missing or wrong:

- `samtools` on the `PATH` (in the container image; 1.15 or newer);
- the alignments, indexed: `<sample-id>_tumor.{cram,bam}` and, for a matched run,
  `<sample-id>_normal.{cram,bam}` anywhere under `--sample-dir` (the pipeline publishes them
  in `bamfiles/`), or `--tumour-bam` / `--normal-bam`. A file named for another sample is
  never used, even when it is the only one there: it is named in the footnote instead, since
  it would embed another person's reads or give wrong normal counts;
- the FASTA those reads were aligned to, with its `.fai`. The contig lengths in the
  alignment header are checked against it, because a FASTA of another assembly would decode
  a BAM without error and draw false mismatches.

**What is extracted.** Reads are extracted for the variants of the default (`--embed slim`)
table — key findings first (by priority), then the table from its first row down (see
[Small-variant table](#small-variant-table) for that order) — up to `--pileup-max-variants`.
Views are embedded in the same order while they fit `--pileup-max-mb`. Each gets a
`reads` cell in the table, e.g. `T 64/88 · HP2 · N 0/68`: alt-like reads over depth in the
tumour, the haplotype the alt reads sit on, and the same count in the normal. The rules
behind the cell, all on the tumour's alt-like reads unless stated:

- **Haplotype**: `HP1` or `HP2` when one haplotype holds at least 90% of the alt reads that
  carry an HP tag, `HP1+HP2` when each holds at least 25% of them, nothing in between, and
  nothing with fewer than 3 tagged alt reads.
- **strand bias** flag: at least 5 alt-like reads, every one of them on the same strand.
- **alt in normal** flag: at least 2 alt-like reads in the matched normal. A single alt read
  in the normal is shown in the count (`N 1/68`) but not flagged.
- The read view (not the cell) adds a note when the site lies in a homopolymer run of at
  least 4 identical bases, where long-read indel calls are error-prone.

`--pileup slim` (the default) also embeds a read view for each of them, in that
order, until `--pileup-max-mb` is used up; `--pileup key` embeds views only for the key
findings and keeps the counts for the rest; `--pileup none` turns the feature off.

**What a view shows.** `--pileup-window` bases either side of the variant: the reference,
per-position coverage, and one row per read. Mismatches are coloured by base (A green, C
blue, G gold, T red), deletions are a line through the read, insertions are markers that
name their bases on hover, mapping quality is the read's opacity and a supplementary
alignment has a dashed outline. A shaded band marks the variant's bases, and the
homopolymer run at the site, when there is one of three bases or more, is underlined in the
reference. A read's end is pointed where the read ends inside the window, in the direction
it was read; a square end at the window's edge means it continues past it. Reads that carry
the alternate allele have a coloured left edge, and reads with a different allele at the
site (another base, or an indel other than the called one) a grey one. Hovering a read gives its
strand, mapping quality, haplotype and allele.

Above the plot:

- **Colour reads by** — *haplotype (HP tag)* (the default: HP1, HP2, and untagged reads,
  which the phasing could not assign, in grey), *strand* (forward and reverse tints) or
  *allele at the site* (alt-like, reference, other allele, and reads that do not reach the
  site). The left-edge marks stay in every mode.
- **Group by haplotype** (on by default) — separate blocks for HP1, HP2 and untagged reads.
  HP1 and HP2 are the phasing tags written on each read, and are comparable only within one
  phase block.
- **Order** — *alt-like reads first* (then other alleles, reference, and reads that do not
  reach the site) or *by start position*.

The legend under the plot follows these settings, and a printout states them, since the
controls are not printed.

**What the numbers mean.** The sentence above the plot counts every read over the site,
e.g. "64 of 88 reads over the site are alt-like". At most `--pileup-max-reads` reads are
drawn per sample, and each sample's caption says which: reads over the site are drawn
first, then the others in the window, so the caption reads either "88 reads over the site,
14 more in the window" (everything drawn), "all 88 reads over the site drawn, 62 of 142
others", or, at very high depth, "150 of 400 reads over the site drawn (chosen by read
name, not allele)". Reads are chosen by name so that the drawn set is not tilted towards
either allele. The coverage track and the group counts are computed from the drawn reads;
when that is not every read, the coverage scale says "drawn".

**Where the variant sits in the gene.** Under the reference, a gene track draws the
transcripts overlapping the window (the variant's own gene first, three at most): a line for
introns with arrows along the strand, a thin box for UTR and non-coding exons, a thick box
for coding sequence, and the exon number where it fits. Because a window of ±50 bp is
usually one box or one line, a strip above the ruler shows the whole transcript of the first
gene with every exon, a marker at the variant, and a caption such as
`BRAF · ENST00000646891.2 (MANE Select) · − strand · exon 15 of 18`. The models are bundled
(`assets/references/<reference>/transcripts.tsv.gz`, one transcript per gene: MANE Select,
else Ensembl canonical, else the longest coding one; GENCODE v46 basic for GRCh38, the
CHM13v2.0 RefSeq Liftoff v5.1 annotation for CHM13, rebuilt with
`assets/references/build_transcripts.R`), so nothing is downloaded at render time. The track
is matched by position, not by transcript id, so it **need not be the transcript the table's
c./p. notation is on** (on CHM13, VEP and the RefSeq models do not share ids at all): the
caption names the transcript drawn, the table's `transcript` column the one annotated.

**Methylation.** When the alignments carry base-modification tags (`MM`/`ML`, written by
the basecaller: typically 5mC and 5hmC on ONT, 5mC and Fiber-seq 6mA on PacBio), each
read's calls of **5mC, 5hmC and 6mA** in the window are embedded with it
(`--pileup-mods auto`, the default). Whether an alignment carries them is decided by reading its first 200 reads over
the windows of the first 5 variants: if none has an `MM` tag, that alignment is read
exactly as without this feature, so an alignment whose tags only start further along is
treated as untagged; if the check itself fails, the calls are looked for anyway.
`--pileup-mods 5mC,6mA` (any of the three names, any case) keeps only those codes;
`--pileup-mods none` embeds none. Other modification codes are counted in the footnote and
not drawn.

Above the plot a **Methylation** tick appears for each code that has calls somewhere in the
report; all are off when the report opens. While one is ticked:

- every call of that code is a small mark on its read, on the base it was called on — a
  CpG call on a reverse-strand read sits on the CpG's G, not its C;
- magenta = modified (probability ≥ 50 %), cyan = unmodified (the probability left after
  every modification of that base is ≥ 50 %), a grey outline = uncertain, or a different
  modification of the same base dominates (5mC ticked on a base called 5hmC is not shown as
  unmethylated). Paler marks are less certain (steps at 50, 60 and 80 %). The probability
  is stored in ten bins of 10 %;
- with 5mC and 5hmC both ticked, a mark is split: 5mC in the upper half, 5hmC in the lower;
  rows too thin to split show the likelier one;
- the read bodies turn grey and *Colour reads by* is disabled, so the marks stand out;
  grouping, the alt-like edge and mapping-quality shading stay;
- the legend says what an unmarked base means. The basecaller writes each code in one of
  two modes: `?` — a base without a mark was **not called** — or `.` — a base without a
  mark was **called unmodified** (Fiber-seq 6mA is usually written this way). The legend
  follows the tumour's tags (the normal's when the tumour has none); a code written both
  ways, or whose mode could not be read, counts as `?`.

A view whose methylation could not be embedded says so under the plot, and never draws as
unmethylated: *"Methylation left out of this view (size budget)"*, or *"Methylation could
not be read for this view"*. The second happens when samtools rejects a read's `ML` tag:
samtools then stops on the whole run, so the reads of that batch of up to 50 variants are
extracted again without methylation, and every view in it says so. A sample whose
alignment carries no tags, and a window without calls of a ticked code, are noted too. The
*Read views* footnote states which codes are embedded, on how many views and at what size,
or why none are. Reading the calls needs a samtools whose `mpileup` has `--output-mods`
and `--no-output-ins-mods` (`--output-mods` arrived in 1.14; the container ships 1.21);
with an older one the reads are drawn as before and the footnote says methylation could
not be read.

**How reads are counted.** No base-quality or mapping-quality filter is applied, and
supplementary alignments count, so the numbers can differ from the caller's VAF and depth;
the *Read views* footnote under the table says for how many variants they differ by more
than 25 percentage points. A read is *alt-like* when it carries the alternate base(s) at
the site. For an indel, it must carry an insertion or deletion of the called length (within
20% for events of 5 bp and longer) within 5 bp of the called position, or anywhere in the
homopolymer at the site; a read with a different indel there is counted as neither
reference nor alt. A variant whose extraction failed shows `n/a`, never zero reads.

**Size and time.** A view is the window's differences from the reference, compressed: about
1 kB per variant on ONT and 0.4 kB on HiFi at the default window, against 0.25–2.4 MB for
the whole reads a genome-browser embed would carry. A table of 652 variants added 0.75 MB
(5.3 to 6.1 MB) and about 20 s to a COLO829 ONT render.

Methylation adds to both. On full renders it added 187 kB to COLO829-ONT (652 views, 615
of them with calls; 5mC and 5hmC) and 225 kB to CCS15-PB (254 views; 5mC and Fiber-seq
6mA), well inside the default 2 MB budget, and the render time did not change measurably
(the samtools step alone took 13 % longer on one batch of 50 variants). A view over a
CpG-dense window can carry up to ~2 kB of calls. The footnote's view count is the views
that hold at least one call. Within `--pileup-max-mb`, methylation gives way first: a view that does
not fit with its calls is embedded without them (and says so), and only when it does not
fit even then does it keep its counts alone.

**What the HTML then contains.** Read-level data from the patient: per read its extent in
the window, strand, mapping quality, haplotype, differences from the reference and, where
the alignments carry them, its methylation calls (unless `--pileup-mods none`). Read names,
base qualities and phase-set ids are not embedded, and when samtools rejects a read's
methylation tags the read name in its error is removed before the footnote quotes it. The
flanking sequence can still reveal germline variants, so treat a report with read views as
you would the alignments' region around each reported variant. `--pileup none` leaves them
out.

## SV read views

With a tumour alignment (found as `<sample-id>_tumor.{cram,bam}` under `--sample-dir`, or given
with `--tumour-bam`; a CRAM also needs `--fasta`), a row's read-view button in the SV table opens the reads
behind that call under the table. The views follow
[JBrowse 2's SV visualisation](https://jbrowse.org/jb2/docs/user_guides/sv_visualization/):

- **Linked reads.** Each row is one read: its alignments in read order, joined where the read
  jumps (the supplementary alignments named by its `SA` tag). A segment that folds back over an
  earlier one of the same read drops a lane. Clipped ends (≥ 100 bp) are capped in black,
  insertions ≥ 30 bp are purple ticks, deletions ≥ 30 bp inside an alignment a thin line.
- **Coverage** of every read over the view, with deletions ≥ 30 bp taken out: it drops across a
  deletion and rises across a duplication.
- **Junction arcs.** One arc per junction or deletion, thicker the more reads share it; an
  insertion is a pink marker, a junction whose other end lies outside the view an arrow.
- **The call** as a green line with a foot on the side each breakpoint keeps.
- **Two layouts.** Both breakpoints on one contig and at most 200 kb apart (and every insertion and
  single breakend): one *linear view* over the whole event plus a flank. Anything else — a
  translocation, a distant intra-chromosomal junction — is a *breakpoint split view*, one panel of
  ± `--sv-view-window` per breakpoint with the reads joined across the gap.
- **Colours** are JBrowse's: deletion-type red, insertion pink, duplication-type teal, the two
  inversion junctions green and navy, another chromosome rust, no SV evidence grey; in an inversion
  read the segment on the other strand is purple. *Colour reads by* strand or haplotype (`HP` tag)
  instead; *Group reads by* evidence or haplotype; tick *only reads with SV evidence* to hide the rest.

A read's class comes from its own alignments (consecutive segments: a forward gap is deletion-type,
a jump back duplication-type, a strand flip an inversion junction, another contig a translocation).
A read **supports the call** when one of its junctions joins the two called breakpoints within
100 bp in the called orientation, or when its insertions / deletions of ≥ 30 bp inside the call add
up to the called length (± 30 %; summed because an aligner writes one event in a repeat as several).
A **reference** read is aligned straight across a breakpoint, with no deletion of its own (≥ 30 bp) over it. The table's *reads sup/inf* column shows
supporting / informative (supporting + reference) reads for the tumour and the normal, e.g. `T 62/90 · N 0/52`;
a failed extraction shows `n/a`, never zero. In tandem repeats the count can exceed the caller's
own support, since every read with an event of that length there is counted; the footnote under the
table reports how many rows agree with the caller.

At most `--sv-view-max-reads` reads per sample are listed (supporting reads first, the normal half
as many); coverage, arcs and counts use every read. Rows get a view in this order: priority 1–2 key
findings, then the [SV table](#sv-table) from its first row down, at most 500 rows; a row without a
position has none. Views are embedded in that order while they fit `--sv-view-max-mb`; rows left out
keep their counts. Embedded per read: alignment extents, strand, clipped ends, haplotype tag and larger
insertions / deletions — no read names, bases or qualities. `--sv-views none` leaves it all out.

Breakend orientation for Severus pairs is taken from `INFO/STRANDS` (first character the `_1`
record, second the `_2`), not from the ALT brackets: Severus writes `]p]N` on a `+-` junction where
the reads end at that side, which the VCF specification reads the other way round. This also decides
which partner is 5′ in the HMF fusion calls.

`bin/sv_view_png.js` writes the embedded views of a rendered report as PNG files (needs `node` and
`rsvg-convert`, neither of which the report itself needs):

```bash
node bin/sv_view_png.js report.html --list
node bin/sv_view_png.js report.html --out png/ --ids severus_DEL2691,severus_BND5073_1
```

`bin/bnd_circos_png.js` does the same for the breakend circos: every arc, with every gene the
report carries as a label candidate (`--genes none` for the arcs alone). It prints how far each
label was moved from its gene:

```bash
node bin/bnd_circos_png.js report.html --out png/
```

## Gene panels

A gene list ("panel") does two jobs: it filters the two variant tables, and it is the set of
genes the [key findings](#key-findings) and the gene-level copy number are computed for.

`--gene-panel` only chooses which lists are ticked when the report opens; the rendered HTML
always contains every builtin list, so a reader can tick and untick lists (or paste a custom
gene list) in the browser without re-rendering. Tick any number and a variant or SV is kept if
it hits **any** of them; with none ticked the tables are unfiltered and the overview lists no
key findings.

Built-in panels live in `assets/gene_lists/`. Each is a TSV with a `gene` column (HGNC symbols)
and, optionally, `chrom`/`start`/`end` — which changes how structural variants are matched:

| Panel columns | Small variants | Structural variants |
|---|---|---|
| `gene` only | symbol match | symbol match on the annotated breakend genes — no positional window |
| `gene, chrom, start, end` | symbol match | within **1 Mb of either breakend** of a BND, or **100 kb of the span** of any other type |

Coordinate matching is the reliable mode: whether VEP annotates a breakend with a gene symbol
at all depends on the sample's VEP invocation (1.6%–90% of breakend rows across the samples
measured), so a symbol-only panel can hide exactly the translocations it exists to find. The
note under the SV table says which mode is in force. Coordinates are also what gene-level copy
number is called on; a symbol-only list takes each gene's span from another embedded list that
has it (the builtins, for a reference they ship for), and only failing that from Wakhan's
per-gene file, whose coordinates are the Wakhan segment's (labelled so in the table).

Because coordinates are only valid for one genome, a coordinate panel must declare its
reference (a leading `# reference: hg38` line, or a `reference` column) and a mismatch with the
rendered reference is a hard error. Builtins ship one file per reference and are offered as a
single entry, resolved against the detected one.

| Panel | Description |
|---|---|
| `lymphoid` | 234 non-Hodgkin lymphoma genes, merged from an SV list (including the IG/TR rearrangement partners) and a coding-mutation list; each gene scoped to the table it belongs in (`applies_to`), with oncogene / tumour-suppressor roles on the coding-mutation genes. `lymphoid.hg38.tsv`, `lymphoid.t2t.tsv` |
| `sarcoma` | 140 soft-tissue and bone sarcoma genes — tumour suppressors, amplification targets and recurrent fusion partners. No roles. `sarcoma.hg38.tsv`, `sarcoma.t2t.tsv` |

```bash
--gene-panel lymphoid                # open with the builtin lymphoid panel ticked
--gene-panel /path/to/my_genes.tsv   # must have a 'gene' column or be a single-column file

# Repeatable — open with both ticked, a row kept if it hits either:
--gene-panel lymphoid --gene-panel /path/to/my_genes.tsv
```

With more than one panel ticked, each `panel_hit` entry ends with the panel it matched in
square brackets (`MYC (A, direct) [lymphoid]`); with one, there is no suffix. When the gene
has a role in the embedded lists, its entry is followed by it as a small label (`oncogene`; for
an entry naming several genes, `PVT1: oncogene/TSG`). The label is display only: the search
box, sorting and the CSV see the bare entry. Two TSVs sharing
a basename both stay selectable — the second is registered as `<name>-custom`.

A `--gene-panel` value that is neither `none`, a builtin name, nor an existing file is an error —
a typo will not silently produce an unfiltered report. `none` combined with a real panel is an
error too, rather than a case where one of the two quietly wins.

### Optional columns: `applies_to` and `role`

- `applies_to` scopes a row to one table: blank / `both` / `all` (both tables), `snv` / `small`
  (small variants only), `sv` / `structural` (SVs only). Coordinates are required only on rows
  that can match an SV.
- <a id="gene-role-role"></a>`role` says whether a gene is an oncogene (`OG`, `oncogene`), a
  tumour suppressor (`TSG`, `tumour suppressor`, `tumor suppressor`) or both (`both`,
  `OG/TSG`, `TSG/OG`); blank means *not declared*. It adjusts key-finding priorities (see
  [Key findings](#key-findings)), where a gene that two lists give different roles is treated
  as "both", which adjusts nothing but the [LOH second hit](#second-hit-loh) (every role but
  oncogene), and it is shown in the tables (below).

Any other value in either column is a hard error. See
[`assets/gene_lists/README.md`](assets/gene_lists/README.md) for the full file format and how the
bundled lists were built.

**Where roles are shown.** A role is printed as `oncogene`, `TSG` or `oncogene/TSG`:

- **Small-variant table** — the `role` column (see [Small-variant table](#small-variant-table)).
- **SV table** — a `role` column after `genes` (absent when no embedded list carries roles, or when no breakend gene has one),
  listing the breakend genes that have one
  (`MYC: oncogene · RB1: TSG`; past four genes the cell is shortened, the full list in its
  tooltip and the CSV), and a label after each `panel_hit` entry, which covers breakends VEP
  gave no gene. This is not Padfoot's `padfoot_role`, which is Padfoot's own annotation of the
  call. The SV table has no MANE or transcript column, by design: VEP annotates an SV once per
  gene it touches — thousands for a large span — and writes no c. notation, so no single
  transcript describes a row.
- **Gene-level copy-number and HMF tables** — the Role column after Gene.

The tables read different sources. The small-variant and SV tables merge **every
embedded list**, ticked or not, so the columns do not follow the chips: lists that disagree
read `oncogene/TSG`, and the HMF driver list (`hmf_driver`) only fills genes no other list gives
a role — it never overrides or blends into one. The gene-level copy-number table shows the
first role any of the gene's lists declares; the HMF tables show the driver panel's own role.
The key-finding priorities are unchanged by the table columns: they do not read the `hmf_driver`
roles, since with the HMF step loaded that list's findings come from HMF's rules (if it fails
to load, the list falls back to the generic rules and its roles count like any list's).

### Supplying your own set of builtins

`--gene-lists-dir` points the builtin lookup at another directory, **replacing** the bundled
set rather than adding to it:

```bash
--gene-lists-dir /path/to/panels --gene-panel mypanel
```

Files there follow the same convention — `<name>.tsv`, or a `<name>.hg38.tsv` /
`<name>.t2t.tsv` pair resolved against the rendered reference — and every one of them is
embedded in the report as a tickbox, exactly as the bundled panels are. This is what lets a
pipeline curate its own panel set without a release of this tool: a panel passed this way is a
first-class builtin, whereas the same file passed as `--gene-panel /path/to/mypanel.tsv` is a
user panel, named after the file and only embedded because it was named.

## Expected input layout

The `--sample-dir` must be the root of a single-sample LRSomatic output (`<outdir>/<id>/`).
Files are discovered **recursively**, mostly by their distinctive filename suffix, so the layout
below is what the pipeline publishes but not a requirement — except where a directory is named
as part of the pattern. When several files match, one named for the sample is preferred.

| Section | Files read (relative to the sample directory) |
|---|---|
| Small variants | `*_SOMATIC_VEP.vcf.gz` (variant set and annotation); VAF / depth / genotype / phase set from `variants/phased/somatic_smallvariants.vcf.gz`, else `variants/clairs{,to}/somatic.vcf.gz`, else any non-germline VCF in those directories; ClairS-TO germline tagging status from `variants/clairsto/<id>.verdict_status.tsv` (`status`, `purity`, `ploidy`, `purity_source`, `message`; status `applied`, `skipped` or `not_run`) |
| Structural variants | Severus: `severus_somatic.vcf.gz`, `*_SV_VEP.vcf.gz` (fallback `SV_filtered_with_gene_annotations.tsv`). SAVANA: `*.pon_filtered.classified.somatic.vcf[.gz]`, else `*.classified.somatic.vcf[.gz]`; `*_VEP_SAVANA.vcf.gz`. Padfoot: `padfoot/<combination>/annotated_svs.tsv` (`severus_wakhan` for Severus, `savana` for SAVANA) |
| ReConPlot | `reconplot/<combination>/genome_wide/*_genome_wide.png`, `reconplot/<combination>/per_chromosome/*_chr*.png`, `reconplot/<combination>/focus/*.png` |
| Copy number | ASCAT: `*.segments_raw.txt`, `*.purityploidy.txt`, `*.metrics.txt` (beside them), `*.tumour.{ASCATprofile,ASPCF,sunrise}.png` and diagnostic PNGs. Wakhan: `wakhan/solutions_ranks.tsv`, `wakhan/solution_rank_<N>/integer_profile.bed` and `…/genes/genes_copynumber_states.bed` (also `solution_<N>/` and the `repository_name` directory). SAVANA: `*_fitted_purity_ploidy.tsv` (else rank 1 of `*_ranked_solutions.tsv`), `*_ranked_solutions.tsv` (lower-ranked solutions), `*_segmented_absolute_copy_number.tsv` (display only) |
| Genome instability | `shatterseek/<combination>/*.shatterseek.tsv`; `ecdna/coral/*_CNV_SEEDS.bed`, `ecdna/coral/{cycles,reconstruct}/*_amplicon_summary.txt`, `ecdna/coral/plots/*_amplicon<N>_{graph,cycles}.png`, `ecdna/amplicon_classifier/*_amplicon_classification_profiles.tsv`, `*_gene_list.tsv`, `*_result_table.tsv` |
| Mutational signatures | `signatures/**/COSMIC_v<ver>/{SBS96,DBS78,ID83}/Assignment_Solution/**/Assignment_Solution_Activities.txt` and `Assignment_Solution_Samples_Stats.txt`; matrices `*.SBS96.all`, `*.DBS78.all`, `*.ID83.all` |
| QC (tumour) | mosdepth `*.mosdepth.summary.txt` (or `*.summary.txt` under `qc/` or `mosdepth/`) and `*.global.dist.txt`; cramino `*_cramino.txt` (the aligned-BAM one); samtools `*.flagstat`, `*.stats`; `qc/whatshap_stats/*_whatshap_stats.tsv` |
| QC (normal) | the same QC files under any `normal/` directory (e.g. `qc/normal/`) — their presence is what makes the run *matched*, unless `--run-mode` says otherwise |

Missing inputs are handled gracefully: the corresponding section or biomarker says it was not
run or not found.

**Small variants come from the VEP annotation only.** `*_SOMATIC_VEP.vcf.gz` defines the
variant set; VAF, depth, genotype and phase set are joined from the VCF that VEP annotated.
When that VCF is a merged one (it declares `INFO/CALLER`), only its records the VEP side keeps
are read: `FILTER` `PASS` or `.`, from a somatic caller. Germline (DeepVariant, Clair3) and
rejected records at the same position can therefore no longer supply a somatic variant's values.
If two somatic callers still report one variant, ClairS's record is used, then DeepSomatic's.
In a VCF with several samples, the one named for the report is read. Otherwise the report takes
the first whose name does not mark it as the normal (`normal`, `blood`, `germline` or `ref` at
the start of the name; `normal`, `germline`, `ref` or `reference` as a `_`/`-`/`.`-separated part
of it, as in `P1_normal`), warns that it guessed, and the footnote names the sample. `blood`
counts only at the start, because in a blood cancer the blood sample is the tumour.
DeepSomatic writes the genotype `1/1` on every somatic call by convention, so the genotype of a
DeepSomatic call (by `INFO/CALLER`, or a VCF with a DeepVariant header and no other caller's
`##source`) is left blank, and the footnote says those calls carry no phase set. Runs predating `variants/phased/` yield VAF and depth but no phase set. If none is found the
table still renders, without those columns.

A footnote under the variant table names the file those columns actually came from and how
many variants they cover. **One VCF supplies them for the whole table**, so if the run
combined several somatic callers by consensus, the VAF, depth, genotype and phase set come
from whichever caller won each merge and need not match the `callers` column beside them.
Variants reported by more than one caller are highlighted in that column, and the footnote
says so. (Only the joined columns are ambiguous — the variant *set* is taken per record from
the VEP file.)

VEP writes indels at a different position and sometimes in a different allele notation than
the VCF it was given, so the join is made on a normalised key — see `variant_key()` in
`R/parse_smallvariants.R`.

`*_SOMATIC_VEP.vcf.gz` ships in two formats. Usually it is VEP *default text output* despite
the `.vcf.gz` name. If VEP was run with `--vcf` it is a genuine VCF with a `CSQ` field, and
may be a *merged* multi-caller VCF carrying germline calls (DeepVariant, Clair3) alongside
somatic ones, tagged in `INFO/CALLER`; the report then keeps only `PASS` records from a
somatic caller (ClairS, ClairS-TO, DeepSomatic). Both formats are detected automatically.

### Not covered: a methylation section

Per-read methylation calls around each small variant are shown in the
[read views](#read-views), read from the alignments' `MM`/`ML` tags. There is no
genome-wide methylation section. The only methylation output the pipeline publishes is
`methylation/<type>/modkit_pileup/<id>.bed.gz` — measured at 38–42 GB gzipped per sample,
unfiltered and with no tabix index, which cannot be read at render time.

`modkit pileup` already runs with `--bgzf`, so emitting a `tabix -p bed` index next to the
`.bed.gz` would be enough to unblock this: region queries on an indexed pileup measured
~0.16 s per Mb, making a binned genome-wide profile or per-locus lookup practical.

## Supported references

| `--reference` | Cytobands source | chr1 length |
|---|---|---|
| `t2t` | CHM13v2.0 | 248,387,328 bp |
| `hg38` | GRCh38 (UCSC) | 248,956,422 bp |

Auto-detection reads the headers of the VEP somatic file, then the somatic VCF, then the
Severus VCF, and stops at the first that settles it: the length of chr1 in the `##contig`
lines first, then the assembly / `genome_build` value, matched on whole names (`GRCh38`,
`hg38`, `T2T`, `CHM13`, `hs1`; a value naming both references settles nothing). VEP's default
text output has no `##contig` lines, which is why the somatic VCF is tried next. When no file
settles it, the report is rendered on `t2t` with a warning to pass `--reference` explicitly.

## Installing

### Container (recommended)

Every release is published as a container, so nothing needs installing (`<version>` is a
release version without the `v`, i.e. the content of `VERSION` in that release):

```bash
# Docker / Podman
docker run --rm ghcr.io/ljwharbers/lrsomatic-report:<version> render_report.R --version

# Apptainer / Singularity — a native SIF, no docker:// conversion needed
apptainer pull lrsomatic-report.sif oras://ghcr.io/ljwharbers/lrsomatic-report-sif:<version>
apptainer exec lrsomatic-report.sif render_report.R --version
```

`render_report.R` is on `PATH` inside the image and the tool is installed at
`/opt/conda/share/lrsomatic_report` — the same layout `recipe/build.sh` produces, so a
future Bioconda package is a drop-in replacement.

Images are built for `linux/amd64` only, by `.github/workflows/container.yml` on each `v*`
tag. The build refuses to run unless the tag, `VERSION` and `render_report.R --version`
all agree, and unless `container/environment.yml` and `recipe/meta.yaml` name the same
packages.

### R package requirements (running from a checkout)

`recipe/meta.yaml` is the source of truth for runtime dependencies — it is what the
Bioconda package is built from, and `container/environment.yml` (the image's pinned
version of the same list) is checked against it at build time. The list below mirrors it;
if they ever disagree, the recipe is right. The read views add `samtools` (a command-line
tool, not an R package); without it they are simply left out. PNG quantisation adds
`pngquant` (also a command-line tool); without it the PNG figures are embedded as they are.

Install in your R environment if missing:

```r
install.packages(c("data.table", "DT", "htmltools", "optparse",
                   "quarto", "yaml", "ggplot2", "svglite", "knitr",
                   "R.utils", "base64enc", "circlize"))
```

Plus the `quarto` CLI itself. `R.utils` is needed by `data.table::fread()` to read the gzipped VCFs, and
`R.utils::gzip()` writes the full small-variant table as one gzip member.

Tested with R 4.4.1 and Quarto 1.5.57.

## Repository structure

```
lrsomatic_report/
├── bin/render_report.R          CLI entrypoint
├── bin/sv_view_png.js           A rendered report's SV read views as PNG files (node + rsvg-convert)
├── bin/bnd_circos_png.js        A rendered report's breakend circos as a PNG file (same needs)
├── bin/genome_zoom_png.js       A rendered report's genome circos zoom as PNG files (node + rsvg-convert)
├── R/
│   ├── utils.R                  Shared helpers (gene panels, JS serialisation, plot embedding)
│   ├── references.R             Cytoband + chrom-length loading, reference auto-detection
│   ├── locate_outputs.R         Discover small-variant, ASCAT and QC files in a sample directory
│   ├── parse_smallvariants.R    VEP text + VCF parsers; variant table, slim embed, SNV density
│   ├── parse_severus.R          SV VCF parsing (Severus + SAVANA), SV table, panel matching
│   ├── parse_padfoot.R          Padfoot annotation parser and join
│   ├── parse_ascat.R            ASCAT, Wakhan and SAVANA copy-number / purity parsers
│   ├── parse_qc.R               mosdepth, cramino, flagstat, samtools stats parsers
│   ├── circos.R                 draw_circos() — the genome-wide circos SVG
│   ├── genome_zoom.R            Genome circos zoom: its payload, from the ring's own inputs
│   ├── circos_bnd.R             Breakend circos: selects and serialises it for the browser
│   ├── sections.R               Section-module registry
│   ├── sections/                One module per section: sv, whatshap, cna, shatterseek,
│   │                            ecdna, reconplot, signatures
│   ├── key_findings.R           Clinical overview: key findings and biomarkers
│   ├── hmf.R                    Optional HMF driver annotation (--hmf-*)
│   ├── pileup.R                 Read views of the small variants (--fasta)
│   └── sv_view.R                SV read views, JBrowse-style (--sv-views)
├── templates/                   per_sample.qmd + sections/_*.qmd (Quarto)
├── assets/
│   ├── references/{t2t,hg38}/  Cytobands, chrom lengths and one-transcript-per-gene exon
│   │                           models for the read views (bundled, no network needed)
│   ├── gene_lists/             lymphoid / sarcoma per reference + README (override with
│   │                           --gene-lists-dir)
│   ├── signatures/             COSMIC aetiology lookup
│   ├── styles/                 report.scss and its section / print partials
│   └── js/                     bnd_circos.js, circos_drivers.js, facet_filter.js,
│                               full_table.js, genome_zoom.js, key_findings.js, pileup.js,
│                               reconplot_note.js, row_details.js, sv_view.js — inlined at
│                               render time
├── tests/                      testthat unit tests + tests/js (node, no dependencies)
├── recipe/                     Conda recipe (Bioconda); build.sh defines the install layout
├── container/                  environment.yml (pinned deps, checked against the recipe),
│                               smoke test and release checks
├── Dockerfile                  Container image, reproducing recipe/build.sh's layout
└── VERSION                     Single source of truth; --version reads it
```

## Roadmap

- Cohort report (oncoprint, recurrence tables across multiple samples)
- A genome-wide methylation section, once the pipeline publishes an indexed pileup (see above)
