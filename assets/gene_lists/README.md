# Gene Panel Lists

Each file is a TSV with a required `gene` column (HGNC symbol). Coordinate columns
`chrom` (or `chr`), `start` and `end` are optional but **all-or-nothing** — a file with
some but not all three is rejected rather than quietly falling back to symbol matching.

| Panel columns | Small-variant filter | SV filter |
|---|---|---|
| `gene` only | symbol match | direct-hit symbol match on either breakend's VEP gene — no windows |
| `gene, chrom, start, end` | symbol match | coordinate match: within 1 Mb of a breakend (BND) or 100 kb of the SV span (other types) |

Coordinate matching is what makes breakend filtering reliable: whether a BND carries a
VEP gene symbol at all depends on the sample's VEP invocation (1.6%–90% of breakends
across the samples measured), so a symbol-only panel can hide the very translocations it
exists to find. Matching on coordinates needs no annotation on the row.

Optional metadata columns (`panel`, `notes`) are ignored by the loader and kept for the
reader.

## Gene role: `role`

An optional `role` column says whether a gene is an oncogene or a tumour suppressor. The
overview's key findings use it to set an alteration's priority (a truncating variant, homozygous
deletion or loss to N copies of an oncogene drops it one priority level, an amplification of a tumour suppressor is not listed,
a variant or SV with copy-number LOH in any gene but an oncogene reads "+ LOH" and is lifted —
see the main README, *Second hit: LOH*). It is also shown beside
the gene, as `oncogene`, `TSG` or `oncogene/TSG`: in the `role` columns of the small-variant
and SV tables, after each SV `panel_hit` entry, and in the gene-level copy-number table. The
variant tables read every embedded list, ticked or not; where two lists disagree they show
`oncogene/TSG` (see the main README, *Where roles are shown*). Accepted values:

| `role` | Read as |
|---|---|
| `OG`, `oncogene`, `onc` | oncogene |
| `TSG`, `tumour suppressor`, `tumor suppressor` (optionally `… gene`) | tumour suppressor |
| `both`, `OG/TSG`, `TSG/OG`, `oncogene/TSG`, `TSG/oncogene` | both |
| *blank*, `NA`, `none` | no role declared |

Case-insensitive; anything else is a hard error, as for `applies_to`. A gene listed on
several rows takes its first non-blank role. A file with no `role` column loads as before.
A blank role means *not declared*, not "neither": leave it blank rather than guess.

Coordinates are also collected from *every* row that has them, whatever its `applies_to`
(`panel_gene_intervals(panel, "all")`), for placing genes on the copy-number profile;
SV matching still uses only the SV-scoped rows. Coordinates on an `snv` row are
therefore used for **gene-level copy number only**: they never make that gene match an SV.

## Scoping a gene to one table: `applies_to`

By default every gene filters **both** tables. An optional `applies_to` column scopes a
row to one of them:

| `applies_to` | Small-variant table | SV table |
|---|---|---|
| *blank*, `both`, `all` | ✓ | ✓ |
| `snv`, `small` | ✓ | — |
| `sv`, `structural` | — | ✓ |

Values are case-insensitive; **anything else is a hard error**, so a typo cannot quietly
change what is filtered. A file with no `applies_to` column behaves exactly as before.

This exists because the two tables want different genes. A rearrangement partner — `IGH`,
`IGK`, `IGL`, `TRA/D`, `TRB`, `TRG` — is the point of an SV panel and noise in a
small-variant one: it is not a coding-mutation target, and VEP will annotate ordinary
variants across a 1.3 Mb locus. A coding-mutation gene such as `MYD88` or `NOTCH1` is the
reverse. Putting both in one flat panel filters each table on genes that do not belong
in it.

Coordinates are therefore required **only for rows that can match an SV** (blank or `sv`).
An `snv` row may leave `chrom`/`start`/`end` empty, because symbol matching is all it ever
uses. The column-level all-or-nothing rule above is unchanged — `chrom` without `end` is
still rejected — and a blank coordinate on a blank-or-`sv` row is still a hard error.

A panel whose every row is `snv`-scoped has nothing to match SVs on, so it reports no
coordinate mode however many coordinate columns it carries.

## Reference declaration

Panel coordinates are only valid for the reference they were built on — matching an hg38
panel against a T2T sample produces wrong hits with no error anywhere. A
coordinate-carrying panel must therefore declare its reference, either as a leading
comment line:

```
# reference: hg38
gene	chrom	start	end
MYC	chr8	127735434	127742951
```

or as a `reference` column. A panel whose declared reference differs from the one the
report is rendered against is a **hard error**. A panel that declares none loads, but the
SV section footnote says "reference unverified". Symbol-only panels are
reference-agnostic and need no declaration.

Builtin panels ship one file per reference (`lymphoid.hg38.tsv`, `lymphoid.t2t.tsv`) and
are presented as a single selectable `lymphoid` entry, resolved against the detected
reference.

## Supplying a custom panel

```bash
Rscript bin/render_report.R \
  --sample-dir /path/to/sample \
  --sample-id MySample \
  --gene-panel /path/to/my_genes.tsv
```

A one-column file of symbols (with or without a `gene` header) is accepted, and gives
symbol-only matching. The report's "Custom…" textarea takes bare symbols, so it is
symbol-only too.

`--gene-panel` is repeatable, so several panels can be applied at once — a builtin and your
own list together, say. A variant or SV is kept if it hits any of them:

```bash
  --gene-panel lymphoid --gene-panel /path/to/my_genes.tsv
```

Each panel is registered under its filename stem; two files sharing a basename both stay
selectable, the second as `<name>-custom`. Every registered panel is a checkbox in the
report, so the reader can retick them without re-rendering.

## Bundled panels

| File | Contents |
|---|---|
| `lymphoid.{hg38,t2t}.tsv` | 234 non-Hodgkin lymphoma genes, **scoped per table**, with roles — see below |
| `sarcoma.hg38.tsv` | 140 soft-tissue and bone sarcoma genes — tumour suppressors, amplification targets and recurrent fusion partners — GENCODE v46 gene spans |
| `sarcoma.t2t.tsv` | the same 140 genes, spans from the CHM13v2.0 RefSeq Liftoff v5.1 annotation |

`sarcoma` carries no `applies_to` column, so every one of its genes filters both tables.
It carries no `role` column either: its `notes` are free text with no explicit
oncogene/TSG class, and roles are not inferred.

### `lymphoid`

Merged from two curated NHL lists that are deliberately not interchangeable:

- **SV list** — `NHL_Genes_{T2T,hg38}.bed`, 128 genes with per-reference spans, including
  the loci that only make sense as rearrangement partners (`IGH`, `IGK`, `IGL`, `TRA/D`,
  `TRB`, `TRG`, `DUSP22`).
- **Small-variant list** — `twist_genes.tsv`, 149 symbols with no coordinates, the panel's
  coding-mutation content; its `TSG`/`OG` class and remarks are kept in `notes`.

42 genes are on both lists and carry a blank `applies_to`; the 86 bed-only genes are `sv`
and the 106 twist-only genes are `snv`, giving 234 rows (107 and 235 before `FAM46C` was
dropped, see below). The beds are 4-column,
headerless, CRLF and carry no trailing newline (`wc -l` reports 127 for 128 genes), and
their coordinates are already 1-based inclusive gene spans in the same convention as the
other builtins — no BED half-open conversion is applied. `TRA/D` is kept verbatim: it is
not an HGNC symbol, but it is an `sv` row and so is matched positionally.

**`role`** is the twist list's class, copied out of `notes` (which is unchanged): `OG` →
`oncogene` (74), `TSG` → `tsg` (64), and the ten context-dependent `TSG/OG; …` entries
(`RHOA`, `IRF4`, `IKZF1`, `PAX5`, `FOXO1`, `BCL11B`, `ETV6`, `RUNX1`, `SUZ12`, `TCF3`)
→ `both`. The 86 bed-only `sv` rows have no class in their source and are left blank.

**Coordinates on the `snv` rows.** The 106 twist-only genes originally had none. They now
carry gene spans derived exactly as the `sarcoma` spans are (method and paths below), so
that the copy-number section can call them; they stay `snv`-scoped, so these spans are
never used for SV matching. Two needed special handling, recorded in each file's header:

- `CRLF2` is pseudoautosomal (PAR1) and annotated on both `chrX` and `chrY`; the `chrX`
  copy is shipped (both reference builds mask the `chrY` PAR).
- `U2AF1` (t2t only) is absent from the Liftoff annotation; its span comes from
  `GCF_009914755.1_T2T-CHM13v2.0_genomic.gtf.gz` (`NC_060945.1` = `chr21`), as for
  `DUX4L10` in `sarcoma`. It agrees with the hg38 locus (21q22.3).

No gene was left without coordinates. Note that the **bed-derived** spans of the SV rows
were *not* produced by this method — re-deriving them reproduces 90 of 121 non-IG/TR
genes exactly on hg38 and 43 of 121 on t2t, the rest differing by alternative first/last
exons — so the two groups of rows in one file come from different annotations. Spans from
the two references can also differ in length for the same gene, because GENCODE `gene`
features include long or read-through isoforms that the Liftoff RefSeq transcripts lack
(e.g. `RUNX1` is 1.22 Mb on hg38 and 262 kb on t2t; `ACTG1`, `CDKN1B` similarly).

**Corrections** (matching the pipeline repository's copy, so the two converge):

| Row | Problem | Fix |
|---|---|---|
| `EWSR1`, `KDM6B`, `SIK3` | CHM13 coordinates in the hg38 file | GENCODE v46 gene spans |
| `PRKBC` | transposition of `PRKCB`; matched nothing | renamed `PRKCB` |
| `RCK` | obsolete alias; the coordinates are `DDX6`'s | renamed `DDX6` |
| `FAM46C` | former name of `TENT5C`, which is already listed | dropped (235 rows → 234) |

Regenerating the `sarcoma` spans is mechanical — gene spans keyed on `gene_name`, taken from
`gene` features (GENCODE) or the min/max of `transcript` features (Liftoff, which has no
`gene` feature), restricted to `chr1`–`chr22`, `chrX`, `chrY`:

- hg38: `references/GRCh38.alt-masked-V2/annotation/gencode.v46.basic.annotation.gtf.gz`
- t2t: `references/chm13_v2.0_maskedY.rCRS/annotation/chm13v2.0_RefSeq_Liftoff_v5.1.gtf`

Neither annotation is keyed on current HGNC symbols throughout, so aliases in the source
gene list were mapped by hand. For `sarcoma`, from an input list of
151 lines: `VEGFR2`→`KDR`, `VEGFR3`→`FLT4`, `MKL2`→`MRTFB`, `MGEA5`→`OGA`, plus
`HER2`→`ERBB2`, `SYT`→`SS18`, `H3F3A`→`H3-3A` and `H3F3B`→`H3-3B`, whose targets were
already listed — those merged, as did seven verbatim duplicates, leaving 140 genes.

Two `sarcoma` symbols need the T2T annotation handled specially, and both are recorded in
that file's comment header:

- `POU2AF3` — the Liftoff annotation predates the rename and carries it as `COLCA2`.
- `DUX4L10` — the Liftoff annotation has no D4Z4 paralogs at all (only `DUX4` itself), so
  this span comes from `GCF_009914755.1_T2T-CHM13v2.0_genomic.gtf.gz`, whose chromosomes
  are NCBI accessions (`NC_060925.1` = `chr1` … `NC_060948.1` = `chrY`). Its 10q26
  position agrees with the hg38 locus, so this is a genuine match rather than a guess.

On a row that can match an SV (blank or `sv` in `applies_to`), a missing coordinate is a
**hard error** in `load_gene_panel()`, not a per-row downgrade to symbol matching — so a
gene that resolves in one annotation and not the other has to be either mapped or dropped
from that reference's file. Only an `snv`-scoped row may be left blank; it is then never
matched on position, and also gets no gene-level copy-number call, which is why the
builtin `lymphoid` `snv` rows now carry spans.
