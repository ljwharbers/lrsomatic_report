# CLAUDE.md

Guidance for Claude Code when working in this repository.

## What this project does

Standalone R/Quarto reporting tool for the [LRSomatic](https://github.com/nf-core/lrsomatic) Nextflow pipeline. Takes one sample's output directory and renders a self-contained HTML report for a clinical reader: overview (key findings per gene list, biomarkers), circos, copy number, genome instability (ShatterSeek, ecDNA), signatures, small-variant and SV tables (Severus + SAVANA, Padfoot, ReConPlot), read views and QC. Research use only.

**The README documents every clinical rule (tiers, CN thresholds, signature flags, sort ladders, HMF constants) in plain language: a constant changed here must be changed there too.**

## Running the report

```bash
Rscript bin/render_report.R --sample-dir $S --sample-id SAMPLE_ID --sex male --reference auto
```

- Output: `<sample-id>_report.html` plus the full small-variant table `<sample-id>_small_variants.tsv.gz` beside it.
- `--reference auto` detects `t2t`/`hg38` from the VEP file, then the somatic VCF, then the Severus VCF (`resolve_reference()`); inconclusive → `t2t` with a warning.
- Run mode comes from the files found (`has_normal`) unless `--run-mode paired|tumour_only` is given.
- `--gene-panel lymphoid|sarcoma|<tsv>` (repeatable, unions) ticks lists on load; default `none`. Key findings exist only for genes on a ticked list.
- Size knobs: `--embed slim|full`, `--embed-full-table yes|no`, `--png-quantise yes|no`.
- Optional: `--hmf-*` (HMF driver annotation), `--fasta` (read views), `--pileup-mods`, `--sv-view-window`.
- `--mode` and `--somatic-vcf` were removed; passing them fails.
- `bin/render_report.R` validates every option before rendering (abort = `message()` + `quit(status = 1)`; never call `quit()` inside the render path). The render runs in a unique `._render_*` work dir that is cleaned up unless it holds the only copy of a file.

## R conventions

- `=` for assignment, never `<-`.
- `data.table` throughout.
- Files in `R/` are plain scripts `source()`d by the Quarto template, not a package.
- Thousands separators: `fmt_int()` in text, `dt_format_int()` for DT columns (display-only; Buttons need `orthogonal = "export"`), `toLocaleString("en-US")` in JS.
- No `jsonlite`: JS payloads are hand-serialised with `js_vec`/`js_rows`/`js_num`/`js_quote`/`js_string`/`js_object` (`R/utils.R`). `js_num()` formats element-wise (vectorised `format()` pads).
- A missing optional input or column must make a rule unable to fire, never error. Tool output columns go through `resolve_columns()`, not positional indexing.

## Code architecture

**Entry point:** `bin/render_report.R` → `locate_outputs()` → `quarto::quarto_render()` on `templates/per_sample.qmd`, whose setup chunk sources `R/`, parses every section, then builds `OVERVIEW`, the circos, `PILEUP`, `SVVIEW`.

| File | Role |
|---|---|
| `utils.R` | Gene panels (`load_gene_panel`, `resolve_gene_panel`, `panel_intervals`, `panel_gene_intervals`, `panel_roles`), gene roles (`gene_roles`, `table_gene_roles`, `role_label`), `extract_extra_keys()`, JS serialisers, `js_facet_defs`, `resolve_columns`, `embed_svg_plot`/`embed_png`/`svg_img_src`, `count_small_variants`, `compute_tmb`, `small_variant_is_snv` |
| `references.R` | Cytobands/lengths from `assets/`, `detect_reference`/`resolve_reference`, `chromosomes_for_sex`, `PAR_REGIONS` |
| `locate_outputs.R` | Discovery not owned by a section: VEP somatic file, VAF VCF chain, ASCAT, QC (`pick_qc()`); derives `mode`/`has_normal` |
| `parse_smallvariants.R` | `parse_vep()` (→ `parse_vep_text`/`parse_vep_vcf`), `parse_caller_vcf`, `variant_key`, `build_variant_table`, ordering, slimming, sidecar/embedded full table, SNV density for circos |
| `parse_severus.R` | `parse_sv_vcf(f, caller)` for Severus and SAVANA, VEP join, panel hits, display columns, SV ordering, `SV_COLOURS`/`SV_YPOS` |
| `parse_ascat.R` | ASCAT, Wakhan and SAVANA CN/purity parsers, `circos_cn_segments()` |
| `parse_qc.R` | mosdepth, cramino, flagstat, samtools stats |
| `parse_padfoot.R` | Padfoot parser and `join_padfoot()` |
| `circos.R` | `draw_circos()` (circlize → SVG; returns path, label anchors, geometry, sectors) |
| `genome_zoom.R` | Payload for the circos click-to-zoom panel (`assets/js/genome_zoom.js`) |
| `circos_bnd.R` | Payload for the SV section's breakend circos (`assets/js/bnd_circos.js`) |
| `sections.R` + `sections/*.R` | Section-module registry and one module per migrated section (see below) |
| `hmf.R` | Optional HMF driver annotation (`build_hmf()` → `HMF`, `_hmf.qmd`) |
| `key_findings.R` | `build_overview()` → `OVERVIEW` (`_overview.qmd`, `assets/js/key_findings.js`) |
| `pileup.R` | Small-variant read views (`build_pileups()` → `PILEUP`, `assets/js/pileup.js`) |
| `sv_view.R` | SV read views (`build_sv_views()` → `SVVIEW`, `assets/js/sv_view.js`) |

**Assets:** `assets/references/{t2t,hg38}/` (cytobands, lengths, `transcripts.tsv.gz` built by `build_transcripts.R`), `assets/gene_lists/` (per-reference panel TSVs), `assets/signatures/` (aetiology lookup), `assets/js/` (inlined at render), `assets/styles/report.scss` (one partial per section, `_print.scss` last). `bin/{sv_view,genome_zoom,bnd_circos}_png.js` rasterise a rendered report's browser-drawn plots under node (no browser on the cluster).

## Section-module contract

New sections follow `R/sections/sv.R`:

1. `R/sections/<id>.R` calls `register_section(list(id, title, locate(sample_dir, sample_id), parse(inputs, section_data[, ctx])))`. `locate` owns discovery; `parse` returns one object, or an empty result. `ctx` is passed only if `parse` has ≥ 3 formals.
2. Parse order is `SECTION_ORDER` in `R/sections.R`; unlisted files follow alphabetically. Add the id there if another section reads its result.
3. `templates/sections/_<id>.qmd` reads `SECTION_DATA[["<id>"]]` and uses `section_notice(msg)` for "nothing to show".
4. Include it from `per_sample.qmd` (or a parent section's `.qmd`). Include paths are always relative to `templates/per_sample.qmd`.

Not yet migrated: SNV, QC, circos, ASCAT plots. The SNV section must stay in `locate_outputs()` because `--reference auto` needs the VEP path before Quarto runs.

Traps:
- `SECTION_DATA[[id]] = NULL` stores nothing; readers treat absent and NULL alike. ShatterSeek/ecDNA return `list(status = "not_run")` so "ran, found nothing" is distinguishable.
- Static plots go through `embed_svg_plot()`; raw HTML inside a callout/tabset from an `asis` chunk goes through a ```` ```{=html} ```` block (`raw_html()`). `svg_slim()` class rules must be `.svglite .sN.sN` or svglite's own stylesheet wins.
- Plain HTML tables need `data-quarto-disable-processing="true"`.
- Quarto moves a heading's `{#id}` onto its `<section>`; elements needing their own id use another (e.g. `#kf-root`).
- Quarto lowercases attributes in processed markup, so an SVG `viewBox` must be set from JS.

## Pipeline staging

The pipeline (`modules/local/lrsomaticreport/main.nf`) does not pass its published directory: it builds a `sample_dir/` of **symlinked files** (VEP/Severus/ASCAT flat at the root, QC flat in `qc/tumor/` and `qc/normal/`, the somatic VCF at `variants/phased/somatic_smallvariants.vcf.gz`, the rest at published paths; Wakhan only `solutions_ranks.tsv` + rank-1 `integer_profile.bed` and gene file, no HTML). Every discovery pattern must work in both layouts; discovery tests have a staged-layout twin. `list.files(recursive = TRUE)` does not descend into symlinked directories, so Wakhan files are found by literal `file.path()`. A new tool output also needs adding to the pipeline's staging channel, or it renders "not run" in every pipeline report.

## Key design rules and traps

### Small variants
- **VEP file is the variant set**; VAF/DP/GT/PS are joined from the VCF resolved into `somatic_vaf_vcf` (`variants/phased/…` → `variants/clairs{,to}/somatic.vcf.gz` → any non-germline VCF there).
- **Two VEP formats** in `*_SOMATIC_VEP.vcf.gz`, sniffed by header: text output (`#Uploaded_variation`, `Extra` column) and real VCF with `CSQ` (field order read from the header). Both return the same columns.
  - Text path: `Existing_variation` is a column, not an `Extra` key. Coordinates come from `variant_id`, not `Location`. An rsID-named row has `ref = NA` and carries `variant_class`; `small_variant_is_snv()` is the one SNV rule.
  - CSQ path: split each entry after appending one `|` (otherwise trailing empty fields vanish). A merged multi-caller VCF is filtered to `FILTER ∈ {PASS, .}` and `SOMATIC_CALLERS`, only when a `##INFO=<ID=CALLER` header exists; `parse_caller_vcf()` applies the same filter.
- **`variant_key()`** normalises indels (trimmed alleles at anchor+1). Each parser declares its `coord_space` (`vep` vs `vcf`) and the join uses it. Getting this wrong silently gives NA VAF.
- **Allele fraction** may be `AF`, `VAF`, or derived from `AD`. The sample column is chosen by name (`pick_sample_column()`), never position. DeepSomatic's GT is blanked.
- **Plugin columns** (`VEP_ANNOTATION_FIELDS`): a column exists only if its field is *declared* in the header; declared but empty gives an all-NA column. dbSNP/COSMIC presence comes from `vep_cache_sources()` (text scan anchored at line start). The "Annotation sources" footnote reports what is absent. Attributes (`vep_fields`, etc.) are dropped by `merge()`/`unique()`/row subsetting and must be re-attached.
- **One row per variant × gene**: best impact, then MANE Select, MANE Plus Clinical, canonical, VEP order. `mane` is a label (`mane_label()`), created only when populated. `short_hgvs()` is applied in `build_variant_table()`.
- **Column order** is `SNV_DISPLAY_COLUMNS`; all JS resolves columns by name, so reordering is free and **renaming is the hazard** (facets, class/score column lists, `*_COLS`).
- ClinVar pathogenicity is token-matched (`clinvar_is_pathogenic()`), never substring.
- The single `vaf` column can come from a different caller than `callers` after a consensus merge; the footnote says so rather than fixing it.
- **Slimming**: `variant_table` is the full table (all counts, TMB, overview); `variant_embed` is what the DT shows. The full table is written as a one-member gzip sidecar (`R.utils::gzip()`, not `fwrite(compress=)`) and optionally embedded for Download / Show all (`assets/js/full_table.js`).

### Structural variants
- **One row per rearrangement**: mate records collapsed (`MATE_ID` Severus, `MATEID` SAVANA) into bedpe-shaped `chrom_a/pos_a/chrom_b/pos_b`. Partner locus from ALT brackets, matched reference-agnostically. SAVANA BND pairs on one chromosome are typed DEL/DUP/INV from `BP_NOTATION`.
- Severus orientation comes from `INFO/STRANDS`, not ALT brackets.
- Both callers are listed, never merged; `id` is unique across callers (prefixed `<caller>:` on collision, after the Padfoot join). One caller (Severus if present) drives the genome circos.
- VEP SV annotation joins on record ID (locus only as a whole-table fallback); a missing VEP SV file empties gene columns but keeps every SV.
- **Display**: `locus`/`size`/`genes` are derived; raw coordinate columns stay hidden. Span vs junction is decided by `svclass` (`SV_JUNCTION_CLASSES`), not by same-contig. `locus`/`size` sort on hidden `locus_sort`/`size_bp`. `genes` and `role` are computed in the browser/template, not stored. Export passes an explicit column list (Buttons defaults to `:visible`).
- Padfoot joins with one key for the whole table (id, mate id or stem), locus fallback only when no id key matches.
- SV table cells rendered from panel state need `rows().invalidate("data").draw()` on panel change (DataTables renders a cell once per `<tr>`).

### Gene panels
- Opt-in, filtered only in the browser; tables are always built unfiltered. Unknown panel names are errors.
- A panel is a list (round-trips through Quarto YAML: vectors may come back as lists, empty as `NULL` — use `unlist()`).
- Optional `applies_to` column (`snv`/`sv`/blank). Interval vectors are built from SV-scoped rows only; `all_*` vectors hold every row (gene-level CN).
- SVs match by **position** when the panel has coordinates (`SV_PANEL_WINDOW_BND` 1 Mb, `SV_PANEL_WINDOW_OTHER` 100 kb), else by symbol. `panel_hit` labels read `GENE (side, how)` plus ` [panel]` when several are ticked.
- `sv_panel_hits()` (R) and `svPanelHits()` (JS, `panel-js-data` chunk) implement the same rule and must change together; only the tests call the R copy now.
- Coordinate panels must declare their reference; a mismatch is an error. Reference is resolved before panels load.
- Nothing ticked = unfiltered tables, but **no key findings**.

### Copy number
- One segment source: Wakhan rank-1 `integer_profile.bed`, else ASCAT. Purity/ploidy come from the same source. All sources' purities are listed; a spread ≥ `PURITY_SPREAD_WARN` shows a warning.
- Calls follow COSMIC CGC (constants at the top of `R/sections/cna.R`); male X/Y use half ploidy; PARs count as autosomal. A gene with no overlapping segment is `call = NA` ("no segment"), never neutral.
- Call tokens are not display text: `cna_call_label(call, cn)` is the only place a call becomes words (table, key findings, and through the alteration the ReConPlot captions). `deep loss` (CGC threshold met with copies left) reads "loss to N copies", never "deletion": "homozygous deletion" is CN 0 only, and `loss` reads "loss", not "heterozygous loss".
- `integer_profile.bed`'s header is the last leading `#` line.
- SAVANA segments are display-only; they never enter calls, circos, HMF or findings. Its default figure is a rounded, merged profile the report derives (`cna_savana_rounded()`); the caption must say the rounding is the report's. The unrounded plot is embedded only with `--embed full`.
- SAVANA writes no fit files when it finds no fit (only `No_fit_found_PARAMS.tsv`), so that case must not read "not run".
- `solutions_by_source`'s `top` rows are `purity_by_source`, so the purity plot, printed line and disagreement check cannot diverge. Tab order: Purity & Ploidy, ASCAT, Wakhan, SAVANA.
- Wakhan segments with zero coverage are masked once in `cna_parse()`.

### Key findings / overview
- Computed in R for every list, filtered in the browser by `key_findings.js` (`kfRowMatches` is the shared predicate, also used by circos labels and ReConPlot). One `<tbody>` per gene, one `<tr>` per alteration.
- Tiers come from `kf_tier()` over `+`-joined evidence tokens; add rules as tokens.
- The report says "priority" wherever the code says `tier` (renamed in 2.5.1: in diagnostics "tier" means the AMP/ASCO/CAP tiers); identifiers keep `tier`, and ShatterSeek's PCAWG tier keeps its name.
- SV findings: span hits count only if a breakpoint is in the gene or a focal (≤ 3 Mb) DEL/DUP covers it. Calls of different callers within 1 kb are one event (`kf_sv_events()`); a rearrangement joining two listed genes is one row (`EWSR1–ATF1`).
- Demotions: CN in PARs, CN loss / non-translocation SV at IG/TR loci → tier 3.
- Second hit: a qualifying small variant or a disrupting SV (direct / Padfoot; not proximity, intronic, recombining or rescued; not a non-junction `padfoot_low`/`unannotated` call; a DUP only with a breakpoint in the gene or Padfoot) in a listed gene with CN LOH is `biallelic`: "… + LOH", "possible biallelic (LOH)", tier 2 → 1, never for an oncogene by `table_gene_roles()` precedence (curated first, HMF only filling; `kf_oncogenes()`), one set for generic and HMF lines so the mark, the lift and both lines agree, HMF small-variant rows included. An SV counts only when the LOH run (segment order, not contiguity: ASCAT segments have gaps) reaches > `KF_LOH_SV_MARGIN` beyond it — past a DEL on either side, past the in-gene breakpoints on both sides otherwise (`kf_loh_beyond()`; no segments → not counted), since an SV makes its own LOH. LOH alone is never a row; "LOH in gene" is decided per line, never over all of a gene's lines (the browser shows only the ticked lists').
- The same alteration from a list's own rules and from `hmf_driver` shares a `merge_key` (`kf_merge_keys()`: gene + variant, or gene + CN direction; SVs never) → `data-merge`; `kfSummarise()` shows co-visible lines of a group sharing it **and the tier** as the first one, with `kfMergeEvidence()` text and every member's lists (a "+ LOH" line's key gets `|loh`, so lines that disagree never merge); `nLow`/`nRescued` count after merging. A key is kept only when exactly one generic and one HMF line share it (`build_findings()`), so two generic lines never merge. R never merges them: with one list ticked, that list's own line must show.
- `window.registerPanelListener()` listeners must be idempotent.
- The key-findings table scrolls in `.kf-table-wrap` with a sticky header: that needs `border-collapse: separate` on screen, and the rule between genes lives on `tr.kf-row--head` (print restores collapse).
- Acceptance case: CCS15-PB with `--gene-panel sarcoma` gives one priority-1 `EWSR1–ATF1` finding and CDKN2A as one gene with two lines. Ask for current sample paths; scratch is purged.

### Table UI
- Categorical columns use tickbox filters (`assets/js/facet_filter.js`), values enumerated in R (`js_facet_defs()`). One extra `ext.search` predicate, spliced to the end so counts include the gene panel. Counts per column exclude that column's own ticks. Menus live in `<body>`, `position: fixed`. No ids in header markup (DataTables clones the header).
- Row buttons are a synthetic `actions` first column; `assets/js/row_details.js` fills the details panel. Character cells are already escaped by DT — do not escape again. The pressed look is CSS only, off state the JS already repaints on every draw (`aria-expanded`, `tr.svv-selected`, `tr.pileup-selected`).
- SV column order has one definition, `SV_DISPLAY_COLUMNS` (locus, svtype, panel_hit, impact, padfoot_impact, vaf, padfoot_role, padfoot_type lead). JS resolves columns by name, so reorder freely; never rename.
- Long cells are clipped by `td.cell-clip` classes, not by the render.
- Both tables open sorted by pathogenicity, sorted **in R** (never a DT `order` option). SV order is the permutation `SV_ORDER`; `SECTION_DATA$sv$table` keeps its own order, so don't pair vectors with it by position after reordering.

### Read views
- Small variants: one streamed `samtools view -M -L | samtools mpileup` per chunk; never `mpileup -l` on the BAM. Needs `--fasta` (checked against the BAM header). Each pipe stage writes its own exit status (no pipefail); a failure reads `n/a`, never 0 reads.
- Allele classes are decided once in R. Blobs are zlib (`DecompressionStream("deflate")`), versioned; `PILEUP_V1_MD5` pins the tagless format.
- Methylation (`--pileup-mods`): only alignments with MM tags get `--output-mods --no-output-ins-mods` (long flag names always). A probe or parse failure must never read as "unmethylated".
- SV views: `samtools view | cut | awk` (`SVV_AWK`), chains of segments per read, support decided in R. `renderSvg()` returns a string so it runs under node; SVG CSS rules in `_sv_view.scss`/`_genome_zoom.scss` must stay flat (`rsvg-convert` has no CSS variables; the PNG tools resolve them).
- Read views open from the row button only.
- The pipeline does not stage BAMs/FASTA yet.

### Other sections
- **Signatures**: reindex MatrixGenerator matrices to COSMIC channel order (`sig_channels()`). Contexts below `SIG_MIN_MUTATIONS` or cosine 0.9 are flagged and never feed the overview.
- **ShatterSeek**: one table across caller combinations, which can disagree; a 0-byte TSV is a stub.
- **ecDNA**: a 0-byte `*_CNV_SEEDS.bed` is a negative result; CoRAL without AmpliconClassifier is `unclassified`, not "none".
- **ReConPlot**: PNGs only; slim mode embeds selected chromosomes (≤ `RECONPLOT_MAX_CHROMS`), no genome-wide strip. The whole section is one collapsed callout. Only `RECONPLOT_DEFAULT_KINDS` (chromothripsis) is ticked on load. A grid showing nothing gets a note naming the three causes (unticked reason, unticked gene list, ShatterSeek tier); its wording lives in `reconplot_hidden_note()`, `assets/js/reconplot_note.js` and `tests/fixtures/reconplot/notes.tsv` — change all three together.
- **WhatsHap**: germline phasing stats, shown inside QC details; `whatshap_totals()` feeds the overview card.
- **QC**: `pick_qc()` ranks matches (prefers `qc/`, aligned cramino over uBAM). Parsers match keys exactly (`CRAMINO_KEYS`, `FLAGSTAT_LABELS`); 0-byte files parse to empty.
- **HMF**: opt-in, `HMF = NULL` without `--hmf-driver-panel`. Reads `vep_data` (needs every transcript). Reference is declared (`REFERENCE` file), never guessed. On CHM13 falls back to `CANONICAL=YES` + symbol.
- **Circos**: SNV density (1 Mb bins), not points. Driver labels are drawn in the browser over the static SVG from anchors read off the device. `SV_COLOURS` has one definition; `test-severus.R` checks the SCSS `--circos-sv-*` copies match.
- **No methylation section** by decision: modkit pileups are too large and unindexed.

### Styling
- Dark rules only through `@mixin dark-mode` (respects the toggle; print is always light). Never a raw `prefers-color-scheme` block.
- `$web-font-path: false`; fonts only from `_fonts.scss`.
- Bootstrap's `--bs-*` variables are remapped inside `dark-mode`; anything that stays light there (circos plates, `.sig-figure`) re-pins them, or its links and captions go pale.
- DT cell tints are `--tint-*` tokens in `report.scss`, written inline as `var(--tint-…)` by `formatStyle()`/`createdCell`. Both themes' cell resets skip `td[style*="background"]`, so a hex literal there puts a light pastel under dark-mode text (`test-foundation.R` guards this).
- Amber and green **text** uses `--color-warning-ink` / `--color-success-ink`; `--color-warning` / `--color-success` stay for keylines, dashes and fills.
- Page width is set by overriding Quarto's `toc-left` grid, not `max-width`.
- Every embedded PNG is quantised with `pngquant` at `--quality=95-100`; any failure embeds the original. Never lower the floor.
- Typical slim render sizes 4.5–7 MB; much larger means something slim should leave out is embedded.

## Dependencies

`recipe/meta.yaml` is the source of truth; `container/environment.yml` must list the same packages (`container/check_deps.py` enforces it). Non-R deps: `samtools`, `pngquant`, `dart-sass` (pinned). Don't add a dependency without updating both. Several packages are only called namespaced (`svglite::`, `base64enc::`, `knitr::`, `R.utils::`) — grep for `pkg::`, not just `library(`.

Tested with R 4.4.1 and Quarto 1.5.57.

## Tests

From the repository root:

```bash
Rscript -e 'testthat::test_dir("tests/testthat")'
for f in tests/js/test-*.js; do node "$f"; done
```

- R tests are in `tests/testthat/`; fixtures in `tests/fixtures/<area>/`. `setup.R` sources `R/` (sections in parse order, `key_findings.R` after); `test-circos.R` sources `R/circos.R` itself and skips without `circlize`. samtools-dependent tests skip without it.
- JS tests use plain `node`, no dependencies. `test-sv-panel-hits.js` extracts code from `per_sample.qmd` by the literal `cat(r"----(` anchor and the `// Checked panels` comment — don't reword those.
- Pinned fixtures: `genome_zoom/blob.json` (regenerate with `make_fixture.R`), `pileup/blob*.json`/`*.b64`, `sv_view/blob_*.json`, `PILEUP_V1_MD5`.
- `test-cli.R` checks `VERSION` = recipe version and that `--help` lists every flag the pipeline passes.
- CI (`.github/workflows/tests.yml`) fails on any skip except `test-instability.R`. Nothing DOM-shaped is tested; a full render on real data is a by-hand check.

## Releasing

`VERSION` is the single source of truth; `recipe/meta.yaml` must match and the tag must be `v<VERSION>`. Pre-releases are `2.0.0rc1` (no `-`). The recipe's `sha256` is recorded in a follow-up commit after the tag exists.
