# Severus VCF fixtures. Written to a temp .vcf.gz so the real reader (header sniffing,
# INFO parsing, mate collapse) is exercised rather than a hand-built data.table.
write_severus_vcf = function(records, header_extra = character(0)) {
  path = tempfile(fileext = ".vcf.gz")
  con  = gzfile(path, "wt")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "##source=Severus_test",
    header_extra,
    paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
            "FORMAT", "SAMPLE1"), collapse = "\t")
  ), con)
  writeLines(records, con)
  close(con)
  path
}

# CHROM POS ID REF ALT QUAL FILTER INFO FORMAT SAMPLE1
rec = function(chrom, pos, id, alt, info, vaf = "0.30") {
  paste(chrom, pos, id, "N", alt, "60.0", "PASS", info, "GT:VAF", paste0("0/1:", vaf),
        sep = "\t")
}

mate_pair = function(prefix = "severus_BND1", chrom_a = "chr1", pos_a = 1000L,
                     chrom_b = "chr2", pos_b = 5000L) {
  c(rec(chrom_a, pos_a, paste0(prefix, "_1"), sprintf("N[%s:%d[", chrom_b, pos_b),
        sprintf("SVTYPE=BND;MATE_ID=%s_2;STRANDS=++", prefix)),
    rec(chrom_b, pos_b, paste0(prefix, "_2"), sprintf("]%s:%d]N", chrom_a, pos_a),
        sprintf("SVTYPE=BND;MATE_ID=%s_1;STRANDS=++", prefix)))
}

test_that("a mate pair collapses to one row carrying both breakend loci", {
  v = write_severus_vcf(mate_pair())
  on.exit(unlink(v))
  r = parse_severus_somatic_records(v)

  expect_equal(nrow(r), 1L)
  expect_equal(r$id, "severus_BND1_1")
  expect_equal(r$id_b, "severus_BND1_2")
  expect_equal(r$chrom_a, "chr1"); expect_equal(r$pos_a, 1000L)
  expect_equal(r$chrom_b, "chr2"); expect_equal(r$pos_b, 5000L)
  expect_equal(r$svclass, "translocation")
})

test_that("an intra-chromosomal breakend is classed apart from a translocation", {
  v = write_severus_vcf(mate_pair(chrom_a = "chr3", pos_a = 100L,
                                  chrom_b = "chr3", pos_b = 900L))
  on.exit(unlink(v))
  expect_equal(parse_severus_somatic_records(v)$svclass, "intra-chr breakend")
})

test_that("an unpaired _1 and an sBND stay as singletons", {
  v = write_severus_vcf(c(
    rec("chr1", 1000L, "severus_BND9_1", "N[chr5:2000[",
        "SVTYPE=BND;MATE_ID=severus_BND9_2"),                  # mate filtered out
    rec("chr7", 7000L, "severus_sBND3", "N.", "SVTYPE=sBND")    # single breakend
  ))
  on.exit(unlink(v))
  r = parse_severus_somatic_records(v)

  expect_equal(nrow(r), 2L)
  expect_true(all(is.na(r$id_b)))
  # The orphaned mate's locus is still named by ALT, so it is not lost.
  expect_equal(r[id == "severus_BND9_1", chrom_b], "chr5")
  expect_equal(r[id == "severus_BND9_1", pos_b], 2000L)
  # A single breakend has no partner in ALT at all.
  expect_true(is.na(r[id == "severus_sBND3", chrom_b]))
  expect_equal(r[id == "severus_sBND3", svclass], "single breakend")
  # sBND must not be filed with the contiguous types, whose track has no place for it.
  expect_equal(nrow(severus_circos_tracks(r)$nontrans), 0L)
})

test_that("the partner locus parses from all four ALT bracket forms, with or without chr", {
  alts = c("N[chr7:24547089[", "]chr7:24547089]N", "N]chr7:24547089]", "[chr7:24547089[N")
  for (a in alts) {
    v = write_severus_vcf(rec("chr1", 100L, "b1", a, "SVTYPE=BND"))
    r = parse_severus_somatic_records(v)
    expect_equal(r$chrom_b, "chr7", info = a)
    expect_equal(r$pos_b, 24547089L, info = a)
    unlink(v)
  }
  # A bare-contig reference: the "chr" prefix is added, not required.
  v = write_severus_vcf(rec("1", 100L, "b1", "N[7:555[", "SVTYPE=BND"))
  on.exit(unlink(v))
  r = parse_severus_somatic_records(v)
  expect_equal(r$chrom_a, "chr1")
  expect_equal(r$chrom_b, "chr7")
  expect_equal(r$pos_b, 555L)
})

test_that("a partner contig whose name holds colons parses to its last colon", {
  # HLA contigs (GRCh38 analysis set) are named like HLA-A*01:01:01:01
  alts = c("N[HLA-A*01:01:01:01:2500[", "]HLA-A*01:01:01:01:2500]N",
           "N]HLA-A*01:01:01:01:2500]", "[HLA-A*01:01:01:01:2500[N")
  for (a in alts) {
    v = write_severus_vcf(rec("chr6", 100L, "b1", a, "SVTYPE=BND"))
    r = parse_severus_somatic_records(v)
    unlink(v)
    expect_equal(r$chrom_b, "chrHLA-A*01:01:01:01", info = a)
    expect_equal(r$pos_b, 2500L, info = a)
    expect_equal(r$svclass, "translocation", info = a)
  }
})

test_that("a VCF with no END and a malformed BND ALT parses instead of erroring", {
  # No record carries END= or SVLEN=, and one ALT has no partner locus at all.
  v = write_severus_vcf(c(
    rec("chr1", 100L, "i1", "ACGT", "SVTYPE=INS"),
    rec("chr2", 200L, "b1", "N.",   "SVTYPE=BND")
  ))
  on.exit(unlink(v))
  r = parse_severus_somatic_records(v)

  expect_equal(nrow(r), 2L)
  expect_equal(r[id == "i1", pos_b], 100L)   # END falls back to POS
  expect_true(is.na(r[id == "b1", pos_b]))
  expect_true(all(is.na(r$sv_len)))
})

test_that("VAF comes from the FORMAT field", {
  v = write_severus_vcf(rec("chr1", 100L, "d1", "<DEL>", "SVTYPE=DEL;END=900;SVLEN=800",
                            vaf = "0.42"))
  on.exit(unlink(v))
  r = parse_severus_somatic_records(v)
  expect_equal(r$vaf, 0.42)
  expect_equal(r$pos_b, 900L)
  expect_equal(r$sv_len, 800L)
})

test_that("a VCF with no FORMAT/SAMPLE columns still yields its SVs", {
  # Reading a fixed 10 columns would fail here and return zero rows, which reads
  # exactly like "this sample has no SVs".
  path = tempfile(fileext = ".vcf.gz")
  con  = gzfile(path, "wt")
  writeLines(c("##fileformat=VCFv4.2",
               paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"),
                     collapse = "\t"),
               paste("chr1", 100, "d1", "N", "<DEL>", "60.0", "PASS",
                     "SVTYPE=DEL;END=900", sep = "\t")), con)
  close(con)
  on.exit(unlink(path))

  r = parse_severus_somatic_records(path)
  expect_equal(nrow(r), 1L)
  expect_equal(r$pos_b, 900L)
  expect_true(is.na(r$vaf))
})

test_that("circos links are one per rearrangement", {
  v = write_severus_vcf(c(mate_pair("severus_BNDa"),
                          mate_pair("severus_BNDb", chrom_b = "chr4", pos_b = 8000L)))
  on.exit(unlink(v))
  tr = severus_circos_tracks(parse_severus_somatic_records(v))
  expect_equal(nrow(tr$translocations), 2L)
})

# ---- VEP annotation join -------------------------------------------------

write_vep_sv_vcf = function(records) {
  path = tempfile(fileext = ".vcf.gz")
  con  = gzfile(path, "wt")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: Allele|Consequence|IMPACT|SYMBOL|Gene\">",
    paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"), collapse = "\t")
  ), con)
  writeLines(records, con)
  close(con)
  path
}

vep_rec = function(chrom, pos, id, alt, csq, filter = "PASS") {
  paste(chrom, pos, id, "N", alt, "60.0", filter, paste0("SVTYPE=X;CSQ=", csq), sep = "\t")
}

test_that("the annotation join is keyed on record ID, not locus", {
  # A DEL and a BND start at the same base: keying on the locus leaks the DEL's gene
  # onto the breakend (and vice versa).
  sv = write_severus_vcf(c(
    rec("chr1", 5000L, "severus_DEL1", "<DEL>", "SVTYPE=DEL;END=9000;SVLEN=4000"),
    rec("chr1", 5000L, "severus_BND2_1", "N[chr9:700[", "SVTYPE=BND;MATE_ID=severus_BND2_2"),
    rec("chr9", 700L,  "severus_BND2_2", "]chr1:5000]N", "SVTYPE=BND;MATE_ID=severus_BND2_1")
  ))
  vep = write_vep_sv_vcf(c(
    vep_rec("chr1", 5000L, "severus_DEL1",   "<DEL>",       "deletion|feature_truncation|HIGH|DELGENE|ENSG1"),
    vep_rec("chr1", 5000L, "severus_BND2_1", "N[chr9:700[", "N|feature_truncation|MODIFIER|SIDEA|ENSG2"),
    vep_rec("chr9", 700L,  "severus_BND2_2", "]chr1:5000]N", "N|feature_truncation|HIGH|SIDEB|ENSG3")
  ))
  on.exit(unlink(c(sv, vep)))

  t = build_sv_table_from_vep(sv, vep)
  expect_equal(nrow(t), 2L)
  expect_equal(t[id == "severus_DEL1", gene_a], "DELGENE")
  expect_equal(t[id == "severus_BND2_1", gene_a], "SIDEA")
  # Side B's symbols come from the mate record, which is what makes a panel gene at the
  # far breakend visible at all.
  expect_equal(t[id == "severus_BND2_1", gene_b], "SIDEB")
  # ...and the higher-impact side supplies consequence/impact.
  expect_equal(t[id == "severus_BND2_1", impact], "HIGH")
})

test_that("two symbolic SVs at one position keep their own annotation", {
  # Same CHROM/POS/REF/ALT, different IDs: collapsed as one variant, the second ID had no annotation
  sv = write_severus_vcf(c(
    rec("chr14", 106332593L, "severus_DEL1810", "<DEL>", "SVTYPE=DEL;END=106332924;SVLEN=331"),
    rec("chr14", 106332593L, "severus_DEL1811", "<DEL>", "SVTYPE=DEL;END=106334119;SVLEN=1526")))
  vep = write_vep_sv_vcf(c(
    vep_rec("chr14", 106332593L, "severus_DEL1810", "<DEL>", "deletion|downstream_gene_variant|MODIFIER|IGHV3-30|E1"),
    vep_rec("chr14", 106332593L, "severus_DEL1811", "<DEL>", "deletion|feature_truncation|HIGH|IGHV3-32|E2")))
  on.exit(unlink(c(sv, vep)))

  t = build_sv_table_from_vep(sv, vep)
  setkey(t, id)
  expect_equal(t["severus_DEL1810"]$gene_a, "IGHV3-30")
  expect_equal(t["severus_DEL1810"]$impact, "MODIFIER")
  expect_equal(t["severus_DEL1811"]$gene_a, "IGHV3-32")
  expect_equal(t["severus_DEL1811"]$impact, "HIGH")
  expect_equal(t["severus_DEL1811"]$consequence, "feature_truncation")
  # The coverage footnote counts both as annotated
  expect_equal(attr(t, "n_annotated"), 2L)
})

test_that("the locus fallback still reads one record per locus", {
  # No ID overlaps, so the join falls back to the locus; that path keeps its old reading
  sv = write_severus_vcf(rec("chr1", 5000L, "caller_DEL1", "<DEL>", "SVTYPE=DEL;END=9000;SVLEN=4000"))
  vep = write_vep_sv_vcf(c(
    vep_rec("chr1", 5000L, "other_A", "<DEL>", "deletion|feature_truncation|HIGH|GENEA|E1"),
    vep_rec("chr1", 5000L, "other_B", "<DEL>", "deletion|feature_truncation|HIGH|GENEB|E2")))
  on.exit(unlink(c(sv, vep)))
  expect_equal(build_sv_table_from_vep(sv, vep)$gene_a, "GENEA")
})

test_that("a missing SV VEP VCF leaves the gene columns empty but keeps every SV", {
  sv = write_severus_vcf(mate_pair())
  on.exit(unlink(sv))
  t = build_sv_table_from_vep(sv, NULL)
  expect_equal(nrow(t), 1L)
  expect_true(is.na(t$gene_a) && is.na(t$gene_b))
  expect_equal(t$pos_b, 5000L)
})

# ---- Panel matching ------------------------------------------------------

sv_rows = function() data.table(
  id      = c("bnd1", "del1"),
  svtype  = c("BND", "DEL"),
  svclass = c("translocation", "DEL"),
  chrom_a = c("chr8", "chr10"),
  pos_a   = c(1000000L, 5000000L),
  chrom_b = c("chr14", "chr10"),
  pos_b   = c(2000000L, 5100000L),
  gene_a  = c("SOMEGENE", NA_character_),
  gene_b  = c(NA_character_, NA_character_)
)

coord_panel = function(gene, chrom, start, end)
  list(has_coords = TRUE, genes = gene, interval_gene = gene,
       chrom = chrom, start = as.integer(start), end = as.integer(end))

test_that("a coordinate panel matches exactly at the window edge and not beyond it", {
  sv = sv_rows()
  # BND side A at chr8:1,000,000 — an interval starting exactly 1 Mb away matches.
  expect_equal(sv_panel_hits(sv, coord_panel("EDGE", "chr8", 2000000, 2000100))[1],
               "EDGE (A, 1 Mb)")
  expect_equal(sv_panel_hits(sv, coord_panel("PAST", "chr8", 2000001, 2000100))[1], "")
  # DEL span chr10:5,000,000-5,100,000 — 100 kb window on the span, not on each end.
  expect_equal(sv_panel_hits(sv, coord_panel("EDGE", "chr10", 5200000, 5200100))[2],
               "EDGE (span, 100 kb)")
  expect_equal(sv_panel_hits(sv, coord_panel("PAST", "chr10", 5200001, 5200100))[2], "")
})

test_that("a hit says whether it is on the gene or only near it", {
  sv = sv_rows()
  # The whole point of the second token: a breakend inside the gene and one most of a
  # megabase away are both hits, and have to read differently.
  expect_equal(sv_panel_hits(sv, coord_panel("INSIDE", "chr8", 999000, 1001000))[1],
               "INSIDE (A, direct)")
  expect_equal(sv_panel_hits(sv, coord_panel("NEARBY", "chr8", 1300000, 1310000))[1],
               "NEARBY (A, 300 kb)")
  # Distance is measured from the locus, not from the edge of the window around it.
  expect_equal(sv_panel_hits(sv, coord_panel("CLOSE", "chr8", 1000500, 1001000))[1],
               "CLOSE (A, 500 bp)")
  # A DEL that swallows the gene is direct, however wide the deletion is.
  expect_equal(sv_panel_hits(sv, coord_panel("SPANNED", "chr10", 5040000, 5060000))[2],
               "SPANNED (span, direct)")
})

test_that("a mixed-case panel gene is labelled upper-case, as the JS filter labels it", {
  sv = sv_rows()
  # svPanelHits() upper-cases interval genes (per_sample.qmd), and so do symbol matching and roles
  expect_equal(sv_panel_hits(sv, coord_panel("C11orf95", "chr8", 999000, 1001000))[1],
               "C11ORF95 (A, direct)")
  expect_equal(sv_panel_hit_table(sv, coord_panel("C11orf95", "chr8", 999000, 1001000))$gene, "C11ORF95")
})

test_that("a non-BND row with no second position gets no span window, in R as in JS", {
  sv = sv_rows()[2]
  sv[, pos_b := NA_integer_]
  # svPanelHits() treats a null pos_b as missing too; 0 would open a window from the contig start
  expect_equal(sv_panel_hits(sv, coord_panel("NEAR0", "chr10", 1000, 2000)), "")
  expect_equal(sv_panel_hits(sv, coord_panel("ATPOS", "chr10", 4999000, 5001000)), "")
  # A BND keeps the side it has
  bnd = sv_rows()[1][, `:=`(chrom_b = "chr8", pos_b = NA_integer_)]
  expect_equal(sv_panel_hits(bnd, coord_panel("ATPOS", "chr8", 999000, 1001000)), "ATPOS (A, direct)")
})

test_that("a panel interval matching only side B is still a hit", {
  sv = sv_rows()
  hits = sv_panel_hits(sv, coord_panel("FARSIDE", "chr14", 2000500, 2001000))
  expect_equal(hits[1], "FARSIDE (B, 500 bp)")
  expect_equal(hits[2], "")
})

test_that("a symbol-only panel matches either side's annotated gene, with no window", {
  sv = sv_rows()
  sym = list(has_coords = FALSE, genes = c("SOMEGENE", "OTHER"))
  # No coordinates on this path, so a symbol hit is always reported as direct.
  expect_equal(sv_panel_hits(sv, sym), c("SOMEGENE (A, direct)", ""))
  # A gene 1 Mb away is invisible to symbol matching — the failure this replaces.
  expect_equal(sv_panel_hits(sv, list(has_coords = FALSE, genes = "EDGE")), c("", ""))
})

test_that("a scoped panel matches SVs on genes_sv, not on an snv-scoped gene", {
  sv = sv_rows()
  # SOMEGENE is annotated on side A, but the panel scopes it to small variants only.
  scoped = list(has_coords = FALSE, genes = c("SOMEGENE", "OTHER"),
                genes_snv = c("SOMEGENE", "OTHER"), genes_sv = "OTHER")
  expect_equal(sv_panel_hits(sv, scoped), c("", ""))
  # ... and it matches once the same gene is SV-scoped.
  scoped$genes_sv = c("SOMEGENE", "OTHER")
  expect_equal(sv_panel_hits(sv, scoped), c("SOMEGENE (A, direct)", ""))
})

test_that("no panel means no hits, and an empty table is handled", {
  expect_equal(sv_panel_hits(sv_rows(), NULL), c("", ""))
  expect_equal(sv_panel_hits(sv_rows(), list()), c("", ""))
  expect_equal(sv_panel_hits(data.table(), coord_panel("X", "chr1", 1, 2)), character(0))
})

test_that("several panels union, and each hit says which panel it came from", {
  sv = sv_rows()
  panels = list(a = coord_panel("AGENE", "chr8", 999000, 1001000),
                b = coord_panel("BGENE", "chr10", 5040000, 5060000))
  hits = sv_panel_hits(sv, panels)
  # Row 1 hits only panel a, row 2 only panel b — union means both rows are kept.
  expect_equal(hits[1], "AGENE (A, direct) [a]")
  expect_equal(hits[2], "BGENE (span, direct) [b]")

  # Two panels hitting the same row list both, in panel order.
  both = sv_panel_hits(sv, list(a = coord_panel("AGENE", "chr8", 999000, 1001000),
                                b = coord_panel("BGENE", "chr8", 1300000, 1310000)))
  expect_equal(both[1], "AGENE (A, direct) [a], BGENE (A, 300 kb) [b]")
})

test_that("a lone panel carries no [name] suffix, however it is passed", {
  # The suffix exists to disambiguate a union; with one panel there is nothing to
  # disambiguate, and the labels must stay byte-identical to the single-panel report.
  # svPanelHits() in per_sample.qmd applies the same rule.
  sv = sv_rows()
  p  = coord_panel("INSIDE", "chr8", 999000, 1001000)
  expect_equal(sv_panel_hits(sv, p)[1], "INSIDE (A, direct)")
  expect_equal(sv_panel_hits(sv, list(lymphoid = p))[1], "INSIDE (A, direct)")
})

test_that("a symbol-only and a coordinate panel can be active together", {
  sv = sv_rows()
  hits = sv_panel_hits(sv, list(sym  = list(has_coords = FALSE, genes = "SOMEGENE"),
                                pos  = coord_panel("NEARBY", "chr8", 1300000, 1310000)))
  expect_equal(hits[1], "SOMEGENE (A, direct) [sym], NEARBY (A, 300 kb) [pos]")
  expect_equal(hits[2], "")
})

test_that("build_sv_table maps the gene-annotated TSV onto the shared schema", {
  tsv = data.table(
    ID = c("SV1", "SV2"), SVTYPE = c("DEL", "BND"), DETAILED_TYPE = c("DEL", "BND"),
    START_CHROM = c("1", "chr2"), START_POS = c(1000L, 2000L),
    END_CHROM   = c("1", "chr7"), END_POS   = c(5000L, 6000L),
    SV_LEN = c(4000L, NA_integer_), VAF = c(0.4, 0.5),
    NHL_GENE_HITS = c("MYC;BCL2", NA_character_)
  )
  t = build_sv_table(tsv)
  expect_equal(nrow(t), 2L)
  expect_equal(t$chrom_a, c("chr1", "chr2"))   # prefix normalised
  expect_equal(t$svclass, c("DEL", "translocation"))
  expect_equal(t$gene_a[1], "MYC;BCL2")
  # Coordinate matching works on this path too, because it has both loci.
  expect_equal(sv_panel_hits(t, coord_panel("NEAR", "chr7", 6000, 6100))[2],
               "NEAR (B, direct)")
})

# ---- The display columns ------------------------------------------------
#
# Nothing else in the suite pins the SV table's column set, so a rename anywhere along
# the chain that feeds the report fails silently. These do.

SV_OUT_COLS = c("id", "svclass", "svtype", "chrom_a", "pos_a", "gene_a",
                "chrom_b", "pos_b", "gene_b", "sv_len", "vaf",
                "consequence", "impact", "support", "svtype_raw", "filter", "wl_rescue",
                "orient_a", "orient_b")

test_that("the column contract is the one SV_TABLE_COLS declares", {
  expect_equal(SV_TABLE_COLS, SV_OUT_COLS)
})

test_that("Severus read support is FORMAT/DV and svtype_raw equals svtype", {
  v = write_severus_vcf(paste("chr1", 100, "d1", "N", "<DEL>", "60.0", "PASS",
                              "SVTYPE=DEL;END=900;SVLEN=800", "GT:VAF:DR:DV", "0/1:0.4:6:4",
                              sep = "\t"))
  on.exit(unlink(v))
  r = parse_severus_somatic_records(v)
  expect_equal(r$support, 4L)
  expect_equal(r$vaf, 0.4)
  expect_equal(r$svtype_raw, "DEL")
  expect_equal(attr(r, "n_records"), 1L)
})

# One record with a FILTER and INFO of our choosing, read support in FORMAT/DV
frec = function(id, filter, info, chrom = "chr1", pos = 100, alt = "<DEL>", dv = 1) {
  paste(chrom, pos, id, "N", alt, "60.0", filter, info, "GT:VAF:DR:DV",
        paste0("0/1:0.1:9:", dv), sep = "\t")
}

test_that("WL_RESCUE and FILTER reach the table; a rescued mate pair stays one row", {
  v = write_severus_vcf(c(
    frec("d1", "PASS", "SVTYPE=DEL;END=900;SVLEN=800"),
    frec("d2", "PASS", "SVTYPE=DEL;END=1900;SVLEN=800;INSIDE_WHITELIST=TRUE;WL_RESCUE=WHITELIST",
         pos = 1100),
    frec("d3", "FAIL_MAP_CONS", "SVTYPE=DEL;END=2900;SVLEN=800;INSIDE_WHITELIST=TRUE;WL_RESCUE=WHITELIST",
         pos = 2100, dv = 2),
    frec("severus_BND1_1", "PASS", "SVTYPE=BND;MATE_ID=severus_BND1_2;WL_RESCUE=RECIPROCAL",
         alt = "N[chr2:5000["),
    frec("severus_BND1_2", "PASS", "SVTYPE=BND;MATE_ID=severus_BND1_1;WL_RESCUE=RECIPROCAL",
         chrom = "chr2", pos = 5000, alt = "]chr1:100]N")))
  on.exit(unlink(v))
  r = parse_severus_somatic_records(v)
  setkey(r, id)
  expect_equal(nrow(r), 4L)
  expect_equal(r["d1"]$wl_rescue, NA_character_)
  expect_equal(r["d2"]$wl_rescue, "WHITELIST")
  expect_equal(r["d3"]$filter, "FAIL_MAP_CONS")
  expect_equal(r["d3"]$support, 2L)
  expect_equal(r["severus_BND1_1"]$wl_rescue, "RECIPROCAL")
  expect_equal(sv_is_rescued(r), c(FALSE, TRUE, TRUE, TRUE))
  t = build_sv_table_from_vep(r, NULL)
  expect_equal(t$filter, r$filter)
  expect_equal(t$wl_rescue, r$wl_rescue)
  # A table without the column is all non-rescued, not an error
  expect_equal(sv_is_rescued(data.table(id = c("a", "b"))), c(FALSE, FALSE))
  expect_equal(sv_is_rescued(NULL), logical(0))
})

test_that("a non-PASS record is dropped unless rescued, mate pairs as one", {
  v = write_severus_vcf(c(
    frec("ok", "PASS", "SVTYPE=DEL;END=900;SVLEN=800"),
    frec("dot", ".", "SVTYPE=DEL;END=1900;SVLEN=800", pos = 1100),
    frec("bad", "FAIL_LOWSUPP", "SVTYPE=DEL;END=2900;SVLEN=800", pos = 2100),
    frec("kept", "FAIL_VNTR", "SVTYPE=DEL;END=3900;SVLEN=800;WL_RESCUE=WHITELIST", pos = 3100),
    # One failed mate fails the pair
    frec("severus_BND1_1", "PASS", "SVTYPE=BND;MATE_ID=severus_BND1_2", alt = "N[chr2:5000["),
    frec("severus_BND1_2", "FAIL_MAP_CONS", "SVTYPE=BND;MATE_ID=severus_BND1_1",
         chrom = "chr2", pos = 5000, alt = "]chr1:100]N")))
  on.exit(unlink(v))
  r = parse_severus_somatic_records(v)
  expect_setequal(r$id, c("ok", "dot", "kept"))
  expect_equal(attr(r, "n_failed"), 3L)
  expect_equal(attr(r, "n_records"), 6L)
  expect_equal(r[id == "kept"]$filter, "FAIL_VNTR")
  # Nothing left: an empty table that still says how many records were dropped
  v2 = write_severus_vcf(frec("bad", "FAIL_LOWSUPP", "SVTYPE=DEL;END=2900;SVLEN=800"))
  on.exit(unlink(v2), add = TRUE)
  r2 = parse_severus_somatic_records(v2)
  expect_equal(nrow(r2), 0L)
  expect_equal(attr(r2, "n_failed"), 1L)
})

test_that("a whitelist-rescued SV that failed a filter still gets its VEP genes", {
  sv = write_severus_vcf(c(
    frec("ok",   "PASS",      "SVTYPE=DEL;END=900;SVLEN=800"),
    frec("kept", "FAIL_VNTR", "SVTYPE=DEL;END=3900;SVLEN=800;WL_RESCUE=WHITELIST", pos = 3100)))
  vep = write_vep_sv_vcf(c(
    vep_rec("chr1", 100L,  "ok",   "<DEL>", "deletion|feature_truncation|HIGH|GENEOK|E1"),
    vep_rec("chr1", 3100L, "kept", "<DEL>", "deletion|feature_truncation|HIGH|GENEKEPT|E2",
            filter = "FAIL_VNTR"),
    # A failed record the SV table did not keep has nothing to join to
    vep_rec("chr1", 5100L, "gone", "<DEL>", "deletion|feature_truncation|HIGH|GENEGONE|E3",
            filter = "FAIL_LOWSUPP")))
  on.exit(unlink(c(sv, vep)))

  t = build_sv_table_from_vep(sv, vep)
  setkey(t, id)
  expect_equal(t["ok"]$gene_a, "GENEOK")
  expect_equal(t["kept"]$gene_a, "GENEKEPT")
  expect_false("GENEGONE" %in% c(t$gene_a, t$gene_b))
  expect_equal(attr(t, "n_annotated"), 2L)
})

test_that("both SV table builders return exactly the shared column contract", {
  sv = write_severus_vcf(mate_pair())
  on.exit(unlink(sv))
  expect_equal(names(build_sv_table_from_vep(sv, NULL)), SV_OUT_COLS)

  tsv = data.table(
    ID = "SV1", SVTYPE = "DEL", DETAILED_TYPE = "DEL",
    START_CHROM = "chr1", START_POS = 1000L, END_CHROM = "chr1", END_POS = 5000L,
    SV_LEN = 4000L, VAF = 0.4, NHL_GENE_HITS = "MYC"
  )
  expect_equal(names(build_sv_table(tsv)), SV_OUT_COLS)

  # Everything sv_display_columns() and svGenesLabel() read is in that contract
  expect_true(all(c("svclass", "chrom_a", "pos_a", "chrom_b", "pos_b", "sv_len",
                    "gene_a", "gene_b") %in% SV_OUT_COLS))
})

# One row per svclass, in the order the display rules branch on them.
display_rows = function() data.table(
  svclass = c("DEL", "DUP", "INS", "translocation", "intra-chr breakend",
              "single breakend"),
  svtype  = c("DEL", "DUP", "INS", "BND", "BND", "sBND"),
  chrom_a = c("chr13", "chr9", "chr2", "chr1", "chr17", "chr5"),
  pos_a   = c(48303151L, 21700000L, 60780110L, 1234567L, 7120400L, 12345678L),
  chrom_b = c("chr13", "chr9", "chr2", "chr8", "chr17", NA_character_),
  pos_b   = c(48915700L, 21995300L, 60780110L, 128000000L, 9880100L, NA_integer_),
  sv_len  = c(612549L, 295300L, 1200L, NA_integer_, NA_integer_, NA_integer_),
  gene_a  = c("RB1,GPC5", "CDKN2A", "BCL11A", "BCL2", "TP53", NA_character_),
  gene_b  = c("GPC5,PTEN", NA_character_, NA_character_, "MYC", NA_character_,
              NA_character_)
)

test_that("locus reads as a span for a contiguous type and as joined loci for a breakend", {
  d = sv_display_columns(display_rows(), paste0("chr", c(1:22, "X", "Y")))

  expect_equal(d$locus, c(
    "chr13:48,303,151–48,915,700",        # DEL: one span
    "chr9:21,700,000–21,995,300",         # DUP: one span
    "chr2:60,780,110",                    # INS: END == POS, so a single point
    "chr1:1,234,567 → chr8:128,000,000",  # translocation
    "chr17:7,120,400 ↔ chr17:9,880,100",  # intra-chr: same contig, still a junction
    "chr5:12,345,678 (unpaired)"          # single breakend: no partner locus
  ))
  # Positions are not padded to a common width, which vectorised format() would do.
  expect_false(any(grepl("  ", d$locus)))
})

test_that("size is the length of a span and blank for every junction class", {
  d = sv_display_columns(display_rows())
  expect_equal(d$size[1:3], c("612.5 kb", "295.3 kb", "1.2 kb"))
  # The whole point of branching on svclass rather than on chrom_b == chrom_a: an
  # intra-chr breakend is on one contig but bounds no interval, so it has no size.
  expect_equal(d$size[4:6], c("", "", ""))
  expect_true(all(is.na(d$size_bp[4:6])))
})

test_that("size_bp falls back to the span when SVLEN is absent", {
  rows = display_rows()[1]
  rows[, sv_len := NA_integer_]
  expect_equal(sv_display_columns(rows)$size_bp, 48915700 - 48303151)
})

# --- sv_gene_roles: the SV table's `role` column -------------------------------------------------

test_that("sv_gene_roles lists the breakend genes with a role, A side then B, once each", {
  roles = data.table(gene = c("MYC", "RB1", "BCL2", "PTEN"),
                     role = c("oncogene", "tsg", "both", "tsg"))
  d = display_rows()
  r = sv_gene_roles(d$gene_a, d$gene_b, roles)
  # span (DEL): both edges merged, order of appearance, GPC5 (no role) left out, codes as labels
  expect_equal(r[1], "RB1: TSG · PTEN: TSG")
  # junction (translocation): A side then B; `genes` is what labels the sides
  expect_equal(r[4], "BCL2: oncogene/TSG · MYC: oncogene")
  # no gene with a role; no gene at all
  expect_equal(r[c(2, 3, 5, 6)], c("", "", "", ""))
  # ";"-joined (gene-annotated TSV fallback), whitespace, a gene on both sides and in two cases
  expect_equal(sv_gene_roles("MYC; PVT1;myc", "MYC", roles), "MYC: oncogene")
  # printed as written, matched case-insensitively
  expect_equal(sv_gene_roles("Rb1", NA_character_, roles), "Rb1: TSG")
  expect_equal(sv_gene_roles(c(NA, ""), c(NA, "PVT1"), roles), c("", ""))
})

test_that("sv_gene_roles is empty-safe", {
  roles = data.table(gene = "MYC", role = "oncogene")
  expect_equal(sv_gene_roles(character(0), character(0), roles), character(0))
  expect_equal(sv_gene_roles("MYC", NA, data.table(gene = character(), role = character())), "")
  expect_equal(sv_gene_roles("MYC", NA, NULL), "")
  # the shape the template passes when no list carries roles
  expect_equal(sv_gene_roles("MYC", "TP53", table_gene_roles(list())), "")
})

test_that("locus_sort orders by chromosome then position, unlike the display string", {
  d = sv_display_columns(display_rows(), paste0("chr", c(1:22, "X", "Y")))
  # chr2 before chr13 — the lexical trap this key exists for.
  expect_lt(d$locus_sort[3], d$locus_sort[1])
  expect_lt(d$locus_sort[4], d$locus_sort[3])   # chr1 first
  # A contig outside the plotted set sorts last rather than erroring.
  odd = display_rows()[1]
  odd[, chrom_a := "chrUn_KI270442v1"]
  expect_gt(sv_display_columns(odd, "chr13")$locus_sort, d$locus_sort[1])
})

test_that("an SV table of nothing but junctions still builds its columns", {
  # fmt_bp() is built on ifelse(), which types its result after the *test*, so an all-NA
  # size_bp comes back logical. A BND-only sample is entirely plausible, and this used to
  # take the whole section down with a fifelse() type mismatch.
  d = sv_display_columns(display_rows()[4:6])
  expect_type(d$size, "character")
  expect_equal(d$size, c("", "", ""))
  expect_equal(d$locus[1], "chr1:1,234,567 → chr8:128,000,000")
})

test_that("sv_display_columns is empty-safe and rejects a frame missing its inputs", {
  expect_equal(nrow(sv_display_columns(NULL)), 0L)
  expect_equal(nrow(sv_display_columns(data.table())), 0L)
  expect_error(sv_display_columns(data.table(svclass = "DEL")), "missing")
})

# ---- The one copy of the SV palette that lives in another language --------

test_that("--circos-sv-* in report.scss mirrors SV_COLOURS", {
  # SV_COLOURS is what severus_circos_tracks() stamps onto every row, i.e. what the ring is
  # actually drawn with; the HTML legend in _circos.qmd takes its swatches from these CSS
  # vars. The two drifted once already and shipped in every report -- the legend said DEL was
  # a muted #2f6db3 while the ring drew navy #020272, and DUP was green in the legend and red
  # on the plot. A wrong colour here renders perfectly, so only a test catches it.
  scss = readLines(file.path(dirname(dirname(getwd())), "assets/styles/report.scss"),
                   warn = FALSE)

  declared = function(name) {
    pat = paste0("--circos-sv-", name, ":[[:space:]]*#[0-9A-Fa-f]{6}")
    m   = regmatches(scss, regexpr(pat, scss))
    expect_length(m, 1)
    tolower(sub(".*#", "#", m))
  }

  for (nm in names(SV_COLOURS))
    expect_equal(declared(tolower(nm)), tolower(unname(SV_COLOURS[[nm]])), info = nm)
})
