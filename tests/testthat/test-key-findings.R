# Key findings and biomarkers (R/key_findings.R): evidence rules, tiers, panel tagging,
# SV aggregation, the PAR demotion and the biomarker block over absent sections.

kf_fixture = function(f) file.path(repo_root, "tests", "fixtures", "overview", f)

# Two panels as they reach the setup chunk: through the execute_params YAML round trip
kf_panels = function() {
  ps = list(a = load_gene_panel(kf_fixture("panel_a.hg38.tsv"), "hg38"),
            b = load_gene_panel(kf_fixture("panel_b.hg38.tsv"), "hg38"))
  yaml::yaml.load(yaml::as.yaml(ps))
}

kf_vt = function(...) {
  d = data.table(...)
  defaults = list(chrom = "chr17", pos = 7675000L, ref = "C", alt = "T",
                  consequence = "missense_variant", impact = "MODERATE",
                  hgvsp = NA_character_, vaf = 0.4, dp = 30L)
  for (k in names(defaults)) if (!k %in% names(d)) d[, (k) := defaults[[k]]]
  d
}

kf_sv = function(...) {
  d = data.table(...)
  defaults = list(caller = "severus", svtype = "BND", gene_a = NA_character_,
                  gene_b = NA_character_, sv_len = NA_integer_, vaf = 0.3,
                  consequence = NA_character_, impact = NA_character_)
  for (k in names(defaults)) if (!k %in% names(d)) d[, (k) := defaults[[k]]]
  if (!"id" %in% names(d)) d[, id := paste0("sv", seq_len(.N))]
  d
}

kf_run = function(vt = NULL, sd = list(), panels = kf_panels(), ref = "hg38") {
  build_overview(vt, sd, panels, list(purity = NA, ploidy = NA), list(tmb = NA),
                 list(), list(reference = ref, outputs = list(mode = "matched")))$findings
}

# ---- small-variant evidence rules, one at a time ------------------------------------------

test_that("ClinVar pathogenic alone makes a tier-1 finding; Conflicting never does", {
  f = kf_run(kf_vt(symbol = "TP53", impact = "MODIFIER", consequence = "intron_variant",
                   clinvar = "Pathogenic"))
  expect_equal(nrow(f), 1L)
  expect_equal(f$tier, 1L)
  expect_match(f$evidence, "ClinVar: Pathogenic")
  expect_equal(f$panels, "a")

  f = kf_run(kf_vt(symbol = "TP53", impact = "MODIFIER", consequence = "intron_variant",
                   clinvar = "Conflicting_classifications_of_pathogenicity"))
  expect_equal(nrow(f), 0L)
  f = kf_run(kf_vt(symbol = "TP53", impact = "MODIFIER", clinvar = "likely_pathogenic"))
  expect_equal(f$tier, 1L)
})

test_that("ClinVar is credited to the gene carrying the coding/splice consequence only", {
  # B DLBCL7: ATM p.Arg23Ter is ClinVar pathogenic; VEP also lists the Y_RNA downstream of it
  vt = kf_vt(symbol = c("ATM", "Y_RNA"), chrom = "chr11", pos = 108227000L,
             impact = c("HIGH", "MODIFIER"),
             consequence = c("stop_gained", "downstream_gene_variant"),
             clinvar = "Pathogenic")
  f = kf_run(vt)
  expect_equal(f$gene, "ATM")
  expect_match(f$evidence, "ClinVar: Pathogenic")
  # A variant no gene row of which is coding keeps ClinVar on every row (cannot single one out)
  vt = kf_vt(symbol = c("TP53", "WRAP53"), impact = "MODIFIER",
             consequence = c("intron_variant", "upstream_gene_variant"), clinvar = "Pathogenic")
  expect_setequal(kf_run(vt)$gene, c("TP53", "WRAP53"))
  # Different variants do not lend each other a coding row
  vt = kf_vt(symbol = c("TP53", "WRAP53"), pos = c(7675000L, 7675100L), impact = c("MODERATE", "MODIFIER"),
             consequence = c("missense_variant", "intron_variant"), clinvar = "Pathogenic")
  expect_setequal(kf_run(vt)$gene, c("TP53", "WRAP53"))
  # A splice-region row counts as in the gene
  vt = kf_vt(symbol = c("TP53", "WRAP53"), impact = c("LOW", "MODIFIER"),
             consequence = c("splice_region_variant&intron_variant", "upstream_gene_variant"),
             clinvar = "Likely_pathogenic")
  expect_equal(kf_run(vt)$gene, "TP53")
})

test_that("HIGH impact alone is tier 1, and shortens the HGVSp", {
  f = kf_run(kf_vt(symbol = "TP53", impact = "HIGH", consequence = "frameshift_variant",
                   hgvsp = "ENSP00000269305.4:p.Pro72fs"))
  expect_equal(f$tier, 1L)
  expect_equal(f$alteration, "p.Pro72fs")
  expect_match(f$evidence, "HIGH impact (frameshift)", fixed = TRUE)
})

test_that("MODERATE needs AlphaMissense likely pathogenic (case-insensitive), at tier 2", {
  f = kf_run(kf_vt(symbol = "TP53", am_class = "Likely_Pathogenic", am_score = 0.98))
  expect_equal(f$tier, 2L)
  expect_match(f$evidence, "AlphaMissense likely pathogenic (0.98)", fixed = TRUE)
  expect_equal(nrow(kf_run(kf_vt(symbol = "TP53", am_class = "likely_benign"))), 0L)
  # No call at all: no finding
  expect_equal(nrow(kf_run(kf_vt(symbol = "TP53"))), 0L)
})

test_that("without an AlphaMissense call, EVE or SIFT+PolyPhen together stand in", {
  f = kf_run(kf_vt(symbol = "TP53", am_class = NA_character_, eve_class = "Pathogenic"))
  expect_equal(nrow(f), 1L)
  expect_match(f$evidence, "EVE pathogenic")
  f = kf_run(kf_vt(symbol = "TP53", sift = "deleterious", polyphen = "probably_damaging"))
  expect_equal(nrow(f), 1L)
  expect_match(f$evidence, "SIFT deleterious + PolyPhen probably damaging", fixed = TRUE)
  # One of the two is not enough
  expect_equal(nrow(kf_run(kf_vt(symbol = "TP53", sift = "deleterious",
                                 polyphen = "possibly_damaging"))), 0L)
  # An AlphaMissense benign call is not overridden by SIFT/PolyPhen
  expect_equal(nrow(kf_run(kf_vt(symbol = "TP53", am_class = "likely_benign", sift = "deleterious",
                                 polyphen = "probably_damaging"))), 0L)
})

test_that("missing optional columns and a NULL table are harmless", {
  expect_equal(nrow(kf_run(NULL)), 0L)
  vt = data.table(symbol = c("TP53", "MYC"), impact = c("HIGH", "LOW"))
  f = kf_run(vt)
  expect_equal(f$gene, "TP53")
  expect_true(is.na(f$vaf))
  expect_equal(nrow(kf_run(data.table(symbol = character(), impact = character()))), 0L)
})

# ---- tiers and roles ------------------------------------------------------------------------

test_that("kf_tier applies role refinements", {
  sv = "small variant"
  expect_equal(kf_tier(sv, "lof", "tsg"), 1L)
  expect_equal(kf_tier(sv, "lof", "oncogene"), 2L)            # LoF in an oncogene
  expect_equal(kf_tier(sv, "clinvar+lof", "oncogene"), 1L)    # ClinVar outranks it
  expect_equal(kf_tier(sv, "missense", "oncogene"), 2L)
  expect_equal(kf_tier(sv, "missense+biallelic", "tsg"), 1L)  # second hit in a TSG
  expect_equal(kf_tier(sv, "missense+biallelic", ""), 1L)     # no role: a second hit too
  expect_equal(kf_tier(sv, "missense+biallelic", "oncogene"), 2L)  # not in an oncogene
  expect_equal(kf_tier(sv, "lof", "both"), 1L)
  expect_true(is.na(kf_tier(sv, "", "")))
  expect_equal(kf_tier("CNA", "amplification", "oncogene"), 1L)
  expect_true(is.na(kf_tier("CNA", "amplification", "tsg")))  # amplified TSG: not listed
  expect_equal(kf_tier("CNA", "homdel", "tsg"), 1L)
  expect_equal(kf_tier("CNA", "homdel", "oncogene"), 2L)
  expect_equal(kf_tier("CNA", "homdel+par", "tsg"), 3L)
  expect_equal(kf_tier("SV", "direct", "tsg"), 1L)
  expect_equal(kf_tier("SV", "direct", "oncogene"), 1L)
  expect_equal(kf_tier("SV", "padfoot+padfoot_low", ""), 1L)
  expect_equal(kf_tier("SV", "direct+padfoot_low", ""), 2L)
  expect_equal(kf_tier("SV", "direct+unannotated", ""), 2L)
  expect_equal(kf_tier("SV", "direct+unannotated+biallelic", "tsg"), 1L)
  expect_equal(kf_tier("SV", "direct+padfoot_low+biallelic", "oncogene"), 2L)
  expect_equal(kf_tier("SV", "direct+intronic+biallelic", "tsg"), 3L)
  expect_equal(kf_tier("SV", "direct+intronic", ""), 3L)
  expect_equal(kf_tier("SV", "direct+recombining", ""), 3L)
  expect_equal(kf_tier("SV", "proximity", ""), 3L)
  # Vectorised, NA role reads as no role
  expect_equal(kf_tier(c(sv, "SV"), c("lof", "proximity"), c(NA, NA)), c(1L, 3L))
  expect_equal(kf_tier_note(sv, "lof", "oncogene"), "loss-of-function in an oncogene")
})

test_that("a truncating variant in a panel oncogene is listed at tier 2 with the reason", {
  f = kf_run(kf_vt(symbol = "MYC", impact = "HIGH", consequence = "stop_gained"))
  expect_equal(f$tier, 2L)
  expect_equal(f$role, "oncogene")
  expect_match(f$evidence, "loss-of-function in an oncogene")
})

test_that("LOH + a listed small variant reads possible biallelic, and lifts a TSG", {
  cna = list(genes = data.table(panel = "a", gene = "TP53", chrom = "chr17", start = 7661779L,
                                end = 7687538L, min_cn = 1, max_cn = 1, min_minor = 0,
                                n_segments = 1L, call = "loss", partial = FALSE, loh = TRUE,
                                source = "wakhan", role = "tsg", expected = 2))
  f = kf_run(kf_vt(symbol = "TP53", am_class = "likely_pathogenic"), sd = list(cna = cna))
  expect_equal(nrow(f), 1L)                 # LOH alone is not a row
  expect_equal(f$tier, 1L)
  expect_match(f$evidence, "possible biallelic (LOH)", fixed = TRUE)
  expect_true(endsWith(f$alteration, " + LOH"))
  expect_true(f$loh)
})

test_that("a male's PAR LOH does not lift a small variant; outside a PAR it still does", {
  tsv = tempfile(fileext = ".tsv"); on.exit(unlink(tsv))
  writeLines(c("# reference: hg38", "gene\tchrom\tstart\tend\trole",
               "P2RY8\tchrX\t1462572\t1537107\ttsg", "TP53\tchr17\t7661779\t7687538\ttsg"), tsv)
  panels = yaml::yaml.load(yaml::as.yaml(list(a = load_gene_panel(tsv, "hg38"))))
  # Wakhan segments with no minor allele over P2RY8 (PAR1) and TP53
  segs = data.table(chrom = c("chrX", "chr17"), start = c(1e6, 7e6), end = c(2e6, 8e6),
                    cn_a = 1, cn_b = 0, total = 1, minor = 0, conf = 0.9)
  vt = rbind(kf_vt(symbol = "P2RY8", chrom = "chrX", pos = 1500000L, am_class = "likely_pathogenic"),
             kf_vt(symbol = "TP53", am_class = "likely_pathogenic"))
  run = function(sex) {
    genes = cna_gene_calls(segs, panels, 2, sex, "wakhan", reference = "hg38")$genes
    kf_run(vt, sd = list(cna = list(genes = genes)), panels = panels)[type == "small variant"]
  }
  m = run("male"); setkey(m, gene)
  expect_equal(m["P2RY8"]$tier, 2L)
  expect_false(grepl("biallelic|LOH", m["P2RY8"]$evidence))
  expect_false(m["P2RY8"]$loh)
  expect_equal(m["TP53"]$tier, 1L); expect_match(m["TP53"]$evidence, "possible biallelic (LOH)", fixed = TRUE)
  # A female's PAR carries two X copies and no Y: LOH there still counts, as before
  f = run("female"); setkey(f, gene)
  expect_equal(f["P2RY8"]$tier, 1L); expect_true(f["P2RY8"]$loh)
})

# ---- copy number ----------------------------------------------------------------------------

kf_cna = function(gene, chrom, start, end, call, panel = "a", role = NA_character_) {
  list(genes = data.table(panel = panel, gene = gene, chrom = chrom, start = start, end = end,
                          min_cn = if (call == "amplification") 12 else 0,
                          max_cn = if (call == "amplification") 12 else 0, min_minor = 0,
                          n_segments = 1L, call = call, partial = FALSE, loh = FALSE,
                          source = "wakhan", role = role, expected = 2))
}

test_that("a homozygous deletion in a pseudoautosomal region is demoted, on both references", {
  f = kf_run(sd = list(cna = kf_cna("CRLF2", "chrX", 1190490L, 1212723L, "homozygous deletion")))
  expect_equal(f$tier, 3L)
  expect_match(f$evidence, "pseudoautosomal region")
  f = kf_run(sd = list(cna = kf_cna("CRLF2", "chrX", 1000000L, 1020000L, "homozygous deletion")),
             ref = "t2t")
  expect_equal(f$tier, 3L)
  # T2T PAR1 ends at 2,394,410: a gene at 2.5 Mb is outside it there but inside on hg38
  expect_false(in_par_region("chrX", 2500000, 2510000, "t2t"))
  expect_true(in_par_region("chrX", 2500000, 2510000, "hg38"))
  expect_true(in_par_region("chrX", 154000000, 154000100, "t2t"))
  expect_true(in_par_region("X", 155800000, 155800100, "hg38"))
  expect_false(in_par_region("chr1", 1000, 2000, "hg38"))
  # Vectorised: each interval against its own contig's PARs (chr1 at PAR1's coordinates is not PAR)
  expect_equal(in_par_region(c("chrX", "chr1", "chrY", "chr2"), 1e6, 1.1e6, "hg38"), c(TRUE, FALSE, TRUE, FALSE))
  f = kf_run(sd = list(cna = kf_cna("CDKN2A", "chr9", 21967752L, 21995301L,
                                    "homozygous deletion", panel = "b")))
  expect_equal(f$tier, 1L)
  expect_equal(f$alteration, "homozygous deletion (CN 0)")
})

test_that("an amplified TSG is not listed; an amplified oncogene is tier 1", {
  expect_equal(nrow(kf_run(sd = list(cna = kf_cna("TP53", "chr17", 7661779L, 7687538L,
                                                  "amplification")))), 0L)
  f = kf_run(sd = list(cna = kf_cna("MYC", "chr8", 127735434L, 127742951L, "amplification")))
  expect_equal(f$tier, 1L)
  expect_match(f$alteration, "amplification \\(CN 12\\)")
})

test_that("a short or low-confidence Wakhan segment makes an amplification or deletion tier 3 (#39)", {
  support = function(cna, bp, conf, source = "wakhan") {
    cna$genes[, `:=`(call_seg_bp = bp, call_conf = conf, source = source)]
    cna
  }
  myc = kf_cna("MYC", "chr8", 127735434L, 127742951L, "amplification")
  # 5.6 kb at confidence 0.43: short, so tier 3 although the confidence passes
  f = kf_run(sd = list(cna = support(myc, 5577, 0.43)))
  expect_equal(f$tier, 3L)
  expect_match(f$evidence, "5.6 kb", fixed = TRUE)
  f = kf_run(sd = list(cna = support(myc, 2e6, 0.2)))
  expect_equal(f$tier, 3L)
  expect_match(f$evidence, "confidence 0.2", fixed = TRUE)
  expect_equal(kf_run(sd = list(cna = support(myc, 2e6, 0.9)))$tier, 1L)
  # At exactly the minimums the call stands
  expect_equal(kf_run(sd = list(cna = support(myc, CNA_KF_MIN_SEGMENT_BP, CNA_KF_MIN_CONFIDENCE)))$tier, 1L)
  # ASCAT has no confidence: a long ASCAT segment passes
  f = kf_run(sd = list(cna = support(myc, 2e6, NA_real_, "ascat")))
  expect_equal(f$tier, 1L)
  expect_false(grepl("confidence", f$evidence))
  # Without the columns at all (an older caller of kf_cna_rows) nothing moves
  expect_equal(kf_run(sd = list(cna = myc))$tier, 1L)
  # An oncogene deletion on a short segment is tier 3, without the oncogene note
  hd = kf_cna("CDKN2A", "chr9", 21967752L, 21995301L, "homozygous deletion")
  f = kf_run(sd = list(cna = support(hd, 30000, 0.9)))
  expect_equal(f$tier, 3L)
  expect_equal(kf_tier("CNA", "homdel+weak", "oncogene"), 3L)
  expect_equal(kf_tier_note("CNA", "homdel+weak", "oncogene"), "")
})

# ---- panel tagging and scopes ---------------------------------------------------------------

test_that("findings are tagged with every panel holding the gene, per_panel_n counts them", {
  sv = kf_sv(svclass = "translocation", chrom_a = "chr22", pos_a = 29280000L,
             chrom_b = "chr12", pos_b = 50800000L)
  o = build_overview(NULL, list(sv = list(table = sv)), kf_panels(), NULL, NULL, list(),
                     list(reference = "hg38"))
  f = o$findings
  # A translocation joining two listed genes is one row; without Padfoot, ordered by chromosome
  expect_equal(nrow(f), 1L)
  expect_equal(f$gene, "ATF1–EWSR1")
  expect_equal(f$genes, "ATF1,EWSR1")
  expect_equal(f$panels, "a,b")
  expect_equal(f$tier, 1L)
  expect_equal(o$per_panel_n, c(a = 1L, b = 1L))
  expect_match(f$alteration, "translocation chr12–chr22")
  expect_false(grepl("partner", f$alteration))
  expect_match(f$evidence, "breakpoints in ATF1 and EWSR1")
})

test_that("the joined row follows Padfoot's gene order, and every other row has genes == gene", {
  sv = kf_sv(svclass = "translocation", chrom_a = "chr22", pos_a = 29280000L,
             chrom_b = "chr12", pos_b = 50800000L, padfoot_impact = "HIGH_ONCO",
             padfoot_genes = "EWSR1 (intron7), ATF1 (intron3)")
  vt = kf_vt(symbol = "TP53", impact = "HIGH", consequence = "stop_gained")
  f = kf_run(vt, sd = list(sv = list(table = sv)))
  expect_setequal(f$gene, c("EWSR1–ATF1", "TP53"))
  expect_equal(f[type == "SV", genes], "EWSR1,ATF1")
  expect_match(f[type == "SV", evidence], "Padfoot HIGH_ONCO: EWSR1 (intron7), ATF1 (intron3)", fixed = TRUE)
  expect_equal(f[type == "small variant", genes], "TP53")
})

test_that("applies_to scopes: an SV-only gene gives no small-variant panel finding and vice versa", {
  # IGH is sv-scoped: a HIGH variant there is not a panel finding (only a non-panel row)
  f = kf_run(kf_vt(symbol = "IGH", impact = "HIGH", consequence = "stop_gained"))
  expect_equal(nrow(f), 1L)
  expect_equal(f$panels, "")
  expect_false(f$in_panel)
  # NOTCH1 is snv-scoped: a breakpoint inside it is not an SV finding
  sv = kf_sv(svclass = "translocation", chrom_a = "chr9", pos_a = 136500000L,
             chrom_b = "chr1", pos_b = 1000000L)
  expect_equal(nrow(kf_run(sd = list(sv = list(table = sv)))), 0L)
  # ...while an IGH breakpoint is
  sv = kf_sv(svclass = "translocation", chrom_a = "chr14", pos_a = 106000000L,
             chrom_b = "chr8", pos_b = 1000000L)
  f = kf_run(sd = list(sv = list(table = sv)))
  expect_equal(f$gene, "IGH")
  expect_equal(f$tier, 1L)
})

test_that("non-panel small variants: only ClinVar/HIGH, capped strongest first", {
  vt = kf_vt(symbol = c("GENE1", "GENE2", "GENE3", "GENE4"),
             impact = c("HIGH", "HIGH", "MODERATE", "HIGH"),
             consequence = c("stop_gained", "stop_gained", "missense_variant", "stop_gained"),
             am_class = c(NA, NA, "likely_pathogenic", NA),
             clinvar = c(NA, "Pathogenic", NA, NA), vaf = c(0.1, 0.2, 0.9, 0.5))
  f = kf_run(vt)
  expect_setequal(f$gene, c("GENE1", "GENE2", "GENE4"))   # predicted missense: panel genes only
  out = kf_small_variant_rows(vt, list(), kf_gene_roles(list()), character(0), max_nonpanel = 2L)
  expect_equal(out$gene, c("GENE2", "GENE4"))              # ClinVar first, then by VAF
  expect_equal(attr(out, "n_nonpanel"), list(kept = 2L, total = 3L))
})

# ---- structural variants --------------------------------------------------------------------

test_that("two callers' calls of one event collapse into one row, listing both callers", {
  sv = kf_sv(id = c("sev_1", "sav_1"), caller = c("severus", "savana"),
             svclass = "translocation", chrom_a = c("chr22", "chr12"),
             pos_a = c(29280000L, 50800003L), chrom_b = c("chr12", "chr22"),
             pos_b = c(50800000L, 29280005L))
  f = kf_run(sd = list(sv = list(table = sv)))
  expect_equal(nrow(f), 1L)
  expect_match(f$alteration, "(SAVANA, Severus)", fixed = TRUE)
  expect_equal(f$source_id, "sev_1,sav_1")
  expect_false(grepl("events", f$evidence))      # one event, however many callers
})

test_that("a Severus intra-chr breakend matching a SAVANA DEL is one deletion row", {
  # CCS15-PB's CDKN2A: the same 2.9 Mb deletion, 1 bp apart, typed only by SAVANA
  sv = kf_sv(id = c("severus_BND1", "ID_1"), caller = c("severus", "savana"),
             svclass = c("intra-chr breakend", "DEL"), svtype = c("BND", "DEL"),
             chrom_a = "chr9", pos_a = c(21969562L, 21969562L),
             chrom_b = "chr9", pos_b = c(24835347L, 24835348L))
  f = kf_run(sd = list(sv = list(table = sv)))
  expect_equal(nrow(f), 1L)
  expect_equal(f$gene, "CDKN2A")
  expect_match(f$alteration, "^deletion chr9:21.97–24.84 Mb \\(SAVANA, Severus\\)$")
  ev = kf_sv_events(sv)
  expect_equal(ev$event, c(1L, 1L))
  expect_equal(ev$ev_class, c("DEL", "DEL"))
})

test_that("calls are separate events when a breakpoint is off, or when one caller made both", {
  base = list(chrom_a = "chr9", chrom_b = "chr9", svclass = "DEL", svtype = "DEL")
  far = do.call(kf_sv, c(base, list(caller = c("severus", "savana"),
                                    pos_a = c(21969562L, 21969562L),
                                    pos_b = c(24835347L, 24835347L + KF_SV_SAME_EVENT_BP + 1L))))
  expect_equal(kf_sv_events(far)$event, c(1L, 2L))
  same_caller = do.call(kf_sv, c(base, list(caller = "severus", pos_a = c(21969562L, 21969570L),
                                            pos_b = c(24835347L, 24835350L))))
  expect_equal(kf_sv_events(same_caller)$event, c(1L, 2L))
  # Two neighbouring 300 bp deletions 400 bp apart are not one event, even across callers
  small = do.call(kf_sv, c(base, list(caller = c("severus", "savana"),
                                      pos_a = c(1000000L, 1000400L), pos_b = c(1000300L, 1000700L))))
  expect_equal(kf_sv_events(small)$event, c(1L, 2L))
})

test_that("a 'near' row from a call matched to a strong event of that gene is dropped", {
  # SAVANA's focal DEL covers CDKN2A; Severus' matching untyped breakend has no breakpoint in
  # it and is only "near" CDKN2A (CCS15-PB's CDKN2B). The two are one event: no tier-3 row
  sv = kf_sv(id = c("sev", "sav"), caller = c("severus", "savana"),
             svclass = c("intra-chr breakend", "DEL"), svtype = c("BND", "DEL"),
             chrom_a = "chr9", pos_a = c(21900000L, 21900001L),
             chrom_b = "chr9", pos_b = c(22100000L, 22100002L))
  f = kf_run(sd = list(sv = list(table = sv)))
  expect_equal(nrow(f), 1L)
  expect_equal(f$tier, 1L)
  expect_match(f$evidence, "focal deletion")
  # ...and the row names both callers of the event, though only SAVANA's call hit it strongly
  expect_match(f$alteration, "(SAVANA, Severus)", fixed = TRUE)
  # Without the SAVANA call the Severus breakend is a tier-3 "near" row on its own
  f = kf_run(sd = list(sv = list(table = sv[1])))
  expect_equal(f$tier, 3L)
})

test_that("a translocation with one listed gene keeps a gene row naming its partner", {
  sv = kf_sv(svclass = "translocation", chrom_a = "chr22", pos_a = 29280000L,
             chrom_b = "chr2", pos_b = 5e6, padfoot_impact = "HIGH_ONCO",
             padfoot_genes = "EWSR1 (intron7), FOO (intron1)")
  f = kf_run(sd = list(sv = list(table = sv)))
  expect_equal(f$gene, "EWSR1")
  expect_equal(f$genes, "EWSR1")
  expect_match(f$alteration, "partner FOO")
})

test_that("rows of one gene are contiguous, groups ordered by their best tier", {
  vt = kf_vt(symbol = c("TP53", "MYC"), impact = c("MODERATE", "HIGH"),
             consequence = c("missense_variant", "stop_gained"),
             am_class = c("likely_pathogenic", NA))
  f = kf_run(vt, sd = list(cna = kf_cna("TP53", "chr17", 7661779L, 7687538L,
                                        "homozygous deletion", role = "tsg")))
  # TP53: tier-1 deletion + tier-2 missense; MYC: tier-2 LoF in an oncogene
  expect_equal(f$gene, c("TP53", "TP53", "MYC"))
  expect_equal(f$tier, c(1L, 2L, 2L))
})

test_that("Padfoot HIGH naming a panel gene is tier 1 even off the panel coordinates", {
  sv = kf_sv(svclass = "translocation", chrom_a = "chr1", pos_a = 5e6, chrom_b = "chr2",
             pos_b = 5e6, padfoot_impact = "HIGH_ONCO",
             padfoot_genes = "EWSR1 (intron7), FOO (intron1)")
  f = kf_run(sd = list(sv = list(table = sv)))
  expect_setequal(f$gene, "EWSR1")
  expect_equal(f$tier, 1L)
  expect_match(f$evidence, "Padfoot HIGH_ONCO")
  expect_match(f$alteration, "partner FOO")
})

test_that("a gene inside a large event is not a finding; a focal deletion covering it is", {
  big = kf_sv(svclass = "INV", svtype = "INV", chrom_a = "chr8", pos_a = 100e6,
              chrom_b = "chr8", pos_b = 140e6)
  expect_equal(nrow(kf_run(sd = list(sv = list(table = big)))), 0L)
  focal = kf_sv(svclass = "DEL", svtype = "DEL", chrom_a = "chr8", pos_a = 127600000L,
                chrom_b = "chr8", pos_b = 127900000L, impact = "HIGH",
                consequence = "transcript_ablation")
  f = kf_run(sd = list(sv = list(table = focal)))
  expect_equal(f$tier, 1L)
  expect_match(f$evidence, "focal deletion")
  # A small intronic deletion annotated by VEP is tier 3; unannotated, tier 2
  intr = kf_sv(svclass = "DEL", svtype = "DEL", chrom_a = "chr17", pos_a = 7670000L,
               chrom_b = "chr17", pos_b = 7670100L, impact = "MODIFIER",
               consequence = "intron_variant")
  expect_equal(kf_run(sd = list(sv = list(table = intr)))$tier, 3L)
  intr[, `:=`(impact = NA_character_, consequence = NA_character_)]
  expect_equal(kf_run(sd = list(sv = list(table = intr)))$tier, 2L)
})

test_that("a symbol hit on a breakend is position-tested where a list gives coordinates", {
  # A1 CCS15-PB: VEP names CDKN2B on Severus' CDKN2A-CDKN2B-spanning breakend, but the
  # breakpoints are in CDKN2A; with SAVANA's DEL it is a focal deletion covering CDKN2B
  sym = list(name = "custom", path = "custom.tsv", reference = "", has_coords = FALSE,
             has_scopes = FALSE, genes = c("CDKN2A", "CDKN2B"))
  panels = c(kf_panels(), list(custom = sym))
  sv = kf_sv(id = c("severus_BND1", "ID_1"), caller = c("severus", "savana"),
             svclass = c("intra-chr breakend", "DEL"), svtype = c("BND", "DEL"),
             chrom_a = "chr9", pos_a = c(21969562L, 21969562L),
             chrom_b = "chr9", pos_b = c(24835347L, 24835348L),
             gene_a = c("CDKN2A,CDKN2B,MTAP", NA))
  b_iv = data.table(gene = "CDKN2B", chrom = "chr9", start = 22002903L, end = 22009305L)
  panels$b$chrom = c(unlist(panels$b$chrom), "chr9")
  panels$b$start = c(unlist(panels$b$start), b_iv$start)
  panels$b$end = c(unlist(panels$b$end), b_iv$end)
  panels$b$interval_gene = c(unlist(panels$b$interval_gene), "CDKN2B")
  panels$b$genes = c(unlist(panels$b$genes), "CDKN2B")
  panels$b$genes_sv = c(unlist(panels$b$genes_sv), "CDKN2B")
  f = kf_run(sd = list(sv = list(table = sv)), panels = panels)
  expect_match(f[gene == "CDKN2A"]$evidence, "breakpoint in CDKN2A")
  expect_match(f[gene == "CDKN2B"]$evidence, "^focal deletion \\(2.9 Mb\\) covers CDKN2B")
  # A gene no list places stays a symbol hit, as before (nothing to test it against)
  expect_match(kf_run(sd = list(sv = list(table = sv[1])),
                      panels = list(custom = modifyList(sym, list(genes = "MTAP"))))$evidence,
               "breakpoint in MTAP")
  # Without the SAVANA call the breakend is not typed: CDKN2B inside its span is not a finding
  f = kf_run(sd = list(sv = list(table = sv[1])), panels = panels)
  expect_false("CDKN2B" %in% f[tier <= 2]$gene)
})

test_that("a symbol hit on a focal DEL/DUP counts only when its span overlaps the gene", {
  # VEP names MYC on a 2 kb deletion ending 1 kb upstream of it (upstream_gene_variant)
  sym = list(name = "custom", path = "custom.tsv", reference = "", has_coords = FALSE,
             has_scopes = FALSE, genes = "MYC")
  panels = c(kf_panels(), list(custom = sym))
  up = kf_sv(caller = "savana", svclass = "DEL", svtype = "DEL",
             chrom_a = "chr8", pos_a = 127732434L, chrom_b = "chr8", pos_b = 127734434L,
             gene_a = "MYC")
  f = kf_run(sd = list(sv = list(table = up)), panels = panels)
  expect_false("MYC" %in% f[tier <= 2]$gene)
  expect_false(any(grepl("covers MYC", f$evidence)))
  # Extended past MYC's far end, the same deletion covers it
  into = copy(up)[, pos_b := 127744000L]
  f = kf_run(sd = list(sv = list(table = into)), panels = panels)
  expect_match(f[gene == "MYC" & tier <= 2]$evidence, "^focal deletion .* covers MYC")
})

test_that("proximity rows are tier 3, labelled with the distance, and capped per gene", {
  near = 127742951 + 50000   # 50 kb past MYC
  sv = kf_sv(svclass = c("translocation", "DEL", "DUP", "INS", "INV"),
             svtype = c("BND", "DEL", "DUP", "INS", "INV"),
             chrom_a = "chr8", pos_a = near + c(0, 1000, 2000, 3000, 4000),
             chrom_b = c("chr3", "chr8", "chr8", "chr8", "chr8"),
             pos_b = c(1e6, near + 1100, near + 2100, near + 3001, near + 4100))
  f = kf_run(sd = list(sv = list(table = sv)))
  expect_true(all(f$tier == 3L))
  expect_equal(nrow(f), KF_MAX_PROXIMITY_PER_GENE)
  expect_match(f$evidence[1], "near MYC, 50 kb away")
  expect_true(any(grepl("+2 more nearby SV groups not listed", f$evidence, fixed = TRUE)))
})

test_that("a locus-sized deletion inside IGH is V(D)J recombination, tier 3", {
  sv = kf_sv(svclass = "DEL", svtype = "DEL", chrom_a = "chr14", pos_a = 106000000L,
             chrom_b = "chr14", pos_b = 106200000L)
  f = kf_run(sd = list(sv = list(table = sv)))
  expect_equal(f$tier, 3L)
  expect_match(f$evidence, "physiological rearrangement")
})

# ---- biomarkers -----------------------------------------------------------------------------

test_that("every section absent or not run: biomarkers still built, findings empty", {
  sd = list(sv = NULL, cna = NULL, shatterseek = list(status = "not_run"),
            ecdna = list(status = "not_run"), signatures = NULL)
  o = build_overview(NULL, sd, list(), NULL, NULL, NULL, NULL)
  expect_equal(nrow(o$findings), 0L)
  b = o$biomarkers
  expect_setequal(names(b), c("purity", "wgd", "loh", "tmb", "small", "sv", "chromothripsis",
                              "ecdna", "signatures"))
  expect_true(all(vapply(b, function(x) x$status, "") == "not_run"))
  expect_true(all(vapply(b, function(x) x$value, "") == "not run"))
  expect_false(o$tumour_only)
})

test_that("purity names its source, shows the others and flags disagreement", {
  cna = list(source = "wakhan", purity = 0.57, ploidy = 2.1,
             purity_by_source = data.table(source = c("wakhan", "ascat", "savana"),
                                           purity = c(0.57, 1, 0.47), ploidy = c(2.1, 2, 2.2),
                                           used = c(TRUE, FALSE, FALSE)),
             genome = list(wgd = FALSE, loh_fraction = 0.12, wgd_source = "wakhan",
                           major2_fraction = 0.1, ascat_wgd = 1, ascat_loh = 0.2))
  b = build_biomarkers(list(cna = cna), NULL, NULL, list())
  expect_equal(b$purity$value, "0.57 / 2.10")
  expect_match(b$purity$detail, "^Wakhan")
  expect_match(b$purity$detail, "ASCAT 1.00 / 2.00")
  expect_equal(b$purity$status, "warn")
  expect_equal(b$wgd$value, "no")
  expect_match(b$wgd$detail, "ASCAT says yes")
  expect_equal(b$loh$value, "12.0%")
  # No CN section: ASCAT purity/ploidy, named
  b = build_biomarkers(list(), list(purity = 0.8, ploidy = 3.1), NULL, list())
  expect_equal(b$purity$value, "0.80 / 3.10")
  expect_equal(b$purity$detail, "ASCAT")
})

test_that("a whitelist-rescued SV is its own tier, with its read support, below tier 3", {
  sv = kf_sv(id = c("pass", "resc"), svclass = c("DEL", "translocation"),
             svtype = c("DEL", "BND"), chrom_a = c("chr8", "chr22"),
             pos_a = c(127600000L, 29280000L), chrom_b = c("chr8", "chr2"),
             pos_b = c(127900000L, 5e6), impact = c("HIGH", NA),
             consequence = c("transcript_ablation", NA), support = c(12L, 1L),
             filter = c("PASS", "FAIL_MAP_CONS"), wl_rescue = c(NA, "WHITELIST"))
  o = build_overview(NULL, list(sv = list(table = sv)), kf_panels(), NULL, NULL, list(),
                     list(reference = "hg38"))
  f = o$findings
  expect_equal(f$gene, c("MYC", "EWSR1"))
  expect_equal(f$tier, c(1L, KF_TIER_RESCUED))
  expect_equal(f$ev_tier, c(1L, 1L))
  expect_equal(f$rescued, c(FALSE, TRUE))
  expect_match(f$evidence[2], "^whitelist-rescued \\(WHITELIST\\), failed FAIL_MAP_CONS · 1 supporting read · breakpoint in EWSR1")
  # Not counted for the empty-state hints, which describe the default (non-rescued) view
  expect_equal(o$per_panel_n, c(a = 1L, b = 0L))
  # Labelled on the circos only as a rescued row, at its evidence tier
  lab = circos_driver_rows(f)
  expect_equal(lab$label, c("MYC", "EWSR1"))
  expect_equal(lab$tier, c(1L, 1L))
  expect_equal(lab$rescued, c(0L, 1L))
})

test_that("a rescued call that another caller also made is not rescued; tier-3 rescued rows go", {
  # Severus' rescued call and SAVANA's PASS call are one event: it stands with SAVANA's
  sv = kf_sv(id = c("sev", "sav"), caller = c("severus", "savana"),
             svclass = "translocation", chrom_a = c("chr22", "chr22"),
             pos_a = c(29280000L, 29280003L), chrom_b = "chr2", pos_b = c(5e6, 5e6 + 5),
             wl_rescue = c("WHITELIST", NA))
  f = kf_run(sd = list(sv = list(table = sv)))
  expect_equal(nrow(f), 1L)
  expect_false(f$rescued)
  expect_equal(f$tier, 1L)
  # A rescued call only near a gene (tier 3 on its evidence) is not listed at all
  near = kf_sv(svclass = "translocation", chrom_a = "chr8", pos_a = 127742951 + 50000,
               chrom_b = "chr3", pos_b = 1e6, wl_rescue = "WHITELIST")
  expect_equal(nrow(kf_run(sd = list(sv = list(table = near)))), 0L)
  expect_equal(kf_tier("SV", c("direct+rescued", "proximity+rescued", "rescued"), ""),
               c(KF_TIER_RESCUED, KF_TIER_RESCUED, NA_integer_))
})

test_that("the SV biomarker counts whitelist-rescued rows apart", {
  sv = list(n_by_caller = c(severus = 9711L, savana = 57L),
            n_rescued_by_caller = c(severus = 9388L, savana = 0L),
            table = kf_sv(caller = c("severus", "severus", "savana"),
                          svclass = "translocation", chrom_a = "chr1", pos_a = 1L,
                          chrom_b = "chr2", pos_b = 1L, wl_rescue = c("WHITELIST", NA, NA)))
  b = build_biomarkers(list(sv = sv), NULL, NULL, list())
  expect_equal(b$sv$value, "Severus 323 (+9,388 whitelist-rescued) · SAVANA 57")
  expect_match(b$sv$detail, "translocations: Severus 1, SAVANA 1", fixed = TRUE)
})

test_that("coding TMB counts unique variants, SNVs apart from indels", {
  # One missense SNV listed under two genes, one frameshift, one synonymous
  vt = kf_vt(symbol = c("TP53", "WRAP53", "MYC", "KRAS"),
             pos = c(100L, 100L, 200L, 300L), ref = c("C", "C", "AT", "G"),
             alt = c("T", "T", "A", "A"),
             consequence = c("missense_variant", "missense_variant&splice_region_variant",
                             "frameshift_variant", "synonymous_variant"))
  t = compute_tmb(vt)
  expect_equal(t[c("n_nonsyn", "n_snv", "n_indel")], list(n_nonsyn = 2L, n_snv = 1L, n_indel = 1L))
  expect_equal(t$tmb, round(2 / 30, 2))
  expect_equal(t$tmb_snv, round(1 / 30, 2))
  b = build_biomarkers(list(), NULL, t, list())
  expect_equal(b$tmb$value, "0.03 mut/Mb (SNVs)")
  expect_equal(b$tmb$detail, "1 SNV + 1 indel non-syn / 30 Mb · all 0.07 mut/Mb")
  # A table without alleles still gives the total
  t2 = compute_tmb(vt[, .(consequence)])
  expect_equal(t2$n_nonsyn, 3L)
  expect_true(is.na(t2$tmb_snv))
  expect_equal(build_biomarkers(list(), NULL, t2, list())$tmb$value, "0.10 mut/Mb")
  expect_true(is.na(compute_tmb(NULL)$tmb))
})

test_that("SVs are counted per caller, never summed", {
  sv = list(n_by_caller = c(severus = 120L, savana = 64L),
            table = kf_sv(caller = c("severus", "savana", "savana"),
                          svclass = c("translocation", "translocation", "DEL"),
                          chrom_a = "chr1", pos_a = 1L, chrom_b = "chr2", pos_b = 1L))
  b = build_biomarkers(list(sv = sv), NULL, NULL, list())
  expect_equal(b$sv$value, "Severus 120 · SAVANA 64")
  expect_false(grepl("184", b$sv$value))
  # Without n_by_caller, counted from the table
  sv$n_by_caller = NULL
  expect_equal(build_biomarkers(list(sv = sv), NULL, NULL, list())$sv$value,
               "SAVANA 2 · Severus 1")
})

test_that("chromothripsis names chromosome + combination and shows disagreement", {
  ss = list(status = "ok",
            combos = list(severus_ascat = data.table(chrom = "chr1"), savana = data.table(chrom = "chr16")),
            labels = c(severus_ascat = "Severus + ASCAT", savana = "SAVANA"),
            high = data.table(combo = "savana", combo_label = "SAVANA", chrom = "chr16",
                              confidence = "high", criteria = "HC3"))
  b = build_biomarkers(list(shatterseek = ss), NULL, NULL, list())
  all_tiers = b$chromothripsis$views[["3"]]
  expect_equal(all_tiers$value, "chr16")
  expect_match(all_tiers$detail, "chr16 HC3 (SAVANA)", fixed = TRUE)
  expect_match(all_tiers$detail, "disagree")
  expect_equal(all_tiers$status, "warn")
  # The card opens on the default setting (HC1 only)
  expect_equal(SHATTERSEEK_MIN_TIER_DEFAULT, 1L)
  expect_equal(b$chromothripsis$value, b$chromothripsis$views[["1"]]$value)
  # One card per minimum-tier setting: an HC3-only call is gone at HC1 and HC1-HC2
  expect_setequal(names(b$chromothripsis$views), c("1", "2", "3"))
  expect_equal(b$chromothripsis$views[["3"]]$value, "chr16")
  expect_equal(b$chromothripsis$views[["1"]]$value, "none at this tier")
  expect_match(b$chromothripsis$views[["2"]]$detail, "1 call below this tier")
  ss$high = ss$high[0]
  b0 = build_biomarkers(list(shatterseek = ss), NULL, NULL, list())
  expect_equal(b0$chromothripsis$value, "none called")
  expect_null(b0$chromothripsis$views)
})

test_that("ecDNA wording follows the classifier, and unclassified is never 'ecDNA'", {
  ec = list(status = "unclassified", amplicons = data.table(amplicon = 1L), n_ecdna = NA, n_bfb = NA)
  b = build_biomarkers(list(ecdna = ec), NULL, NULL, list())
  expect_equal(b$ecdna$value, "focal amplicons found, not classified")
  ec = list(status = "detected", amplicons = data.table(amplicon = 1:2), n_ecdna = 0L, n_bfb = 0L)
  expect_equal(build_biomarkers(list(ecdna = ec), NULL, NULL, list())$ecdna$value, "no ecDNA / BFB")
  ec$n_ecdna = 1L
  expect_equal(build_biomarkers(list(ecdna = ec), NULL, NULL, list())$ecdna$value, "1 ecDNA+")
})

test_that("signatures use only `dominant`, mark artefacts, and say when nothing fitted", {
  sg = list(dominant = data.table(context = c("SBS", "SBS"), signature = c("SBS1", "SBS57"),
                                  mutations = c(100, 50), pct = c(60, 30),
                                  aetiology = c("Clock-like", "Sequencing artefact"),
                                  artefact = c(FALSE, TRUE)))
  b = build_biomarkers(list(signatures = sg), NULL, NULL, list())
  expect_equal(b$signatures$value, "SBS1")
  expect_true(any(grepl("SBS57 30% [artefact]", b$signatures$items, fixed = TRUE)))
  sg$dominant = sg$dominant[0]
  expect_equal(build_biomarkers(list(signatures = sg), NULL, NULL, list())$signatures$value,
               "no well-fitted signature")
})

test_that("the overview reports SBS signatures only, never an indel or doublet fit", {
  sg = list(dominant = data.table(context = c("SBS", "ID", "ID"),
                                  signature = c("SBS5", "ID2", "ID7"),
                                  mutations = c(900, 70, 30), pct = c(100, 70, 30),
                                  aetiology = c("Clock-like", "Replication slippage", "Defective MMR"),
                                  artefact = FALSE))
  b = build_biomarkers(list(signatures = sg), NULL, NULL, list())
  expect_equal(b$signatures$value, "SBS5")
  expect_false(any(grepl("ID7|Defective MMR", b$signatures$items)))
  sg$dominant = sg$dominant[context == "ID"]
  expect_equal(build_biomarkers(list(signatures = sg), NULL, NULL, list())$signatures$value,
               "no well-fitted signature")
})

test_that("tumour-only mode is reported for the caveat", {
  o = build_overview(NULL, list(), list(), NULL, NULL, list(),
                     list(outputs = list(mode = "tumour-only")))
  expect_true(o$tumour_only)
})

test_that("a deep loss is a copy-number finding of the homozygous-deletion tier (REP-7)", {
  cna = list(genes = data.table(panel = "p", gene = c("CDKN2A", "IGH", "PTEN", "RB1"),
                                chrom = c("chr9", "chr14", "chr10", "chr13"),
                                start = c(21967752, 105586437, 87863113, 48303747),
                                end = c(21995301, 106879844, 87971930, 48481890),
                                min_cn = c(1, 1, 2, 0), max_cn = c(1, 1, 3, 0), min_minor = 0, n_segments = 1L,
                                call = c("deep loss", "deep loss", "deep loss", "homozygous deletion"),
                                partial = c(FALSE, FALSE, TRUE, FALSE), loh = FALSE,
                                source = "wakhan", role = NA_character_, expected = c(4, 4, 5, 4)))
  r = kf_cna_rows(cna, data.table(gene = character(), role = character()), "hg38")
  setkey(r, gene)
  expect_equal(r["CDKN2A"]$alteration, "loss to 1 copy (CN 1 of 4)")
  expect_equal(r["PTEN"]$alteration, "loss to 2 copies (CN 2 of 5, partial gene)")
  expect_equal(r["RB1"]$alteration, "homozygous deletion (CN 0)")
  expect_equal(r["CDKN2A"]$tier, 1L)
  expect_equal(r["PTEN"]$tier, 1L)
  expect_equal(r["IGH"]$tier, 3L)
  # Without an expected CN the "of N" is left out
  r2 = kf_cna_rows(list(genes = cna$genes[1, !"expected"]), data.table(gene = character(), role = character()), "hg38")
  expect_equal(r2$alteration, "loss to 1 copy (CN 1)")
  # An oncogene's deep loss drops to tier 2 like its homozygous deletion, but is not called a deletion
  og = data.table(gene = c("CDKN2A", "RB1"), role = "oncogene")
  ro = kf_cna_rows(cna, og, "hg38"); setkey(ro, gene)
  expect_equal(ro["CDKN2A"]$tier, 2L)
  expect_match(ro["CDKN2A"]$evidence, "loss of an oncogene", fixed = TRUE)
  expect_false(grepl("deletion", ro["CDKN2A"]$evidence))
  expect_equal(ro["RB1"]$tier, 2L)
  expect_match(ro["RB1"]$evidence, "deletion of an oncogene", fixed = TRUE)
  # expected comes from the row with the lowest CN
  two = rbind(cna$genes[1][, `:=`(panel = "a", min_cn = 2, expected = 5)], cna$genes[1][, panel := "b"])
  expect_equal(kf_cna_rows(list(genes = two), data.table(gene = character(), role = character()), "hg38")$alteration,
               "loss to 1 copy (CN 1 of 4)")
  # The ReConPlot caption takes the label, not the token
  f = r["CDKN2A"][, `:=`(panels = "p", genes = "CDKN2A")]
  expect_equal(reconplot_chromosomes(f, NULL, NULL)$reasons, "CDKN2A loss to 1 copy (priority 1)")
})

# ---- purity disagreement --------------------------------------------------------------------

pbs_dt = function(source, purity, ploidy = 2, used = FALSE) {
  data.table(source = source, purity = purity, ploidy = ploidy,
             used = rep_len(used, length(source)))
}

test_that("purity disagreement compares two or three callers by max - min", {
  # B CLL4: SAVANA found no fit, so two callers
  pc = purity_disagreement(pbs_dt(c("wakhan", "ascat"), c(0.50, 0.82), c(4.00, 1.985)), used = "wakhan")
  expect_equal(pc$spread, 0.32)
  expect_true(pc$flag)
  expect_equal(pc$sources$source, c("wakhan", "ascat"))
  expect_equal(pc$used, "wakhan")
  # G1 DLBCL7_ucram: three callers, the headline source listed first whatever the input order
  pc = purity_disagreement(pbs_dt(c("ascat", "savana", "wakhan"), c(0.48, 0.37, 0.63),
                                  c(4.017, 5.00, 1.92)), used = "wakhan")
  expect_equal(pc$spread, 0.26)
  expect_true(pc$flag)
  expect_equal(pc$sources$source, c("wakhan", "ascat", "savana"))
  # A1 CCS15-PB: agreeing callers do not warn
  pc = purity_disagreement(pbs_dt(c("wakhan", "ascat", "savana"), c(0.73, 0.80, 0.76)))
  expect_equal(pc$spread, 0.07)
  expect_false(pc$flag)
})

test_that("a caller without a purity drops out; fewer than two callers never warn", {
  expect_null(purity_disagreement(NULL))
  expect_null(purity_disagreement(pbs_dt(character(0), numeric(0))))
  expect_null(purity_disagreement(pbs_dt("wakhan", 0.6)))
  # ASCAT failed (NA purity): one caller left
  expect_null(purity_disagreement(pbs_dt(c("wakhan", "ascat"), c(0.6, NA))))
  pc = purity_disagreement(pbs_dt(c("wakhan", "ascat", "savana"), c(0.9, NA, 0.5)))
  expect_equal(pc$sources$source, c("wakhan", "savana"))
  expect_equal(pc$spread, 0.4)
  # A non-numeric purity is a missing one, not an error
  expect_null(purity_disagreement(data.table(source = c("wakhan", "ascat"), purity = c("0.6", "NA"))))
  # A used source that has no purity is not named as used
  expect_true(is.na(purity_disagreement(pbs_dt(c("wakhan", "ascat", "savana"), c(NA, 0.5, 0.9)),
                                        used = "wakhan")$used))
})

test_that("the threshold is inclusive at the printed precision and can be changed", {
  # 0.85 - 0.65 is 0.19999999999999996 in floating point
  expect_true(purity_disagreement(pbs_dt(c("wakhan", "ascat"), c(0.65, 0.85)))$flag)
  expect_false(purity_disagreement(pbs_dt(c("wakhan", "ascat"), c(0.66, 0.85)))$flag)
  # ASCAT's 3-decimal purity: the spread is compared as printed (0.195 -> 0.2 or 0.19, never between)
  pc = purity_disagreement(pbs_dt(c("wakhan", "ascat"), c(0.6, 0.795)))
  expect_equal(pc$flag, pc$spread >= 0.2)
  expect_equal(PURITY_SPREAD_WARN, 0.2)
  expect_true(purity_disagreement(pbs_dt(c("a", "b"), c(0.6, 0.76)), threshold = 0.15)$flag)
  expect_false(purity_disagreement(pbs_dt(c("a", "b"), c(0.5, 0.82)), threshold = 0.5)$flag)
  # NULL / NA threshold falls back to the default
  expect_equal(purity_disagreement(pbs_dt(c("a", "b"), c(0.5, 0.82)), threshold = NULL)$threshold, 0.2)
  expect_equal(purity_disagreement(pbs_dt(c("a", "b"), c(0.5, 0.82)), threshold = NA)$threshold, 0.2)
})

test_that("a two-fold ploidy difference is a whole-genome-doubling disagreement", {
  pc = purity_disagreement(pbs_dt(c("wakhan", "ascat", "savana"), c(0.63, 0.48, 0.37),
                                  c(1.92, 4.017, 5.00)))
  expect_true(pc$wgd_mismatch)
  expect_equal(pc$ploidy_range, c(1.92, 5.00))
  # C CLL4: SAVANA 2.95 vs 2.00 is not a doubling
  pc = purity_disagreement(pbs_dt(c("wakhan", "ascat", "savana"), c(0.62, 0.75, 0.59),
                                  c(2.00, 1.999, 2.95)))
  expect_false(pc$wgd_mismatch)
  pc = purity_disagreement(pbs_dt(c("wakhan", "ascat"), c(0.62, 0.75), c(NA, 2)))
  expect_true(is.na(pc$ploidy_ratio))
  expect_false(pc$wgd_mismatch)
})

test_that("build_overview carries the check and the purity card follows its threshold", {
  cna = list(source = "wakhan", purity = 0.62, ploidy = 2,
             purity_by_source = pbs_dt(c("wakhan", "ascat", "savana"), c(0.62, 0.78, 0.59),
                                       c(2, 2, 2.95), c(TRUE, FALSE, FALSE)))
  sd = list(cna = cna)
  o = build_overview(NULL, sd, list(), NULL, NULL, list(), list())
  expect_equal(o$purity_check$spread, 0.19)
  expect_false(o$purity_check$flag)
  expect_equal(o$biomarkers$purity$status, "ok")
  expect_false(grepl("differ", o$biomarkers$purity$detail))
  o = build_overview(NULL, sd, list(), NULL, NULL, list(), list(purity_spread_warn = 0.15))
  expect_true(o$purity_check$flag)
  expect_equal(o$biomarkers$purity$status, "warn")
  expect_match(o$biomarkers$purity$detail, "purity estimates differ by 0.19")
  # No CN section: nothing to compare
  o = build_overview(NULL, list(), list(), list(purity = 0.8, ploidy = 3), NULL, list(), list())
  expect_null(o$purity_check)
  expect_equal(o$biomarkers$purity$status, "ok")
})

test_that("the notice names every caller, the spread, the headline source and the consequence", {
  pc = purity_disagreement(pbs_dt(c("wakhan", "ascat", "savana"), c(0.63, 0.48, 0.37),
                                  c(1.92, 4.017, 5.00)), used = "wakhan")
  html = as.character(purity_disagreement_notice(pc))
  expect_match(html, 'class="purity-alert"', fixed = TRUE)
  expect_match(html, "Purity estimates disagree by 0.26", fixed = TRUE)
  expect_match(html, "Wakhan 0.63 (ploidy 1.92) · ASCAT 0.48 (ploidy 4.02) · SAVANA 0.37 (ploidy 5.00)",
               fixed = TRUE)
  expect_match(html, "difference of 0.20 or more", fixed = TRUE)
  expect_match(html, "ploidies differ 2.6-fold (1.92 to 5.00)", fixed = TRUE)
  expect_match(html, "whole-genome doubling", fixed = TRUE)
  expect_match(html, "this report uses Wakhan's (0.63 / 1.92)", fixed = TRUE)
  expect_false(grepl("Verdict", html, fixed = TRUE))   # matched run
  # Tumour-only: the Verdict purity is named when the status file gives it
  v = list(status = "applied", purity = 0.48, ploidy = 4.02, purity_source = "ascat")
  html = as.character(purity_disagreement_notice(pc, v, tumour_only = TRUE))
  expect_match(html, "Verdict) used ASCAT's purity, 0.48", fixed = TRUE)
  html = as.character(purity_disagreement_notice(pc, NULL, tumour_only = TRUE))
  expect_match(html, "Verdict) depends on purity too", fixed = TRUE)
  html = as.character(purity_disagreement_notice(pc, list(status = "not_run"), tumour_only = TRUE))
  expect_false(grepl("Verdict", html, fixed = TRUE))
  html = as.character(purity_disagreement_notice(pc, list(status = "skipped", purity = 0.48, purity_source = "ascat"),
                                                 tumour_only = TRUE))
  expect_match(html, "Verdict) was skipped for this sample (ASCAT's purity, 0.48).", fixed = TRUE)
  expect_false(grepl("used ASCAT", html, fixed = TRUE))
  html = as.character(purity_disagreement_notice(pc, list(status = "skipped", purity = NA_real_, purity_source = "none"),
                                                 tumour_only = TRUE))
  expect_match(html, "Verdict) was skipped for this sample.", fixed = TRUE)
  # Similar ploidies: no WGD sentence
  pc2 = purity_disagreement(pbs_dt(c("wakhan", "ascat"), c(0.50, 0.82), c(2.1, 1.985)), used = "wakhan")
  expect_false(grepl("whole-genome", as.character(purity_disagreement_notice(pc2)), fixed = TRUE))
  # Not flagged, or nothing to compare: no notice at all
  expect_null(purity_disagreement_notice(purity_disagreement(pbs_dt(c("a", "b"), c(0.7, 0.75)))))
  expect_null(purity_disagreement_notice(NULL))
  expect_equal(as.character(htmltools::tagList(purity_disagreement_notice(NULL))), "")
})

# ---- second hit: LOH ----------------------------------------------------------------------

kf_loh_cna = function(gene, chrom, start, end, panel = "a", segs = NULL) {
  list(genes = data.table(panel = panel, gene = gene, chrom = chrom, start = start, end = end,
                          min_cn = 2, max_cn = 2, min_minor = 0, n_segments = 1L, call = "neutral",
                          partial = FALSE, loh = TRUE, source = "wakhan", role = NA_character_,
                          expected = 2),
       segments = segs)
}
kf_loh_segs = function(chrom, start, end, total = 1)
  data.table(chrom = chrom, start = start, end = end, cn_a = total, cn_b = 0, total = total,
             minor = 0, conf = 0.9)

# Copy-neutral LOH reaching 5 Mb past the gene on both sides
kf_arm_loh = function(gene = "TP53", chrom = "chr17", start = 7661779L, end = 7687538L)
  kf_loh_cna(gene, chrom, start, end, segs = kf_loh_segs(chrom, max(1, start - 5e6), end + 5e6, total = 2))

test_that("an SV breakpoint in a gene with LOH is a second hit: + LOH, lifted to priority 1", {
  tp53 = kf_arm_loh()
  # A translocation breakpoint in TP53: no mark without LOH
  sv = kf_sv(svclass = "translocation", chrom_a = "chr17", pos_a = 7670000L,
             chrom_b = "chr3", pos_b = 1e8)
  f = kf_run(sd = list(sv = list(table = sv)))
  expect_false(grepl("LOH", f$alteration))
  f = kf_run(sd = list(sv = list(table = sv), cna = tp53))
  expect_equal(f$tier, 1L)
  expect_true(endsWith(f$alteration, " + LOH"))
  expect_match(f$evidence, "possible biallelic (LOH)", fixed = TRUE)
  expect_true(f$loh)
  # A call merely near the gene is no second hit
  near = kf_sv(svclass = "translocation", chrom_a = "chr17", pos_a = 7730000L,
               chrom_b = "chr3", pos_b = 1e8)
  f = kf_run(sd = list(sv = list(table = near), cna = tp53))
  expect_equal(f$tier, 3L)
  expect_false(grepl("LOH|biallelic", paste(f$alteration, f$evidence)))
  # LOH that starts at the breakpoint is the rearrangement's own (a lost derivative): one hit
  own = kf_loh_cna("TP53", "chr17", 7661779L, 7687538L,
                   segs = rbind(kf_loh_segs("chr17", 1, 7650000, total = 2)[, minor := 1],
                                kf_loh_segs("chr17", 7650001, 2.5e7, total = 1)))
  f = kf_run(sd = list(sv = list(table = sv), cna = own))
  expect_false(grepl("LOH|biallelic", paste(f$alteration, f$evidence)))
  # Nor is an oncogene's (MYC) breakpoint
  myc = kf_arm_loh("MYC", "chr8", 127735434L, 127742951L)
  sv = kf_sv(svclass = "translocation", chrom_a = "chr8", pos_a = 127738000L,
             chrom_b = "chr14", pos_b = 105600000L)
  f = kf_run(sd = list(sv = list(table = sv), cna = myc))   # one MYC–IGH row
  expect_equal(nrow(f), 1L)
  expect_false(grepl("LOH|biallelic", paste(f$alteration, f$evidence)))
})

test_that("a deletion's own LOH is not a second hit; LOH reaching well beyond it is", {
  del = kf_sv(svclass = "DEL", svtype = "DEL", chrom_a = "chr17", pos_a = 7600000L,
              chrom_b = "chr17", pos_b = 7700000L, impact = "HIGH", consequence = "transcript_ablation")
  # LOH segment = the deletion (within a bin): one hit
  own = kf_loh_cna("TP53", "chr17", 7661779L, 7687538L,
                   segs = kf_loh_segs("chr17", 7550000, 7750000))
  f = kf_run(sd = list(sv = list(table = del), cna = own))
  expect_equal(f$tier, 1L)
  expect_false(grepl("LOH|biallelic", paste(f$alteration, f$evidence)))
  # Arm-level LOH (contiguous segments, one copy-neutral) around a small deletion: two hits
  arm = kf_loh_cna("TP53", "chr17", 7661779L, 7687538L,
                   segs = rbind(kf_loh_segs("chr17", 1, 7599999, total = 2),
                                kf_loh_segs("chr17", 7600000, 7700000),
                                kf_loh_segs("chr17", 7700001, 2e7, total = 2)))
  f = kf_run(sd = list(sv = list(table = del), cna = arm))
  expect_true(endsWith(f$alteration, " + LOH"))
  # ASCAT segments end at their last informative SNP: gaps between them do not stop the run
  gapped = kf_loh_cna("TP53", "chr17", 7661779L, 7687538L,
                      segs = rbind(kf_loh_segs("chr17", 1, 7599412, total = 2),
                                   kf_loh_segs("chr17", 7600950, 7700000),
                                   kf_loh_segs("chr17", 7701233, 2e7, total = 2)))
  f = kf_run(sd = list(sv = list(table = del), cna = gapped))
  expect_true(endsWith(f$alteration, " + LOH"))
  # A CN 0 piece inside the run does not break it
  cn0 = rbind(kf_loh_segs("chr17", 1, 5e6, total = 2), kf_loh_segs("chr17", 5e6 + 1, 5.2e6, total = 0),
              kf_loh_segs("chr17", 5.2e6 + 1, 7599999, total = 1),
              kf_loh_segs("chr17", 7600000, 7700000), kf_loh_segs("chr17", 7700001, 7.8e6, total = 1)[, minor := 1])
  f = kf_run(sd = list(sv = list(table = del), cna = kf_loh_cna("TP53", "chr17", 7661779L, 7687538L, segs = cn0)))
  expect_true(endsWith(f$alteration, " + LOH"))
  # Heterozygous segments next to it on both sides stop it, LOH further out notwithstanding
  het = rbind(kf_loh_segs("chr17", 1, 7000000, total = 2),
              kf_loh_segs("chr17", 7000500, 7599412, total = 2)[, minor := 1],
              kf_loh_segs("chr17", 7600950, 7700000),
              kf_loh_segs("chr17", 7701233, 7900000, total = 2)[, minor := 1],
              kf_loh_segs("chr17", 7900001, 2e7, total = 2))
  f = kf_run(sd = list(sv = list(table = del), cna = kf_loh_cna("TP53", "chr17", 7661779L, 7687538L, segs = het)))
  expect_false(grepl("LOH", f$alteration))
  # Without segments the deletion cannot be told apart from the LOH: not counted
  f = kf_run(sd = list(sv = list(table = del), cna = kf_loh_cna("TP53", "chr17", 7661779L, 7687538L)))
  expect_false(grepl("LOH", f$alteration))
  expect_equal(kf_loh_beyond("chr17", 1, 2, NA, NA, kf_loh_segs("chr17", 1, 10)), FALSE)
})

test_that("a rearrangement joining two listed genes names the one with LOH", {
  sv = kf_sv(svclass = "translocation", chrom_a = "chr22", pos_a = 29280000L,
             chrom_b = "chr12", pos_b = 50800000L)
  f = kf_run(sd = list(sv = list(table = sv),
                       cna = kf_arm_loh("EWSR1", "chr22", 29268009L, 29300525L)))
  expect_equal(nrow(f), 1L)
  expect_match(f$alteration, " + LOH (EWSR1)", fixed = TRUE)
  expect_match(f$evidence, "possible biallelic (LOH)", fixed = TRUE)
})

test_that("HMF small variants carry the LOH second hit too", {
  hmf = list(small = data.table(gene = "TP53", reported = TRUE, hgvsp = "p.Gly266Val",
                                consequence = "missense_variant", ref = "C", alt = "A",
                                reason = "hotspot", hotspot = "exact", in_panel_region = TRUE,
                                role = "tsg", vaf = 0.71, chrom = "chr17", pos = 7673823L))
  r = kf_hmf_rows(hmf, "hmf_driver", "hg38", loh_genes = "TP53")
  expect_equal(r$alteration, "p.Gly266Val + LOH")
  expect_match(r$evidence, "possible biallelic (LOH)", fixed = TRUE)
  expect_true(r$loh)
  r = kf_hmf_rows(hmf, "hmf_driver", "hg38")
  expect_equal(r$alteration, "p.Gly266Val")
  hmf$small$role = "oncogene"
  expect_equal(kf_hmf_rows(hmf, "hmf_driver", "hg38", loh_genes = "TP53")$alteration, "p.Gly266Val")
})

test_that("merge keys pair one alteration across a list's rules and HMF, never SVs", {
  expect_equal(kf_merge_keys(c("small variant", "CNA", "CNA", "SV"), c("TP53", "CDKN2A", "MYC", "EWSR1"),
                             c("chr17:1:C:A", NA, NA, "sv1"), c(NA, FALSE, TRUE, NA)),
               c("snv|TP53|chr17:1:C:A", "cna|CDKN2A|loss", "cna|MYC|gain", NA))
  # A scalar type (as the copy-number builders pass it) keys every gene
  expect_equal(kf_merge_keys("CNA", c("CDKN2A", "PTEN"), NA, c(FALSE, TRUE)),
               c("cna|CDKN2A|loss", "cna|PTEN|gain"))
  # A generic small variant and its HMF row share the key
  hmf = list(small = data.table(gene = "TP53", reported = TRUE, hgvsp = "p.Gly266Val",
                                consequence = "missense_variant", ref = "C", alt = "A",
                                reason = "hotspot", hotspot = "exact", in_panel_region = TRUE,
                                role = "tsg", vaf = 0.71, chrom = "chr17", pos = 7675000L))
  vt = kf_vt(symbol = "TP53", ref = "C", alt = "A", hgvsp = "p.Gly266Val", am_class = "likely_pathogenic")
  panels = kf_panels()
  panels$hmf_driver = list(name = "hmf_driver", hmf = TRUE, genes = "TP53")
  f = build_overview(vt, list(), panels, list(purity = NA, ploidy = NA), list(tmb = NA), list(),
                     list(reference = "hg38", outputs = list(mode = "matched")), hmf)$findings
  expect_equal(nrow(f), 2L)
  expect_equal(uniqueN(f$merge_key), 1L)
  expect_match(f$merge_key[1], "^snv\\|TP53\\|")
  # The same variant named on another transcript by HMF: two lines, never merged
  hmf$small$hgvsp = "p.Gly133Val"
  f = build_overview(vt, list(), panels, list(purity = NA, ploidy = NA), list(tmb = NA), list(),
                     list(reference = "hg38", outputs = list(mode = "matched")), hmf)$findings
  expect_true(all(is.na(f$merge_key)))
})

test_that("a DUP containing the whole gene, or a DEL of unknown exon effect, is no second hit", {
  tp53 = kf_arm_loh()
  dup = kf_sv(svclass = "DUP", svtype = "DUP", chrom_a = "chr17", pos_a = 7500000L,
              chrom_b = "chr17", pos_b = 7900000L, impact = "HIGH", consequence = "transcript_amplification")
  f = kf_run(sd = list(sv = list(table = dup), cna = tp53))
  expect_match(f$evidence, "focal duplication")
  expect_false(grepl("LOH|biallelic", paste(f$alteration, f$evidence)))
  # A DUP with a breakpoint in the gene disrupts it
  dup[, pos_a := 7670000L]
  f = kf_run(sd = list(sv = list(table = dup), cna = tp53))
  expect_true(endsWith(f$alteration, " + LOH"))
  # A small DEL in the gene that neither VEP nor Padfoot annotated stays priority 2, unmarked
  intr = kf_sv(svclass = "DEL", svtype = "DEL", chrom_a = "chr17", pos_a = 7670000L,
               chrom_b = "chr17", pos_b = 7670100L)
  f = kf_run(sd = list(sv = list(table = intr), cna = tp53))
  expect_equal(f$tier, 2L)
  expect_false(grepl("LOH|biallelic", paste(f$alteration, f$evidence)))
})

test_that("a gene the HMF list calls an oncogene is never marked, so its lines agree and stay apart", {
  tsv = tempfile(fileext = ".tsv"); on.exit(unlink(tsv))
  writeLines(c("# reference: hg38", "gene\tchrom\tstart\tend", "KRAS\tchr12\t25205246\t25250936"), tsv)
  panels = yaml::yaml.load(yaml::as.yaml(list(sarcoma = load_gene_panel(tsv, "hg38"))))
  panels$hmf_driver = list(name = "hmf_driver", hmf = TRUE, genes = "KRAS", role_gene = "KRAS", role = "oncogene")
  hmf = list(small = data.table(gene = "KRAS", reported = TRUE, hgvsp = "p.Gly12Asp",
                                consequence = "missense_variant", ref = "C", alt = "T",
                                reason = "hotspot", hotspot = "exact", in_panel_region = TRUE,
                                role = "oncogene", vaf = 0.8, chrom = "chr12", pos = 25245350L))
  vt = kf_vt(symbol = "KRAS", chrom = "chr12", pos = 25245350L, ref = "C", alt = "T",
             hgvsp = "p.Gly12Asp", am_class = "likely_pathogenic")
  cna = kf_arm_loh("KRAS", "chr12", 25205246L, 25250936L)
  f = build_overview(vt, list(cna = cna), panels, list(purity = NA, ploidy = NA), list(tmb = NA), list(),
                     list(reference = "hg38", outputs = list(mode = "matched")), hmf)$findings
  expect_equal(nrow(f), 2L)
  expect_false(any(grepl("LOH|biallelic", paste(f$alteration, f$evidence))))
  expect_equal(uniqueN(f$merge_key), 1L); expect_false(anyNA(f$merge_key))
  # Without the HMF list the sarcoma list (no roles) marks it
  f = kf_run(vt, sd = list(cna = cna), panels = panels["sarcoma"])
  expect_true(endsWith(f$alteration, " + LOH"))
  expect_true(is.na(f$merge_key))   # no HMF line to pair with
})

test_that("the LOH run is read on the gene's own chromosome in a genome-wide profile", {
  del = kf_sv(svclass = "DEL", svtype = "DEL", chrom_a = "chr17", pos_a = 7600000L,
              chrom_b = "chr17", pos_b = 7700000L, impact = "HIGH", consequence = "transcript_ablation")
  # chr1 heterozygous throughout (sorted first), chr17 with arm-level LOH around the deletion
  segs = rbind(kf_loh_segs("chr1", 1, 2.4e8, total = 2)[, minor := 1],
               kf_loh_segs("chr17", 1, 7599999, total = 2),
               kf_loh_segs("chr17", 7600000, 7700000),
               kf_loh_segs("chr17", 7700001, 2e7, total = 2))
  f = kf_run(sd = list(sv = list(table = del),
                       cna = kf_loh_cna("TP53", "chr17", 7661779L, 7687538L, segs = segs)))
  expect_true(endsWith(f$alteration, " + LOH"))
  # And the reverse: chr1 LOH at chr17's coordinates must not mark a chr17 call
  segs2 = rbind(kf_loh_segs("chr1", 1, 2.4e8, total = 2),
                kf_loh_segs("chr17", 1, 7599999, total = 2)[, minor := 1],
                kf_loh_segs("chr17", 7600000, 7700000),
                kf_loh_segs("chr17", 7700001, 2e7, total = 2)[, minor := 1])
  f = kf_run(sd = list(sv = list(table = del),
                       cna = kf_loh_cna("TP53", "chr17", 7661779L, 7687538L, segs = segs2)))
  expect_false(grepl("LOH", f$alteration))
})

test_that("two generic copy-number lines of one gene never share a merge key", {
  cna = list(genes = data.table(panel = c("a", "b"), gene = "CDKN2A", chrom = "chr9",
                                start = c(21967752L, 21960000L), end = c(21995301L, 21995301L),
                                min_cn = c(0, 1), max_cn = c(0, 1), min_minor = 0, n_segments = 1L,
                                call = c("homozygous deletion", "deep loss"), partial = c(FALSE, TRUE),
                                loh = FALSE, source = "wakhan", role = NA_character_, expected = 2))
  panels = kf_panels()
  panels$a$genes = c(unlist(panels$a$genes), "CDKN2A")
  f = kf_run(sd = list(cna = cna), panels = panels)[type == "CNA"]
  expect_equal(nrow(f), 2L)
  expect_true(all(is.na(f$merge_key)))
})

test_that("a gene a curated list calls an oncogene is not marked even if HMF calls it a TSG", {
  hmf = list(small = data.table(gene = "MYC", reported = TRUE, hgvsp = "p.Thr58Ile",
                                consequence = "missense_variant", ref = "C", alt = "T",
                                reason = "hotspot", hotspot = "exact", in_panel_region = TRUE,
                                role = "tsg", vaf = 0.8, chrom = "chr8", pos = 127736400L))
  panels = kf_panels()   # panel a: MYC oncogene
  panels$hmf_driver = list(name = "hmf_driver", hmf = TRUE, genes = "MYC", role_gene = "MYC", role = "tsg")
  vt = kf_vt(symbol = "MYC", chrom = "chr8", pos = 127736400L, ref = "C", alt = "T",
             hgvsp = "p.Thr58Ile", am_class = "likely_pathogenic")
  f = build_overview(vt, list(cna = kf_arm_loh("MYC", "chr8", 127735434L, 127742951L)), panels,
                     list(purity = NA, ploidy = NA), list(tmb = NA), list(),
                     list(reference = "hg38", outputs = list(mode = "matched")), hmf)$findings
  expect_false(any(grepl("LOH|biallelic", paste(f$alteration, f$evidence))))
  expect_equal(f[panels == "a", tier], 2L)
  expect_setequal(kf_oncogenes(panels), c("MYC", "NOTCH1", "CRLF2"))   # panel a's; HMF's TSG adds none
})

test_that("a curated TSG is marked and lifted even where HMF calls it an oncogene", {
  hmf = list(small = data.table(gene = "TP53", reported = TRUE, hgvsp = "p.Gly266Val",
                                consequence = "missense_variant", ref = "C", alt = "A",
                                reason = "hotspot", hotspot = "exact", in_panel_region = TRUE,
                                role = "oncogene", vaf = 0.7, chrom = "chr17", pos = 7675000L))
  panels = kf_panels()   # panel a: TP53 tsg
  panels$hmf_driver = list(name = "hmf_driver", hmf = TRUE, genes = "TP53", role_gene = "TP53", role = "oncogene")
  vt = kf_vt(symbol = "TP53", ref = "C", alt = "A", hgvsp = "p.Gly266Val", am_class = "likely_pathogenic")
  f = build_overview(vt, list(cna = kf_arm_loh()), panels, list(purity = NA, ploidy = NA), list(tmb = NA),
                     list(), list(reference = "hg38", outputs = list(mode = "matched")), hmf)$findings
  expect_true(all(endsWith(f$alteration, " + LOH")))
  expect_equal(f[panels == "a", tier], 1L)
  expect_equal(uniqueN(f$merge_key), 1L); expect_false(anyNA(f$merge_key))
})

test_that("a Padfoot-only hit reads the breakpoint on the gene's own chromosome", {
  # TP53 named by Padfoot at the B end; read at chr17 coordinates, chr3:150 kb would fail the test
  sv = kf_sv(svclass = "translocation", chrom_a = "chr3", pos_a = 150000L,
             chrom_b = "chr17", pos_b = 9500000L, padfoot_impact = "HIGH_TSG",
             padfoot_genes = "TP53 (intron4)")
  # chr17 LOH reaches far past both sides of chr17:9.5 Mb; chr3 has none
  segs = rbind(kf_loh_segs("chr3", 1, 2e8, total = 2)[, minor := 1],
               kf_loh_segs("chr17", 1, 2.5e7, total = 2))
  f = kf_run(sd = list(sv = list(table = sv),
                       cna = kf_loh_cna("TP53", "chr17", 7661779L, 7687538L, segs = segs)))[gene == "TP53"]
  expect_true(endsWith(f$alteration, " + LOH"))
  # LOH on chr17 starting at that breakpoint is the event's own
  segs[chrom == "chr17", `:=`(start = 9500001)]
  segs = rbind(segs, kf_loh_segs("chr17", 1, 9500000, total = 2)[, minor := 1])
  f = kf_run(sd = list(sv = list(table = sv),
                       cna = kf_loh_cna("TP53", "chr17", 7661779L, 7687538L, segs = segs)))[gene == "TP53"]
  expect_false(grepl("LOH", f$alteration))
})
