# ReConPlot discovery (R/sections/reconplot.R). PNG content is irrelevant here: empty files stand
# in, and the pipeline's staging (individual symlinked files in a mirrored tree) is exercised.

make_reconplot_tree = function(sample_id = "S1", symlink = FALSE) {
  d   = tempfile("rp_")
  src = tempfile("rp_src_")
  dir.create(src)
  add = function(rel) {
    dest = file.path(d, rel)
    dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
    if (symlink) {
      s = file.path(src, gsub("/", "__", rel))
      file.create(s)
      file.symlink(s, dest)
    } else file.create(dest)
  }
  for (cb in c("savana", "severus_ascat")) {
    add(sprintf("reconplot/%s/genome_wide/%s_genome_wide.png", cb, sample_id))
    add(sprintf("reconplot/%s/genome_wide/%s_genome_wide.pdf", cb, sample_id))
    for (ch in c("chr10", "chr2", "chrX", "chr1"))
      add(sprintf("reconplot/%s/per_chromosome/%s_%s.png", cb, sample_id, ch))
    add(sprintf("reconplot/%s/focus/%s_MYC.png", cb, sample_id))
  }
  list(dir = d, src = src)
}

rp_ctx = list(chromosomes = paste0("chr", c(1:22, "X", "Y")), embed = "slim")

test_that("ReConPlot figures are found per combination, PDFs ignored, focus plots apart", {
  t = make_reconplot_tree()
  on.exit(unlink(c(t$dir, t$src), recursive = TRUE))
  s = SECTIONS$reconplot
  res = s$parse(s$locate(t$dir, "S1"), list(), rp_ctx)
  # Known combinations in their fixed order, not alphabetical
  expect_equal(names(res$combos), c("severus_ascat", "savana"))
  x = res$combos$severus_ascat
  expect_match(x$genome, "severus_ascat/genome_wide/S1_genome_wide\\.png$")
  # Display order from ctx$chromosomes
  expect_equal(names(x$chroms), c("chr1", "chr2", "chr10", "chrX"))
  expect_false(any(grepl("focus|\\.pdf$", c(x$genome, x$chroms))))
  # focus/ figures (the user's regions) are their own list, labelled without the sample prefix
  expect_equal(names(x$focus), "MYC")
  expect_match(x$focus[["MYC"]], "severus_ascat/focus/S1_MYC\\.png$")
})

test_that("a combination with only focus figures is kept; region labels read as text", {
  d = tempfile("rp_")
  on.exit(unlink(d, recursive = TRUE))
  dir.create(file.path(d, "reconplot", "savana", "focus"), recursive = TRUE)
  file.create(file.path(d, "reconplot", "savana", "focus",
                        c("S1_chr8_chr18_60.0Mb-66.0Mb.png", "S1_chr8_chr18_60.0Mb-66.0Mb.pdf")))
  s = SECTIONS$reconplot
  res = s$parse(s$locate(d, "S1"), list(), rp_ctx)
  expect_equal(names(res$combos), "savana")
  expect_length(res$combos$savana$chroms, 0)
  expect_equal(names(res$combos$savana$focus), "chr8 chr18 60.0Mb-66.0Mb")
})

test_that("staged symlinked files are discovered", {
  skip_on_os("windows")
  t = make_reconplot_tree(symlink = TRUE)
  on.exit(unlink(c(t$dir, t$src), recursive = TRUE))
  s = SECTIONS$reconplot
  res = s$parse(s$locate(t$dir, "S1"), list(), rp_ctx)
  expect_equal(length(res$combos), 2L)
  expect_equal(length(res$combos$savana$chroms), 4L)
  expect_equal(length(res$combos$savana$focus), 1L)
})

test_that("no ReConPlot output parses to NULL", {
  d = tempfile("rp_"); dir.create(file.path(d, "variants"), recursive = TRUE)
  on.exit(unlink(d, recursive = TRUE))
  s = SECTIONS$reconplot
  expect_null(s$parse(s$locate(d, "S1"), list(), rp_ctx))
})

# ---- which per-chromosome figures slim mode embeds -----------------------------------------

test_that("ReConPlot chromosomes: ShatterSeek and Padfoot HIGH always, findings per list", {
  ss = data.table(chrom = c("7", "chr3"), confidence = c("high", "none"), criteria = c("HC2,HC3", ""))
  # Plain HIGH (chr20) is too common to select by; HIGH_ONCO is the cancer-gene rating
  # Both mates of the translocation, in Padfoot's "GENE (where)" notation; HIGH_TSG is a
  # cancer-gene rating too (chr13), plain HIGH is not (chr20)
  sv = data.table(chrom_a = c("chr22", "chr12", "chr1", "chr20", "chr13"),
                  chrom_b = c("chr12", "chr22", "chr1", "chr20", "chr13"),
                  padfoot_impact = c("HIGH_ONCO", "HIGH_ONCO", "LOW", "HIGH", "HIGH_TSG"),
                  padfoot_genes = c("EWSR1 (intron7), ATF1 (intron3)",
                                    "ATF1 (intron3), EWSR1 (intron7)", NA, "MACROD2",
                                    "RB1 (exon3)"))
  f = data.table(gene = c("EWSR1–ATF1", "CDKN2A", "CDKN2A", "KMT2D", "MYC"),
                 genes = c("EWSR1,ATF1", "CDKN2A", "CDKN2A", "KMT2D", "MYC"),
                 type = c("SV", "SV", "CNA", "small variant", "SV"),
                 tier = c(1L, 2L, 1L, 1L, 3L),
                 panels = c("sarcoma", "sarcoma,lymphoid", "lymphoid", "lymphoid", "lymphoid"),
                 alteration = c("EWSR1–ATF1 translocation chr12–chr22 (SAVANA, Severus)",
                                "CDKN2A deletion chr9:21.97–24.84 Mb (SAVANA)",
                                "homozygous deletion (CN 0, partial gene)", "p.R1*", "near"),
                 locus = c("chr12–chr22", "chr9:21.90–22.01 Mb", "chr9:21,967,752–21,995,301",
                           "chr12:49,020,000", "chr8:127.7 Mb"))
  r = reconplot_chromosomes(f, sv, ss)
  setkey(r, chrom)
  # chr3's call has confidence none, chr1's SV is not HIGH; small variants and tier 3 never select
  expect_setequal(r$chrom, c("chr7", "chr22", "chr12", "chr9", "chr13"))
  expect_true(r["chr7"]$always)
  # The reason kinds and the best chromothripsis tier drive the figure selector
  expect_equal(r["chr7"]$reasons, "chromothripsis call (HC2,HC3)")
  expect_equal(r["chr7"]$kinds, "chromothripsis")
  expect_equal(r["chr7"]$ss_tier, 2L)
  expect_equal(r["chr7"]$priority, 1L)
  expect_equal(r["chr22"]$kinds, "padfoot,finding")
  expect_equal(r["chr9"]$priority, 3L)
  expect_true(r["chr13"]$always)
  expect_equal(r["chr13"]$reasons, "Padfoot HIGH_TSG: RB1")
  expect_true(r["chr22"]$always)
  # One Padfoot reason per rating, symbols only, mates collapsed; alterations cut at the locus
  expect_equal(r["chr22"]$reasons,
               "Padfoot HIGH_ONCO: EWSR1, ATF1 · EWSR1–ATF1 translocation (tier 1)")
  expect_equal(r["chr9"]$reasons,
               "CDKN2A deletion (tier 2) · CDKN2A homozygous deletion (tier 1)")
  # chr9 is list-dependent; its lists are the union of both findings
  expect_false(r["chr9"]$always)
  expect_setequal(strsplit(r["chr9"]$panels, ",")[[1]], c("sarcoma", "lymphoid"))
  expect_equal(r["chr9"]$genes, "CDKN2A")
  # An always-shown chromosome keeps its finding's lists: the selector can untick Padfoot
  expect_equal(r["chr22"]$panels, "sarcoma")
  expect_true(is.na(r["chr22"]$ss_tier))
  expect_equal(nrow(reconplot_chromosomes()), 0)
})

test_that("ReConPlot reasons are capped", {
  f = data.table(gene = paste0("G", 1:5), genes = paste0("G", 1:5), type = "CNA", tier = 1L,
                 panels = "a", alteration = "amplification", locus = "chr2:1–2")
  r = reconplot_chromosomes(f)
  expect_match(r$reasons, "2 more$")
})

test_that("the slim-mode cap keeps the best-ranked chromosomes", {
  sel = data.table(chrom = c("chr1", "chr2", "chr3", "chr4", "chr5"),
                   priority = c(4L, 3L, 1L, 2L, 1L), ss_tier = c(NA, NA, 3L, NA, 1L))
  r = reconplot_cap(sel, 3L, paste0("chr", 1:22))
  # chromothripsis HC1 before HC3, then Padfoot; findings dropped
  expect_equal(r$kept$chrom, c("chr5", "chr3", "chr4"))
  expect_equal(r$dropped$chrom, c("chr2", "chr1"))
  expect_equal(nrow(reconplot_cap(sel, 10L)$dropped), 0)
  expect_equal(nrow(reconplot_cap(reconplot_chromosomes())$kept), 0)
})

test_that("a whitelist-rescued Padfoot HIGH_ONCO call neither selects nor outranks a finding", {
  sv = data.table(chrom_a = c("chr2", "chr4"), chrom_b = c("chr2", "chr5"),
                  padfoot_impact = c("HIGH_ONCO", "HIGH_ONCO"), padfoot_genes = c("ALK", "TERT"),
                  wl_rescue = c("WL", NA))
  f = data.table(gene = "MYC", genes = "MYC", type = "SV", tier = 1L, panels = "lymphoid",
                 alteration = "MYC translocation", locus = "chr8–chr14")
  r = reconplot_chromosomes(f, sv)
  expect_false("chr2" %in% r$chrom)
  expect_setequal(r$chrom, c("chr4", "chr5", "chr8", "chr14"))
  # Under a cap of 3 the tier-1 finding keeps a slot; only Padfoot of the PASS call outranks it
  kept = reconplot_cap(r, 3L, paste0("chr", 1:22))$kept$chrom
  expect_equal(kept, c("chr4", "chr5", "chr8"))
})

test_that("ReConPlot chromosomes: an HC-tiered and an untiered chromothripsis call together", {
  ss = data.table(chrom = c("X", "7", "7"), confidence = c("high", "low", "low"),
                  criteria = c("HC1", "", NA))
  r = reconplot_chromosomes(shatterseek_high = ss)
  setkey(r, chrom)
  expect_equal(r["chrX"]$ss_tier, 1L)
  expect_true(is.na(r["chr7"]$ss_tier))
  expect_equal(r["chr7"]$reasons, "chromothripsis call")
  expect_type(r$ss_tier, "integer")
})

test_that("only chromothripsis figures are shown on load; a mixed figure counts", {
  expect_equal(RECONPLOT_DEFAULT_KINDS, "chromothripsis")
  expect_equal(reconplot_kind_shown(c("chromothripsis", "padfoot", "finding", "padfoot,chromothripsis",
                                      "padfoot,finding")),
               c(TRUE, FALSE, FALSE, TRUE, FALSE))
  expect_equal(reconplot_kind_shown(c("padfoot", "finding"), on = c("chromothripsis", "padfoot")),
               c(TRUE, FALSE))
})

test_that("the nothing-shown note names the unticked kinds and how to show them", {
  kinds  = c("padfoot", "padfoot,finding", "finding")
  panels = c("", "lymphoid", "sarcoma")
  # No list ticked (--gene-panel none): the key findings need their list, not just the reason
  note = reconplot_hidden_note(kinds, panels)
  expect_match(note, "Not ticked: 2 figures with a Padfoot cancer-gene rating. Tick a reason", fixed = TRUE)
  expect_match(note, "2 figures with a tier 1–2 key finding of a gene list that is not ticked: tick the list and the key-finding reason to show them.",
               fixed = TRUE)
  # One list ticked: its finding counts behind the reason, the other still needs its list
  note = reconplot_hidden_note(kinds, panels, lists = "lymphoid")
  expect_match(note, "2 figures with a Padfoot cancer-gene rating; 1 figure with a tier 1–2 key finding. Tick",
               fixed = TRUE)
  expect_match(note, "1 figure with a tier 1–2 key finding of a gene list that is not ticked: tick the list and the key-finding reason to show it.",
               fixed = TRUE)
  # Reason ticked, list not: only the list is asked for
  expect_equal(reconplot_hidden_note("finding", "sarcoma", on = c("chromothripsis", "finding")),
               paste("No figure matches the ticked reasons, ShatterSeek tier and gene list(s).",
                     "1 figure with a tier 1–2 key finding of a gene list that is not ticked: tick the list to show it."))
  expect_equal(reconplot_hidden_note("finding", "sarcoma", lists = "sarcoma"),
               paste("No figure matches the ticked reasons, ShatterSeek tier and gene list(s).",
                     "Not ticked: 1 figure with a tier 1–2 key finding. Tick a reason under \u201cShow figures for\u201d above to show its figures."))
  # Nothing hidden by a tickbox or a list: lists or the tier filter it out
  expect_match(reconplot_hidden_note("chromothripsis"), "Tick a list or a reason to show its chromosomes.", fixed = TRUE)
  expect_false(grepl("Not ticked", reconplot_hidden_note("padfoot", on = c("chromothripsis", "padfoot"))))
})
