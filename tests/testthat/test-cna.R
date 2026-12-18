# Copy number (R/sections/cna.R + parsers in R/parse_ascat.R). Fixtures in tests/fixtures/cna/
# are hand-made in the formats Wakhan 0.5, ASCAT and SAVANA write (checked against pilot15).
cna_fx = file.path(repo_root, "tests", "fixtures", "cna")
cna_fx_path = function(...) file.path(cna_fx, ...)

# A panel as load_gene_panel() builds it (only the fields cna.R reads)
fake_panel = function(genes, chrom = character(0), start = integer(0), end = integer(0),
                      coord_genes = character(0), role_gene = character(0), role = character(0)) {
  list(name = "p", genes = genes, has_coords = length(chrom) > 0,
       all_chrom = chrom, all_start = as.integer(start), all_end = as.integer(end),
       all_gene = coord_genes, role_gene = role_gene, role = role)
}

seg_dt = function(chrom, start, end, a, b) {
  dt = data.table(chrom = chrom, start = as.numeric(start), end = as.numeric(end),
                  cn_a = as.numeric(a), cn_b = as.numeric(b))
  dt[, `:=`(total = cn_a + cn_b, minor = pmin(cn_a, cn_b), conf = NA_real_,
            sv_ids = NA_character_, conf_a = NA_real_, conf_b = NA_real_)]
  dt
}

# A fresh directory removed when the calling test ends, so no CN fixture is left in the shared
# tempdir() (withr ships with testthat)
cna_tempdir = function(name, envir = parent.frame(2)) {
  root = tempfile("cna")
  d = file.path(root, name)
  dir.create(d, recursive = TRUE)
  withr::defer(unlink(root, recursive = TRUE), envir = envir)
  d
}

# Lay the fixtures out as a sample directory: `mode` "copy" (real output dir, solution_rank_1
# a symlinked DIRECTORY onto the real solution dir, as Wakhan writes it) or "staged" (the
# pipeline's report task: every file an individual symlink, no directories linked)
# `savana` lays out every SAVANA file named in `savana_files`
make_sample_dir = function(mode = c("copy", "staged"), wakhan = TRUE, ascat = TRUE, savana = TRUE,
                           savana_files = c("fitted", "ranked", "segments")) {
  mode = match.arg(mode)
  d = cna_tempdir("S1")
  put = function(src, dst, link = FALSE) {
    dir.create(dirname(file.path(d, dst)), recursive = TRUE, showWarnings = FALSE)
    if (link) file.symlink(src, file.path(d, dst)) else file.copy(src, file.path(d, dst))
  }
  if (wakhan) {
    if (mode == "copy") {
      real = "wakhan/solution_2.02_0.57_0.92"
      put(cna_fx_path("wakhan/solution_rank_1/integer_profile.bed"), file.path(real, "integer_profile.bed"))
      put(cna_fx_path("wakhan/solution_rank_1/genes/genes_copynumber_states.bed"),
          file.path(real, "genes/genes_copynumber_states.bed"))
      file.symlink("solution_2.02_0.57_0.92", file.path(d, "wakhan", "solution_rank_1"))
      put(cna_fx_path("wakhan/solutions_ranks.tsv"), "wakhan/solutions_ranks.tsv")
    } else {
      for (f in c("solutions_ranks.tsv", "solution_rank_1/integer_profile.bed",
                  "solution_rank_1/genes/genes_copynumber_states.bed"))
        put(cna_fx_path("wakhan", f), file.path("wakhan", f), link = TRUE)
    }
  }
  if (ascat) for (f in c("S1.segments_raw.txt", "S1.purityploidy.txt", "S1.metrics.txt"))
    put(cna_fx_path("ascat", f), if (mode == "copy") file.path("ascat", f) else f, link = mode == "staged")
  sv_files = c(fitted = "S1_fitted_purity_ploidy.tsv", ranked = "S1_ranked_solutions.tsv",
               segments = "S1_segmented_absolute_copy_number.tsv")
  if (savana) for (f in sv_files[savana_files])
    put(cna_fx_path(f), file.path("variants/savana", f), link = mode == "staged")
  d
}

cna_ctx = function(sex = "female", panels = list()) {
  list(sample_id = "S1", reference = "t2t", sex = sex, all_panels = panels, embed = "slim",
       chromosomes = chromosomes_for_sex(sex),
       chrom_lens = setNames(rep(5e6, 24), c(paste0("chr", 1:22), "chrX", "chrY")))
}

test_that("cna_call_label labels every call level, NA and an unknown token", {
  expect_setequal(names(CNA_CALL_LABELS), CNA_CALL_LEVELS)
  expect_equal(cna_call_label(CNA_CALL_LEVELS),
               c("amplification", "homozygous deletion", "deep loss", "loss",
                 "gain", "neutral"))
  expect_equal(cna_call_label(NA), "no segment")
  expect_equal(cna_call_label(c("loss", NA, "weird")), c("loss", "no segment", "weird"))
  # A deep loss is labelled by the copies left; only it reads the CN
  expect_equal(cna_call_label(c("deep loss", "deep loss", "deep loss", "loss", "homozygous deletion"),
                              c(1, 2, NA, 1, 0)),
               c("loss to 1 copy", "loss to 2 copies", "deep loss", "loss", "homozygous deletion"))
  # Number follows the printed CN: 1.0004 prints as 1, 1.5 does not
  expect_equal(cna_call_label(c("deep loss", "deep loss"), c(1.0004, 1.5)), c("loss to 1 copy", "loss to 1.5 copies"))
  expect_null(names(cna_call_label(c("gain", "loss"))))
  expect_equal(cna_call_label(character(0)), character(0))
})

test_that("cna_call applies the COSMIC thresholds on both sides of ploidy 2.7", {
  # ploidy 2: amp >= 5, homdel == 0, else vs expected 2
  low = cna_call(total = c(0, 1, 2, 3, 4, 5, 12), minor = 1, ploidy = 2, expected = 2)
  expect_equal(low$call, c("homozygous deletion", "loss", "neutral", "gain", "gain",
                           "amplification", "amplification"))
  # exactly at the split still counts as the low side
  expect_equal(cna_call(5, 1, 2.7, 3)$call, "amplification")
  # ploidy 4: amp >= 9, deletion < 4 - 2.7 = 1.3: CN 0 is homozygous, CN 1 a deep loss (REP-7)
  high = cna_call(total = c(0, 1, 2, 3, 4, 5, 8, 9), minor = 1, ploidy = 4, expected = 4)
  expect_equal(high$call, c("homozygous deletion", "deep loss", "loss", "loss",
                            "neutral", "gain", "gain", "amplification"))
  # From ploidy 4.71 the threshold fires with two copies left
  p5 = cna_call(total = c(0, 1, 2, 3), minor = 1, ploidy = 5, expected = 5)
  expect_equal(p5$call, c("homozygous deletion", "deep loss", "deep loss", "loss"))
  expect_equal(cna_call_label(p5$call, c(0, 1, 2, 3)),
               c("homozygous deletion", "loss to 1 copy", "loss to 2 copies", "loss"))
  expect_true(is.na(cna_call(NA, 1, 2, 2)$call))
  expect_true(is.na(cna_call(2, 1, NA, 2)$call))
})

test_that("LOH needs a missing minor allele on a non-zero segment where two are expected", {
  r = cna_call(total = c(2, 0, 1, 1), minor = c(0, 0, 0, 0), ploidy = 2, expected = c(2, 2, 2, 1))
  expect_equal(r$loh, c(TRUE, FALSE, TRUE, FALSE))
  expect_equal(r$call, c("neutral", "homozygous deletion", "loss", "neutral"))
})

test_that("expected CN is halved on chrX/chrY in a male only", {
  expect_equal(cna_expected_cn(c("chr1", "chrX", "chrY"), 2.02, "male"), c(2, 1, 1))
  expect_equal(cna_expected_cn(c("chr1", "chrX"), 2.02, "female"), c(2, 2))
  expect_equal(cna_expected_cn(c("chr1", "chrX"), 3.94, "male"), c(4, 2))
  # One X copy in a male is neutral, in a female a loss
  segs = seg_dt("chrX", 1, 1e6, 1, 0)
  p = list(x = fake_panel("GX", "chrX", 100, 200, "GX"))
  m = cna_gene_calls(segs, p, 2, "male", "ascat")$genes
  f = cna_gene_calls(segs, p, 2, "female", "ascat")$genes
  expect_equal(m$call, "neutral"); expect_false(m$loh); expect_equal(m$expected, 1)
  expect_equal(f$call, "loss");    expect_true(f$loh)
})

test_that("a gene spanning several segments is judged on its extremes and flagged partial", {
  segs = seg_dt(c("chr1", "chr1", "chr1"), c(1, 1001, 2001), c(1000, 2000, 3000),
                c(1, 4, 1), c(1, 2, 0))
  p = list(lym = fake_panel(c("SPAN", "ONE", "GAP"), c("chr1", "chr1", "chr2"),
                            c(500, 100, 10), c(2500, 200, 20), c("SPAN", "ONE", "GAP"),
                            role_gene = "SPAN", role = "oncogene"))
  g = cna_gene_calls(segs, p, ploidy = 2, sex = "female", source = "wakhan")$genes
  setkey(g, gene)
  expect_equal(g["SPAN"]$call, "amplification")   # max_cn 6
  expect_equal(g["SPAN"]$min_cn, 1); expect_equal(g["SPAN"]$max_cn, 6)
  expect_equal(g["SPAN"]$n_segments, 3L)
  expect_true(g["SPAN"]$partial)
  expect_true(g["SPAN"]$loh)                       # the 1/0 segment
  expect_equal(g["SPAN"]$role, "oncogene")
  expect_equal(g["ONE"]$call, "neutral"); expect_false(g["ONE"]$partial)
  expect_true(is.na(g["ONE"]$role))
  # A gene in a gap keeps its row with no call
  expect_true(is.na(g["GAP"]$call)); expect_equal(g["GAP"]$n_segments, 0L)
  expect_equal(unique(g$source), "wakhan")
  expect_equal(names(g), names(.empty_cna_genes()))
})

test_that("ASCAT segments with bare contigs are chr-prefixed and uncapped", {
  s = parse_ascat_integer_segments(cna_fx_path("ascat", "S1.segments_raw.txt"))
  expect_equal(s$chrom, c("chr1", "chr1", "chr2", "chrX"))
  expect_equal(s$total, c(2, 6, 1, 1))          # not capped at 4 like parse_ascat_segments()
  expect_equal(s$minor, c(1, 2, 0, 0))
  expect_equal(names(s), names(.empty_cn_segments()))
  expect_null(parse_ascat_integer_segments(NULL))
  expect_null(parse_ascat_integer_segments(tempfile()))
  m = parse_ascat_metrics(cna_fx_path("ascat", "S1.metrics.txt"))
  expect_equal(m$wgd, 1); expect_equal(m$loh, 0.12); expect_equal(m$gi, 0.3)
})

test_that("an empty or column-less ASCAT/Wakhan table reads as absent instead of aborting the render", {
  d = cna_tempdir("ascat_bad")
  empty = file.path(d, "S.segments_raw.txt"); file.create(empty)
  nocols = file.path(d, "S.other.txt"); writeLines(c("foo\tbar", "1\t2"), nocols)
  hdr_only = file.path(d, "S.hdr.txt")
  writeLines("sample\tchr\tstartpos\tendpos\tnMajor\tnMinor\tnAraw\tnBraw", hdr_only)

  expect_null(parse_ascat_segments(empty))
  expect_null(parse_ascat_segments(nocols))
  expect_null(parse_ascat_integer_segments(empty))
  expect_null(parse_ascat_integer_segments(nocols))
  expect_equal(nrow(parse_ascat_integer_segments(hdr_only)), 0L)   # read fine, nothing in it

  na_pp = list(purity = NA_real_, ploidy = NA_real_)
  expect_identical(parse_ascat_purityploidy(empty), na_pp)
  expect_identical(parse_ascat_purityploidy(nocols), na_pp)
  pp = file.path(d, "S.purityploidy.txt"); writeLines(c("Ploidy", "2.1"), pp)
  expect_identical(parse_ascat_purityploidy(pp), list(purity = NA_real_, ploidy = 2.1))

  expect_null(parse_wakhan_solutions(empty))
  expect_null(parse_wakhan_solutions(nocols))

  # The fixtures still read as before
  expect_equal(parse_ascat_purityploidy(cna_fx_path("ascat", "S1.purityploidy.txt")),
               list(purity = 0.81, ploidy = 2.1))
  s = parse_ascat_segments(cna_fx_path("ascat", "S1.segments_raw.txt"))
  expect_true(all(c("total_cn", "major_cn", "minor_cn") %in% names(s)))
  expect_equal(s$chr[1], "chr1")
  expect_equal(parse_wakhan_solutions(cna_fx_path("wakhan", "solutions_ranks.tsv"))$solution_rank[1], 1L)
})

test_that("one male test: male / XY / M in any case and spacing; NULL and NA are not male", {
  expect_true(all(vapply(c("male", "XY", "M", " Male ", "xy"), is_male, logical(1))))
  expect_false(any(vapply(list("female", "XX", "F", "", NA, NA_character_, NULL, character(0)),
                          is_male, logical(1))))
  expect_true("chrY" %in% chromosomes_for_sex("M"))
  expect_false("chrY" %in% chromosomes_for_sex(NULL))
  expect_false("chrY" %in% chromosomes_for_sex(NA))
  expect_equal(cna_expected_cn(c("chr1", "chrX"), 2, " XY "), c(2, 1))
})

test_that("integer_profile.bed takes its header from the LAST # line", {
  s = parse_wakhan_integer_profile(cna_fx_path("wakhan", "solution_rank_1", "integer_profile.bed"))
  expect_equal(nrow(s), 5)
  expect_equal(s$chrom[1:3], rep("chr1", 3))
  expect_equal(s$cn_a, c(1, 3, 0, 1, 1)); expect_equal(s$cn_b, c(1, 3, 0, 0, 0))
  expect_equal(s$total, c(2, 6, 0, 1, 1))
  expect_equal(s$conf[2], 0.81)
  expect_equal(s$sv_ids[2], "severus_DUP1;severus_DEL2")
  expect_true(is.na(s$sv_ids[3]))               # empty trailing column
  raw = read_hash_header_table(cna_fx_path("wakhan", "solution_rank_1", "integer_profile.bed"))
  expect_equal(names(raw)[1], "chr")
  expect_null(parse_wakhan_integer_profile(tempfile()))
})

test_that("Wakhan gene rows with implausible states are dropped and counted", {
  g = parse_wakhan_genes(cna_fx_path("wakhan", "solution_rank_1", "genes", "genes_copynumber_states.bed"),
                         CNA_MAX_PLAUSIBLE_CN)
  expect_equal(g$n_dropped, 1L)
  expect_equal(sort(g$genes$gene), c("OTHER", "PANELONLY"))
  expect_equal(g$genes[gene == "PANELONLY"]$total, 4)
})

test_that("WGD and LOH fraction are length-weighted over the autosomes", {
  # 60% of autosomal length with major >= 2, 25% LOH; chrX ignored
  segs = seg_dt(c("chr1", "chr2", "chr3", "chrX"), c(1, 1, 1, 1), c(600, 150, 250, 10000),
                c(2, 1, 1, 0), c(2, 0, 1, 0))
  g = cna_genome_metrics(segs)
  expect_true(g$wgd)
  expect_equal(g$major2_fraction, 0.6)
  expect_equal(g$loh_fraction, 0.15)
  segs2 = seg_dt(c("chr1", "chr2"), c(1, 1), c(400, 600), c(2, 1), c(1, 1))
  expect_false(cna_genome_metrics(segs2)$wgd)
  expect_true(is.na(cna_genome_metrics(NULL)$wgd))
})

test_that("Wakhan is preferred for segments and purity; every source is listed", {
  d = make_sample_dir("copy")
  inp = cna_locate(d, "S1")
  expect_match(inp$ascat_metrics, "S1\\.metrics\\.txt$")
  p = list(lym = fake_panel(c("FOCAL", "PANELONLY", "NOWHERE"), "chr1", 1200000, 1300000, "FOCAL"))
  x = cna_parse(inp, list(), cna_ctx(panels = p))
  expect_equal(x$source, "wakhan")
  expect_equal(x$purity, 0.57); expect_equal(x$ploidy, 2.02)
  expect_equal(x$purity_by_source$source, c("wakhan", "ascat", "savana"))
  expect_equal(x$purity_by_source$used, c(TRUE, FALSE, FALSE))
  expect_equal(x$purity_by_source[source == "savana"]$purity, 0.47)   # rank 1, not row 1
  expect_equal(x$purity_by_source[source == "ascat"]$purity, 0.81)
  expect_equal(nrow(x$segments), 5)
  expect_equal(x$genome$ascat_wgd, 1)
  expect_equal(x$wakhan_genes_dropped, 1L)
  setkey(x$genes, gene)
  expect_equal(x$genes["FOCAL"]$call, "amplification")
  # Symbol-only panel gene: called from Wakhan's gene file; a gene in neither has no row
  expect_equal(x$genes["PANELONLY"]$source, "wakhan-genes")
  expect_equal(x$genes["PANELONLY"]$call, "gain")
  expect_false("NOWHERE" %in% x$genes$gene)
  expect_length(x$profiles, 1)
  expect_equal(x$solutions$solution_rank, c(1L, 2L))
})

test_that("ASCAT supplies segments and purity when Wakhan is absent", {
  d = make_sample_dir("copy", wakhan = FALSE, savana = FALSE)
  inp = cna_locate(d, "S1")
  expect_true(is.na(inp$wakhan$dir))
  p = list(lym = fake_panel("FOCAL", "chr1", 1200000, 1300000, "FOCAL"))
  x = cna_parse(inp, list(), cna_ctx(panels = p))
  expect_equal(x$source, "ascat")
  expect_equal(x$purity, 0.81); expect_equal(x$ploidy, 2.1)
  expect_equal(x$purity_by_source$source, "ascat")
  expect_equal(x$genes$call, "amplification")
  expect_equal(x$genes$source, "ascat")
  expect_equal(nrow(x$wakhan_genes), 0)
  expect_length(x$profiles, 0)
})

test_that("nothing found returns NULL; panels without coordinates are reported", {
  d = cna_tempdir("empty", envir = environment())
  expect_null(cna_parse(cna_locate(d, "S1"), list(), cna_ctx()))
  d2 = make_sample_dir("copy", wakhan = FALSE, savana = FALSE)
  x = cna_parse(cna_locate(d2, "S1"), list(), cna_ctx(panels = list(sym = fake_panel(c("A", "B")))))
  expect_equal(x$panels_without_coords, "sym")
  expect_equal(nrow(x$genes), 0)
})

test_that("discovery works in the pipeline-staged layout of individually symlinked files", {
  d = make_sample_dir("staged")
  expect_true(nzchar(Sys.readlink(file.path(d, "wakhan", "solution_rank_1", "integer_profile.bed"))))
  inp = cna_locate(d, "S1")
  expect_match(inp$wakhan$profiles[[1]]$bed, "solution_rank_1/integer_profile.bed$")
  expect_match(inp$wakhan$profiles[[1]]$genes, "genes_copynumber_states.bed$")
  expect_true(is.na(inp$wakhan$heatmap))
  expect_match(inp$ascat_segments, "S1\\.segments_raw\\.txt$")
  expect_match(inp$ascat_metrics, "S1\\.metrics\\.txt$")
  x = cna_parse(inp, list(), cna_ctx())
  expect_equal(x$source, "wakhan")
  expect_equal(nrow(x$segments), 5)
  # The rank-2 solution is listed but has no profile in the staged layout
  expect_length(x$profiles, 1)
})

test_that("a symlinked solution_rank_1 directory is found by literal lookup", {
  d = make_sample_dir("copy")
  expect_true(nzchar(Sys.readlink(file.path(d, "wakhan", "solution_rank_1"))))
  hit = locate_wakhan_solution_file(file.path(d, "wakhan"), 1, "solution_2.02_0.57_0.92",
                                    "integer_profile.bed")
  expect_match(hit, "solution_rank_1/integer_profile.bed$")
  # Falls back to repository_name when the rank link is missing
  unlink(file.path(d, "wakhan", "solution_rank_1"))
  hit = locate_wakhan_solution_file(file.path(d, "wakhan"), 1, "solution_2.02_0.57_0.92",
                                    "integer_profile.bed")
  expect_match(hit, "solution_2.02_0.57_0.92/integer_profile.bed$")
  expect_null(locate_wakhan_solution_file(file.path(d, "wakhan"), 2, NA, "integer_profile.bed"))
})

test_that("Wakhan segments without a solutions table get an estimated ploidy", {
  d = make_sample_dir("staged", ascat = FALSE, savana = FALSE)
  unlink(file.path(d, "wakhan", "solutions_ranks.tsv"))
  x = cna_parse(cna_locate(d, "S1"), list(), cna_ctx())
  expect_equal(x$source, "wakhan")
  expect_true(x$ploidy_estimated)
  expect_true(is.na(x$purity))
  expect_equal(x$ploidy, round((2 * 1e6 + 6 * 1e6 + 0 + 1 * 5e6) / 8e6, 2))
})

test_that("the profile plot builds from segments and is NULL when there are none", {
  s = parse_wakhan_integer_profile(cna_fx_path("wakhan", "solution_rank_1", "integer_profile.bed"))
  p = cna_profile_plot(s, chromosomes_for_sex("female"),
                       setNames(rep(5e6, 23), c(paste0("chr", 1:22), "chrX")))
  expect_s3_class(p, "ggplot")
  expect_null(cna_profile_plot(.empty_cn_segments(), "chr1", c(chr1 = 1e6)))
  expect_null(cna_profile_plot(NULL, "chr1", c(chr1 = 1e6)))
})

test_that("the circos copy-number ring follows the CN section's source (REP-8)", {
  wk = list(source = "wakhan", segments = data.table(
    chrom = c("chr1", "chr2", "chr3"), start = c(1, 1, 1), end = c(100, 200, 300),
    cn_a = c(1, 5, NA), cn_b = c(3, 2, NA), total = c(4, 7, NA), minor = c(1, 2, NA)))
  r = circos_cn_segments(wk, ascat_segments = data.table(chr = "chr9"))
  expect_equal(r$source, "wakhan")
  expect_equal(r$segments$chr, c("chr1", "chr2"))           # a segment without a total is not drawn
  expect_equal(r$segments$major_cn, c(3, 4))                 # higher haplotype, capped at 4
  expect_equal(r$segments$minor_cn, c(1, 2))
  expect_equal(r$segments$total_cn, c(4, 4))
  # The same rows uncapped, for the zoom
  expect_equal(r$uncapped$chrom, c("chr1", "chr2"))
  expect_equal(r$uncapped$major, c(3, 5))
  expect_equal(r$uncapped$minor, c(1, 2))
  expect_equal(r$uncapped$total, c(4, 7))
  expect_null(circos_cn_segments(NULL, data.table(chr = "chr9"))$uncapped)
  # skip_ascat: Wakhan still draws a ring; no CN section at all: ASCAT's own segments, else nothing
  expect_equal(circos_cn_segments(NULL, data.table(chr = "chr9"))$source, "ascat")
  expect_null(circos_cn_segments(NULL, NULL))
  expect_null(circos_cn_segments(list(source = NA_character_, segments = data.table()), NULL))
})

test_that("a symbol-only list takes gene spans from another list before Wakhan's file (REP-9)", {
  segs = seg_dt(c("chr9", "chr3"), c(21e6, 160e6), c(23e6, 190e6), c(0, 2), c(0, 1))
  builtin = fake_panel(c("CDKN2A", "PIK3CA"), c("chr9", "chr3"), c(21967752, 179148114),
                       c(21995301, 179240093), c("CDKN2A", "PIK3CA"))
  custom = fake_panel(c("cdkn2a", "PIK3CA", "ONLYWAKHAN", "NOWHERE"))
  wg = data.table(chrom = "chr5", start = 1e6, end = 2e7, gene = "ONLYWAKHAN",
                  hp1_state = 2, hp2_state = 2, total = 4, minor = 2)
  g = cna_gene_calls(segs, list(sarcoma = builtin, mine = custom), ploidy = 2, sex = "female",
                     source = "wakhan", wakhan_genes = wg)$genes[panel == "mine"]
  setkey(g, gene)
  # The list's own spelling, the builtin's span, called on the segments like any coordinate row
  expect_equal(g["cdkn2a"]$call, "homozygous deletion")
  expect_equal(g["cdkn2a"]$start, 21967752)
  expect_equal(g["cdkn2a"]$span_from, "sarcoma")
  expect_equal(g["PIK3CA"]$source, "wakhan")
  # Only what no list places falls back to Wakhan's file, labelled as a segment
  expect_equal(g["ONLYWAKHAN"]$source, "wakhan-genes")
  expect_equal(g["ONLYWAKHAN"]$span_from, "Wakhan segment")
  expect_false("NOWHERE" %in% g$gene)
  # A list's own coordinate rows carry no span_from
  b = cna_gene_calls(segs, list(sarcoma = builtin, mine = custom), 2, "female", "wakhan")$genes[panel == "sarcoma"]
  expect_true(all(is.na(b$span_from)))
})

test_that("the ASCAT tab says 'skipped' without claiming a failure", {
  none = ascat_missing_note(list(), "wakhan")
  expect_match(none, "ASCAT was skipped \\(--skip_ascat\\) or produced nothing")
  expect_match(none, "comes from Wakhan")
  expect_false(grepl("failed", none))
  expect_match(ascat_missing_note(list(ascat_segments = "x.segments_raw.txt"), "ascat"),
               "^ASCAT ran .* plots were not found\\.$")
})

test_that("purity disagreement compares each caller's top solution only", {
  # Fixtures: Wakhan rank 1 0.57 (rank 2 is 0.99), ASCAT 0.81, SAVANA rank 1 0.47 (row 1 is 0.52)
  x = cna_parse(cna_locate(make_sample_dir("staged"), "S1"), list(), cna_ctx())
  o = build_overview(NULL, list(cna = x), list(), NULL, NULL, list(), list())
  pc = o$purity_check
  expect_equal(pc$sources$source, c("wakhan", "ascat", "savana"))
  expect_equal(pc$sources$purity, c(0.57, 0.81, 0.47))
  expect_equal(pc$spread, 0.34)
  expect_true(pc$flag)
  expect_equal(pc$used, "wakhan")
  expect_equal(o$biomarkers$purity$status, "warn")
  # SAVANA and ASCAT skipped: one caller, no check
  x = cna_parse(cna_locate(make_sample_dir("staged", ascat = FALSE, savana = FALSE), "S1"),
                list(), cna_ctx())
  expect_null(build_overview(NULL, list(cna = x), list(), NULL, NULL, list(), list())$purity_check)
})

test_that("Wakhan builds without integer_profile.bed are read from bed_output/ HP_1 + HP_2", {
  d = cna_tempdir("S2")
  bo = file.path(d, "wakhan", "solution_1", "bed_output")
  dir.create(bo, recursive = TRUE)
  writeLines(c("repository_name\tdna_purity\tcell_purity\tploidy\tconfidence\tsolution_rank",
               "2.1_0.8_0.9\t0.85\t0.8\t2.1\t0.9\t1"), file.path(d, "wakhan", "solutions_ranks.tsv"))
  hp = function(n, states, cov) {
    f = file.path(bo, paste0("S2_2.1_0.8_0.9_copynumbers_segments_HP_", n, ".bed"))
    writeLines(c("#chr: chromosome number",
                 "#chr\tstart\tend\tcoverage\tcopynumber_state\tconfidence\tsvs_breakpoints_ids",
                 sprintf("chr1\t%d\t%d\t%s\t%s\t0.9\t[]", c(0L, 1001L), c(1000L, 5000L), cov, states)), f)
  }
  hp(1, c(1, 0), c("10.5", "0.0"))
  hp(2, c(2, 0), c("11.0", "0.0"))
  # A subclonal file beside them must not be picked
  file.copy(file.path(bo, "S2_2.1_0.8_0.9_copynumbers_segments_HP_1.bed"),
            file.path(bo, "S2_2.1_0.8_0.9_copynumbers_subclonal_segments_HP_1.bed"))

  inputs = cna_locate(d, "S2")
  expect_length(inputs$wakhan$profiles, 1L)
  expect_match(inputs$wakhan$profiles[[1]]$bed_hp2, "_copynumbers_segments_HP_2\\.bed$")
  # GAPG lies in the no-reads segment: "no segment", never a homozygous deletion
  p = list(p = fake_panel(c("KEPT", "GAPG"), c("chr1", "chr1"), c(100, 2000), c(200, 3000),
                          c("KEPT", "GAPG")))
  res = cna_parse(inputs, list(), list(sex = "female", all_panels = p))
  expect_equal(res$source, "wakhan")
  expect_equal(res$ploidy, 2.1)
  expect_equal(res$segments$total, c(3, NA))   # kept as a row, with no copy number
  expect_equal(res$segments$mask, c(NA, "zero coverage"))
  expect_equal(res$profiles[[1]]$n_zero_coverage, 1L)
  g = res$genes
  expect_equal(g[gene == "KEPT", call], "gain")
  expect_true(is.na(g[gene == "GAPG", call]))

  # Zero coverage is no data on and off the gap bands alike: no reads can neither confirm nor
  # refute a deletion
  for (n in 1:2) writeLines(c("#chr: chromosome number",
    "#chr\tstart\tend\tcoverage\tcopynumber_state\tconfidence\tsvs_breakpoints_ids",
    sprintf("chr1\t%d\t%d\t%s\t%s\t0.9\t[]", c(0L, 1001L, 6001L), c(1000L, 5000L, 9000L),
            c("10.5", "0.0", "0.0"), c(n, 0, 0))),
    file.path(bo, paste0("S2_2.1_0.8_0.9_copynumbers_segments_HP_", n, ".bed")))
  bands = data.frame(chrom = "chr1", start = c(0, 1000, 5500), end = c(1000, 5500, 20000),
                     name = c("p1", "p2", "p3"), stain = c("gneg", "acen", "gneg"))
  p$p = fake_panel(c("KEPT", "GAPG", "HOMDEL"), rep("chr1", 3), c(100, 2000, 7000), c(200, 3000, 8000),
                   c("KEPT", "GAPG", "HOMDEL"))
  res = cna_parse(cna_locate(d, "S2"), list(), list(sex = "female", all_panels = p, cytobands = bands))
  expect_equal(res$segments$total, c(3, NA, NA))
  expect_equal(res$profiles[[1]]$n_zero_coverage, 2L)
  g = res$genes
  expect_true(is.na(g[gene == "GAPG", call]))
  expect_true(is.na(g[gene == "HOMDEL", call]))
})

# ---- coverage support for Wakhan state-0 segments (issue #39) --------------------------------

# Replace the staged fixture's integer_profile.bed symlink with a file of `rows` (chr, start, end,
# hp1 coverage, hp1 state, hp1 conf, hp2 coverage, hp2 state, hp2 conf). The link is removed
# first so the repository fixture it points at is never written
write_staged_profile = function(d, rows) {
  f = file.path(d, "wakhan", "solution_rank_1", "integer_profile.bed")
  unlink(f)
  writeLines(c("#chr: chromosome number",
               "#chr\tstart\tend\thp1_coverage\thp1_copynumber_state\thp1_confidence\thp2_coverage\thp2_copynumber_state\thp2_confidence\tsvs_breakpoints_ids",
               paste0(rows, "\t")), f)
  f
}

# Fixture solution: purity 0.57, ploidy 2.02 -> a clonal HD keeps 2 * 0.43 / (0.57 * 2.02 + 0.86)
# = 0.428 of the autosomal median coverage (26 below), so state 0 is kept up to 1.5 x 0.428 x 26 =
# 16.7 and on a male chrX up to half that, 8.3
cov_rows = c(
  "chr1\t0\t999999\t13\t1\t0.9\t13\t1\t0.9",
  "chr1\t1000000\t1999999\t0\t0\t0.9\t0\t0\t0.9",      # zero coverage over the acen band
  "chr2\t0\t4999999\t13\t1\t0.9\t13\t1\t0.9",
  "chr3\t0\t999999\t0\t0\t0.9\t0\t0\t0.9",             # zero coverage off the gap bands
  "chr4\t0\t999999\t12\t0\t0.9\t12\t0\t0.9",           # state 0 at near-median coverage
  "chr5\t0\t999999\t5\t0\t0.9\t5\t0\t0.9",             # state 0 at the coverage a clonal HD leaves
  "chrX\t0\t999999\t5\t0\t0.9\t5\t0\t0.9")             # the same coverage on chrX
cov_bands = data.frame(chrom = "chr1", start = c(0, 1000000, 2000000), end = c(1000000, 2000000, 5000000),
                       name = c("p1", "p11", "q1"), stain = c("gneg", "acen", "gneg"))
cov_panel = list(p = fake_panel(c("GAPACEN", "ZEROOFF", "NEARMED", "TRUEHD", "XHD", "NORMAL"),
                                c("chr1", "chr3", "chr4", "chr5", "chrX", "chr2"),
                                c(1100000, rep(100000, 5)), c(1200000, rep(200000, 5)),
                                c("GAPACEN", "ZEROOFF", "NEARMED", "TRUEHD", "XHD", "NORMAL")))

test_that("the expected HD coverage fraction follows purity and ploidy, halved on a male chrX/chrY", {
  expect_equal(cna_hd_expected_fraction("chr1", 0.5, 2), 0.5)
  expect_equal(cna_hd_expected_fraction(c("chr1", "chrX", "chrY"), 0.5, 2, "male"), c(0.5, 0.25, 0.25))
  expect_equal(cna_hd_expected_fraction("chrX", 0.5, 2, "female"), 0.5)
  expect_equal(cna_hd_expected_fraction("chr1", 1, 3), 0)
  expect_true(is.na(cna_hd_expected_fraction("chr1", NA, 2)))
})

test_that("Wakhan coverage reaches the segments from integer_profile.bed and from the HP pair", {
  d = make_sample_dir("staged", ascat = FALSE, savana = FALSE)
  write_staged_profile(d, cov_rows)
  s = parse_wakhan_integer_profile(file.path(d, "wakhan", "solution_rank_1", "integer_profile.bed"))
  expect_equal(s$cov_a, c(13, 0, 13, 0, 12, 5, 5))
  expect_equal(s$cov_b, c(13, 0, 13, 0, 12, 5, 5))
  expect_equal(names(s), names(.empty_cn_segments()))
  # The repository fixture has coverage columns too, and its link target is untouched
  f = parse_wakhan_integer_profile(cna_fx_path("wakhan", "solution_rank_1", "integer_profile.bed"))
  expect_equal(f$cov_a, c(13.1, 40.2, 0.3, 13.0, 13.5))
  # ASCAT has no coverage
  a = parse_ascat_integer_segments(cna_fx_path("ascat", "S1.segments_raw.txt"))
  expect_true(all(is.na(a$cov_a)))
})

test_that("zero coverage is no data anywhere, and a state-0 segment needs coverage a deletion can have", {
  d = make_sample_dir("staged", ascat = FALSE, savana = FALSE)
  write_staged_profile(d, cov_rows)
  ctx = cna_ctx(panels = cov_panel); ctx$cytobands = cov_bands
  x = cna_parse(cna_locate(d, "S1"), list(), ctx)
  expect_equal(x$source, "wakhan")
  g = x$genes; setkey(g, gene)
  # Zero coverage on and off the gap bands: no segment, never a homozygous deletion
  expect_true(is.na(g["GAPACEN"]$call)); expect_equal(g["GAPACEN"]$n_segments, 0L)
  expect_true(is.na(g["ZEROOFF"]$call)); expect_equal(cna_call_label(g["ZEROOFF"]$call), "no segment")
  # State 0 at 24 of a median 26: masked, not called
  expect_true(is.na(g["NEARMED"]$call))
  # State 0 at 10: what a clonal HD leaves at purity 0.57
  expect_equal(g["TRUEHD"]$call, "homozygous deletion")
  expect_equal(g["XHD"]$call, "homozygous deletion")         # female: 10 <= 16.7
  expect_equal(g["NORMAL"]$call, "neutral")
  pr = x$profiles[[1]]
  expect_equal(pr$n_zero_coverage, 2L)
  expect_equal(pr$n_coverage_masked, 1L)
  expect_true(pr$coverage_check$applied)
  expect_equal(pr$coverage_check$median, 26)
  # Masked rows stay, with no copy number at all, so no consumer can read them as CN 0
  m = x$segments[!is.na(mask)]
  expect_equal(nrow(m), 3L)
  expect_true(all(is.na(m$total) & is.na(m$minor) & is.na(m$cn_a) & is.na(m$cn_b)))
  expect_setequal(m$mask, c("zero coverage", "zero coverage", "coverage"))
  # The genome metrics' autosomal denominator leaves them out: chr1 1 Mb + chr2 5 Mb + chr5 1 Mb
  expect_equal(x$genome$autosomal_bp, 7e6)
  # The circos ring and the profile plot draw none of them
  ring = circos_cn_segments(x)
  expect_equal(nrow(ring$segments), 4L)
  expect_false(any(ring$segments$chr %in% c("chr3", "chr4")))
  p = cna_profile_plot(x$segments, chromosomes_for_sex("female"),
                       setNames(rep(5e6, 23), c(paste0("chr", 1:22), "chrX")))
  expect_false(any(p$layers[[2]]$data$chrom %in% c("chr3", "chr4")))
})

test_that("a male chrX state-0 segment is held to half the expected coverage, except in a PAR", {
  d = make_sample_dir("staged", ascat = FALSE, savana = FALSE)
  # cov_rows' chrX:0-1 Mb is in T2T's PAR1 (two copies in a male); the same state 0 at 10 Mb is not
  write_staged_profile(d, c(cov_rows, "chrX\t10000000\t10999999\t5\t0\t0.9\t5\t0\t0.9"))
  panel = cov_panel
  panel$x = fake_panel("XNONPAR", "chrX", 10100000, 10200000, "XNONPAR")
  x = cna_parse(cna_locate(d, "S1"), list(), cna_ctx(sex = "male", panels = panel))
  g = x$genes; setkey(g, gene)
  expect_true(is.na(g["XNONPAR"]$call))                      # male, outside the PAR: 10 > 8.3
  expect_equal(g["XHD"]$call, "homozygous deletion")         # PAR1: 10 <= 16.7, as an autosome
  expect_equal(g["TRUEHD"]$call, "homozygous deletion")
  expect_equal(x$profiles[[1]]$n_coverage_masked, 2L)
  expect_equal(x$segments[chrom == "chrX"]$mask, c(NA, "coverage"))
})

test_that("the coverage floor and the PAR-aware expectation combine in cna_coverage_mask()", {
  # Median 40 (chr1). Purity 0.6, ploidy 2: a clonal HD keeps 40% -> limit 24 on an autosome or a
  # male's PAR, 12 on a male's non-PAR X; the 10% floor (4) is below both
  s = seg_dt(c("chr1", "chrX", "chrX"), c(1, 1e6, 2e7), c(1e7, 1.1e6, 2.1e7), c(10, 0, 0), c(10, 0, 0))
  s[, `:=`(cov_a = c(20, 9, 9), cov_b = c(20, 9, 9))]
  expect_equal(cna_coverage_mask(s, 0.6, 2, "male", "hg38")$mask, c(NA, NA, "coverage"))
  expect_equal(cna_coverage_mask(s, 0.6, 2, "male", "t2t")$mask, c(NA, NA, "coverage"))
  # Purity 0.97: the halved expectation (0.9x) is below the floor, so 3x on a male's X is kept
  s[, `:=`(cov_a = c(20, 1.5, 1.5), cov_b = c(20, 1.5, 1.5))]
  expect_equal(cna_coverage_mask(s, 0.97, 2, "male", "hg38")$mask, c(NA_character_, NA, NA))
})

test_that("a male's chrX/chrY deletion threshold is judged on half the ploidy", {
  # Ploidy 4: an autosome (and a female X) at CN 1 is below 4 - 2.7; a male X expects 2 copies
  # (ploidy 2 by the same rule), so CN 1 there is a loss and only CN 0 a deletion
  segs = seg_dt(c("chr1", "chrX", "chrX", "chrY"), c(1, 1e7, 2e7, 1e7), c(1e6, 1.1e7, 2.1e7, 1.1e7),
                c(1, 1, 0, 1), c(0, 0, 0, 0))
  p = list(p = fake_panel(c("AUTO", "XONE", "XZERO", "YONE"), segs$chrom, segs$start + 10, segs$start + 20,
                          c("AUTO", "XONE", "XZERO", "YONE")))
  m = cna_gene_calls(segs, p, 4, "male", "wakhan", reference = "hg38")$genes; setkey(m, gene)
  f = cna_gene_calls(segs[chrom != "chrY"], p, 4, "female", "wakhan", reference = "hg38")$genes; setkey(f, gene)
  expect_equal(m["AUTO"]$call, "deep loss")
  expect_equal(m["XONE"]$call, "loss");  expect_equal(m["XONE"]$expected, 2)
  expect_equal(m["YONE"]$call, "loss")
  expect_equal(m["XZERO"]$call, "homozygous deletion")
  expect_equal(f["XONE"]$call, "deep loss"); expect_equal(f["XZERO"]$call, "homozygous deletion")
  expect_equal(f["AUTO"]$call, "deep loss")
  # After a second doubling (ploidy 8) a male X expects 4: CN 1 is below 4 - 2.7 again
  expect_equal(cna_gene_calls(segs, p, 8, "male", "wakhan", reference = "hg38")$genes[gene == "XONE"]$call,
               "deep loss")
  # The scale only moves the deletion side; amplification keeps its absolute cut-offs
  expect_equal(cna_call(c(0, 1, 9), 0, 4, 2, scale = 0.5)$call,
               c("homozygous deletion", "loss", "amplification"))
  expect_equal(cna_call(c(0, 1, 9), 0, 4, 4)$call, cna_call(c(0, 1, 9), 0, 4, 4, scale = 1)$call)
  # A male's X at ploidy 4 with CN 0 the coverage of a deletion supports stays a deletion
  s = seg_dt(c("chr1", "chrX"), c(1, 1e7), c(1e7, 1.1e7), c(2, 0), c(2, 0))
  s[, `:=`(cov_a = c(20, 0.5), cov_b = c(20, 0.5))]
  expect_true(is.na(cna_coverage_mask(s, 0.6, 4, "male", "hg38")$mask[2]))
})

test_that("pseudoautosomal segments and genes count as two copies in a male, on hg38 and t2t", {
  # chrX:2.5 Mb is in PAR1 on hg38 (ends 2,781,479), outside it on t2t (ends 2,394,410)
  expect_equal(cna_expected_cn(c("chrX", "chrX"), 2, "male", c(1e6, 2.5e6), c(1.1e6, 2.6e6), "hg38"), c(2, 2))
  expect_equal(cna_expected_cn(c("chrX", "chrX"), 2, "male", c(1e6, 2.5e6), c(1.1e6, 2.6e6), "t2t"), c(2, 1))
  expect_equal(cna_expected_cn(c("chrY", "chrY"), 2, "male", c(1e6, 2e7), c(1.1e6, 2.1e7), "t2t"), c(2, 1))
  expect_equal(cna_expected_cn("chrX", 2, "female", 2e7, 2.1e7, "hg38"), 2)
  # No reference: every chrX/chrY interval is halved, as before
  expect_equal(cna_expected_cn("chrX", 2, "male", 1e6, 1.1e6), 1)
  expect_equal(cna_hd_expected_fraction(c("chrX", "chrX"), 0.5, 2, "male", c(1e6, 2.5e6), c(1.1e6, 2.6e6), "hg38"),
               c(0.5, 0.5))
  expect_equal(cna_hd_expected_fraction(c("chrX", "chrX"), 0.5, 2, "male", c(1e6, 2.5e6), c(1.1e6, 2.6e6), "t2t"),
               c(0.5, 0.25))
  # PAR2 on both references
  expect_equal(cna_expected_cn("chrX", 2, "male", 155800000, 155800100, "hg38"), 2)
  expect_equal(cna_expected_cn("chrX", 2, "male", 154000000, 154000100, "t2t"), 2)
  # A segment counts as PAR when at least half of it is: one clipping PAR1 stays hemizygous
  expect_equal(cna_hd_expected_fraction("chrX", 0.5, 2, "male", 2e6, 2e7, "hg38"), 0.25)
  # Gene calls: a PAR gene on one copy in a male is a loss, not neutral, but not LOH (PAR allele
  # ratios are as unreliable as its copy number); two copies are neutral
  for (ref in c("hg38", "t2t")) {
    segs = seg_dt(c("chrX", "chrX"), c(1, 2e7), c(1.5e6, 2.1e7), c(1, 1), c(0, 0))
    p = list(p = fake_panel(c("PARG", "XG1"), c("chrX", "chrX"), c(1e6, 2.05e7), c(1.01e6, 2.06e7), c("PARG", "XG1")))
    g = cna_gene_calls(segs, p, 2, "male", "wakhan", reference = ref)$genes; setkey(g, gene)
    expect_equal(g["PARG"]$call, "loss"); expect_false(g["PARG"]$loh); expect_equal(g["PARG"]$expected, 2)
    expect_equal(g["XG1"]$call, "neutral"); expect_false(g["XG1"]$loh)
  }
})

test_that("without a purity the coverage check does not fire, and says so", {
  d = make_sample_dir("staged", ascat = FALSE, savana = FALSE)
  write_staged_profile(d, cov_rows)
  unlink(file.path(d, "wakhan", "solutions_ranks.tsv"))
  x = cna_parse(cna_locate(d, "S1"), list(), cna_ctx(panels = cov_panel))
  expect_true(is.na(x$purity))
  # The estimated ploidy leaves the masked segments out: chr1 1 Mb + chr2 5 Mb at 2, chr4/chr5 at 0
  expect_equal(x$ploidy, round((2 * 1e6 + 2 * 5e6) / 8e6, 2))
  g = x$genes; setkey(g, gene)
  expect_equal(g["NEARMED"]$call, "homozygous deletion")    # called as before
  expect_true(is.na(g["ZEROOFF"]$call))                      # zero coverage is still no data
  cc = x$profiles[[1]]$coverage_check
  expect_false(cc$applied)
  expect_match(cc$reason, "purity")
  expect_equal(x$profiles[[1]]$n_coverage_masked, 0L)
  # Nor without coverage columns at all
  s = seg_dt(c("chr1", "chr2"), c(1, 1), c(1e6, 1e6), c(1, 0), c(1, 0))
  m = cna_coverage_mask(s, 0.5, 2)
  expect_false(m$applied); expect_match(m$reason, "coverage")
  expect_true(all(is.na(m$mask)))
  # Nor without a ploidy, nor without an autosomal median
  s[, `:=`(cov_a = c(10, 5), cov_b = c(10, 5))]
  expect_match(cna_coverage_mask(s, 0.5, NA)$reason, "ploidy")
  expect_true(cna_coverage_mask(s, 0.5, 2)$applied)
  s[, `:=`(chrom = c("chrX", "chrX"))]
  expect_match(cna_coverage_mask(s, 0.5, 2)$reason, "median")
})

test_that("the gene calls carry the length and lowest confidence of the segments behind the call", {
  segs = seg_dt(c("chr7", "chr7", "chr7"), c(1, 5001, 10001), c(5000, 10000, 2e6), c(1, 7, 1), c(1, 2, 1))
  segs[, conf := c(0.95, 0.43, 0.9)]
  p = list(p = fake_panel(c("FOCAL", "WIDE"), c("chr7", "chr7"), c(4000, 20000), c(6000, 30000),
                          c("FOCAL", "WIDE")))
  g = cna_gene_calls(segs, p, 2, "female", "wakhan")$genes; setkey(g, gene)
  expect_equal(g["FOCAL"]$call, "amplification")
  expect_equal(g["FOCAL"]$call_seg_bp, 5000)                 # the amplified segment, not the neutral one
  expect_equal(g["FOCAL"]$call_conf, 0.43)
  expect_equal(g["WIDE"]$call_seg_bp, 2e6 - 10000)
  # ASCAT carries no confidence
  a = cna_gene_calls(seg_dt("chr7", 1, 2e6, 6, 1), p, 2, "female", "ascat")$genes
  expect_true(all(is.na(a$call_conf)))
  expect_equal(a$call_seg_bp, c(2e6, 2e6))
})

test_that("a per-gene file row starting in a zero-coverage segment is masked", {
  d = make_sample_dir("staged", ascat = FALSE, savana = FALSE)
  write_staged_profile(d, c("chr1\t0\t999999\t13\t1\t0.9\t13\t1\t0.9",
                            "chr2\t0\t29999\t40\t3\t0.2\t40\t3\t0.9",
                            "chr5\t0\t999999\t0\t0\t0.9\t0\t0\t0.9"))
  gf = file.path(d, "wakhan", "solution_rank_1", "genes", "genes_copynumber_states.bed")
  unlink(gf)
  writeLines(c("#chr\tstart\tend\tgene\tactual_coverage_hp1\tactual_coverage_hp2\tadjusted_coverage_hp1\tadjusted_coverage_hp2\thp1_state\thp2_state",
               "chr5\t100\t200\tZEROGENE\t0\t0\t0\t0\t0\t0",
               "chr1\t100\t200\tFINE\t13\t13\t13\t13\t1\t1",
               "chr2\t100\t200\tAMPG\t40\t40\t40\t40\t3\t3"), gf)
  x = cna_parse(cna_locate(d, "S1"), list(), cna_ctx(panels = list(p = fake_panel(c("ZEROGENE", "FINE", "AMPG")))))
  g = x$genes; setkey(g, gene)
  expect_true(is.na(g["ZEROGENE"]$call)); expect_equal(g["ZEROGENE"]$n_segments, 0L)
  expect_equal(g["FINE"]$call, "neutral")
  # A gene-file row takes length and confidence from the profile segment under it, not NA
  expect_equal(g["FINE"]$call_conf, 0.9); expect_equal(g["FINE"]$call_seg_bp, 1e6)
  expect_equal(g["AMPG"]$call, "amplification")
  expect_equal(g["AMPG"]$call_conf, 0.2); expect_equal(g["AMPG"]$call_seg_bp, 30000)
  kf = kf_cna_rows(x, data.table(gene = character(), role = character()), "hg38")
  expect_equal(kf[gene == "AMPG"]$tier, 3L)
  expect_match(kf[gene == "AMPG"]$evidence, "confidence 0.2", fixed = TRUE)
})

# Wakhan's per-gene file with columns `cols` and rows `rows`, over the staged fixture's link
write_staged_genes = function(d, rows, cols = c("actual_coverage_hp1", "actual_coverage_hp2",
                                                  "adjusted_coverage_hp1", "adjusted_coverage_hp2")) {
  f = file.path(d, "wakhan", "solution_rank_1", "genes", "genes_copynumber_states.bed")
  unlink(f)
  writeLines(c(paste(c("#chr", "start", "end", "gene", cols, "hp1_state", "hp2_state"), collapse = "\t"), rows), f)
}

test_that("a per-gene file row is masked with the segment at its start, or on its own coverage", {
  d = make_sample_dir("staged", ascat = FALSE, savana = FALSE)
  write_staged_profile(d, c("chr1\t0\t999999\t13\t1\t0.9\t13\t1\t0.9",
                            "chr6\t0\t499999\t13\t1\t0.9\t13\t1\t0.9",
                            "chr6\t500000\t999999\t0\t0\t0.9\t0\t0\t0.9",
                            "chr6\t1000000\t1999999\t13\t1\t0.9\t13\t1\t0.9",
                            "chr8\t0\t999999\t5\t0\t0.9\t5\t0\t0.9"))
  # Wakhan's writer: each row's state is the state of the segment holding its start
  write_staged_genes(d, c("chr6\t400000\t600000\tPARTG\t13\t13\t13\t13\t1\t1",
                          "chr6\t900000\t1100000\tSTARTM\t0\t0\t0\t0\t0\t0",
                          "chr8\t100\t200\tNEARG\t12\t12\t0\t0\t0\t0",
                          "chr8\t300\t400\tHDG\t5\t5\t0\t0\t0\t0",
                          "chr8\t500\t600\tNOHET\t0\t0\t0\t0\t0\t0",
                          "chr1\t100\t200\tONNEUT\t12\t12\t13\t13\t0\t0"))
  p = list(p = fake_panel(c("PARTC", "PARTG", "STARTM", "NEARG", "HDG", "NOHET", "ONNEUT"), "chr6", 400000, 600000, "PARTC"))
  g = cna_parse(cna_locate(d, "S1"), list(), cna_ctx(panels = p))$genes; setkey(g, gene)
  # Running on into a zero-coverage segment: still called, as the coordinate gene over the same span is
  expect_equal(g["PARTC"]$call, "neutral")
  expect_equal(g["PARTG"]$call, g["PARTC"]$call)
  # Starting in it: the row's state is that segment's, so no call (never a homozygous deletion)
  expect_true(is.na(g["STARTM"]$call)); expect_equal(g["STARTM"]$n_segments, 0L)
  # State 0 on a kept state-0 segment: own coverage 24 of a median 26 is no deletion (limit 16.7), 10 is
  expect_true(is.na(g["NEARG"]$call)); expect_equal(g["NEARG"]$n_segments, 0L)
  expect_equal(g["HDG"]$call, "homozygous deletion")
  # Own coverage 0/0 is no phased hets, not no reads
  expect_equal(g["NOHET"]$call, "homozygous deletion")
  # The coverage rule reads the row's own coverage whatever the segment's state
  expect_true(is.na(g["ONNEUT"]$call))
  # Without coverage columns the coverage rule cannot fire; the start segment still masks
  write_staged_genes(d, c("chr6\t400000\t600000\tPARTG\t1\t1", "chr6\t900000\t1100000\tSTARTM\t0\t0",
                          "chr8\t100\t200\tNEARG\t0\t0"), cols = character())
  p = list(p = fake_panel(c("PARTG", "STARTM", "NEARG")))
  g = cna_parse(cna_locate(d, "S1"), list(), cna_ctx(panels = p))$genes; setkey(g, gene)
  expect_equal(g["PARTG"]$call, "neutral")
  expect_true(is.na(g["STARTM"]$call))
  expect_equal(g["NEARG"]$call, "homozygous deletion")
})

test_that("a male's PAR gene-file row is two-copy for the coverage rule and is never LOH", {
  d = make_sample_dir("staged", ascat = FALSE, savana = FALSE)
  # Median 26; T2T PAR1 ends at 2,394,410. Clonal-HD limit 16.7 as an autosome, 8.3 on a male's X
  write_staged_profile(d, c("chr1\t0\t999999\t13\t1\t0.9\t13\t1\t0.9",
                            "chrX\t0\t999999\t13\t1\t0.9\t13\t0\t0.9",
                            "chrX\t10000000\t10999999\t13\t1\t0.9\t13\t0\t0.9"))
  write_staged_genes(d, c("chrX\t100000\t200000\tPARGF\t5\t5\t0\t0\t0\t0",
                          "chrX\t10100000\t10200000\tXGF\t5\t5\t0\t0\t0\t0",
                          "chrX\t300000\t400000\tPARLOH\t13\t13\t0\t0\t1\t0"))
  p = list(p = fake_panel(c("PARGF", "XGF", "PARLOH")))
  m = cna_parse(cna_locate(d, "S1"), list(), cna_ctx(sex = "male", panels = p))$genes; setkey(m, gene)
  expect_equal(m["PARGF"]$call, "homozygous deletion")       # 10 <= 16.7: two copies in a PAR
  expect_true(is.na(m["XGF"]$call))                           # 10 > 8.3: masked
  expect_equal(m["PARLOH"]$call, "loss"); expect_false(m["PARLOH"]$loh)
  f = cna_parse(cna_locate(d, "S1"), list(), cna_ctx(sex = "female", panels = p))$genes; setkey(f, gene)
  expect_equal(f["XGF"]$call, "homozygous deletion")
  expect_equal(f["PARLOH"]$call, "loss"); expect_true(f["PARLOH"]$loh)
})

test_that("near purity 1 a state-0 segment keeps a floor of residual reads (CNA_HD_MIN_FRACTION)", {
  s = seg_dt(paste0("chr", 1:4), rep(1, 4), rep(1e6, 4), c(1, 0, 0, 0), c(1, 0, 0, 0))
  s[, `:=`(cov_a = c(25, 0.5, 20, 0), cov_b = c(25, 0.5, 20, 0))]
  m = cna_coverage_mask(s, purity = 1, ploidy = 3)
  expect_true(m$applied)
  expect_equal(m$mask, c(NA, NA, "coverage", "zero coverage"))   # 1x of a median 50 stays; 40x does not
  expect_equal(cna_coverage_mask(s, purity = 1, ploidy = 3, sex = "male")$mask[2], NA_character_)
  # Through cna_parse: a purity-1 solution, a gene on 1x state 0 is still a homozygous deletion
  d = make_sample_dir("staged", ascat = FALSE, savana = FALSE)
  write_staged_profile(d, c("chr1\t0\t4999999\t25\t1\t0.9\t25\t1\t0.9",
                            "chr2\t0\t999999\t0.5\t0\t0.9\t0.5\t0\t0.9",
                            "chr3\t0\t999999\t20\t0\t0.9\t20\t0\t0.9"))
  sol = file.path(d, "wakhan", "solutions_ranks.tsv"); unlink(sol)
  writeLines(c("repository_name\tdna_purity\tcell_purity\tploidy\tconfidence\tsolution_rank",
               "solution_3_1.0_0.9\t1.0\t1.0\t3\t0.9\t1"), sol)
  p = list(p = fake_panel(c("RESID", "NEARMED"), c("chr2", "chr3"), c(100, 100), c(200, 200), c("RESID", "NEARMED")))
  x = cna_parse(cna_locate(d, "S1"), list(), cna_ctx(panels = p))
  g = x$genes; setkey(g, gene)
  expect_equal(x$purity, 1)
  expect_equal(g["RESID"]$call, "homozygous deletion")
  expect_true(is.na(g["NEARMED"]$call))
})

test_that("the masking note says nothing ran when the profile has no coverage columns", {
  wk = list(n_zero_coverage = 0L, n_coverage_masked = 0L, purity = 0.5, ploidy = 2,
            coverage_check = list(applied = FALSE, reason = "no Wakhan coverage columns", median = NA_real_))
  t = cna_mask_note(wk)
  expect_false(grepl("0 Wakhan segments", t, fixed = TRUE))
  expect_match(t, "Neither coverage rule could be applied")
  wk$coverage_check = list(applied = FALSE, reason = "no purity", median = 30)
  wk$n_zero_coverage = 3L
  t = cna_mask_note(wk)
  expect_match(t, "^3 Wakhan segments with no reads")
  expect_match(t, "not applied (no purity)", fixed = TRUE)
  wk$coverage_check = list(applied = TRUE, reason = NA_character_, median = 30)
  wk$n_coverage_masked = 1L
  t = cna_mask_note(wk, male = TRUE)
  expect_match(t, "1 segment at state 0 has more than 1.5×", fixed = TRUE)
  expect_match(t, "at least 10% of that median", fixed = TRUE)
  expect_match(t, "half that on chrX/chrY", fixed = TRUE)
})

test_that("integer_profile.bed coverage columns are resolved by name, not fixed", {
  d = cna_tempdir("ipcols")
  f = file.path(d, "integer_profile.bed")
  writeLines(c("#chr\tstart\tend\tHP1_Coverage\thp1_copynumber_state\thp1_confidence\tcoverage_hp2\thp2_copynumber_state\thp2_confidence",
               "chr1\t0\t999\t12.5\t1\t0.9\t11\t1\t0.9"), f)
  s = parse_wakhan_integer_profile(f)
  expect_equal(s$cov_a, 12.5); expect_equal(s$cov_b, 11)
})

test_that("the profile used is named by its rank, and its purity is the one listed", {
  d = make_sample_dir("staged", ascat = FALSE, savana = FALSE)
  # Rank 1 unusable (no profile), rank 2 present
  unlink(file.path(d, "wakhan", "solution_rank_1", "integer_profile.bed"))
  dir.create(file.path(d, "wakhan", "solution_rank_2"))
  file.copy(cna_fx_path("wakhan", "solution_rank_1", "integer_profile.bed"),
            file.path(d, "wakhan", "solution_rank_2", "integer_profile.bed"))
  x = cna_parse(cna_locate(d, "S1"), list(), cna_ctx())
  expect_equal(x$profiles[[1]]$rank, 2L)
  expect_equal(x$ploidy, 3.94)
  expect_equal(x$purity_by_source[source == "wakhan"]$purity, 0.99)
  expect_equal(x$purity_by_source[source == "wakhan"]$ploidy, 3.94)
})

# ---------------------------------------------------------------------------
# SAVANA copy number (display only) and the purity x ploidy comparison
# ---------------------------------------------------------------------------

test_that("SAVANA segments: 11-column form keeps fractional CN, an empty minor is NA", {
  s = parse_savana_segments(cna_fx_path("S1_segmented_absolute_copy_number.tsv"))
  expect_equal(names(s), c("chrom", "start", "end", "total", "minor"))
  expect_equal(nrow(s), 5)
  expect_equal(s$total[1:2], c(2.0412, 8.3021))
  expect_true(all(vapply(s[, .(start, end, total, minor)], is.numeric, logical(1))))
  expect_equal(which(is.na(s$minor)), c(3L, 5L))
  expect_equal(s$chrom, c("chr1", "chr1", "chr1", "chr2", "chrX"))
})

test_that("SAVANA segments: the 8-column form has no minor, bare contigs are chr-prefixed", {
  s = parse_savana_segments(cna_fx_path("savana_segments_8col.tsv"))
  expect_equal(s$chrom, c("chr1", "chr1", "chrX"))
  expect_true(is.character(s$chrom))
  expect_equal(s$total, c(2.5, 0.92, 1.05))
  expect_true(all(is.na(s$minor)) && is.numeric(s$minor))
})

test_that("SAVANA segments: absent, empty, header-only or column-less files read as NULL", {
  d = cna_tempdir("sv", envir = environment())
  expect_null(parse_savana_segments(NULL))
  expect_null(parse_savana_segments(file.path(d, "missing.tsv")))
  f0 = file.path(d, "empty.tsv"); file.create(f0)
  expect_null(parse_savana_segments(f0))
  fh = file.path(d, "header.tsv")
  writeLines(paste(c("chromosome", "start", "end", "copyNumber", "minorAlleleCopyNumber"), collapse = "\t"), fh)
  expect_null(parse_savana_segments(fh))
  fc = file.path(d, "nocn.tsv")
  writeLines(c("chromosome\tstart\tend\tweight", "chr1\t1\t100\t3"), fc)
  expect_null(suppressMessages(parse_savana_segments(fc)))
})

test_that("SAVANA solutions are ordered by rank, and rank 1 is parse_savana_purity()'s", {
  r = parse_savana_solutions(cna_fx_path("S1_ranked_solutions.tsv"))
  expect_equal(r$rank, 1:3)
  f = parse_savana_solutions(cna_fx_path("S1_fitted_purity_ploidy.tsv"))   # rank 2 written first
  expect_equal(f$rank, 1:2)
  expect_equal(parse_savana_purity(cna_fx_path("S1_fitted_purity_ploidy.tsv")),
               list(purity = f$purity[1], ploidy = f$ploidy[1]))
  expect_equal(f$purity[1], 0.47)
  expect_null(parse_savana_solutions(NULL))
  expect_null(parse_savana_purity(NULL))
})

test_that("SAVANA segments and ranked solutions are found in both layouts", {
  for (mode in c("copy", "staged")) {
    d = make_sample_dir(mode)
    inp = cna_locate(d, "S1")
    expect_match(inp$savana_segments, "variants/savana/S1_segmented_absolute_copy_number\\.tsv$")
    expect_match(inp$savana_ranked, "variants/savana/S1_ranked_solutions\\.tsv$")
    expect_match(inp$savana_purity, "variants/savana/S1_fitted_purity_ploidy\\.tsv$")
    if (mode == "staged") expect_true(nzchar(Sys.readlink(inp$savana_segments)))
    x = cna_parse(inp, list(), cna_ctx())
    expect_equal(nrow(x$savana_segments), 5)
    # Display only: the segments and calls are still Wakhan's
    expect_equal(x$source, "wakhan")
    expect_equal(nrow(x$segments), 5)
    expect_false(isTRUE(all.equal(x$segments$total, x$savana_segments$total)))
  }
})

test_that("solutions_by_source: the top rows are purity_by_source; alternatives never repeat them", {
  x = cna_parse(cna_locate(make_sample_dir("staged"), "S1"), list(), cna_ctx())
  sbs = x$solutions_by_source
  expect_equal(names(sbs), c("source", "rank", "purity", "ploidy", "top"))
  tops = sbs[top == TRUE]
  expect_equal(tops$source, x$purity_by_source$source)
  expect_equal(tops$purity, x$purity_by_source$purity)
  expect_equal(tops$ploidy, x$purity_by_source$ploidy)
  expect_equal(tops$rank, c(1L, 1L, 1L))
  alt = sbs[top == FALSE]
  # Wakhan rank 2 (0.99) and SAVANA ranks 2-3; ASCAT has a single fit
  expect_equal(alt[source == "wakhan"]$rank, 2L)
  expect_equal(alt[source == "wakhan"]$purity, 0.99)
  expect_equal(alt[source == "savana"]$rank, 2:3)
  expect_false(any(alt$source == "ascat"))
  expect_equal(anyDuplicated(sbs[, .(source, rank)]), 0L)
})

test_that("solutions_by_source: no alternatives without a multi-row ranked file", {
  # SAVANA fitted only (its extra fixture row is not an alternative); Wakhan with one solution
  d = make_sample_dir("staged", savana_files = "fitted")
  sol = file.path(d, "wakhan", "solutions_ranks.tsv")
  rows = readLines(sol)
  unlink(sol); writeLines(rows[1:2], sol)
  x = cna_parse(cna_locate(d, "S1"), list(), cna_ctx())
  expect_true(all(x$solutions_by_source$top))
  expect_equal(x$solutions_by_source$source, c("wakhan", "ascat", "savana"))
  # Ranked file only: SAVANA's purity comes from its rank 1
  d2 = make_sample_dir("staged", wakhan = FALSE, ascat = FALSE, savana_files = "ranked")
  x2 = cna_parse(cna_locate(d2, "S1"), list(), cna_ctx())
  expect_equal(x2$purity_by_source$purity, 0.47)
  expect_equal(x2$solutions_by_source[top == FALSE]$rank, 2:3)
})

test_that("a sample with only SAVANA segments parses, and the overview copes", {
  d = make_sample_dir("staged", wakhan = FALSE, ascat = FALSE, savana_files = "segments")
  x = cna_parse(cna_locate(d, "S1"), list(), cna_ctx())
  expect_false(is.null(x))
  expect_true(is.na(x$source))
  expect_equal(nrow(x$purity_by_source), 0)
  expect_equal(nrow(x$solutions_by_source), 0)
  expect_equal(nrow(x$savana_segments), 5)
  expect_equal(nrow(x$segments), 0)
  expect_equal(savana_cn_status(x), "profile")
  expect_null(purity_ploidy_plot(x$solutions_by_source))
  o = build_overview(NULL, list(cna = x), list(), NULL, NULL, list(), list())
  expect_null(o$purity_check)
  expect_equal(o$biomarkers$purity$status, "not_run")
})

test_that("the SAVANA tab says profile, fit-without-segments, no fit or no output", {
  x = cna_parse(cna_locate(make_sample_dir("staged"), "S1"), list(), cna_ctx())
  expect_equal(savana_cn_status(x), "profile")
  expect_null(savana_cn_notice("profile", "S1"))
  y = cna_parse(cna_locate(make_sample_dir("staged", savana_files = c("fitted", "ranked")), "S1"),
                list(), cna_ctx())
  expect_equal(savana_cn_status(y), "no_segments")
  expect_match(savana_cn_notice("no_segments", "S1"),
               "variants/savana/S1_segmented_absolute_copy_number\\.tsv", fixed = FALSE)
  z = cna_parse(cna_locate(make_sample_dir("staged", savana = FALSE), "S1"), list(), cna_ctx())
  expect_equal(savana_cn_status(z), "absent")
  expect_equal(savana_cn_status(NULL), "absent")
  expect_match(savana_cn_notice("absent", "S1"), "^No SAVANA copy-number output was found .*not run, or no purity/ploidy fit")
  # SAVANA's no-fit marker (published layout): the only SAVANA CN file, and enough to say so
  d = make_sample_dir("copy", wakhan = FALSE, ascat = FALSE, savana = FALSE)
  dir.create(file.path(d, "variants", "savana"), recursive = TRUE)
  writeLines("purity\tploidy", file.path(d, "variants", "savana", "No_fit_found_PARAMS.tsv"))
  nf = cna_parse(cna_locate(d, "S1"), list(), cna_ctx())
  expect_true(nf$savana_no_fit)
  expect_equal(savana_cn_status(nf), "no_fit")
  expect_match(savana_cn_notice("no_fit", "S1"), "found no purity/ploidy fit")
  expect_false(z$savana_no_fit)
})

test_that("the SAVANA profile plot builds, keeps NA-minor segments, and is NULL with nothing to draw", {
  s = parse_savana_segments(cna_fx_path("S1_segmented_absolute_copy_number.tsv"))
  ch = chromosomes_for_sex("female")
  cl = setNames(rep(5e6, 23), c(paste0("chr", 1:22), "chrX"))
  p = cna_total_minor_plot(s, ch, cl)
  expect_s3_class(p, "ggplot")
  b = ggplot2::ggplot_build(p)
  seg = b$data[[2]]
  # Five totals (two of them without a minor) and three minors
  expect_equal(nrow(seg), 8)
  expect_equal(max(seg$y), CNA_PROFILE_YCAP)
  expect_equal(b$data[[4]]$label, "8.3")
  expect_s3_class(cna_total_minor_plot(parse_savana_segments(cna_fx_path("savana_segments_8col.tsv")), ch, cl),
                  "ggplot")
  expect_null(cna_total_minor_plot(NULL, ch, cl))
  expect_null(cna_total_minor_plot(s[0], ch, cl))
  expect_null(cna_total_minor_plot(s, "chr21", c(chr21 = 1e6)))
})

test_that("the purity x ploidy plot builds, drops incomplete rows and is NULL when none is left", {
  x = cna_parse(cna_locate(make_sample_dir("staged"), "S1"), list(), cna_ctx())
  p = purity_ploidy_plot(x$solutions_by_source, "wakhan")
  expect_s3_class(p, "ggplot")
  b = ggplot2::ggplot_build(p)
  # Layers: alternatives, top halo, top, ring
  expect_length(b$data, 4)
  expect_equal(nrow(b$data[[1]]), 3)
  expect_equal(nrow(b$data[[3]]), 3)
  expect_equal(nrow(b$data[[4]]), 1)
  expect_s3_class(purity_ploidy_plot(x$solutions_by_source), "ggplot")
  na = data.table(source = c("ascat", "savana"), rank = 1L, purity = c(NA, 0.5), ploidy = c(2, NA), top = TRUE)
  expect_null(purity_ploidy_plot(na))
  expect_null(purity_ploidy_plot(na[0]))
  expect_null(purity_ploidy_plot(NULL))
})

test_that("SAVANA segments never change the copy-number calls (display only)", {
  with_sv = cna_parse(cna_locate(make_sample_dir("staged"), "S1"), list(), cna_ctx(panels = list(
    lym = fake_panel("FOCAL", "chr1", 1200000, 1300000, "FOCAL"))))
  without = cna_parse(cna_locate(make_sample_dir("staged", savana_files = "fitted"), "S1"), list(),
                      cna_ctx(panels = list(lym = fake_panel("FOCAL", "chr1", 1200000, 1300000, "FOCAL"))))
  expect_equal(nrow(with_sv$savana_segments), 5)
  expect_equal(nrow(without$savana_segments), 0)
  for (k in c("genes", "genome", "segments", "purity", "ploidy", "purity_by_source", "source"))
    expect_identical(with_sv[[k]], without[[k]], info = k)
})

test_that("the ring sits on the used source's top solution", {
  x = cna_parse(cna_locate(make_sample_dir("staged"), "S1"), list(), cna_ctx())
  for (u in c("wakhan", "ascat", "savana")) {
    b = ggplot2::ggplot_build(purity_ploidy_plot(x$solutions_by_source, u))
    ring = b$data[[length(b$data)]]
    want = x$purity_by_source[source == u]
    expect_equal(nrow(ring), 1)
    expect_equal(ring$x, want$ploidy, info = u)
    expect_equal(ring$y, want$purity, info = u)
  }
  # The legend names alternatives as other ranked solutions, not lower-ranked ones
  expect_true("other ranked solutions" %in% ggplot2::get_guide_data(
    purity_ploidy_plot(x$solutions_by_source, "wakhan"), "shape")$.label)
})

test_that("cna_profile_plot() keeps its geometry: widening, dodge, cap and marker", {
  segs = seg_dt(c("chr1", "chr2"), c(0, 1000000), c(4999999, 1004999), c(2, 9), c(1, 0))
  p = cna_profile_plot(segs, c("chr1", "chr2"), c(chr1 = 5e6, chr2 = 5e6))
  b = ggplot2::ggplot_build(p)
  expect_length(b$data, 4)   # bands, segments, cap markers, their labels
  seg = as.data.table(b$data[[2]])[, .(x, xend, y)]
  # chr2's 5 kb segment is widened to 0.1% of the 10 Mb genome about its centre; 9 is drawn at the cap
  expect_equal(seg$x, c(0, 0, 6002499.5 - 5000, 6002499.5 - 5000))
  expect_equal(seg$xend, c(4999999, 4999999, 6002499.5 + 5000, 6002499.5 + 5000))
  expect_equal(seg$y, c(2.09, 0.91, 6.09, -0.09))
  expect_equal(b$data[[3]]$x, 6002499.5)
  expect_equal(b$data[[4]]$label, 9)
})

test_that("SAVANA: coinciding total and minor are both visible", {
  s = data.table(chrom = "chr1", start = c(1, 2000001), end = c(2000000, 5000000),
                 total = c(0, 3), minor = c(0, 1))
  b = ggplot2::ggplot_build(cna_total_minor_plot(s, "chr1", c(chr1 = 5e6)))
  seg = as.data.table(b$data[[2]])
  hd = seg[x == 1]
  expect_equal(nrow(hd), 2)
  expect_gt(abs(diff(hd$y)), 0.1)
  expect_equal(sort(seg[x > 1]$y), c(1, 3))   # apart already: not nudged
})

test_that("SAVANA: cap labels, the no-minor count and the minor legend key", {
  expect_equal(cna_cap_label(c(6.04, 6.2, 9.94, 9.96, 12.4, 50.9)), c("6.0", "6.2", "9.9", "10", "12", "51"))
  s = data.table(chrom = c("chr1", "chrX", "chrY", "chrY"), start = 1, end = 1e6,
                 total = c(2, 1, 1, NA), minor = c(1, NA, NA, NA))
  lens = setNames(rep(5e6, 24), c(paste0("chr", 1:22), "chrX", "chrY"))
  expect_equal(cna_count_no_minor(s, chromosomes_for_sex("female"), lens), 1L)
  expect_equal(cna_count_no_minor(s, chromosomes_for_sex("male"), lens), 2L)
  expect_equal(cna_count_no_minor(NULL, "chr1", lens), 0L)
  key = function(p) ggplot2::get_guide_data(p, "colour")$.label
  ch = chromosomes_for_sex("female")
  expect_equal(key(cna_total_minor_plot(parse_savana_segments(cna_fx_path("savana_segments_8col.tsv")), ch, lens)),
               "total")
  expect_equal(key(cna_total_minor_plot(parse_savana_segments(cna_fx_path("S1_segmented_absolute_copy_number.tsv")),
                                        ch, lens)), c("total", "minor allele"))
})

test_that("a SAVANA fit without a usable rank is rank 1, so its top is never repeated", {
  d = make_sample_dir("staged", wakhan = FALSE, ascat = FALSE, savana_files = "ranked")
  writeLines(c("purity\tploidy\tdistance\trank", "0.47\t2.03\t0.146\tNA"),
             file.path(d, "variants", "savana", "S1_fitted_purity_ploidy.tsv"))
  expect_equal(parse_savana_solutions(file.path(d, "variants", "savana", "S1_fitted_purity_ploidy.tsv"))$rank, 1L)
  x = cna_parse(cna_locate(d, "S1"), list(), cna_ctx())
  sbs = x$solutions_by_source
  expect_equal(sbs[top == TRUE]$rank, 1L)
  expect_equal(sbs[top == FALSE]$rank, 2:3)
  f = file.path(tempfile("svrank"), "fit.tsv"); dir.create(dirname(f))
  writeLines(c("purity\tploidy\trank", "0.5\t2\tx", "0.6\t3\ty"), f)
  expect_equal(parse_savana_solutions(f)$rank, 1:2)
  unlink(dirname(f), recursive = TRUE)
})

# ---------------------------------------------------------------------------
# SAVANA rounded profile (display only) and the Purity & Ploidy tab
# ---------------------------------------------------------------------------

sv_seg = function(chrom, start, end, total, minor = NA_real_)
  data.table(chrom = chrom, start = as.numeric(start), end = as.numeric(end),
             total = as.numeric(total), minor = as.numeric(minor))

test_that("cna_savana_rounded(): rounds, floors the total at 0 and clamps the minor to half the total", {
  s = sv_seg("chr1", c(1, 3e6, 6e6, 9e6), c(1e6, 4e6, 7e6, 10e6), c(2.2, 1.4, -0.3, 4.4), c(0.8, 0.6, NA, 2.6))
  r = cna_savana_rounded(s)
  expect_equal(r$total, c(2, 1, 0, 4))
  expect_equal(r$minor, c(1, 0, NA, 2))   # 1.4 / 0.6 -> 1 / 0; 4.4 / 2.6 -> 4 / 2
  expect_true(all(r$minor <= r$total - r$minor, na.rm = TRUE))
  expect_equal(r$n_merged, rep(1L, 4))
  expect_named(r, c("chrom", "start", "end", "total", "minor", "n_merged"))
})

test_that("cna_savana_rounded(): equal neighbours merge, chromosomes keep their input order", {
  s = sv_seg(c("chr2", "chr2", "chr2", "chr10", "chr10"),
             c(2.5e6, 1, 1e6 + 1, 1, 1e6 + 1), c(3e6, 1e6, 2e6, 1e6, 2e6),
             c(2.3, 2.1, 1.8, 2, 2), c(1, 0.9, 1.2, 1, 1))
  r = cna_savana_rounded(s)
  expect_equal(r$chrom, c("chr2", "chr10"))   # not sorted chr10 before chr2
  expect_equal(r$start, c(1, 1))
  expect_equal(r$end, c(3e6, 2e6))
  expect_equal(r$total, c(2, 2))
  expect_equal(r$minor, c(1, 1))
  expect_equal(r$n_merged, c(3L, 2L))
  expect_equal(sum(r$n_merged), nrow(s))
})

test_that("cna_savana_rounded(): no merge across chromosomes, a wide gap, a total change or two known minors", {
  expect_equal(nrow(cna_savana_rounded(sv_seg(c("chr1", "chr2"), 1, 1e6, 2, 1))), 2)
  # Gap = next start - previous end - 1: exactly max_gap merges, one more base does not
  expect_equal(nrow(cna_savana_rounded(sv_seg("chr1", c(1, 2e6 + 1), c(1e6, 3e6), 2, 1))), 1)
  expect_equal(nrow(cna_savana_rounded(sv_seg("chr1", c(1, 2e6 + 2), c(1e6, 3e6), 2, 1))), 2)
  expect_equal(nrow(cna_savana_rounded(sv_seg("chr1", c(1, 2e6 + 2), c(1e6, 3e6), 2, 1), max_gap = 2e6)), 1)
  expect_equal(nrow(cna_savana_rounded(sv_seg("chr1", c(1, 1e6 + 1), c(1e6, 2e6), c(2, 3), 1))), 2)
  r = cna_savana_rounded(sv_seg("chr1", c(1, 1e6 + 1), c(1e6, 2e6), 4, c(2, 1)))
  expect_equal(r$minor, c(2, 1))
})

test_that("cna_savana_rounded(): an NA minor joins the sub-run before it, else the one after; all-NA stays NA", {
  st = (0:3) * 1e6 + 1; en = (1:4) * 1e6
  # Known, NA, NA, same known: one segment
  r = cna_savana_rounded(sv_seg("chr1", st, en, 2, c(1, NA, NA, 1)))
  expect_equal(r[, .(start, end, minor, n_merged)], data.table(start = 1, end = 4e6, minor = 1, n_merged = 4L))
  # Leading NAs take the following minor
  r = cna_savana_rounded(sv_seg("chr1", st, en, 2, c(NA, NA, 1, 1)))
  expect_equal(r$minor, 1); expect_equal(r$n_merged, 4L)
  # Between two different known minors an NA stays with the preceding one
  r = cna_savana_rounded(sv_seg("chr1", st[1:3], en[1:3], 2, c(1, NA, 0)))
  expect_equal(r[, .(start, end, minor, n_merged)],
               data.table(start = c(1, 2e6 + 1), end = c(2e6, 3e6), minor = c(1, 0), n_merged = c(2L, 1L)))
  # The same rows in reverse file order give the same answer
  rr = cna_savana_rounded(sv_seg("chr1", st[3:1], en[3:1], 2, c(0, NA, 1)))
  expect_equal(rr, r)
  # A run without any known minor stays NA
  r = cna_savana_rounded(sv_seg("chr1", st[1:2], en[1:2], 3, NA))
  expect_equal(nrow(r), 1); expect_true(is.na(r$minor))
})

test_that("cna_savana_rounded(): leaves its input alone, drops rows without a total, copes with nothing", {
  s = sv_seg(c("chr1", "chr1", "chr1"), c(2e6, 1, 5e6), c(3e6, 1e6, 6e6), c(2.4, 2.2, NA), c(1.2, NA, 1))
  before = copy(s)
  r = cna_savana_rounded(s)
  expect_identical(s, before)
  expect_equal(nrow(r), 1)
  expect_equal(sum(r$n_merged), 2L)
  for (x in list(NULL, s[0], sv_seg("chr1", 1, 2, NA))) {
    e = cna_savana_rounded(x)
    expect_equal(nrow(e), 0)
    expect_named(e, c("chrom", "start", "end", "total", "minor", "n_merged"))
  }
  # A table without a minor column reads as all-NA minors
  expect_true(is.na(cna_savana_rounded(s[, .(chrom, start, end, total)])$minor[1]))
})

test_that("off-integer share is length-weighted over the drawn chromosomes", {
  s = sv_seg(c("chr1", "chr1", "chr2", "chrY", "chr2"), c(1, 101, 1, 1, 201), c(100, 400, 100, 1000, 300),
             c(2.1, 2.6, 3.4, 2.5, NA))
  lens = c(chr1 = 1e6, chr2 = 1e6, chrY = 1e6)
  # chr1 2.6 (300 bp) and chr2 3.4 (100 bp) are off; chr1 2.1 (100 bp) is not; chrY is not drawn
  expect_equal(cna_off_integer_share(s, c("chr1", "chr2"), lens), 400 / 500)
  expect_equal(cna_off_integer_share(s, c("chr1", "chr2", "chrY"), lens), 1400 / 1500)
  expect_equal(cna_off_integer_share(s, "chr1", lens, tol = 0.05), 1)
  expect_true(is.na(cna_off_integer_share(NULL, "chr1", lens)))
  expect_true(is.na(cna_off_integer_share(s, "chr3", lens)))
})

test_that("the SAVANA caption counts segments in and out on the drawn chromosomes only", {
  s = sv_seg(c("chr1", "chr1", "chr1", "chrY", "chrY"), c(1, 1e6 + 1, 2e6 + 1, 1, 1e6 + 1),
             c(1e6, 2e6, 3e6, 1e6, 2e6), c(2.1, 1.9, 3.4, 1, NA), c(1, NA, 1, NA, NA))
  lens = setNames(rep(5e6, 24), c(paste0("chr", 1:22), "chrX", "chrY"))
  f = cna_savana_profile_summary(s, chromosomes_for_sex("female"), lens)
  expect_equal(c(f$n_in, f$n_out, f$n_no_minor), c(3L, 2L, 1L))
  m = cna_savana_profile_summary(s, chromosomes_for_sex("male"), lens)
  expect_equal(c(m$n_in, m$n_out, m$n_no_minor), c(4L, 3L, 2L))
  expect_equal(f$off_integer, 1e6 / 3e6, tolerance = 1e-6)
  n = cna_savana_profile_summary(NULL, chromosomes_for_sex("female"), lens)
  expect_equal(c(n$n_in, n$n_out), c(0L, 0L))
})

test_that("the rounded SAVANA plot widens only total-0 and high-total focal segments", {
  s = sv_seg("chr1", c(1, 4e6, 5e6, 6e6, 7e6), c(3e6, 4e6 + 999, 5e6 + 999, 6e6 + 999, 10e6),
             c(2, 0, 7, 2, 3), c(1, 0, 2, 0, 1))
  p = cna_rounded_profile_plot(s, "chr1", c(chr1 = 1e7))
  expect_s3_class(p, "ggplot")
  b = ggplot2::ggplot_build(p)
  expect_length(b$data, 4)   # bands, segments, cap markers, their labels
  seg = as.data.table(b$data[[2]])[, .(x, xend, y)]
  half = CNA_PROFILE_MIN_FRAC * 1e7 / 2
  at = function(c0) seg[abs((x + xend) / 2 - c0) < 1]
  # total 0 (both tracks, dodged about 0) and total 7 (capped at 6) are widened about their centres
  hd = at(4e6 + 499.5); amp = at(5e6 + 499.5); mid = at(6e6 + 499.5)
  expect_equal(sort(hd$y), c(-0.09, 0.09))
  expect_equal(hd$x, rep(4e6 + 499.5 - half, 2)); expect_equal(hd$xend, rep(4e6 + 499.5 + half, 2))
  expect_equal(sort(amp$y), c(1.91, 6.09))
  expect_equal(amp$x, rep(5e6 + 499.5 - half, 2)); expect_equal(amp$xend, rep(5e6 + 499.5 + half, 2))
  # a short total-2 segment keeps its true width, its minor-0 track included
  expect_equal(sort(mid$y), c(-0.09, 2.09))
  expect_equal(mid$x, rep(6e6, 2)); expect_equal(mid$xend, rep(6e6 + 999, 2))
  expect_equal(b$data[[4]]$label, "7")
  # No minor at all: no minor legend key
  key = function(p) ggplot2::get_guide_data(p, "colour")$.label
  expect_equal(key(cna_rounded_profile_plot(s[, minor := NA], "chr1", c(chr1 = 1e7))), "total")
  expect_null(cna_rounded_profile_plot(NULL, "chr1", c(chr1 = 1e7)))
  expect_null(cna_rounded_profile_plot(s[0], "chr1", c(chr1 = 1e7)))
  expect_null(cna_rounded_profile_plot(s, "chr2", c(chr2 = 1e7)))
})

test_that("the Purity & Ploidy table lists each caller's top solution and which one the calls use", {
  x = cna_parse(cna_locate(make_sample_dir("staged"), "S1"), list(), cna_ctx())
  t = cna_purity_table(x)
  expect_equal(t$caller, c("Wakhan", "ASCAT", "SAVANA"))
  expect_equal(t$purity, c(0.57, 0.81, 0.47))
  expect_equal(t$rank, c(1L, NA, 1L))   # ASCAT writes one fit and no rank
  expect_equal(t$role, c("used for the copy-number calls", "comparison only", "comparison only"))
  # No segments: the used row is reported, nothing is called
  y = cna_parse(cna_locate(make_sample_dir("staged", wakhan = FALSE, ascat = FALSE, savana_files = "fitted"), "S1"),
                list(), cna_ctx())
  expect_equal(cna_purity_table(y)$role, "reported (no segments, nothing called)")
  # Segments without a solution of their own: no caller's purity is used
  z = list(source = "wakhan", purity_by_source = data.table(source = "ascat", purity = 0.8, ploidy = 2, used = FALSE),
           solutions_by_source = data.table(source = "ascat", rank = 1L, purity = 0.8, ploidy = 2, top = TRUE))
  expect_equal(cna_purity_table(z)$role, "comparison only")
  expect_equal(nrow(cna_purity_table(NULL)), 0)
  expect_named(cna_purity_table(NULL), c("caller", "rank", "purity", "ploidy", "role"))
})
