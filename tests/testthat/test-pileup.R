# Read views (R/pileup.R): mpileup text parsing, site placement in both coordinate spaces, selection order, and the extraction end to end on a BAM and an embedded-reference CRAM built here from text (needs samtools; skipped without it)

mp_table = function(...) {
  rows = list(...)
  dt = rbindlist(lapply(rows, function(r) as.data.table(as.list(r))))
  setnames(dt, MPILEUP_COLS)
  dt
}

test_that("an insertion's letters are counted, not matched greedily", {
  # ",+2ttt," is a reference base with a 2-base insertion, then a read whose base is t
  p = pileup_parse_mpileup(mp_table(
    c("chrT", "100", "A", "4", ".,+2ttt,", "IIII", "]]]!", "q1,q2,q3,q4", "0,16,16,0", "10,20,30,40", "1,2,*,2")))
  expect_equal(p$bases$b, c(".", ",", "t", ","))
  expect_equal(p$bases$rk, c("q1|0|10", "q2|16|20", "q3|16|30", "q4|0|40"))
  expect_equal(p$bases$hp, c(1L, 2L, 0L, 2L))
  expect_equal(p$bases$mq, c(60L, 60L, 60L, 0L))
  expect_equal(nrow(p$ins), 1L)
  expect_equal(p$ins$rk, "q2|16|20")
  expect_equal(p$ins$seq, "TT")
})

test_that("a supplementary alignment is a different read from its primary", {
  p = pileup_parse_mpileup(mp_table(
    c("chrT", "100", "A", "2", ".*", "II", "]]", "q1,q1", "0,2048", "10,90", "1,1")))
  expect_equal(length(unique(p$bases$rk)), 2L)
  expect_equal(p$bases$b, c(".", "*"))
})

test_that("a base string that disagrees with its depth is an error, not a guess", {
  expect_error(pileup_parse_mpileup(mp_table(
    c("chrT", "100", "A", "3", ".,", "II", "]]", "q1,q2", "0,0", "1,1", "*,*"))), "depth")
  # Zero-depth positions carry '*' placeholders and are skipped
  p = pileup_parse_mpileup(mp_table(c("chrT", "100", "A", "0", "*", "*", "*", "*", "*", "*", "*")))
  expect_equal(nrow(p$bases), 0L)
})

test_that("without modification groups the bases and insertions are what they were before --output-mods", {
  x = mp_table(
    c("chrT", "100", "A", "4", ".,+2ttt,", "IIII", "]]]!", "q1,q2,q3,q4", "0,16,16,0", "10,20,30,40", "1,2,*,2"),
    c("chrT", "101", "C", "4", "*Tg-1a,", "IIII", "]]]]", "q1,q2,q3,q4", "0,16,16,0", "10,20,30,40", "1,2,*,2"),
    c("chrT", "102", "G", "0", "*", "*", "*", "*", "*", "*", "*"),
    c("chrU", "5", "T", "2", ".+12ACGTACGTACGTa", "II", "5?", "q5,q5", "0,2048", "1,3", "*,1"))
  p = pileup_parse_mpileup(x)
  # Pinned from the parser as it was before modification groups were understood
  expect_identical(p$bases, data.table(
    chrom = c(rep("chrT", 8), "chrU", "chrU"), pos = c(rep(100L, 4), rep(101L, 4), 5L, 5L),
    rk = c("q1|0|10", "q2|16|20", "q3|16|30", "q4|0|40", "q1|0|10", "q2|16|20", "q3|16|30", "q4|0|40",
           "q5|0|1", "q5|2048|3"),
    b = c(".", ",", "t", ",", "*", "T", "g", ",", ".", "a"),
    mq = c(60L, 60L, 60L, 0L, 60L, 60L, 60L, 60L, 20L, 30L),
    flag = c(0L, 16L, 16L, 0L, 0L, 16L, 16L, 0L, 0L, 2048L),
    rpos = c(10L, 20L, 30L, 40L, 10L, 20L, 30L, 40L, 1L, 3L),
    hp = c(1L, 2L, 0L, 2L, 1L, 2L, 0L, 2L, 0L, 1L)))
  expect_identical(p$ins, data.table(chrom = c("chrT", "chrU"), pos = c(100L, 5L),
                                     rk = c("q2|16|20", "q5|0|1"), seq = c("TT", "ACGTACGTACGT")))
  expect_identical(p$mods, pileup_parse_mpileup(NULL)$mods)
  expect_equal(nrow(p$mods), 0L)
  expect_equal(c(p$mods_noprob, p$mods_bad, length(p$mods_other)), c(0L, 0L, 0L))
  expect_null(p$mods_error)
  expect_named(pileup_parse_mpileup(NULL), names(p))
})

mods_row = function(bases, depth, pos = "100") {
  r = seq_len(depth)
  c("chrT", pos, "C", as.character(depth), bases, strrep("I", depth), strrep("]", depth),
    paste0("r", r, collapse = ","), paste(ifelse(r %% 2 == 0, 16L, 0L), collapse = ","),
    paste(10L * r, collapse = ","), paste(rep("*", depth), collapse = ","))
}

test_that("modification groups are masked from the bases and parsed into calls per read", {
  with = pileup_parse_mpileup(mp_table(
    mods_row(".[+h3+m252],[+h0+m0]C[+m77].[+m100]+2CC,[-a254].[+(21839)199]", 6L)))
  without = pileup_parse_mpileup(mp_table(mods_row(".,C.+2CC,.", 6L)))
  expect_identical(with$bases, without$bases)
  expect_identical(with$ins, without$ins)
  # The insertion belongs to the read before the group, not to the ']' that hides it
  expect_equal(with$ins$rk, "r4|16|40")
  expect_equal(with$ins$seq, "CC")
  rk = function(i) sprintf("r%d|%d|%d", i, if (i %% 2 == 0) 16L else 0L, 10L * i)
  expect_identical(with$mods, data.table(
    chrom = "chrT", pos = 100L, rk = c(rk(1), rk(1), rk(2), rk(2), rk(3), rk(4), rk(5)),
    code = c("h", "m", "h", "m", "m", "m", "a"), ml = c(3L, 252L, 0L, 0L, 77L, 100L, 254L)))
  # A ChEBI number the report does not draw is counted under that number
  expect_equal(with$mods_other, c("21839" = 1L))
  expect_equal(c(with$mods_noprob, with$mods_bad), c(0L, 0L))
  expect_null(with$mods_error)
  # A ChEBI number it does draw is the same call as its letter; a lowercase (reverse-strand) mismatch carries its group too
  p = pileup_parse_mpileup(mp_table(mods_row("g[+(27551)200],[-(28871)12]", 2L)))
  expect_equal(p$bases$b, c("g", ","))
  expect_equal(p$mods$code, c("m", "a"))
  expect_equal(p$mods$ml, c(200L, 12L))
  expect_equal(p$mods$rk, c(rk(1), rk(2)))
  g = pileup_parse_mpileup(mp_table(mods_row(",g[+m200]", 2L)))
  expect_equal(g$bases$b, c(",", "g"))
  expect_identical(g$mods, data.table(chrom = "chrT", pos = 100L, rk = rk(2), code = "m", ml = 200L))
})

test_that("a malformed modification group costs its calls, never the bases", {
  p = pileup_parse_mpileup(mp_table(
    mods_row(".[+m],[+zz12x].[+m300],[]", 4L, "100"),
    mods_row(".[+m+h]C[+(76792)][+m9]", 2L, "101")))
  expect_equal(p$bases$b, c(".", ",", ".", ",", ".", "C"))
  # Known codes without an ML (by letter or by ChEBI number) are counted, not drawn
  expect_equal(p$mods_noprob, 4L)
  # Not wholly tokens, an ML over 255, empty, and a group on no read (the second of two on one base)
  expect_equal(p$mods_bad, 4L)
  expect_equal(nrow(p$mods), 0L)
  expect_null(p$mods_error)
  other = pileup_parse_mpileup(mp_table(mods_row(".[+(21839)].[+x5]", 2L)))
  expect_equal(other$mods_other, c("21839" = 1L, x = 1L))
  # An unbalanced group would be read as bases: that is the depth error, as before
  expect_error(pileup_parse_mpileup(mp_table(mods_row(".[+m1", 1L))), "depth")
  expect_error(pileup_parse_mpileup(mp_table(mods_row(".[+m1,[+h2]", 2L))), "depth")
  expect_error(pileup_parse_mpileup(mp_table(mods_row(".+m1],", 2L))), "depth")
})

test_that("an error while parsing the calls leaves the bases and insertions intact", {
  env = environment(pileup_parse_mpileup)
  orig = get("pileup_parse_mods", envir = env)
  assign("pileup_parse_mods", function(...) stop("boom"), envir = env)
  p = tryCatch(pileup_parse_mpileup(mp_table(mods_row(".[+m100]+2CC,[+m5]", 2L))),
               finally = assign("pileup_parse_mods", orig, envir = env))
  expect_null(p$mods)
  expect_equal(p$mods_error, "boom")
  expect_equal(p$bases$b, c(".", ","))
  expect_equal(p$ins$seq, "CC")
})

test_that("an ML becomes a 0-9 confidence step that is 5 or more exactly from P = 0.5", {
  expect_identical(pileup_mod_q(c(0L, 127L, 128L, 255L)), c(0L, 4L, 5L, 9L))
})

test_that("the row key matches the key findings' source_id format", {
  expect_equal(snv_row_key("chr7", 140753336, "A", "T"), "chr7:140753336:A>T")
  expect_equal(snv_row_key("chr1", 100000L, "CA", "C"), "chr1:100000:CA>C")
})

test_that("an indel anchors at the same base from VCF space and from either VEP notation", {
  vcf = pileup_sites(data.table(chrom = "chr1", pos = 100L, ref = c("CAG", "C"), alt = c("C", "CTT")), "vcf")
  vep = pileup_sites(data.table(chrom = "chr1", pos = 101L, ref = c("AG", "-", "CAG"),
                                alt = c("-", "TT", "C")), "vep")
  expect_equal(vcf$site, c(100L, 100L))
  expect_equal(vcf$type, c(3L, 4L))
  expect_equal(vcf$elen, c(2L, 2L))
  expect_equal(vep$site, c(100L, 100L, 100L))
  expect_equal(vep$type, c(3L, 4L, 3L))
  # The key is the displayed row, whatever the space
  expect_equal(vep$key[1], "chr1:101:AG>-")
  # A deletion's window runs past its last deleted base; an SNV's is symmetric
  expect_equal(vcf$win_end[1] - vcf$site[1], PILEUP_WINDOW + 2L)
  snv = pileup_sites(data.table(chrom = "chr1", pos = 500L, ref = "A", alt = "T"), "vcf")
  expect_equal(c(snv$win_start, snv$win_end), c(500L - PILEUP_WINDOW, 500L + PILEUP_WINDOW))
  expect_equal(snv$type, 1L)
})

test_that("key findings are extracted first, then by impact, and key mode embeds only them", {
  vt = data.table(symbol = c("A", "B", "C", "D"), chrom = "chr1", pos = 1:4, ref = "A", alt = "T",
                  impact = c("MODERATE", "HIGH", "MODERATE", "LOW"), vaf = c(0.5, 0.1, 0.9, 0.2))
  findings = data.table(type = c("small variant", "CNA"), tier = c(2L, 1L),
                        source_id = c("chr1:4:A>T", "chr1:1-100"))
  sel = pileup_select(vt, findings, list(), "slim")
  expect_equal(sel$key, c("chr1:4:A>T", "chr1:2:A>T", "chr1:3:A>T", "chr1:1:A>T"))
  expect_true(all(sel$want_blob))
  key = pileup_select(vt, findings, list(), "key")
  expect_equal(key$want_blob, c(TRUE, FALSE, FALSE, FALSE))
  expect_equal(nrow(pileup_select(vt, findings, list(), "slim", max_variants = 2)), 2L)
})

test_that("the homopolymer run at an offset is measured in both directions", {
  expect_equal(pileup_homopolymer(c("ACGTTTTTAC", "ACGT"), c(6L, 9L)), c(5L, 0L))
})

# ---- end to end -----------------------------------------------------------------

# Reads over [s, e] of `ref`: plain, with a substitution, a deletion of `len` after `anchor`, or an insertion after it
sam_read = function(name, ref, s, e, flag = 0L, hp = NA, mapq = 60L, snv = NULL, del = NULL, ins = NULL) {
  sub = function(a, b) if (b >= a) substr(ref, a, b) else ""
  if (!is.null(del)) {
    seq = paste0(sub(s, del$anchor), sub(del$anchor + del$len + 1L, e))
    cigar = sprintf("%dM%dD%dM", del$anchor - s + 1L, del$len, e - del$anchor - del$len)
  } else if (!is.null(ins)) {
    seq = paste0(sub(s, ins$anchor), ins$seq, sub(ins$anchor + 1L, e))
    cigar = sprintf("%dM%dI%dM", ins$anchor - s + 1L, nchar(ins$seq), e - ins$anchor)
  } else {
    seq = sub(s, e)
    if (!is.null(snv)) substr(seq, snv$pos - s + 1L, snv$pos - s + 1L) = snv$base
    cigar = sprintf("%dM", e - s + 1L)
  }
  paste(c(name, flag, "chrT", s, mapq, cigar, "*", 0, 0, seq, "*",
          if (!is.na(hp)) paste0("HP:i:", hp)), collapse = "\t")
}

make_pileup_fixture = function(dir) {
  set.seed(11)
  bases = sample(c("A", "C", "G", "T"), 700, replace = TRUE)
  bases[c(150, 300:303, 450:451)] = c("A", "C", "A", "G", "T", "C", "A")   # no homopolymer at the indel sites
  ref = paste(bases, collapse = "")
  fa = file.path(dir, "mini.fa")
  writeLines(c(">chrT", ref), fa)
  hdr = c("@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chrT\tLN:700")
  tum = c(
    # SNV A>T at 150: 6 alt on HP2 (2 reverse), 4 ref on HP1, 1 untagged MAPQ 0 ref, 1 supplementary alt
    vapply(1:6, function(i) sam_read(paste0("alt", i), ref, 60L + i, 240L, flag = if (i <= 2) 16L else 0L,
                                     hp = 2, snv = list(pos = 150L, base = "T")), character(1)),
    vapply(1:4, function(i) sam_read(paste0("ref", i), ref, 70L + i, 250L, hp = 1), character(1)),
    sam_read("mq0", ref, 80L, 250L, mapq = 0L),
    sam_read("alt1", ref, 100L, 200L, flag = 2048L, hp = 2, snv = list(pos = 150L, base = "T")),
    # Deletion CAG>C at 300 (2 bp after the anchor): 3 alt, 2 ref, 1 with a 1-bp deletion next to it
    vapply(1:3, function(i) sam_read(paste0("del", i), ref, 220L + i, 400L, hp = 1,
                                     del = list(anchor = 300L, len = 2L)), character(1)),
    vapply(1:2, function(i) sam_read(paste0("dref", i), ref, 230L + i, 400L, hp = 2), character(1)),
    sam_read("dother", ref, 240L, 400L, del = list(anchor = 301L, len = 1L)),
    # Insertion C>CGG at 450: 2 alt, 3 ref
    vapply(1:2, function(i) sam_read(paste0("ins", i), ref, 370L + i, 550L, hp = 2,
                                     ins = list(anchor = 450L, seq = "GG")), character(1)),
    vapply(1:3, function(i) sam_read(paste0("iref", i), ref, 380L + i, 550L, hp = 1), character(1)))
  nor = vapply(1:5, function(i) sam_read(paste0("n", i), ref, 40L + 10L * i, 600L, hp = 1 + i %% 2), character(1))
  sorted = function(x) x[order(as.integer(vapply(strsplit(x, "\t"), `[`, "", 4)))]
  write_aln = function(reads, name, cram = FALSE) {
    sam = file.path(dir, paste0(name, ".sam"))
    writeLines(c(hdr, sorted(reads)), sam)
    out = file.path(dir, "bamfiles", paste0(name, if (cram) ".cram" else ".bam"))
    dir.create(dirname(out), showWarnings = FALSE)
    args = if (cram) c("view", "-C", "-T", shQuote(fa), "--output-fmt-option", "embed_ref=1", "-o", shQuote(out), shQuote(sam))
           else c("view", "-b", "-o", shQuote(out), shQuote(sam))
    stopifnot(system2("samtools", args, stderr = FALSE) == 0, system2("samtools", c("index", shQuote(out))) == 0)
    unlink(sam)
    out
  }
  system2("samtools", c("faidx", shQuote(fa)))
  vt = data.table(symbol = c("G1", "G2", "G3"), chrom = "chrT", pos = c(150L, 300L, 450L),
                  ref = c("A", "CAG", "C"), alt = c("T", "C", "CGG"),
                  impact = "HIGH", vaf = c(0.55, 0.5, 0.4))
  setattr(vt, "coord_space", "vcf")
  list(dir = dir, fa = fa, ref = ref, vt = vt, write_aln = write_aln, tum = tum, nor = nor)
}

index_table = function(P) {
  x = as.data.table(do.call(rbind, P$index))
  setnames(x, PILEUP_INDEX_FIELDS)
  x[, key := names(P$index)]
  x[]
}

blob_json = function(b64) rawToChar(memDecompress(base64enc::base64decode(b64), type = "gzip"))

test_that("counts, allele classes and the embedded read view are right on a BAM and on an embedded-reference CRAM", {
  skip_if(!pileup_have_samtools(), "samtools not on the PATH")
  for (cram in c(FALSE, TRUE)) {
    fx = make_pileup_fixture(tempfile("pileup_fx_")  |> (\(d) { dir.create(d); d })())
    fx$write_aln(fx$tum, "S_tumor", cram)
    fx$write_aln(fx$nor, "S_normal", cram)
    P = build_pileups(fx$vt, list(), NULL, list(fasta = fx$fa), list(sample_dir = fx$dir, sample_id = "S"))
    expect_equal(P$status, "ok", info = paste(P$reason, cram))
    expect_equal(basename(P$bams$tumour), if (cram) "S_tumor.cram" else "S_tumor.bam")
    ix = index_table(P)
    setkey(ix, key)
    snv = ix["chrT:150:A>T"]
    # 6 primary alt + 1 supplementary alt; 4 ref + the MAPQ 0 read (no quality filter)
    expect_equal(c(snv$status, snv$t_dp, snv$t_ref, snv$t_alt), c(1, 12, 5, 7))
    expect_equal(c(snv$t_alt_fwd, snv$t_alt_rev), c(5, 2))
    expect_equal(c(snv$t_alt_hp1, snv$t_alt_hp2, snv$t_alt_hp0), c(0, 7, 0))
    expect_equal(c(snv$n_dp, snv$n_alt), c(5, 0))
    del = ix["chrT:300:CAG>C"]
    # The neighbouring 1-bp deletion is neither reference nor the called allele
    expect_equal(c(del$t_dp, del$t_ref, del$t_alt), c(6, 2, 3))
    ins = ix["chrT:450:C>CGG"]
    expect_equal(c(ins$t_dp, ins$t_ref, ins$t_alt), c(5, 3, 2))
    expect_true(all(ix$blob == 1))

    js = blob_json(P$blobs[["chrT:150:A>T"]])
    # No read name reaches the HTML
    expect_false(grepl("alt1|ref1|mq0", js))
    expect_true(grepl(sprintf('"s":%d,', 150L - PILEUP_WINDOW), js, fixed = TRUE))
    expect_true(grepl(sprintf('"site":[%d,1,"T",1]', PILEUP_WINDOW), js, fixed = TRUE))
    expect_true(grepl(sprintf('"r":"%s"', substr(fx$ref, 150L - PILEUP_WINDOW, 150L + PILEUP_WINDOW)), js, fixed = TRUE))
    expect_true(grepl(sprintf('[%d,"T"]', PILEUP_WINDOW), js, fixed = TRUE))          # the mismatch op
    expect_true(grepl('"t":{"n":12,"m":12,', js, fixed = TRUE))
    expect_true(grepl('"n":{"n":5,"m":5,', js, fixed = TRUE))
    # Deletion: anchor offset, 2 deleted bases; the op starts one base after the anchor
    dj = blob_json(P$blobs[["chrT:300:CAG>C"]])
    expect_true(grepl(sprintf('"site":[%d,3,"",2]', PILEUP_WINDOW), dj, fixed = TRUE))
    expect_true(grepl(sprintf("[%d,-2]", PILEUP_WINDOW + 1L), dj, fixed = TRUE))
    ij = blob_json(P$blobs[["chrT:450:C>CGG"]])
    expect_true(grepl(sprintf('[%d,"+GG"]', PILEUP_WINDOW), ij, fixed = TRUE))
    scripts = pileup_scripts(P)
    expect_true(grepl('window.PILEUP_INDEX = {"chrT:150:A>T":[1,12,5,7,5,2,0,7,0,5,0,', scripts, fixed = TRUE))
    expect_true(grepl(sprintf('id="%s"', PILEUP_DATA_ID), scripts, fixed = TRUE))
  }
})

test_that("tumour-only runs carry no normal, and caps bound what is drawn and embedded", {
  skip_if(!pileup_have_samtools(), "samtools not on the PATH")
  fx = make_pileup_fixture(tempfile("pileup_fx_") |> (\(d) { dir.create(d); d })())
  fx$write_aln(fx$tum, "S_tumor")
  ctx = list(sample_dir = fx$dir, sample_id = "S")
  P = build_pileups(fx$vt, list(), NULL, list(fasta = fx$fa, max_reads = 10), ctx)
  ix = index_table(P)
  expect_true(all(is.na(ix$n_dp)))
  expect_false(P$meta$has_normal)
  js = blob_json(P$blobs[["chrT:150:A>T"]])
  expect_true(grepl('"n":null}', js, fixed = TRUE))
  # Counts use all 12 reads, the view lists 10
  expect_equal(ix[key == "chrT:150:A>T"]$t_dp, 12)
  expect_true(grepl('"t":{"n":12,"m":10,', js, fixed = TRUE))
  # A budget too small for any view keeps the counts
  tiny = build_pileups(fx$vt, list(), NULL, list(fasta = fx$fa, max_mb = 1e-5), ctx)
  expect_equal(length(tiny$blobs), 0L)
  expect_equal(tiny$stats$n_over_budget, 3L)
  expect_true(all(index_table(tiny)$blob == 0))
  # key mode with no key findings: counts only
  key = build_pileups(fx$vt, list(), NULL, list(fasta = fx$fa, mode = "key"), ctx)
  expect_equal(length(key$blobs), 0L)
  expect_equal(key$stats$n_ok, 3L)
})

test_that("missing or wrong inputs turn the feature off with a reason instead of failing", {
  skip_if(!pileup_have_samtools(), "samtools not on the PATH")
  fx = make_pileup_fixture(tempfile("pileup_fx_") |> (\(d) { dir.create(d); d })())
  ctx = list(sample_dir = fx$dir, sample_id = "S")
  # No alignment yet
  expect_equal(build_pileups(fx$vt, list(), NULL, list(fasta = fx$fa), ctx)$status, "no_inputs")
  bam = fx$write_aln(fx$tum, "S_tumor")
  # Not requested: silent
  expect_equal(build_pileups(fx$vt, list(), NULL, list(mode = "auto"), ctx)$status, "off")
  expect_equal(build_pileups(fx$vt, list(), NULL, list(mode = "none", fasta = fx$fa), ctx)$status, "off")
  # Asked for by name without a FASTA, or with one that is missing or unindexed: a notice
  expect_equal(build_pileups(fx$vt, list(), NULL, list(mode = "slim"), ctx)$status, "no_inputs")
  expect_equal(build_pileups(fx$vt, list(), NULL, list(fasta = file.path(fx$dir, "nope.fa")), ctx)$status, "no_inputs")
  # A FASTA of another assembly: same contig name, different length
  other = file.path(fx$dir, "other.fa")
  writeLines(c(">chrT", substr(fx$ref, 1, 650)), other)
  system2("samtools", c("faidx", shQuote(other)))
  wrong = build_pileups(fx$vt, list(), NULL, list(fasta = other), ctx)
  expect_equal(wrong$status, "ref_mismatch")
  expect_match(wrong$reason, "not the tumour alignment's reference")
  # An alignment without its index is not used
  unlink(paste0(bam, ".bai"))
  expect_equal(build_pileups(fx$vt, list(), NULL, list(fasta = fx$fa), ctx)$status, "no_inputs")
})

test_that("a failed extraction is reported as failed, never as zero reads", {
  skip_if(!pileup_have_samtools(), "samtools not on the PATH")
  fx = make_pileup_fixture(tempfile("pileup_fx_") |> (\(d) { dir.create(d); d })())
  bam = fx$write_aln(fx$tum, "S_tumor")
  sites = pileup_sites(fx$vt, "vcf")
  # The alignment disappears between the header check and the read
  res = pileup_run(sites, list(tumour = file.path(fx$dir, "gone.bam")), fx$fa)
  expect_type(res$tumour, "character")
  expect_match(res$tumour, "samtools view failed")
  ok = pileup_run(sites, list(tumour = bam), fx$fa)
  expect_s3_class(ok$tumour, "data.table")
  expect_gt(nrow(ok$tumour), 0)
})

test_that("alignments are found under the sample directory by sample id", {
  d = tempfile("pileup_loc_"); dir.create(file.path(d, "bamfiles"), recursive = TRUE)
  for (f in c("S_tumor.bam", "S_tumor.bam.bai", "S_normal.cram", "S_normal.cram.crai", "X_tumor.bam"))
    file.create(file.path(d, "bamfiles", f))
  loc = pileup_locate(d, "S")
  expect_equal(basename(loc$tumour), "S_tumor.bam")
  expect_equal(basename(loc$normal), "S_normal.cram")
  # Another sample's file is not picked up, and a file without an index is reported
  other = pileup_locate(d, "X")
  expect_null(other$tumour)
  expect_match(other$problems, "no index")
  # With no file named for the sample, a single candidate is taken and several are not guessed between
  z = pileup_locate(d, "Z")
  expect_equal(basename(z$normal), "S_normal.cram")
  expect_null(z$tumour)
})

test_that("a tumour alignment that cannot be read marks its variants failed in what is embedded", {
  skip_if(!pileup_have_samtools(), "samtools not on the PATH")
  fx = make_pileup_fixture(tempfile("pileup_fx_") |> (\(d) { dir.create(d); d })())
  bam = fx$write_aln(fx$tum, "S_tumor")
  # A truncated index: the header still reads, the region query does not
  writeBin(raw(8), paste0(bam, ".bai"))
  P = suppressMessages(build_pileups(fx$vt, list(), NULL, list(fasta = fx$fa),
                                     list(sample_dir = fx$dir, sample_id = "S")))
  expect_equal(P$status, "ok")
  expect_equal(P$stats$n_failed, 3L)
  expect_equal(length(P$blobs), 0L)
  expect_match(P$stats$failures, "samtools view failed")
  # status 0 and nulls, not zero counts
  expect_true(grepl('"chrT:150:A>T":[0,null,null,null,null,null,null,null,null,null,null,null,0]',
                    pileup_scripts(P), fixed = TRUE))
  expect_match(as.character(pileup_footnote(P)), "Extraction failed for 3 variants")
})

# --- gene models under the read views ------------------------------------------------------------

write_transcripts = function(repo, reference, rows, declared = reference) {
  d = file.path(repo, "assets", "references", reference)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  con = gzfile(file.path(d, "transcripts.tsv.gz"), "wt")
  writeLines(c(paste("# reference:", declared), "# source: test.gtf",
               paste(c("gene", "transcript", "chrom", "strand", "tx_start", "tx_end", "cds_start", "cds_end",
                       "exon_starts", "exon_ends", "choice"), collapse = "\t"), rows), con)
  close(con)
  repo
}
tx_rows = c(
  paste(c("G1", "TX1.2", "chrT", "+", 100, 600, 120, 580, "100,290", "160,600", "MANE Select"), collapse = "\t"),
  paste(c("NC1", "TXN.1", "chrT", "-", 90, 200, "", "", "90", "200", "longest"), collapse = "\t"),
  paste(c("BIG", "TXB.1", "chrT", "+", 1, 700, 10, 690, "1", "700", "longest"), collapse = "\t"),
  paste(c("OTHER", "TXO.1", "chrT", "+", 1, 700, "", "", "1", "700", "longest"), collapse = "\t"),
  paste(c("FAR", "TXF.1", "chrU", "+", 100, 600, 120, 580, "100", "600", "longest"), collapse = "\t"))

test_that("transcript models load by reference, and a wrong or missing asset gives none", {
  repo = write_transcripts(tempfile("repo_"), "hg38", tx_rows)
  tx = pileup_load_transcripts(repo, "hg38")
  expect_equal(nrow(tx), 5L)
  expect_equal(attr(tx, "source"), "test.gtf")
  expect_true(is.integer(tx$cds_start) && is.na(tx[gene == "NC1"]$cds_start))
  expect_equal(tx[gene == "G1"]$exon_starts, "100,290")
  expect_null(pileup_load_transcripts(repo, "t2t"))
  expect_null(pileup_load_transcripts(NULL, "hg38"))
  bad = write_transcripts(tempfile("repo_"), "t2t", tx_rows, declared = "hg38")
  expect_message(expect_null(pileup_load_transcripts(bad, "t2t")), "declare reference hg38")
})

test_that("the bundled transcript models load for both references and place known genes", {
  for (ref in c("hg38", "t2t")) {
    tx = pileup_load_transcripts(repo_root, ref)
    expect_gt(nrow(tx), 19000L)
    expect_true(all(c("TP53", "BRAF", "EWSR1") %in% tx$gene), info = ref)
    expect_equal(lengths(strsplit(tx$exon_starts, ",")), lengths(strsplit(tx$exon_ends, ",")))
    expect_true(all(tx$tx_start <= tx$tx_end))
    expect_equal(tx[gene == "TP53"]$strand, "-")
    expect_equal(lengths(strsplit(tx[gene == "TP53"]$exon_starts, ",")), 11L)
  }
})

test_that("a view gets the models overlapping its window: its own gene first, coding next, three at most", {
  tx = pileup_load_transcripts(write_transcripts(tempfile("repo_"), "hg38", tx_rows), "hg38")
  # `key` assigned after: data.table(key = ...) is the sort-key argument
  sites = data.table(chrom = c("chrT", "chrT", "chrV"),
                     win_start = c(100L, 601L, 100L), win_end = c(200L, 650L, 200L))
  sites[, key := c("a", "b", "c")]
  m = pileup_gene_models(sites, tx, list(a = "NC1", b = "G1", c = "X")[sites$key])
  # a: NC1 is the variant's own gene, then the coding ones by length; OTHER (non-coding) is the fourth and dropped
  expect_equal(m$by$a, c("TXN.1", "TXB.1", "TX1.2"))
  # b: one base past G1's last (600), so G1 does not overlap; 1-based inclusive on both sides
  expect_equal(m$by$b, c("TXB.1", "TXO.1"))
  expect_null(m$by$c)
  expect_setequal(m$tx$transcript, c("TXN.1", "TXB.1", "TX1.2", "TXO.1"))
  sites[2, win_start := 600L]
  expect_true("TX1.2" %in% pileup_gene_models(sites, tx)$by$b)
  expect_null(pileup_gene_models(sites, NULL))
  js = pileup_gene_json(tx[gene %in% c("G1", "NC1")])
  expect_equal(unname(js["TX1.2"]), '["G1",1,100,600,120,580,[100,290],[160,600],"MANE Select"]')
  expect_equal(unname(js["TXN.1"]), '["NC1",-1,90,200,null,null,[90],[200],"longest"]')
})

test_that("gene models are embedded beside the read views, charged to the same budget, and optional", {
  skip_if(!pileup_have_samtools(), "samtools not on the PATH")
  fx = make_pileup_fixture(tempfile("pileup_fx_") |> (\(d) { dir.create(d); d })())
  fx$write_aln(fx$tum, "S_tumor")
  repo = write_transcripts(tempfile("repo_"), "hg38", tx_rows[1:2])
  ctx = list(sample_dir = fx$dir, sample_id = "S", repo_dir = repo, reference = "hg38")
  P = build_pileups(fx$vt, list(), NULL, list(fasta = fx$fa), ctx)
  expect_equal(P$status, "ok", info = P$reason)
  expect_equal(P$genes$status, "ok")
  # 150 +/- 50 overlaps both models, G1 (the variant's symbol) first; 300 and 450 overlap G1 only
  expect_equal(P$genes$by[["chrT:150:A>T"]], c("TX1.2", "TXN.1"))
  expect_equal(P$genes$by[["chrT:450:C>CGG"]], "TX1.2")
  expect_setequal(names(P$genes$tx), c("TX1.2", "TXN.1"))
  expect_equal(P$stats$bytes, sum(nchar(P$blobs)) + sum(nchar(P$genes$tx)))
  out = pileup_scripts(P)
  expect_match(out, 'window.PILEUP_GENES = {source:"test.gtf",tx:{', fixed = TRUE)
  expect_match(out, '"chrT:150:A>T":["TX1.2","TXN.1"]', fixed = TRUE)
  expect_match(as.character(pileup_footnote(P)), "one transcript per gene")
  # The blob itself is unchanged by the gene track: same format version, no gene fields
  expect_false(grepl("TX1.2", blob_json(P$blobs[["chrT:150:A>T"]]), fixed = TRUE))

  # No asset for the reference: views as before, and the footnote says why there is no track
  none = build_pileups(fx$vt, list(), NULL, list(fasta = fx$fa), modifyList(ctx, list(reference = "t2t")))
  expect_equal(none$status, "ok")
  expect_equal(none$genes$status, "no_asset")
  expect_match(pileup_scripts(none), "window.PILEUP_GENES = null;", fixed = TRUE)
  expect_match(as.character(pileup_footnote(none)), "no gene track")
})
