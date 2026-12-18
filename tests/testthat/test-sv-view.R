# SV read views (R/sv_view.R): frames, the awk reduction, chains and junction classes, support,
# and the extraction end to end on a BAM built from SAM text (skips without samtools / awk)

svx_rec = function(...) {
  rows = list(...)
  dt = rbindlist(lapply(rows, function(r) as.data.table(r)))
  for (cn in c("flag", "pos", "mapq", "rlen", "qlen", "lc", "rc")) set(dt, j = cn, value = as.integer(dt[[cn]]))
  dt
}
svx_row = function(q, flag, chrom, pos, rlen, lc, rc, ind = ".", sa = ".", hp = ".", qlen = rlen, mapq = 60)
  list(qname = q, flag = flag, chrom = chrom, pos = pos, mapq = mapq, rlen = rlen, qlen = qlen, lc = lc, rc = rc,
       ind = ind, sa = sa, hp = hp)
svx_call = function(...) {
  d = list(id = "sv1", svtype = "DEL", svclass = "DEL", chrom_a = "chr1", pos_a = 2000L, chrom_b = "chr1", pos_b = 3000L,
           orient_a = 1L, orient_b = -1L, sv_len = 1000, support = 3L)
  as.data.table(utils::modifyList(d, list(...)))
}

test_that("Severus breakend pairs take their orientation from STRANDS, by record suffix", {
  f = tempfile(fileext = ".vcf")
  writeLines(c("##fileformat=VCFv4.2",
               "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS",
               "chr3\t100\tsv_BND1_1\tN\t]chr12:900]N\t60\tPASS\tSVTYPE=BND;MATE_ID=sv_BND1_2;STRANDS=+-\tGT:DV\t0/1:9",
               "chr12\t900\tsv_BND1_2\tN\tN[chr3:100[\t60\tPASS\tSVTYPE=BND;MATE_ID=sv_BND1_1;STRANDS=+-\tGT:DV\t0/1:9",
               "chr5\t100\tsv_BND2_1\tN\tN]chr5:700]\t60\tPASS\tSVTYPE=BND;MATE_ID=sv_BND2_2;STRANDS=++\tGT:DV\t0/1:4",
               "chr5\t700\tsv_BND2_2\tN\tN]chr5:100]\t60\tPASS\tSVTYPE=BND;MATE_ID=sv_BND2_1;STRANDS=++\tGT:DV\t0/1:4"), f)
  sv = parse_sv_vcf(f, "severus")
  a = sv[id == "sv_BND1_1"]
  # The brackets alone read -1 / +1 here; the reads end at the `_1` side
  expect_equal(c(a$orient_a, a$orient_b), c(1L, -1L))
  b = sv[id == "sv_BND2_1"]
  expect_equal(c(b$orient_a, b$orient_b), c(1L, 1L))
  # Without a usable STRANDS the ALT reading stands
  ori = .sv_orientation("]chr12:900]N", "BND")
  expect_equal(.sv_orientation_strands(ori, "x_1", "]chr12:900]N", NA_character_), ori)
  expect_equal(.sv_orientation_strands(ori, "noSuffix", "]chr12:900]N", "+-"), ori)
})

test_that("frames: a short span is one linear panel, a far or interchromosomal pair two", {
  sv = data.table(id = c("del", "ins", "tra", "far", "sgl"),
                  chrom_a = c("chr1", "chr1", "chr3", "chr2", "chr4"), pos_a = c(10000L, 500L, 5000L, 1000000L, 9000L),
                  chrom_b = c("chr1", "chr1", "chr10", "chr2", NA), pos_b = c(40000L, 500L, 7000L, 2000000L, NA))
  fr = sv_view_frames(sv, window = 2000L)
  expect_equal(fr[id == "del", .(k, start, end, kind)], data.table(k = 0L, start = 1000L, end = 49000L, kind = "linear"))
  expect_equal(fr[id == "ins", .(start, end)], data.table(start = 1L, end = 2500L))   # clipped at 1
  expect_equal(fr[id == "tra", kind], c("split", "split"))
  expect_equal(fr[id == "tra", chrom], c("chr3", "chr10"))
  expect_equal(fr[id == "far", .N], 2L)
  expect_equal(fr[id == "sgl", .(k, kind)], data.table(k = 0L, kind = "linear"))
  # A known contig length caps the panel
  expect_equal(sv_view_frames(sv[1], 2000L, chrom_lens = c(chr1 = 45000))$end, 45000L)
  # ... also when only some panels of a longer table run past their contig's end
  capped = sv_view_frames(sv, 2000L, chrom_lens = c(chr1 = 45000, chr3 = 1e9, chr10 = 1e9))
  expect_equal(capped[id == "del", end], 45000L)
  expect_equal(capped[id != "del", end], fr[id != "del", end])
})

test_that("order: tier 1-2 SV key findings first, then table order; rows without a position are left out", {
  sv = data.table(id = c("a", "b", "c", "d", "e", "f"), chrom_a = c("chr1", "chr1", NA, "chr1", "chr1", "chr1"),
                  pos_a = 1:6, support = c(5L, 50L, 99L, NA, 1L, 2L))
  # Without a table order, the rows as given (support no longer decides)
  expect_equal(sv$id[sv_view_order(sv)], c("a", "b", "d", "e", "f"))
  tab = c(6L, 4L, 2L, 1L, 3L, 5L)                     # f d b a c e, as the table shows them
  expect_equal(sv$id[sv_view_order(sv, NULL, tab)], c("f", "d", "b", "a", "e"))
  f = data.table(type = c("SV", "SV", "SV", "CNA"), tier = c(2L, 1L, 3L, 1L),
                 source_id = c("x,e", "a", "b", "f"))
  expect_equal(sv$id[sv_view_order(sv, f, tab)], c("a", "e", "f", "d", "b"))
  # A small cap keeps the findings plus a prefix of the table order
  expect_equal(sv$id[sv_view_order(sv, f, tab, max_svs = 3)], c("a", "e", "f"))
  expect_equal(sv$id[sv_view_order(sv, NULL, tab, max_svs = 2)], c("f", "d"))
  # A finding without a position still has no view
  expect_equal(sv$id[sv_view_order(sv, data.table(type = "SV", tier = 1L, source_id = "c"), tab)],
               c("f", "d", "b", "a", "e"))
})

test_that("the awk reduction keeps extent, clips and large indels of the alignment and of each SA entry", {
  skip_if(!nzchar(Sys.which("awk")), "awk not available")
  d = tempfile("svx_"); dir.create(d)
  prog = file.path(d, "r.awk"); writeLines(SVV_AWK, prog)
  sam = file.path(d, "in.txt")
  writeLines(c("r1\t0\tchr1\t1001\t60\t200S500M40D10M5I300M100D200M50S\tSA:Z:chr5,7001,-,150S50M20D30M800S,37,3;\tHP:i:2",
               "NA\t16\tchr1\t5\t7\t100M\tHP:i:1",
               "r3\t4\t*\t0\t0\t*"), sam)
  out = file.path(d, "out.txt")
  system2("awk", c("-v", "MIN=30", "-f", shQuote(prog), shQuote(sam)), stdout = out)
  r = sv_view_read_out(out)
  expect_equal(nrow(r), 2L)                       # the unmapped record is dropped
  expect_equal(r$qname, c("r1", "NA"))            # a read named NA stays a name
  a = r[1]
  expect_equal(c(a$rlen, a$qlen, a$lc, a$rc), c(1150L, 1015L, 200L, 50L))
  expect_equal(a$ind, "D500:40;D850:100;")        # the 5 bp insertion is under MIN
  expect_equal(a$sa, "chr5,7001,-,100,80,150,800,37;")
  expect_equal(a$hp, "2")
  expect_equal(sv_view_parse_indels(a$ind), data.table(type = c("D", "D"), off = c(500L, 850L), len = c(40L, 100L)))
  expect_equal(r[2]$sa, ".")
  # An empty result is an empty table with the columns, not an error
  expect_equal(nrow(sv_view_read_out(file.path(d, "none.txt"))), 0L)
})

test_that("junction classes follow the read: deletion, duplication, both inversions, translocation, insertion", {
  one = function(a, b) {
    seg = sv_view_segments(svx_rec(a, b))
    sv_view_junctions(seg)
  }
  # forward read, second segment downstream: deletion-type
  j = one(svx_row("r", 0, "chr1", 1001, 1000, 0, 1000), svx_row("r", 2048, "chr1", 3001, 1000, 1000, 0))
  expect_equal(c(j$p1, j$o1, j$p2, j$o2, j$cls), c(2000L, 1L, 3001L, -1L, SVV_CLASS[["del"]]))
  # reverse read with the same deletion: read order is the other way round, the class is not
  j = one(svx_row("r", 16, "chr1", 3001, 1000, 1000, 0), svx_row("r", 2064, "chr1", 1001, 1000, 0, 1000))
  expect_equal(c(sort(c(j$p1, j$p2)), j$cls), c(2000L, 3001L, SVV_CLASS[["del"]]))
  # second segment upstream of the first: duplication-type
  j = one(svx_row("r", 0, "chr1", 3001, 1000, 0, 1000), svx_row("r", 2048, "chr1", 1001, 1000, 1000, 0))
  expect_equal(j$cls, SVV_CLASS[["dup"]])
  # strand flip, both ends kept on the left / on the right
  j = one(svx_row("r", 0, "chr1", 1001, 1000, 0, 1000), svx_row("r", 2064, "chr1", 4001, 1000, 0, 1000))
  expect_equal(c(j$o1, j$o2, j$cls), c(1L, 1L, SVV_CLASS[["inv_ll"]]))
  j = one(svx_row("r", 16, "chr1", 1001, 1000, 0, 1000), svx_row("r", 2048, "chr1", 4001, 1000, 1000, 0))
  expect_equal(c(j$o1, j$o2, j$cls), c(-1L, -1L, SVV_CLASS[["inv_rr"]]))
  # another contig
  j = one(svx_row("r", 0, "chr1", 1001, 1000, 0, 1000), svx_row("r", 2048, "chr9", 501, 1000, 1000, 0))
  expect_equal(j$cls, SVV_CLASS[["tra"]])
  # adjacent on the reference with 400 unaligned read bases between: insertion; with none: nothing
  j = one(svx_row("r", 0, "chr1", 1001, 1000, 0, 1400), svx_row("r", 2048, "chr1", 2001, 1000, 1400, 0))
  expect_equal(j$cls, SVV_CLASS[["ins"]])
  j = one(svx_row("r", 0, "chr1", 1001, 1000, 0, 1000), svx_row("r", 2048, "chr1", 2001, 1000, 1000, 0))
  expect_equal(j$cls, SVV_CLASS[["none"]])
})

test_that("segments named only by an SA tag join the chain, and a fetched copy wins over the SA one", {
  rec = svx_rec(svx_row("r", 0, "chr1", 1001, 1000, 0, 1500, ind = "D100:60;", sa = "chr1,3001,+,1000,1000,1000,500,60;chr8,901,-,500,500,0,2000,20;", hp = "1"),
                svx_row("r", 2048, "chr1", 3001, 1000, 1000, 500, sa = "chr1,1001,+,1000,1000,0,1500,60;chr8,901,-,500,500,0,2000,20;"))
  seg = sv_view_segments(rec)
  expect_equal(nrow(seg), 3L)
  expect_equal(seg$fetched, c(TRUE, TRUE, FALSE))
  expect_equal(seg$chrom, c("chr1", "chr1", "chr8"))     # read order by query offset
  expect_equal(seg$ind[1], "D100:60;")                    # not overwritten by the SA copy
  expect_true(all(seg$hp == 1L))
  expect_equal(sv_view_junctions(seg)$cls, c(SVV_CLASS[["del"]], SVV_CLASS[["tra"]]))
})

test_that("support: a junction must join both breakpoints in the called orientation", {
  j = data.table(rid = 1:4, ord = 1L, c1 = "chr1", p1 = c(2000L, 2050L, 2000L, 2500L), o1 = c(1L, 1L, -1L, 1L),
                 c2 = "chr1", p2 = c(3001L, 2960L, 3001L, 3001L), o2 = -1L, qgap = 0L, cls = 1L)
  expect_equal(sv_view_junction_supports(j, svx_call()), c(TRUE, TRUE, FALSE, FALSE))
  # an orientation the call does not state is not tested
  expect_equal(sv_view_junction_supports(j, svx_call(orient_a = NA_integer_)), c(TRUE, TRUE, TRUE, FALSE))
  # either end of the junction may be A
  sw = copy(j)[, `:=`(p1 = p2, o1 = o2, p2 = p1, o2 = o1)]
  expect_equal(sv_view_junction_supports(sw, svx_call()), c(TRUE, TRUE, FALSE, FALSE))
  # an insertion call takes insertion-type junctions at its site only
  ji = data.table(rid = 1:2, ord = 1L, c1 = "chr1", p1 = 2000L, o1 = 1L, c2 = "chr1", p2 = 2001L, o2 = -1L, qgap = 300L, cls = c(2L, 1L))
  expect_equal(sv_view_junction_supports(ji, svx_call(svtype = "INS", chrom_b = NA_character_, pos_b = NA_integer_)), c(TRUE, FALSE))
  # ... also in the shape Severus writes it: END = POS, so both "breakpoints" are the site, orientations NA
  expect_equal(sv_view_junction_supports(ji, svx_call(svtype = "INS", pos_b = 2000L, orient_a = NA_integer_, orient_b = NA_integer_)), c(TRUE, FALSE))
})

test_that("support: CIGAR events add up to the called length per read", {
  ind = data.table(rid = c(1L, 2L, 2L, 3L, 4L), ord = 1L, type = c("D", "D", "D", "D", "I"),
                   pos = c(2001L, 2001L, 2600L, 2001L, 2500L), len = c(1000L, 550L, 400L, 300L, 1000L))
  expect_equal(sv_view_indel_supports(ind, svx_call()), c(TRUE, TRUE, TRUE, FALSE, FALSE))
  # a duplication aligned as an insertion inside its span
  expect_equal(sv_view_indel_supports(ind, svx_call(svtype = "DUP")), c(FALSE, FALSE, FALSE, FALSE, TRUE))
  ins = svx_call(svtype = "INS", pos_a = 2400L, pos_b = 2400L, sv_len = 950)
  expect_equal(sv_view_indel_supports(ind, ins), c(FALSE, FALSE, FALSE, FALSE, TRUE))
  # other types take no indel support; nothing to test is all FALSE, not an error
  expect_false(any(sv_view_indel_supports(ind, svx_call(svtype = "BND"))))
  expect_equal(sv_view_indel_supports(ind[0], svx_call()), logical(0))
})

test_that("one sample of a view: counts before downsampling, coverage with the deletion taken out", {
  rec = svx_rec(
    svx_row("s1", 0, "chr1", 1001, 1000, 0, 1000, sa = "chr1,3001,+,1000,1000,1000,0,60;", hp = "1"),
    svx_row("s1", 2048, "chr1", 3001, 1000, 1000, 0, sa = "chr1,1001,+,1000,1000,0,1000,60;", hp = "1"),
    svx_row("s2", 0, "chr1", 1501, 2500, 0, 0, ind = "D500:1000;", qlen = 1500),
    svx_row("r1", 16, "chr1", 1001, 3000, 0, 0),
    svx_row("o1", 0, "chr1", 1201, 500, 0, 0))
  seg = sv_view_segments(rec); junc = sv_view_junctions(seg)
  pan = data.table(id = "sv1", k = 0L, chrom = "chr1", start = 1001L, end = 4000L, kind = "linear")
  s = sv_view_sample(seg, junc, svx_call(), pan, max_reads = 10L)
  expect_equal(c(s$n, s$sup, s$ref), c(4L, 2L, 1L))
  expect_match(s$json, '"n":4,"m":4,"sup":2,"ref":1', fixed = TRUE)
  expect_match(s$json, "[0,999,0,2000,1,2,1]", fixed = TRUE)     # one arc for both supporting reads
  ind = sv_view_indels(seg)
  cov = sv_view_coverage(seg, ind, pan, bins = 6L)                # 500 bp bins
  expect_equal(cov, c(3L, 3L, 1L, 1L, 3L, 3L))
  # listed reads are capped, supporting ones kept; the counts are not
  s2 = sv_view_sample(seg, junc, svx_call(), pan, max_reads = 2L)
  expect_match(s2$json, '"n":4,"m":2,"sup":2', fixed = TRUE)
  # no read over the panel: NULL, which the driver writes as an empty sample
  expect_null(sv_view_sample(seg, junc, svx_call(), copy(pan)[, `:=`(start = 900001L, end = 902000L)]))
})

test_that("a deletion that swallows the panel empties it: gap on the read, no coverage, not a reference read", {
  # one read, 1..10000, with bases 501..8500 deleted; the panel sits wholly inside the deletion
  rec = svx_rec(svx_row("g1", 0, "chr1", 1, 10000, 0, 0, ind = "D500:8000;", qlen = 2000),
                svx_row("g2", 0, "chr1", 1, 2900, 0, 0, ind = "D500:2000;", qlen = 900))
  seg = sv_view_segments(rec); junc = sv_view_junctions(seg)
  pan = data.table(id = "sv1", k = 0L, chrom = "chr1", start = 1801L, end = 3200L, kind = "linear")
  s = sv_view_sample(seg, junc, svx_call(), pan, max_reads = 10L)
  expect_equal(c(s$n, s$sup, s$ref), c(2L, 0L, 0L))
  expect_match(s$json, "[0,0,-1300,8000,0]", fixed = TRUE)        # the gap, from left of the panel
  expect_match(s$json, "[0,0,-1300,2000,0]", fixed = TRUE)
  # g2's deletion ends in view (2501): one arc from there out of the view; g1's has no end in view
  expect_match(s$json, '"a":[[0,700,-1,0,1,1,0]]', fixed = TRUE)
  # deleted over breakpoint A only (1951..2050), straight across B: still not a reference read
  rec2 = svx_rec(svx_row("h1", 0, "chr1", 1001, 3000, 0, 0, ind = "D950:100;", qlen = 2900),
                 svx_row("h2", 0, "chr1", 1001, 3000, 0, 0))
  seg2 = sv_view_segments(rec2)
  s2 = sv_view_sample(seg2, sv_view_junctions(seg2), svx_call(), copy(pan)[, `:=`(start = 1001L, end = 4000L)])
  expect_equal(c(s2$n, s2$sup, s2$ref), c(2L, 0L, 1L))
  cov = sv_view_coverage(seg, sv_view_indels(seg), pan, bins = 2L)
  expect_equal(cov, c(0L, 1L))                                    # g2 from 2501 to 2900: 400 of 700 bases
})

test_that("build_sv_views() is off without alignments and says why only when asked", {
  d = tempfile("svx_"); dir.create(d)
  sv = svx_call()
  ctx = list(sample_dir = d, sample_id = "S", repo_dir = repo_root, reference = "hg38")
  expect_equal(build_sv_views(sv, NULL, list(mode = "none"), ctx)$status, "off")
  expect_equal(build_sv_views(sv, NULL, list(mode = "auto"), ctx)$status, "off")
  expect_equal(suppressMessages(build_sv_views(sv, NULL, list(mode = "all"), ctx))$status, "no_inputs")
  expect_equal(build_sv_views(sv[0], NULL, list(mode = "all"), ctx)$status, "off")
  expect_null(sv_view_hint(list(status = "off")))
  expect_null(sv_view_panel(list(status = "off")))
})

# A BAM over a 6 kb contig: 3 reads split across a 1 kb deletion, 1 read with it in the CIGAR, 2 reference
# reads, and a normal with reference reads only
svx_bam = function(dir, name, reads) {
  seq = function(n) strrep("A", n)
  qlen = function(cig) {
    m = regmatches(cig, gregexpr("[0-9]+[MIS=X]", cig))[[1]]
    sum(as.integer(sub("[A-Z=]$", "", m)))
  }
  lines = c("@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chr1\tLN:6000", "@SQ\tSN:chr2\tLN:6000",
            vapply(reads, function(r) paste(r$q, r$flag, r$chrom, r$pos, 60, r$cig, "*", 0, 0, seq(qlen(r$cig)), "*",
                                            paste(r$tags, collapse = "\t"), sep = "\t"), character(1)))
  lines = sub("\t$", "", lines)
  sam = file.path(dir, paste0(name, ".sam")); bam = file.path(dir, paste0(name, ".bam"))
  writeLines(lines, sam)
  system2("samtools", c("sort", "-o", shQuote(bam), shQuote(sam)), stdout = FALSE, stderr = FALSE)
  system2("samtools", c("index", shQuote(bam)))
  bam
}

test_that("end to end on a BAM: counts, blobs, an n/a for a failed extraction", {
  skip_if(!sv_view_have_tools(), "samtools / awk not available")
  skip_if(!sv_view_supported(), "samtools view has no --keep-tag")
  d = tempfile("svx_"); dir.create(d)
  rd = function(q, flag, pos, cig, ..., chrom = "chr1") list(q = q, flag = flag, chrom = chrom, pos = pos, cig = cig, tags = c(...))
  tum = c(
    lapply(1:3, function(i) rd(paste0("s", i), 0, 1001 + i, sprintf("%dM1500S", 1000 - i), "SA:Z:chr1,3001,+,1000S1500M,60,0;", "HP:i:1")),
    lapply(1:3, function(i) rd(paste0("s", i), 2048, 3001, sprintf("%dH1500M", 1000 - i), sprintf("SA:Z:chr1,%d,+,%dM1500S,60,0;", 1001 + i, 1000 - i), "HP:i:1")),
    list(rd("c1", 0, 1201, "800M1000D900M"), rd("r1", 16, 501, "3500M"), rd("r2", 0, 1500, "1000M")))
  nor = list(rd("n1", 0, 501, "4000M"), rd("n2", 16, 1001, "3000M"))
  svx_bam(d, "S_tumor", tum); svx_bam(d, "S_normal", nor)
  sv = rbind(svx_call(), svx_call(id = "sv2", svtype = "BND", svclass = "translocation", chrom_b = "chr2", pos_b = 100L,
                                  sv_len = NA, support = 0L))
  ctx = list(sample_dir = d, sample_id = "S", repo_dir = repo_root, reference = "hg38")
  S = build_sv_views(sv, NULL, list(mode = "all", window = 500L), ctx)
  expect_equal(S$status, "ok")
  # three split reads and the CIGAR deletion support the call; r1 and r2 are reference; the normal has none
  expect_equal(unname(S$index$sv1), c(1, 4, 2, 0, 2, 1))
  expect_equal(unname(S$index$sv2[1:2]), c(1, 0))
  expect_equal(S$stats$n_blobs, 2L)
  blob = rawToChar(memDecompress(base64enc::base64decode(S$blobs[["sv1"]]), type = "gzip"))
  expect_match(blob, '"kind":"linear"', fixed = TRUE)
  expect_match(blob, '"call":{"t":"DEL","cls":"DEL","len":1000,"a":[0,500,1],"b":[0,1500,-1]}', fixed = TRUE)
  expect_false(grepl("\"(s1|c1|r1)\"", blob))                         # no read names
  expect_match(rawToChar(memDecompress(base64enc::base64decode(S$blobs[["sv2"]]), type = "gzip")), '"kind":"split"', fixed = TRUE)
  js = sv_view_scripts(S)
  expect_match(js, 'window.SV_VIEW_INDEX = {"sv1":[1,4,2,0,2,1]', fixed = TRUE)
  expect_match(js, 'id="sv-view-data"', fixed = TRUE)
  expect_match(as.character(sv_view_footnote(S)), "No read names, bases or qualities", fixed = TRUE)
  # the budget drops views, never counts
  S2 = build_sv_views(sv, NULL, list(mode = "all", window = 500L, max_mb = 1e-6), ctx)
  expect_equal(length(S2$blobs), 0L)
  expect_equal(unname(S2$index$sv1), c(1, 4, 2, 0, 2, 0))
  expect_match(as.character(sv_view_footnote(S2)), "priority 1&ndash;2 key findings, then the table from the top", fixed = TRUE)
  expect_match(as.character(sv_view_footnote(S2)), "embedded in that order while they fit", fixed = TRUE)
  expect_false(grepl("key findings, then the table", as.character(sv_view_footnote(S)), fixed = TRUE))
  # views are built in table order (SV_ORDER), after the tier 1-2 SV findings
  expect_equal(names(build_sv_views(sv, NULL, list(mode = "all", window = 500L), ctx, c(2L, 1L))$index), c("sv2", "sv1"))
  f = data.table(type = "SV", tier = 1L, source_id = "sv1")
  expect_equal(names(build_sv_views(sv, f, list(mode = "all", window = 500L), ctx, c(2L, 1L))$index), c("sv1", "sv2"))
  # an unreadable tumour alignment: a reason, never an empty table
  bad = file.path(d, "bad.bam"); writeLines("not a bam", bad); file.copy(file.path(d, "S_tumor.bam.bai"), paste0(bad, ".bai"))
  pan = sv_view_frames(sv[1], 500L)
  res = sv_view_run(pan, c(t = bad))
  expect_true(is.character(res$t))
  S3 = suppressMessages(build_sv_views(sv, NULL, list(mode = "all", tumour = bad), ctx))
  expect_equal(S3$status, "failed")
})
