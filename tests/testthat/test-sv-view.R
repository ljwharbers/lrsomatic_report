# SV views (R/sv_view.R): read windows, the CIGAR / SA reduction, the junction classification per orientation, selection order, the gene-model payload and the extraction end to end on a BAM built here from text (needs samtools and awk; skipped without them)

sv_row = function(id, svclass, svtype, ca, pa, cb = NA, pb = NA, oa = NA, ob = NA, len = NA, support = NA, ...) {
  data.table(id = id, svclass = svclass, svtype = svtype, chrom_a = ca, pos_a = as.integer(pa), gene_a = NA_character_,
             chrom_b = cb, pos_b = as.integer(pb), gene_b = NA_character_, sv_len = as.integer(len),
             support = as.integer(support), orient_a = as.integer(oa), orient_b = as.integer(ob),
             filter = "PASS", wl_rescue = NA_character_, ...)
}
svx_table = function() rbind(
  sv_row("tra", "translocation", "BND", "chrT", 1000, "chrU", 2000, 1, -1, support = 3),
  sv_row("del", "DEL", "DEL", "chrT", 3000, "chrT", 3200, 1, -1, len = 200, support = 3),
  sv_row("ins", "INS", "INS", "chrT", 4000, "chrT", 4000, len = 100, support = 1),
  sv_row("sgl", "single breakend", "sBND", "chrU", 4000, oa = 1, support = 1))

# SEQ and QUAL are "*": nothing here reads them, which is the point of the extraction
svx_fixture = function(dir = tempfile("svx_")) {
  dir.create(dir)
  rd = function(q, flag, chrom, pos, cigar, ...) paste(c(q, flag, chrom, pos, 60, cigar, "*", 0, 0, "*", "*", ...), collapse = "\t")
  reads = c(
    # Three reads across the chrT:1000 -> chrU:2000 junction: primary on chrT, supplementary on chrU
    unlist(lapply(1:3, function(i) c(
      rd(paste0("split", i), 0, "chrT", 601, "400M300S", "SA:Z:chrU,2000,+,400S300M,60,0;", if (i < 3) "HP:i:1"),
      rd(paste0("split", i), 2048, "chrU", 2000, "400H300M", "SA:Z:chrT,601,+,400M300S,60,0;", if (i < 3) "HP:i:1")))),
    # Two reads straight through chrT:1000, one of them named "NA"
    rd("ref1", 0, "chrT", 700, "600M"), rd("NA", 16, "chrT", 720, "600M", "HP:i:2"),
    # The reciprocal junction: starts just right of chrT:1000, clipped on its left
    rd("recip", 0, "chrT", 1010, "300S400M", "SA:Z:chrU,1700,+,300M400S,60,0;"),
    rd("uref", 0, "chrU", 1700, "600M"),
    # The 200 bp deletion at chrT:3000, twice; one read with a deletion of another length
    rd("del1", 0, "chrT", 2701, "300M200D300M"), rd("del2", 16, "chrT", 2711, "290M200D300M"),
    rd("del_other", 0, "chrT", 2701, "300M120D300M"),
    # ... and the same 200 bp written by the aligner as two gaps
    rd("del_split", 0, "chrT", 2701, "300M110D20M90D280M"),
    # The 100 bp insertion at chrT:4000, and a shorter one
    rd("ins1", 0, "chrT", 3801, "200M100I200M"), rd("ins_other", 0, "chrT", 3801, "200M40I200M"),
    # A single breakend at chrU:4000, kept on its left
    rd("sgl1", 0, "chrU", 3601, "400M150S"))
  sam = file.path(dir, "in.sam"); bam = file.path(dir, "S1_tumor.bam")
  writeLines(c("@HD\tVN:1.6\tSO:unsorted", "@SQ\tSN:chrT\tLN:6000", "@SQ\tSN:chrU\tLN:6000", reads), sam)
  stopifnot(system2("samtools", c("sort", "-o", shQuote(bam), shQuote(sam)), stderr = FALSE) == 0,
            system2("samtools", c("index", shQuote(bam))) == 0)
  list(dir = dir, bam = bam)
}
svx_ok = function() pileup_have_samtools() && nzchar(Sys.which("awk")) && sv_view_supported()
svx_json = function(b) rawToChar(memDecompress(base64enc::base64decode(b), type = "gzip"))
svx_ctx = function(fx) list(sample_dir = fx$dir, sample_id = "S1", repo_dir = repo_root, reference = "hg38")
svx_reads = function(sv, fx, opts = list(mode = "auto")) {
  prio = sv_view_priority(sv)
  build_sv_reads_(sv, list(prio = prio, order = sv_view_order(sv, prio)), opts, svx_ctx(fx))
}
svx_index = function(R, id) setNames(as.list(R$index[[id]]), SVVIEW_INDEX_FIELDS)

test_that("read windows: two sides, one merged window, one breakpoint", {
  sv = rbind(svx_table(), sv_row("near", "intra-chr breakend", "BND", "chrT", 5300, "chrT", 5000, -1, 1))
  s = sv_view_sides(sv)
  expect_equal(s[id == "tra", .(side, chrom, bp1, o1, k1)],
               data.table(side = 1:2, chrom = c("chrT", "chrU"), bp1 = c(1000L, 2000L), o1 = c(1L, -1L), k1 = 1:2))
  expect_equal(s[id == "tra", .(start, end)], data.table(start = c(500L, 1500L), end = c(1500L, 2500L)))
  # Both breakpoints of the deletion in one window, in genomic order
  expect_equal(s[id == "del", .(side, bp1, bp2, start, end)],
               data.table(side = 1L, bp1 = 3000L, bp2 = 3200L, start = 2500L, end = 3700L))
  # ... also when end A is the higher one: k says which end each breakpoint is
  expect_equal(s[id == "near", .(bp1, o1, k1, bp2, o2, k2)],
               data.table(bp1 = 5000L, o1 = 1L, k1 = 2L, bp2 = 5300L, o2 = -1L, k2 = 1L))
  expect_equal(nrow(s[id == "ins"]), 1L)
  expect_true(is.na(s[id == "ins", bp2]))
  expect_equal(nrow(s[id == "sgl"]), 1L)
})

test_that("a junction edge is an alignment end on the side the orientation names", {
  # Alignment 601-1000, clipped on its right
  expect_true(sv_view_edge(601L, 1000L, 0L, 300L, 1000L, 1L))
  expect_false(sv_view_edge(601L, 1000L, 0L, 300L, 1000L, -1L))
  expect_true(sv_view_edge(601L, 1000L, 0L, 300L, 1000L, NA_integer_))
  # Too far, too little clipped, no breakpoint
  expect_false(sv_view_edge(601L, 1000L, 0L, 300L, 1000L + SVVIEW_BP_TOL + 1L, 1L))
  expect_false(sv_view_edge(601L, 1000L, 0L, SVVIEW_MIN_CLIP - 1L, 1000L, 1L))
  expect_false(sv_view_edge(601L, 1000L, 0L, 300L, NA_integer_, 1L))
})

test_that("the extraction reduces CIGARs and SA tags and drops everything else", {
  skip_if(!svx_ok(), "samtools / awk not available")
  fx = svx_fixture()
  rec = sv_view_run(sv_view_sides(svx_table()), list(tumour = fx$bam))$tumour
  expect_equal(names(rec), SVVIEW_REC_COLS)
  # A read named "NA" stays a name
  expect_true("NA" %in% rec$qname)
  r = rec[qname == "split1" & chrom == "chrT"]
  expect_equal(list(r$pos, r$len, r$lc, r$rc, r$sa, r$hp), list(601L, 400L, 0L, 300L, "chrU,2000,+,300,400,0", "1"))
  # A hard clip counts as a clip
  expect_equal(rec[qname == "split1" & chrom == "chrU", .(len, lc, rc)], data.table(len = 300L, lc = 400L, rc = 0L))
  # Deletions negative, insertions positive, at their reference offset; a deletion adds to the length
  expect_equal(rec[qname == "del1", .(len, ind)], data.table(len = 800L, ind = "300:-200"))
  expect_equal(rec[qname == "ins1", .(len, ind)], data.table(len = 400L, ind = "200:100"))
})

test_that("reads are classed against the junction, by orientation", {
  skip_if(!svx_ok(), "samtools / awk not available")
  fx = svx_fixture()
  count = function(sv) {
    sd = sv_view_sides(sv)
    rec = sv_view_run(sd, list(tumour = fx$bam))$tumour
    rd = sv_view_reads(sv_view_classify(rec, sd, sv))
    list(reads = rd, sum = sv_view_summary(rd))
  }
  sv = svx_table()
  x = count(sv)
  s = function(i, f) x$sum[id == i][[f]]
  # Three split reads; two reads through end A and one through end B; the reciprocal read is neither
  expect_equal(c(s("tra", "sup"), s("tra", "ref_a"), s("tra", "ref_b")), c(3L, 2L, 1L))
  expect_equal(x$reads[id == "tra" & qname == "recip", cls], 0L)
  expect_equal(c(s("tra", "sup_hp1"), s("tra", "sup_hp2"), s("tra", "sup_hp0")), c(2L, 0L, 1L))
  # The deletion and insertion of the called length only; a deletion written as two gaps counts by their sum
  expect_equal(c(s("del", "sup"), s("ins", "sup"), s("sgl", "sup")), c(3L, 1L, 1L))
  expect_equal(x$reads[id == "del" & qname == "del_split", cls], 2L)
  expect_equal(x$reads[id == "del" & qname == "del_other", cls], 1L)
  expect_equal(x$reads[id == "ins" & qname == "ins_other", cls], 1L)

  # The opposite orientation is the reciprocal junction: one read, not three
  flipped = copy(sv)[id == "tra", `:=`(orient_a = -1L, orient_b = 1L)]
  expect_equal(count(flipped)$sum[id == "tra", sup], 1L)
  # Without an orientation either edge counts
  unor = copy(sv)[id == "tra", `:=`(orient_a = NA_integer_, orient_b = NA_integer_)]
  expect_equal(count(unor)$sum[id == "tra", sup], 4L)
  # A partner breakpoint elsewhere: the clipped edge alone is not support
  moved = copy(sv)[id == "tra", pos_b := 2500L]
  expect_equal(nrow(count(moved)$sum[id == "tra" & sup > 0]), 0L)
})

test_that("end to end: counts, blobs without read names, budget, failures", {
  skip_if(!svx_ok(), "samtools / awk not available")
  fx = svx_fixture()
  sv = svx_table()
  R = svx_reads(sv, fx)
  expect_equal(R$status, "ok")
  expect_equal(R$stats$n_ok, 4L)
  expect_equal(svx_index(R, "tra")[c("status", "t_sup", "t_ref_a", "t_ref_b", "t_sup_hp1", "blob")],
               list(status = 1, t_sup = 3, t_ref_a = 2, t_ref_b = 1, t_sup_hp1 = 2, blob = 1))
  # One breakpoint: no end B; no normal: no normal counts
  expect_true(is.na(svx_index(R, "ins")$t_ref_b))
  expect_true(is.na(svx_index(R, "tra")$n_sup))
  # The counts equal the callers' support here
  expect_equal(c(R$stats$n_compared, R$stats$n_disagree), c(4L, 0L))
  j = svx_json(R$blobs[["tra"]])
  expect_match(j, '^\\{"v":1,"id":"tra","sides":\\[\\{"c":"chrT","s":500,"e":1500,"bp":\\[500\\],"o":\\[1\\],"k":\\[1\\]\\},')
  expect_false(grepl("split|recip|ref1", j))
  expect_match(j, '"n":null\\}$')
  # A split read: its chrT segment (601-1000, offsets 101-501 half-open) ends at the breakpoint with a clipped right edge (8)
  expect_match(j, '[0,101,501,8,60,1,2,0]', fixed = TRUE)
  # ... and its supplementary (2) on side 2 starts there, clipped on its left (4); same link, so the same row
  expect_match(j, '[1,500,800,6,60,1,2,0]', fixed = TRUE)
  # A read through end A on the reverse strand (1), haplotype 2, class 1
  expect_match(j, '[0,220,820,1,60,2,1,4]', fixed = TRUE)
  # A CIGAR deletion in view: its first deleted base is 3001, offset 501
  expect_match(svx_json(R$blobs[["del"]]), ',[501,-200]]', fixed = TRUE)
  expect_match(svx_json(R$blobs[["del"]]), ',[501,-110,631,-90]]', fixed = TRUE)

  # Past the byte budget the counts stay and the blob goes
  tiny = svx_reads(sv, fx, list(mode = "auto", sv_max_mb = 0.0001))
  expect_equal(length(tiny$blobs), 0L)
  expect_equal(tiny$stats$n_over_budget, 4L)
  expect_equal(svx_index(tiny, "tra")[c("status", "t_sup", "blob")], list(status = 1, t_sup = 3, blob = 0))
  # The cap on extracted SVs
  expect_equal(svx_reads(sv, fx, list(mode = "auto", sv_max_svs = 2L))$stats$n_selected, 2L)

  # An unreadable tumour alignment is a failure, never a zero
  bad = tempfile("svx_bad_"); dir.create(bad)
  writeLines("not a bam", file.path(bad, "S1_tumor.bam")); file.create(file.path(bad, "S1_tumor.bam.bai"))
  F = svx_reads(sv, list(dir = bad))
  expect_equal(F$stats$n_failed, 4L)
  expect_equal(svx_index(F, "tra")$status, 0)
  expect_true(is.na(svx_index(F, "tra")$t_sup))
  expect_match(F$stats$failures, "samtools view failed")
})

test_that("read evidence turns itself off, silently when nothing asked for it", {
  empty = tempfile("svx_none_"); dir.create(empty)
  sv = svx_table()
  expect_equal(svx_reads(sv, list(dir = empty))$status, "off")
  expect_equal(svx_reads(sv, list(dir = empty), list(mode = "slim"))$status, "no_inputs")
  expect_equal(svx_reads(sv, list(dir = empty), list(mode = "none"))$reason, "--pileup none")
  # A CRAM needs the reference
  file.create(file.path(empty, c("S1_tumor.cram", "S1_tumor.cram.crai")))
  expect_match(svx_reads(sv, list(dir = empty))$reason, "CRAM")
  # The whole builder never stops a render, and still returns the schematic's gene models
  V = build_sv_views(sv, NULL, NULL, NULL, list(mode = "auto"), list(sample_dir = empty, sample_id = "S1",
                                                                      repo_dir = repo_root, reference = "hg38"))
  expect_equal(V$genes$status, "ok")
  expect_equal(build_sv_views(NULL, NULL, NULL, NULL, NULL, list())$reads$status, "off")
})

test_that("selection: key findings, Padfoot HIGH_ ratings, then the rest; rescued rows last", {
  sv = rbind(sv_row("a", "DEL", "DEL", "chr1", 100, "chr1", 900, support = 9),
             sv_row("b", "DEL", "DEL", "chr1", 100, "chr1", 900, support = 2),
             sv_row("c", "DEL", "DEL", "chr1", 100, "chr1", 900, support = 5),
             sv_row("d", "DEL", "DEL", "chr1", 100, "chr1", 900, support = 50),
             sv_row("e", "DEL", "DEL", "chr1", 100, "chr1", 900, support = 50))
  sv[, padfoot_impact := c(NA, NA, "HIGH_ONCO", "HIGH", NA)]
  sv[id %in% c("d", "e"), wl_rescue := "region"]
  findings = data.table(type = c("SV", "SV", "small variant"), tier = c(1L, 3L, 1L), source_id = c("b,e", "a", "c"))
  prio = sv_view_priority(sv, findings, NULL)
  expect_equal(prio, c(4L, 1L, 2L, 9L, 1L))
  expect_equal(sv$id[sv_view_order(sv, prio)], c("e", "b", "c", "a", "d"))
})

test_that("gene models: by breakpoint, the row's own genes first, within the byte budget", {
  tx = data.table(gene = c("AAA", "BBB", "CCC", "FAR"), transcript = paste0("T", 1:4), chrom = c("chr1", "chr1", "chr2", "chr1"),
                  strand = c("+", "-", "+", "+"), tx_start = c(1000L, 1500L, 5000L, 900000L), tx_end = c(9000L, 2500L, 8000L, 910000L),
                  cds_start = c(1100L, NA, 5100L, NA), cds_end = c(8900L, NA, 7900L, NA),
                  exon_starts = c("1000,5000", "1500", "5000,7000", "900000"), exon_ends = c("1200,9000", "2500", "5500,8000", "910000"),
                  choice = "MANE Select")
  setattr(tx, "source", "toy.gtf")
  sv = rbind(sv_row("tra", "translocation", "BND", "chr1", 2000, "chr2", 6000, 1, -1),
             sv_row("del", "DEL", "DEL", "chr1", 1100, "chr1", 1300, 1, -1),
             sv_row("off", "translocation", "BND", "chr3", 10, "chr4", 10, 1, -1))
  sv[id == "tra", gene_a := "BBB"]
  g = sv_view_genes(sv, tx)
  # The annotated gene leads although the coding model is longer
  expect_equal(g$by$tra, list(a = c("T2", "T1"), b = "T3", more = 0L))
  # A span keeps its models on side A: the one holding a breakpoint first, then one within the flank
  expect_equal(g$by$del, list(a = c("T1", "T2"), b = character(0), more = 0L))
  expect_null(g$by$off)
  expect_setequal(names(g$tx), c("T1", "T2", "T3"))
  expect_equal(g$source, "toy.gtf")
  # A budget for two models, spent in row order: the deletion keeps its two, the translocation needs a third and is dropped
  json = pileup_gene_json(tx)
  small = sv_view_genes(sv[c(2, 1, 3)], tx, max_bytes = sum(nchar(json[c("T1", "T2")]) + nchar(c("T1", "T2")) + 4L))
  expect_equal(names(small$by), "del")
  expect_setequal(names(small$tx), c("T1", "T2"))
  expect_equal(small$n_dropped, 1L)
  # The dropped row is named, so the browser can tell "past the budget" from "no gene there" (`off`)
  expect_equal(small$dropped, "tra")
  expect_equal(sv_view_genes(sv, tx, max_bytes = 1)$n_dropped, 2L)
  expect_null(sv_view_genes(sv, NULL))
})

test_that("the payload scripts carry the schematic's models always and the reads only when extracted", {
  V = list(genes = list(status = "ok", by = list(x = list(a = "T1", b = character(0), more = 2L)),
                        tx = c(T1 = '["AAA",1,1,9,null,null,[1],[9],"MANE Select"]'), source = "toy"),
           reads = sv_view_off("off"), fusions = c(x = "A exon 1 – B exon 2, in frame"))
  s = sv_view_scripts(V)
  expect_match(s, 'window.SV_VIEW_GENES = {source:"toy",tx:{"T1":["AAA",1,1,9,null,null,[1],[9],"MANE Select"]},by:{"x":[["T1"],[],2]},dropped:[]};', fixed = TRUE)
  expect_match(s, 'window.SV_VIEW_FUSIONS = {"x":"A exon 1 – B exon 2, in frame"};', fixed = TRUE)
  expect_false(grepl("SV_VIEW_INDEX|sv-view-data", s))
  V$reads = list(status = "ok", index = list(x = c(1, 3, 2, NA, 2, 0, 1, NA, NA, NA, 1)), blobs = c(x = "QUJD"),
                 meta = list(window = 500L, max_reads = 150L, has_normal = FALSE))
  s2 = sv_view_scripts(V)
  expect_match(s2, 'window.SV_VIEW_INDEX = {"x":[1,3,2,null,2,0,1,null,null,null,1]};', fixed = TRUE)
  expect_match(s2, '<script type="application/json" id="sv-view-data">{"x":"QUJD"}</script>', fixed = TRUE)
  expect_match(sv_view_scripts(list(genes = NULL, reads = sv_view_off("off"), fusions = NULL)), "SV_VIEW_GENES = null", fixed = TRUE)
})

test_that("span rows get one display frame over the whole event; breakends and long inversions do not", {
  sv = rbind(svx_table(),
             sv_row("wide", "DEL", "DEL", "chrT", 3600, "chrT", 1000, -1, 1, len = 2600),
             sv_row("bnd", "intra-chr breakend", "BND", "chrT", 1000, "chrT", 3600, 1, -1),
             sv_row("dup", "DUP", "DUP", "chr1", 100000, "chr1", 200000, -1, 1),
             sv_row("inv", "INV", "INV", "chr1", 100000, "chr1", 1100000, 1, 1),
             sv_row("inv_long", "INV", "INV", "chr1", 100000, "chr1", 1100001, 1, 1),
             sv_row("low", "DEL", "DEL", "chr1", 100, "chr1", 400, 1, -1))
  f = sv_view_frames(sv)
  # Class, not contig: the intra-chromosomal breakend with the deletion's coordinates is not framed
  expect_setequal(f$id, c("del", "ins", "wide", "dup", "inv", "low"))
  # A short event keeps the +-500 bp it had; a longer one is padded by a fifth of its span
  expect_equal(f[id == "del", .(fstart, fend)], data.table(fstart = 2500L, fend = 3700L))
  expect_equal(f[id == "ins", .(fstart, fend)], data.table(fstart = 3500L, fend = 4500L))
  expect_equal(f[id == "wide", .(fstart, fend)], data.table(fstart = 480L, fend = 4120L))
  expect_equal(f[id == "dup", .(fstart, fend)], data.table(fstart = 80000L, fend = 220000L))
  expect_equal(f[id == "low", fstart], 1L)
  # The frame holds the windows the reads were collected in
  s = merge(sv_view_sides(sv), f, by = "id")
  expect_true(all(s$start >= s$fstart & s$end <= s$fend))

  # One side, the breakpoints in genomic order whichever end is A
  sd = sv_view_frame_side(sv_view_sides(sv)[id == "wide"], 480L, 4120L)
  expect_equal(sd[, .(side, start, end, bp1, o1, k1, bp2, o2, k2)],
               data.table(side = 1L, start = 480L, end = 4120L, bp1 = 1000L, o1 = 1L, k1 = 2L, bp2 = 3600L, o2 = -1L, k2 = 1L))
  # A record that overlapped both windows is drawn once
  cl = data.table(id = "wide", side = c(1L, 2L, 2L), rid = c(7L, 7L, 9L), wstart = c(500L, 3100L, 3100L), wend = c(1500L, 4100L, 4100L))
  expect_equal(sv_view_frame_cl(cl, 480L, 4120L), data.table(id = "wide", side = 1L, rid = c(7L, 9L), wstart = 480L, wend = 4120L))
  expect_equal(cl$side, c(1L, 2L, 2L))
  j = sv_view_serialise("wide", sd, '{"n":0,"m":0,"r":[]}', fetch = data.table(start = c(500L, 3100L), end = c(1500L, 4100L)))
  expect_match(j, '"sides":[{"c":"chrT","s":480,"e":4120,"bp":[520,3120],"o":[1,-1],"k":[2,1],"fr":1,"w":[[20,1020],[2620,3620]]}]', fixed = TRUE)
})

test_that("end to end: a framed row has the counts of its breakpoint windows and one panel of full-length reads", {
  skip_if(!svx_ok(), "samtools / awk not available")
  fx = svx_fixture()
  sv = rbind(svx_table(),
             sv_row("wide", "DEL", "DEL", "chrT", 1000, "chrT", 3600, 1, -1, len = 2600),
             sv_row("bnd", "intra-chr breakend", "BND", "chrT", 1000, "chrT", 3600, 1, -1))
  R = svx_reads(sv, fx)
  # The same coordinates as a breakend pair: classified in the same two windows, so the same counts
  # (no read here carries a 2.6 kb gap, the one rule a DEL adds)
  expect_equal(R$index[["wide"]], R$index[["bnd"]])
  expect_gt(svx_index(R, "wide")$t_ref_a, 0)
  w = svx_json(R$blobs[["wide"]]); b = svx_json(R$blobs[["bnd"]])
  expect_match(b, '"sides":[{"c":"chrT","s":500,"e":1500,"bp":[500],"o":[1],"k":[1]},{"c":"chrT","s":3100,"e":4100,', fixed = TRUE)
  expect_false(grepl('"fr"', b))
  expect_match(w, '"sides":[{"c":"chrT","s":480,"e":4120,"bp":[520,3120],"o":[1,-1],"k":[1,2],"fr":1,"w":[[20,1020],[2620,3620]]}]', fixed = TRUE)
  # ref1 (chrT:700-1299) in the frame: offsets 220-820, on side 0 like every segment of a framed view
  expect_match(w, '[0,220,820,0,60,0,1,', fixed = TRUE)
  expect_false(grepl('[[,]\\[1,', sub('^.*"t":', "", w)))
  # A read collected at end B runs to its own end, past the 500 bp window it was found in: del1 (2701-3500) starts at offset 2221
  expect_match(w, '[0,2221,', fixed = TRUE)
  # The merged-window deletion and the insertion keep their coordinates and gain the frame mark
  expect_match(svx_json(R$blobs[["del"]]), '"s":2500,"e":3700,"bp":[500,700],"o":[1,-1],"k":[1,2],"fr":1,"w":[[0,1200]]', fixed = TRUE)
  expect_match(svx_json(R$blobs[["ins"]]), '"s":3500,"e":4500,"bp":[500],"o":[null],"k":[1],"fr":1,"w":[[0,1000]]', fixed = TRUE)
  expect_false(grepl('"fr"', svx_json(R$blobs[["tra"]])))
  expect_equal(R$meta$n_framed, 3L)
})

test_that("past the read cap a two-window frame keeps reads from both ends; a span's models are looked up as far as it is drawn", {
  reads = data.table(id = "x", qname = paste0("r", 1:10), cls = c(2L, rep(1L, 9)), hp = 0L, ref_a = FALSE, ref_b = FALSE,
                     lead = c(100L, 110L, 120L, 130L, 140L, 150L, 160L, 5000L, 5010L, 5020L))
  cl = data.table(id = "x", side = 1L, rid = 1:10, qname = reads$qname, pos = reads$lead, end = reads$lead + 300L, flag = 0L,
                  mapq = 60L, hp = NA_integer_, lc = 0L, rc = 0L, wstart = 1L, wend = 6000L)
  starts = function(j) as.integer(regmatches(j, gregexpr("(?<=\\[0,)[0-9]+", j, perl = TRUE))[[1]])
  # Leftmost first: nothing from the far end
  expect_equal(starts(sv_view_sample_json(cl, reads, max_reads = 5L)), c(99L, 109L, 119L, 129L, 139L))
  # Balanced: the supporting read, then both ends in turn, drawn in genomic order; n counts every read
  j = sv_view_sample_json(cl, reads, max_reads = 5L, split_at = 2500)
  expect_equal(starts(j), c(99L, 109L, 119L, 4999L, 5009L))
  expect_match(j, '^\\{"n":10,"m":5,')
  # Under the cap the two are the same
  expect_identical(sv_view_sample_json(cl, reads, split_at = 2500), sv_view_sample_json(cl, reads))

  tx = data.table(chrom = "chr1", transcript = c("IN", "NEAR", "FLANK", "FAR"), gene = c("IN", "NEAR", "FLANK", "FAR"),
                  tx_start = c(1100000L, 1305000L, 1380000L, 1500000L), tx_end = c(1200000L, 1306000L, 1400000L, 1600000L),
                  strand = "+", cds_start = c(1100100L, NA, 1380100L, 1500100L), cds_end = c(1199900L, NA, 1399900L, 1599900L),
                  exon_starts = c("1100000", "1305000", "1380000", "1500000"), exon_ends = c("1200000", "1306000", "1400000", "1600000"),
                  choice = "x")
  g = sv_view_genes(sv_row("d", "DEL", "DEL", "chr1", 1000000, "chr1", 1300000, 1, -1), tx)
  # 300 kb: the flank reaches 105 kb. FLANK (80 kb out) is offered, after NEAR although it is coding and longer; FAR is not
  expect_equal(g$by$d$a, c("IN", "NEAR", "FLANK"))
  # A breakend pair with the same coordinates still looks 10 kb either side of each breakpoint only
  expect_equal(sv_view_genes(sv_row("b", "intra-chr breakend", "BND", "chr1", 1000000, "chr1", 1300000, 1, -1), tx)$by$b,
               list(a = character(0), b = "NEAR", more = 0L))
})
