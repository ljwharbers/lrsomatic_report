# SV read views: the reads behind each row of the SV table, drawn in the browser by assets/js/sv_view.js
# in the manner of JBrowse 2's SV visualisation (linked long reads, per-read arcs, coverage, and a
# breakpoint split view for junctions whose ends are far apart).
#
# Same split as R/pileup.R: a long read cannot be embedded, so R reduces every alignment over the
# view to what the drawing needs (extent, strand, clips, indels >= SVV_MIN_INDEL, and the read's
# other segments from its SA tag) and the browser draws it. SEQ, QUAL and MM/ML never leave the
# samtools pipe; read names are dropped before serialisation.
#
# build_sv_views() -> SVVIEW in the setup chunk (after PILEUP). Not a section module: the selection
# reads the key findings. It never stops the render; SVVIEW$status says whether there is anything
# to show. Sourced after R/pileup.R, whose alignment discovery, blob compression and transcript
# loader it reuses.

SVV_WINDOW      = 2000L    # bp shown either side of a breakpoint
SVV_LINEAR_MAX  = 200000L  # widest span drawn as one linear view; beyond it, one panel per breakpoint
SVV_PAD_FRAC    = 0.3      # a linear view's flank, as a fraction of the span (at least the window)
SVV_MAX_READS   = 80L      # reads listed per sample per view
SVV_MAX_SVS     = 500L     # rows extracted (bounds render time)
SVV_MAX_MB      = 3        # base64 bytes of SV views embedded
SVV_CHUNK       = 40L      # rows per samtools call
SVV_MIN_INDEL   = 30L      # CIGAR insertions / deletions at least this long are kept
SVV_MIN_CLIP    = 100L     # a clipped end at least this long is marked
SVV_BP_TOL      = 100L     # bp a read's junction may sit from the called breakpoint and still support it
SVV_INS_TOL     = 300L     # the same for an insertion's position (aligners place them freely in repeats)
SVV_LEN_TOL     = 0.3      # relative tolerance on the summed indel length of a DEL / INS / DUP
SVV_SPAN_MARGIN = 20L      # a reference read crosses the breakpoint by at least this much either side
SVV_COV_BINS    = 240L     # coverage bins per panel
SVV_MAX_ARCS    = 40L      # read-connection arcs listed per sample per view
SVV_LOW_MAPQ    = 20L      # segments below this are drawn faint
SVV_MAX_GENES   = 8L       # transcript models listed per panel
SVV_AGREE_ABS   = 3L       # supporting reads within this many of the caller's support ...
SVV_AGREE_REL   = 0.25     # ... or this fraction of it count as agreeing (footnote)
SVV_DATA_ID     = "sv-view-data"
SVV_MODES       = c("auto", "none", "all")
SVV_INDEX_FIELDS = c("status", "t_sup", "t_ref", "n_sup", "n_ref", "blob")
# Evidence classes of a junction, an indel and a read (JBrowse's vocabulary and colours)
SVV_CLASS = c(none = 0L, del = 1L, ins = 2L, dup = 3L, inv_ll = 4L, inv_rr = 5L, tra = 6L)

# Reduces `samtools view` text (fields 1-6 and the SA / HP tags) to one line per alignment:
# qname flag chrom pos mapq reflen querylen leftclip rightclip indels sa hp
# indels = "D<ref offset>:<len>;" / "I<ref offset>:<len>;" for events >= MIN, "." for none;
# sa = "chrom,pos,strand,reflen,querylen,leftclip,rightclip,mapq;" per SA entry. split(), not a
# match()/substr() loop: the latter copies the CIGAR once per operation
SVV_AWK = '
BEGIN { FS = "\\t"; OFS = "\\t" }
function red(cig,   n, i, a, o, op, len, r, q, lc, rc, ind) {
  n = split(cig, a, /[MIDNSHP=X]/) - 1
  split(cig, o, /[0-9]+/)
  r = 0; q = 0; lc = 0; rc = 0; ind = ""
  for (i = 1; i <= n; i++) {
    op = o[i + 1]; len = a[i] + 0
    if (op == "M" || op == "=" || op == "X") { r += len; q += len }
    else if (op == "D" || op == "N") { if (len >= MIN) ind = ind "D" r ":" len ";"; r += len }
    else if (op == "I") { if (len >= MIN) ind = ind "I" r ":" len ";"; q += len }
    else if (op == "S" || op == "H") { if (i == 1) lc = len; else rc = len }
  }
  RL = r; QL = q; LC = lc; RC = rc; IND = (ind == "" ? "." : ind)
}
$6 != "*" {
  sa = "."; hp = "."
  for (i = 7; i <= NF; i++) {
    if (substr($i, 1, 5) == "SA:Z:") sa = substr($i, 6)
    else if (substr($i, 1, 5) == "HP:i:") hp = substr($i, 6)
  }
  red($6)
  out = $1 OFS $2 OFS $3 OFS $4 OFS $5 OFS RL OFS QL OFS LC OFS RC OFS IND
  s = "."
  if (sa != ".") {
    s = ""; m = split(sa, e, ";")
    for (j = 1; j <= m; j++) {
      if (e[j] == "") continue
      split(e[j], f, ",")
      red(f[4])
      s = s f[1] "," f[2] "," f[3] "," RL "," QL "," LC "," RC "," f[5] ";"
    }
    if (s == "") s = "."
  }
  print out, s, hp
}'

SVV_REC_COLS = c("qname", "flag", "chrom", "pos", "mapq", "rlen", "qlen", "lc", "rc", "ind", "sa", "hp")

sv_view_off = function(status, reason = NULL, ...) {
  if (!is.null(reason) && status != "off") message("SV views off: ", reason)
  c(list(status = status, reason = reason, index = list(), blobs = character(0)), list(...))
}

sv_view_have_tools = function() nzchar(Sys.which("samtools")) && nzchar(Sys.which("awk")) && nzchar(Sys.which("cut"))

# --keep-tag is samtools >= 1.12
sv_view_supported = function(help = NULL) {
  if (is.null(help))
    help = tryCatch(suppressWarnings(system2("samtools", c("view", "--help"), stdout = TRUE, stderr = TRUE)),
                    error = function(e) character(0))
  any(grepl("--keep-tag", help, fixed = TRUE))
}

# ---- which rows, in which order ------------------------------------------------

# Tier 1-2 SV key findings first (by tier), then the table's display order (`table_order`, a permutation of `sv`'s rows; NULL = as given); rows without a position dropped, at most max_svs
sv_view_order = function(sv, findings = NULL, table_order = NULL, max_svs = SVV_MAX_SVS) {
  n = if (is.null(sv)) 0L else nrow(sv)
  if (n == 0) return(integer(0))
  pos = if (length(table_order) == n) match(seq_len(n), table_order) else seq_len(n)
  ft = sv_finding_tiers(findings)
  kf = if (length(ft) > 0) unname(ft[as.character(sv$id)]) else rep(NA_integer_, n)
  ok = !is.na(sv$chrom_a) & !is.na(sv$pos_a)
  o = order(kf, pos, na.last = TRUE)
  o = o[ok[o]]
  utils::head(o, max_svs)
}

# ---- frames --------------------------------------------------------------------

# One row per panel: id, k (0-based), chrom, start, end (1-based inclusive), kind ("linear" | "split").
# Linear: both breakpoints on one contig and no more than linear_max apart (and every one-locus row);
# the panel is the span plus a flank. Split: one panel per breakpoint, as JBrowse's breakpoint split view
sv_view_frames = function(sv, window = SVV_WINDOW, linear_max = SVV_LINEAR_MAX, chrom_lens = NULL) {
  if (is.null(sv) || nrow(sv) == 0) return(data.table())
  ca = as.character(sv$chrom_a); cb = as.character(sv$chrom_b)
  pa = as.integer(sv$pos_a);     pb = as.integer(sv$pos_b)
  two = !is.na(cb) & !is.na(pb)
  same = two & cb == ca
  span = ifelse(same, abs(pb - pa), NA_integer_)
  linear = !two | (same & span <= linear_max)
  out = rbindlist(lapply(seq_len(nrow(sv)), function(i) {
    if (linear[i]) {
      lo = if (two[i]) min(pa[i], pb[i]) else pa[i]
      hi = if (two[i]) max(pa[i], pb[i]) else pa[i]
      pad = max(window, as.integer(round(SVV_PAD_FRAC * (hi - lo))))
      data.table(id = sv$id[i], k = 0L, chrom = ca[i], start = lo - pad, end = hi + pad, kind = "linear")
    } else {
      data.table(id = sv$id[i], k = 0:1, chrom = c(ca[i], cb[i]),
                 start = c(pa[i], pb[i]) - window, end = c(pa[i], pb[i]) + window, kind = "split")
    }
  }))
  out[start < 1L, start := 1L]
  if (!is.null(chrom_lens)) {
    len = suppressWarnings(as.numeric(unlist(chrom_lens)[out$chrom]))
    # set() by row index: inside `[`, `end` would be the selected rows only and `len` all of them
    over = which(!is.na(len) & out$end > len)
    if (length(over) > 0) set(out, over, "end", as.integer(len[over]))
  }
  out[]
}

# ---- extraction ----------------------------------------------------------------

sv_view_read_out = function(p) {
  if (!file.exists(p) || file.size(p) == 0)
    return(setnames(data.table(matrix(character(0), 0, length(SVV_REC_COLS))), SVV_REC_COLS))
  # na.strings = NULL: a read can be named NA; quote = "": names and tags are free text
  dt = fread(p, sep = "\t", header = FALSE, quote = "", na.strings = NULL, col.names = SVV_REC_COLS,
             colClasses = "character", showProgress = FALSE)
  for (cn in c("flag", "pos", "mapq", "rlen", "qlen", "lc", "rc")) set(dt, j = cn, value = as.integer(dt[[cn]]))
  dt
}

# Every alignment over the panels, per sample, reduced by SVV_AWK. /bin/sh has no pipefail, so each
# stage writes its own exit status; a failed stage returns the reason as a string for that sample
# (never an empty table, which would read as "no reads")
sv_view_run = function(panels, bams, fasta = NULL, tmp = tempfile("svview_")) {
  dir.create(tmp, showWarnings = FALSE, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  bed = file.path(tmp, "win.bed")
  w = unique(panels[, .(chrom, start = start - 1L, end)])
  setorder(w, chrom, start)
  fwrite(w, bed, sep = "\t", col.names = FALSE, scipen = 50)
  prog = file.path(tmp, "reduce.awk")
  writeLines(SVV_AWK, prog)
  q = shQuote
  lines = character(0)
  for (nm in names(bams)) {
    f = function(x) q(file.path(tmp, paste0(nm, ".", x)))
    cram = grepl("\\.cram$", bams[[nm]])
    lines = c(lines, sprintf(
      "( ( samtools view -F 0x704 -M -L %s --keep-tag SA,HP %s %s 2> %s; echo $? > %s ) | cut -f1-6,12- | awk -v MIN=%d -f %s > %s 2> %s; echo $? > %s ) &",
      q(bed), if (cram && !is.null(fasta)) paste("-T", q(fasta)) else "", q(bams[[nm]]),
      f("view.err"), f("view.rc"), SVV_MIN_INDEL, q(prog), f("out"), f("awk.err"), f("awk.rc")))
  }
  script = file.path(tmp, "run.sh")
  writeLines(c(lines, "wait"), script)
  system2("/bin/sh", shQuote(script))
  out = list()
  for (nm in names(bams)) {
    rc = function(x) {
      p = file.path(tmp, paste0(nm, ".", x))
      if (file.exists(p)) suppressWarnings(as.integer(readLines(p, n = 1, warn = FALSE))) else NA_integer_
    }
    err = function(x) {
      p = file.path(tmp, paste0(nm, ".", x))
      paste(utils::head(if (file.exists(p)) readLines(p, warn = FALSE) else character(0), 2), collapse = " | ")
    }
    v = rc("view.rc"); a = rc("awk.rc")
    if (!identical(v, 0L)) { out[[nm]] = paste0("samtools view failed (", v, "): ", err("view.err")); next }
    if (!identical(a, 0L)) { out[[nm]] = paste0("awk failed (", a, "): ", err("awk.err")); next }
    out[[nm]] = tryCatch(sv_view_read_out(file.path(tmp, paste0(nm, ".out"))),
                         error = function(e) paste0("unreadable extraction output: ", conditionMessage(e)))
  }
  out
}

# ---- reads as chains of segments -------------------------------------------------

# "D120:340;I800:52;" -> data.table(type, off, len); offsets are reference bases from the alignment start
sv_view_parse_indels = function(ind) {
  if (is.na(ind) || ind == "." || !nzchar(ind)) return(NULL)
  p = strsplit(ind, ";", fixed = TRUE)[[1]]
  p = p[nzchar(p)]
  nums = strsplit(substring(p, 2), ":", fixed = TRUE)
  data.table(type = substr(p, 1, 1), off = as.integer(vapply(nums, `[`, "", 1)),
             len = as.integer(vapply(nums, `[`, "", 2)))
}

# Every segment of every read: the fetched alignments, plus the segments their SA tags name that were
# not fetched themselves (they lie outside the panels). One row per (read, alignment), in read order
# (`ord`): the query offset of a segment is its leading clip on the read's own strand.
#   rid, qname, chrom, start, end, rev, mapq, lc, rc, qlen, qs, ind, fetched, hp, ord
sv_view_segments = function(rec) {
  if (is.null(rec) || nrow(rec) == 0) return(data.table())
  own = rec[, .(qname, chrom, start = pos, end = pos + pmax(rlen, 1L) - 1L, rev = bitwAnd(flag, 16L) > 0L,
                mapq, lc, rc, qlen, ind, fetched = TRUE)]
  has = rec$sa != "." & nzchar(rec$sa)
  sa = NULL
  if (any(has)) {
    parts = strsplit(rec$sa[has], ";", fixed = TRUE)
    n = lengths(parts)
    flat = unlist(parts, use.names = FALSE)
    f = tstrsplit(flat, ",", fixed = TRUE)
    if (length(f) >= 8) {
      sa = data.table(qname = rep(rec$qname[has], n), chrom = f[[1]], start = as.integer(f[[2]]),
                      rev = f[[3]] == "-", rlen = as.integer(f[[4]]), qlen = as.integer(f[[5]]),
                      lc = as.integer(f[[6]]), rc = as.integer(f[[7]]), mapq = suppressWarnings(as.integer(f[[8]])))
      sa = sa[!is.na(start) & !is.na(rlen)]
      sa = sa[, .(qname, chrom, start, end = start + pmax(rlen, 1L) - 1L, rev, mapq, lc, rc, qlen,
                  ind = ".", fetched = FALSE)]
    }
  }
  seg = rbind(own, sa)
  # A segment both fetched and named by another record's SA tag: keep the fetched one (it has the indels)
  setorder(seg, qname, chrom, start, rev, -fetched)
  seg = unique(seg, by = c("qname", "chrom", "start", "rev"))
  seg[, qs := fifelse(rev, rc, lc)]
  hp = rec[hp != "." & nzchar(hp), .(hp = suppressWarnings(as.integer(hp[1]))), by = qname]
  seg = merge(seg, hp, by = "qname", all.x = TRUE, sort = FALSE)
  seg[is.na(hp) | !hp %in% 1:2, hp := 0L]
  setorder(seg, qname, qs, chrom, start)
  seg[, rid := .GRP, by = qname]
  seg[, ord := seq_len(.N), by = rid]
  seg[]
}

# The junction between each pair of consecutive segments of a read. An end's orientation is +1
# when the read's sequence ends there (the kept reference lies to its left), -1 when it starts there:
# a forward segment is left through its end (+1) and entered at its start (-1), a reverse one the
# other way round. Classes follow JBrowse: on one contig, left end +1 / right end -1 is deletion-type
# (insertion-type when the reference gap is under SVV_MIN_INDEL and the read holds unaligned bases),
# -1 / +1 duplication-type, +1 / +1 and -1 / -1 the two inversion junctions; another contig is `tra`
#   rid, ord (of the first segment), c1, p1, o1, c2, p2, o2, qgap, cls
sv_view_junctions = function(seg) {
  if (is.null(seg) || nrow(seg) == 0) return(data.table())
  a = seg[, .(rid, ord, c1 = chrom, p1 = fifelse(rev, start, end), o1 = fifelse(rev, -1L, 1L), qe = qs + qlen)]
  b = seg[, .(rid, ord = ord - 1L, c2 = chrom, p2 = fifelse(rev, end, start), o2 = fifelse(rev, 1L, -1L), qs2 = qs)]
  j = merge(a, b, by = c("rid", "ord"))
  if (nrow(j) == 0) return(j)
  j[, qgap := qs2 - qe]
  left_first = j$p1 <= j$p2
  oL = fifelse(left_first, j$o1, j$o2); oR = fifelse(left_first, j$o2, j$o1)
  gap = abs(j$p2 - j$p1)
  j[, cls := fcase(
    c1 != c2,                                      SVV_CLASS[["tra"]],
    oL == 1L & oR == -1L & gap < SVV_MIN_INDEL & qgap >= SVV_MIN_INDEL, SVV_CLASS[["ins"]],
    oL == 1L & oR == -1L & gap < SVV_MIN_INDEL,    SVV_CLASS[["none"]],
    oL == 1L & oR == -1L,                          SVV_CLASS[["del"]],
    oL == -1L & oR == 1L,                          SVV_CLASS[["dup"]],
    oL == 1L & oR == 1L,                           SVV_CLASS[["inv_ll"]],
    default =                                      SVV_CLASS[["inv_rr"]])]
  j[, c("qe", "qs2") := NULL]
  j[]
}

# ---- one view ---------------------------------------------------------------------

# Which panel (0-based) holds chrom:pos, -1 for none
sv_view_panel_of = function(chrom, pos, pan) {
  out = rep(-1L, length(pos))
  for (i in seq_len(nrow(pan))) {
    hit = !is.na(pos) & chrom == pan$chrom[i] & pos >= pan$start[i] & pos <= pan$end[i] & out < 0L
    out[hit] = pan$k[i]
  }
  out
}

# The first panel a [lo, hi] interval overlaps, -1 for none
sv_view_span_panel = function(chrom, lo, hi, pan) {
  out = rep(-1L, length(lo))
  for (i in seq_len(nrow(pan))) {
    hit = !is.na(lo) & chrom == pan$chrom[i] & hi >= pan$start[i] & lo <= pan$end[i] & out < 0L
    out[hit] = pan$k[i]
  }
  out
}

# Does a junction join the call's two breakpoints? Positions within tol; an orientation the call
# states must match, one it does not state (NA) is not tested. Either end of the junction may be A
sv_view_junction_supports = function(j, call, tol = SVV_BP_TOL) {
  if (nrow(j) == 0) return(logical(0))
  at = function(cc, pp, oo, chrom, pos, orient)
    !is.na(pos) & cc == chrom & abs(pp - pos) <= tol & (is.na(orient) | oo == orient)
  a1 = at(j$c1, j$p1, j$o1, call$chrom_a, call$pos_a, call$orient_a)
  a2 = at(j$c2, j$p2, j$o2, call$chrom_a, call$pos_a, call$orient_a)
  # An insertion's END is its own position, so the two-breakpoint test below would take any small junction there
  if (identical(call$svtype, "INS") || is.na(call$chrom_b) || is.na(call$pos_b)) {
    # One locus: an insertion is supported by an insertion-type junction there, a single breakend by any
    here = a1 | a2
    return(if (identical(call$svtype, "INS")) here & j$cls == SVV_CLASS[["ins"]] else here & j$cls != SVV_CLASS[["none"]])
  }
  b1 = at(j$c1, j$p1, j$o1, call$chrom_b, call$pos_b, call$orient_b)
  b2 = at(j$c2, j$p2, j$o2, call$chrom_b, call$pos_b, call$orient_b)
  (a1 & b2) | (a2 & b1)
}

# CIGAR events of the fetched segments, in genomic coordinates: rid, ord, type, pos (deletion: first
# deleted base; insertion: base before it), len
sv_view_indels = function(seg) {
  s = seg[fetched == TRUE & ind != "."]
  if (nrow(s) == 0) return(data.table(rid = integer(), ord = integer(), type = character(), pos = integer(), len = integer()))
  rbindlist(lapply(seq_len(nrow(s)), function(i) {
    d = sv_view_parse_indels(s$ind[i])
    if (is.null(d)) return(NULL)
    data.table(rid = s$rid[i], ord = s$ord[i], type = d$type, pos = s$start[i] + d$off, len = d$len)
  }))
}

# Which CIGAR events support the call: the deletions inside the called span (DEL), the insertions at
# the site (INS) or inside the span (DUP, a tandem copy aligned as an insertion), when one read's
# events of that kind add up to the called length within SVV_LEN_TOL. Summed, because an aligner
# writes one event in a repeat as several
sv_view_indel_supports = function(ind, call) {
  out = rep(FALSE, nrow(ind))
  if (nrow(ind) == 0) return(out)
  type = call$svtype
  if (!type %in% c("DEL", "INS", "DUP")) return(out)
  len = suppressWarnings(abs(as.numeric(call$sv_len)))
  lo = call$pos_a; hi = if (is.na(call$pos_b)) call$pos_a else call$pos_b
  if (!is.na(hi) && hi < lo) { t = lo; lo = hi; hi = t }
  if (is.na(len) || len == 0) len = if (type == "INS") NA_real_ else hi - lo
  if (is.na(len) || len < SVV_MIN_INDEL) return(out)
  cand = if (type == "DEL") ind$type == "D" & ind$pos >= lo - SVV_BP_TOL & ind$pos + ind$len <= hi + SVV_BP_TOL + 1L
         else if (type == "INS") ind$type == "I" & abs(ind$pos - lo) <= SVV_INS_TOL
         else ind$type == "I" & ind$pos >= lo - SVV_BP_TOL & ind$pos <= hi + SVV_BP_TOL
  if (!any(cand)) return(out)
  tot = tapply(ind$len[cand], ind$rid[cand], sum)
  good = as.integer(names(tot)[abs(tot - len) <= pmax(SVV_LEN_TOL * len, 20)])
  cand & ind$rid %in% good
}

# Mean depth per bin over one panel, from every fetched segment, with deletions >= SVV_MIN_INDEL
# taken out (so a deletion called inside the CIGAR drops the coverage, as in a pileup)
sv_view_coverage = function(seg, ind, pan_row, bins = SVV_COV_BINS) {
  s0 = pan_row$start; W = pan_row$end - pan_row$start + 1L
  nb = as.integer(min(bins, W))
  depth = numeric(W)
  add = function(st, en, sign) {
    st = pmax(st, s0) - s0 + 1L; en = pmin(en, pan_row$end) - s0 + 1L
    ok = st <= en
    if (!any(ok)) return(invisible())
    d = tabulate(st[ok], W + 1L) - tabulate(en[ok] + 1L, W + 1L)
    depth <<- depth + sign * cumsum(d)[seq_len(W)]
  }
  s = seg[fetched == TRUE & chrom == pan_row$chrom & end >= s0 & start <= pan_row$end]
  if (nrow(s) > 0) add(s$start, s$end, 1)
  if (nrow(ind) > 0 && nrow(s) > 0) {
    d = ind[type == "D"][s[, .(rid, ord)], on = .(rid, ord), nomatch = NULL]
    if (nrow(d) > 0) add(d$pos, d$pos + d$len - 1L, -1)
  }
  bin = ((seq_len(W) - 1L) * nb) %/% W
  as.integer(round(pmax(rowsum(depth, bin)[, 1] / tabulate(bin + 1L, nb), 0)))
}

# Evenly thinned picks of `n` out of `k` rows
sv_view_thin = function(k, n) if (n >= k) seq_len(k) else if (n <= 0) integer(0) else unique(round(seq(1, k, length.out = n)))

# Which reads are listed: supporting reads first (at least 60 % of the rows when there are that
# many), then reads with other SV evidence, then the rest, each thinned evenly along the view
sv_view_pick = function(reads, max_reads = SVV_MAX_READS) {
  if (nrow(reads) <= max_reads) return(reads$rid)
  g = fifelse(reads$sup, 1L, fifelse(reads$cls > 0L, 2L, 3L))
  n = tabulate(g, 3L)
  q1 = min(n[1], max(ceiling(0.6 * max_reads), max_reads - n[2] - n[3]))
  q2 = min(n[2], max(ceiling(0.5 * (max_reads - q1)), max_reads - q1 - n[3]))
  q3 = min(n[3], max_reads - q1 - q2)
  quota = c(q1, q2, q3)
  unlist(lapply(1:3, function(i) { r = reads$rid[g == i]; r[sv_view_thin(length(r), quota[i])] }))
}

# One sample's half of a view. `seg` / `junc` are the chunk's chains; `call` one row of the SV table;
# `pan` that row's panels. Returns counts (before downsampling) and the JSON, or NULL without reads
#   {"n": reads over the view, "m": listed, "sup": supporting, "ref": reference at a breakpoint,
#    "cov": [[depth per bin] per panel], "a": [arc], "r": [read]}
#   arc  = [panelA, offA, panelB, offB, class, reads, supports]; panelB -1 = the other end is not in view
#          (offB 0); an insertion is [panel, off, panel, off, 2, reads, supports, median length]
#   read = [hp, class, supports, [seg], [junction], [indel]]
#   seg  = [panel, start, end, flags]  offsets from the panel start, clipped to it; flags 1 reverse,
#          2 / 4 clipped at its left / right end, 8 / 16 runs past the panel's left / right edge, 32 low MAPQ
#   junction = [from, to, class, supports] indexes into the read's segs (-1: that segment is not in view)
#   indel = [seg, 0 deletion | 1 insertion, offset, length, supports]
sv_view_sample = function(seg, junc, call, pan, max_reads = SVV_MAX_READS) {
  if (is.null(seg) || nrow(seg) == 0) return(NULL)
  # Segments in view: one entry per (segment, panel)
  vs = rbindlist(lapply(seq_len(nrow(pan)), function(i) {
    s = seg[fetched == TRUE & chrom == pan$chrom[i] & end >= pan$start[i] & start <= pan$end[i]]
    if (nrow(s) == 0) return(NULL)
    s[, .(rid, ord, k = pan$k[i], pstart = pan$start[i], pend = pan$end[i], start, end, rev, mapq, lc, rc)]
  }))
  if (is.null(vs) || nrow(vs) == 0) return(NULL)
  rids = unique(vs$rid)
  sg = seg[rid %in% rids]
  jn = if (nrow(junc) > 0) junc[rid %in% rids] else junc
  ind = sv_view_indels(sg)
  # An event's panel: the one holding an insertion's site, the first one a deletion overlaps. A
  # deletion that starts left of a panel still empties it, and a read drawn solid across a panel
  # it has no bases in would contradict the coverage above it
  if (nrow(ind) > 0) {
    ind[, chrom := sg$chrom[match(paste(rid, ord), paste(sg$rid, sg$ord))]]
    ind[, pend := fifelse(type == "D", pos + len - 1L, pos)]
    ind[, k := sv_view_span_panel(chrom, pos, pend, pan)]
  }

  # Support
  if (nrow(jn) > 0) {
    jn[, sup := sv_view_junction_supports(jn, call)]
    jn[, k1 := sv_view_panel_of(c1, p1, pan)]
    jn[, k2 := sv_view_panel_of(c2, p2, pan)]
    jn = jn[k1 >= 0L | k2 >= 0L]
  }
  if (nrow(ind) > 0) ind[, sup := sv_view_indel_supports(ind, call)]
  sup_rids = unique(c(if (nrow(jn) > 0) jn$rid[jn$sup], if (nrow(ind) > 0) ind$rid[ind$sup]))

  # Class of each read: its supporting event, else its first junction in view, else its largest indel
  reads = data.table(rid = rids, sup = rids %in% sup_rids, cls = 0L)
  pick_cls = function(d, col = "cls") if (nrow(d) == 0) NULL else d[, .(cls = get(col)[1]), by = rid]
  ind_cls = function(d) {
    if (nrow(d) == 0) return(NULL)
    d = d[order(-len)]
    d[, .(cls = if (type[1] == "D") SVV_CLASS[["del"]] else if (identical(call$svtype, "DUP") && sup[1]) SVV_CLASS[["dup"]] else SVV_CLASS[["ins"]]), by = rid]
  }
  for (src in list(ind_cls(if (nrow(ind) > 0) ind[k >= 0L] else ind),
                   pick_cls(if (nrow(jn) > 0) jn[cls > 0L] else jn),
                   ind_cls(if (nrow(ind) > 0) ind[sup == TRUE] else ind),
                   pick_cls(if (nrow(jn) > 0) jn[sup == TRUE & cls > 0L] else jn))) {
    if (!is.null(src)) reads[src, on = "rid", cls := i.cls]
  }
  first = vs[, .(first = min(start)), by = rid]
  reads[first, on = "rid", first := i.first]
  hp = unique(sg[, .(rid, hp)])
  reads[hp, on = "rid", hp := i.hp]
  setorder(reads, first, rid)

  # Reference reads: one alignment across a breakpoint, in a read that does not support the call
  bps = rbind(data.table(chrom = call$chrom_a, pos = call$pos_a),
              if (!is.na(call$chrom_b) && !is.na(call$pos_b)) data.table(chrom = call$chrom_b, pos = call$pos_b))
  ref_rids = integer(0); del_rids = integer(0)
  for (i in seq_len(nrow(bps))) {
    hit = sg[fetched == TRUE & chrom == bps$chrom[i] & start <= bps$pos[i] - SVV_SPAN_MARGIN & end >= bps$pos[i] + SVV_SPAN_MARGIN, rid]
    ref_rids = union(ref_rids, hit)
    # ... and not one with a breakpoint inside a deletion of its own: that read has no bases there.
    # Taken out after the union, or a read deleted over one breakpoint comes back through the other
    if (nrow(ind) > 0)
      del_rids = union(del_rids, ind[type == "D" & chrom == bps$chrom[i] & pos <= bps$pos[i] + SVV_SPAN_MARGIN &
                                     pend >= bps$pos[i] - SVV_SPAN_MARGIN, rid])
  }
  ref_rids = setdiff(ref_rids, c(sup_rids, del_rids))

  # Arcs, from every read: junctions with an end in view, deletions, insertions; same ends within 20 bp share one
  rnd = function(x) as.integer(round(x / 20) * 20)
  arcs = list()
  if (nrow(jn) > 0) {
    a = jn[cls > 0L]
    if (nrow(a) > 0) {
      swap = a$k1 < 0L | (a$k2 >= 0L & (a$k2 < a$k1 | (a$k2 == a$k1 & a$p2 < a$p1)))
      arcs$j = data.table(ka = fifelse(swap, a$k2, a$k1), pa = fifelse(swap, a$p2, a$p1),
                          kb = fifelse(swap, a$k1, a$k2), pb = fifelse(swap, a$p1, a$p2),
                          cls = a$cls, sup = a$sup, len = NA_integer_, rid = a$rid)
    }
  }
  if (nrow(ind) > 0) {
    d = ind[k >= 0L]
    if (nrow(d) > 0) {
      # A deletion's arc needs an end in view: the end outside becomes the "leaves the view" stub,
      # and one that swallows the whole panel has no arc (its reads carry the gap)
      isd = d$type == "D"
      k1 = sv_view_panel_of(d$chrom, d$pos, pan)
      k2 = fifelse(isd, sv_view_panel_of(d$chrom, d$pos + d$len, pan), k1)
      p1 = d$pos; p2 = fifelse(isd, d$pos + d$len, d$pos)
      swap = k1 < 0L
      a = data.table(ka = fifelse(swap, k2, k1), pa = fifelse(swap, p2, p1),
                     kb = fifelse(swap, k1, k2), pb = fifelse(swap, p1, p2),
                     cls = fifelse(isd, SVV_CLASS[["del"]], SVV_CLASS[["ins"]]), sup = d$sup,
                     len = fifelse(isd, NA_integer_, d$len), rid = d$rid)
      arcs$i = a[ka >= 0L]
    }
  }
  arcs = rbindlist(arcs)
  arc_json = "[]"
  if (nrow(arcs) > 0) {
    arcs[, `:=`(ga = rnd(pa), gb = fifelse(kb < 0L, 0L, rnd(pb)))]
    arcs = arcs[, .(pa = as.integer(stats::median(pa)), pb = as.integer(stats::median(pb)), n = uniqueN(rid),
                    sup = any(sup), len = as.integer(stats::median(len))), by = .(ka, ga, kb, gb, cls)]
    setorder(arcs, -sup, -n)
    arcs = utils::head(arcs, SVV_MAX_ARCS)
    off = function(k, p) ifelse(k < 0L, 0L, p - pan$start[match(k, pan$k)])
    arc_json = paste0("[", paste0(sprintf("[%d,%d,%d,%d,%d,%d,%d%s]", arcs$ka, off(arcs$ka, arcs$pa), arcs$kb,
                                          off(arcs$kb, arcs$pb), arcs$cls, arcs$n, as.integer(arcs$sup),
                                          ifelse(is.na(arcs$len), "", paste0(",", arcs$len))), collapse = ","), "]")
  }

  cov = vapply(seq_len(nrow(pan)), function(i) paste0("[", paste(sv_view_coverage(sg, ind, pan[i]), collapse = ","), "]"),
               character(1))

  # Listed reads
  keep = sv_view_pick(reads, max_reads)
  lst = reads[rid %in% keep]
  setorder(lst, -sup, -cls, first, rid)
  v = vs[rid %in% keep]
  setorder(v, rid, ord, k)
  v[, idx := seq_len(.N) - 1L, by = rid]
  v[, flags := as.integer(rev) + 2L * (lc >= SVV_MIN_CLIP & start >= pstart) + 4L * (rc >= SVV_MIN_CLIP & end <= pend) +
               8L * (start < pstart) + 16L * (end > pend) + 32L * (!is.na(mapq) & mapq < SVV_LOW_MAPQ)]
  v[, sj := sprintf("[%d,%d,%d,%d]", k, pmax(start, pstart) - pstart, pmin(end, pend) - pstart, flags)]
  seg_json = v[, .(s = paste0("[", paste(sj, collapse = ","), "]")), by = rid]
  # Junctions of listed reads: indexes of the view entries holding each end
  jj = if (nrow(jn) > 0) jn[rid %in% keep] else jn
  junc_json = NULL
  if (nrow(jj) > 0) {
    find = function(r, o, kk) { m = v[data.table(rid = r, ord = o, k = kk), on = .(rid, ord, k), idx]; fifelse(is.na(m), -1L, m) }
    jj[, i1 := find(rid, ord, k1)]
    jj[, i2 := find(rid, ord + 1L, k2)]
    jj = jj[i1 >= 0L | i2 >= 0L]
    if (nrow(jj) > 0)
      junc_json = jj[, .(j = paste0("[", paste(sprintf("[%d,%d,%d,%d]", i1, i2, cls, as.integer(sup)), collapse = ","), "]")), by = rid]
  }
  # Events of listed reads, once per panel they overlap. The offset is negative for a deletion that
  # starts left of the panel; the browser clips it to the panel and the tooltip keeps the full length
  ii = if (nrow(ind) > 0) ind[rid %in% keep & k >= 0L] else ind
  ind_json = NULL
  if (nrow(ii) > 0) {
    ii = rbindlist(lapply(seq_len(nrow(pan)), function(i) {
      x = ii[chrom == pan$chrom[i] & pos <= pan$end[i] & pend >= pan$start[i]]
      if (nrow(x) == 0) return(NULL)
      x[, .(rid, ord, type, sup, kk = pan$k[i], off = pos - pan$start[i], dlen = len)]
    }))
    ii[, idx := v[data.table(rid = ii$rid, ord = ii$ord, k = ii$kk), on = .(rid, ord, k), idx]]
    ii = ii[!is.na(idx)]
    if (nrow(ii) > 0)
      ind_json = ii[, .(d = paste0("[", paste(sprintf("[%d,%d,%d,%d,%d]", idx, as.integer(type == "I"),
                                                       off, dlen, as.integer(sup)), collapse = ","), "]")), by = rid]
  }
  lst[seg_json, on = "rid", s := i.s]
  lst[, `:=`(j = "[]", d = "[]")]
  if (!is.null(junc_json)) lst[junc_json, on = "rid", j := i.j]
  if (!is.null(ind_json))  lst[ind_json,  on = "rid", d := i.d]
  read_json = paste0(sprintf("[%d,%d,%d,%s,%s,%s]", lst$hp, lst$cls, as.integer(lst$sup), lst$s, lst$j, lst$d), collapse = ",")
  list(n = nrow(reads), sup = length(sup_rids), ref = length(ref_rids),
       json = sprintf('{"n":%d,"m":%d,"sup":%d,"ref":%d,"cov":[%s],"a":%s,"r":[%s]}',
                      nrow(reads), nrow(lst), length(sup_rids), length(ref_rids),
                      paste(cov, collapse = ","), arc_json, read_json))
}

# A view's blob JSON. `call` one row of the SV table, `pan` its panels
#   {"v":1,"id","kind","call":{"t","cls","len","a":[panel, offset, orientation | null],"b": same | null},
#    "panels":[{"c","s","e"}],"t": sample,"n": sample | null}
sv_view_serialise = function(call, pan, tumour_json, normal_json = NULL) {
  nul = function(x) if (is.null(x) || is.na(x)) "null" else format(x, scientific = FALSE, trim = TRUE)
  end = function(chrom, pos, orient) {
    if (is.na(chrom) || is.na(pos)) return("null")
    k = sv_view_panel_of(chrom, pos, pan)
    sprintf("[%d,%d,%s]", k, if (k < 0L) 0L else pos - pan$start[match(k, pan$k)], nul(orient))
  }
  sprintf('{"v":1,"id":%s,"kind":%s,"call":{"t":%s,"cls":%s,"len":%s,"a":%s,"b":%s},"panels":[%s],"t":%s,"n":%s}',
          js_quote(call$id), js_quote(pan$kind[1]), js_quote(call$svtype), js_quote(call$svclass),
          nul(suppressWarnings(abs(as.numeric(call$sv_len)))),
          end(call$chrom_a, call$pos_a, call$orient_a), end(call$chrom_b, call$pos_b, call$orient_b),
          paste0(sprintf('{"c":%s,"s":%d,"e":%d}', js_quote(pan$chrom), pan$start, pan$end), collapse = ","),
          tumour_json, if (is.null(normal_json)) "null" else normal_json)
}

# ---- gene models ------------------------------------------------------------------

# Transcript models overlapping each panel, the row's own genes first, then coding, then longer
sv_view_gene_models = function(pan, tx, symbols = NULL) {
  if (is.null(tx) || nrow(tx) == 0 || is.null(pan) || nrow(pan) == 0) return(NULL)
  q = data.table(chrom = pan$chrom, start = as.integer(pan$start), end = as.integer(pan$end),
                 key_ = paste0(pan$id, "#", pan$k), id = pan$id)
  m = tx[, .(chrom, start = tx_start, end = tx_end, transcript, gene, coding = !is.na(cds_start), len = tx_end - tx_start)]
  setkey(m, chrom, start, end)
  ov = foverlaps(q, m, by.x = c("chrom", "start", "end"), nomatch = NULL)
  if (nrow(ov) == 0) return(NULL)
  ov[, own := if (is.null(symbols)) FALSE else
       unlist(Map(function(g, i) g %in% symbols[[i]], gene, id), use.names = FALSE)]
  setorder(ov, key_, -own, -coding, -len, transcript)
  ov = ov[, utils::head(.SD, SVV_MAX_GENES), by = key_]
  used = tx[transcript %in% ov$transcript]
  list(by = split(ov$transcript, ov$key_), tx = pileup_gene_json(used), source = attr(tx, "source"))
}

# ---- driver ----------------------------------------------------------------------

# sv_table: SECTION_DATA$sv$table; table_order: its display order (SV_ORDER). opts: list(mode, window, max_reads, max_mb, tumour, normal, fasta)
# from bin/render_report.R. Never stops the render
build_sv_views = function(sv_table, findings, opts, ctx, table_order = NULL) {
  tryCatch(build_sv_views_(sv_table, findings, opts, ctx, table_order),
           error = function(e) sv_view_off("error", paste0("read extraction failed: ", conditionMessage(e))))
}

build_sv_views_ = function(sv_table, findings, opts, ctx, table_order = NULL) {
  one = function(x, default) { x = unlist(x); if (is.null(x) || length(x) == 0 || is.na(x[1])) default else x[1] }
  mode = as.character(one(opts$mode, "auto"))
  if (identical(mode, "none")) return(sv_view_off("off", "--sv-views none"))
  if (is.null(sv_table) || nrow(sv_table) == 0) return(sv_view_off("off", "no SVs"))
  asked = !identical(mode, "auto")
  loc = pileup_locate(ctx$sample_dir, ctx$sample_id, one(opts$tumour, NULL), one(opts$normal, NULL))
  if (is.null(loc$tumour))
    return(if (asked || length(loc$problems) > 0)
             sv_view_off("no_inputs", paste(c("no tumour alignment (BAM/CRAM with its index) was found", loc$problems), collapse = "; "))
           else sv_view_off("off", "no alignments"))
  fasta = one(opts$fasta, NULL)
  bams = c(t = loc$tumour, n = loc$normal)
  if (any(grepl("\\.cram$", bams)) && (is.null(fasta) || !file.exists(fasta)))
    return(sv_view_off("no_inputs", "the alignments are CRAM, which needs the reference FASTA (--fasta)"))
  if (!sv_view_have_tools()) return(sv_view_off("no_samtools", "samtools, cut and awk are needed on the PATH"))
  if (!sv_view_supported()) return(sv_view_off("unsupported", "this samtools has no `view --keep-tag` (needs 1.12 or newer)"))

  window    = as.integer(one(opts$window, SVV_WINDOW))
  max_reads = as.integer(one(opts$max_reads, SVV_MAX_READS))
  max_bytes = as.numeric(one(opts$max_mb, SVV_MAX_MB)) * 1024^2

  sv = as.data.table(sv_table)
  for (cn in c("orient_a", "orient_b")) if (!cn %in% names(sv)) sv[, (cn) := NA_integer_]
  for (cn in c("sv_len", "support")) if (!cn %in% names(sv)) sv[, (cn) := NA_real_]
  ord = sv_view_order(sv, findings, table_order)
  n_nopos = sum(is.na(sv$chrom_a) | is.na(sv$pos_a))
  if (length(ord) == 0) return(sv_view_off("off", "no SV with a position"))
  sv = sv[ord]
  sv[, `:=`(chrom_a = as.character(chrom_a), chrom_b = as.character(chrom_b),
            pos_a = as.integer(pos_a), pos_b = as.integer(pos_b),
            orient_a = as.integer(orient_a), orient_b = as.integer(orient_b))]
  frames = sv_view_frames(sv, window, chrom_lens = ctx$chrom_lens)

  index = list(); blobs = character(0); bytes = 0; n_failed = 0L; n_budget = 0L
  problems = loc$problems; normal_failed = NULL
  chunks = split(seq_len(nrow(sv)), ceiling(seq_len(nrow(sv)) / SVV_CHUNK))
  for (ch in chunks) {
    pan_ch = frames[id %in% sv$id[ch]]
    res = sv_view_run(pan_ch, bams, fasta)
    if (is.character(res$t)) {
      problems = c(problems, pileup_clean_err(res$t))
      for (i in ch) index[[sv$id[i]]] = c(0, NA, NA, NA, NA, 0)
      n_failed = n_failed + length(ch)
      next
    }
    chains = lapply(res, function(r) {
      if (is.character(r)) return(NULL)
      seg = sv_view_segments(r)
      list(seg = seg, junc = sv_view_junctions(seg))
    })
    if (!is.null(res$n) && is.character(res$n)) normal_failed = pileup_clean_err(res$n)
    for (i in ch) {
      call = sv[i]; pan = pan_ch[id == call$id]
      out = tryCatch({
        ts = sv_view_sample(chains$t$seg, chains$t$junc, call, pan, max_reads)
        ns = if (!is.null(chains$n)) sv_view_sample(chains$n$seg, chains$n$junc, call, pan, max(10L, max_reads %/% 2L)) else NULL
        empty = '{"n":0,"m":0,"sup":0,"ref":0,"cov":[],"a":[],"r":[]}'
        json = sv_view_serialise(call, pan, if (is.null(ts)) empty else ts$json,
                                 if (is.null(chains$n)) NULL else if (is.null(ns)) empty else ns$json)
        list(ts = ts, ns = ns, blob = pileup_blob(json))
      }, error = function(e) conditionMessage(e))
      if (is.character(out)) {
        problems = c(problems, paste0(call$id, ": ", out))
        index[[call$id]] = c(0, NA, NA, NA, NA, 0); n_failed = n_failed + 1L
        next
      }
      cnt = function(s, f) if (is.null(s)) 0 else s[[f]]
      has_n = !is.null(chains$n)
      fits = bytes + nchar(out$blob) <= max_bytes
      if (fits) { blobs[call$id] = out$blob; bytes = bytes + nchar(out$blob) } else n_budget = n_budget + 1L
      index[[call$id]] = c(1, cnt(out$ts, "sup"), cnt(out$ts, "ref"),
                           if (has_n) cnt(out$ns, "sup") else NA, if (has_n) cnt(out$ns, "ref") else NA,
                           as.integer(fits))
    }
  }
  if (length(blobs) == 0 && n_failed == nrow(sv))
    return(sv_view_off("failed", paste(unique(problems), collapse = "; ")))

  # Gene models for the panels of embedded views
  tx = pileup_load_transcripts(ctx$repo_dir, ctx$reference)
  genes = NULL
  if (!is.null(tx) && length(blobs) > 0) {
    emb = sv[id %in% names(blobs)]
    sym = lapply(seq_len(nrow(emb)), function(i) {
      g = c(if ("gene_a" %in% names(emb)) emb$gene_a[i], if ("gene_b" %in% names(emb)) emb$gene_b[i])
      unique(trimws(unlist(strsplit(as.character(g[!is.na(g)]), "[,;]"))))
    })
    names(sym) = emb$id
    genes = sv_view_gene_models(frames[id %in% emb$id], tx, sym)
  }

  # Agreement with the caller's own support, over the rows that have both
  t_sup = vapply(index, `[`, numeric(1), 2)
  cs = suppressWarnings(as.numeric(sv$support[match(names(index), sv$id)]))
  both = !is.na(t_sup) & !is.na(cs)
  agree = both & abs(t_sup - cs) <= pmax(SVV_AGREE_ABS, SVV_AGREE_REL * cs)
  list(status = "ok", reason = NULL, index = index, blobs = blobs, genes = genes,
       meta = list(window = window, max_reads = max_reads, has_normal = !is.null(loc$normal) && is.null(normal_failed)),
       stats = list(n_rows = nrow(sv_table), n_views = length(index), n_nopos = n_nopos, n_blobs = length(blobs), n_failed = n_failed,
                    n_budget = n_budget, bytes = bytes, n_compared = sum(both), n_agree = sum(agree),
                    normal_failed = normal_failed, problems = unique(problems),
                    tumour = basename(loc$tumour), normal = if (is.null(loc$normal)) NULL else basename(loc$normal)))
}

# ---- output ----------------------------------------------------------------------

# window.SV_VIEW_META / SV_VIEW_INDEX / SV_VIEW_GENES and the inert blob element (reader: assets/js/sv_view.js)
sv_view_scripts = function(S) {
  num = function(v) paste(ifelse(is.na(v), "null", format(v, scientific = FALSE, trim = TRUE)), collapse = ",")
  idx = if (length(S$index) > 0)
    paste0(js_quote(names(S$index)), ":[", vapply(S$index, num, character(1)), "]", collapse = ",") else ""
  meta = sprintf("{v:1,window:%d,maxReads:%d,hasNormal:%s,minIndel:%d,minClip:%d,fields:%s}",
                 S$meta$window, S$meta$max_reads, if (isTRUE(S$meta$has_normal)) "true" else "false",
                 SVV_MIN_INDEL, SVV_MIN_CLIP, js_vec(SVV_INDEX_FIELDS))
  blobs = if (length(S$blobs) > 0)
    paste0(js_quote(names(S$blobs)), ":", js_quote(unname(S$blobs)), collapse = ",") else ""
  g = S$genes
  genes = if (!is.null(g) && length(g$tx) > 0) {
    by = vapply(g$by, js_vec, character(1))
    sprintf("{source:%s,tx:{%s},by:{%s}}", js_quote(if (is.null(g$source) || is.na(g$source)) "" else g$source),
            paste0(js_quote(names(g$tx)), ":", unname(g$tx), collapse = ","),
            paste0(js_quote(names(by)), ":", by, collapse = ","))
  } else "null"
  paste0("<script>window.SV_VIEW_META = ", meta, ";\nwindow.SV_VIEW_INDEX = {", idx, "};\n",
         "window.SV_VIEW_GENES = ", genes, ";</script>\n",
         '<script type="application/json" id="', SVV_DATA_ID, '">{', blobs, "}</script>\n")
}

# Above the table: how to open a view, or why there are none
sv_view_hint = function(S) {
  if (identical(S$status, "ok"))
    return(tags$p(class = "svv-hint",
                  "Use the read-view button at the start of a row to see the reads behind that call; the ", tags$em("reads sup/inf"),
                  " column counts the reads supporting it (sup) over the informative ones reaching a breakpoint (inf), in the tumour (T) and normal (N)."))
  if (is.null(S$status) || identical(S$status, "off")) return(NULL)
  section_notice(paste0("SV read views are not available: ", S$reason, "."), warn = TRUE)
}

# The host assets/js/sv_view.js draws into, directly under the table
sv_view_panel = function(S) {
  if (!identical(S$status, "ok")) return(NULL)
  tags$section(id = "sv-view-panel", class = "svv-panel", hidden = NA, `aria-live` = "polite")
}

sv_view_footnote = function(S) {
  if (!identical(S$status, "ok")) return(NULL)
  st = S$stats
  n = function(x) format(x, big.mark = ",")
  parts = c(
    sprintf("<strong>SV read views.</strong> Reads were taken from %s%s for %s of %s rows; %s views are embedded (%s kB).",
            htmltools::htmlEscape(st$tumour),
            if (is.null(st$normal)) "" else paste0(" and ", htmltools::htmlEscape(st$normal)),
            n(st$n_views), n(st$n_rows), n(st$n_blobs), n(round(st$bytes / 1024))),
    if (st$n_views < st$n_rows || st$n_budget > 0)
      sprintf("Rows get a view in this order: priority 1&ndash;2 key findings, then the table from the top, at most %s rows%s.",
              n(SVV_MAX_SVS), if (isTRUE(st$n_nopos > 0))
                "; a row without a position has no view" else ""),
    sprintf("A row with both breakpoints on one contig and at most %s apart is one linear view over the whole event; any other is a breakpoint split view, one panel of &plusmn;%s per breakpoint.",
            fmt_bp(SVV_LINEAR_MAX), fmt_bp(S$meta$window)),
    sprintf("Each row of a view is one read: its alignments in read order, joined where the read jumps. A read <em>supports</em> the call when one of its junctions joins the two called breakpoints (within %d bp, in the called orientation), or when its insertions / deletions of at least %d bp add up to the called length (&plusmn;%d%%). A <em>reference</em> read is aligned straight across a breakpoint. Colours follow JBrowse: deletion-type red, insertion pink, duplication-type teal, the two inversion junctions green and navy, another chromosome rust.",
            SVV_BP_TOL, SVV_MIN_INDEL, as.integer(100 * SVV_LEN_TOL)),
    sprintf("At most %d tumour reads and half as many normal reads are listed (supporting reads first); coverage, arcs and counts use every read. Coverage is read depth in the view with deletions of at least %d bp taken out.",
            S$meta$max_reads, SVV_MIN_INDEL),
    if (st$n_compared > 0)
      sprintf("The supporting-read count is within %d reads or %d%% of the caller's own support for %s of %s rows; in tandem repeats the two differ by design, since every read with an event of that length there is counted.",
              SVV_AGREE_ABS, as.integer(100 * SVV_AGREE_REL), n(st$n_agree), n(st$n_compared)),
    if (st$n_budget > 0)
      sprintf("Views were embedded in that order while they fit the embedding limit (--sv-view-max-mb); %s were left out and keep their counts.", n(st$n_budget)),
    if (st$n_failed > 0)
      sprintf("Extraction failed for %s rows, shown as n/a (not as zero reads): %s.", n(st$n_failed),
              htmltools::htmlEscape(paste(utils::head(st$problems, 2), collapse = "; "))),
    if (!is.null(st$normal_failed))
      sprintf("The normal alignment could not be read (%s); views show the tumour only.", htmltools::htmlEscape(st$normal_failed)),
    "Read-level data is embedded for these views: per read its alignment extents, strand, clipped ends, haplotype tag and larger insertions / deletions. No read names, bases or qualities. <code>--sv-views none</code> leaves it out.")
  HTML(paste0('<p class="table-footnote svv-footnote">', paste(parts, collapse = " "), "</p>"))
}
