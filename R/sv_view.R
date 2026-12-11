# SV views: for a row of the SV table, a schematic of how the rearrangement joins the genome (from the table and the bundled transcript models alone, so it is in every report) and, when alignments are found, the reads at its breakpoints classed as junction-supporting / reference-spanning / other. Drawn in the browser by assets/js/sv_view.js. Called from the setup chunk after build_pileups(), not a section module, because the selection reads the key findings. Reuses R/pileup.R for alignment discovery, the transcript models and the blob encoding; the extraction is its own (`samtools view`, never mpileup: SV evidence is alignment segments, clips and SA partners, not per-base differences)

SVVIEW_WINDOW        = 500L   # bp of reads shown either side of a breakpoint
SVVIEW_MERGE         = 2000L  # two breakpoints of one SV this close on a contig share one read window
SVVIEW_MAX_READS     = 150L   # reads listed per sample per SV
SVVIEW_MAX_SVS       = 300L   # SVs extracted (bounds render time)
SVVIEW_MAX_MB        = 1      # base64 bytes of SV read views embedded
SVVIEW_CHUNK         = 50L    # SVs per samtools call
SVVIEW_BP_TOL        = 50L    # bp an alignment edge may sit from the called breakpoint
SVVIEW_MIN_CLIP      = 30L    # clipped bases that make an alignment edge a candidate junction
SVVIEW_MIN_INDEL     = 10L    # CIGAR insertions / deletions kept (bp)
SVVIEW_INDEL_POS_MAX = 500L   # CIGAR indels count up to min(the called length, this) outside the call (tandem repeats), at least SVVIEW_BP_TOL
SVVIEW_LEN_TOL       = 0.2    # relative tolerance of the net CIGAR length change against the called length (at least 10 bp)
SVVIEW_DISAGREE_ABS  = 3L     # supporting reads vs the caller's support: a difference above this ...
SVVIEW_DISAGREE_REL  = 0.5    # ... and above this fraction of the caller's support counts as a disagreement
SVVIEW_GENES_MAX_KB  = 300    # transcript models embedded for the schematics
SVVIEW_GENE_FLANK    = 10000L # models this close to a breakpoint are offered to the schematic
SVVIEW_GENE_SPAN_PAD = 0.35   # ... and for a DEL/DUP/INV those within this fraction of its span, which covers what is drawn either side of it: the schematic's lane (25% and a margin) and the read panel (SVVIEW_FRAME_PAD)
SVVIEW_MAX_GENE_LANES = 3L    # models per breakpoint (per span for DEL/DUP/INV)
SVVIEW_DATA_ID       = "sv-view-data"
SVVIEW_INDEX_FIELDS  = c("status", "t_sup", "t_ref_a", "t_ref_b", "t_sup_hp1", "t_sup_hp2", "t_sup_hp0",
                         "n_sup", "n_ref_a", "n_ref_b", "blob")
SVVIEW_SPAN_TYPES    = c("DEL", "DUP", "INV")
SVVIEW_FRAME_TYPES   = c("DEL", "DUP", "INV", "INS")  # span classes whose reads are drawn in one panel over the whole event
SVVIEW_FRAME_PAD     = 0.2    # that panel runs this fraction of the span past either breakpoint (at least SVVIEW_WINDOW)
SVVIEW_FRAME_MAX_INV = 1000000L # an inversion-type row longer than this keeps its two breakpoint windows

# ---- selection ------------------------------------------------------------------

# Priority of every SV row for the read extraction and the gene-model budget: 1 a tier 1-2 SV key finding, 2 a Padfoot HIGH_* rating, 3 a hit on any registered gene list, 4 the rest; 9 a whitelist-rescued row that is not a key finding (never extracted). Returns an integer vector parallel to the rows
sv_view_priority = function(sv_table, findings = NULL, all_panels = NULL) {
  n = nrow(sv_table)
  prio = rep(4L, n)
  hits = tryCatch(unique(sv_panel_hit_table(sv_table, all_panels)$id), error = function(e) character(0))
  prio[sv_table$id %in% hits] = 3L
  if ("padfoot_impact" %in% names(sv_table))
    prio[!is.na(sv_table$padfoot_impact) & startsWith(as.character(sv_table$padfoot_impact), "HIGH_")] = 2L
  key = character(0)
  if (!is.null(findings) && nrow(findings) > 0 && all(c("type", "tier", "source_id") %in% names(findings))) {
    f = findings[findings$type == "SV" & !is.na(findings$tier) & findings$tier <= 2L, ]
    key = unique(trimws(unlist(strsplit(as.character(f$source_id), ",", fixed = TRUE))))
  }
  is_key = sv_table$id %in% key
  prio[!is_key & sv_is_rescued(sv_table)] = 9L
  prio[is_key] = 1L
  prio
}

# Row order by priority, then caller support (most first), then id: the order budgets are spent in
sv_view_order = function(sv_table, prio) {
  sup = if ("support" %in% names(sv_table)) suppressWarnings(as.numeric(sv_table$support)) else rep(NA_real_, nrow(sv_table))
  order(prio, -ifelse(is.na(sup), -1, sup), as.character(sv_table$id))
}

# ---- gene models for the schematic -------------------------------------------------

# Which transcript models each SV's schematic and read panel may draw: those within SVVIEW_GENE_FLANK of a breakpoint, or overlapping the span of a DEL/DUP/INV and its drawn flanks (SVVIEW_GENE_SPAN_PAD); the row's own annotated genes first, then models holding a breakpoint, coding before non-coding, the longer first; at most SVVIEW_MAX_GENE_LANES per side (side B is empty for a span, whose models all sit in A). `sv` must be in budget order. Returns list(by = id -> list(a, b, more), tx = models used, source, n_dropped, dropped = ids past the budget: an id in neither has no model nearby), or NULL
sv_view_genes = function(sv, tx, max_bytes = SVVIEW_GENES_MAX_KB * 1024) {
  if (is.null(tx) || nrow(tx) == 0 || is.null(sv) || nrow(sv) == 0) return(NULL)
  sv = as.data.table(sv)
  span = !(sv$svclass %in% SV_JUNCTION_CLASSES) & sv$svtype %in% SVVIEW_SPAN_TYPES &
         !is.na(sv$pos_b) & !is.na(sv$chrom_b) & sv$chrom_b == sv$chrom_a
  two  = !span & !is.na(sv$pos_b) & !is.na(sv$chrom_b) & sv$svclass != "single breakend"
  # A span is drawn with flanks in proportion to its length, so the lookup reaches as far as the drawing does; n1-n2 is the span with the fixed flank, whose models come first (below)
  pad = pmax(SVVIEW_GENE_FLANK, as.integer(ceiling(SVVIEW_GENE_SPAN_PAD * abs(sv$pos_b - sv$pos_a))))
  q = rbindlist(list(
    sv[span,  .(row = which(span),  side = 1L, chrom = chrom_a, start = pmin(pos_a, pos_b) - pad[span],
                end = pmax(pos_a, pos_b) + pad[span], p1 = pos_a, p2 = pos_b,
                n1 = pmin(pos_a, pos_b) - SVVIEW_GENE_FLANK, n2 = pmax(pos_a, pos_b) + SVVIEW_GENE_FLANK)],
    sv[!span, .(row = which(!span), side = 1L, chrom = chrom_a, start = pos_a - SVVIEW_GENE_FLANK,
                end = pos_a + SVVIEW_GENE_FLANK, p1 = pos_a, p2 = pos_a,
                n1 = pos_a - SVVIEW_GENE_FLANK, n2 = pos_a + SVVIEW_GENE_FLANK)],
    sv[two,   .(row = which(two),   side = 2L, chrom = chrom_b, start = pos_b - SVVIEW_GENE_FLANK,
                end = pos_b + SVVIEW_GENE_FLANK, p1 = pos_b, p2 = pos_b,
                n1 = pos_b - SVVIEW_GENE_FLANK, n2 = pos_b + SVVIEW_GENE_FLANK)]))
  q = q[!is.na(chrom) & !is.na(start)]
  if (nrow(q) == 0) return(NULL)
  q[, `:=`(start = as.integer(pmax(start, 1L)), end = as.integer(end))]
  m = tx[, .(chrom, start = tx_start, end = tx_end, transcript, gene,
             coding = !is.na(cds_start), len = tx_end - tx_start)]
  setkey(m, chrom, start, end)
  ov = foverlaps(q, m, by.x = c("chrom", "start", "end"), nomatch = NULL)
  if (nrow(ov) == 0) return(NULL)
  own_syms = lapply(seq_len(nrow(sv)), function(i) {
    g = c(if ("gene_a" %in% names(sv)) sv$gene_a[i], if ("gene_b" %in% names(sv)) sv$gene_b[i])
    toupper(trimws(unlist(strsplit(as.character(g[!is.na(g)]), "[,;&]"))))
  })
  ov[, own  := unlist(Map(function(g, r) toupper(g) %in% own_syms[[r]], gene, row), use.names = FALSE)]
  ov[, hold := (start <= p1 & end >= p1) | (start <= p2 & end >= p2)]
  # Models only in a long span's proportional flank come after every model in or beside the span, so they fill lanes the span leaves free and never take one
  ov[, near := start <= n2 & end >= n1]
  setorder(ov, row, side, -own, -hold, -near, -coding, -len, transcript)
  ov[, k := seq_len(.N), by = .(row, side)]
  more = ov[k > SVVIEW_MAX_GENE_LANES, .(more = .N), by = row]
  ov = ov[k <= SVVIEW_MAX_GENE_LANES]
  # The byte budget, spent in row order: a model is paid for by the first SV that shows it, and an SV keeps its track only when all of its models fit
  json = pileup_gene_json(tx[transcript %in% ov$transcript])
  first = ov[, .(row = min(row)), by = transcript][order(row, transcript)]
  first[, cum := cumsum(nchar(json[transcript]) + nchar(transcript) + 4L)]
  fits = first[cum <= max_bytes, transcript]
  ok_rows = ov[, .(ok = all(transcript %in% fits)), by = row][ok == TRUE, row]
  dropped = as.character(sv$id[setdiff(unique(ov$row), ok_rows)])
  n_dropped = length(dropped)
  ov = ov[row %in% ok_rows]
  if (nrow(ov) == 0) return(list(by = list(), tx = character(0), source = attr(tx, "source"), n_dropped = n_dropped, dropped = dropped))
  by = lapply(split(ov, ov$row), function(d) {
    list(a = d$transcript[d$side == 1L], b = d$transcript[d$side == 2L],
         more = { x = more$more[more$row == d$row[1]]; if (length(x)) x else 0L })
  })
  names(by) = sv$id[as.integer(names(by))]
  list(by = by, tx = json[names(json) %in% ov$transcript], source = attr(tx, "source"), n_dropped = n_dropped, dropped = dropped)
}

# ---- read windows ----------------------------------------------------------------

# Read windows of the selected SVs: one row per window ("side"), holding one breakpoint or, when both lie within SVVIEW_MERGE on one contig, both. Columns id, side (1, 2), chrom, start, end, bp1, o1, k1, bp2, o2, k2: breakpoint positions, their orientation (+1 the retained sequence ends there, -1 it starts there, NA unknown) and which end of the SV they are (1 = A, 2 = B). An insertion and a single breakend have one breakpoint
sv_view_sides = function(sv, window = SVVIEW_WINDOW) {
  sv = as.data.table(sv)
  oa = if ("orient_a" %in% names(sv)) as.integer(sv$orient_a) else rep(NA_integer_, nrow(sv))
  ob = if ("orient_b" %in% names(sv)) as.integer(sv$orient_b) else rep(NA_integer_, nrow(sv))
  d = data.table(id = as.character(sv$id), ca = as.character(sv$chrom_a), pa = as.integer(sv$pos_a),
                 cb = as.character(sv$chrom_b), pb = as.integer(sv$pos_b), oa = oa, ob = ob,
                 one = sv$svclass == "single breakend" | sv$svtype == "INS" | is.na(sv$pos_b) | is.na(sv$chrom_b))
  d = d[!is.na(ca) & !is.na(pa)]
  d[, merged := !one & ca == cb & abs(pb - pa) <= SVVIEW_MERGE]
  na = NA_integer_
  out = rbindlist(list(
    d[one == TRUE,  .(id, side = 1L, chrom = ca, bp1 = pa, o1 = oa, k1 = 1L, bp2 = na, o2 = na, k2 = na)],
    d[merged == TRUE & pa <= pb, .(id, side = 1L, chrom = ca, bp1 = pa, o1 = oa, k1 = 1L, bp2 = pb, o2 = ob, k2 = 2L)],
    d[merged == TRUE & pa >  pb, .(id, side = 1L, chrom = ca, bp1 = pb, o1 = ob, k1 = 2L, bp2 = pa, o2 = oa, k2 = 1L)],
    d[one == FALSE & merged == FALSE, .(id, side = 1L, chrom = ca, bp1 = pa, o1 = oa, k1 = 1L, bp2 = na, o2 = na, k2 = na)],
    d[one == FALSE & merged == FALSE, .(id, side = 2L, chrom = cb, bp1 = pb, o1 = ob, k1 = 2L, bp2 = na, o2 = na, k2 = na)]))
  out[, `:=`(start = pmax(bp1 - window, 1L), end = fifelse(is.na(bp2), bp1, bp2) + window)]
  setorder(out, id, side)
  out[]
}

# ---- the display frame of a span row ---------------------------------------------------

# Rows whose reads are drawn in one panel across the whole event instead of one window per breakpoint: the span classes (svclass is the plain type, never "same contig", which an intra-chromosomal breakend is too) DEL, DUP and INS always, INV up to SVVIEW_FRAME_MAX_INV. Returns id, fstart, fend. This is display only: the reads are still those of sv_view_sides()' windows and are classified against those windows, so no count depends on the frame
sv_view_frames = function(sv, window = SVVIEW_WINDOW) {
  sv = as.data.table(sv)
  type = as.character(sv$svtype)
  ins = !is.na(type) & type == "INS"
  pa = as.integer(sv$pos_a)
  pb = fifelse(ins | is.na(sv$pos_b), pa, as.integer(sv$pos_b))
  same = ins | (!is.na(sv$chrom_b) & !is.na(sv$pos_b) & as.character(sv$chrom_b) == as.character(sv$chrom_a))
  lo = pmin(pa, pb); hi = pmax(pa, pb)
  ok = !is.na(sv$chrom_a) & !is.na(pa) & !is.na(type) & type %in% SVVIEW_FRAME_TYPES &
       as.character(sv$svclass) == type & same & !(type == "INV" & hi - lo > SVVIEW_FRAME_MAX_INV)
  ok[is.na(ok)] = FALSE
  pad = pmax(as.integer(window), as.integer(ceiling(SVVIEW_FRAME_PAD * (hi - lo))))
  data.table(id = as.character(sv$id), fstart = pmax(lo - pad, 1L), fend = hi + pad)[ok]
}

# The windows of one framed SV as a single side over [fstart, fend], its breakpoints in genomic order
sv_view_frame_side = function(sd, fstart, fend) {
  b = rbindlist(list(sd[, .(bp = bp1, o = o1, k = k1)], sd[!is.na(bp2), .(bp = bp2, o = o2, k = k2)]))
  setorder(b, bp, k)
  na = NA_integer_
  two = nrow(b) > 1L
  data.table(id = sd$id[1], side = 1L, chrom = sd$chrom[1], bp1 = b$bp[1], o1 = b$o[1], k1 = b$k[1],
             bp2 = if (two) b$bp[2] else na, o2 = if (two) b$o[2] else na, k2 = if (two) b$k[2] else na,
             start = as.integer(fstart), end = as.integer(fend))
}

# The classified records of one framed SV, each once (a long read can overlap both windows), placed in the frame
sv_view_frame_cl = function(cl, fstart, fend) {
  d = unique(cl, by = "rid")
  d[, `:=`(side = 1L, wstart = as.integer(fstart), wend = as.integer(fend))]
  d[]
}

# ---- samtools --------------------------------------------------------------------

# `samtools view --keep-tag` (1.12 and later) is what keeps sequences' worth of MM/ML tags out of the stream
sv_view_supported = function(help = NULL) {
  if (is.null(help))
    help = tryCatch(suppressWarnings(system2("samtools", c("view", "--help"), stdout = TRUE, stderr = TRUE)),
                    error = function(e) character(0))
  any(grepl("--keep-tag", help, fixed = TRUE))
}

# The awk half of the extraction: a record's CIGAR (thousands of operations on a long read) is reduced where it streams to its reference length, its clips and its insertions / deletions of at least MINI bp ("offset:length", a deletion negative, the offset in reference bases from POS), and every SA entry to "contig,pos,strand,reference length,left clip,right clip". Output: QNAME FLAG RNAME POS MAPQ length left-clip right-clip indels SA HP. split() rather than a match() loop, which would copy the CIGAR once per operation
SVVIEW_AWK = c(
  'function cig(c,   n, i, v, op, al) {',
  '  R_len = 0; R_lc = 0; R_rc = 0; R_ind = ""; al = 0',
  '  n = split(c, NUMS, /[MIDNSHP=X]/) - 1',
  '  split(c, OPS, /[0-9]+/)',
  '  for (i = 1; i <= n; i++) {',
  '    v = NUMS[i] + 0; op = OPS[i + 1]',
  '    if (op == "M" || op == "=" || op == "X") { R_len += v; al = 1 }',
  '    else if (op == "D" || op == "N") { if (v >= MINI) R_ind = R_ind (R_ind == "" ? "" : ";") R_len ":-" v; R_len += v }',
  '    else if (op == "I") { if (v >= MINI) R_ind = R_ind (R_ind == "" ? "" : ";") R_len ":" v }',
  '    else if (op == "S" || op == "H") { if (al) R_rc += v; else R_lc += v }',
  '  }',
  '}',
  'BEGIN { FS = "\\t"; OFS = "\\t" }',
  '{',
  '  sa = ""; hp = ""',
  '  for (i = 7; i <= NF; i++) {',
  '    if (substr($i, 1, 5) == "SA:Z:") sa = substr($i, 6)',
  '    else if (substr($i, 1, 5) == "HP:i:") hp = substr($i, 6)',
  '  }',
  '  cig($6); len = R_len; lc = R_lc; rc = R_rc; ind = R_ind; out = ""',
  '  m = split(sa, E, ";")',
  '  for (j = 1; j <= m; j++) {',
  '    if (E[j] == "") continue',
  '    split(E[j], F, ",")',
  '    cig(F[4])',
  '    out = out (out == "" ? "" : ";") F[1] "," F[2] "," F[3] "," R_len "," R_lc "," R_rc',
  '  }',
  '  print $1, $2, $3, $4, $5, len, lc, rc, ind, out, hp',
  '}')

SVVIEW_REC_COLS = c("qname", "flag", "chrom", "pos", "mapq", "len", "lc", "rc", "ind", "sa", "hp")

# The reduced records as a table; every field literal (a QNAME can be "NA")
sv_view_read_records = function(p) {
  empty = setNames(data.table(character(), integer(), character(), integer(), integer(), integer(), integer(),
                              integer(), character(), character(), character()), SVVIEW_REC_COLS)
  if (!file.exists(p) || file.size(p) == 0) return(empty)
  dt = fread(p, sep = "\t", header = FALSE, quote = "", na.strings = NULL, col.names = SVVIEW_REC_COLS,
             colClasses = list(character = c(1, 3, 9, 10, 11), integer = c(2, 4, 5, 6, 7, 8)))
  # Unmapped records placed at their mate's position carry no alignment
  dt[bitwAnd(flag, 4L) == 0L & len > 0L]
}

# One `samtools view | cut | awk` per alignment over all windows of a chunk, the alignments in parallel. view -M -L seeks through the index; --keep-tag SA,HP and cut drop the sequence, qualities and every other tag before anything is parsed. /bin/sh has no pipefail, so each stage's exit status goes to its own file. Returns per sample the record table, or a string saying why it failed
sv_view_run = function(sides, bams, fasta = NULL, tmp = tempfile("svview_")) {
  dir.create(tmp, showWarnings = FALSE, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  bed = file.path(tmp, "win.bed")
  w = unique(sides[, .(chrom, start = start - 1L, end)])
  setorder(w, chrom, start)
  fwrite(w, bed, sep = "\t", col.names = FALSE, scipen = 50)
  awk = file.path(tmp, "reduce.awk")
  writeLines(SVVIEW_AWK, awk)
  q = shQuote
  lines = pileup_ref_guard(tmp)
  for (nm in names(bams)) {
    f = function(x) q(file.path(tmp, paste0(nm, ".", x)))
    lines = c(lines, sprintf(
      "( ( samtools view -M -L %s %s --keep-tag SA,HP %s 2> %s; echo $? > %s ) | cut -f1-6,12- | awk -v MINI=%d -f %s > %s 2> %s; echo $? > %s ) &",
      q(bed), if (grepl("\\.cram$", bams[[nm]]) && !is.null(fasta)) paste("-T", q(fasta)) else "", q(bams[[nm]]),
      f("view.err"), f("view.rc"), SVVIEW_MIN_INDEL, q(awk), f("out"), f("awk.err"), f("awk.rc")))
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
    out[[nm]] = if (!identical(v, 0L)) paste0("samtools view failed (", v, "): ", err("view.err"))
                else if (!identical(a, 0L)) paste0("awk failed (", a, "): ", err("awk.err"))
                else tryCatch(sv_view_read_records(file.path(tmp, paste0(nm, ".out"))),
                              error = function(e) paste0("unreadable extraction: ", conditionMessage(e)))
  }
  out
}

# ---- classification ----------------------------------------------------------------

# Does an alignment [pos, end] with clips lc / rc have a junction edge at breakpoint p? Orientation +1: the retained sequence ends at p, so the alignment ends there and is clipped on its right; -1: it starts there, clipped on its left; NA: either
sv_view_edge = function(pos, end, lc, rc, p, o, tol = SVVIEW_BP_TOL, min_clip = SVVIEW_MIN_CLIP) {
  right = abs(end - p) <= tol & rc >= min_clip
  left  = abs(pos - p) <= tol & lc >= min_clip
  out = fifelse(is.na(o), right | left, fifelse(o > 0L, right, left))
  out & !is.na(p)
}

# "a,b,c;d,e,f" fields of the reduced records as a long table keyed by record id
sv_view_split = function(rid, x, sep, cols, types) {
  keep = nzchar(x)
  if (!any(keep)) return(NULL)
  parts = strsplit(x[keep], ";", fixed = TRUE)
  flat = unlist(parts, use.names = FALSE)
  dt = setDT(tstrsplit(flat, sep, fixed = TRUE))
  if (ncol(dt) != length(cols)) return(NULL)
  setnames(dt, cols)
  for (j in seq_along(cols)) if (types[j] == "i") set(dt, j = cols[j], value = suppressWarnings(as.integer(dt[[cols[j]]])))
  dt[, rid := rep(rid[keep], lengths(parts))]
  dt[]
}

# Classify one sample's records against the SVs they overlap. `rec`: sv_view_read_records(); `sides`: sv_view_sides(); `sv`: id, svtype, sv_len (and positions, for the called length). Returns one row per record per window it overlaps: id, side, rid, qname, pos, end, flag, mapq, hp, lc, rc, sup (the record itself shows the junction), ref1 / ref2 (it runs through breakpoint 1 / 2 of the window untouched), wstart, wend
# A record supports the SV when it has a junction edge at one breakpoint and another segment of the same read (its SA tag lists them all) has one at the other; with one breakpoint, the edge alone; or, for DEL / DUP / INS, when the insertions and deletions in its CIGAR over the call add up to the called length (SVVIEW_LEN_TOL)
sv_view_classify = function(rec, sides, sv) {
  empty = data.table(id = character(), side = integer(), rid = integer(), qname = character(), pos = integer(),
                     end = integer(), flag = integer(), mapq = integer(), hp = integer(), lc = integer(),
                     rc = integer(), sup = logical(), ref1 = logical(), ref2 = logical(),
                     wstart = integer(), wend = integer())
  if (is.null(rec) || nrow(rec) == 0 || nrow(sides) == 0) return(empty)
  rec = copy(rec)[, `:=`(rid = .I, end = pos + len - 1L)]
  win = copy(sides)[, `:=`(wstart = start, wend = end)]
  setkey(win, chrom, start, end)
  x = foverlaps(rec[, .(chrom, start = pos, end, rid)], win, by.x = c("chrom", "start", "end"), nomatch = NULL)
  if (nrow(x) == 0) return(empty)
  x = x[, .(id, side, rid, bp1, o1, k1, bp2, o2, k2, wstart, wend)]
  x[rec, on = "rid", `:=`(qname = i.qname, pos = i.pos, end = i.end, flag = i.flag, mapq = i.mapq,
                          hp = suppressWarnings(as.integer(i.hp)), lc = i.lc, rc = i.rc)]
  # Both breakpoints of each SV, whichever window they are in
  bps = rbindlist(list(sides[, .(id, k = k1, bchrom = chrom, bpos = bp1, bo = o1)],
                       sides[!is.na(bp2), .(id, k = k2, bchrom = chrom, bpos = bp2, bo = o2)]))
  nbp = bps[, .(nbp = .N), by = id]
  x[nbp, on = "id", nbp := i.nbp]
  x[, `:=`(e1 = sv_view_edge(pos, end, lc, rc, bp1, o1), e2 = sv_view_edge(pos, end, lc, rc, bp2, o2))]

  # Partner edges from the SA tag: per record, which end (k) of this SV another segment of the read reaches
  sa = sv_view_split(rec$rid, rec$sa, ",", c("schrom", "spos", "sstrand", "slen", "slc", "src"),
                     c("c", "i", "c", "i", "i", "i"))
  x[, `:=`(p1 = FALSE, p2 = FALSE)]   # a partner segment has an edge at end A (p1) / end B (p2)
  if (!is.null(sa) && nrow(sa) > 0) {
    sa[, send := spos + slen - 1L]
    cand = unique(x[e1 | e2, .(id, rid)])
    if (nrow(cand) > 0) {
      j = merge(cand, sa, by = "rid", allow.cartesian = TRUE)
      j = merge(j, bps, by = "id", allow.cartesian = TRUE)
      j = j[schrom == bchrom & sv_view_edge(spos, send, slc, src, bpos, bo)]
      if (nrow(j) > 0) {
        x[unique(j[k == 1L, .(id, rid)]), on = .(id, rid), p1 := TRUE]
        x[unique(j[k == 2L, .(id, rid)]), on = .(id, rid), p2 := TRUE]
      }
    }
  }
  # An edge at end k needs a partner at the other end
  other = function(k, p1, p2) fifelse(k == 1L, p2, p1)
  x[, sup := fifelse(nbp < 2L, e1,
                     (e1 & other(k1, p1, p2)) | (!is.na(e2) & e2 & !is.na(k2) & other(k2, p1, p2)))]
  x[is.na(sup), sup := FALSE]

  # CIGAR insertions / deletions of the called length
  svd = as.data.table(sv)[, .(id = as.character(id), svtype = as.character(svtype),
                              L = abs(suppressWarnings(as.numeric(sv_len))),
                              pa = as.integer(pos_a), pb = as.integer(pos_b))]
  svd[, L := fifelse(is.na(L) | L == 0, as.numeric(abs(pb - pa)), L)]
  svd = svd[svtype %in% c("DEL", "DUP", "INS") & !is.na(L) & L >= SVVIEW_MIN_INDEL]
  ind = sv_view_split(rec$rid, rec$ind, ":", c("off", "v"), c("i", "i"))
  if (!is.null(ind) && nrow(ind) > 0 && nrow(svd) > 0) {
    j = merge(unique(x[id %in% svd$id, .(id, rid, pos)]), ind, by = "rid", allow.cartesian = TRUE)
    j = merge(j, svd, by = "id")
    j[, `:=`(at = pos + off, ptol = pmax(SVVIEW_BP_TOL, pmin(L, SVVIEW_INDEL_POS_MAX)),
             lo = fifelse(svtype == "INS", pa, pmin(pa, pb, na.rm = TRUE)),
             hi = fifelse(svtype == "INS", pa, pmax(pa, pb, na.rm = TRUE)))]
    # The net length change of the alignment over the call and its surroundings: an aligner often writes one event as several smaller gaps, and the caller reports their sum
    j = j[at >= lo - ptol & at <= hi + ptol,
          .(net = sum(v), L = L[1], svtype = svtype[1]), by = .(id, rid)]
    j = j[abs(fifelse(svtype == "DEL", -net, net) - L) <= pmax(SVVIEW_LEN_TOL * L, 10)]
    if (nrow(j) > 0) x[unique(j[, .(id, rid)]), on = .(id, rid), sup := TRUE]
  }
  # Through a breakpoint untouched: aligned across it with no clipped edge in the window (a read of the reciprocal junction ends a few bases past this one, and is not evidence for the reference)
  clipped = (x$lc >= SVVIEW_MIN_CLIP & x$pos >= x$wstart) | (x$rc >= SVVIEW_MIN_CLIP & x$end <= x$wend)
  through = function(p) !is.na(p) & x$pos <= p - SVVIEW_BP_TOL & x$end >= p + SVVIEW_BP_TOL & !x$sup & !clipped
  x[, `:=`(ref1 = through(bp1), ref2 = through(bp2))]
  x[, .(id, side, rid, qname, pos, end, flag, mapq, hp, lc, rc, sup, ref1, ref2, k1, k2, wstart, wend)]
}

# Per SV and read (QNAME): its class (2 supporting, 1 reference-spanning at some breakpoint, 0 other), haplotype and whether it runs through end A / end B untouched
sv_view_reads = function(cl) {
  if (nrow(cl) == 0)
    return(data.table(id = character(), qname = character(), cls = integer(), hp = integer(),
                      ref_a = logical(), ref_b = logical(), lead = integer()))
  cl[, .(cls = if (any(sup)) 2L else if (any(ref1 | ref2)) 1L else 0L,
         hp = { h = hp[!is.na(hp) & hp %in% 1:2]; if (length(h)) h[1] else 0L },
         ref_a = any((ref1 & k1 == 1L) | (ref2 & !is.na(k2) & k2 == 1L)),
         ref_b = any((ref1 & k1 == 2L) | (ref2 & !is.na(k2) & k2 == 2L)),
         lead = min(pos)), by = .(id, qname)]
}

# Counts per SV, over every read (before any downsampling)
sv_view_summary = function(reads) {
  reads[, .(sup = sum(cls == 2L), ref_a = sum(ref_a & cls != 2L), ref_b = sum(ref_b & cls != 2L),
            sup_hp1 = sum(cls == 2L & hp == 1L), sup_hp2 = sum(cls == 2L & hp == 2L),
            sup_hp0 = sum(cls == 2L & hp == 0L), n = .N), by = id]
}

# ---- serialisation -----------------------------------------------------------------

# One sample of one SV as JSON: {"n": reads in the windows, "m": reads listed, "r": [[side (0-based), start, end, flags, mapq, hp, class, link, [off, len, ...]?], ...]}. start / end are half-open offsets in the side's window; flags 1 reverse, 2 supplementary, 4 clipped at its left edge, 8 at its right, 16 continues left of the window, 32 right; link numbers the read within this sample, so the segments of one read share it (read names are not embedded); the optional last element lists CIGAR insertions (+) and deletions (-) as window offset, length
# `split_at` (a framed row with two collection windows: the position midway between them): past max_reads the listed reads are taken alternately from either end, class by class, instead of leftmost first, which would thin out end B alone and read as a wider loss there
sv_view_sample_json = function(cl, reads, ind = NULL, max_reads = SVVIEW_MAX_READS, split_at = NULL) {
  if (nrow(reads) == 0) return('{"n":0,"m":0,"r":[]}')
  reads = copy(reads)
  n_all = nrow(reads)
  setorder(reads, -cls, lead, qname)
  if (!is.null(split_at) && n_all > max_reads) {
    reads[, far := lead >= split_at]
    reads[, rk := seq_len(.N), by = .(cls, far)]
    kept = reads[order(-cls, rk, far), qname][seq_len(max_reads)]
    reads = reads[qname %in% kept]
  }
  reads[, link := seq_len(.N) - 1L]
  d = copy(cl)
  d[reads, on = "qname", `:=`(cls = i.cls, hp_read = i.hp, link = i.link)]
  d = d[!is.na(link) & link < max_reads]
  setorder(d, link, side, pos)
  fl = bitwAnd(d$flag, 16L) %/% 16L + 2L * (bitwAnd(d$flag, 2048L) > 0L) +
       4L * (d$lc >= SVVIEW_MIN_CLIP & d$pos >= d$wstart) + 8L * (d$rc >= SVVIEW_MIN_CLIP & d$end <= d$wend) +
       16L * (d$pos < d$wstart) + 32L * (d$end > d$wend)
  ops = rep("", nrow(d))
  if (!is.null(ind) && nrow(ind) > 0 && nrow(d) > 0) {
    o = merge(d[, .(row = .I, rid, pos, wstart, wend)], ind, by = "rid", allow.cartesian = TRUE)
    o = o[pos + off >= wstart & pos + off <= wend]
    if (nrow(o) > 0) {
      o = o[, .(s = paste0(pos + off - wstart, ",", v, collapse = ",")), by = row]
      ops[o$row] = paste0(",[", o$s, "]")
    }
  }
  r = sprintf("[%d,%d,%d,%d,%d,%d,%d,%d%s]", d$side - 1L, pmax(d$pos, d$wstart) - d$wstart,
              pmin(d$end, d$wend) - d$wstart + 1L, as.integer(fl), d$mapq, d$hp_read, d$cls, d$link, ops)
  sprintf('{"n":%d,"m":%d,"r":[%s]}', n_all, min(n_all, max_reads), paste(r, collapse = ","))
}

# `fetch` (start, end of the windows the reads were collected in) marks `sides` as the single frame of a span row: the side then carries "fr":1 and "w":[[start, end], ...] as frame offsets
sv_view_serialise = function(id, sides, tumour_json, normal_json = NULL, fetch = NULL) {
  bp = function(p, s) if (is.na(p)) NULL else p - s
  sd = vapply(seq_len(nrow(sides)), function(i) {
    s = sides[i]
    o = c(s$o1, if (!is.na(s$bp2)) s$o2)
    fr = if (is.null(fetch)) "" else
      sprintf(',"fr":1,"w":[%s]', paste0("[", fetch$start - s$start, ",", fetch$end - s$start, "]", collapse = ","))
    sprintf('{"c":%s,"s":%d,"e":%d,"bp":[%s],"o":[%s],"k":[%s]%s}', js_quote(s$chrom), s$start, s$end,
            paste(c(bp(s$bp1, s$start), bp(s$bp2, s$start)), collapse = ","),
            paste(ifelse(is.na(o), "null", o), collapse = ","),
            paste(c(s$k1, if (!is.na(s$bp2)) s$k2), collapse = ","), fr)
  }, character(1))
  sprintf('{"v":1,"id":%s,"sides":[%s],"t":%s,"n":%s}', js_quote(id), paste(sd, collapse = ","),
          tumour_json, if (is.null(normal_json)) "null" else normal_json)
}

# ---- driver --------------------------------------------------------------------------

sv_view_off = function(status, reason = NULL) list(status = status, reason = reason, index = list(), blobs = character(0))

# opts: the read-view options of bin/render_report.R (mode, fasta, tumour, normal, sv_max_svs, sv_max_mb), or NULL. Returns list(genes = sv_view_genes() result or NULL, reads = list(status, reason, index, blobs, meta, stats, ...), fusions = id -> text). Never stops the render
build_sv_views = function(sv_table, all_panels, findings, hmf, opts, ctx) {
  if (is.null(sv_table) || nrow(sv_table) == 0) return(list(genes = NULL, reads = sv_view_off("off", "no SVs"), fusions = NULL))
  sv = as.data.table(sv_table)
  ord = tryCatch({
    prio = sv_view_priority(sv, findings, all_panels)
    list(prio = prio, order = sv_view_order(sv, prio))
  }, error = function(e) { message("SV views: selection failed: ", conditionMessage(e))
                           list(prio = rep(4L, nrow(sv)), order = seq_len(nrow(sv))) })
  genes = tryCatch({
    tx = pileup_load_transcripts(ctx$repo_dir, ctx$reference)
    if (is.null(tx)) list(status = "no_asset") else c(list(status = "ok"), sv_view_genes(sv[ord$order], tx))
  }, error = function(e) { message("SV views: gene models failed: ", conditionMessage(e)); NULL })
  reads = tryCatch(build_sv_reads_(sv, ord, opts, ctx),
                   error = function(e) { message("SV read views off: ", conditionMessage(e))
                                         sv_view_off("error", paste0("read extraction failed: ", conditionMessage(e))) })
  list(genes = genes, reads = reads, fusions = tryCatch(sv_view_fusions(hmf), error = function(e) NULL))
}

# HMF's fusion calls per SV id, quoted in the view (the schematic itself states geometry only)
sv_view_fusions = function(hmf) {
  fu = if (is.null(hmf)) NULL else hmf$fusions
  if (is.null(fu) || !is.data.frame(fu) || nrow(fu) == 0 || !"sv_id" %in% names(fu)) return(NULL)
  col = function(nm) if (nm %in% names(fu)) as.character(fu[[nm]]) else rep(NA_character_, nrow(fu))
  ex = function(g, e) paste0(g, ifelse(is.na(e) | e == "", "", paste0(" exon ", e)))
  txt = paste0(ex(col("five_gene"), col("five_exon")), " – ", ex(col("three_gene"), col("three_exon")),
               ifelse(is.na(col("frame")) | col("frame") == "", "", paste0(", ", col("frame"))),
               ifelse(is.na(col("type")), "", paste0(" (", col("type"), ")")))
  tapply(txt, as.character(fu$sv_id), function(v) paste(unique(v), collapse = "; "))
}

build_sv_reads_ = function(sv, ord, opts, ctx) {
  one = function(x, default) { x = unlist(x); if (is.null(x) || length(x) == 0 || is.na(x[1])) default else x[1] }
  mode  = as.character(one(opts$mode, "auto"))
  fasta = one(opts$fasta, NULL)
  if (is.null(opts)) return(sv_view_off("off", "not requested"))
  if (identical(mode, "none")) return(sv_view_off("off", "--pileup none"))
  explicit = !identical(mode, "auto") || !is.null(one(opts$tumour, NULL))
  loc = pileup_locate(ctx$sample_dir, ctx$sample_id, one(opts$tumour, NULL), one(opts$normal, NULL))
  # Silent without alignments unless they were asked for: most reports (every pipeline one) have none
  if (is.null(loc$tumour))
    return(sv_view_off(if (explicit) "no_inputs" else "off",
                       paste(c("no tumour alignment (BAM/CRAM with its index) was found", loc$problems), collapse = "; ")))
  bams = c(list(tumour = loc$tumour), if (!is.null(loc$normal)) list(normal = loc$normal))
  cram = vapply(bams, function(b) grepl("\\.cram$", b), logical(1))
  if (any(cram) && (is.null(fasta) || !file.exists(fasta)))
    return(sv_view_off("no_inputs", "the alignments are CRAM, which needs the reference FASTA (--fasta)"))
  if (!pileup_have_samtools()) return(sv_view_off("no_samtools", "samtools is not on the PATH"))
  if (!nzchar(Sys.which("awk"))) return(sv_view_off("no_samtools", "awk is not on the PATH"))
  if (!sv_view_supported()) return(sv_view_off("unsupported", "this samtools has no `view --keep-tag` (1.12 or later is needed)"))

  max_svs   = as.integer(one(opts$sv_max_svs, SVVIEW_MAX_SVS))
  max_bytes = as.numeric(one(opts$sv_max_mb, SVVIEW_MAX_MB)) * 1024^2
  cand = ord$order[ord$prio[ord$order] < 9L]
  cand = cand[!is.na(sv$chrom_a[cand]) & !is.na(sv$pos_a[cand])]
  n_candidates = length(cand)
  sel = sv[utils::head(cand, max_svs)]
  if (nrow(sel) == 0) return(sv_view_off("off", "no SVs selected for read views"))
  sides = sv_view_sides(sel)
  frames = sv_view_frames(sel)
  if (!is.null(fasta) && file.exists(paste0(fasta, ".fai"))) {
    fai = fread(paste0(fasta, ".fai"), header = FALSE, select = 1:2, col.names = c("chrom", "len"),
                colClasses = list(character = 1, numeric = 2))
    bad = pileup_check_reference(bams, fai, unique(sides$chrom))
    if (!is.null(bad)) return(sv_view_off("ref_mismatch", bad))
  }

  t0 = Sys.time()
  ids = sel$id
  two_ended = unique(c(sides[side == 2L, id], sides[!is.na(bp2), id]))
  index = list(); blobs = character(0); bytes = 0; n_over = 0L; failures = character(0); n_failed = 0L
  normal_failed = character(0)
  for (ch in split(ids, ceiling(seq_along(ids) / SVVIEW_CHUNK))) {
    sd = sides[id %in% ch]
    res = sv_view_run(sd, bams, fasta)
    if (is.character(res$tumour)) {
      failures = unique(c(failures, pileup_clean_err(res$tumour))); n_failed = n_failed + length(ch)
      for (i in ch) index[[i]] = c(0, rep(NA, length(SVVIEW_INDEX_FIELDS) - 2L), 0)
      next
    }
    per = lapply(res, function(rec) {
      if (is.character(rec)) return(rec)
      cl = sv_view_classify(rec, sd, sel)
      rd = sv_view_reads(cl)
      list(cl = cl, reads = rd, sum = sv_view_summary(rd),
           ind = sv_view_split(seq_len(nrow(rec)), rec$ind, ":", c("off", "v"), c("i", "i")))
    })
    if (is.character(per$normal)) normal_failed = unique(c(normal_failed, pileup_clean_err(per$normal)))
    # A span row is drawn in one frame over the whole event; its counts above came from the breakpoint windows
    sample_json = function(p, i) {
      cl = p$cl[id == i]
      fr = frames[id == i]
      if (nrow(fr) == 0L) return(sv_view_sample_json(cl, p$reads[id == i], p$ind))
      w = sd[id == i][order(start)]
      sv_view_sample_json(sv_view_frame_cl(cl, fr$fstart, fr$fend), p$reads[id == i], p$ind,
                          split_at = if (nrow(w) == 2L) (w$end[1] + w$start[2]) / 2 else NULL)
    }
    for (i in ch) {
      ts = per$tumour$sum[id == i]
      g = function(s, f) if (nrow(s) == 0) 0L else s[[f]]
      has_n = !is.null(per$normal) && !is.character(per$normal)
      ns = if (has_n) per$normal$sum[id == i] else NULL
      sdi = sd[id == i]; fr = frames[id == i]; fetch = NULL
      if (nrow(fr) == 1L) { fetch = sdi[order(start), .(start, end)]; sdi = sv_view_frame_side(sdi, fr$fstart, fr$fend) }
      json = sv_view_serialise(i, sdi, sample_json(per$tumour, i), if (has_n) sample_json(per$normal, i), fetch)
      b = pileup_blob(json)
      fits = bytes + nchar(b) <= max_bytes
      if (fits) { blobs[[i]] = b; bytes = bytes + nchar(b) } else n_over = n_over + 1L
      # An SV with one breakpoint (insertion, single breakend) has no end B
      rb = function(s) if (i %in% two_ended) g(s, "ref_b") else NA
      index[[i]] = c(1, g(ts, "sup"), g(ts, "ref_a"), rb(ts), g(ts, "sup_hp1"), g(ts, "sup_hp2"), g(ts, "sup_hp0"),
                     if (has_n) c(g(ns, "sup"), g(ns, "ref_a"), rb(ns)) else rep(NA, 3), as.integer(fits))
    }
  }
  # Agreement with the caller's own support, among SVs that have one
  sup_caller = suppressWarnings(as.numeric(sel$support))
  ours = vapply(ids, function(i) if (index[[i]][1] == 1) index[[i]][2] else NA_real_, numeric(1))
  cmp = !is.na(sup_caller) & !is.na(ours)
  d = abs(ours - sup_caller)
  list(status = "ok", reason = NULL, index = index, blobs = blobs, bams = bams, fasta = fasta,
       locate_problems = loc$problems,
       meta = list(window = SVVIEW_WINDOW, max_reads = SVVIEW_MAX_READS, has_normal = !is.null(bams$normal),
                   n_framed = sum(names(blobs) %in% frames$id),
                   max_mb = max_bytes / 1024^2, max_svs = max_svs),
       stats = list(n_candidates = n_candidates, n_selected = length(ids), n_ok = length(ids) - n_failed,
                    n_failed = n_failed, failures = failures, normal_failed = normal_failed,
                    n_blobs = length(blobs), n_over_budget = n_over, bytes = bytes,
                    n_compared = sum(cmp),
                    n_disagree = sum(cmp & d > SVVIEW_DISAGREE_ABS & d > SVVIEW_DISAGREE_REL * sup_caller),
                    seconds = as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}

# ---- output ----------------------------------------------------------------------------

# window.SV_VIEW_GENES / SV_VIEW_FUSIONS (always, when there are SVs), and with read evidence window.SV_VIEW_META / SV_VIEW_INDEX plus the inert blob element (see assets/js/sv_view.js for the reader)
sv_view_scripts = function(V) {
  g = V$genes
  genes = if (!is.null(g) && identical(g$status, "ok")) {
    by = vapply(g$by, function(b) sprintf("[%s,%s,%d]", js_vec(b$a), js_vec(b$b), as.integer(b$more)), character(1))
    pairs = function(k, v) if (length(k) > 0) paste0(js_quote(k), ":", v, collapse = ",") else ""
    sprintf("{source:%s,tx:{%s},by:{%s},dropped:%s}", js_quote(if (is.null(g$source) || is.na(g$source)) "" else g$source),
            pairs(names(g$tx), unname(g$tx)), pairs(names(by), by), js_vec(as.character(unlist(g$dropped))))
  } else "null"
  fu = V$fusions
  fus = if (length(fu) > 0) paste0("{", paste0(js_quote(names(fu)), ":", js_quote(unname(fu)), collapse = ","), "}") else "null"
  out = paste0("<script>window.SV_VIEW_GENES = ", genes, ";\nwindow.SV_VIEW_FUSIONS = ", fus, ";")
  R = V$reads
  if (identical(R$status, "ok")) {
    num = function(v) paste(ifelse(is.na(v), "null", format(v, scientific = FALSE, trim = TRUE)), collapse = ",")
    idx = paste0(js_quote(names(R$index)), ":[", vapply(R$index, num, character(1)), "]", collapse = ",")
    meta = sprintf("{v:1,window:%d,maxReads:%d,hasNormal:%s,tol:%d,fields:%s}", R$meta$window, R$meta$max_reads,
                   if (isTRUE(R$meta$has_normal)) "true" else "false", SVVIEW_BP_TOL, js_vec(SVVIEW_INDEX_FIELDS))
    blobs = if (length(R$blobs) > 0)
      paste0(js_quote(names(R$blobs)), ":", js_quote(unname(R$blobs)), collapse = ",") else ""
    out = paste0(out, "\nwindow.SV_VIEW_META = ", meta, ";\nwindow.SV_VIEW_INDEX = {", idx, "};</script>\n",
                 '<script type="application/json" id="', SVVIEW_DATA_ID, '">{', blobs, "}</script>\n")
  } else out = paste0(out, "</script>\n")
  out
}

# Above the table: how to open a view, and why there is no read evidence when it was asked for
sv_view_hint = function(V) {
  R = V$reads
  has_reads = identical(R$status, "ok")
  tagList(
    if (has_reads)
      tags$p(class = "svview-hint", "Click a row to see how that rearrangement joins the genome and the reads at its breakpoints; the ",
             tags$em("reads"), " column counts the reads supporting the junction against those running through it untouched.")
    else tags$p(class = "svview-hint", "Click a row to see how that rearrangement joins the genome."),
    if (!has_reads && !is.null(R$status) && !R$status %in% c("off", "ok"))
      section_notice(paste0("Read evidence for the SVs is not available: ", R$reason, "."), warn = TRUE))
}

# The host assets/js/sv_view.js draws into, directly under the table
sv_view_panel = function() tags$section(id = "sv-view-panel", class = "svview-panel", hidden = NA, `aria-live` = "polite")

sv_view_footnote = function(V) {
  g = V$genes; R = V$reads
  n = function(x) format(x, big.mark = ",")
  gene_note = if (is.null(g) || !identical(g$status, "ok"))
    "No transcript models are bundled for this reference, so the schematics carry no gene track."
  else paste0("Gene models in the schematics are one transcript per gene",
              if (!is.null(g$source) && !is.na(g$source)) paste0(" (", g$source, ")") else "",
              ", matched by position; they need not be the transcript another column's annotation is on.",
              if (isTRUE(g$n_dropped > 0)) sprintf(" %s rows are past the %s kB model budget and are drawn without exons.",
                                                   n(g$n_dropped), n(SVVIEW_GENES_MAX_KB)) else "")
  schematic = tags$p(
    "The schematic is drawn from the caller's coordinates and breakend orientations alone: which side of each",
    "breakpoint is kept and how the kept pieces are joined. It is not to scale between loci, shows one junction per row",
    "(a reciprocal junction, if called, is its own row), and states no reading frame.",
    "Where the caller gives no orientation the pieces are not drawn joined.", gene_note)
  if (!identical(R$status, "ok")) return(table_details(summary = "SV views", schematic))
  s = R$stats; m = R$meta
  table_details(
    summary = "SV views",
    schematic,
    tags$p(
      sprintf("Reads were extracted for %s of %s rows (key findings, Padfoot HIGH_ ratings and gene-list hits first; at most --sv-reads-max-svs = %s; whitelist-rescued rows only when they are a key finding), from %s.",
              n(s$n_ok), n(s$n_candidates), n(m$max_svs),
              paste(vapply(names(R$bams), function(k) paste0(basename(R$bams[[k]]), " (", k, ")"), character(1)),
                    collapse = " and ")),
      sprintf("%s read views are embedded (%s kB)%s.", n(s$n_blobs), n(round(s$bytes / 1024)),
              if (s$n_over_budget > 0) sprintf("; %s more are past the %s MB budget and keep their counts only",
                                               n(s$n_over_budget), format(m$max_mb)) else ""),
      if (length(R$locate_problems) > 0) tags$span(class = "table-footnote__warn",
        paste0("Alignments not used: ", paste(R$locate_problems, collapse = "; "), ".")),
      if (s$n_failed > 0) tags$span(class = "table-footnote__warn",
        sprintf("Extraction failed for %s SVs (%s); they show no read evidence, which is not the same as no supporting reads.",
                n(s$n_failed), paste(s$failures, collapse = "; "))),
      if (length(s$normal_failed) > 0) tags$span(class = "table-footnote__warn",
        sprintf("The normal could not be read for some SVs (%s); those show tumour reads only.",
                paste(s$normal_failed, collapse = "; "))),
      tags$br(),
      sprintf("Each view shows the reads within %d bp of a breakpoint, at most %d per sample; the counts use every read.",
              m$window, m$max_reads),
      sprintf("A deletion, duplication or insertion (and an inversion-type row up to %s) is drawn as one panel across the whole event, with the gene models above the reads and the event marked: the reads are the same ones, drawn at their full length there, so a stretch without reads between two distant breakpoints was not sampled and is not a coverage of zero.",
              fmt_bp(SVVIEW_FRAME_MAX_INV)),
      sprintf("A read supports the junction when one of its alignments ends within %d bp of a breakpoint, on the side the caller's orientation names, with at least %d bp clipped there, and another alignment of the same read (from its SA tag) does the same at the partner breakpoint;",
              SVVIEW_BP_TOL, SVVIEW_MIN_CLIP),
      sprintf("or, for a deletion, duplication or insertion, when the gaps and insertions of %d bp and longer in its alignment over the call add up to the called length (within %d%%).",
              SVVIEW_MIN_INDEL, round(100 * SVVIEW_LEN_TOL)),
      "A reference read is aligned across a breakpoint with no clipped edge in view. No mapping-quality filter is applied, so these counts can differ from the caller's:",
      sprintf("of %s extracted SVs with a caller support count, %s differ by more than %d reads and %d%%.",
              n(s$n_compared), n(s$n_disagree), SVVIEW_DISAGREE_ABS, round(100 * SVVIEW_DISAGREE_REL)),
      tags$br(),
      "The views embed read-level data from this patient: per alignment its extent in the window (in the whole panel, for a row drawn as one), strand, mapping quality,",
      "haplotype, clipping and large insertions or deletions. No sequence, read names or base qualities are embedded. Render with ",
      tags$code("--pileup none"), " to leave them out."
    )
  )
}
