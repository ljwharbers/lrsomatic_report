# Read views: window-clipped pileups of the tumour (and normal) alignments around selected small variants, extracted with samtools at render time and drawn in the browser by assets/js/pileup.js. Only what the drawing needs is embedded (see pileup_serialise()): no read names, base qualities, methylation tags or phase sets. Called from the setup chunk like build_hmf(), not a section module, because it selects on variant_table and the key findings, which exist only after the section loop

PILEUP_WINDOW        = 50L    # bp shown either side of the site
PILEUP_MAX_READS     = 150L   # reads listed per sample per variant
PILEUP_MAX_VARIANTS  = 1000L  # variants extracted (bounds render time)
PILEUP_MAX_MB        = 2      # base64 bytes of read views embedded (bounds HTML size)
PILEUP_CHUNK         = 50L    # windows per samtools call
PILEUP_INDEL_SLOP    = 5L     # bp an indel may sit from its called anchor and still count as the alt
PILEUP_INDEL_LEN_TOL = 0.2    # relative length tolerance for the same (exact below 5 bp)
PILEUP_MAX_DEPTH     = 2000L  # mpileup -d
PILEUP_MAX_DEL_WIDEN = 200L   # a deletion widens its window by its own length, up to this
PILEUP_INS_MAX_SEQ   = 30L    # longer insertions are embedded as their length only
PILEUP_VAF_DISAGREE  = 0.25   # |alt-like fraction - caller VAF| counted as a disagreement
PILEUP_MAX_GENE_LANES = 3L    # transcript models drawn under one view
# Base modifications drawn from `mpileup --output-mods`: the codes kept, their ChEBI numbers (a tag may name a modification either way), and the base each modifies
PILEUP_MOD_CODES     = c("5mC" = "m", "5hmC" = "h", "6mA" = "a")
PILEUP_MOD_CHEBI     = c("27551" = "m", "76792" = "h", "28871" = "a")
PILEUP_MOD_FAMILY    = c(m = "C", h = "C", a = "A")
PILEUP_DATA_ID       = "pileup-data"
PILEUP_MODES         = c("none", "key", "slim")
PILEUP_INDEX_FIELDS  = c("status", "t_dp", "t_ref", "t_alt", "t_alt_fwd", "t_alt_rev",
                         "t_alt_hp1", "t_alt_hp2", "t_alt_hp0", "n_dp", "n_alt", "rep", "blob")

# ---- inputs -------------------------------------------------------------------

# Index beside an alignment file, or NA
pileup_index_of = function(path) {
  cand = c(paste0(path, c(".bai", ".csi", ".crai")),
           sub("\\.bam$", ".bai", path), sub("\\.cram$", ".crai", path))
  cand = setdiff(cand, path)
  hit = cand[file.exists(cand)]
  if (length(hit) > 0) hit[1] else NA_character_
}

# Tumour / normal alignments: explicit paths win, else <sample_id>_{tumor,normal}.{cram,bam} anywhere under sample_dir (the pipeline publishes and stages them under bamfiles/)
pileup_locate = function(sample_dir, sample_id, tumour = NULL, normal = NULL) {
  found = character(0)
  if ((is.null(tumour) || is.null(normal)) && !is.null(sample_dir) && dir.exists(sample_dir)) {
    found = list.files(sample_dir, pattern = "_(tumor|tumour|normal)\\.(bam|cram)$",
                       recursive = TRUE, full.names = TRUE)
  }
  pick_side = function(side_re) {
    f = found[grepl(paste0("_(", side_re, ")\\.(bam|cram)$"), basename(found))]
    if (length(f) == 0) return(NULL)
    exact = f[sub("_[a-z]+\\.(bam|cram)$", "", basename(f)) == sample_id]
    if (length(exact) > 0) f = exact else if (length(f) > 1) return(NULL)   # several other samples' files: no guess
    # bamfiles/ first, then CRAM before BAM (the pipeline's default format)
    f = f[order(basename(dirname(f)) != "bamfiles", !grepl("\\.cram$", f), f)]
    f[1]
  }
  out = list(tumour = if (!is.null(tumour)) tumour else pick_side("tumor|tumour"),
             normal = if (!is.null(normal)) normal else pick_side("normal"))
  out$problems = character(0)
  for (side in c("tumour", "normal")) {
    p = out[[side]]
    if (is.null(p)) next
    why = if (!file.exists(p)) "not found" else if (is.na(pileup_index_of(p))) "has no index beside it" else NULL
    if (!is.null(why)) {
      out$problems = c(out$problems, sprintf("%s alignment %s %s", side, p, why))
      out[side] = list(NULL)
    }
  }
  out
}

pileup_have_samtools = function() nzchar(Sys.which("samtools"))

# Contig lengths of an alignment header
pileup_bam_contigs = function(bam) {
  hdr = suppressWarnings(system2("samtools", c("view", "-H", shQuote(bam)), stdout = TRUE, stderr = FALSE))
  sq = hdr[startsWith(hdr, "@SQ")]
  if (length(sq) == 0) return(NULL)
  data.table(chrom = sub(".*\tSN:([^\t]+).*", "\\1", sq),
             len   = suppressWarnings(as.numeric(sub(".*\tLN:([0-9]+).*", "\\1", sq))))
}

# The FASTA must be the assembly the reads were aligned to: on BAM input a wrong one decodes fine and paints false mismatches. Returns NULL when every contig in use agrees, else the reason
pileup_check_reference = function(bams, fai, contigs) {
  for (nm in names(bams)) {
    sq = pileup_bam_contigs(bams[[nm]])
    if (is.null(sq)) return(sprintf("the %s alignment header could not be read", nm))
    m = merge(sq[chrom %in% contigs], fai, by = "chrom", suffixes = c("_aln", "_fa"))
    if (nrow(m) == 0) return(sprintf("the %s alignment and the FASTA share none of the variants' contigs", nm))
    bad = m[len_aln != len_fa]
    if (nrow(bad) > 0)
      return(sprintf("the FASTA is not the %s alignment's reference (%s is %s bp in the alignment, %s bp in the FASTA)",
                     nm, bad$chrom[1], format(bad$len_aln[1], big.mark = ","), format(bad$len_fa[1], big.mark = ",")))
  }
  NULL
}

# ---- sites --------------------------------------------------------------------

# One row per distinct variant: where it sits, its class, and the window to extract. `space` is the table's coord_space; variant_key() already reconciles the two indel notations into trimmed alleles at anchor + 1
pileup_sites = function(vt, space = "vep", window = PILEUP_WINDOW) {
  d = unique(as.data.table(vt)[, .(chrom = as.character(chrom), pos = as.integer(pos),
                                   ref = as.character(ref), alt = as.character(alt))])
  d = d[!is.na(chrom) & !is.na(pos) & !is.na(ref) & !is.na(alt)]
  if (nrow(d) == 0) return(d)
  d[, key := snv_row_key(chrom, pos, ref, alt)]
  vk = tstrsplit(variant_key(d$chrom, d$pos, d$ref, d$alt, space = space), "|", fixed = TRUE)
  d[, kpos := as.integer(vk[[2]])]
  d[, kref := ifelse(vk[[3]] == "-", "", vk[[3]])]
  d[, kalt := ifelse(vk[[4]] == "-", "", vk[[4]])]
  nr = nchar(d$kref); na = nchar(d$kalt)
  # 1 SNV, 2 MNV, 3 deletion, 4 insertion, 5 complex
  d[, type := fifelse(nr == 1L & na == 1L, 1L,
              fifelse(nr == na, 2L,
              fifelse(na == 0L, 3L,
              fifelse(nr == 0L, 4L, 5L))))]
  # How alt reads are recognised: complex alleles by their net length change
  d[, mode := fifelse(type <= 2L, "sub", fifelse(type == 3L, "del", fifelse(type == 4L, "ins",
              fifelse(na < nr, "del", fifelse(na > nr, "ins", "sub")))))]
  d[, elen := fifelse(mode == "sub", nr, abs(na - nr))]       # bases substituted / net bases gained or lost
  d[, site := fifelse(type <= 2L, kpos, kpos - 1L)]           # first changed base, or the indel's anchor base
  d[, span := fifelse(type == 4L, 0L, nr)]                    # reference bases the event covers
  d[, win_start := pmax(1L, site - as.integer(window))]
  # The window runs `window` bp past the last reference base the event touches
  d[, win_end   := site + as.integer(window) +
                   pmin(fifelse(type <= 2L, span - 1L, span), PILEUP_MAX_DEL_WIDEN)]
  d[]
}

# Sites in extraction order, with which ones get a read view. Priority: key findings by tier, ClinVar pathogenic, HIGH, MODERATE in a gene-list gene, other MODERATE, the rest
pileup_select = function(vt_slim, findings, all_panels, mode = "slim", max_variants = PILEUP_MAX_VARIANTS) {
  vt = as.data.table(vt_slim)
  if (nrow(vt) == 0) return(NULL)
  key = snv_row_key(vt$chrom, vt$pos, vt$ref, vt$alt)
  tier_of = integer(0)
  if (!is.null(findings) && nrow(findings) > 0 && all(c("type", "tier", "source_id") %in% names(findings))) {
    f = findings[type == "small variant" & !is.na(source_id)]
    if (nrow(f) > 0) {
      ids = strsplit(f$source_id, ",", fixed = TRUE)
      tier_of = tapply(rep(f$tier, lengths(ids)), trimws(unlist(ids)), min)
    }
  }
  genes  = panel_snv_genes(all_panels)
  impact = if ("impact" %in% names(vt)) vt$impact else rep(NA_character_, nrow(vt))
  in_panel = "symbol" %in% names(vt) & toupper(vt$symbol) %in% genes
  prio = rep(8L, nrow(vt))
  prio[impact %in% "MODERATE"] = 7L
  prio[impact %in% "MODERATE" & in_panel] = 6L
  prio[impact %in% "HIGH"] = 5L
  if ("clinvar" %in% names(vt)) prio[clinvar_is_pathogenic(vt$clinvar)] = 4L
  kt = unname(tier_of[key])
  prio[!is.na(kt)] = pmin(3L, as.integer(kt[!is.na(kt)]))
  vaf = if ("vaf" %in% names(vt)) vt$vaf else rep(NA_real_, nrow(vt))
  # data.table(key = ) is its sort-key argument, so the column is named afterwards
  sel = data.table(k = key, prio = prio, vaf = vaf)[, .(prio = min(prio), vaf = vaf[1]), by = "k"]
  setnames(sel, "k", "key")
  setorderv(sel, c("prio", "vaf", "key"), c(1L, -1L, 1L), na.last = TRUE)
  sel[, want_blob := if (identical(mode, "key")) prio <= 3L else TRUE]
  sel[, n_selected := .N]
  head(sel, max_variants)
}

# ---- samtools -----------------------------------------------------------------

MPILEUP_COLS = c("chrom", "pos", "ref", "depth", "bases", "quals", "mq", "qname", "flag", "rpos", "hp")

# One `samtools view | samtools mpileup` per alignment over all windows of a chunk, the alignments in parallel. view -M -L seeks through the index; mpileup -l on the indexed file itself would scan the whole genome. /bin/sh has no pipefail, so each stage's exit status is written to its own file. Returns per sample the mpileup table, or a string saying why it failed
pileup_run = function(sites, bams, fasta, tmp = tempfile("pileup_")) {
  dir.create(tmp, showWarnings = FALSE, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  bed = file.path(tmp, "win.bed")
  w = unique(sites[, .(chrom, start = win_start - 1L, end = win_end)])
  setorder(w, chrom, start)
  fwrite(w, bed, sep = "\t", col.names = FALSE, scipen = 50)
  q = shQuote
  lines = c(
    # htslib must never go looking for a reference on the network (CRAM without one embedded)
    sprintf(': "${REF_PATH:=%s}"; : "${REF_CACHE:=%s}"; export REF_PATH REF_CACHE',
            file.path(tmp, "hts-ref/%2s/%2s/%s"), file.path(tmp, "hts-ref/%2s/%2s/%s")))
  for (nm in names(bams)) {
    f = function(x) q(file.path(tmp, paste0(nm, ".", x)))
    lines = c(lines, sprintf(
      "( ( samtools view -u -M -L %s %s %s 2> %s; echo $? > %s ) | samtools mpileup -f %s -l %s -B -Q0 -q0 -d %d --no-output-ends --no-output-del --no-output-del --output-QNAME --output-MQ --output-extra FLAG,POS,HP - > %s 2> %s; echo $? > %s ) &",
      q(bed), if (grepl("\\.cram$", bams[[nm]])) paste("-T", q(fasta)) else "", q(bams[[nm]]),
      f("view.err"), f("view.rc"), q(fasta), q(bed), PILEUP_MAX_DEPTH, f("out"), f("mp.err"), f("mp.rc")))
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
      e = if (file.exists(p)) readLines(p, warn = FALSE) else character(0)
      e = e[!grepl("^\\[mpileup\\] [0-9]+ samples in", e)]
      paste(utils::head(e, 2), collapse = " | ")
    }
    v = rc("view.rc"); m = rc("mp.rc")
    if (!identical(v, 0L)) { out[[nm]] = paste0("samtools view failed (", v, "): ", err("view.err")); next }
    if (!identical(m, 0L)) { out[[nm]] = paste0("samtools mpileup failed (", m, "): ", err("mp.err")); next }
    p = file.path(tmp, paste0(nm, ".out"))
    out[[nm]] = if (file.size(p) == 0) {
      setnames(as.data.table(rep(list(character(0)), length(MPILEUP_COLS))), MPILEUP_COLS)
    } else {
      fread(p, sep = "\t", quote = "", header = FALSE, colClasses = "character",
            col.names = MPILEUP_COLS, fill = TRUE, showProgress = FALSE)
    }
  }
  out
}

# Reference bases of every window in one faidx call, in `sites` order
pileup_ref = function(sites, fasta, tmp = tempfile("pileup_ref_")) {
  writeLines(sprintf("%s:%d-%d", sites$chrom, sites$win_start, sites$win_end), tmp)
  on.exit(unlink(tmp), add = TRUE)
  out = suppressWarnings(system2("samtools", c("faidx", "-n", "1000000", shQuote(fasta), "-r", shQuote(tmp)),
                                 stdout = TRUE, stderr = FALSE))
  hdr = which(startsWith(out, ">"))
  if (length(hdr) != nrow(sites)) stop("samtools faidx returned ", length(hdr), " of ", nrow(sites), " windows")
  ends = c(hdr[-1] - 1L, length(out))
  toupper(vapply(seq_along(hdr), function(i)
    if (ends[i] > hdr[i]) paste(out[(hdr[i] + 1L):ends[i]], collapse = "") else "", character(1)))
}

# ---- mpileup text -> reads -----------------------------------------------------

# mpileup rows to one row per read per position, plus the insertions and the base-modification calls. Per position the base string holds one character per read ('.'/',' reference, a letter for a mismatch, '*' inside a deletion), an insertion written as +<n><n letters> after its read's character. The n letters are counted, not matched: in ",+2ttt," the third t is the next read's base. Reads are keyed QNAME|FLAG|POS because a supplementary alignment shares its primary's name.
# With --output-mods --no-output-ins-mods a read's character may carry one [...] group of calls, before any insertion: ".[+h3+m252]", ",[-a254]", "C[+m77]", ".[+m100]+2CC", ".[+(21839)199]" (a ChEBI number), "C[+m+h]" (no ML). The groups are masked before the depth check, then parsed on their own (in a tryCatch: a malformed call costs the calls, never the bases) into mods = one row per read, position and code with its raw ML (0-255). Only PILEUP_MOD_CODES with an ML become rows; the rest are counted: mods_other per unknown code (with or without ML), mods_noprob known codes without ML, mods_bad groups that are not wholly tokens or have no read before them. On a parse error mods is NULL and mods_error says why
pileup_parse_mpileup = function(dt) {
  no_mods = list(mods = data.table(chrom = character(), pos = integer(), rk = character(), code = character(), ml = integer()),
                 mods_other = setNames(integer(0), character(0)), mods_noprob = 0L, mods_bad = 0L, mods_error = NULL)
  empty = c(list(bases = data.table(chrom = character(), pos = integer(), rk = character(), b = character(),
                                    mq = integer(), flag = integer(), rpos = integer(), hp = integer()),
                 ins   = data.table(chrom = character(), pos = integer(), rk = character(), seq = character())),
            no_mods)
  if (is.null(dt) || nrow(dt) == 0) return(empty)
  dt = copy(dt)[, `:=`(pos = as.integer(pos), depth = as.integer(depth))][!is.na(depth) & depth > 0L]
  n = nrow(dt)
  if (n == 0) return(empty)
  s = dt$bases
  nch = nchar(s)
  off = c(0L, cumsum(nch)[-n])
  chars = unlist(strsplit(s, "", fixed = TRUE), use.names = FALSE)
  line  = rep.int(seq_len(n), nch)
  keep  = rep(TRUE, length(chars))

  # Modification groups: inbr marks every character of a [...] span. Without a '[' anywhere (no --output-mods) none of this runs
  inbr = NULL
  if (any(grepl("[", s, fixed = TRUE))) {
    bm  = gregexpr("\\[[^]]*\\]", s)
    bst = unlist(bm, use.names = FALSE)
    bln = unlist(lapply(bm, attr, "match.length"), use.names = FALSE)
    bli = rep.int(seq_len(n), lengths(bm))
    has = bst > 0L
    bst = bst[has]; bln = bln[has]; bli = bli[has]
    bg  = off[bli] + bst                                # global index of the '['
    inbr = rep(FALSE, length(chars))
    inbr[rep.int(bg, bln) + sequence(bln) - 1L] = TRUE
  }

  m = gregexpr("[+-][0-9]+", s)
  st = unlist(m, use.names = FALSE)
  ln = unlist(lapply(m, attr, "match.length"), use.names = FALSE)
  li = rep.int(seq_len(n), lengths(m))
  has = st > 0L
  # Inside a modification group a sign is followed by a code, never a digit, so this only guards against a malformed one
  if (!is.null(inbr)) has[has] = !inbr[off[li[has]] + st[has]]
  st = st[has]; ln = ln[has]; li = li[has]
  ins_seq = character(0); ins_g = integer(0)
  if (length(st) > 0) {
    cnt = as.integer(substring(s[li], st + 1L, st + ln - 1L))
    g   = off[li] + st                                  # global index of the sign character
    tot = ln + cnt
    keep[rep.int(g, tot) + sequence(tot) - 1L] = FALSE
    plus = substring(s[li], st, st) == "+"
    ins_seq = toupper(substring(s[li], st + ln, st + ln + cnt - 1L))[plus]
    ins_g   = g[plus]
  }
  if (!is.null(inbr)) keep[inbr] = FALSE
  # A bracket left over is an unbalanced group: its characters would be read as bases
  if (!identical(as.integer(tabulate(line[keep], n)), dt$depth) ||
      (!is.null(inbr) && any(chars[keep] %in% c("[", "]"))))
    stop("mpileup base strings do not match their depth column")

  split_col = function(x, what) {
    v = strsplit(x, ",", fixed = TRUE)
    if (!identical(lengths(v), dt$depth)) stop("mpileup ", what, " column does not match the depth column")
    unlist(v, use.names = FALSE)
  }
  qn = split_col(dt$qname, "QNAME")
  fl = suppressWarnings(as.integer(split_col(dt$flag, "FLAG")))
  rp = suppressWarnings(as.integer(split_col(dt$rpos, "POS")))
  hp = suppressWarnings(as.integer(split_col(dt$hp, "HP")))
  hp[is.na(hp) | !hp %in% 1:2] = 0L
  if (!identical(nchar(dt$mq), dt$depth)) stop("mpileup MAPQ column does not match the depth column")
  mq = utf8ToInt(paste(dt$mq, collapse = "")) - 33L

  bases = data.table(chrom = rep.int(dt$chrom, dt$depth), pos = rep.int(dt$pos, dt$depth),
                     rk = paste(qn, fl, rp, sep = "|"), b = chars[keep],
                     mq = mq, flag = fl, rpos = rp, hp = hp)
  ins = empty$ins
  if (length(ins_g) > 0) {
    # The read an insertion belongs to is the kept character just before its '+'
    row = cumsum(keep)[ins_g - 1L]
    ins = data.table(chrom = bases$chrom[row], pos = bases$pos[row], rk = bases$rk[row], seq = ins_seq)
  }
  mods = no_mods
  if (!is.null(inbr) && length(bg) > 0) {
    mods = tryCatch(
      pileup_parse_mods(contents = substring(s[bli], bst + 1L, bst + bln - 2L),
                        # The read a group belongs to is the kept character just before its '[', on the same row
                        owner = ifelse(bst > 1L & keep[pmax(bg - 1L, 1L)], cumsum(keep)[pmax(bg - 1L, 1L)], NA_integer_),
                        bases = bases),
      error = function(e) list(mods = NULL, mods_other = setNames(integer(0), character(0)),
                               mods_noprob = NA_integer_, mods_bad = NA_integer_, mods_error = conditionMessage(e)))
  }
  c(list(bases = bases, ins = ins), mods)
}

# The calls of the modification groups of one parse: `contents` the text between the brackets, `owner` the row of `bases` each group belongs to (NA = none). Tokens are [+-]<letter or (ChEBI number)>[ML]; the sign (strand of the MM tag) is dropped, so T-a and A+a are both 6mA. A group is counted bad, and contributes nothing, unless its tokens cover all of it, each ML is 0-255 and it has an owner
pileup_parse_mods = function(contents, owner, bases) {
  tm  = gregexpr("[+-]([A-Za-z]|\\([0-9]+\\))[0-9]*", contents)
  tst = unlist(tm, use.names = FALSE)
  tln = unlist(lapply(tm, attr, "match.length"), use.names = FALSE)
  tbi = rep.int(seq_along(contents), lengths(tm))
  has = tst > 0L
  tst = tst[has]; tln = tln[has]; tbi = tbi[has]
  covered = integer(length(contents))
  if (length(tbi) > 0) {
    cv = rowsum(tln, tbi)
    covered[as.integer(rownames(cv))] = as.integer(cv[, 1])
  }
  tok  = substring(substring(contents[tbi], tst, tst + tln - 1L), 2L)   # sign dropped
  num  = sub("^([A-Za-z]|\\([0-9]+\\))", "", tok)
  code = substring(tok, 1L, nchar(tok) - nchar(num))
  chebi = startsWith(code, "(")
  code[chebi] = substring(code[chebi], 2L, nchar(code[chebi]) - 1L)
  named = unname(PILEUP_MOD_CHEBI[code[chebi]])
  code[chebi] = ifelse(is.na(named), code[chebi], named)
  ml = suppressWarnings(as.integer(num))
  badtok = nzchar(num) & (is.na(ml) | ml > 255L)

  bad = is.na(owner) | !nzchar(contents) | covered != nchar(contents)
  bad[unique(tbi[badtok])] = TRUE
  ok = !bad[tbi]
  known = code %in% PILEUP_MOD_CODES
  other = code[ok & !known]
  call = ok & known & nzchar(num)
  row = owner[tbi[call]]
  list(mods = data.table(chrom = bases$chrom[row], pos = bases$pos[row], rk = bases$rk[row],
                         code = code[call], ml = ml[call]),
       mods_other = if (length(other) > 0) c(table(other)) else setNames(integer(0), character(0)),
       mods_noprob = sum(ok & known & !nzchar(num)),
       mods_bad = sum(bad),
       mods_error = NULL)
}

# Raw ML (0-255) to a confidence step 0-9; q >= 5 exactly when ML >= 128, i.e. P(modified) >= 0.5
pileup_mod_q = function(ml) (as.integer(ml) * 10L) %/% 256L

# Homopolymer run length at 1-based offset `o` of `ref` (0 when outside)
pileup_homopolymer = function(ref, o) {
  vapply(seq_along(ref), function(i) {
    ch = strsplit(ref[i], "", fixed = TRUE)[[1]]
    if (is.na(o[i]) || o[i] < 1L || o[i] > length(ch)) return(0L)
    r = rle(ch); e = cumsum(r$lengths)
    as.integer(r$lengths[which(e >= o[i])[1]])
  }, integer(1))
}

# Reads of one sample over the sites of a chunk: per read its extent, flags and allele class, and the differences from the reference inside the window. `sites` needs sid, chrom, site, mode, elen, kalt, win_start, win_end, slop
pileup_reads = function(parsed, sites) {
  b = parsed$bases
  none = list(reads = data.table(sid = integer(), rk = character(), st = integer(), en = integer(),
                                 f = integer(), mq = integer(), hp = integer(), a = integer(), rev = logical()),
              ops = data.table(sid = integer(), rk = character(), off = integer(), val = character()))
  if (nrow(b) == 0) return(none)
  b[, pos2 := pos]
  bj = b[sites[, .(sid, chrom, win_start, win_end)], on = .(chrom, pos2 >= win_start, pos2 <= win_end),
         nomatch = NULL, .(sid, rk, pos, b, mq, flag, rpos, hp)]
  if (nrow(bj) == 0) return(none)
  setkey(bj, sid, rk, pos)
  S = sites[, .(sid, site, mode, elen, kalt, win_start, win_end, slop)]
  setkey(S, sid)

  reads = bj[, .(p1 = pos[1], p2 = pos[.N], flag = flag[1], mq = mq[1], hp = hp[1], rpos = rpos[1]), by = .(sid, rk)]
  reads = S[reads, on = "sid"]
  reads[, `:=`(st = p1 - win_start, en = p2 - win_start, rev = bitwAnd(flag, 16L) > 0L)]
  reads[, f := as.integer(rev) + 2L * (bitwAnd(flag, 2048L) > 0L) +
               4L * (!is.na(rpos) & rpos < win_start & st == 0L) + 8L * (p2 == win_end)]

  # Differences from the reference: mismatches, deletion runs, insertions
  mm = bj[!b %in% c(".", ",", "*", "#", ">", "<"), .(sid, rk, pos, val = toupper(b))]
  dl = bj[b %in% c("*", "#", ">", "<")]
  dels = if (nrow(dl) > 0) {
    dl[, run := cumsum(c(TRUE, !(sid[-1] == sid[-.N] & rk[-1] == rk[-.N] & pos[-1] == pos[-.N] + 1L)))]
    dl[, .(pos = pos[1], len = .N), by = .(sid, rk, run)][, run := NULL]
  } else data.table(sid = integer(), rk = character(), pos = integer(), len = integer())
  ins = parsed$ins
  insj = if (nrow(ins) > 0) {
    ins[, pos2 := pos]
    ins[sites[, .(sid, chrom, win_start, win_end)], on = .(chrom, pos2 >= win_start, pos2 <= win_end),
        nomatch = NULL, .(sid, rk, pos, seq)]
  } else data.table(sid = integer(), rk = character(), pos = integer(), seq = character())

  # Allele class per read: 0 does not cover the site, 1 reference, 2 alt-like, 3 other
  reads[, a := 0L]
  cls = function(d) { reads[d, on = .(sid, rk), a := i.a]; invisible() }
  # Substitutions: the bases over the site, reference dots filled in, against the alt
  sub = S[mode == "sub"]
  if (nrow(sub) > 0) {
    x = bj[sub, on = "sid", nomatch = NULL][pos >= site & pos < site + elen]
    if (nrow(x) > 0) {
      x[, isref := b %in% c(".", ",")]
      x[, ok := isref | toupper(b) == substring(kalt, pos - site + 1L, pos - site + 1L)]
      # A reference base that equals the alt at that position cannot tell them apart, so it supports both
      x[, altpos := !isref & ok]
      y = x[, .(n = .N, allref = all(isref), allok = all(ok), anyalt = any(altpos)), by = .(sid, rk, elen)]
      y[, a := fifelse(n < elen, 0L, fifelse(allref, 1L, fifelse(allok & anyalt, 2L, 3L)))]
      cls(y)
    }
  }
  # Indels: a read covers the site when it has a base (or a deletion) at the anchor
  ind = S[mode != "sub"]
  if (nrow(ind) > 0) {
    cov = bj[ind, on = "sid", nomatch = NULL][pos == site, .(sid, rk)]
    if (nrow(cov) > 0) {
      tol = function(len) floor(PILEUP_INDEL_LEN_TOL * len)   # exact below 5 bp
      d = dels[ind, on = "sid", nomatch = NULL]
      i = insj[ind, on = "sid", nomatch = NULL]
      d[, near := pos + len - 1L >= site + 1L - slop & pos <= site + slop + fifelse(mode == "del", elen, 0L)]
      i[, near := pos >= site - slop & pos <= site + slop]
      d[, hit := mode == "del" & near & pos >= site + 1L - slop & pos <= site + 1L + slop & abs(len - elen) <= tol(elen)]
      i[, hit := mode == "ins" & near & abs(nchar(seq) - elen) <= tol(elen)]
      ev = rbind(d[near == TRUE, .(sid, rk, hit)], i[near == TRUE, .(sid, rk, hit)])
      ev = ev[, .(hit = any(hit)), by = .(sid, rk)]
      cov[, a := 1L]
      cov[ev, on = .(sid, rk), a := fifelse(i.hit, 2L, 3L)]
      cls(cov)
    }
  }

  ins_val = insj[, .(sid, rk, pos, val = paste0('"+', fifelse(nchar(seq) > PILEUP_INS_MAX_SEQ,
                                                              as.character(nchar(seq)), seq), '"'))]
  ops = rbind(mm[, .(sid, rk, pos, val = paste0('"', val, '"'))],
              dels[, .(sid, rk, pos, val = as.character(-len))], ins_val)
  ops = S[, .(sid, win_start)][ops, on = "sid"][, .(sid, rk, off = pos - win_start, val)]
  setorder(ops, sid, rk, off)
  list(reads = reads[, .(sid, rk, st, en, f, mq, hp, a, rev)], ops = ops)
}

# Evidence counts per site over every read that covers it (before any downsampling)
pileup_summary = function(reads) {
  reads[a > 0L, .(dp = .N, ref = sum(a == 1L), alt = sum(a == 2L),
                  alt_fwd = sum(a == 2L & !rev), alt_rev = sum(a == 2L & rev),
                  alt_hp1 = sum(a == 2L & hp == 1L), alt_hp2 = sum(a == 2L & hp == 2L),
                  alt_hp0 = sum(a == 2L & hp == 0L)), by = sid]
}

# At most `max_reads` per site: reads covering the site first, then by read key, which is allele-blind and reproducible. Adds n (reads in the window) and m (reads kept)
pileup_downsample = function(reads, max_reads = PILEUP_MAX_READS) {
  reads[, off_site := a == 0L]
  setorder(reads, sid, off_site, rk)
  reads[, `:=`(n = .N, i = seq_len(.N)), by = sid]
  out = reads[i <= max_reads]
  out[, m := .N, by = sid]
  out[, c("off_site", "i") := NULL]
  out[]
}

# JSON of one sample per site: {"n":..,"m":..,"r":[[st,en,f,mq,hp,a,[off,val,...]],...]}. Read keys stop here
pileup_sample_json = function(reads, ops, sids) {
  out = setNames(rep('{"n":0,"m":0,"r":[]}', length(sids)), as.character(sids))
  if (nrow(reads) == 0) return(out)
  o = ops[, .(ops = paste(off, val, sep = ",", collapse = ",")), by = .(sid, rk)]
  r = o[reads, on = .(sid, rk)]
  r[is.na(ops), ops := ""]
  setorder(r, sid, hp, -a, st)
  r[, js := sprintf("[%d,%d,%d,%d,%d,%d,[%s]]", st, en, f, mq, hp, a, ops)]
  j = r[, .(js = sprintf('{"n":%d,"m":%d,"r":[%s]}', n[1], m[1], paste(js, collapse = ","))), by = sid]
  out[as.character(j$sid)] = j$js
  out
}

# One variant's blob, as embedded: base64 of the zlib-compressed JSON. memCompress(type = "gzip") writes a zlib stream, so the browser inflates it with DecompressionStream("deflate")
pileup_blob = function(json) {
  base64enc::base64encode(memCompress(charToRaw(json), type = "gzip"))
}

pileup_serialise = function(site, ref, tumour_json, normal_json = NULL) {
  sprintf('{"v":1,"k":%s,"c":%s,"s":%d,"r":%s,"site":[%d,%d,%s,%d],"t":%s,"n":%s}',
          js_quote(site$key), js_quote(site$chrom), site$win_start, js_quote(ref),
          site$site - site$win_start, site$type, js_quote(site$kalt),
          if (site$type == 4L) nchar(site$kalt) else site$span,
          tumour_json, if (is.null(normal_json)) "null" else normal_json)
}

# ---- driver -------------------------------------------------------------------

# ---- gene models ----------------------------------------------------------------

# One transcript per gene for this reference (assets/references/<ref>/transcripts.tsv.gz, built by assets/references/build_transcripts.R; 1-based inclusive). NULL when the asset is missing or unreadable: the views are then drawn without a gene track
pileup_load_transcripts = function(repo_dir, reference) {
  if (is.null(repo_dir) || is.null(reference)) return(NULL)
  f = file.path(repo_dir, "assets", "references", reference, "transcripts.tsv.gz")
  if (!file.exists(f)) return(NULL)
  tryCatch({
    con = gzfile(f, "rt"); on.exit(close(con))
    lines = readLines(con, warn = FALSE)
    head = lines[startsWith(lines, "#")]
    tx = fread(text = lines[!startsWith(lines, "#")], sep = "\t", header = TRUE, quote = "",
               na.strings = "",
               colClasses = list(character = c("gene", "transcript", "chrom", "strand",
                                               "exon_starts", "exon_ends", "choice"),
                                 integer = c("tx_start", "tx_end", "cds_start", "cds_end")))
    declared = sub("^# reference:\\s*", "", grep("^# reference:", head, value = TRUE))
    if (length(declared) > 0 && !identical(declared[1], reference))
      stop("transcript models declare reference ", declared[1])
    setattr(tx, "source", sub("^# source:\\s*", "", grep("^# source:", head, value = TRUE)[1]))
    tx
  }, error = function(e) { message("Read views: gene models not loaded: ", conditionMessage(e)); NULL })
}

# Which transcript models each view shows: those overlapping its window, the variant's own gene(s) first, then coding before non-coding, then the longer; at most PILEUP_MAX_GENE_LANES. Matched by position, so an unannotated or intergenic variant still gets whatever lies there. `symbols` is a list of character vectors parallel to the rows of `sites`. Returns list(by = key -> transcript ids, tx = the models used), or NULL
pileup_gene_models = function(sites, tx, symbols = NULL) {
  if (is.null(tx) || nrow(tx) == 0 || is.null(sites) || nrow(sites) == 0) return(NULL)
  q = data.table(chrom = sites$chrom, start = as.integer(sites$win_start),
                 end = as.integer(sites$win_end), row = seq_len(nrow(sites)))
  m = tx[, .(chrom, start = tx_start, end = tx_end, transcript, gene,
             coding = !is.na(cds_start), len = tx_end - tx_start)]
  setkey(m, chrom, start, end)
  ov = foverlaps(q, m, by.x = c("chrom", "start", "end"), nomatch = NULL)
  if (nrow(ov) == 0) return(NULL)
  mine = if (is.null(symbols)) rep(FALSE, nrow(ov))
         else unlist(Map(function(g, r) g %in% symbols[[r]], ov$gene, ov$row), use.names = FALSE)
  ov[, own := mine]
  setorder(ov, row, -own, -coding, -len, transcript)
  ov = ov[, head(.SD, PILEUP_MAX_GENE_LANES), by = row]
  by = split(ov$transcript, sites$key[ov$row])
  list(by = by, tx = tx[transcript %in% ov$transcript], source = attr(tx, "source"))
}

# One model as a JS array: [gene, strand (1 / -1), tx_start, tx_end, cds_start, cds_end, [exon starts], [exon ends], how the transcript was chosen]
pileup_gene_json = function(tx) {
  nul = function(v) ifelse(is.na(v), "null", format(v, scientific = FALSE, trim = TRUE))
  out = sprintf("[%s,%d,%s,%s,%s,%s,[%s],[%s],%s]",
                js_quote(tx$gene), ifelse(tx$strand == "-", -1L, 1L),
                nul(tx$tx_start), nul(tx$tx_end), nul(tx$cds_start), nul(tx$cds_end),
                tx$exon_starts, tx$exon_ends, js_quote(tx$choice))
  names(out) = tx$transcript
  out
}

pileup_off = function(status, reason = NULL, ...) {
  if (!is.null(reason) && status != "off") message("Read views off: ", reason)
  c(list(status = status, reason = reason, index = list(), blobs = character(0)), list(...))
}

# opts: list(mode, fasta, tumour, normal, window, max_reads, max_variants, max_mb) from bin/render_report.R, or NULL. Never stops the render: whatever goes wrong comes back as a status and a reason for the notice
build_pileups = function(variant_table, all_panels, findings, opts, ctx) {
  tryCatch(build_pileups_(variant_table, all_panels, findings, opts, ctx),
           error = function(e) pileup_off("error", paste0("read extraction failed: ", conditionMessage(e))))
}

build_pileups_ = function(variant_table, all_panels, findings, opts, ctx) {
  one = function(x, default) { x = unlist(x); if (is.null(x) || length(x) == 0 || is.na(x[1])) default else x[1] }
  mode  = as.character(one(opts$mode, "auto"))
  fasta = one(opts$fasta, NULL)
  if (identical(mode, "none")) return(pileup_off("off", "--pileup none"))
  if (is.null(variant_table) || nrow(variant_table) == 0) return(pileup_off("off", "no small variants"))
  # Without a FASTA there is nothing to diff the reads against; silent unless read views were asked for by name
  if (is.null(fasta)) {
    return(if (identical(mode, "auto")) pileup_off("off", "no --fasta")
           else pileup_off("no_inputs", "no reference FASTA was given (--fasta)"))
  }
  if (identical(mode, "auto")) mode = "slim"
  if (!file.exists(fasta)) return(pileup_off("no_inputs", paste0("reference FASTA not found: ", fasta)))
  if (!file.exists(paste0(fasta, ".fai")))
    return(pileup_off("no_inputs", paste0("reference FASTA has no .fai index beside it: ", fasta)))
  if (!pileup_have_samtools()) return(pileup_off("no_samtools", "samtools is not on the PATH"))

  window       = as.integer(one(opts$window, PILEUP_WINDOW))
  max_reads    = as.integer(one(opts$max_reads, PILEUP_MAX_READS))
  max_variants = as.integer(one(opts$max_variants, PILEUP_MAX_VARIANTS))
  max_bytes    = as.numeric(one(opts$max_mb, PILEUP_MAX_MB)) * 1024^2

  loc = pileup_locate(ctx$sample_dir, ctx$sample_id, one(opts$tumour, NULL), one(opts$normal, NULL))
  for (p in loc$problems) message("Read views: ", p)
  if (is.null(loc$tumour))
    return(pileup_off("no_inputs", paste(c("no tumour alignment (BAM/CRAM with its index) was found", loc$problems),
                                         collapse = "; ")))
  bams = c(list(tumour = loc$tumour), if (!is.null(loc$normal)) list(normal = loc$normal))

  slim = slim_variant_table(variant_table, all_panels, "slim")
  sel  = pileup_select(slim, findings, all_panels, mode, max_variants)
  if (is.null(sel) || nrow(sel) == 0) return(pileup_off("off", "no variants selected for read views"))
  n_selected = sel$n_selected[1]
  space = attr(variant_table, "coord_space")
  if (is.null(space)) space = "vep"
  sites = pileup_sites(slim, space, window)[sel, on = "key", nomatch = NULL]

  fai = fread(paste0(fasta, ".fai"), header = FALSE, select = 1:2, col.names = c("chrom", "len"),
              colClasses = list(character = 1, numeric = 2))
  bad = pileup_check_reference(bams, fai, unique(sites$chrom))
  if (!is.null(bad)) return(pileup_off("ref_mismatch", bad))
  # samtools region syntax cannot carry every contig name (HLA alleles hold ':' and '*')
  sites = sites[chrom %in% fai$chrom & grepl("^[A-Za-z0-9_.-]+$", chrom)]
  if (nrow(sites) == 0) return(pileup_off("no_inputs", "none of the variants' contigs are in the FASTA"))
  sites[fai, on = "chrom", win_end := pmin(win_end, as.integer(i.len))]
  setorderv(sites, c("prio", "vaf", "key"), c(1L, -1L, 1L), na.last = TRUE)
  sites[, sid := .I]

  t0 = Sys.time()
  win_seq = pileup_ref(sites, fasta)   # not `ref`: that is a column of `sites`
  sites[, ref_seq := win_seq]
  # Indel slop grows with the homopolymer at the site, where the aligner may place the event anywhere in the run
  hp_at = sites$site - sites$win_start + 1L + as.integer(sites$type > 2L)
  # For an indel the longer of the runs at the anchor and just after it, as assets/js/pileup.js underlines it
  sites[, rep := pmax(pileup_homopolymer(ref_seq, hp_at),
                      fifelse(type > 2L, pileup_homopolymer(ref_seq, hp_at - 1L), 0L))]
  sites[, slop := pmax(PILEUP_INDEL_SLOP, rep)]

  # Gene models under each view (assets/references/<ref>/transcripts.tsv.gz); a model is paid for, against the same budget, by the first embedded view that shows it
  tx_all = pileup_load_transcripts(ctx$repo_dir, ctx$reference)
  syms = if ("symbol" %in% names(slim)) {
    sy = slim[, .(key = snv_row_key(chrom, pos, ref, alt), symbol)][!is.na(symbol)]
    split(sy$symbol, sy$key)[sites$key]
  } else NULL
  models = pileup_gene_models(sites, tx_all, syms)
  gene_json = if (!is.null(models)) pileup_gene_json(models$tx) else character(0)
  genes = character(0); gene_by = list()

  index = vector("list", nrow(sites)); names(index) = sites$key
  blobs = character(0); bytes = 0; n_over = 0L; failures = character(0)
  has_normal = "normal" %in% names(bams)
  for (ch in split(seq_len(nrow(sites)), ceiling(seq_len(nrow(sites)) / PILEUP_CHUNK))) {
    cs = sites[ch]
    res = tryCatch(pileup_run(cs, bams, fasta), error = function(e) conditionMessage(e))
    per = lapply(names(bams), function(nm) {
      r = if (is.character(res)) res else res[[nm]]
      if (is.character(r)) return(r)
      tryCatch({
        pr = pileup_reads(pileup_parse_mpileup(r), cs)
        list(summary = pileup_summary(pr$reads), reads = pileup_downsample(pr$reads, max_reads), ops = pr$ops)
      }, error = function(e) conditionMessage(e))
    })
    names(per) = names(bams)
    failed = vapply(per, is.character, logical(1))
    if (any(failed)) failures = c(failures, unique(unlist(per[failed])))
    # A failed tumour extraction is never reported as zero reads; a failed normal drops the normal for these variants only
    if (failed[["tumour"]]) {
      for (k in cs$key) index[[k]] = c(0, rep(NA, length(PILEUP_INDEX_FIELDS) - 2L), 0)
      next
    }
    tj = pileup_sample_json(per$tumour$reads, per$tumour$ops, cs$sid)
    n_ok = has_normal && !failed[["normal"]]
    nj = if (n_ok) pileup_sample_json(per$normal$reads, per$normal$ops, cs$sid) else NULL
    ts = per$tumour$summary; setkey(ts, sid)
    ns = if (n_ok) setkey(per$normal$summary, sid) else NULL
    for (i in seq_len(nrow(cs))) {
      s = cs[i]
      t = ts[.(s$sid)]; z = function(x) if (is.na(x)) 0L else x
      n = if (n_ok) ns[.(s$sid)] else NULL
      blob = 0L
      if (isTRUE(s$want_blob)) {
        b64 = pileup_blob(pileup_serialise(s, s$ref_seq, tj[[as.character(s$sid)]],
                                           if (n_ok) nj[[as.character(s$sid)]] else NULL))
        mine = if (!is.null(models)) models$by[[s$key]] else NULL
        fresh = setdiff(mine, names(genes))
        cost = nchar(b64) + sum(nchar(gene_json[fresh]))
        if (bytes + cost <= max_bytes) {
          blobs[s$key] = b64; bytes = bytes + cost; blob = 1L
          genes[fresh] = gene_json[fresh]
          if (length(mine) > 0) gene_by[[s$key]] = mine
        } else n_over = n_over + 1L
      }
      index[[s$key]] = c(1, z(t$dp), z(t$ref), z(t$alt), z(t$alt_fwd), z(t$alt_rev),
                         z(t$alt_hp1), z(t$alt_hp2), z(t$alt_hp0),
                         if (n_ok) z(n$dp) else NA, if (n_ok) z(n$alt) else NA, s$rep, blob)
    }
  }
  secs = as.numeric(difftime(Sys.time(), t0, units = "secs"))

  ok = vapply(index, function(v) v[1] == 1, logical(1))
  # Read evidence against the caller's VAF: far apart on many variants means a misplaced window, not biology
  frac = vapply(index, function(v) if (v[1] == 1 && v[2] >= 10) v[4] / v[2] else NA_real_, numeric(1))
  cmp = !is.na(frac) & !is.na(sites$vaf)
  n_disagree = sum(abs(frac[cmp] - sites$vaf[cmp]) > PILEUP_VAF_DISAGREE)
  message(sprintf("Read views: %d of %d variants extracted, %d embedded (%.0f kB) in %.0f s%s",
                  sum(ok), nrow(sites), length(blobs), bytes / 1024, secs,
                  if (length(failures) > 0) paste0("; failures: ", paste(unique(failures), collapse = " | ")) else ""))
  list(status = "ok", reason = NULL, index = index, blobs = blobs,
       meta = list(window = window, max_reads = max_reads, mode = mode, has_normal = has_normal,
                   max_mb = max_bytes / 1024^2),
       genes = list(status = if (is.null(tx_all)) "no_asset" else "ok", tx = genes, by = gene_by,
                    source = if (!is.null(tx_all)) attr(tx_all, "source") else NULL),
       stats = list(n_slim = n_selected, n_sites = nrow(sites), n_ok = sum(ok), n_failed = sum(!ok),
                    n_blobs = length(blobs), n_over_budget = n_over, bytes = bytes, seconds = secs,
                    n_compared = sum(cmp), n_disagree = n_disagree, failures = unique(failures)),
       bams = bams, fasta = fasta)
}

# ---- emission -----------------------------------------------------------------

# window.PILEUP_META / PILEUP_INDEX and the inert blob element (see assets/js/pileup.js for the reader)
pileup_scripts = function(P) {
  num = function(v) paste(ifelse(is.na(v), "null", format(v, scientific = FALSE, trim = TRUE)), collapse = ",")
  idx = paste0(js_quote(names(P$index)), ":[", vapply(P$index, num, character(1)), "]", collapse = ",")
  meta = sprintf('{v:1,window:%d,maxReads:%d,mode:%s,hasNormal:%s,fields:%s}',
                 P$meta$window, P$meta$max_reads, js_quote(P$meta$mode),
                 if (isTRUE(P$meta$has_normal)) "true" else "false", js_vec(PILEUP_INDEX_FIELDS))
  blobs = if (length(P$blobs) > 0)
    paste0(js_quote(names(P$blobs)), ":", js_quote(unname(P$blobs)), collapse = ",") else ""
  g = P$genes
  genes = if (!is.null(g) && length(g$tx) > 0) {
    by = vapply(g$by, js_vec, character(1))
    sprintf("{source:%s,tx:{%s},by:{%s}}", js_quote(if (is.null(g$source) || is.na(g$source)) "" else g$source),
            paste0(js_quote(names(g$tx)), ":", unname(g$tx), collapse = ","),
            paste0(js_quote(names(by)), ":", by, collapse = ","))
  } else "null"
  paste0("<script>window.PILEUP_META = ", meta, ";\nwindow.PILEUP_INDEX = {", idx, "};\n",
         "window.PILEUP_GENES = ", genes, ";</script>\n",
         '<script type="application/json" id="', PILEUP_DATA_ID, '">{', blobs, "}</script>\n")
}

# Above the table: how to open a read view, or why there are none
pileup_hint = function(P) {
  if (identical(P$status, "ok"))
    return(tags$p(class = "pileup-hint",
                  "Click a row to see the reads around that variant; the ",
                  tags$em("reads"), " column counts alt-like reads over depth in the tumour (T) and normal (N)."))
  if (is.null(P$status) || identical(P$status, "off")) return(NULL)
  section_notice(paste0("Read views are not available: ", P$reason, "."), warn = TRUE)
}

# The host assets/js/pileup.js draws into, directly under the table
pileup_panel = function(P) {
  if (!identical(P$status, "ok")) return(NULL)
  tags$section(id = "pileup-panel", class = "pileup-panel", hidden = NA, `aria-live` = "polite")
}

# The gene track's provenance, or why there is none
pileup_gene_note = function(g) {
  if (is.null(g)) return(NULL)
  if (!identical(g$status, "ok"))
    return("No transcript models are bundled for this reference, so the views carry no gene track.")
  paste0(sprintf("The gene track draws one transcript per gene (MANE Select where there is one, else the canonical or longest; %s)",
                 if (is.null(g$source) || is.na(g$source)) "bundled annotation" else g$source),
         sprintf(", %s models in all; it need not be the transcript the table's c./p. notation is on, so each track names its own.",
                 format(length(g$tx), big.mark = ",")))
}

# What was read, what is embedded, and how reads were counted
pileup_footnote = function(P) {
  if (!identical(P$status, "ok")) return(NULL)
  s = P$stats; m = P$meta
  n = function(x) format(x, big.mark = ",")
  table_details(
    summary = "Read views",
    tags$p(
      sprintf("Reads were extracted for %s of the %s variants of the default table", n(s$n_ok), n(s$n_slim)),
      sprintf("(key findings first, at most --pileup-max-variants), from %s",
              paste(vapply(names(P$bams), function(k) paste0(basename(P$bams[[k]]), " (", k, ")"), character(1)),
                    collapse = " and ")),
      "against ", tags$code(basename(P$fasta)), ".",
      sprintf("%s read views are embedded (%s kB)%s.", n(s$n_blobs), n(round(s$bytes / 1024)),
              if (s$n_over_budget > 0)
                sprintf("; %s more are past the %s MB budget and keep their counts only",
                        n(s$n_over_budget), format(m$max_mb)) else ""),
      pileup_gene_note(P$genes),
      if (s$n_failed > 0) tags$span(class = "table-footnote__warn",
        sprintf("Extraction failed for %s variants (%s); they show no read evidence, which is not the same as no alt reads.",
                n(s$n_failed), paste(s$failures, collapse = "; "))),
      tags$br(),
      sprintf("Each view covers %d bp either side of the variant and draws at most %d reads per sample; the counts use every read.",
              m$window, m$max_reads),
      "A read counts as alt-like when it carries the alternate base(s) at the site or, for an indel, an insertion or",
      sprintf("deletion of that length (within %d%% for 5 bp and longer) within %d bp of the called position, or within the homopolymer there.",
              round(100 * PILEUP_INDEL_LEN_TOL), PILEUP_INDEL_SLOP),
      "No base or mapping quality filter is applied, so these counts can differ from the caller's VAF and depth:",
      sprintf("of %s variants with a caller VAF and at least 10 reads, %s differ by more than %d percentage points.",
              n(s$n_compared), n(s$n_disagree), round(100 * PILEUP_VAF_DISAGREE)),
      "Haplotypes are the aligner's HP tags and are comparable only within one phase block.",
      tags$br(),
      "The views embed read-level data from this patient: per read its extent in the window, strand, mapping quality,",
      "haplotype and differences from the reference. Read names, base qualities and methylation are not embedded, but",
      "the flanking sequence can reveal germline variants. Render with ", tags$code("--pileup none"), " to leave them out."
    )
  )
}
