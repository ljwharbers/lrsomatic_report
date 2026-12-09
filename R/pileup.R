# Read views: window-clipped pileups of the tumour (and normal) alignments around selected small variants, extracted with samtools at render time and drawn in the browser by assets/js/pileup.js. Only what the drawing needs is embedded (see pileup_serialise()): no read names, base qualities or phase sets. Per-read methylation calls (5mC, 5hmC, 6mA from the MM/ML tags, as samtools mpileup --output-mods prints them) are embedded when the alignments carry them, unless --pileup-mods none. Called from the setup chunk like build_hmf(), not a section module, because it selects on variant_table and the key findings, which exist only after the section loop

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
PILEUP_MOD_PROBE_READS = 200L # reads read per alignment to see whether it carries MM tags, and in which mode
PILEUP_MOD_PROBE_SITES = 5L   # from the windows of the first this many sites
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
  # Only a file named for this sample: one named for another sample would embed another person's reads (or, as the
  # normal, give wrong normal counts) with nothing in the report to show it, so it is reported and left to --tumour-bam
  ignored = character(0)
  pick_side = function(side_re) {
    f = found[grepl(paste0("_(", side_re, ")\\.(bam|cram)$"), basename(found))]
    exact = f[sub("_[a-z]+\\.(bam|cram)$", "", basename(f)) == sample_id]
    if (length(exact) == 0) { ignored <<- c(ignored, f); return(NULL) }
    # bamfiles/ first, then CRAM before BAM (the pipeline's default format)
    exact[order(basename(dirname(exact)) != "bamfiles", !grepl("\\.cram$", exact), exact)][1]
  }
  out = list(tumour = if (!is.null(tumour)) tumour else pick_side("tumor|tumour"),
             normal = if (!is.null(normal)) normal else pick_side("normal"))
  out$problems = character(0)
  if (length(ignored) > 0)
    out$problems = sprintf("%s is not named for sample %s (<sample-id>_{tumor,normal}.{cram,bam}) and was not used; pass --tumour-bam / --normal-bam to use it",
                           basename(ignored), sample_id)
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

# mpileup output as literal strings. na.strings = NULL because a MAPQ or base string can be exactly "NA" at depth 2
# (MAPQ 45 then 32; an N mismatch then an A mismatch), and fread's default would read it as missing and fail the chunk
pileup_read_mpileup = function(p) {
  if (file.size(p) == 0)
    return(setnames(as.data.table(rep(list(character(0)), length(MPILEUP_COLS))), MPILEUP_COLS))
  fread(p, sep = "\t", quote = "", header = FALSE, colClasses = "character", na.strings = NULL,
        col.names = MPILEUP_COLS, fill = TRUE, showProgress = FALSE)
}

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

# htslib must never go looking for a reference on the network (CRAM without one embedded): an unset REF_PATH/REF_CACHE points into the run's own temporary directory
pileup_ref_guard = function(tmp) {
  sprintf(': "${REF_PATH:=%s}"; : "${REF_CACHE:=%s}"; export REF_PATH REF_CACHE',
          file.path(tmp, "hts-ref/%2s/%2s/%s"), file.path(tmp, "hts-ref/%2s/%2s/%s"))
}

# samtools stderr made fit for the report: htslib names the offending read in base-modification errors ("[E::bam_parse_basemod2] <qname>: Insufficient ..."), and no read name may reach the HTML
pileup_clean_err = function(e) {
  e = gsub("\\[[EW]::[A-Za-z0-9_]*basemod[A-Za-z0-9_]*\\] [^ ]+: ", "", e)
  trimws(gsub("[\\\\<>\r\n\t]+", " ", e))
}

# --pileup-mods: "auto", "none", or a comma list of names(PILEUP_MOD_CODES) (any case) as their codes, in PILEUP_MOD_CODES order. NULL when the value is none of these
pileup_mods_parse = function(x) {
  v = tolower(trimws(unlist(strsplit(paste(x, collapse = ","), ",", fixed = TRUE))))
  v = v[nzchar(v)]
  if (length(v) == 1 && v %in% c("auto", "none")) return(v)
  hit = match(v, tolower(names(PILEUP_MOD_CODES)))
  if (length(v) == 0 || anyNA(hit)) return(NULL)
  unname(PILEUP_MOD_CODES[sort(unique(hit))])
}

# Whether this samtools prints base modifications in mpileup: its usage (stderr, exit 1) must name both flags pileup_run() passes. `help` is the usage text, for tests
pileup_mods_supported = function(help = NULL) {
  if (is.null(help))
    help = tryCatch(suppressWarnings(system2("samtools", "mpileup", stdout = TRUE, stderr = TRUE)),
                    error = function(e) character(0))
  h = paste(help, collapse = "\n")
  grepl("--output-mods", h, fixed = TRUE) && grepl("--no-output-ins-mods", h, fixed = TRUE)
}

# The drawn codes named in MM tag values ("C+h?,0,3;C+m?,0,3;") with their mode: "?" when the bases left out of the list were not called, "." (or no mark) when they were called unmodified. mpileup prints the calls but drops the mode, and the legend needs it. A combined "C+mh?" is two codes; a ChEBI number names its code through PILEUP_MOD_CHEBI. Reads that disagree give "?". Returns a named character vector in PILEUP_MOD_CODES order
pileup_mm_modes = function(mm) {
  none = setNames(character(0), character(0))
  e = unlist(strsplit(mm[!is.na(mm)], ";", fixed = TRUE), use.names = FALSE)
  m = regmatches(e, regexec("^([ACGTUN])([+-])([a-z]+|[0-9]+)([.?]?)", sub(",.*$", "", e)))
  m = m[lengths(m) == 5L]
  if (length(m) == 0) return(none)
  codes = lapply(m, function(x) if (grepl("^[0-9]+$", x[4])) x[4] else strsplit(x[4], "", fixed = TRUE)[[1]])
  d = data.table(code = unlist(codes), mode = rep(vapply(m, function(x) if (x[5] == "?") "?" else ".", ""), lengths(codes)))
  num = grepl("^[0-9]+$", d$code)
  d[num, code := unname(PILEUP_MOD_CHEBI[code])]
  d = d[code %in% PILEUP_MOD_CODES, .(mode = if (any(mode == "?")) "?" else "."), by = code]
  if (nrow(d) == 0) return(none)
  d = d[order(match(code, PILEUP_MOD_CODES))]
  setNames(d$mode, d$code)
}

# Does an alignment carry MM tags, and in which mode per code: the first PILEUP_MOD_PROBE_READS reads over the first few windows. has is NA when that could not be told (an error, or no reads there): the flags are then passed anyway, because a broken probe must never read as "no methylation". `head` closes the pipe early, so view ending on SIGPIPE is not an error
pileup_mods_probe = function(aln, sites, fasta, n_reads = PILEUP_MOD_PROBE_READS, tmp = tempfile("pileup_probe_")) {
  none = setNames(character(0), character(0))
  tryCatch({
    dir.create(tmp, showWarnings = FALSE, recursive = TRUE)
    on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
    s = utils::head(sites, PILEUP_MOD_PROBE_SITES)
    reg = paste(shQuote(sprintf("%s:%d-%d", s$chrom, s$win_start, s$win_end)), collapse = " ")
    rc = file.path(tmp, "view.rc")
    script = file.path(tmp, "probe.sh")
    writeLines(c(pileup_ref_guard(tmp),
                 sprintf("( samtools view %s %s %s 2> /dev/null; echo $? > %s ) | head -n %d",
                         if (grepl("\\.cram$", aln)) paste("-T", shQuote(fasta)) else "",
                         shQuote(aln), reg, shQuote(rc), as.integer(n_reads))), script)
    lines = suppressWarnings(system2("/bin/sh", shQuote(script), stdout = TRUE, stderr = FALSE))
    code = if (file.exists(rc)) suppressWarnings(as.integer(readLines(rc, n = 1, warn = FALSE))) else NA_integer_
    if (length(lines) < n_reads && !identical(code, 0L)) stop("samtools view exited with ", code)
    mm = sub("^\tM[Mm]:Z:", "", regmatches(lines, regexpr("\tM[Mm]:Z:[^\t]*", lines)))
    list(has = if (length(lines) == 0) NA else any(nzchar(mm)), mode = pileup_mm_modes(mm), n_reads = length(lines))
  }, error = function(e) list(has = NA, mode = none, n_reads = 0L, error = conditionMessage(e)))
}

# One `samtools view | samtools mpileup` per alignment over all windows of a chunk, the alignments in parallel. view -M -L seeks through the index; mpileup -l on the indexed file itself would scan the whole genome. /bin/sh has no pipefail, so each stage's exit status is written to its own file. Returns per sample the mpileup table, or a string saying why it failed.
# `mods` (named logical per alignment) adds --output-mods --no-output-ins-mods to that alignment's mpileup only, so an alignment without MM tags runs exactly the command it always did. samtools stops the whole run on one read with a malformed ML, so an alignment whose mpileup fails with the flags is run again without them: if that works its table comes back with attr "mods" = "error" and the reason in "mods_reason"; otherwise the second run's failure is the result. A table run with the flags has attr "mods" = "ok"; without them, no attribute
pileup_run = function(sites, bams, fasta, tmp = tempfile("pileup_"), mods = NULL) {
  dir.create(tmp, showWarnings = FALSE, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  bed = file.path(tmp, "win.bed")
  w = unique(sites[, .(chrom, start = win_start - 1L, end = win_end)])
  setorder(w, chrom, start)
  fwrite(w, bed, sep = "\t", col.names = FALSE, scipen = 50)
  q = shQuote
  flags = setNames(rep(FALSE, length(bams)), names(bams))
  if (!is.null(mods)) {
    nm = intersect(names(mods), names(bams))
    flags[nm] = !is.na(mods[nm]) & as.logical(mods[nm])
  }
  run = function(nms, with_mods, tag) {
    lines = pileup_ref_guard(tmp)
    for (nm in nms) {
      f = function(x) q(file.path(tmp, paste0(nm, tag, ".", x)))
      lines = c(lines, sprintf(
        "( ( samtools view -u -M -L %s %s %s 2> %s; echo $? > %s ) | samtools mpileup -f %s -l %s -B -Q0 -q0 -d %d --no-output-ends --no-output-del --no-output-del --output-QNAME --output-MQ --output-extra FLAG,POS,HP%s - > %s 2> %s; echo $? > %s ) &",
        q(bed), if (grepl("\\.cram$", bams[[nm]])) paste("-T", q(fasta)) else "", q(bams[[nm]]),
        f("view.err"), f("view.rc"), q(fasta), q(bed), PILEUP_MAX_DEPTH,
        if (isTRUE(with_mods[[nm]])) " --output-mods --no-output-ins-mods" else "",
        f("out"), f("mp.err"), f("mp.rc")))
    }
    script = file.path(tmp, paste0("run", tag, ".sh"))
    writeLines(c(lines, "wait"), script)
    system2("/bin/sh", shQuote(script))
    out = list(); mp_failed = setNames(logical(length(nms)), nms); mp_err = setNames(character(length(nms)), nms)
    for (nm in nms) {
      rc = function(x) {
        p = file.path(tmp, paste0(nm, tag, ".", x))
        if (file.exists(p)) suppressWarnings(as.integer(readLines(p, n = 1, warn = FALSE))) else NA_integer_
      }
      err = function(x) {
        p = file.path(tmp, paste0(nm, tag, ".", x))
        e = if (file.exists(p)) readLines(p, warn = FALSE) else character(0)
        e = e[!grepl("^\\[mpileup\\] [0-9]+ samples in", e)]
        paste(utils::head(e, 2), collapse = " | ")
      }
      v = rc("view.rc"); m = rc("mp.rc")
      mp_failed[[nm]] = !identical(m, 0L)
      if (mp_failed[[nm]]) mp_err[[nm]] = err("mp.err")
      if (!identical(v, 0L)) { out[[nm]] = paste0("samtools view failed (", v, "): ", err("view.err")); next }
      if (!identical(m, 0L)) { out[[nm]] = paste0("samtools mpileup failed (", m, "): ", err("mp.err")); next }
      p = file.path(tmp, paste0(nm, tag, ".out"))
      out[[nm]] = pileup_read_mpileup(p)
    }
    list(out = out, mp_failed = mp_failed, mp_err = mp_err)
  }
  first = run(names(bams), flags, "")
  out = first$out
  for (nm in names(bams)[flags]) if (!is.character(out[[nm]])) setattr(out[[nm]], "mods", "ok")
  # A failed mpileup under the flags (view then usually ends on SIGPIPE): once more without them
  redo = names(bams)[flags & first$mp_failed[names(bams)]]
  if (length(redo) > 0) {
    again = run(redo, setNames(rep(FALSE, length(redo)), redo), ".plain")
    for (nm in redo) {
      r = again$out[[nm]]
      if (!is.character(r)) {
        setattr(r, "mods", "error")
        setattr(r, "mods_reason", pileup_clean_err(paste0("samtools mpileup --output-mods failed: ", first$mp_err[[nm]])))
      }
      out[[nm]] = r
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

# Reads of one sample over the sites of a chunk: per read its extent, flags and allele class, and the differences from the reference inside the window. `sites` needs sid, chrom, site, mode, elen, kalt, win_start, win_end, slop.
# mods: the base-modification calls in the windows, one row per (sid, read, offset, code) with q = pileup_mod_q(ML), only `codes` when given; NULL when the calls could not be parsed (parsed$mods is NULL). Nothing else here reads them: no count depends on methylation
pileup_reads = function(parsed, sites, codes = NULL) {
  b = parsed$bases
  mods_none = data.table(sid = integer(), rk = character(), off = integer(), code = character(), q = integer())
  none = list(reads = data.table(sid = integer(), rk = character(), st = integer(), en = integer(),
                                 f = integer(), mq = integer(), hp = integer(), a = integer(), rev = logical()),
              ops = data.table(sid = integer(), rk = character(), off = integer(), val = character()),
              mods = if (is.null(parsed$mods)) NULL else mods_none)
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

  # Calls stay on their own base: a reverse-strand CpG call sits on the G
  md = parsed$mods
  mods = if (is.null(md)) NULL else mods_none
  if (!is.null(md) && !is.null(codes)) md = md[code %in% codes]
  if (!is.null(md) && nrow(md) > 0) {
    md = copy(md)[, pos2 := pos]
    x = md[sites[, .(sid, chrom, win_start, win_end)], on = .(chrom, pos2 >= win_start, pos2 <= win_end),
           nomatch = NULL, .(sid, rk, pos, code, ml)]
    if (nrow(x) > 0) {
      x = S[, .(sid, win_start)][x, on = "sid"][, .(sid, rk, off = pos - win_start, code, q = pileup_mod_q(ml))]
      # One call per read, base and code: a code named twice (by letter and by ChEBI number) keeps the more confident
      mods = x[, .(q = max(q)), by = .(sid, rk, off, code)]
      setorder(mods, sid, rk, off)
    }
  }
  list(reads = reads[, .(sid, rk, st, en, f, mq, hp, a, rev)], ops = ops, mods = mods)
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

# JSON of one sample per site: {"n":..,"m":..,"r":[[st,en,f,mq,hp,a,[off,val,...]],...]}. Read keys stop here.
# `mods` NULL: no "mods" key (the alignment was not read for methylation). A string ("budget", "error"): "mods":"<it>" and no calls. A table from pileup_reads(): "mods" lists per base family (C, then A) the codes present on the listed reads, in PILEUP_MOD_CODES order ({} = none here), and a read with calls gets an 8th element, one group per family [family, off, q per listed code of that family, off, ...], -1 where that code was not printed at that base. Calls join on (sid, rk) like ops, so reads left out by pileup_downsample() take theirs with them
pileup_sample_json = function(reads, ops, sids, mods = NULL) {
  ids = as.character(sids)
  mkey = setNames(rep(if (is.null(mods)) "" else if (is.character(mods)) sprintf('"mods":%s,', js_quote(mods[1]))
                      else '"mods":{},', length(ids)), ids)
  out = setNames(sprintf('{"n":0,"m":0,%s"r":[]}', mkey), ids)
  if (nrow(reads) == 0) return(out)
  o = ops[, .(ops = paste(off, val, sep = ",", collapse = ",")), by = .(sid, rk)]
  r = o[reads, on = .(sid, rk)]
  r[is.na(ops), ops := ""]
  calls = if (is.data.frame(mods) && nrow(mods) > 0) pileup_mods_json(mods, reads) else NULL
  if (!is.null(calls)) {
    mkey[names(calls$sample)] = calls$sample
    r[calls$reads, on = .(sid, rk), mc := i.mc]
  }
  setorder(r, sid, hp, -a, st)
  r[, js := sprintf("[%d,%d,%d,%d,%d,%d,[%s]]", st, en, f, mq, hp, a, ops)]
  if (!is.null(calls)) r[!is.na(mc), js := sprintf("[%d,%d,%d,%d,%d,%d,[%s],[%s]]", st, en, f, mq, hp, a, ops, mc)]
  j = r[, .(js = sprintf('{"n":%d,"m":%d,%s"r":[%s]}', n[1], m[1], mkey[[as.character(sid[1])]],
                         paste(js, collapse = ","))), by = sid]
  out[as.character(j$sid)] = j$js
  out
}

# The methylation half of pileup_sample_json(): sample = per sid the '"mods":{...},' key, reads = per (sid, rk) the family groups (mc)
pileup_mods_json = function(mods, reads) {
  x = mods[reads[, .(sid, rk)], on = .(sid, rk), nomatch = NULL]
  if (nrow(x) == 0) return(NULL)
  fams = unique(unname(PILEUP_MOD_FAMILY))
  pres = unique(x[, .(sid, code)])
  pres[, `:=`(fam = unname(PILEUP_MOD_FAMILY[code]), ord = match(code, PILEUP_MOD_CODES))]
  pres[, ford := match(fam, fams)]
  setorder(pres, sid, ford, ord)
  pres[, slot := seq_len(.N), by = .(sid, fam)]
  fo = pres[, .(txt = paste0(js_quote(fam[1]), ":", js_vec(code))), by = .(sid, ford)]
  so = fo[, .(txt = paste0('"mods":{', paste(txt, collapse = ","), "},")), by = sid]
  # One row per read, family and base, a q column per slot
  x = pres[, .(sid, code, fam, ford, slot)][x, on = .(sid, code)]
  g = unique(x[, .(sid, rk, fam, ford, off)])
  g = pres[, .(ns = .N), by = .(sid, fam)][g, on = .(sid, fam)]
  K = max(g$ns)
  for (k in seq_len(K)) {
    col = paste0("q", k)
    set(g, j = col, value = -1L)
    g[x[slot == k], on = .(sid, rk, fam, off), (col) := i.q]
  }
  qs = as.character(g$q1)
  if (K >= 2L) for (k in 2:K) qs = ifelse(g$ns >= k, paste0(qs, ",", g[[paste0("q", k)]]), qs)
  g[, qs := qs]
  setorder(g, sid, rk, ford, off)
  gr = g[, .(txt = paste0("[", js_quote(fam[1]), ",", paste(off, qs, sep = ",", collapse = ","), "]")),
         by = .(sid, rk, ford)]
  list(sample = setNames(so$txt, as.character(so$sid)),
       reads = gr[, .(mc = paste(txt, collapse = ",")), by = .(sid, rk)])
}

# Calls per sid and code on the reads that are listed (q >= 0 by construction), for PILEUP_META.mods.calls
pileup_mods_count = function(mods, reads) {
  if (!is.data.frame(mods) || nrow(mods) == 0 || nrow(reads) == 0)
    return(data.table(sid = integer(), code = character(), N = integer()))
  mods[reads[, .(sid, rk)], on = .(sid, rk), nomatch = NULL][, .N, by = .(sid, code)]
}

# One variant's blob, as embedded: base64 of the zlib-compressed JSON. memCompress(type = "gzip") writes a zlib stream, so the browser inflates it with DecompressionStream("deflate")
pileup_blob = function(json) {
  base64enc::base64encode(memCompress(charToRaw(json), type = "gzip"))
}

# `v` is 2 exactly when a sample object carries a "mods" key, else 1 (a blob without methylation is byte-identical to before it existed)
pileup_serialise = function(site, ref, tumour_json, normal_json = NULL, v = 1L) {
  sprintf('{"v":%d,"k":%s,"c":%s,"s":%d,"r":%s,"site":[%d,%d,%s,%d],"t":%s,"n":%s}',
          as.integer(v), js_quote(site$key), js_quote(site$chrom), site$win_start, js_quote(ref),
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

# opts: list(mode, fasta, tumour, normal, window, max_reads, max_variants, max_mb, mods) from bin/render_report.R, or NULL. Never stops the render: whatever goes wrong comes back as a status and a reason for the notice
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

  # Methylation (--pileup-mods): read with the mpileup flags only from alignments that carry MM tags, or whose probe could not tell
  mods_opt = unlist(opts$mods)
  mods_mode = if (length(mods_opt) == 0 || all(is.na(mods_opt))) "auto"
              else if (length(mods_opt) == 1 && mods_opt %in% c("auto", "none")) mods_opt else "list"
  codes = if (identical(mods_mode, "list")) intersect(PILEUP_MOD_CODES, as.character(mods_opt)) else NULL
  has_normal = "normal" %in% names(bams)
  mods_flag = setNames(rep(FALSE, length(bams)), names(bams))
  probes = list(); mods_pre = NULL
  if (identical(mods_mode, "none")) {
    mods_pre = list(status = "off", reason = "--pileup-mods none")
  } else if (!pileup_mods_supported()) {
    mods_pre = list(status = "unsupported", reason = "this samtools has no mpileup --output-mods")
  } else {
    probes = lapply(bams, pileup_mods_probe, sites = sites, fasta = fasta)
    mods_flag = vapply(probes, function(p) !isFALSE(p$has), logical(1))
  }
  M = list(calls = integer(0), views = 0L, n_dropped = 0L, bytes = 0, n_error_views = 0L, other = integer(0),
           unreadable = 0L, failures = character(0))
  add_n = function(acc, x) { x = c(acc, x); if (length(x) == 0) x else vapply(split(x, names(x)), sum, numeric(1)) }

  index = vector("list", nrow(sites)); names(index) = sites$key
  blobs = character(0); bytes = 0; n_over = 0L; failures = character(0)
  for (ch in split(seq_len(nrow(sites)), ceiling(seq_len(nrow(sites)) / PILEUP_CHUNK))) {
    cs = sites[ch]
    res = tryCatch(pileup_run(cs, bams, fasta, mods = mods_flag), error = function(e) conditionMessage(e))
    per = lapply(names(bams), function(nm) {
      r = if (is.character(res)) res else res[[nm]]
      if (is.character(r)) return(r)
      tryCatch({
        parsed = pileup_parse_mpileup(r)
        pr = pileup_reads(parsed, cs, codes)
        ran = attr(r, "mods")
        # "ok": calls read; "error": this chunk's calls could not be read (the run fell back, or the calls did not parse); NULL: not read for methylation
        state = if (is.null(ran)) NULL else if (identical(ran, "ok") && !is.null(pr$mods)) "ok" else "error"
        reads = pileup_downsample(pr$reads, max_reads)
        list(summary = pileup_summary(pr$reads), reads = reads, ops = pr$ops, mods = pr$mods, state = state,
             reason = if (identical(ran, "error")) attr(r, "mods_reason")
                      else if (identical(state, "error")) paste0("the calls did not parse: ", pileup_clean_err(parsed$mods_error)),
             counts = if (identical(state, "ok")) pileup_mods_count(pr$mods, reads) else NULL,
             other = if (identical(state, "ok")) parsed$mods_other else integer(0),
             unreadable = if (identical(state, "ok")) parsed$mods_noprob + parsed$mods_bad else 0L)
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
    n_ok = has_normal && !failed[["normal"]]
    smp = if (n_ok) per[c("tumour", "normal")] else per["tumour"]
    for (p in smp) {
      if (!is.null(p$reason)) M$failures = c(M$failures, p$reason)
      M$other = add_n(M$other, p$other); M$unreadable = M$unreadable + p$unreadable
    }
    # Per sample the JSON as embedded (main), with "mods":"budget" in place of the calls (budget), and without any mods key (plain)
    sample_json = function(p) {
      plain = pileup_sample_json(p$reads, p$ops, cs$sid)
      if (is.null(p$state)) return(list(main = plain, budget = plain, plain = plain))
      main = pileup_sample_json(p$reads, p$ops, cs$sid, if (p$state == "ok") p$mods else "error")
      list(main = main, plain = plain,
           budget = if (p$state == "ok") pileup_sample_json(p$reads, p$ops, cs$sid, "budget") else main)
    }
    js = lapply(smp, sample_json)
    states = lapply(smp, `[[`, "state")
    keyed = any(!vapply(states, is.null, logical(1)))
    with_calls = vapply(states, identical, logical(1), "ok")
    ts = per$tumour$summary; setkey(ts, sid)
    ns = if (n_ok) setkey(per$normal$summary, sid) else NULL
    for (i in seq_len(nrow(cs))) {
      s = cs[i]
      t = ts[.(s$sid)]; z = function(x) if (is.na(x)) 0L else x
      n = if (n_ok) ns[.(s$sid)] else NULL
      blob = 0L
      if (isTRUE(s$want_blob)) {
        id = as.character(s$sid)
        build = function(which) pileup_blob(pileup_serialise(
          s, s$ref_seq, js$tumour[[which]][[id]], if (n_ok) js$normal[[which]][[id]] else NULL,
          v = if (keyed && which != "plain") 2L else 1L))
        mine = if (!is.null(models)) models$by[[s$key]] else NULL
        fresh = setdiff(mine, names(genes))
        gcost = sum(nchar(gene_json[fresh]))
        b64 = build("main"); dropped = FALSE
        # Too big with the calls: the reads without them, said so per sample, before counts only
        if (bytes + nchar(b64) + gcost > max_bytes && any(with_calls)) { b64 = build("budget"); dropped = TRUE }
        cost = nchar(b64) + gcost
        if (bytes + cost <= max_bytes) {
          blobs[s$key] = b64; bytes = bytes + cost; blob = 1L
          genes[fresh] = gene_json[fresh]
          if (length(mine) > 0) gene_by[[s$key]] = mine
          if (keyed) {
            M$bytes = M$bytes + nchar(b64) - nchar(build("plain"))
            if (any(vapply(states, identical, logical(1), "error"))) M$n_error_views = M$n_error_views + 1L
            if (dropped) M$n_dropped = M$n_dropped + 1L
            else if (any(with_calls)) {
              got = 0
              for (p in smp[with_calls]) {
                cc = p$counts[sid == s$sid]
                got = got + sum(cc$N)
                M$calls = add_n(M$calls, setNames(as.numeric(cc$N), cc$code))
              }
              # A window read for calls that holds none (no CpG in it, "mods":{}) is not a view carrying calls
              if (got > 0) M$views = M$views + 1L
            }
          }
        } else n_over = n_over + 1L
      }
      index[[s$key]] = c(1, z(t$dp), z(t$ref), z(t$alt), z(t$alt_fwd), z(t$alt_rev),
                         z(t$alt_hp1), z(t$alt_hp2), z(t$alt_hp0),
                         if (n_ok) z(n$dp) else NA, if (n_ok) z(n$alt) else NA, s$rep, blob)
    }
  }
  secs = as.numeric(difftime(Sys.time(), t0, units = "secs"))
  mods = pileup_mods_status(mods_pre, mods_flag, probes, codes, M, length(blobs))

  ok = vapply(index, function(v) v[1] == 1, logical(1))
  # Read evidence against the caller's VAF: far apart on many variants means a misplaced window, not biology
  frac = vapply(index, function(v) if (v[1] == 1 && v[2] >= 10) v[4] / v[2] else NA_real_, numeric(1))
  cmp = !is.na(frac) & !is.na(sites$vaf)
  n_disagree = sum(abs(frac[cmp] - sites$vaf[cmp]) > PILEUP_VAF_DISAGREE)
  message(sprintf("Read views: %d of %d variants extracted, %d embedded (%.0f kB) in %.0f s; methylation %s%s%s",
                  sum(ok), nrow(sites), length(blobs), bytes / 1024, secs, mods$status,
                  if (identical(mods$status, "ok")) sprintf(" (%d views, %.0f kB)", mods$views, mods$bytes / 1024)
                  else if (!is.null(mods$reason)) paste0(" (", mods$reason, ")") else "",
                  if (length(failures) > 0) paste0("; failures: ", paste(unique(failures), collapse = " | ")) else ""))
  list(status = "ok", reason = NULL, index = index, blobs = blobs,
       meta = list(window = window, max_reads = max_reads, mode = mode, has_normal = has_normal,
                   max_mb = max_bytes / 1024^2),
       genes = list(status = if (is.null(tx_all)) "no_asset" else "ok", tx = genes, by = gene_by,
                    source = if (!is.null(tx_all)) attr(tx_all, "source") else NULL),
       mods = mods,
       stats = list(n_slim = n_selected, n_sites = nrow(sites), n_ok = sum(ok), n_failed = sum(!ok),
                    n_blobs = length(blobs), n_over_budget = n_over, bytes = bytes, seconds = secs,
                    n_compared = sum(cmp), n_disagree = n_disagree, failures = unique(failures),
                    n_mods_dropped = mods$n_dropped, bytes_mods = mods$bytes),
       bams = bams, fasta = fasta, locate_problems = loc$problems)
}

# What PILEUP_META.mods and the footnote say about methylation. `pre` is the off/unsupported verdict reached before extraction, `flag` which alignments were read with the flags, `M` what was embedded. ok needs at least one embedded call; flags on, nothing embedded and a read that failed is "failed"; flags on, nothing embedded and nothing failed is "absent" with a reason saying why (the alignments may well carry calls), absent without a reason only when no alignment carries MM tags
pileup_mods_status = function(pre, flag, probes, codes, M, n_blobs) {
  base = list(n_dropped = M$n_dropped, bytes = M$bytes, views = M$views, n_error_views = M$n_error_views)
  if (!is.null(pre)) return(c(pre, base))
  if (!any(flag)) return(c(list(status = "absent", reason = NULL), base))
  short = c(tumour = "t", normal = "n")
  samples = lapply(names(flag)[flag], function(nm) {
    md = probes[[nm]]$mode
    if (!is.null(codes)) md = md[names(md) %in% codes]
    md
  })
  names(samples) = unname(short[names(flag)[flag]])
  calls = M$calls[intersect(PILEUP_MOD_CODES, names(M$calls))]
  calls = calls[calls > 0]
  failures = unique(M$failures)
  out = c(base, list(samples = samples, calls = calls, other = M$other, unreadable = M$unreadable,
                     failures = failures,
                     # Codes asked for by name that no alignment's tags name and no view carries
                     missing = setdiff(codes, c(names(calls), unlist(lapply(samples, names))))))
  if (length(calls) > 0) return(c(list(status = "ok", reason = NULL), out))
  if (length(failures) > 0) return(c(list(status = "failed", reason = paste(failures, collapse = "; ")), out))
  why = if (n_blobs == 0) "no read view is embedded"
        else if (M$n_dropped > 0 && M$views == 0) "the size budget left no room for them"
        else if (!is.null(codes)) sprintf("none of the codes asked for (%s) fall in the embedded views",
                                          paste(names(PILEUP_MOD_CODES)[PILEUP_MOD_CODES %in% codes], collapse = ", "))
        else "none fall in the embedded views"
  c(list(status = "absent", reason = why), out)
}

# ---- emission -----------------------------------------------------------------

# PILEUP_META.mods, with its leading comma: {status:"ok",samples:{t:{m:"?",h:"?"},n:{m:"?"}},calls:{m:183402,h:183402},views:640} (samples: the tag mode per code of each alignment read with the flags; calls: embedded calls per code; views: embedded views carrying calls), or {status:"absent"|"unsupported"|"off"|"failed",reason:"..."|null}
pileup_mods_meta = function(M) {
  if (is.null(M)) return("")
  if (identical(M$status, "ok")) {
    smp = vapply(names(M$samples), function(k) {
      md = M$samples[[k]]
      sprintf("%s:{%s}", k, if (length(md) > 0) paste0(names(md), ":", js_quote(md), collapse = ",") else "")
    }, character(1))
    return(sprintf(',mods:{status:"ok",samples:{%s},calls:{%s},views:%d}', paste(smp, collapse = ","),
                   paste0(names(M$calls), ":", js_num(M$calls), collapse = ","), as.integer(M$views)))
  }
  sprintf(",mods:{status:%s,reason:%s}", js_quote(M$status),
          if (is.null(M$reason)) "null" else js_quote(pileup_clean_err(M$reason)))
}

# window.PILEUP_META / PILEUP_INDEX and the inert blob element (see assets/js/pileup.js for the reader)
pileup_scripts = function(P) {
  num = function(v) paste(ifelse(is.na(v), "null", format(v, scientific = FALSE, trim = TRUE)), collapse = ",")
  idx = paste0(js_quote(names(P$index)), ":[", vapply(P$index, num, character(1)), "]", collapse = ",")
  meta = sprintf('{v:1,window:%d,maxReads:%d,mode:%s,hasNormal:%s,fields:%s%s}',
                 P$meta$window, P$meta$max_reads, js_quote(P$meta$mode),
                 if (isTRUE(P$meta$has_normal)) "true" else "false", js_vec(PILEUP_INDEX_FIELDS),
                 pileup_mods_meta(P$mods))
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

# The footnote's methylation sentences: what is embedded, or why nothing is. A failure is never worded so it could read as unmethylated
pileup_mods_note = function(M) {
  if (is.null(M)) return(NULL)
  n = function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
  and = function(x) if (length(x) <= 1) x else paste(paste(x[-length(x)], collapse = ", "), "and", x[length(x)])
  name = function(codes) names(PILEUP_MOD_CODES)[match(codes, PILEUP_MOD_CODES)]
  warn = function(...) tags$span(class = "table-footnote__warn", paste0(...))
  views = function(k) paste(n(k), if (k == 1) "view" else "views")
  times = intToUtf8(215L)   # the multiplication sign, kept out of the source as a literal
  switch(M$status,
    off = "Methylation calls are not embedded (--pileup-mods none).",
    absent = if (is.null(M$reason)) "The alignments carry no methylation calls (MM/ML tags), so none are shown."
             else paste0("No methylation calls are embedded: ", M$reason, "."),
    ok = {
      kb = M$bytes / 1024
      left = c(if (length(M$other) > 0)
                 sprintf("other modification codes (%s)", paste(sprintf("%s %s %s",
                   ifelse(grepl("^[0-9]+$", names(M$other)), paste("ChEBI", names(M$other)), names(M$other)),
                   times, n(M$other)), collapse = ", ")),
               if (M$unreadable > 0) sprintf("%s unreadable annotations", n(M$unreadable)))
      tagList(
        sprintf("Methylation calls are embedded per read as the basecaller wrote them (MM/ML tags; %s on these alignments), probability rounded to ten bins, on %s; they add %s kB.",
                and(name(names(M$calls))), views(M$views), n(if (kb < 10) round(kb, 1) else round(kb))),
        if (M$n_dropped > 0) sprintf("%s %s reads but not methylation (size budget).", views(M$n_dropped),
                                     if (M$n_dropped == 1) "carries" else "carry"),
        if (length(left) > 0) paste0(toupper(substring(and(left), 1, 1)), substring(and(left), 2), " were left out."),
        if (length(M$missing) > 0) sprintf("%s %s asked for; the alignments carry none.", and(name(M$missing)),
                                          if (length(M$missing) > 1) "were" else "was"),
        if (M$n_error_views > 0)
          warn(sprintf("Methylation calls could not be read for %s (%s); there, no mark is not the same as unmethylated.",
                       views(M$n_error_views), paste(M$failures, collapse = "; "))))
    },
    warn("Methylation calls could not be read (", M$reason, "); this is not the same as unmethylated."))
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
      pileup_mods_note(P$mods),
      # e.g. a normal named for another sample, ignored: the views are then tumour-only, and the reader must know why
      if (length(P$locate_problems) > 0) tags$span(class = "table-footnote__warn",
        paste0("Alignments not used: ", paste(P$locate_problems, collapse = "; "), ".")),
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
      "haplotype, differences from the reference and, where the alignments carry them, its methylation calls (unless rendered with ",
      tags$code("--pileup-mods none"), "). Read names and base qualities are not embedded, but",
      "the flanking sequence can reveal germline variants. Render with ", tags$code("--pileup none"), " to leave them out."
    )
  )
}
