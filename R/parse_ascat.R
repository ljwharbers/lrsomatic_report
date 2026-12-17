suppressPackageStartupMessages({
  library(data.table)
})

# A tab-separated ASCAT/Wakhan table with lower-cased names, or NULL when absent, unreadable,
# 0 bytes (fread only warns and returns a column-less table) or lacking a `required` column
.read_ascat_table = function(path, required = character(0), lower = TRUE) {
  if (is.null(path) || !file.exists(path)) return(NULL)
  dt = tryCatch(suppressWarnings(fread(path, sep = "\t", header = TRUE)), error = function(e) {
    message("Cannot read ", path, ": ", conditionMessage(e)); NULL })
  if (is.null(dt) || ncol(dt) == 0) return(NULL)
  if (lower) setnames(dt, tolower(names(dt)))
  miss = setdiff(required, names(dt))
  if (length(miss) > 0) {
    message("Ignoring ", path, ": no ", paste(miss, collapse = ", "), " column")
    return(NULL)
  }
  dt
}

# Parse ASCAT raw segments (segments_raw.txt)
parse_ascat_segments = function(segments_file) {
  dt = .read_ascat_table(segments_file, c("chr", "startpos", "endpos", "naraw", "nbraw"))
  if (is.null(dt)) return(NULL)

  # Add chr prefix if missing
  dt[, chr := ensure_chr_prefix(as.character(chr))]

  # Column names after tolower(): naraw, nbraw
  dt[, total_cn := pmin(naraw + nbraw, 4)]
  dt[, major_cn := pmin(naraw, 4)]
  dt[, minor_cn := pmin(nbraw, 4)]

  dt
}

# The genome circos's copy-number ring from the copy-number section's own segments (the source
# the overview and the gene-level calls use), capped at 4 like parse_ascat_segments();
# major/minor = the higher/lower of cn_a/cn_b (Wakhan HP1/HP2, ASCAT nMajor/nMinor). Falls back
# to `ascat_segments` (parse_ascat_segments()). list(segments, source, uncapped, rank) or NULL; `uncapped`
# (chrom, start, end, major, minor, total) only from the CN section, for the zoom (R/genome_zoom.R); `rank`
# the Wakhan profile drawn, NULL for ASCAT
circos_cn_segments = function(cna, ascat_segments = NULL) {
  s = if (!is.null(cna)) cna$segments else NULL
  if (!is.null(s) && nrow(s) > 0 && !is.null(cna$source) && !is.na(cna$source)) {
    s = as.data.table(s)[!is.na(total)]
    if (nrow(s) > 0) {
      a = if ("cn_a" %in% names(s)) suppressWarnings(as.numeric(s$cn_a)) else rep(NA_real_, nrow(s))
      b = if ("cn_b" %in% names(s)) suppressWarnings(as.numeric(s$cn_b)) else rep(NA_real_, nrow(s))
      chr = ensure_chr_prefix(as.character(s$chrom))
      rank = if (identical(cna$source, "wakhan") && length(cna$profiles) > 0) cna$profiles[[1]]$rank
      return(list(source = cna$source, rank = rank, segments = data.table(
        chr = chr, startpos = s$start, endpos = s$end,
        major_cn = pmin(pmax(a, b), 4), minor_cn = pmin(pmin(a, b), 4), total_cn = pmin(s$total, 4)),
        uncapped = data.table(chrom = chr, start = as.numeric(s$start), end = as.numeric(s$end),
                              major = pmax(a, b), minor = pmin(a, b), total = as.numeric(s$total))))
    }
  }
  if (!is.null(ascat_segments) && nrow(ascat_segments) > 0)
    return(list(source = "ascat", segments = ascat_segments))
  NULL
}

# The ASCAT tab's notice when there are no ASCAT plots. A skipped ASCAT and one that failed
# both stage nothing, so with no ASCAT file at all the wording names both
ascat_missing_note = function(outputs, cn_source = NA_character_) {
  ran = !is.null(outputs$ascat_segments) || !is.null(outputs$ascat_purityploidy)
  other = if (!is.null(cn_source) && !is.na(cn_source) && cn_source != "ascat")
            paste0(" Copy number in this report comes from ",
                   if (identical(cn_source, "wakhan")) "Wakhan" else cn_source, ".") else ""
  if (ran) return(paste0("ASCAT ran (its segments are present), but its plots were not found.", other))
  paste0("No ASCAT output for this sample: ASCAT was skipped (--skip_ascat) or produced nothing.", other)
}

# Parse ASCAT purity/ploidy file
parse_ascat_purityploidy = function(pp_file) {
  dt = .read_ascat_table(pp_file)
  # Either value NA when its column (or the whole file) is missing, never a zero-length numeric
  num = function(k) if (!is.null(dt) && nrow(dt) > 0 && k %in% names(dt))
                      round(suppressWarnings(as.numeric(dt[[k]][1])), 3) else NA_real_
  list(
    purity = num("aberrantcellfraction"),
    ploidy = num("ploidy")
  )
}

# Parse Wakhan's ranked purity/ploidy solutions table (wakhan/solutions_ranks.tsv)
parse_wakhan_solutions = function(tsv_file) {
  dt = .read_ascat_table(tsv_file, "solution_rank", lower = FALSE)
  if (is.null(dt) || nrow(dt) == 0) return(NULL)
  setorder(dt, solution_rank)
  dt
}

# ---------------------------------------------------------------------------
# Unified copy-number segments: data.table(chrom, start, end, cn_a, cn_b, total, minor,
# conf, sv_ids, conf_a, conf_b, cov_a, cov_b). cn_a/cn_b are HP1/HP2 for Wakhan and
# major/minor for ASCAT; cov_a/cov_b are Wakhan's per-haplotype median coverage (NA for
# ASCAT); coordinates as written by the tool (both are contiguous inclusive spans).
# Unlike parse_ascat_segments() nothing is capped — that one feeds the circos.
# ---------------------------------------------------------------------------

.empty_cn_segments = function() {
  data.table(chrom = character(), start = numeric(), end = numeric(),
             cn_a = numeric(), cn_b = numeric(), total = numeric(), minor = numeric(),
             conf = numeric(), sv_ids = character(), conf_a = numeric(), conf_b = numeric(),
             cov_a = numeric(), cov_b = numeric())
}

# Integer allele-specific segments from ASCAT's <id>.segments_raw.txt (nMajor/nMinor; the
# rounded nAraw/nBraw only when an older file lacks them). segments.txt is not staged.
parse_ascat_integer_segments = function(segments_file) {
  dt = .read_ascat_table(segments_file, c("chr", "startpos", "endpos"))
  if (is.null(dt)) return(NULL)
  if (!all(c("nmajor", "nminor") %in% names(dt)) && !all(c("naraw", "nbraw") %in% names(dt))) {
    message("Ignoring ", segments_file, ": neither nMajor/nMinor nor nAraw/nBraw columns")
    return(NULL)
  }
  if (nrow(dt) == 0) return(.empty_cn_segments())
  maj = if ("nmajor" %in% names(dt)) as.numeric(dt$nmajor) else round(as.numeric(dt$naraw))
  mnr = if ("nminor" %in% names(dt)) as.numeric(dt$nminor) else round(as.numeric(dt$nbraw))
  out = data.table(chrom = ensure_chr_prefix(dt$chr),
                   start = as.numeric(dt$startpos), end = as.numeric(dt$endpos),
                   cn_a = maj, cn_b = mnr)
  out[, `:=`(total = cn_a + cn_b, minor = pmin(cn_a, cn_b), conf = NA_real_,
             sv_ids = NA_character_, conf_a = NA_real_, conf_b = NA_real_,
             cov_a = NA_real_, cov_b = NA_real_)]
  out[]
}

# ASCAT <id>.metrics.txt (one row): the genome-level fields the report uses, or NULL.
# WGD is ASCAT's own call (0/1, on the fitted profile), LOH its LOH genome fraction,
# GI its genomic-instability fraction.
parse_ascat_metrics = function(metrics_file) {
  if (is.null(metrics_file) || !file.exists(metrics_file)) return(NULL)
  dt = tryCatch(fread(metrics_file, sep = "\t", header = TRUE), error = function(e) NULL)
  if (is.null(dt) || nrow(dt) == 0) return(NULL)
  num = function(k) if (k %in% names(dt)) suppressWarnings(as.numeric(dt[[k]][1])) else NA_real_
  list(wgd = num("WGD"), loh = num("LOH"), gi = num("GI"), purity = num("purity"),
       ploidy = num("ploidy"), goodness_of_fit = num("goodness_of_fit"),
       sex = if ("sex" %in% names(dt)) as.character(dt$sex[1]) else NA_character_)
}

# Read a Wakhan BED whose header is the LAST leading `#` line (the ones above it are a
# prose legend), with the `#` stripped. NULL when the file is absent.
read_hash_header_table = function(path) {
  if (is.null(path) || !file.exists(path)) return(NULL)
  con = file(path, "r")
  on.exit(close(con))
  hdr = character(0)
  n_hash = 0L
  repeat {
    l = readLines(con, n = 1, warn = FALSE)
    if (length(l) == 0 || !startsWith(l, "#")) break
    hdr = l
    n_hash = n_hash + 1L
  }
  if (length(hdr) == 0) return(NULL)
  cols = trimws(strsplit(sub("^#\\s*", "", hdr), "\t", fixed = TRUE)[[1]])
  dt = tryCatch(fread(path, skip = n_hash, header = FALSE, sep = "\t", fill = TRUE,
                      colClasses = "character"),
                error = function(e) data.table())
  if (nrow(dt) == 0) {
    dt = as.data.table(setNames(replicate(length(cols), character(), simplify = FALSE), cols))
    return(dt)
  }
  # A trailing empty svs_breakpoints_ids column may be dropped or kept by fread
  if (ncol(dt) > length(cols)) dt = dt[, seq_along(cols), with = FALSE]
  if (ncol(dt) < length(cols)) for (k in seq(ncol(dt) + 1L, length(cols))) dt[, (paste0("V", k)) := NA_character_]
  setnames(dt, cols)
  dt
}

# Wakhan solution_*/integer_profile.bed -> unified segments (cn_a = HP1, cn_b = HP2;
# conf = the lower of the two haplotype confidences)
parse_wakhan_integer_profile = function(path) {
  dt = read_hash_header_table(path)
  if (is.null(dt)) return(NULL)
  if (nrow(dt) == 0) return(.empty_cn_segments())
  num = function(k) if (k %in% names(dt)) suppressWarnings(as.numeric(dt[[k]])) else NA_real_
  out = data.table(chrom = ensure_chr_prefix(dt$chr), start = num("start"), end = num("end"),
                   cn_a = num("hp1_copynumber_state"), cn_b = num("hp2_copynumber_state"))
  out[, `:=`(total = cn_a + cn_b, minor = pmin(cn_a, cn_b))]
  out[, conf_a := num("hp1_confidence")]
  out[, conf_b := num("hp2_confidence")]
  out[, conf := pmin(conf_a, conf_b)]
  sv = if ("svs_breakpoints_ids" %in% names(dt)) as.character(dt$svs_breakpoints_ids) else NA_character_
  sv[!is.na(sv) & !nzchar(sv)] = NA_character_
  out[, sv_ids := sv]
  cc = resolve_columns(dt, list(cov_a = c("hp1_coverage", "coverage_hp1"), cov_b = c("hp2_coverage", "coverage_hp2")))
  out[, `:=`(cov_a = num(cc[["cov_a"]]), cov_b = num(cc[["cov_b"]]))]
  setcolorder(out, names(.empty_cn_segments()))
  out[]
}

# Wakhan solution_*/bed_output/<id>_<repo>_copynumbers_segments_HP_{1,2}.bed (the layout
# of Wakhan builds that write no integer_profile.bed) -> the same unified segments. One file
# per haplotype, identical boundaries; `copynumber_state` is the haplotype's CN and
# `coverage` its median coverage (cov_a/cov_b).
parse_wakhan_hp_segments = function(hp1_path, hp2_path) {
  a = read_hash_header_table(hp1_path); b = read_hash_header_table(hp2_path)
  if (is.null(a) || is.null(b)) return(NULL)
  if (nrow(a) == 0 || nrow(b) == 0) return(.empty_cn_segments())
  num = function(dt, k) if (k %in% names(dt)) suppressWarnings(as.numeric(dt[[k]])) else NA_real_
  side = function(dt, s) data.table(chrom = ensure_chr_prefix(dt$chr), start = num(dt, "start"),
                                    end = num(dt, "end"), cn = num(dt, "copynumber_state"),
                                    conf = num(dt, "confidence"), cov = num(dt, "coverage"),
                                    sv = as.character(if ("svs_breakpoints_ids" %in% names(dt)) dt$svs_breakpoints_ids else NA))
  m = merge(side(a), side(b), by = c("chrom", "start", "end"), suffixes = c("_a", "_b"))
  if (nrow(m) != nrow(a) || nrow(m) != nrow(b))
    message("Wakhan HP_1/HP_2 segment boundaries differ; ", nrow(m), " shared segments kept")
  out = m[, .(chrom, start, end, cn_a = cn_a, cn_b = cn_b, total = cn_a + cn_b,
              minor = pmin(cn_a, cn_b), conf = pmin(conf_a, conf_b),
              sv_ids = fifelse(sv_a %in% c("", "[]"), NA_character_, sv_a),
              conf_a, conf_b, cov_a, cov_b)]
  setorder(out, chrom, start)
  out[]
}

# Wakhan solution_*/genes/genes_copynumber_states.bed -> list(genes, n_dropped). Rows whose
# haplotype state exceeds `max_cn` are artefacts (state 394 with ~3300x "adjusted
# coverage" on P15) and are dropped and counted. NULL when the file is absent.
parse_wakhan_genes = function(path, max_cn = 100) {
  dt = read_hash_header_table(path)
  if (is.null(dt)) return(NULL)
  empty = data.table(chrom = character(), start = numeric(), end = numeric(),
                     gene = character(), hp1_state = numeric(), hp2_state = numeric(),
                     cov_a = numeric(), cov_b = numeric(), total = numeric(), minor = numeric())
  if (nrow(dt) == 0) return(list(genes = empty, n_dropped = 0L))
  cn = resolve_columns(dt, list(hp1 = c("hp1_state", "copynumber_state_hp1"),
                                hp2 = c("hp2_state", "copynumber_state_hp2"),
                                cov_a = c("actual_coverage_hp1", "coverage_hp1"),
                                cov_b = c("actual_coverage_hp2", "coverage_hp2")))
  num = function(k) if (!is.na(k)) suppressWarnings(as.numeric(dt[[k]])) else rep(NA_real_, nrow(dt))
  out = data.table(chrom = ensure_chr_prefix(dt$chr), start = as.numeric(dt$start),
                   end = as.numeric(dt$end), gene = as.character(dt$gene),
                   hp1_state = num(cn[["hp1"]]), hp2_state = num(cn[["hp2"]]),
                   cov_a = num(cn[["cov_a"]]), cov_b = num(cn[["cov_b"]]))
  bad = is.na(out$hp1_state) | is.na(out$hp2_state) |
        out$hp1_state > max_cn | out$hp2_state > max_cn
  out = out[!bad]
  out[, `:=`(total = hp1_state + hp2_state, minor = pmin(hp1_state, hp2_state))]
  list(genes = out, n_dropped = sum(bad))
}

# SAVANA <id>_fitted_purity_ploidy.tsv / <id>_ranked_solutions.tsv (purity ploidy distance rank)
# -> data.table(purity, ploidy, rank), best rank first; rank = row order when the column is
# absent. NULL when absent, unreadable or without purity/ploidy columns
parse_savana_solutions = function(path) {
  dt = .read_ascat_table(path, c("purity", "ploidy"))
  if (is.null(dt) || nrow(dt) == 0) return(NULL)
  num = function(x) suppressWarnings(as.numeric(x))
  out = data.table(purity = num(dt$purity), ploidy = num(dt$ploidy),
                   rank = if ("rank" %in% names(dt)) as.integer(num(dt$rank)) else seq_len(nrow(dt)))
  setorder(out, rank, na.last = TRUE)
  out[]
}

# SAVANA's rank-1 fit (the first row of parse_savana_solutions()) as list(purity, ploidy), or NULL
parse_savana_purity = function(path) {
  s = parse_savana_solutions(path)
  if (is.null(s)) return(NULL)
  list(purity = s$purity[1], ploidy = s$ploidy[1])
}

# SAVANA <id>_segmented_absolute_copy_number.tsv -> data.table(chrom, start, end, total, minor):
# copyNumber is fractional; minor is NA where minorAlleleCopyNumber is empty or the file (the
# 8-column form) has no such column. NULL when absent, empty or lacking a required column
parse_savana_segments = function(path) {
  dt = .read_ascat_table(path, lower = FALSE)
  if (is.null(dt)) return(NULL)
  cc = resolve_columns(dt, list(chrom = c("chromosome", "chrom", "chr"), start = "start", end = "end",
                                total = "copyNumber", minor = "minorAlleleCopyNumber"))
  if (anyNA(cc[c("chrom", "start", "end", "total")])) {
    message("Ignoring ", path, ": no chromosome/start/end/copyNumber columns")
    return(NULL)
  }
  if (nrow(dt) == 0) return(NULL)
  num = function(k) if (!is.na(k)) suppressWarnings(as.numeric(dt[[k]])) else rep(NA_real_, nrow(dt))
  data.table(chrom = ensure_chr_prefix(dt[[cc[["chrom"]]]]), start = num(cc[["start"]]),
             end = num(cc[["end"]]), total = num(cc[["total"]]), minor = num(cc[["minor"]]))
}

# A file inside one ranked Wakhan solution. Literal file.path() lookups, never a listing:
# solution_rank_<n> may itself be a symlinked directory (which recursive listing skips),
# and in the pipeline-staged layout only individual symlinked files exist. Tries
# solution_rank_<n> (0.5), solution_<n> (0.4.x), then repository_name (the real dir).
locate_wakhan_solution_file = function(wakhan_dir, rank, repository_name = NULL, relpath) {
  if (is.null(wakhan_dir) || is.na(wakhan_dir)) return(NULL)
  dirs = c(paste0("solution_rank_", rank), paste0("solution_", rank),
           if (!is.null(repository_name) && !is.na(repository_name)) repository_name)
  cand = file.path(wakhan_dir, dirs, relpath)
  hit = cand[file.exists(cand)]
  if (length(hit) > 0) hit[1] else NULL
}

