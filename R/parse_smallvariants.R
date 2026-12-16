suppressPackageStartupMessages({
  library(data.table)
})

# INFO/CALLER values that denote a somatic caller (the merged VEP VCF is mostly germline records); ClairS is "clairs" or "clairs-to"
SOMATIC_CALLERS = c("clairs", "clairs-to", "clairsto", "deepsomatic")
# FILTER values of a record a caller did not reject
PASS_FILTERS = c("PASS", ".")

# Whether a VCF header declares INFO/CALLER, i.e. the file is a merged multi-caller VCF
has_caller_header = function(hdr) any(startsWith(hdr, "##INFO=<ID=CALLER,"))

# INFO/CALLER of each record as written, NA where absent; matched as a whole key, so SOMATIC_CALLER= does not count
# Copies only the match: a CSQ INFO is kilobytes, and splitting 5.4M of them set the render's memory peak (21.6 GB on COLO829-ONT, 12.0 GB now)
vcf_info_caller = function(info) {
  m = regexpr("(?<![^;])CALLER=[^;]*", info, perl = TRUE)
  out = rep(NA_character_, length(info))
  hit = !is.na(m) & m > 0L
  out[hit] = substring(regmatches(info, m), 8L)
  out[!is.na(out) & !nzchar(out)] = NA_character_
  out
}

is_somatic_caller = function(caller) tolower(caller) %in% SOMATIC_CALLERS

# Records of a merged VCF that parse_vep_vcf() and parse_caller_vcf() both keep: not rejected, and written by a somatic caller
is_somatic_record = function(filter, caller) filter %in% PASS_FILTERS & is_somatic_caller(caller)

# Derive dbsnp/cosmic columns from VEP's Existing_variation list
derive_dbsnp_cosmic = function(dt) {
  dt[, dbsnp := sub("(rs[0-9]+).*", "\\1", existing)]
  dt[!grepl("^rs", dbsnp, perl = TRUE), dbsnp := NA_character_]

  dt[, cosmic := sub(".*(COS[VM][0-9]+).*", "\\1", existing)]
  dt[!grepl("^COS", cosmic, perl = TRUE), cosmic := NA_character_]
  dt
}

# Report columns fed by VEP plugins or optional cache data, and the CSQ/Extra fields that can supply each (first present wins). Built-in SIFT/PolyPhen carry class and score in one field, `deleterious(0.01)`; the PolyPhen_SIFT plugin (T2T, whose cache has neither) splits them. humVar, not humDiv: it is what VEP's built-in PolyPhen reports
VEP_ANNOTATION_FIELDS = list(
  sift           = c("SIFT", "SIFT_pred"),
  sift_score     = c("SIFT", "SIFT_score"),
  polyphen       = c("PolyPhen", "PolyPhen_humvar_pred"),
  polyphen_score = c("PolyPhen", "PolyPhen_humvar_score"),
  am_class       = "am_class",
  am_score       = "am_pathogenicity",
  clinvar        = c("ClinVar_CLNSIG", "CLIN_SIG"),
  clinvar_id     = "ClinVar",
  cadd           = "CADD_PHRED",
  revel          = "REVEL",
  eve_class      = "EVE_CLASS",
  eve_score      = "EVE_SCORE",
  # Transcript-level notation (VEP --hgvs / --numbers / --mane). exon_n, intron_n and the three mane_* are working columns: build_variant_table() folds the first two into `exon`, and the mane_* into the display column `mane` (mane_label()), which also chooses the row. MANE holds the type (MANE_Select / MANE_Plus_Clinical), the other two the RefSeq id of a transcript of that type; a CHM13 run declares all three and fills none
  hgvsc          = "HGVSc",
  exon_n         = "EXON",
  intron_n       = "INTRON",
  mane_type      = "MANE",
  mane_select    = "MANE_SELECT",
  mane_plus      = "MANE_PLUS_CLINICAL"
)
VEP_SCORE_COLUMNS = c("sift_score", "polyphen_score", "am_score", "cadd", "revel", "eve_score")

# Annotation sources as the footnote names them, with the report columns each feeds
VEP_ANNOTATION_GROUPS = list(
  SIFT          = c("sift", "sift_score"),
  PolyPhen      = c("polyphen", "polyphen_score"),
  AlphaMissense = c("am_class", "am_score"),
  ClinVar       = c("clinvar", "clinvar_id"),
  CADD          = "cadd",
  REVEL         = "revel",
  EVE           = c("eve_class", "eve_score"),
  dbSNP         = "dbsnp",
  COSMIC        = "cosmic",
  "HGVS c. notation"    = "hgvsc",
  "Exon/intron numbers" = c("exon_n", "intron_n"),
  "MANE"                = c("mane_type", "mane_select", "mane_plus")
)

# Prediction classes tinted in the table; low-confidence and "possibly" calls stay plain
PATHOGENIC_CLASSES = c("deleterious", "probably_damaging", "pathogenic", "likely_pathogenic",
                       "Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic")

# Which source field supplies each annotation column given the fields a file declares; NA where none does
resolve_vep_fields = function(available) {
  vapply(VEP_ANNOTATION_FIELDS, function(cands) {
    hit = cands[cands %in% available]
    if (length(hit)) hit[1] else NA_character_
  }, character(1))
}

# Whether the VEP cache carried dbSNP/COSMIC IDs, from the header (`##VEP=... dbSNP="156"` in a VCF, `## dbSNP version 156` in text output); NA when the header says nothing either way. The text scan is anchored at line start: every VEP text header describes its own Extra keys, and `## CLIN_SIG : ClinVar clinical significance of the dbSNP variant` matched an unanchored "dbSNP", which kept a permanently empty dbsnp column on every T2T text report
vep_cache_sources = function(header_lines) {
  vep_line = grep("^##VEP=", header_lines, value = TRUE)
  is_text  = any(grepl("^## ENSEMBL VARIANT EFFECT PREDICTOR", header_lines))
  if (length(vep_line) == 0 && !is_text) return(c(dbsnp = NA, cosmic = NA))
  said = function(key) {
    if (length(vep_line)) grepl(paste0("\\b", key, "[= ]"), vep_line[1])
    else any(grepl(paste0("^## ", key, "[ =]"), header_lines))
  }
  c(dbsnp = said("dbSNP"), cosmic = said("COSMIC"))
}

# Attach the annotation columns a file declares. `get_field(name)` returns that CSQ/Extra field as a character vector. A column whose source is not declared is not created (the plugin did not run); one declared but empty stays all NA (it ran and found nothing). The resolution is kept as attr "vep_fields" for the footnote
add_vep_annotations = function(dt, get_field, available, cache = c(dbsnp = NA, cosmic = NA)) {
  resolved = resolve_vep_fields(available)
  for (col in names(resolved)) {
    if (is.na(resolved[[col]])) next
    dt[, (col) := as.character(get_field(resolved[[col]]))]
  }
  # Built-in `deleterious(0.01)`: one field feeds both the class and the score column
  for (base in c("sift", "polyphen")) {
    sc = paste0(base, "_score")
    if (!is.na(resolved[[base]]) && identical(resolved[[base]], resolved[[sc]])) {
      raw = dt[[base]]
      dt[, (sc)   := sub("^.*\\(([^()]*)\\)\\s*$", "\\1", raw)]
      dt[, (base) := sub("\\(.*$", "", raw)]
      dt[!grepl("(", raw, fixed = TRUE), (sc) := NA_character_]
    }
  }
  for (col in intersect(names(resolved), names(dt))) {
    dt[get(col) == "", (col) := NA_character_]
  }
  # Multi-valued custom fields arrive "&"-joined, like Consequence; the facet splits on "," and the ClinVar link render splits the id cell the same way
  for (col in intersect(c("clinvar", "clinvar_id"), names(dt))) {
    dt[, (col) := gsub("&", ",", get(col), fixed = TRUE)]
  }
  for (col in intersect(VEP_SCORE_COLUMNS, names(dt))) {
    dt[, (col) := suppressWarnings(as.numeric(get(col)))]
  }
  # dbSNP/COSMIC come from the cache, not a plugin: dropped only when the header says the cache has none
  for (col in c("dbsnp", "cosmic")) {
    if (isFALSE(cache[[col]])) dt[, (col) := NULL]
    resolved[col] = if (isFALSE(cache[[col]])) NA_character_ else "Existing_variation"
  }
  setattr(dt, "vep_fields", resolved)
  dt
}

# One row per annotation source for the footnote: the columns it feeds, the CSQ fields that fed them, and whether this run had it at all
vep_annotation_summary = function(vep_fields) {
  if (is.null(vep_fields)) return(NULL)
  rbindlist(lapply(names(VEP_ANNOTATION_GROUPS), function(g) {
    cols = VEP_ANNOTATION_GROUPS[[g]]
    src  = unique(unname(vep_fields[cols]))
    src  = src[!is.na(src)]
    data.table(source = g, columns = paste(cols, collapse = ", "),
               fields = paste(src, collapse = ", "), present = length(src) > 0)
  }))
}

# Dispatch on file contents: VEP text output (#Uploaded_variation header) vs VCF with CSQ (#CHROM header)
parse_vep = function(vep_file) {
  if (is.null(vep_file) || !file.exists(vep_file)) return(NULL)

  con = gzfile(vep_file, "rb")
  is_vcf = FALSE
  repeat {
    line = readLines(con, n = 1, warn = FALSE)
    if (length(line) == 0) break
    if (startsWith(line, "#Uploaded_variation")) break
    if (startsWith(line, "#CHROM")) { is_vcf = TRUE; break }
  }
  close(con)

  if (is_vcf) parse_vep_vcf(vep_file) else parse_vep_text(vep_file)
}

# The ALT of a multi-allelic variant_id ("chr1_100_A/C/G") that VEP's Allele column names. Allele is VEP-trimmed when every allele shares the first base (AT/A/ATT -> T/-/TT), so it is matched in that trimmed form first - verbatim first would read A/AA/AAA's "AA" as the first ALT - then verbatim; the last ALT when neither matches
vep_pick_alt = function(variant_id, allele) {
  vapply(seq_along(variant_id), function(i) {
    al  = strsplit(sub("^.+_[0-9]+_", "", variant_id[i]), "/", fixed = TRUE)[[1]]
    alt = al[-1]
    hit = NA_integer_
    if (length(unique(substr(al, 1L, 1L))) == 1L) {
      trimmed = substr(alt, 2L, nchar(alt))
      trimmed[!nzchar(trimmed)] = "-"
      hit = match(allele[i], trimmed)
    }
    if (is.na(hit)) hit = match(allele[i], alt)
    if (is.na(hit)) alt[length(alt)] else alt[hit]
  }, character(1), USE.NAMES = FALSE)
}

# Parse VEP default text output (tab-delimited, not a VCF); one row per consequence per variant
parse_vep_text = function(vep_file) {
  if (is.null(vep_file) || !file.exists(vep_file)) return(NULL)

  # Count meta-lines (start with ##) to find the column-header line
  con = gzfile(vep_file, "rb")
  skip_n = 0L
  hdr = character(0)
  repeat {
    line = readLines(con, n = 1, warn = FALSE)
    if (length(line) == 0) break
    if (startsWith(line, "#Uploaded_variation")) break
    hdr = c(hdr, line)
    skip_n = skip_n + 1L
  }
  close(con)

  dt = tryCatch(
    fread(vep_file, skip = skip_n, sep = "\t", header = TRUE,
          col.names = function(x) gsub("^#", "", x)),
    error = function(e) {
      message("Failed to parse VEP file: ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(dt) || nrow(dt) == 0) return(NULL)

  setnames(dt, old = "Uploaded_variation", new = "variant_id", skip_absent = TRUE)
  setnames(dt, old = "Gene",              new = "gene_id",     skip_absent = TRUE)
  setnames(dt, old = "Consequence",       new = "consequence", skip_absent = TRUE)

  # Coordinates and alleles both from variant_id where it has the canonical shape; Location is off by one for dash-form insertions, so it is only the fallback
  vid = "^.+_[0-9]+_[^_]+/[^_]+$"
  dt[, from_vid := grepl(vid, variant_id)]

  dt[, chrom := ifelse(from_vid, sub("_[0-9]+_[^_]+$", "", variant_id),
                                 sub(":.*", "", Location))]
  dt[, pos   := as.integer(ifelse(from_vid, sub(".*_([0-9]+)_[^_]+$", "\\1", variant_id),
                                            sub(".*:(\\d+).*", "\\1", Location)))]
  dt[, chrom := ensure_chr_prefix(chrom)]

  # Alleles from variant_id only where the coordinates came from it: an rsID names none, so alt is VEP's Allele there and ref is unknown
  dt[, ref := ifelse(from_vid, sub(".*_([^/]+)/.*", "\\1", variant_id), NA_character_)]
  dt[, alt := ifelse(from_vid, sub(".*/", "", variant_id),
                     if ("Allele" %in% names(dt)) as.character(Allele) else NA_character_)]
  # Multi-allelic chr1_100_A/C/G: one row per ALT, the one its Allele names (last ALT when none matches)
  multi = which(dt$from_vid & grepl("/[^/]*/", dt$variant_id))
  if (length(multi) > 0 && "Allele" %in% names(dt)) {
    set(dt, multi, "alt", vep_pick_alt(dt$variant_id[multi], as.character(dt$Allele[multi])))
  }

  # Extra keys the file declares (`## KEY : description` header lines), plus any annotation key actually present in a row, for files whose header omits them
  cands    = unique(unlist(VEP_ANNOTATION_FIELDS, use.names = FALSE))
  declared = sub("^## (\\S+) : .*$", "\\1", grep("^## \\S+ : ", hdr, value = TRUE))

  # One alternation pass over Extra, only for keys the header did not already declare, and the matches are extracted only from the rows that hit: one grepl() per key was 8.8 s of every render at 171k rows, this is 0.8 s
  unseen   = setdiff(cands, declared)
  observed = character(0)
  if (length(unseen) > 0) {
    xtr = as.character(dt$Extra)
    xtr[is.na(xtr)] = ""
    pat = paste0("(?:^|;)(", paste(unseen, collapse = "|"), ")=")
    hit = grepl(pat, xtr, perl = TRUE)
    if (any(hit)) {
      hits = unlist(regmatches(xtr[hit], gregexpr(pat, xtr[hit], perl = TRUE)), use.names = FALSE)
      observed = intersect(unseen, unique(sub("^;?(.*)=$", "\\1", hits)))
    }
  }
  available = union(declared, observed)

  # Parse the VEP Extra key=value field in one pass
  ex = extract_extra_keys(dt$Extra, unique(c("SYMBOL", "IMPACT", "HGVSp", "CANONICAL", "VARIANT_CLASS",
                                             intersect(cands, available))))
  # SNV or not where ref is unknown (rsID rows), for small_variant_is_snv(): VEP's own VARIANT_CLASS (--variant_class) when present, else a single-position Location with a one-base allele is an SNV and any other allele is not (VEP gives an insertion a two-position Location, a deletion the allele "-"); NA when neither says. NA on every row whose ref/alt came from variant_id, which classify themselves
  loc     = if ("Location" %in% names(dt)) as.character(dt$Location) else rep(NA_character_, nrow(dt))
  loc_ok  = !is.na(loc) & grepl("^[^:]+:[0-9]+(-[0-9]+)?$", loc)
  loc_one = loc_ok & !grepl("-", sub("^[^:]+:", "", loc), fixed = TRUE)
  al      = toupper(as.character(dt$alt))
  derived = fifelse(is.na(al) | !nzchar(al) | !loc_ok, NA_character_,
                    fifelse(loc_one & al %in% c("A", "C", "G", "T"), "SNV", "indel"))
  vclass  = ex$VARIANT_CLASS
  dt[, variant_class := fifelse(from_vid, NA_character_,
                                fifelse(!is.na(vclass) & nzchar(vclass), vclass, derived))]
  dt[, symbol := ex$SYMBOL]
  dt[, impact := ex$IMPACT]
  dt[, hgvsp  := ex$HGVSp]
  # Transcript identity, for the HMF section's canonical-transcript rule (R/hmf.R); Feature is a column of the text format, CANONICAL an Extra key
  dt[, feature   := if ("Feature" %in% names(dt)) as.character(Feature) else NA_character_]
  dt[feature %in% c("", "-"), feature := NA_character_]
  dt[, canonical := ex$CANONICAL]

  # Existing_variation is a column of the text format, never an Extra key; reading it from Extra left it - and so dbsnp/cosmic - empty on every text report
  dt[, existing := if ("Existing_variation" %in% names(dt)) as.character(Existing_variation)
                   else NA_character_]
  dt[existing %in% c("", "-"), existing := NA_character_]

  # dbSNP / COSMIC IDs, derived from Existing_variation
  dt = derive_dbsnp_cosmic(dt)
  dt = add_vep_annotations(dt, function(nm) ex[[nm]], available, vep_cache_sources(hdr))

  # No per-variant caller in the text format; kept for contract parity with parse_vep_vcf()
  dt[, caller := NA_character_]

  # Record identity for parity with parse_vep_vcf(): VEP's own Uploaded_variation name, never a caller ID
  dt[, id := variant_id]

  # chrom/pos/ref/alt are in VEP notation (indels shifted, possibly dash-form); see coord_space in build_variant_table()
  dt[, coord_space := "vep"]

  dt
}

# Parse a VCF with VEP CSQ annotation; same column contract as parse_vep_text()
# `sv = TRUE` (build_sv_table_from_vep()): every FILTER kept, collapsed per ID, as two symbolic SVs can share CHROM/POS/REF/ALT
parse_vep_vcf = function(vep_file, sv = FALSE) {
  if (is.null(vep_file) || !file.exists(vep_file)) return(NULL)

  # Skip header to #CHROM, capturing the CSQ field order (the last CSQ line's) and whether a CALLER tag exists
  hdr = read_vcf_header(vep_file)
  skip_n = length(hdr) - 1L
  csq_format = NULL
  for (line in hdr[startsWith(hdr, "##INFO=<ID=CSQ")]) {
    m = regmatches(line, regexpr("Format: [^\"]+", line))
    if (length(m) > 0) csq_format = strsplit(sub("^Format: ", "", m), "|", fixed = TRUE)[[1]]
  }
  has_caller_info = has_caller_header(hdr)

  if (is.null(csq_format)) {
    message("Failed to parse VEP VCF: no CSQ Format found in header")
    return(NULL)
  }
  if (!startsWith(hdr[length(hdr)], "#CHROM")) {
    message("Failed to parse VEP VCF: no #CHROM header line")
    return(NULL)
  }

  dt = tryCatch(
    fread(vep_file, skip = skip_n + 1L, sep = "\t", header = FALSE, select = 1:8,
          col.names = c("CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO")),
    error = function(e) {
      message("Failed to parse VEP VCF: ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(dt) || nrow(dt) == 0) return(NULL)

  # Drop records the callers themselves rejected (RefCall / LowQual / GERMLINE).
  if (!sv) dt = dt[FILTER %in% c("PASS", ".")]
  if (nrow(dt) == 0) return(NULL)

  # Fixed-string splits: much faster than sub() over millions of rows
  dt[, CSQ := tstrsplit(INFO, "CSQ=", fixed = TRUE, keep = 2L)[[1]]]
  dt[, CSQ := tstrsplit(CSQ,  ";",    fixed = TRUE, keep = 1L)[[1]]]

  # Keep somatic-caller records only; skipped for older VCFs with no CALLER tag at all
  if (has_caller_info) {
    dt[, caller := vcf_info_caller(INFO)]
    dt = dt[is_somatic_caller(caller)]
    if (nrow(dt) == 0) return(NULL)
  } else {
    dt[, caller := NA_character_]
  }

  # Collapse multi-caller duplicates to one row per variant before CSQ expansion; ID rides along for the SV join
  dt = dt[, .(CSQ = CSQ[1], id = ID[1],
              caller = paste(sort(unique(caller)), collapse = ",")),
          by = c("CHROM", "POS", "REF", "ALT", if (sv) "ID")]
  dt[id == ".", id := NA_character_]

  # One row per gene/transcript annotation (comma-separated CSQ entries)
  dt_long = dt[, .(csq_entry = unlist(strsplit(CSQ, ",", fixed = TRUE))),
               by = .(CHROM, POS, REF, ALT, id, caller)]
  if (nrow(dt_long) == 0) return(NULL)

  # Split each entry on "|", keeping the fields used below plus whichever annotation fields this header declares. `need` is not in CSQ order - a real GRCh38 header puts ClinVar_CLNSIG after CADD_PHRED - and names(parts) relies on tstrsplit() returning `keep` in the order asked for, not sorted
  resolved = resolve_vep_fields(csq_format)
  need = unique(c("Consequence", "IMPACT", "SYMBOL", "Gene", "HGVSp", "Existing_variation",
                  "Feature", "CANONICAL", resolved[!is.na(resolved)]))
  keep_idx = match(need, csq_format)
  ok = !is.na(keep_idx)
  # The appended "|": strsplit() drops a trailing empty field, so when the last declared fields
  # are empty in every entry (CHM13's MANE block) no row reaches their index and `keep` errors.
  # With it every declared field is present, an empty one as "" like an interior empty field
  # A record VEP could not annotate has no CSQ at all: keep its entry NA rather than paste "NA|",
  # which would put the text "NA" into the first declared field
  csq_padded = fifelse(is.na(dt_long$csq_entry), NA_character_, paste0(dt_long$csq_entry, "|"))
  parts = tstrsplit(csq_padded, "|", fixed = TRUE, fill = NA_character_,
                    keep = keep_idx[ok])
  names(parts) = need[ok]

  get_field = function(name) {
    if (is.null(parts[[name]])) rep(NA_character_, nrow(dt_long)) else parts[[name]]
  }

  dt_long[, consequence := gsub("&", ",", get_field("Consequence"))]
  dt_long[, impact      := get_field("IMPACT")]
  dt_long[, symbol      := get_field("SYMBOL")]
  dt_long[, gene_id     := get_field("Gene")]
  dt_long[, hgvsp       := get_field("HGVSp")]
  dt_long[, existing    := get_field("Existing_variation")]
  # Transcript identity, for the HMF section's canonical-transcript rule (R/hmf.R)
  dt_long[, feature     := get_field("Feature")]
  dt_long[, canonical   := get_field("CANONICAL")]

  # Blank CSQ fields are "", not NA; normalise for parity with parse_vep_text()
  for (col in c("symbol", "impact", "hgvsp", "existing", "gene_id", "caller", "feature",
                "canonical")) {
    dt_long[get(col) == "", (col) := NA_character_]
  }

  dt_long[, chrom := ensure_chr_prefix(CHROM)]
  dt_long[, pos   := as.integer(POS)]
  dt_long[, ref   := REF]
  dt_long[, alt   := ALT]

  # These are the VCF's own POS/REF/ALT (not VEP-shifted); see build_variant_table()
  dt_long[, coord_space := "vcf"]

  # dbSNP / COSMIC IDs, derived from Existing_variation
  dt_long = derive_dbsnp_cosmic(dt_long)
  dt_long = add_vep_annotations(dt_long, get_field, csq_format, vep_cache_sources(hdr))

  keep = c("chrom", "pos", "ref", "alt", "id", "symbol", "gene_id", "consequence", "impact",
           "hgvsp", "existing", "dbsnp", "cosmic", names(VEP_ANNOTATION_FIELDS),
           "caller", "coord_space", "feature", "canonical")
  out = dt_long[, intersect(keep, names(dt_long)), with = FALSE]
  setattr(out, "vep_fields", attr(dt_long, "vep_fields"))
  out
}

# Sample names that read as the normal: a name starting with normal/blood/germline/ref, or a whole `_`/`-`/`.`-delimited token normal/germline/ref/reference (P1_normal); `blood` stays prefix-only, as in a blood cancer the blood sample is the tumour
looks_like_normal = function(samples) {
  prefix = grepl("^(normal|blood|germline|ref)", samples, ignore.case = TRUE)
  token = vapply(strsplit(tolower(samples), "[_.-]+"), function(t)
    any(grepl("^(normal|germline|ref|reference)[0-9]*$", t)), logical(1))
  prefix | token
}

# Pick the sample column: one is unambiguous; else the report's sample; else the first non-normal, then the first column, each a guess that always warns
pick_sample_column = function(samples, sample_id = NULL, vcf_file = "") {
  if (length(samples) == 1L) return(1L)

  if (!is.null(sample_id) && nzchar(sample_id)) {
    i = match(sample_id, samples)
    if (!is.na(i)) return(i)
  }
  not_normal = which(!looks_like_normal(samples))
  pick = if (length(not_normal) > 0) not_normal[1] else 1L
  why = if (length(not_normal) > 0) "by name" else "although none looks like a tumour"
  warning("VCF '", vcf_file, "' has samples [", paste(samples, collapse = ", "), "] and none is named '",
          if (is.null(sample_id)) "" else sample_id, "'; reading '", samples[pick], "' ", why,
          ", not ", paste0("'", samples[-pick], "'", collapse = ", "), ".")
  pick
}

# Allele fraction from whichever FORMAT tag is present: LRSomatic renames AF/VAF per caller (STANDARDIZE_AF); AD is the last resort
allele_fraction = function(field, fields) {
  for (tag in c("AF", "VAF")) {
    if (tag %in% fields) {
      # Multi-allelic: the first value pairs with the first ALT, which is all this table joins on
      v = suppressWarnings(as.numeric(sub(",.*$", "", field(tag))))
      if (any(!is.na(v))) return(v)
    }
  }
  if ("AD" %in% fields) {
    ad = strsplit(field("AD"), ",", fixed = TRUE)
    # The first ALT over every allele's depth: on a multi-allelic record ref + first ALT is not the depth
    return(vapply(ad, function(x) {
      n = suppressWarnings(as.numeric(x))
      if (length(n) < 2L || anyNA(n) || sum(n) == 0) return(NA_real_)
      n[2] / sum(n)
    }, numeric(1)))
  }
  rep(NA_real_, length(field("GT")))
}

# Parse raw caller VCF(s) into chrom, pos, ref, alt, vaf, dp, gt, ps, caller; several paths are stacked (ClairS splits snvs/indels). `sample_id` selects the column by name so a matched VCF never reports the normal's values
parse_caller_vcf = function(vcf_file, caller_name = "unknown", sample_id = NULL) {
  if (is.null(vcf_file)) return(NULL)
  if (length(vcf_file) > 1) {
    parts = lapply(vcf_file, parse_caller_vcf, caller_name = caller_name,
                   sample_id = sample_id)
    parts = parts[!vapply(parts, is.null, logical(1))]
    return(if (length(parts) > 0) rbindlist(parts) else NULL)
  }
  if (!file.exists(vcf_file)) return(NULL)

  # Count header lines, keeping the #CHROM line itself — it carries the sample names.
  hdr = read_vcf_header(vcf_file)
  if (length(hdr) == 0 || !startsWith(hdr[length(hdr)], "#CHROM")) return(NULL)
  chrom_line = hdr[length(hdr)]
  skip_n = length(hdr) - 1L
  has_caller_tag = has_caller_header(hdr)
  has_dv  = any(startsWith(hdr, "##DeepVariant_version"))
  sources = hdr[startsWith(hdr, "##source=")]

  header  = strsplit(chrom_line, "\t", fixed = TRUE)[[1]]
  samples = if (length(header) > 9L) header[10:length(header)] else character(0)
  # Sites-only VCF: no genotypes, return NULL
  if (length(samples) == 0) return(NULL)

  sample_col = pick_sample_column(samples, sample_id, vcf_file)

  # 1:9 are the fixed VCF columns; the chosen sample sits at 9 + its index.
  col_names = c("CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
                "SAMPLE1")
  dt = tryCatch(
    fread(vcf_file, skip = skip_n + 1L, sep = "\t", header = FALSE,
          select = c(1:9, 9L + sample_col), col.names = col_names),
    error = function(e) {
      warning("Could not read VCF '", vcf_file, "': ", conditionMessage(e))
      NULL
    })
  if (is.null(dt) || nrow(dt) == 0) return(NULL)

  # A merged VCF is ~99% germline records: keep what parse_vep_vcf() keeps of it, before the FORMAT parse. Only there, as the VEP text path filters nothing
  if (has_caller_tag) {
    dt[, vcf_caller := vcf_info_caller(INFO)]
    dt = dt[is_somatic_record(FILTER, vcf_caller)]
    if (nrow(dt) == 0) return(NULL)
  }

  dt[, CHROM := ensure_chr_prefix(CHROM)]

  # Extract AF/DP/GT/PS from FORMAT + SAMPLE, format-group by format-group
  fmt_groups = unique(dt$FORMAT)
  vaf_list = rep(NA_real_,      nrow(dt))
  dp_list  = rep(NA_integer_,   nrow(dt))
  gt_list  = rep(NA_character_, nrow(dt))
  ps_list  = rep(NA_character_, nrow(dt))

  for (fmt in fmt_groups) {
    idx_rows = which(dt$FORMAT == fmt)
    fields  = strsplit(fmt, ":", fixed = TRUE)[[1]]
    split_s = strsplit(dt$SAMPLE1[idx_rows], ":", fixed = TRUE)

    # One FORMAT field, by name, across this group's rows
    field = function(name) {
      i = match(name, fields)
      if (is.na(i)) return(rep(NA_character_, length(split_s)))
      vapply(split_s, function(x) if (length(x) >= i) x[i] else NA_character_,
             character(1))
    }

    vaf_list[idx_rows] = allele_fraction(field, fields)
    dp_list[idx_rows]  = suppressWarnings(as.integer(field("DP")))
    gt_list[idx_rows]  = field("GT")
    ps_list[idx_rows]  = field("PS")
  }

  # Blank the unphased placeholders ("." PS, "/" GT) so cells render empty
  ps_list[!is.na(ps_list) & ps_list == "."] = NA_character_
  gt_list[!is.na(gt_list) & gt_list %in% c(".", "./.")] = NA_character_

  # Which caller wrote each record: INFO/CALLER when the header declares it, else a
  # DeepSomatic-only VCF (DeepVariant header, no other caller's ##source)
  vcf_caller = if (has_caller_tag) {
    tolower(dt$vcf_caller)
  } else if (has_dv && !any(grepl("clair", sources, ignore.case = TRUE))) {
    rep("deepsomatic", nrow(dt))
  } else rep(NA_character_, nrow(dt))
  # DeepSomatic writes GT 1/1 on every somatic call by convention: not a genotype, so not shown
  gt_list[vcf_caller %in% "deepsomatic"] = NA_character_

  data.table(chrom = dt$CHROM, pos = dt$POS, ref = dt$REF, alt = dt$ALT,
             vaf = vaf_list, dp = dp_list, gt = gt_list, ps = ps_list,
             caller = caller_name, vcf_caller = vcf_caller)
}

# Header-only provenance for the VCF(s) supplying VAF/DP/GT/PS (after a consensus merge the FORMAT fields need not match the `callers` column); NULL when there is nothing to describe
vaf_provenance = function(vcf_files, sample_dir = NULL, sample_id = NULL) {
  if (is.null(vcf_files) || length(vcf_files) == 0) return(NULL)
  vcf_files = vcf_files[!is.na(vcf_files) & nzchar(vcf_files)]
  if (length(vcf_files) == 0) return(NULL)

  # Paths read better relative to the sample directory the caller passed in.
  rel = function(p) sample_rel_path(p, sample_dir)

  # "##source=..." is optional colour; many VCFs carry none
  read_sources = function(p) {
    if (!file.exists(p)) return(character(0))
    hdr = read_vcf_header(p)
    sub("^##source=", "", hdr[startsWith(hdr, "##source=")])
  }

  # Which sample column parse_caller_vcf() read; named in the footnote because a wrong pick is otherwise invisible
  read_sample = function(p) {
    if (!file.exists(p)) return(NA_character_)
    hdr = read_vcf_header(p)
    line = hdr[length(hdr)]
    if (length(line) == 0 || !startsWith(line, "#CHROM")) return(NA_character_)
    header = strsplit(line, "\t", fixed = TRUE)[[1]]
    if (length(header) <= 9L) return(NA_character_)
    samples = header[10:length(header)]
    # Only worth reporting when there was a choice to get wrong.
    if (length(samples) == 1L) return(NA_character_)
    samples[suppressWarnings(pick_sample_column(samples, sample_id, p))]
  }
  chosen = unique(unlist(lapply(vcf_files, read_sample)))
  chosen = chosen[!is.na(chosen)]

  list(
    paths   = unname(vapply(vcf_files, rel, character(1))),
    sources = unique(unlist(lapply(vcf_files, read_sources))),
    sample  = chosen
  )
}

# ClairS-TO Verdict status file (<id>.verdict_status.tsv: status, purity, ploidy, purity_source,
# message; one data row). NULL when absent or unreadable; columns are read by name
parse_verdict_status = function(path) {
  if (is.null(path) || length(path) == 0 || !file.exists(path) || isTRUE(file.size(path) == 0)) return(NULL)
  dt = tryCatch(fread(path, sep = "\t", header = TRUE, colClasses = "character", na.strings = c("NA", ""),
                      quote = ""),
                error = function(e) { message("Verdict status: cannot read ", path, ": ", conditionMessage(e)); NULL })
  if (is.null(dt) || nrow(dt) == 0) return(NULL)
  setnames(dt, tolower(trimws(names(dt))))
  get1 = function(k) if (k %in% names(dt)) as.character(dt[[k]][1]) else NA_character_
  status = tolower(trimws(get1("status")))
  if (is.na(status) || !nzchar(status)) return(NULL)
  list(status = status,
       purity = suppressWarnings(as.numeric(get1("purity"))),
       ploidy = suppressWarnings(as.numeric(get1("ploidy"))),
       purity_source = tolower(trimws(get1("purity_source"))),
       message = trimws(get1("message")))
}

VERDICT_SOURCE_LABELS = c(ascat = "ASCAT", wakhan = "Wakhan", savana = "SAVANA",
                          clairsto_internal = "ClairS-TO's own estimate", none = "no estimate")

# Reader-facing sentence for a Verdict status; NULL when tagging was applied (or the status is unknown)
verdict_note = function(v) {
  if (is.null(v) || is.null(v$status)) return(NULL)
  if (identical(v$status, "skipped")) {
    msg = if (!is.na(v$message) && nzchar(v$message))
            sub("[.!]+$", "", sub("^\\[[A-Z]+\\]\\s*", "", v$message)) else "no reason recorded"
    src = if (!is.na(v$purity_source) && v$purity_source %in% names(VERDICT_SOURCE_LABELS))
            VERDICT_SOURCE_LABELS[[v$purity_source]] else if (!is.na(v$purity_source)) v$purity_source else "unknown source"
    pur = if (!is.na(v$purity)) formatC(v$purity, format = "f", digits = 2) else "unknown"
    return(paste0("ClairS-TO germline tagging (Verdict) was skipped: ", msg, "; purity ", pur, " from ", src,
                  ". Tumour-only calls likely contain many germline variants."))
  }
  if (identical(v$status, "not_run"))
    return("ClairS-TO germline tagging (Verdict) did not run for this sample, so tumour-only calls were not screened for germline variants.")
  NULL
}

# Canonical variant key joining VEP rows to VCF records: VEP reports indels at anchor + 1 with raw or dash-trimmed alleles; all forms reconcile as trimmed alleles at anchor + 1, SNVs/MNVs verbatim. `space` is "vcf" or "vep"
variant_key = function(chrom, pos, ref, alt, space = c("vcf", "vep")) {
  space = match.arg(space)
  ref = toupper(as.character(ref)); alt = toupper(as.character(alt))
  pos = as.integer(pos)

  trim = function(x) { t = substr(x, 2L, nchar(x)); ifelse(t == "", "-", t) }

  dash     = ref == "-" | alt == "-"   # already trimmed by VEP
  is_indel = dash | nchar(ref) != nchar(alt)

  # Raw allele pairs still need the anchor base dropped; dash forms are already trimmed.
  need_trim = is_indel & !dash

  # Only the VCF side needs shifting — VEP has already done it.
  key_pos = ifelse(space == "vcf" & is_indel, pos + 1L, pos)
  key_ref = ifelse(need_trim, trim(ref), ref)
  key_alt = ifelse(need_trim, trim(alt), alt)

  paste(chrom, key_pos, key_ref, key_alt, sep = "|")
}

# Identity of a small-variant row as shown in the table; the key findings' source_id and the read views (R/pileup.R, rowKey() in assets/js/pileup.js) are keyed by it
snv_row_key = function(chrom, pos, ref, alt) {
  paste0(chrom, ":", format(as.integer(pos), scientific = FALSE, trim = TRUE), ":", ref, ">", alt)
}

# parse_vep_text()'s variant_class of each row without a ref, keyed by snv_row_key(); NA for a key whose rows disagree (an rsID SNV and a one-base insertion at one position with one allele), since a table without the class cannot tell them apart. NULL when there is no such row
variant_class_lookup = function(dt) {
  if (is.null(dt) || !all(c("ref", "variant_class") %in% names(dt))) return(NULL)
  d = unique(as.data.table(dt)[is.na(ref), .(key = snv_row_key(chrom, pos, ref, alt), variant_class)])
  if (nrow(d) == 0) return(NULL)
  d = d[, .(cls = if (uniqueN(variant_class) == 1L) variant_class[1] else NA_character_), by = key]
  setNames(d$cls, d$key)
}

# "ENST00000288602.11:c.1799T>A" -> "c.1799T>A", "ENSP...:p.Val600Glu" -> "p.Val600Glu"; "%3D" (VEP's escaped "=") -> "=". The transcript the notation is on is the table's own `transcript` column. Idempotent
short_hgvs = function(x) {
  x = as.character(x)
  x = sub("^[^:]*:(?=[cnpgmr]\\.)", "", x, perl = TRUE)
  x = gsub("%3D", "=", x, fixed = TRUE)
  x[!is.na(x) & !nzchar(trimws(x))] = NA_character_
  x
}

# "exon 3/11" or "intron 2/10" from VEP's EXON / INTRON numbers; NA where the variant is in neither
exon_label = function(exon_n, intron_n) {
  e = as.character(exon_n); i = as.character(intron_n)
  e[!is.na(e) & !nzchar(e)] = NA_character_
  i[!is.na(i) & !nzchar(i)] = NA_character_
  ifelse(!is.na(e), paste("exon", e), ifelse(!is.na(i), paste("intron", i), NA_character_))
}

# Whether each row's transcript is MANE: "Select", "Plus Clinical" or NA. VEP's MANE field
# names the type (MANE_Select / MANE_Plus_Clinical) and decides; a run without it (an older
# VEP, or a text header that never declared it) falls back to which RefSeq-id field is set.
# Each argument may be NULL (field not declared). Matched loosely: "select" / "plus" in any case
mane_label = function(type, select, plus) {
  n = max(length(type), length(select), length(plus))
  set = function(x) if (is.null(x)) rep(FALSE, n) else !is.na(x) & nzchar(trimws(x))
  t = if (is.null(type)) rep(NA_character_, n) else tolower(as.character(type))
  out = rep(NA_character_, n)
  out[set(plus)]   = "Plus Clinical"
  out[set(select)] = "Select"
  # The type field overrides the fallback wherever it says something
  out[!is.na(t) & grepl("plus", t, fixed = TRUE)] = "Plus Clinical"
  out[!is.na(t) & grepl("select", t, fixed = TRUE)] = "Select"
  out
}

# Small-variant columns in reading order, clinician first: the gene and what the change does to the protein and transcript, how strongly it is seen (VAF, depth), what ClinVar / AlphaMissense / COSMIC say, then the locus and transcript detail, the phasing and callers, the database ids and the remaining predictors. Columns absent from a run are skipped; the sidecar, SNV_COL_SPEC and the facets all follow this one vector, and every JS consumer resolves columns by name, so reordering is free and renaming is the hazard. The read evidence (`reads`) and the row buttons (`actions`) are added by _smallvariants.qmd, not here
SNV_DISPLAY_COLUMNS = c(
  "symbol", "role", "hgvsp", "hgvsc", "consequence", "impact",
  "vaf", "dp", "clinvar", "am_class", "cosmic",
  "chrom", "pos", "ref", "alt", "exon", "transcript", "mane",
  "gt", "ps", "callers", "clinvar_id", "dbsnp",
  "am_score", "sift", "sift_score", "polyphen", "polyphen_score",
  "cadd", "revel", "eve_class", "eve_score"
)

# Small-variant display table: VEP rows with VAF/depth/phasing joined from the annotated VCF. Never panel-filtered: panels filter in the browser. `roles` is a table_gene_roles() result (gene, role code): with any row it adds `role`, the symbol's role label (NA where none); NULL or empty adds no column
build_variant_table = function(vep_data, vaf_data, roles = NULL) {
  if (is.null(vep_data) || nrow(vep_data) == 0) return(NULL)
  vep_fields = attr(vep_data, "vep_fields")   # merge()/unique() below drop attributes

  # Impact ranking for deduplication
  impact_rank = setNames(seq_along(IMPACT_LEVELS), IMPACT_LEVELS)
  vep_data[, impact_rank := impact_rank[impact]]
  vep_data[is.na(impact_rank), impact_rank := 5L]

  # One row per variant x gene: the highest-impact annotation, and among equals the MANE Select transcript, then a MANE Plus Clinical one, then the canonical one, then VEP's own order (setorder() is stable). Without the tie-break the c./p. notation sat on whichever transcript VEP happened to list first
  has = function(col) col %in% names(vep_data)
  # variant_class is NA wherever ref is known, so it only keeps apart two rsID rows sharing chrom/pos/alt (an SNV and a one-base insertion)
  key_cols = c("chrom", "pos", "ref", "alt", if (has("variant_class")) "variant_class", "symbol")
  mane_cols = c("mane_type", "mane_select", "mane_plus")
  mane_of = function(dt) {
    if (!any(mane_cols %in% names(dt))) return(rep(NA_character_, nrow(dt)))
    f = function(nm) if (nm %in% names(dt)) dt[[nm]] else NULL
    mane_label(f("mane_type"), f("mane_select"), f("mane_plus"))
  }
  vep_data[, mane_rank  := match(mane_of(vep_data), c("Select", "Plus Clinical"), nomatch = 3L)]
  vep_data[, canon_rank := if (has("canonical")) as.integer(!(canonical %in% "YES")) else 1L]
  setorder(vep_data, impact_rank, mane_rank, canon_rank)
  # A new table from here on: columns added below do not reach the caller's vep_data (R/hmf.R reads it)
  vep_data = unique(vep_data, by = key_cols)

  # Whether the transcript shown is MANE. A label on VEP's choice, not a re-selection: the column exists only when some row has one, so a CHM13 run (MANE declared, never filled) has none
  mane_lab = mane_of(vep_data)
  if (any(!is.na(mane_lab))) vep_data[, mane := mane_lab]

  # The gene's role from the embedded lists, as a column of its own: the panel filter splits the symbol cell, so the label cannot ride in it. NA, not "": fwrite() quotes "" (pushing the Show-all parser off its fast path) and it would come back as null there anyway
  if (!is.null(roles) && nrow(roles) > 0) {
    lab = role_label(role_of(vep_data$symbol, roles))
    lab[!nzchar(lab)] = NA_character_
    vep_data[, role := lab]
  }

  # c./p. notation without its "ENST...:" / "ENSP...:" prefix, the transcript in a column of its own. Done here, not in the parsers (R/hmf.R reads the raw vep_data) and not at display time (Show all rebuilds rows from the sidecar, which must hold the same strings)
  if (has("hgvsp")) vep_data[, hgvsp := short_hgvs(hgvsp)]
  if (has("hgvsc")) vep_data[, hgvsc := short_hgvs(hgvsc)]
  if (has("feature")) vep_data[, transcript := feature]
  if (has("exon_n") || has("intron_n")) {
    vep_data[, exon := exon_label(if (has("exon_n")) exon_n else NA_character_,
                                  if (has("intron_n")) intron_n else NA_character_)]
  }

  # Join on the canonical key; the coordinate space is declared by each parser (text = vep, CSQ = vcf), never assumed
  vep_space = if ("coord_space" %in% names(vep_data)) unique(vep_data$coord_space) else "vep"
  stopifnot(length(vep_space) == 1L, vep_space %in% c("vep", "vcf"))
  vep_data[, join_key := variant_key(chrom, pos, ref, alt, space = vep_space)]

  if (!is.null(vaf_data) && nrow(vaf_data) > 0) {
    if (!"vcf_caller" %in% names(vaf_data)) vaf_data = copy(vaf_data)[, vcf_caller := NA_character_]
    vdt = vaf_data[, .(join_key = variant_key(chrom, pos, ref, alt, space = "vcf"),
                       vaf, dp, gt, ps, vcf_caller)]
    # Two somatic callers at one key: SOMATIC_CALLERS order (ClairS before DeepSomatic, the pipeline's default priority), then file order
    vdt = vdt[order(match(vcf_caller, SOMATIC_CALLERS, nomatch = length(SOMATIC_CALLERS) + 1L))]
    vdt = unique(vdt, by = "join_key")
    vep_data = merge(vep_data, vdt, by = "join_key", all.x = TRUE)
  } else {
    vep_data[, `:=`(vaf = NA_real_, dp = NA_integer_,
                    gt  = NA_character_, ps = NA_character_)]
  }

  # Which caller reported each variant (INFO/CALLER); empty on the VEP text path
  if ("caller" %in% names(vep_data) && any(!is.na(vep_data$caller))) {
    vep_data[, callers := caller]
  } else {
    vep_data[, callers := ""]
  }

  # Annotation columns exist only when the VEP run declared their source (see add_vep_annotations())
  display_cols = SNV_DISPLAY_COLUMNS[SNV_DISPLAY_COLUMNS %in% names(vep_data)]
  out = vep_data[, ..display_cols]
  setattr(out, "vep_fields", vep_fields)
  # The space pos/ref/alt are in (see variant_key()); the read views place their windows from it
  setattr(out, "coord_space", vep_space)
  # VEP's class of each row whose ref is unknown (rsID rows), keyed by snv_row_key(), for compute_tmb(): variant_class is not a display column, and a key survives the row subsetting slim_variant_table() does where a row-aligned vector would not. NULL when every row has a ref
  setattr(out, "variant_class", variant_class_lookup(vep_data))
  # Rows whose GT was blanked as DeepSomatic's (parse_caller_vcf()), for the provenance footnote
  setattr(out, "n_gt_deepsomatic",
          if ("vcf_caller" %in% names(vep_data)) sum(vep_data$vcf_caller %in% "deepsomatic") else 0L)
  out
}

# ClinVar significance tokens that count as pathogenic, lower-cased. Exact tokens, never a
# substring test: "Conflicting_classifications_of_pathogenicity" contains "pathogenic"
CLINVAR_PATHOGENIC_TOKENS = c("pathogenic", "likely_pathogenic")

# Is each ClinVar significance cell pathogenic / likely pathogenic? Vectorised, NA-safe
# (NA/"" -> FALSE). Cells are token lists: add_vep_annotations() rewrites VEP's "&" to ",",
# ClinVar itself joins a combined call with "/" ("Pathogenic/Likely_pathogenic") and its
# secondary terms with "|" or ",_" ("Pathogenic,_low_penetrance"), so all four separate
# tokens and a leading "_" is dropped. Case-insensitive: the cache's CLIN_SIG is lower-case
# ("likely_pathogenic"), the ClinVar plugin's ClinVar_CLNSIG capitalised
clinvar_is_pathogenic = function(x) {
  if (length(x) == 0) return(logical(0))
  x = tolower(as.character(x))
  x[is.na(x)] = ""
  vapply(strsplit(x, "[,&/|]+"), function(tok) {
    tok = sub("^[_[:space:]]+", "", trimws(tok))
    any(tok %in% CLINVAR_PATHOGENIC_TOKENS)
  }, logical(1))
}

# "MODERATE with a damaging predictor": the predictor half, per row, shared by the key findings
# (kf_small_variant_flags()) and the table order (order_variants_by_pathogenicity()). AlphaMissense
# likely_pathogenic first; a row it does not cover (column absent, or no call for this row) falls
# back to EVE pathogenic / likely_pathogenic, then to SIFT deleterious and PolyPhen
# probably_damaging agreeing. Impact is not tested here. Every column is optional: an absent one
# cannot fire. Returns list(am_lp, eve, sp, any), logical vectors of nrow(vt)
missense_predictor_flags = function(vt) {
  n = nrow(vt)
  lc = function(nm) if (nm %in% names(vt)) tolower(trimws(as.character(vt[[nm]]))) else rep(NA_character_, n)
  am    = lc("am_class")
  am_lp = !is.na(am) & am == "likely_pathogenic"
  eve_c = lc("eve_class")
  eve   = is.na(am) & !is.na(eve_c) & eve_c %in% c("pathogenic", "likely_pathogenic")
  sift  = lc("sift"); pp = lc("polyphen")
  sp    = is.na(am) & !eve & !is.na(sift) & sift == "deleterious" &
          !is.na(pp) & pp == "probably_damaging"
  list(am_lp = am_lp, eve = eve, sp = sp, any = am_lp | eve | sp)
}

# Rank of each chromosome name: its position in `chromosomes` when given (chromosomes_for_sex()),
# else the natural order chr1..chr22, X, Y, M; anything else after those (ties among the unknown
# are broken by name by the caller). "chr" prefix optional
chrom_order_rank = function(chrom, chromosomes = NULL) {
  ch = as.character(chrom)
  if (!is.null(chromosomes) && length(chromosomes) > 0) {
    r = match(ch, as.character(chromosomes))
    r2 = match(ensure_chr_prefix(ch), ensure_chr_prefix(as.character(chromosomes)))
    r[is.na(r)] = r2[is.na(r)]
    r[is.na(r)] = length(chromosomes) + 1L
    return(as.integer(r))
  }
  b = toupper(sub("^chr", "", ch, ignore.case = TRUE))
  r = suppressWarnings(as.integer(ifelse(grepl("^[0-9]+$", b), b, NA)))
  r[b %in% "X"] = 23L
  r[b %in% "Y"] = 24L
  r[b %in% c("M", "MT")] = 25L
  r[is.na(r)] = 26L
  r
}

# Small-variant rows in predicted-pathogenicity order, so the embedded table, the sidecar and
# "Show all" all open on the variants a reader should see first (the DT itself is given no
# `order`): 1 ClinVar (likely) pathogenic (clinvar_is_pathogenic()), 2 HIGH impact, 3 MODERATE
# with a damaging predictor (missense_predictor_flags()), 4 MODERATE, 5 LOW, 6 MODIFIER / no
# impact. Within a rank: genes with a role first (`role` set), then VAF descending (NA last), then
# chromosome (chrom_order_rank() on `chromosomes`) and position. Panel-independent. Every rule
# cannot fire when its column is absent. Reorders `vt` in place with setorderv() on temporary
# columns, which are removed again, so the custom attributes (vep_fields, coord_space, ...) stay;
# returns it. NULL or 0-row input is returned as is
order_variants_by_pathogenicity = function(vt, chromosomes = NULL) {
  if (is.null(vt) || nrow(vt) == 0) return(vt)
  if (!is.data.table(vt)) {
    src = vt
    vt = as.data.table(vt)
    skip = c("names", "row.names", "class", ".internal.selfref")
    for (a in setdiff(names(attributes(src)), skip)) setattr(vt, a, attr(src, a))
  }
  n = nrow(vt)
  has = function(nm) nm %in% names(vt)
  impact = if (has("impact")) toupper(trimws(as.character(vt$impact))) else rep(NA_character_, n)
  rank = rep(6L, n)
  rank[impact %in% "LOW"] = 5L
  rank[impact %in% "MODERATE"] = 4L
  rank[impact %in% "MODERATE" & missense_predictor_flags(vt)$any] = 3L
  rank[impact %in% "HIGH"] = 2L
  # The key findings' ClinVar rule (kf_small_variant_flags(), R/key_findings.R): when some of a
  # variant's rows are coding/splice only those carry the classification, so a pathogenic
  # variant's downstream-gene row does not open the table
  if (has("clinvar")) rank[kf_small_variant_flags(vt)$clin] = 1L
  role = if (has("role")) as.character(vt$role) else rep(NA_character_, n)
  no_role = as.integer(is.na(role) | !nzchar(trimws(role)))
  vaf = if (has("vaf")) suppressWarnings(as.numeric(vt$vaf)) else rep(NA_real_, n)
  chrom = if (has("chrom")) as.character(vt$chrom) else rep(NA_character_, n)
  pos = if (has("pos")) suppressWarnings(as.numeric(vt$pos)) else rep(NA_real_, n)

  tmp = c(".ord_rank", ".ord_role", ".ord_vaf", ".ord_chr", ".ord_chrnm", ".ord_pos")
  set(vt, j = tmp, value = list(rank, no_role, vaf, chrom_order_rank(chrom, chromosomes), chrom, pos))
  # na.last applies whatever the direction, so a row without a VAF sorts after every VAF
  setorderv(vt, tmp, order = c(1L, 1L, -1L, 1L, 1L, 1L), na.last = TRUE)
  set(vt, j = tmp, value = NULL)
  vt[]
}

# Groups of the small-variant details panel (assets/js/row_details.js): each group's columns
# by display name (snv_display_table() renames vaf to "VAF%") with a reader's label. A column of
# the table named in no group lands in the panel's trailing "Other" group, so none is missed
SNV_DETAIL_GROUPS = list(
  list(label = "Variant", columns = c(
    symbol = "Gene", role = "Gene role", chrom = "Chromosome", pos = "Position",
    ref = "Reference allele", alt = "Alternate allele")),
  list(label = "Effect", columns = c(
    consequence = "Consequence", impact = "Impact", hgvsp = "Protein change (p.)",
    hgvsc = "Coding change (c.)", exon = "Exon / intron", transcript = "Transcript",
    mane = "MANE transcript")),
  list(label = "Evidence", columns = c(
    "VAF%" = "VAF (%)", dp = "Depth", reads = "Reads (alt / depth)", gt = "Genotype",
    ps = "Phase set", callers = "Callers")),
  list(label = "Known variant", columns = c(
    clinvar = "ClinVar significance", clinvar_id = "ClinVar variation ID", cosmic = "COSMIC",
    dbsnp = "dbSNP")),
  list(label = "Predictors", columns = c(
    am_class = "AlphaMissense class", am_score = "AlphaMissense score", sift = "SIFT",
    sift_score = "SIFT score", polyphen = "PolyPhen", polyphen_score = "PolyPhen score",
    cadd = "CADD (phred)", revel = "REVEL", eve_class = "EVE class", eve_score = "EVE score"))
)

# SNV_DETAIL_GROUPS restricted to the columns present in `cols` (the display table's names), in
# group order; a group left empty is dropped. Returns a list of list(label, columns =
# data.table(name, label)), serialised by detail_groups_js() (R/utils.R)
snv_detail_groups = function(cols, groups = SNV_DETAIL_GROUPS) {
  cols = as.character(cols)
  out = lapply(groups, function(g) {
    keep = names(g$columns) %in% cols
    if (!any(keep)) return(NULL)
    list(label = g$label,
         columns = data.table(name = names(g$columns)[keep], label = unname(g$columns[keep])))
  })
  Filter(Negate(is.null), out)
}

# Upper-cased SNV-scope symbols of every panel in `all_panels` (a named list of panel lists
# after the YAML round trip, so every vector is unlist()ed). A panel with an applies_to
# column (has_scopes) contributes genes_snv only, even when that is empty (YAML NULL):
# falling back to `genes` there would pull its SV-only genes into the SNV slim set
panel_snv_genes = function(all_panels) {
  if (is.null(all_panels) || length(all_panels) == 0) return(character(0))
  g = unlist(lapply(all_panels, function(p) {
    if (!is.list(p)) return(NULL)
    if (isTRUE(as.logical(unlist(p$has_scopes)))) unlist(p$genes_snv)
    else if (!is.null(p$genes_snv)) unlist(p$genes_snv)
    else unlist(p$genes)
  }), use.names = FALSE)
  g = toupper(trimws(as.character(g)))
  unique(g[!is.na(g) & nzchar(g)])
}

# Rows of the small-variant table embedded in the HTML.
#
# mode "full" returns every row; mode "slim" (also the default for NULL) keeps rows that are
# impact HIGH/MODERATE, OR ClinVar pathogenic/likely pathogenic (clinvar_is_pathogenic() on
# the `clinvar` column, when the run carried one), OR whose symbol is in any panel's SNV
# gene set (panel_snv_genes(); case-insensitive). Columns are never dropped or renamed (JS
# resolves them by name via SNV_COLS). The result keeps `vep_fields` and every other custom
# attribute of `vt` (row subsetting drops them, so they are copied back), plus
# attr(, "n_full") = nrow(vt) and attr(, "n_embedded") = rows kept. `vt` is never modified
# by reference. NULL in, NULL out.
slim_variant_table = function(vt, all_panels, mode = "slim") {
  if (is.null(vt)) return(NULL)
  if (is.null(mode) || length(mode) == 0 || is.na(mode[1])) mode = "slim"
  mode = mode[1]
  if (!mode %in% c("slim", "full")) stop("slim_variant_table(): unknown mode '", mode, "'")
  src = vt
  vt = as.data.table(vt)

  if (mode == "full" || nrow(vt) == 0) {
    out = copy(vt)
  } else {
    keep = rep(FALSE, nrow(vt))
    if ("impact" %in% names(vt))
      keep = keep | (!is.na(vt$impact) & vt$impact %in% c("HIGH", "MODERATE"))
    if ("clinvar" %in% names(vt))
      keep = keep | clinvar_is_pathogenic(vt$clinvar)
    genes = panel_snv_genes(all_panels)
    if (length(genes) > 0 && "symbol" %in% names(vt))
      keep = keep | (!is.na(vt$symbol) & toupper(vt$symbol) %in% genes)
    out = vt[keep]   # a new table: `vt` is untouched
  }

  # Custom attributes (vep_fields, ...) do not survive `[`; data.table's own are left alone
  skip = c("names", "row.names", "class", ".internal.selfref", "sorted", "index",
           "n_full", "n_embedded")
  for (a in setdiff(names(attributes(src)), skip)) setattr(out, a, attr(src, a))
  setattr(out, "n_full", nrow(vt))
  setattr(out, "n_embedded", nrow(out))
  out
}

# Window of the genome-wide circos mutation-density track, in bp
CIRCOS_SNV_BIN = 1e6

# SNV counts per `bin`-bp window for the circos density track. Pure (no circlize) so it is
# testable. `dt` needs chrom/pos/ref/alt; only single-base substitutions are counted, and a
# duplicated chrom/pos/ref/alt once. `chrom_lens` is a named vector of chromosome lengths
# and fixes which chromosomes appear and their order. Every window is returned, empty ones
# with n = 0, so the track draws as one continuous area per chromosome; the last window of a
# chromosome ends at its length. Returns data.table(chrom, start, end, n, per_mb), 0-based
# half-open [start, end); per_mb = n * 1e6 / bin (scaled to a full window, so a short final
# window is not inflated into a spike).
bin_snv_density = function(dt, chrom_lens, bin = CIRCOS_SNV_BIN) {
  empty = data.table(chrom = character(), start = numeric(), end = numeric(),
                     n = integer(), per_mb = numeric())
  if (is.null(chrom_lens) || length(chrom_lens) == 0) return(empty)
  bins = rbindlist(lapply(names(chrom_lens), function(chr) {
    len = as.numeric(chrom_lens[[chr]])
    if (is.na(len) || len <= 0) return(NULL)
    st = seq(0, len - 1, by = bin)
    data.table(chrom = chr, start = st, end = pmin(st + bin, len))
  }))
  if (nrow(bins) == 0) return(empty)
  bins[, idx := as.integer(start %/% bin)]
  bins[, n := 0L]

  if (!is.null(dt) && nrow(dt) > 0 && all(c("chrom", "pos", "ref", "alt") %in% names(dt))) {
    snv = unique(data.table(chrom = as.character(dt$chrom), pos = as.numeric(dt$pos),
                            ref = as.character(dt$ref), alt = as.character(dt$alt)))
    snv = snv[nchar(ref) == 1L & nchar(alt) == 1L & ref != "-" & alt != "-" &
              chrom %in% names(chrom_lens) & !is.na(pos)]
    # 1-based VCF positions: window k holds positions k*bin+1 .. (k+1)*bin
    if (nrow(snv) > 0) {
      counts = snv[, .(cnt = .N), by = .(chrom, idx = as.integer((pos - 1) %/% bin))]
      bins[counts, n := i.cnt, on = .(chrom, idx)]
    }
  }
  bins[, per_mb := n * 1e6 / bin]
  bins[, idx := NULL]
  bins[]
}

# Y-axis ceiling of the density track: the `q` quantile of the non-empty windows, rounded
# up to an integer, never below 1 and never above the real maximum (rounded up). Taken over
# non-empty windows so a low-burden sample, where most windows are 0, still gets a scale
# set by the windows that have mutations; a kataegis window above it is clipped
circos_density_cap = function(per_mb, q = 0.99) {
  v = per_mb[!is.na(per_mb) & per_mb > 0]
  if (length(v) == 0) return(1)
  cap = ceiling(as.numeric(stats::quantile(v, q, names = FALSE)))
  max(1, min(cap, ceiling(max(v))))
}

# Full small-variant table as a single-member gzipped TSV sidecar next to the report; list columns are
# dropped (fwrite cannot write them flat). Returns the path invisibly, NULL when nothing written.
write_full_variant_table = function(vt, path) {
  if (is.null(vt)) return(invisible(NULL))
  vt = as.data.table(vt)
  list_cols = names(vt)[vapply(vt, is.list, logical(1))]
  if (length(list_cols) > 0) vt = vt[, setdiff(names(vt), list_cols), with = FALSE]
  # fwrite's own gzip is multi-member, which a strict DecompressionStream("gzip") rejects as trailing junk
  tmp = tempfile("full_table_", tmpdir = dirname(path), fileext = ".tsv")
  on.exit(unlink(tmp), add = TRUE)
  data.table::fwrite(vt, tmp, sep = "\t", compress = "none")
  R.utils::gzip(tmp, destname = path, overwrite = TRUE, remove = TRUE)
  invisible(path)
}

# Largest sidecar (gzipped bytes, before base64) embedded in the HTML; above it the report
# only points at the file next to it (--embed-full-table-max-mb)
FULL_TABLE_EMBED_MAX_BYTES = FULL_TABLE_EMBED_MAX_MB * 1024^2
FULL_TABLE_DATA_ID = "snv-full-table-data"

# The sidecar's exact bytes, base64-encoded, for the report's download / show-all controls.
# Returns list(status, path, bytes, max_bytes, b64); status is "embedded" (b64 set), "off"
# (`enabled` not TRUE), "missing" (no file) or "too_large" (file above `max_bytes`).
full_table_payload = function(path, enabled = TRUE, max_bytes = FULL_TABLE_EMBED_MAX_BYTES) {
  out = list(status = "off", path = path, bytes = NA_real_, max_bytes = max_bytes, b64 = NULL)
  if (!isTRUE(enabled)) return(out)
  if (is.null(path) || length(path) != 1 || is.na(path) || !file.exists(path)) {
    out$status = "missing"
    return(out)
  }
  out$bytes = file.size(path)
  if (out$bytes > max_bytes) {
    out$status = "too_large"
    return(out)
  }
  out$status = "embedded"
  out$b64 = base64enc::base64encode(path)
  out
}

# The small-variant table as the DT shows it: VAF as a rounded percentage under "VAF%".
# Never modifies `vt`. assets/js/full_table.js repeats the transform (snv_column_spec())
snv_display_table = function(vt) {
  if (is.null(vt)) return(NULL)
  out = copy(as.data.table(vt))
  if ("vaf" %in% names(out)) {
    out[, vaf := round(vaf * 100, 1)]
    setnames(out, "vaf", "VAF%")
  }
  out
}

# Multi-caller `callers` values for the DT tint (styleEqual() matches whole cells). Pass the
# full table when "Show all" can swap it in: its rows carry combinations the slim rows lack
snv_multi_caller_values = function(display, full = NULL) {
  if (is.null(display) || !"callers" %in% names(display)) return(character(0))
  src = if (!is.null(full) && "callers" %in% names(full)) full else display
  unique(grep(",", src$callers, fixed = TRUE, value = TRUE))
}

# How full_table.js rebuilds a display row from a sidecar row: one [display name, sidecar
# column, type, scale, digits] per display column, in display order; type is "number",
# "logical" or "string" (strings are HTML-escaped there, as DT escapes them)
snv_column_spec = function(display) {
  if (is.null(display) || ncol(display) == 0) return("[]")
  ents = vapply(names(display), function(nm) {
    x = display[[nm]]
    type = if (is.numeric(x)) "number" else if (is.logical(x)) "logical" else "string"
    if (identical(nm, "VAF%")) {
      src = "vaf"; scale = "100"; digits = "1"
    } else {
      src = nm; scale = "1"; digits = "null"
    }
    sprintf("[%s,%s,%s,%s,%s]", js_quote(nm), js_quote(src), js_quote(type), scale, digits)
  }, character(1))
  paste0("[", paste(ents, collapse = ","), "]")
}

# Download (and, when `show_all`, show-all) controls carrying the embedded payload in an
# inert <script type="application/octet-stream">; NULL unless the payload was embedded
full_table_controls = function(payload, n_full, show_all = FALSE) {
  if (is.null(payload) || !identical(payload$status, "embedded")) return(NULL)
  n_txt = formatC(n_full, format = "d", big.mark = ",")
  tags$div(
    class = "full-table",
    tags$script(type = "application/octet-stream", id = FULL_TABLE_DATA_ID,
                `data-filename` = basename(payload$path), `data-rows` = n_full,
                HTML(payload$b64)),
    tags$button(type = "button", class = "full-table__btn full-table__download",
                sprintf("Download full table (%s variants, TSV)", n_txt)),
    if (show_all) tags$button(type = "button", class = "full-table__btn full-table__show",
                              hidden = NA,
                              sprintf("Show all %s variants in the table", n_txt)),
    tags$span(class = "full-table__status", role = "status", `aria-live` = "polite")
  )
}

# The notice's sentence on where the complete table is, by payload status
full_table_where = function(payload, sidecar) {
  st = if (is.null(payload)) "off" else payload$status
  if (identical(st, "embedded"))
    return(tagList("The complete table is embedded in this report (below) and is also in",
                   tags$code(sidecar), "next to it."))
  if (identical(st, "too_large"))
    return(tagList("The complete table is in", tags$code(sidecar), "next to this report;",
                   sprintf("at %.1f MB compressed it is above the %g MB limit for embedding it here.",
                           payload$bytes / 1024^2, payload$max_bytes / 1024^2)))
  tagList("The complete table is in", tags$code(sidecar), "next to this report.")
}
