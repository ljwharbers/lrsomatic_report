suppressPackageStartupMessages({
  library(data.table)
})

# Load cytobands for a given reference; returns data.frame suitable for circlize
load_cytobands = function(reference, assets_dir) {
  ref = tolower(reference)
  path = file.path(assets_dir, "references", ref, "cytobands.tsv")
  if (!file.exists(path)) stop("No cytobands for reference '", ref, "': ", path)
  dt = fread(path, header = FALSE, sep = "\t",
             col.names = c("chrom", "start", "end", "name", "stain"))
  as.data.frame(dt)
}

# Load chromosome lengths; returns named integer vector (name = chrom, value = length)
load_chrom_lengths = function(reference, assets_dir) {
  ref = tolower(reference)
  path = file.path(assets_dir, "references", ref, "chrom_lengths.tsv")
  if (!file.exists(path)) stop("No chrom_lengths for reference '", ref, "': ", path)
  dt = fread(path, header = FALSE, sep = "\t", col.names = c("chrom", "length"))
  setNames(as.integer(dt$length), dt$chrom)
}

# Pseudoautosomal regions, 1-based inclusive, per reference (hg38: GRC; t2t: chm13v2.0_PAR.bed).
# A male has two copies here; reads from the chrX and chrY copies map to one of them, so a PAR
# gene can read CN 0 with nothing deleted (CRLF2 on a real T2T sample did)
PAR_REGIONS = list(
  hg38 = data.table(chrom = c("chrX", "chrX", "chrY", "chrY"),
                    start = c(10001, 155701383, 10001, 56887903),
                    end   = c(2781479, 156030895, 2781479, 57217415)),
  t2t  = data.table(chrom = c("chrX", "chrX", "chrY", "chrY"),
                    start = c(0, 153925834, 0, 62122809),
                    end   = c(2394410, 154259566, 2458320, 62460029))
)

# Is [start, end] on chrom in a pseudoautosomal region of `reference`? Any overlap by default;
# with min_fraction > 0, at least that fraction of the interval. FALSE for an unknown reference
in_par_region = function(chrom, start, end, reference, min_fraction = 0) {
  ref = normalise_reference_name(reference)
  par = if (!is.na(ref)) PAR_REGIONS[[ref]] else NULL
  n = length(chrom)
  if (is.null(par) || n == 0) return(rep(FALSE, n))
  chrom = ensure_chr_prefix(as.character(chrom))
  start = rep_len(as.numeric(start), n); end = rep_len(as.numeric(end), n)
  vapply(seq_len(n), function(i) {
    if (is.na(start[i]) || is.na(end[i])) return(FALSE)
    on = par$chrom == chrom[i]
    ov = sum(pmax(0, pmin(par$end[on], end[i]) - pmax(par$start[on], start[i]) + 1))
    if (min_fraction > 0) ov >= min_fraction * (end[i] - start[i] + 1) else ov > 0
  }, logical(1))
}

# Assembly-name tokens per reference, matched against whole tokens of an assembly value
REFERENCE_TOKENS = list(t2t = "^(t2t|chm13.*|hs1)$", hg38 = "^(grch38.*|hg38)$")

# Reference from one header: ##contig chr1 length (CHM13v2 248387328, GRCh38 248956422), then assembly name; NA if inconclusive
detect_reference = function(vcf_file) {
  if (is.null(vcf_file) || is.na(vcf_file) || !file.exists(vcf_file)) return(NA_character_)
  con = gzfile(vcf_file, "rb")
  on.exit(close(con))
  header_lines = character(0)
  for (i in seq_len(2000)) {
    line = tryCatch(readLines(con, n = 1, warn = FALSE), error = function(e) character(0))
    if (length(line) == 0 || !startsWith(line, "##")) break
    header_lines = c(header_lines, line)
  }

  contig_chr1 = grep("ID=chr1[^0-9].*length=|ID=1[^0-9].*length=",
                     header_lines, value = TRUE, perl = TRUE)
  if (length(contig_chr1) > 0) {
    len = suppressWarnings(as.integer(sub(".*length=([0-9]+).*", "\\1", contig_chr1[1])))
    if (!is.na(len)) {
      if (abs(len - 248387328L) < 1000L) return("t2t")
      if (abs(len - 248956422L) < 1000L) return("hg38")
    }
  }

  re = "(assembly version|genome_build|assembly)(\\s*[=:]\\s*|\\s+)\"?[^\",>[:space:]]+"
  hits = unlist(regmatches(header_lines, gregexpr(re, header_lines, perl = TRUE, ignore.case = TRUE)))
  vals = sub("^(assembly version|genome_build|assembly)(\\s*[=:]\\s*|\\s+)\"?", "", hits,
             perl = TRUE, ignore.case = TRUE)
  tokens = unlist(strsplit(tolower(vals), "[^a-z0-9]+"))
  found = names(REFERENCE_TOKENS)[vapply(REFERENCE_TOKENS, function(p) any(grepl(p, tokens)), logical(1))]
  if (length(found) == 1) return(found)
  NA_character_
}

# First conclusive detect_reference() over `files` (NULL/NA entries skipped); else t2t with a warning
resolve_reference = function(files, default = "t2t") {
  files = unlist(Filter(function(f) !is.null(f) && length(f) > 0, as.list(files)))
  files = unique(files[!is.na(files)])
  for (f in files) {
    ref = detect_reference(f)
    if (!is.na(ref)) {
      message("Reference ", ref, " detected from ", f)
      return(ref)
    }
  }
  warning("Could not determine the reference from ",
          if (length(files)) paste(basename(files), collapse = ", ") else "any file (none found)",
          "; rendering on ", default, ". Pass --reference t2t or --reference hg38 explicitly.",
          call. = FALSE)
  default
}

# The one test for a male sample: male / xy / m, case- and space-insensitive; NULL, NA and anything else are not male. Scalar (first element)
is_male = function(sex) {
  s = tolower(trimws(as.character(unlist(sex))))[1]
  !is.na(s) && s %in% c("male", "xy", "m")
}

# Build the chromosome list for plotting based on sex
chromosomes_for_sex = function(sex) {
  autosomes = paste0("chr", 1:22)
  if (is_male(sex)) c(autosomes, "chrX", "chrY")
  else c(autosomes, "chrX")
}
