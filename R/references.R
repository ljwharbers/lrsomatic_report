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

# Auto-detect reference from VCF/VEP headers (chr1 length: CHM13v2 248387328, GRCh38 248956422; assembly/genome_build lines)
detect_reference = function(vcf_file) {
  if (!file.exists(vcf_file)) {
    message("Cannot auto-detect reference: file not found, defaulting to t2t")
    return("t2t")
  }
  con = gzfile(vcf_file, "rb")
  on.exit(close(con))
  header_lines = character(0)
  for (i in seq_len(2000)) {
    line = tryCatch(readLines(con, n = 1, warn = FALSE), error = function(e) character(0))
    if (length(line) == 0 || !startsWith(line, "##")) break
    header_lines = c(header_lines, line)
  }

  # 1. Check VEP "## assembly version" line
  asm_line = grep("assembly version|genome_build|assembly=", header_lines,
                  value = TRUE, ignore.case = TRUE)
  if (length(asm_line) > 0) {
    asm = tolower(paste(asm_line, collapse = " "))
    if (grepl("t2t|chm13", asm))   return("t2t")
    if (grepl("grch38|hg38|38", asm)) return("hg38")
  }

  # 2. Check ##contig chr1 length (standard VCF)
  contig_chr1 = grep("ID=chr1[^0-9].*length=|ID=1[^0-9].*length=",
                     header_lines, value = TRUE, perl = TRUE)
  if (length(contig_chr1) > 0) {
    len = as.integer(sub(".*length=([0-9]+).*", "\\1", contig_chr1[1]))
    if (!is.na(len)) {
      if (abs(len - 248387328L) < 1000L) return("t2t")
      if (abs(len - 248956422L) < 1000L) return("hg38")
    }
  }

  message("Could not determine reference from file headers, defaulting to t2t")
  "t2t"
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
