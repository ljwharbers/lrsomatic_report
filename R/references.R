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

# Assembly-name tokens per reference, matched against whole tokens of an assembly value
REFERENCE_TOKENS = list(t2t = "^(t2t|chm13.*|hs1)$", hg38 = "^(grch38.*|hg38)$")

# Reference from one VCF/VEP header: the ##contig chr1 length (CHM13v2 248387328, GRCh38 248956422)
# first, then the assembly / genome_build value. NA when neither settles it, or both references are named.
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

  re = "(assembly version|genome_build|assembly)\\s*[=:]?\\s*\"?[^\",>[:space:]]+"
  hits = unlist(regmatches(header_lines, gregexpr(re, header_lines, perl = TRUE, ignore.case = TRUE)))
  vals = sub("^(assembly version|genome_build|assembly)\\s*[=:]?\\s*\"?", "", hits,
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
