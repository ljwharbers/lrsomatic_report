# Minimal synthetic VEP data (mimics parse_vep_text output)
make_vep = function() {
  data.table(
    chrom        = c("chr1", "chr1", "chr2"),
    pos          = c(100L, 200L, 300L),
    ref          = c("A", "C", "G"),
    alt          = c("T", "G", "A"),
    symbol       = c("MYC", "TP53", "KRAS"),
    gene_id      = c("ENSG001", "ENSG002", "ENSG003"),
    consequence  = c("missense_variant", "stop_gained", "synonymous_variant"),
    impact       = c("MODERATE", "HIGH", "LOW"),
    hgvsp        = c("p.A1T", "p.Q2*", NA_character_),
    existing     = c(NA_character_, NA_character_, NA_character_),
    dbsnp        = c(NA_character_, NA_character_, NA_character_),
    cosmic       = c(NA_character_, NA_character_, NA_character_),
    sift         = c(NA_character_, NA_character_, NA_character_),
    polyphen     = c(NA_character_, NA_character_, NA_character_),
    # parse_vep_text() reads coordinates from `variant_id`, i.e. VEP's own space.
    coord_space  = "vep"
  )
}

test_that("build_variant_table returns every variant (panels filter in the browser, not here)", {
  vep = make_vep()
  result = build_variant_table(vep, NULL)
  expect_equal(nrow(result), 3L)
  expect_true(all(c("MYC", "TP53", "KRAS") %in% result$symbol))
})

# --- parse_caller_vcf(): FORMAT tag and sample column -----------------------

# A gzipped VCF built from explicit FORMAT/sample strings, so each test states exactly
# the layout it is about.
write_vcf = function(fmt, samples, records, extra_header = character(0)) {
  path = tempfile(fileext = ".vcf.gz")
  head = paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
                 "FORMAT", samples), collapse = "\t")
  body = vapply(records, function(r) paste(c(r$fixed, fmt, r$samples), collapse = "\t"),
                character(1))
  con = gzfile(path, "wb")
  writeLines(c("##fileformat=VCFv4.2", extra_header, head, body), con)
  close(con)
  path
}

snv_rec = function(...) list(fixed = c("chr1", "100", ".", "A", "G", ".", "PASS", "."),
                             samples = c(...))

test_that("parse_caller_vcf reads the allele fraction from AF or VAF", {
  # LRSomatic renames this tag by prioritised caller (STANDARDIZE_AF), so both reach us.
  af  = parse_caller_vcf(write_vcf("GT:DP:AF",  "TUM", list(snv_rec("0/1:50:0.42"))))
  vaf = parse_caller_vcf(write_vcf("GT:DP:VAF", "TUM", list(snv_rec("0/1:50:0.42"))))
  expect_equal(af$vaf, 0.42)
  expect_equal(vaf$vaf, 0.42)
})

test_that("parse_caller_vcf derives the allele fraction from AD when neither tag exists", {
  res = parse_caller_vcf(write_vcf("GT:DP:AD", "TUM", list(snv_rec("0/1:40:30,10"))))
  expect_equal(res$vaf, 0.25)
})

test_that("parse_caller_vcf reads the tumour sample, not whichever sorts first", {
  # ClairS matched mode emits two samples; reading column 10 positionally would report
  # the normal's VAF for every somatic variant, with no error to reveal it.
  f = write_vcf("GT:DP:VAF", c("NORMAL", "TUMOR"),
                list(snv_rec("0/0:60:0.01", "0/1:50:0.44")))
  expect_equal(parse_caller_vcf(f, sample_id = "TUMOR")$vaf, 0.44)
  expect_equal(parse_caller_vcf(f, sample_id = "TUMOR")$dp, 50L)
  # With no sample_id to match, fall back to the sample that is not named like a normal.
  expect_equal(suppressWarnings(parse_caller_vcf(f))$vaf, 0.44)
})

test_that("parse_caller_vcf returns NULL for a sites-only VCF instead of erroring", {
  path = tempfile(fileext = ".vcf.gz")
  con = gzfile(path, "wb")
  writeLines(c("##fileformat=VCFv4.2",
               "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
               "chr1\t100\t.\tA\tG\t.\tPASS\t."), con)
  close(con)
  expect_null(parse_caller_vcf(path))
})

# --- coordinate space: the CSQ path must join its indels ---------------------

# A CSQ-format (VEP --vcf) file and the caller VCF it was annotated from, carrying the
# same three variants in the same VCF representation.
csq_variants = list(
  list(fixed = c("chr1", "100", ".", "A",  "G",  ".", "PASS"), csq = "G|missense_variant|MODERATE|TP53|E1"),
  list(fixed = c("chr1", "200", ".", "TG", "T",  ".", "PASS"), csq = "-|frameshift_variant|HIGH|BRCA1|E2"),
  list(fixed = c("chr1", "300", ".", "A",  "AT", ".", "PASS"), csq = "T|frameshift_variant|HIGH|MYC|E3"))

write_gz = function(lines) {
  path = tempfile(fileext = ".vcf.gz")
  con = gzfile(path, "wb"); writeLines(lines, con); close(con)
  path
}

test_that("indels on the CSQ path join their VAF (coordinate space is declared, not assumed)", {
  head = paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
                 "FORMAT", "TUM"), collapse = "\t")
  vep_f = write_gz(c(
    "##fileformat=VCFv4.2",
    paste0("##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: ",
           "Allele|Consequence|IMPACT|SYMBOL|Gene\">"),
    head,
    vapply(csq_variants, function(v)
      paste(c(v$fixed, paste0("CSQ=", v$csq), "GT", "0/1"), collapse = "\t"), character(1))))
  vaf_f = write_gz(c(
    "##fileformat=VCFv4.2", head,
    vapply(csq_variants, function(v)
      paste(c(v$fixed, ".", "GT:DP:VAF", "0/1:50:0.33"), collapse = "\t"), character(1))))

  vep = parse_vep_vcf(vep_f)
  expect_equal(unique(vep$coord_space), "vcf")   # VCF POS, not VEP's shifted one

  vaf = parse_caller_vcf(vaf_f, "somatic", sample_id = "TUM")
  res = build_variant_table(vep, vaf)

  # All three classes, not just the SNV: keying the VCF-space VEP table as VEP-space
  # shifted one side of the key and no indel could ever match.
  expect_equal(sum(!is.na(res$vaf)), 3L)
  expect_true(all(res[nchar(ref) != nchar(alt)]$vaf == 0.33))
})

test_that("the VEP text path still joins, and declares VEP space", {
  vep = make_vep()
  expect_equal(unique(vep$coord_space), "vep")
  # VEP text reports an indel one base right of the VCF anchor, in dash form.
  vep = rbind(vep, data.table(
    chrom = "chr3", pos = 501L, ref = "G", alt = "-", symbol = "RB1",
    gene_id = "ENSG004", consequence = "frameshift_variant", impact = "HIGH",
    hgvsp = NA_character_, existing = NA_character_, dbsnp = NA_character_,
    cosmic = NA_character_, sift = NA_character_, polyphen = NA_character_,
    coord_space = "vep"), fill = TRUE)

  vaf = data.table(chrom = c("chr1", "chr3"), pos = c(100L, 500L),
                   ref = c("A", "CG"), alt = c("T", "C"),
                   vaf = c(0.4, 0.2), dp = 50L, gt = "0/1", ps = NA_character_)
  res = build_variant_table(vep, vaf)
  expect_equal(res[symbol == "MYC"]$vaf, 0.4)
  expect_equal(res[symbol == "RB1"]$vaf, 0.2)   # deletion, reconciled by variant_key()
})

# --- parse_caller_vcf(): the merged VCF's record filter -----------------------

caller_header = '##INFO=<ID=CALLER,Number=1,Type=String,Description="Variant caller">'
caller_rec = function(pos, filter, caller, s, ref = "A", alt = "G")
  list(fixed = c("chr1", pos, ".", ref, alt, ".", filter, paste0("CALLER=", caller)), samples = s)

test_that("a merged VCF keeps only what parse_vep_vcf keeps: PASS records of a somatic caller", {
  f = write_vcf("GT:DP:AF", "TUM", list(
    caller_rec("100", "PASS",    "deepvariant", "0/1:90:0.50"),
    caller_rec("100", "PASS",    "clairs",      "0/1:30:0.20"),
    caller_rec("200", "RefCall", "deepsomatic", "./.:65:0.20"),
    caller_rec("200", "PASS",    "DeepSomatic", "1/1:65:0.29"),
    caller_rec("300", "LowQual", "clair3",      "0/1:10:0.10"),
    caller_rec("400", ".",       "clairs-to",   "0/1:40:0.40")),
    extra_header = caller_header)
  v = parse_caller_vcf(f, sample_id = "TUM")
  expect_equal(v$pos, c(100L, 200L, 400L))
  expect_equal(v$dp, c(30L, 65L, 40L))
  expect_equal(v$vcf_caller, c("clairs", "deepsomatic", "clairs-to"))
})

test_that("a germline or rejected record at a somatic variant's key never supplies its values", {
  # Germline calls sort first in the merged VCF; first-per-key used to hand the somatic row their DP
  f = write_vcf("GT:DP:AF", "TUM", list(
    caller_rec("100", "PASS",    "deepvariant", "0/1:90:0.50"),
    caller_rec("100", "PASS",    "clairs",      "0/1:30:0.20"),
    caller_rec("200", "RefCall", "deepsomatic", "./.:65:0.20"),
    caller_rec("200", "PASS",    "deepsomatic", "1/1:65:0.29")),
    extra_header = caller_header)
  vep = data.table(chrom = "chr1", pos = c(100L, 200L), ref = "A", alt = "G", symbol = c("TP53", "KRAS"),
                   impact = "MODERATE", caller = c("clairs", "deepsomatic"), coord_space = "vcf")
  vt = build_variant_table(vep, parse_caller_vcf(f, sample_id = "TUM"))
  expect_equal(vt[symbol == "TP53"]$dp, 30L)
  expect_equal(vt[symbol == "TP53"]$vaf, 0.20)
  expect_equal(vt[symbol == "KRAS"]$vaf, 0.29)
})

test_that("without a CALLER header nothing is filtered: the VEP text path keeps every record", {
  f = write_vcf("GT:DP:AF", "TUM", list(
    list(fixed = c("chr1", "100", ".", "A", "G", ".", "NonSomatic", "."), samples = "0/1:20:0.10"),
    list(fixed = c("chr1", "200", ".", "A", "G", ".", "PASS", "CALLER=deepvariant"), samples = "0/1:30:0.30")))
  v = parse_caller_vcf(f, sample_id = "TUM")
  expect_equal(v$pos, c(100L, 200L))
  expect_equal(v$vaf, c(0.10, 0.30))
})

test_that("two somatic callers at one key: ClairS's values win whatever the file order", {
  vep = data.table(chrom = "chr1", pos = 100L, ref = "A", alt = "G", symbol = "TP53",
                   impact = "MODERATE", caller = "clairs,deepsomatic", coord_space = "vcf")
  vaf = data.table(chrom = "chr1", pos = 100L, ref = "A", alt = "G", vaf = c(0.31, 0.25), dp = c(40L, 38L),
                   gt = c(NA, "0/1"), ps = c(NA, "77"), vcf_caller = c("deepsomatic", "clairs"))
  vt = build_variant_table(vep, vaf)
  expect_equal(vt$vaf, 0.25)
  expect_equal(vt$ps, "77")
  expect_equal(attr(vt, "n_gt_deepsomatic"), 0L)
  # Untagged records (no CALLER header) keep file order: the first one wins, as before
  vt = build_variant_table(copy(vep), vaf[, vcf_caller := NA_character_])
  expect_equal(vt$vaf, 0.31)
})

test_that("vcf_info_caller reads the CALLER key only, wherever it sits in INFO", {
  expect_equal(vcf_info_caller(c("CALLER=clairs", "DP=3;CALLER=DeepSomatic;X=1", "SOMATIC_CALLER=clairs",
                                 ".", "CALLER=", NA)),
               c("clairs", "DeepSomatic", NA, NA, NA, NA))
  expect_true(has_caller_header(caller_header))
  expect_false(has_caller_header('##INFO=<ID=CALLERS,Number=.,Type=String,Description="x">'))
})

test_that("variant_key gives every shape seen in real VEP output the key it always had", {
  # Every variant_id shape in 36 real text-path VEP files, and its VCF record; a change here silently NAs a VAF
  shapes = data.table(
    space = c("vcf", "vcf", "vcf", "vcf", "vcf",
              "vep", "vep", "vep", "vep", "vep", "vep"),
    pos   = c(100L, 100L, 100L, 100L, 177076L,
              100L, 100L, 101L, 101L, 101L, 177077L),
    ref   = c("A", "AC", "TG", "A", "GCC",
              "A", "AC", "TG", "G", "-", "CC"),
    alt   = c("G", "GT", "T", "AT", "G",
              "G", "GT", "T", "-", "T", "-"),
    expected = c("chr1|100|A|G", "chr1|100|AC|GT", "chr1|101|G|-", "chr1|101|-|T", "chr1|177077|CC|-",
              "chr1|100|A|G", "chr1|100|AC|GT", "chr1|101|G|-", "chr1|101|G|-", "chr1|101|-|T",
              "chr1|177077|CC|-"))
  got = mapply(function(p, r, a, sp) variant_key("chr1", p, r, a, space = sp),
               shapes$pos, shapes$ref, shapes$alt, shapes$space, USE.NAMES = FALSE)
  expect_equal(got, shapes$expected)
})

test_that("the AD fallback divides by every allele's depth", {
  rec = function(alt, s) list(fixed = c("chr1", "100", ".", "A", alt, ".", "PASS", "."), samples = s)
  v = parse_caller_vcf(write_vcf("GT:DP:AD", "TUM", list(
    rec("G",   "0/1:40:30,10"),
    rec("C,G", "1/2:20:10,5,5"),
    rec("G",   "0/1:40:.,10"))))
  expect_equal(v$vaf, c(0.25, 0.25, NA))
})

test_that("a normal is spotted by a name token anywhere, not just a prefix", {
  pick = function(s, id = NULL) suppressWarnings(pick_sample_column(s, id))
  expect_equal(pick(c("P1_normal", "P1_tumor"), "P1"), 2L)
  expect_equal(pick(c("P1.germline", "P1.tumour"), "P1"), 2L)
  expect_equal(pick(c("P1_REF", "P1_T"), "P1"), 2L)
  expect_equal(pick(c("NORMAL", "TUMOR")), 2L)
  expect_equal(pick(c("reference", "sample")), 2L)
  expect_equal(pick(c("blood", "TUMOR")), 2L)   # blood keeps its old prefix-only rule
  # A word merely containing one is not one: abnormal, prefix
  expect_equal(pick(c("P1_abnormal", "P1_normal"), "P1"), 1L)
  expect_equal(pick(c("prefix_A", "ref_B")), 1L)
  # The report's own sample wins even when its name has a normal-looking token
  expect_equal(pick(c("P1_tumor", "P1_ref"), "P1_ref"), 2L)
})

test_that("in a blood cancer the blood sample is not taken for the normal", {
  # The tumour of a haematological sample is often the blood; P1_blood + P1_saliva reads column 1, as on main, and says so
  expect_warning(i <- pick_sample_column(c("P1_blood", "P1_saliva"), "P1"), "reading 'P1_blood' by name, not 'P1_saliva'")
  expect_equal(i, 1L)
  expect_warning(i <- pick_sample_column(c("P1_buccal", "P1-blood2"), "P1"), "reading 'P1_buccal'")
  expect_equal(i, 1L)
})

test_that("a column chosen by anything but the exact report name always warns, naming both", {
  expect_warning(i <- pick_sample_column(c("P1_normal", "P1_tumor"), "P1"),
                 "none is named 'P1'; reading 'P1_tumor' by name, not 'P1_normal'")
  expect_equal(i, 2L)
  expect_warning(pick_sample_column(c("P1_normal", "P1_a", "P1_b"), "P1"), "reading 'P1_a' by name, not 'P1_normal', 'P1_b'")
  expect_warning(i <- pick_sample_column(c("P1_normal", "P1_germline"), "P1"), "none looks like a tumour")
  expect_equal(i, 1L)
  expect_silent(expect_equal(pick_sample_column(c("P1_normal", "P1_tumor"), "P1_tumor"), 2L))
  expect_silent(expect_equal(pick_sample_column("P1_normal", "P1"), 1L))
})

test_that("vaf_provenance names the sample a token-matched normal leaves", {
  f = write_vcf("GT:DP:AF", c("P1_normal", "P1_tumor"), list(snv_rec("0/0:60:0.01", "0/1:50:0.44")))
  expect_equal(vaf_provenance(f, sample_id = "P1")$sample, "P1_tumor")
  expect_warning(v <- parse_caller_vcf(f, sample_id = "P1"), "reading 'P1_tumor'")
  expect_equal(v$vaf, 0.44)
})

# --- VEP plugin annotations --------------------------------------------------

# A CSQ VCF with the given Format fields, one entry per record, plus optional header lines
write_csq_vcf = function(format, entries, extra_header = character(0)) {
  head = paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"), collapse = "\t")
  write_gz(c(
    "##fileformat=VCFv4.2", extra_header,
    paste0("##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: ", format, "\">"),
    head,
    vapply(seq_along(entries), function(i)
      paste(c("chr1", 100L * i, ".", "A", "G", ".", "PASS", paste0("CSQ=", entries[i])),
            collapse = "\t"), character(1))))
}
csq_base = "Allele|Consequence|IMPACT|SYMBOL|Gene"

test_that("the PolyPhen_SIFT, AlphaMissenseProtein and ClinVar plugin fields (T2T) become columns", {
  f = write_csq_vcf(
    paste(csq_base, "SIFT_pred|SIFT_score|PolyPhen_humvar_pred|PolyPhen_humvar_score",
          "AlphaMissenseProtein_match|am_class|am_pathogenicity|ClinVar|ClinVar_CLNSIG", sep = "|"),
    c("G|missense_variant|MODERATE|TP53|E1|deleterious|0|probably_damaging|0.999|gene_aa|pathogenic|0.97|12345|Pathogenic&risk_factor",
      "G|missense_variant|MODERATE|KRAS|E2|||||aa_mismatch||||"),
    extra_header = '##VEP="v115.2" API="v115" assembly="T2T-CHM13v2.0"')
  v = parse_vep_vcf(f)
  expect_equal(v$sift,           c("deleterious", NA));       expect_equal(v$sift_score,     c(0, NA))
  expect_equal(v$polyphen,       c("probably_damaging", NA)); expect_equal(v$polyphen_score, c(0.999, NA))
  expect_equal(v$am_class,       c("pathogenic", NA));        expect_equal(v$am_score,       c(0.97, NA))
  expect_equal(v$clinvar,        c("Pathogenic,risk_factor", NA))   # "&" rewritten so the facet can split it
  expect_equal(v$clinvar_id,     c("12345", NA))

  # Plugins this run did not have get no column at all, and the T2T cache carries no dbSNP/COSMIC
  expect_false(any(c("cadd", "revel", "eve_class", "eve_score", "dbsnp", "cosmic") %in% names(v)))
  vf = attr(v, "vep_fields")
  expect_equal(unname(vf["sift"]), "SIFT_pred")
  expect_true(is.na(vf["cadd"])); expect_true(is.na(vf["dbsnp"]))

  # The display table carries the columns and the attribute through merge()/unique()
  tb = build_variant_table(v, NULL)
  expect_true(all(c("sift", "sift_score", "am_class", "am_score", "clinvar", "clinvar_id") %in% names(tb)))
  expect_false("cadd" %in% names(tb))
  expect_equal(attr(tb, "vep_fields"), vf)
})

test_that("built-in SIFT/PolyPhen `pred(score)` splits into the same class and score columns (hg38)", {
  f = write_csq_vcf(
    paste(csq_base, "SIFT|PolyPhen|CLIN_SIG|am_class|am_pathogenicity|CADD_PHRED|CADD_RAW|REVEL|EVE_CLASS|EVE_SCORE", sep = "|"),
    c("G|missense_variant|MODERATE|TP53|E1|deleterious(0.01)|benign(0)|pathogenic|likely_pathogenic|0.98|25.3|4.1|0.9|Pathogenic|0.7375145263264659",
      "G|missense_variant|MODERATE|KRAS|E2|deleterious_low_confidence(0)|||||1.2|-0.1|||"),
    extra_header = '##VEP="v115.2" API="v115" assembly="GRCh38.p14" COSMIC="99" dbSNP="156"')
  v = parse_vep_vcf(f)
  expect_equal(v$sift,       c("deleterious", "deleterious_low_confidence"))
  expect_equal(v$sift_score, c(0.01, 0))
  expect_equal(v$polyphen,   c("benign", NA)); expect_equal(v$polyphen_score, c(0, NA))
  expect_equal(v$clinvar,    c("pathogenic", NA))   # the cache's CLIN_SIG when no ClinVar --custom track ran
  expect_false("clinvar_id" %in% names(v))
  expect_equal(v$cadd,       c(25.3, 1.2)); expect_equal(v$revel, c(0.9, NA))
  expect_equal(v$eve_class,  c("Pathogenic", NA)); expect_equal(v$eve_score[1], 0.7375145263264659)
  expect_true(all(c("dbsnp", "cosmic") %in% names(v)))
  vf = attr(v, "vep_fields")
  expect_equal(unname(vf[c("sift", "sift_score", "clinvar", "dbsnp")]),
               c("SIFT", "SIFT", "CLIN_SIG", "Existing_variation"))
})

test_that("a CSQ header with no prediction field yields no prediction column; an undeclared cache keeps dbSNP/COSMIC", {
  v = parse_vep_vcf(write_csq_vcf(csq_base, "G|missense_variant|MODERATE|TP53|E1"))
  expect_false(any(names(VEP_ANNOTATION_FIELDS) %in% names(v)))
  expect_true(all(c("dbsnp", "cosmic") %in% names(v)))   # no ##VEP line, so nothing says the cache lacks them
  s = vep_annotation_summary(attr(v, "vep_fields"))
  expect_equal(s[present == TRUE]$source, c("dbSNP", "COSMIC"))
  expect_equal(s[source == "SIFT"]$fields, "")
})

test_that("the text path resolves the same plugin keys from Extra, whether declared in the header or only present in a row", {
  cols = c("Uploaded_variation", "Location", "Allele", "Gene", "Feature", "Feature_type",
           "Consequence", "cDNA_position", "CDS_position", "Protein_position", "Amino_acids",
           "Codons", "Existing_variation", "Extra")
  row = function(vid, loc, allele, gene, csq, extra)
    paste(c(vid, loc, allele, gene, "T1", "Transcript", csq, "-", "-", "-", "-", "-", "-", extra),
          collapse = "\t")
  f = write_gz(c(
    "## ENSEMBL VARIANT EFFECT PREDICTOR v115.2",
    "## Output produced at 2026-09-15 20:41:02",
    "## Extra column keys:",
    "## IMPACT : Subtype of consequence type",
    "## SYMBOL : Gene symbol",
    "## SIFT_pred : SIFT prediction",
    "## SIFT_score : SIFT score",
    paste0("#", paste(cols, collapse = "\t")),
    row("chr1_100_A/G", "chr1:100", "G", "E1", "missense_variant",
        "IMPACT=MODERATE;SYMBOL=TP53;SIFT_pred=deleterious;SIFT_score=0.02;am_class=pathogenic;am_pathogenicity=0.9"),
    row("chr1_200_C/T", "chr1:200", "T", "E2", "synonymous_variant", "IMPACT=LOW;SYMBOL=KRAS")))
  v = parse_vep_text(f)
  expect_equal(v$symbol,   c("TP53", "KRAS"))
  expect_equal(v$sift,     c("deleterious", NA)); expect_equal(v$sift_score, c(0.02, NA))
  expect_equal(v$am_class, c("pathogenic", NA));  expect_equal(v$am_score,   c(0.9, NA))
  expect_false("polyphen" %in% names(v))
  # A text header names its dbSNP/COSMIC releases; this one has neither line
  expect_false(any(c("dbsnp", "cosmic") %in% names(v)))
})

test_that("the text path reads Existing_variation from its own column, not from Extra", {
  cols = c("Uploaded_variation", "Location", "Allele", "Gene", "Feature", "Feature_type",
           "Consequence", "cDNA_position", "CDS_position", "Protein_position", "Amino_acids",
           "Codons", "Existing_variation", "Extra")
  row = function(vid, loc, allele, existing)
    paste(c(vid, loc, allele, "E1", "T1", "Transcript", "missense_variant",
            "-", "-", "-", "-", "-", existing, "IMPACT=MODERATE;SYMBOL=TP53"), collapse = "\t")
  f = write_gz(c(
    "## ENSEMBL VARIANT EFFECT PREDICTOR v115.2",
    "## COSMIC version 99",
    "## dbSNP version 156",
    "## Extra column keys:",
    "## IMPACT : Subtype of consequence type",
    "## SYMBOL : Gene symbol",
    "## CLIN_SIG : ClinVar clinical significance of the dbSNP variant",
    paste0("#", paste(cols, collapse = "\t")),
    row("chr1_100_A/G", "chr1:100", "G", "rs886974256"),
    row("chr1_200_C/T", "chr1:200", "T", "rs772325487,COSV100527437"),
    row("chr1_300_G/A", "chr1:300", "A", "-")))
  v = parse_vep_text(f)
  expect_equal(v$existing, c("rs886974256", "rs772325487,COSV100527437", NA))
  expect_equal(v$dbsnp,    c("rs886974256", "rs772325487", NA))
  expect_equal(v$cosmic,   c(NA, "COSV100527437", NA))
})

test_that("vep_cache_sources reads both header shapes and stays agnostic without a VEP line", {
  expect_equal(vep_cache_sources('##VEP="v115" dbSNP="156" COSMIC="99"'),   c(dbsnp = TRUE,  cosmic = TRUE))
  expect_equal(vep_cache_sources('##VEP="v115" assembly="T2T-CHM13v2.0"'), c(dbsnp = FALSE, cosmic = FALSE))
  expect_equal(vep_cache_sources(c("## ENSEMBL VARIANT EFFECT PREDICTOR v115", "## dbSNP 156")),
               c(dbsnp = TRUE, cosmic = FALSE))
  expect_equal(vep_cache_sources(c("## ENSEMBL VARIANT EFFECT PREDICTOR v115",
                                   "## dbSNP version 156", "## COSMIC version 99")),
               c(dbsnp = TRUE, cosmic = TRUE))
  expect_equal(vep_cache_sources("##fileformat=VCFv4.2"), c(dbsnp = NA, cosmic = NA))
})

test_that("a VEP text header describing its Extra keys does not read as a dbSNP-carrying cache", {
  # Every VEP text header carries this line, whether or not the cache has dbSNP at all
  t2t = c("## ENSEMBL VARIANT EFFECT PREDICTOR v115.2",
          "## assembly version T2T-CHM13v2.0",
          "## Extra column keys:",
          "## CLIN_SIG : ClinVar clinical significance of the dbSNP variant",
          "## SOMATIC : Somatic status of existing variant")
  expect_equal(vep_cache_sources(t2t), c(dbsnp = FALSE, cosmic = FALSE))
})

test_that("extract_extra_keys matches extract_extra_key and keeps '=' inside a value", {
  ex = c("SYMBOL=TP53;HGVSp=ENSP1:p.A1T;NOTE=a=b", "-", NA, "SYMBOL=KRAS")
  out = extract_extra_keys(ex, c("SYMBOL", "NOTE", "MISSING"))
  expect_equal(out$SYMBOL,  c("TP53", NA, NA, "KRAS"))
  expect_equal(out$NOTE,    c("a=b", NA, NA, NA))
  expect_equal(out$MISSING, rep(NA_character_, 4))
  expect_equal(extract_extra_key(ex, "SYMBOL"), out$SYMBOL)
})

# --- vaf_provenance() -------------------------------------------------------

# Write a minimal gzipped VCF header (plus one record, so the scan has to stop on its own)
make_vcf_gz = function(path, source_line = NULL) {
  lines = c("##fileformat=VCFv4.2")
  if (!is.null(source_line)) lines = c(lines, paste0("##source=", source_line))
  lines = c(lines,
            "##FORMAT=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE1",
            "chr1\t100\t.\tA\tT\t30\tPASS\t.\tGT:AF\t0/1:0.4")
  con = gzfile(path, "wb")
  writeLines(lines, con)
  close(con)
  path
}

test_that("vaf_provenance returns NULL when there is nothing to describe", {
  expect_null(vaf_provenance(NULL))
  expect_null(vaf_provenance(character(0)))
  expect_null(vaf_provenance(NA_character_))
  expect_null(vaf_provenance(""))
})

test_that("vaf_provenance reports the path and the declared ##source", {
  d = withr::local_tempdir()
  f = make_vcf_gz(file.path(d, "somatic.vcf.gz"), source_line = "Clair3")

  prov = vaf_provenance(f, sample_dir = d)
  expect_equal(prov$paths, "somatic.vcf.gz")   # relative to sample_dir
  expect_equal(prov$sources, "Clair3")
})

test_that("vaf_provenance keeps the absolute path when it is outside sample_dir", {
  d = withr::local_tempdir()
  f = make_vcf_gz(file.path(d, "somatic.vcf.gz"), source_line = "Clair3")

  prov = vaf_provenance(f, sample_dir = file.path(d, "elsewhere"))
  expect_equal(prov$paths, f)
})

test_that("vaf_provenance handles several files and a missing ##source", {
  d = withr::local_tempdir()
  snvs  = make_vcf_gz(file.path(d, "snvs.vcf.gz"),  source_line = "ClairS")
  indel = make_vcf_gz(file.path(d, "indel.vcf.gz"), source_line = NULL)

  prov = vaf_provenance(c(snvs, indel), sample_dir = d)
  expect_equal(prov$paths, c("snvs.vcf.gz", "indel.vcf.gz"))
  expect_equal(prov$sources, "ClairS")   # deduped; the second file declares none
})

test_that("vaf_provenance does not fail on a path that does not exist", {
  prov = vaf_provenance("/nonexistent/somatic.vcf.gz")
  expect_equal(prov$paths, "/nonexistent/somatic.vcf.gz")
  expect_length(prov$sources, 0L)
})

# --- ClairS-TO Verdict status ---------------------------------------------------

write_verdict = function(row) {
  f = tempfile(fileext = ".verdict_status.tsv")
  writeLines(c("status\tpurity\tploidy\tpurity_source\tmessage", row), f)
  f
}

test_that("a skipped Verdict reads as a specific germline warning", {
  f = write_verdict(paste("skipped\t0.66\t1.99\tascat",
    "[WARNING] Tumor purity estimation 0.66 is higher than 0.6, not applying verdict tagging!", sep = "\t"))
  v = parse_verdict_status(f)
  expect_equal(v$status, "skipped")
  expect_equal(v$purity, 0.66)
  expect_equal(v$purity_source, "ascat")
  expect_equal(verdict_note(v), paste0(
    "ClairS-TO germline tagging (Verdict) was skipped: Tumor purity estimation 0.66 is higher than 0.6, ",
    "not applying verdict tagging; purity 0.66 from ASCAT. Tumour-only calls likely contain many germline variants."))
})

test_that("Verdict not_run gives a short note, applied and absent give none", {
  expect_match(verdict_note(parse_verdict_status(write_verdict("not_run\tNA\tNA\tnone\t"))),
               "did not run")
  expect_null(verdict_note(parse_verdict_status(write_verdict("applied\t0.45\t2.01\tascat\t"))))
  expect_null(parse_verdict_status(NULL))
  expect_null(parse_verdict_status("/no/such/file.tsv"))
  expect_null(verdict_note(NULL))
  # NA purity and an empty message still make a readable sentence
  expect_match(verdict_note(parse_verdict_status(write_verdict("skipped\tNA\tNA\tnone\t"))),
               "skipped: no reason recorded; purity unknown from no estimate")
})

test_that("build_overview carries the Verdict status from outputs$verdict_status", {
  f = write_verdict("skipped\t0.82\t1.99\tascat\tpurity too high")
  ov = build_overview(NULL, list(), list(), NULL, NULL, list(),
                      list(outputs = list(mode = "tumour-only", verdict_status = f)))
  expect_true(ov$tumour_only)
  expect_equal(ov$verdict$status, "skipped")
  expect_null(build_overview(NULL, list(), list(), NULL, NULL, list(),
                             list(outputs = list(mode = "tumour-only")))$verdict)
})

# --- DeepSomatic genotypes (REP-16) ---------------------------------------------

test_that("DeepSomatic's conventional GT 1/1 is blanked, per CALLER tag or for a DeepSomatic-only VCF", {
  rec = function(pos, info, s) list(fixed = c("chr1", pos, ".", "A", "G", ".", "PASS", info), samples = s)
  # A merged VCF: INFO/CALLER decides per record
  merged = parse_caller_vcf(write_vcf("GT:DP:AF:PS", "TUM",
    list(rec("100", "CALLER=deepsomatic;SOMATIC", "1/1:12:0.33:."),
         rec("200", "CALLER=clairs-to", "0/1:30:0.40:200")),
    extra_header = c("##source=ClairS-TO", "##DeepVariant_version=1.10.0",
                     '##INFO=<ID=CALLER,Number=1,Type=String,Description="Variant caller">')))
  expect_equal(merged$vcf_caller, c("deepsomatic", "clairs-to"))
  expect_equal(merged$gt, c(NA, "0/1"))
  expect_equal(merged$vaf, c(0.33, 0.40))    # only the genotype goes
  # DeepSomatic alone (D3): no CALLER tag, a DeepVariant header and no other caller's ##source
  ds = parse_caller_vcf(write_vcf("GT:DP:VAF:PS", "TUM", list(rec("100", "SOMATIC", "1/1:12:0.33:.")),
                                  extra_header = "##DeepVariant_version=1.10.0"))
  expect_equal(ds$vcf_caller, "deepsomatic")
  expect_true(is.na(ds$gt))
  # ClairS: untouched
  cl = parse_caller_vcf(write_vcf("GT:DP:AF", "TUM", list(rec("100", ".", "1/1:12:0.9")),
                                  extra_header = "##source=ClairS"))
  expect_equal(cl$gt, "1/1")
  expect_true(is.na(cl$vcf_caller))
})

test_that("build_variant_table counts the rows whose GT was blanked as DeepSomatic's", {
  vep = data.table(chrom = "chr1", pos = c(100L, 200L), ref = "A", alt = "G", symbol = c("G1", "G2"),
                   gene_id = NA_character_, consequence = "missense_variant", impact = "MODERATE",
                   hgvsp = NA_character_, existing = NA_character_, coord_space = "vcf")
  vaf = data.table(chrom = "chr1", pos = c(100L, 200L), ref = "A", alt = "G", vaf = c(0.3, 0.4),
                   dp = 10L, gt = c(NA, "0/1"), ps = NA_character_, caller = "somatic",
                   vcf_caller = c("deepsomatic", "clairs-to"))
  vt = build_variant_table(vep, vaf)
  expect_equal(attr(vt, "n_gt_deepsomatic"), 1L)
  expect_false("vcf_caller" %in% names(vt))
  expect_equal(attr(build_variant_table(vep, vaf[, !"vcf_caller"]), "n_gt_deepsomatic"), 0L)
})

# --- c./p. notation, the transcript it is on, and the column order ------------------------------

hgvs_format = paste(csq_base, "Feature|EXON|INTRON|HGVSc|HGVSp|CANONICAL|MANE_SELECT", sep = "|")

test_that("the row kept per variant and gene is the best impact, then MANE Select, then canonical", {
  # One variant, four transcripts of TP53: a higher-impact non-canonical one, and three MODERATE ones listed non-canonical first
  v = parse_vep_vcf(write_csq_vcf(hgvs_format, c(
    paste("G|missense_variant|MODERATE|TP53|E1|ENST3|2/5||ENST3.1:c.30A>G|ENSP3.1:p.Lys10Arg||",
          "G|missense_variant|MODERATE|TP53|E1|ENST2|4/11||ENST2.4:c.524A>G|ENSP2.4:p.Arg175His|YES|",
          "G|missense_variant|MODERATE|TP53|E1|ENST1|5/11||ENST1.9:c.641A>G|ENSP1.9:p.His214Arg||NM_000546.6",
          sep = ","),
    paste("G|intron_variant|MODIFIER|KRAS|E2|ENST9||3/4|ENST9.2:c.451-12A>G|||",
          "G|synonymous_variant|LOW|KRAS|E2|ENST8|2/6||ENST8.1:c.66A>G|ENSP8.1:p.Leu22%3D|YES|",
          sep = ","))))
  expect_true(all(c("hgvsc", "exon_n", "intron_n", "mane_select") %in% names(v)))
  expect_false(any(c("mane_type", "mane_plus") %in% names(v)))   # not declared, so no column
  raw_p = copy(v$hgvsp)
  vt = build_variant_table(v, NULL)
  setkey(vt, symbol)
  # MANE Select wins over the canonical flag and over VEP's order
  expect_equal(vt["TP53"]$transcript, "ENST1")
  expect_equal(vt["TP53"]$hgvsc, "c.641A>G")
  expect_equal(vt["TP53"]$hgvsp, "p.His214Arg")
  expect_equal(vt["TP53"]$exon, "exon 5/11")
  # Impact still comes first: the LOW coding row beats the MODIFIER one listed before it; %3D is decoded
  expect_equal(vt["KRAS"]$transcript, "ENST8")
  expect_equal(vt["KRAS"]$hgvsp, "p.Leu22=")
  expect_equal(vt["KRAS"]$exon, "exon 2/6")
  # The parser's table still holds the raw notation (R/hmf.R reads it)
  expect_setequal(v$hgvsp, raw_p)   # build_variant_table() reorders vep_data in place, nothing more
  expect_false(any(c("exon_n", "intron_n", "mane_select", "mane_type", "mane_plus", "mane_rank",
                     "feature", "canonical") %in% names(vt)))
  # Only MANE_SELECT declared: the RefSeq id alone labels the row
  expect_equal(vt["TP53"]$mane, "Select")
  expect_true(is.na(vt["KRAS"]$mane))
})

test_that("without a MANE field the canonical transcript breaks the tie (T2T), and an intron is labelled", {
  fmt = paste(csq_base, "Feature|EXON|INTRON|HGVSc|HGVSp|CANONICAL", sep = "|")
  v = parse_vep_vcf(write_csq_vcf(fmt, paste(
    "G|intron_variant|MODIFIER|ATM|E1|T_A||7/20|T_A.1:c.900+5A>G||",
    "G|intron_variant|MODIFIER|ATM|E1|T_B||9/62|T_B.1:c.1065+5A>G||YES", sep = ",")))
  vt = build_variant_table(v, NULL)
  expect_equal(vt$transcript, "T_B")
  expect_equal(vt$hgvsc, "c.1065+5A>G")
  expect_equal(vt$exon, "intron 9/62")
  expect_true(is.na(vt$hgvsp))
})

test_that("c. notation and exon numbers are columns only when the VEP run declared them", {
  v = parse_vep_vcf(write_csq_vcf(paste(csq_base, "Feature|HGVSp", sep = "|"),
                                  "G|missense_variant|MODERATE|TP53|E1|ENST1|ENSP1.1:p.Arg175His"))
  vt = build_variant_table(v, NULL)
  expect_false(any(c("hgvsc", "exon") %in% names(vt)))
  expect_equal(vt$hgvsp, "p.Arg175His")
  expect_equal(vt$transcript, "ENST1")
  s = vep_annotation_summary(attr(vt, "vep_fields"))
  expect_false(s[source == "HGVS c. notation"]$present)
  expect_false(s[source == "MANE"]$present)
  expect_false("mane" %in% names(vt))
})

test_that("the text path reads HGVSc, EXON and MANE_SELECT from Extra", {
  cols = c("Uploaded_variation", "Location", "Allele", "Gene", "Feature", "Feature_type",
           "Consequence", "Existing_variation", "Extra")
  row = function(tx, extra) paste(c("chr1_100_A/G", "chr1:100", "G", "E1", tx, "Transcript",
                                    "missense_variant", "-", extra), collapse = "\t")
  f = write_gz(c(
    "## ENSEMBL VARIANT EFFECT PREDICTOR v115.2",
    "## HGVSc : HGVS coding sequence name",
    "## EXON : Exon number(s) / total",
    "## INTRON : Intron number(s) / total",
    "## MANE_SELECT : MANE Select transcript",
    paste0("#", paste(cols, collapse = "\t")),
    row("ENST2", "IMPACT=MODERATE;SYMBOL=TP53;EXON=4/11;HGVSc=ENST2.4:c.524A>G;HGVSp=ENSP2.4:p.Arg175His"),
    row("ENST1", "IMPACT=MODERATE;SYMBOL=TP53;EXON=5/11;HGVSc=ENST1.9:c.641A>G;HGVSp=ENSP1.9:p.His214Arg;MANE_SELECT=NM_000546.6")))
  vt = build_variant_table(parse_vep_text(f), NULL)
  expect_equal(nrow(vt), 1L)
  expect_equal(c(vt$transcript, vt$hgvsc, vt$hgvsp, vt$exon), c("ENST1", "c.641A>G", "p.His214Arg", "exon 5/11"))
  expect_equal(vt$mane, "Select")
})

test_that("short_hgvs strips only a transcript or protein prefix and is idempotent", {
  x = c("ENST00000288602.11:c.1799T>A", "ENSP00000288602.7:p.Val600Glu", "NM_004333.6:c.1799T>A",
        "ENSP1.1:p.Leu22%3D", "p.Val600Glu", "", NA)
  want = c("c.1799T>A", "p.Val600Glu", "c.1799T>A", "p.Leu22=", "p.Val600Glu", NA, NA)
  expect_equal(short_hgvs(x), want)
  expect_equal(short_hgvs(short_hgvs(x)), want)
  expect_equal(exon_label(c("3/11", "", NA, "2/5"), c("", "2/10", NA, "9/9")),
               c("exon 3/11", "intron 2/10", NA, "exon 2/5"))
})

test_that("columns come out in reading order whatever order the annotations were declared in", {
  fmt = paste(csq_base, "SIFT|ClinVar_CLNSIG|ClinVar|am_class|am_pathogenicity|HGVSp|HGVSc|EXON|Feature|CADD_PHRED", sep = "|")
  v = parse_vep_vcf(write_csq_vcf(fmt, "G|missense_variant|MODERATE|TP53|E1|deleterious(0.01)|Pathogenic|12|likely_pathogenic|0.9|P1:p.A1T|T1:c.1G>A|1/2|T1|25",
                                  extra_header = '##VEP="v115" COSMIC="99" dbSNP="156"'))
  vt = build_variant_table(v, NULL)
  expect_equal(names(vt), c("symbol", "hgvsp", "hgvsc", "consequence", "impact", "vaf", "dp", "clinvar",
                            "am_class", "cosmic", "chrom", "pos", "ref", "alt", "exon", "transcript",
                            "gt", "ps", "callers", "clinvar_id", "dbsnp", "am_score", "sift", "sift_score",
                            "cadd"))
  expect_true(all(names(vt) %in% SNV_DISPLAY_COLUMNS))
})

# --- MANE status and gene role columns ----------------------------------------------------------

mane_format = paste(csq_base, "Feature|HGVSp|CANONICAL|MANE|MANE_SELECT|MANE_PLUS_CLINICAL", sep = "|")

test_that("the CSQ path labels MANE Select / Plus Clinical, and ranks Select > Plus Clinical > canonical", {
  v = parse_vep_vcf(write_csq_vcf(mane_format, c(
    # TP53: canonical first, Plus Clinical second, Select last -> Select
    paste("G|missense_variant|MODERATE|TP53|E1|ENST_C|P:p.A1T|YES|||",
          "G|missense_variant|MODERATE|TP53|E1|ENST_P|P:p.A2T||MANE_Plus_Clinical||NM_P.1",
          "G|missense_variant|MODERATE|TP53|E1|ENST_S|P:p.A3T||MANE_Select|NM_S.1|",
          sep = ","),
    # BRCA2: canonical first, Plus Clinical second -> Plus Clinical beats the canonical flag
    paste("G|missense_variant|MODERATE|BRCA2|E2|ENST_C2|P:p.A4T|YES|||",
          "G|missense_variant|MODERATE|BRCA2|E2|ENST_P2|P:p.A5T||MANE_Plus_Clinical||NM_P.2",
          sep = ","),
    # KRAS: no MANE transcript at all -> canonical, blank label
    paste("G|missense_variant|MODERATE|KRAS|E3|ENST_X|P:p.A6T||||",
          "G|missense_variant|MODERATE|KRAS|E3|ENST_C3|P:p.A7T|YES|||",
          sep = ","))))
  expect_true(all(c("mane_type", "mane_select", "mane_plus") %in% names(v)))
  vt = build_variant_table(v, NULL)
  setkey(vt, symbol)
  expect_equal(vt["TP53"]$transcript, "ENST_S");  expect_equal(vt["TP53"]$mane, "Select")
  expect_equal(vt["BRCA2"]$transcript, "ENST_P2"); expect_equal(vt["BRCA2"]$mane, "Plus Clinical")
  expect_equal(vt["KRAS"]$transcript, "ENST_C3");  expect_true(is.na(vt["KRAS"]$mane))
  expect_equal(match("mane", names(vt)), match("transcript", names(vt)) + 1L)
  expect_false(any(c("mane_type", "mane_select", "mane_plus", "mane_rank") %in% names(vt)))
  expect_true(vep_annotation_summary(attr(vt, "vep_fields"))[source == "MANE"]$present)
})

test_that("the MANE type field decides, the RefSeq-id fields are only the fallback", {
  # Type says Plus Clinical, both id fields set: the type wins
  expect_equal(mane_label("MANE_Plus_Clinical", "NM_1.1", "NM_2.1"), "Plus Clinical")
  expect_equal(mane_label(c("mane_select", "", NA, NA), c(NA, "NM_1", "", NA), c(NA, NA, "NM_2", NA)),
               c("Select", "Select", "Plus Clinical", NA))
  # Only MANE_PLUS_CLINICAL declared
  expect_equal(mane_label(NULL, NULL, c("NM_2.1", "")), c("Plus Clinical", NA))
})

test_that("a CHM13 run (MANE declared, empty on every row) has no mane column and the canonical flag decides", {
  # VEP's own field order: the MANE fields sit mid-CSQ, so a filled field follows them
  fmt = paste(csq_base, "Feature|CANONICAL|MANE|MANE_SELECT|MANE_PLUS_CLINICAL|HGVSp", sep = "|")
  v = parse_vep_vcf(write_csq_vcf(fmt, paste(
    "G|missense_variant|MODERATE|TP53|E1|T_A||||||P:p.A1T",
    "G|missense_variant|MODERATE|TP53|E1|T_B|YES||||P:p.A2T", sep = ","),
    extra_header = '##VEP="v115.2" assembly="T2T-CHM13v2.0"'))
  expect_true(all(is.na(v$mane_type)))           # declared, so the column exists, all NA
  vt = build_variant_table(v, NULL)
  expect_false("mane" %in% names(vt))
  expect_equal(vt$transcript, "T_B")
  # The footnote's cue: the fields were declared, nothing filled them
  expect_true(vep_annotation_summary(attr(vt, "vep_fields"))[source == "MANE"]$present)
})

test_that("the text path reads MANE from Extra, absent on the rows without it", {
  cols = c("Uploaded_variation", "Location", "Allele", "Gene", "Feature", "Feature_type",
           "Consequence", "Existing_variation", "Extra")
  row = function(vid, tx, extra) paste(c(vid, "chr1:100", "G", "E1", tx, "Transcript",
                                         "missense_variant", "-", extra), collapse = "\t")
  hdr = c("## ENSEMBL VARIANT EFFECT PREDICTOR v115.2",
          "## MANE : MANE transcript type",
          "## MANE_SELECT : MANE Select transcript",
          "## MANE_PLUS_CLINICAL : MANE Plus Clinical transcript",
          paste0("#", paste(cols, collapse = "\t")))
  f = write_gz(c(hdr,
    row("chr1_100_A/G", "ENST2", "IMPACT=MODERATE;SYMBOL=TP53;CANONICAL=YES"),
    row("chr1_100_A/G", "ENST1", "IMPACT=MODERATE;SYMBOL=TP53;MANE=MANE_Select;MANE_SELECT=NM_000546.6"),
    row("chr1_200_C/T", "ENST3", "IMPACT=MODERATE;SYMBOL=BRCA2;CANONICAL=YES"),
    row("chr1_200_C/T", "ENST4", "IMPACT=MODERATE;SYMBOL=BRCA2;MANE=MANE_Plus_Clinical;MANE_PLUS_CLINICAL=NM_1.1"),
    row("chr1_300_G/A", "ENST5", "IMPACT=MODERATE;SYMBOL=KRAS")))
  vt = build_variant_table(parse_vep_text(f), NULL)
  setkey(vt, symbol)
  expect_equal(vt["TP53"]$transcript, "ENST1");  expect_equal(vt["TP53"]$mane, "Select")
  expect_equal(vt["BRCA2"]$transcript, "ENST4"); expect_equal(vt["BRCA2"]$mane, "Plus Clinical")
  expect_true(is.na(vt["KRAS"]$mane))

  # The same keys declared but never filled (a CHM13 text run): no column
  f2 = write_gz(c(hdr, row("chr1_300_G/A", "ENST5", "IMPACT=MODERATE;SYMBOL=KRAS")))
  expect_false("mane" %in% names(build_variant_table(parse_vep_text(f2), NULL)))
})

test_that("role is a column of its own, after symbol, from the roles table; absent without one", {
  roles = data.table(gene = c("MYC", "TP53", "NOTCH1"), role = c("oncogene", "tsg", "both"))
  vt = build_variant_table(make_vep(), NULL, roles = roles)
  setkey(vt, symbol)
  expect_equal(vt[c("MYC", "TP53", "KRAS")]$role, c("oncogene", "TSG", NA))
  expect_equal(names(vt)[1:2], c("symbol", "role"))
  expect_type(vt$role, "character")
  # The label never rides in the symbol cell (the panel filter splits it)
  expect_equal(sort(vt$symbol), c("KRAS", "MYC", "TP53"))
  expect_equal(build_variant_table(make_vep(), NULL,
                                   roles = data.table(gene = "NOTCH1", role = "both"))$role,
               rep(NA_character_, 3))   # lists with roles, none hit: still a column
  expect_false("role" %in% names(build_variant_table(make_vep(), NULL)))
  expect_false("role" %in% names(build_variant_table(make_vep(), NULL,
                                                     roles = data.table(gene = character(), role = character()))))
  # The caller's vep_data gets no display column by reference (R/hmf.R reads it next)
  v = make_vep()
  build_variant_table(v, NULL, roles = roles)
  expect_false(any(c("role", "mane") %in% names(v)))
})

test_that("role and mane take their places in the reading order", {
  fmt = paste(csq_base, "Feature|HGVSc|HGVSp|EXON|MANE_SELECT", sep = "|")
  v = parse_vep_vcf(write_csq_vcf(fmt, "G|missense_variant|MODERATE|TP53|E1|T1|T1:c.1G>A|P1:p.A1T|1/2|NM_1.1"))
  vt = build_variant_table(v, NULL, roles = data.table(gene = "TP53", role = "tsg"))
  expect_equal(names(vt), c("symbol", "role", "hgvsp", "hgvsc", "consequence", "impact", "vaf", "dp",
                            "cosmic", "chrom", "pos", "ref", "alt", "exon", "transcript", "mane",
                            "gt", "ps", "callers", "dbsnp"))
  expect_equal(c(vt$role, vt$mane), c("TSG", "Select"))
})

test_that("role and mane survive the sidecar, the slim table and the Show-all column spec", {
  roles = data.table(gene = "TP53", role = "tsg")
  fmt = paste(csq_base, "Feature|HGVSp|MANE_SELECT", sep = "|")
  v = parse_vep_vcf(write_csq_vcf(fmt, c("G|missense_variant|MODERATE|TP53|E1|T1|P1:p.A1T|NM_1.1",
                                          "G|synonymous_variant|LOW|KRAS|E2|T2||")))
  vt = build_variant_table(v, NULL, roles = roles)
  slim = slim_variant_table(vt, list(), "slim")
  expect_equal(names(slim), names(vt))
  spec = snv_column_spec(snv_display_table(vt))
  expect_match(spec, '["role","role","string",1,null]', fixed = TRUE)
  expect_match(spec, '["mane","mane","string",1,null]', fixed = TRUE)
  # An all-NA role column (no gene of the sample has one) is still a string column, or Show all
  # would convert every real label in it to null
  none = build_variant_table(copy(v), NULL, roles = data.table(gene = "MYC", role = "oncogene"))
  expect_match(snv_column_spec(snv_display_table(none)), '["role","role","string",1,null]', fixed = TRUE)
  f = tempfile(fileext = ".tsv.gz")
  write_full_variant_table(vt, f)
  back = fread(f, na.strings = c("", "NA"))
  expect_equal(back$role, vt$role)
  expect_equal(back$mane, vt$mane)
  # NA, not "": fwrite() would write "" quoted, and the Show-all parser reads it as null anyway
  expect_false(any(vt$role %in% ""))
  expect_false(any(vt$mane %in% ""))
})

# --- CSQ fields empty to the end of every entry --------------------------------------------------

test_that("declared CSQ fields empty at the end of every entry parse as missing, not an error", {
  # strsplit() drops a trailing empty field, so when the last declared fields are empty in EVERY
  # entry no row reaches their index and tstrsplit(keep =) stopped ("'keep' should contain
  # integer values"). The CHM13 MANE fields are such a block when VEP writes them last
  fmt = paste(csq_base, "Feature|HGVSp|CANONICAL|MANE|MANE_SELECT|MANE_PLUS_CLINICAL", sep = "|")
  v = parse_vep_vcf(write_csq_vcf(fmt, c(
    "G|missense_variant|MODERATE|TP53|E1|T_A|P:p.A1T||||",
    paste("G|missense_variant|MODERATE|KRAS|E2|T_B|P:p.A2T|YES|||",
          "G|missense_variant|MODERATE|KRAS|E2|T_C|||||", sep = ","))))
  expect_equal(nrow(v), 3L)
  expect_equal(v$symbol, c("TP53", "KRAS", "KRAS"))
  expect_equal(v$hgvsp, c("P:p.A1T", "P:p.A2T", NA))
  expect_equal(v$canonical, c(NA, "YES", NA))
  expect_true(all(is.na(v$mane_type)))
  vt = build_variant_table(v, NULL)
  expect_false("mane" %in% names(vt))
  expect_equal(vt[symbol == "KRAS"]$transcript, "T_B")
})

test_that("a CSQ-less record keeps NA fields, not the text 'NA', when the first field is kept", {
  # VEP writes a record it cannot annotate with no CSQ at all; the trailing-"|" padding must not
  # turn that NA entry into the string "NA|" (visible when a kept field is declared first)
  f = write_gz(c(
    "##fileformat=VCFv4.2",
    '##INFO=<ID=CSQ,Number=.,Type=String,Description="Format: Consequence|IMPACT|SYMBOL|Gene">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "chr1\t100\t.\tA\tG\t.\tPASS\tCSQ=missense_variant|MODERATE|TP53|E1",
    "chr1\t200\t.\tC\tT\t.\tPASS\tDP=3"))
  v = parse_vep_vcf(f)
  expect_false(any(v$consequence %in% "NA"))
  expect_true("missense_variant" %in% v$consequence)
})

# --- variant_id shapes the text path must not misread ------------------------

vep_text_rows = function(rows) {
  cols = c("Uploaded_variation", "Location", "Allele", "Gene", "Feature", "Feature_type",
           "Consequence", "cDNA_position", "CDS_position", "Protein_position", "Amino_acids",
           "Codons", "Existing_variation", "Extra")
  write_gz(c("## ENSEMBL VARIANT EFFECT PREDICTOR v115.2",
             paste0("#", paste(cols, collapse = "\t")),
             vapply(rows, function(r)
               paste(c(r[1], r[2], r[3], "E1", "T1", "Transcript", "missense_variant",
                       "-", "-", "-", "-", "-", "-",
                       paste0("IMPACT=MODERATE;SYMBOL=", r[4], if (length(r) > 4) paste0(";", r[5]))),
                     collapse = "\t"), character(1))))
}

test_that("an rsID variant_id gives no alleles: alt comes from Allele, ref is unknown", {
  v = parse_vep_text(vep_text_rows(list(c("rs121913529", "chr12:25245350", "T", "KRAS"),
                                        c("chr1_100_A/G", "chr1:100", "G", "TP53"))))
  expect_equal(v$chrom, c("chr12", "chr1"))
  expect_equal(v$pos, c(25245350L, 100L))
  expect_equal(v$ref, c(NA, "A"))
  expect_equal(v$alt, c("T", "G"))
})

test_that("an rsID row is counted as VEP classes it: SNV, indel, or unclassified - never indel by default", {
  v = parse_vep_text(vep_text_rows(list(
    c("rs121913529", "chr12:25245350",   "T",  "KRAS"),   # single position, one base: SNV
    c("rs1",         "chr1:500-502",     "-",  "A1"),     # deletion
    c("rs2",         "chr2:600-601",     "TT", "A2"),     # insertion: two-position Location
    c("rs3",         "chr3:700-701",     "G",  "A3"),     # one-base insertion, same allele shape as an SNV
    c("rs4",         "chr4:800",         "C",  "A4", "VARIANT_CLASS=SNV"),
    c("rs5",         "chr5:900",         "C",  "A5", "VARIANT_CLASS=insertion"),  # VEP's class wins
    c("rs6",         "chr6:1000",        "",   "A6"),     # no allele: cannot be classed
    c("chr1_100_A/G", "chr1:100",        "G",  "TP53"),   # alleles from variant_id, as before
    c("chr1_200_AT/A", "chr1:201",       "-",  "TP53"))))
  expect_equal(v$variant_class,
               c("SNV", "indel", "indel", "indel", "SNV", "insertion", NA, NA, NA))
  expect_equal(small_variant_is_snv(v$ref, v$alt, v$variant_class),
               c(TRUE, FALSE, FALSE, FALSE, TRUE, FALSE, NA, TRUE, FALSE))

  # Header card: the rsID SNVs are SNVs, the unclassable row is in neither split
  expect_equal(count_small_variants(v),
               list(total = 9L, snv = 3L, indel = 5L, unclassified = 1L))

  # TMB: variant_table drops variant_class, so the class travels as an attribute keyed by row,
  # and survives slim_variant_table()'s row subsetting
  vt = build_variant_table(v, NULL)
  expect_true(all(is.na(vt$ref[vt$symbol %in% c("KRAS", "A1", "A6")])))
  t = compute_tmb(vt)
  expect_equal(t[c("n_nonsyn", "n_snv", "n_indel", "n_unclassified")],
               list(n_nonsyn = 9L, n_snv = 3L, n_indel = 5L, n_unclassified = 1L))
  expect_equal(t$tmb_snv, round(3 / 30, 2))
  slim = slim_variant_table(vt, list(), "slim")
  expect_equal(compute_tmb(slim)$n_snv, 3L)
  # Without the attribute an rsID row is unclassified, still never an indel
  bare = copy(vt)
  setattr(bare, "variant_class", NULL)
  t0 = compute_tmb(bare)
  expect_equal(t0[c("n_snv", "n_indel", "n_unclassified")],
               list(n_snv = 1L, n_indel = 1L, n_unclassified = 7L))
  b = build_biomarkers(list(), NULL, t, list(small_variants = count_small_variants(v)))
  expect_match(b$tmb$detail, "3 SNVs + 5 indels + 1 unclassified non-syn", fixed = TRUE)
  expect_equal(b$small$detail, "3 SNVs · 5 indels · 1 unclassified")

  # An rsID SNV and a one-base insertion with the same chrom/pos/allele stay two rows and two
  # variants in the header count; the TMB, keyed on chrom/pos/ref/alt alone, sees one variant
  # whose key holds both classes, and leaves it unclassified rather than guess
  w = parse_vep_text(vep_text_rows(list(c("rs7", "chr7:100",     "A", "B1"),
                                        c("rs8", "chr7:100-101", "A", "B1"))))
  expect_equal(count_small_variants(w)[c("snv", "indel")], list(snv = 1L, indel = 1L))
  wt = build_variant_table(w, NULL)
  expect_equal(nrow(wt), 2L)
  expect_equal(compute_tmb(wt)[c("n_nonsyn", "n_unclassified")],
               list(n_nonsyn = 1L, n_unclassified = 1L))
  # variant_key() and the read-view sites take an NA ref without error
  expect_equal(variant_key("chr12", 25245350L, NA, "T", space = "vep"), "chr12|25245350|NA|NA")
  expect_equal(nrow(pileup_sites(vt[is.na(ref)])), 0L)
})

test_that("a multi-allelic variant_id gives each row the ALT its Allele names, and each joins its own VAF", {
  v = parse_vep_text(vep_text_rows(list(
    c("chr1_100_A/C/G",    "chr1:100", "C", "TP53"),
    c("chr1_100_A/C/G",    "chr1:100", "G", "TP53"),
    # VEP trims the shared first base off indel alleles in Allele: AT/A/ATT -> T/-/TT
    c("chr2_201_AT/A/ATT", "chr2:201", "-",  "MYC"),
    c("chr2_201_AT/A/ATT", "chr2:201", "TT", "MYC"),
    # An Allele matching nothing keeps the old behaviour: the last ALT
    c("chr3_300_C/A/T",    "chr3:300", "N", "RB1"))))
  expect_equal(v$ref, c("A", "A", "AT", "AT", "C"))
  expect_equal(v$alt, c("C", "G", "A", "ATT", "T"))

  # A normalised (split) VCF carries one record per ALT; each VEP row must find its own
  vaf = data.table(chrom = c("chr1", "chr1", "chr2", "chr2"), pos = c(100L, 100L, 200L, 200L),
                   ref = c("A", "A", "AT", "AT"), alt = c("C", "G", "A", "ATT"),
                   vaf = c(0.1, 0.2, 0.3, 0.4), dp = 50L, gt = "0/1", ps = NA_character_)
  vt = build_variant_table(v, vaf)
  setkey(vt, chrom, alt)
  expect_equal(vt[.("chr1", "C")]$vaf, 0.1)
  expect_equal(vt[.("chr1", "G")]$vaf, 0.2)
  expect_equal(vt[.("chr2", "A")]$vaf, 0.3)
  expect_equal(vt[.("chr2", "ATT")]$vaf, 0.4)

  # A homopolymer insertion pair: Allele is trimmed (A/AA/AAA -> A, AA), so "AA" is the second ALT,
  # not a verbatim hit on the first; both rows must survive with their own ALT
  expect_equal(vep_pick_alt(rep("chr1_100_A/AA/AAA", 2), c("A", "AA")), c("AA", "AAA"))
})

test_that("the somatic-caller filter on a CSQ VCF ignores the CALLER tag's case", {
  head = paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"), collapse = "\t")
  rec = function(pos, caller, csq)
    paste(c("chr1", pos, ".", "A", "G", ".", "PASS", paste0("CALLER=", caller, ";CSQ=", csq)), collapse = "\t")
  f = write_gz(c(
    "##fileformat=VCFv4.2",
    "##INFO=<ID=CALLER,Number=1,Type=String,Description=\"Caller\">",
    paste0("##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: ", csq_base, "\">"),
    head,
    rec("100", "ClairS",      "G|missense_variant|MODERATE|TP53|E1"),
    rec("200", "DeepSomatic", "G|missense_variant|MODERATE|KRAS|E2"),
    rec("300", "DeepVariant", "G|missense_variant|MODERATE|MYC|E3")))
  v = parse_vep_vcf(f)
  expect_equal(v$symbol, c("TP53", "KRAS"))
  expect_equal(v$caller, c("ClairS", "DeepSomatic"))   # stored as written; only the test ignores case
})

test_that("small variants collapse callers per allele and drop non-PASS, whatever the IDs", {
  head = paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"), collapse = "\t")
  rec = function(pos, id, filter, caller, csq)
    paste(c("chr1", pos, id, "A", "G", ".", filter, paste0("CALLER=", caller, ";CSQ=", csq)), collapse = "\t")
  f = write_gz(c(
    "##fileformat=VCFv4.2",
    "##INFO=<ID=CALLER,Number=1,Type=String,Description=\"Caller\">",
    paste0("##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: ", csq_base, "\">"),
    head,
    rec("100", "clairs_1", "PASS",    "clairs",      "G|missense_variant|MODERATE|TP53|E1"),
    rec("100", "ds_1",     "PASS",    "deepsomatic", "G|missense_variant|MODERATE|TP53|E1"),
    rec("200", "clairs_2", "LowQual", "clairs",      "G|missense_variant|MODERATE|KRAS|E2")))
  v = parse_vep_vcf(f)
  expect_equal(nrow(v), 1L)
  expect_equal(v$id, "clairs_1")
  expect_equal(v$caller, "clairs,deepsomatic")
})
