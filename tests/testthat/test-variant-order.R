# Small-variant table order (order_variants_by_pathogenicity), the shared damaging-predictor
# rule (missense_predictor_flags) and the details-panel groups (snv_detail_groups,
# detail_groups_js, row_details_panel)

ladder_fixture = function() {
  vt = data.table(
    symbol   = c("MOD", "LOWG", "MODIF", "CLIN", "HIGHG", "DMG", "NAIMP"),
    chrom    = "chr1",
    pos      = c(10, 20, 30, 40, 50, 60, 70),
    ref      = "A", alt = "T",
    impact   = c("MODERATE", "LOW", "MODIFIER", "LOW", "HIGH", "MODERATE", NA),
    clinvar  = c(NA, NA, NA, "Likely_pathogenic", NA, NA, NA),
    am_class = c("likely_benign", NA, NA, NA, NA, "likely_pathogenic", NA),
    vaf      = 0.5
  )
  setattr(vt, "vep_fields", c(clinvar = "ClinVar_CLNSIG"))
  setattr(vt, "coord_space", "vcf")
  setattr(vt, "n_gt_deepsomatic", 3L)
  vt
}

test_that("the order follows the pathogenicity ladder", {
  vt = order_variants_by_pathogenicity(ladder_fixture())
  expect_equal(vt$symbol, c("CLIN", "HIGHG", "DMG", "MOD", "LOWG", "MODIF", "NAIMP"))
})

test_that("ClinVar outranks impact, and a damaging predictor lifts only MODERATE rows", {
  vt = data.table(symbol = c("A", "B", "C", "D"), chrom = "chr1", pos = 1:4, ref = "A", alt = "T",
                  impact = c("LOW", "HIGH", "MODERATE", "LOW"),
                  clinvar = c("Pathogenic", NA, NA, NA),
                  sift = c(NA, NA, "deleterious", "deleterious"),
                  polyphen = c(NA, NA, "probably_damaging", "probably_damaging"))
  expect_equal(order_variants_by_pathogenicity(vt)$symbol, c("A", "B", "C", "D"))
  vt2 = copy(vt)[, clinvar := c("Conflicting_classifications_of_pathogenicity", NA, NA, NA)]
  expect_equal(order_variants_by_pathogenicity(vt2)$symbol, c("B", "C", "A", "D"))
})

test_that("ties go to genes with a role, then VAF descending (NA last), then the locus", {
  vt = data.table(
    symbol = c("a", "b", "c", "d", "e", "f"),
    chrom  = c("chr10", "chr2", "chr2", "chrX", "chr2", "chrUn_1"),
    pos    = c(5, 300, 100, 1, 50, 1),
    ref = "A", alt = "T", impact = "MODERATE",
    role   = c(NA, NA, NA, NA, "TSG", NA),
    vaf    = c(0.2, NA, NA, 0.2, 0.1, 0.2)
  )
  out = order_variants_by_pathogenicity(copy(vt), c(paste0("chr", 1:22), "chrX", "chrY"))
  # e has a role; then VAF 0.2 by chromosome (chr10, chrX, unknown contig last); then NA VAFs by position
  expect_equal(out$symbol, c("e", "a", "d", "f", "c", "b"))
  # Without a chromosome list, the natural order: chr2 < chr10 < chrX < others
  out2 = order_variants_by_pathogenicity(copy(vt)[, vaf := NA_real_][, role := NA_character_])
  expect_equal(out2$symbol, c("e", "c", "b", "a", "d", "f"))
})

test_that("a T2T-like table without clinvar, predictors, role or vaf still orders", {
  vt = data.table(symbol = c("x", "y", "z"), chrom = c("chr3", "chr1", "chr1"), pos = c(1, 9, 2),
                  ref = "A", alt = "T", impact = c("LOW", "MODERATE", "LOW"))
  out = order_variants_by_pathogenicity(vt)
  expect_equal(out$symbol, c("y", "z", "x"))
  expect_equal(names(out), c("symbol", "chrom", "pos", "ref", "alt", "impact"))
  # Not even an impact column: locus order only
  vt2 = data.table(chrom = c("chr2", "chr1"), pos = c(1, 1))
  expect_equal(order_variants_by_pathogenicity(vt2)$chrom, c("chr1", "chr2"))
})

test_that("ordering keeps the custom attributes and leaves no helper column", {
  vt = ladder_fixture()
  out = order_variants_by_pathogenicity(vt)
  expect_equal(attr(out, "vep_fields"), c(clinvar = "ClinVar_CLNSIG"))
  expect_equal(attr(out, "coord_space"), "vcf")
  expect_equal(attr(out, "n_gt_deepsomatic"), 3L)
  expect_equal(names(out), names(ladder_fixture()))
  expect_false(any(grepl("^\\.ord_", names(out))))
  # A plain data.frame comes back as a data.table with its attributes
  df = as.data.frame(ladder_fixture())
  attr(df, "coord_space") = "vep"
  o2 = order_variants_by_pathogenicity(df)
  expect_true(is.data.table(o2))
  expect_equal(attr(o2, "coord_space"), "vep")
  expect_equal(o2$symbol[1], "CLIN")
})

test_that("NULL and 0-row input come back as they are", {
  expect_null(order_variants_by_pathogenicity(NULL))
  e = ladder_fixture()[0]
  expect_identical(order_variants_by_pathogenicity(e), e)
})

test_that("the order survives slimming and the sidecar", {
  vt = order_variants_by_pathogenicity(ladder_fixture())
  slim = slim_variant_table(vt, list(), "slim")
  expect_equal(slim$symbol, c("CLIN", "HIGHG", "DMG", "MOD"))
  expect_equal(attr(slim, "coord_space"), "vcf")
  f = tempfile(fileext = ".tsv.gz")
  write_full_variant_table(vt, f)
  expect_equal(fread(f)$symbol, vt$symbol)
})

test_that("missense_predictor_flags: AlphaMissense, then EVE, then SIFT + PolyPhen", {
  vt = data.table(
    am_class  = c("likely_pathogenic", "likely_benign", NA, NA, NA, " Likely_Pathogenic ", ""),
    eve_class = c(NA, "pathogenic", "Pathogenic", NA, NA, NA, "pathogenic"),
    sift      = c(NA, "deleterious", NA, "deleterious", "deleterious", NA, NA),
    polyphen  = c(NA, "probably_damaging", NA, "probably_damaging", "possibly_damaging", NA, NA)
  )
  f = missense_predictor_flags(vt)
  expect_equal(f$am_lp, c(TRUE, FALSE, FALSE, FALSE, FALSE, TRUE, FALSE))
  # An AlphaMissense call (any, even benign or empty) blocks the fallbacks
  expect_equal(f$eve,   c(FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE))
  expect_equal(f$sp,    c(FALSE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE))
  expect_equal(f$any,   f$am_lp | f$eve | f$sp)
  # No predictor column at all: nothing fires
  g = missense_predictor_flags(data.table(impact = c("MODERATE", "HIGH")))
  expect_equal(g$any, c(FALSE, FALSE))
})

test_that("kf_small_variant_flags still gates the predictor rule on MODERATE", {
  vt = data.table(symbol = "G", impact = c("MODERATE", "HIGH"), am_class = "likely_pathogenic")
  f = kf_small_variant_flags(vt)
  expect_equal(f$missense, c(TRUE, FALSE))
  expect_equal(f$am_lp, c(TRUE, FALSE))
})

test_that("snv_detail_groups keeps present columns in group order and drops empty groups", {
  g = snv_detail_groups(c("actions", "symbol", "VAF%", "reads", "dbsnp", "cadd", "extra"))
  expect_equal(vapply(g, `[[`, "", "label"), c("Variant", "Evidence", "Known variant", "Predictors"))
  expect_equal(g[[2]]$columns$name, c("VAF%", "reads"))
  expect_equal(g[[2]]$columns$label, c("VAF (%)", "Reads (alt / depth)"))
  # Columns named in no group are left to the panel's "Other" group, in JS
  expect_false(any(c("actions", "extra") %in% unlist(lapply(g, function(x) x$columns$name))))
  expect_length(snv_detail_groups(character(0)), 0)
  # Every column a table can have is named in some group
  all_named = unlist(lapply(SNV_DETAIL_GROUPS, function(x) names(x$columns)))
  expect_true(all(setdiff(SNV_DISPLAY_COLUMNS, "vaf") %in% all_named))
  expect_true(all(c("VAF%", "reads") %in% all_named))
})

test_that("detail_groups_js serialises the groups with escaped strings", {
  g = list(list(label = 'A "q" </script>', columns = data.table(name = c("x", "VAF%"), label = c("X", "V"))),
           list(label = "Empty", columns = data.table(name = character(), label = character())))
  js = detail_groups_js(g)
  expect_equal(js, paste0('[{"label":"A \\"q\\" \\u003c/script>","columns":[{"name":"x","label":"X"},',
                          '{"name":"VAF%","label":"V"}]},{"label":"Empty","columns":[]}]'))
  expect_equal(detail_groups_js(list()), "[]")
  expect_equal(detail_groups_js(NULL), "[]")
})

test_that("row_details_panel is an empty hidden host keyed by its table", {
  h = as.character(row_details_panel("snv-table"))
  expect_match(h, '<section class="row-details" data-table="snv-table" hidden', fixed = TRUE)
  expect_false(grepl(" id=", h, fixed = TRUE))
})
