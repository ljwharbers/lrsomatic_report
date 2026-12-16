test_that("setup loads without error", {
  expect_true(is.function(load_gene_panel))
})

test_that("load_all_gene_panels resolves per-reference builtins to one entry", {
  for (ref in c("hg38", "t2t")) {
    panels = load_all_gene_panels(gene_lists_root, ref)
    expect_type(panels, "list")
    expect_true("lymphoid" %in% names(panels))
    p = panels[["lymphoid"]]
    expect_true(p$has_coords)
    expect_equal(p$reference, ref)
    expect_true("MYC" %in% p$genes)
    expect_equal(length(p$chrom), length(p$interval_gene))
  }
})

test_that("every builtin panel ships for both references with matching gene sets", {
  # A builtin missing from one reference would be silently unavailable there, and a
  # gene placed on a different chromosome between the two files means a bad liftover.
  hg38      = load_all_gene_panels(gene_lists_root, "hg38")
  t2t       = load_all_gene_panels(gene_lists_root, "t2t")
  expect_setequal(names(hg38), names(t2t))
  expect_true(all(c("lymphoid", "sarcoma") %in% names(hg38)))

  for (nm in names(hg38)) {
    a = hg38[[nm]]; b = t2t[[nm]]
    expect_setequal(a$genes, b$genes)
    expect_equal(a$has_coords, b$has_coords)
    if (!isTRUE(a$has_coords)) next
    chrom_a = setNames(a$chrom, a$interval_gene)
    chrom_b = setNames(b$chrom, b$interval_gene)
    expect_equal(chrom_a[a$interval_gene], chrom_b[a$interval_gene],
                 info = paste("chromosome disagreement in panel", nm))
    for (p in list(a, b)) {
      expect_false(any(is.na(p$start) | is.na(p$end)))
      expect_true(all(p$end >= p$start))
    }
    # A gene scoped to one table under hg38 and the other under t2t would filter the two
    # references' reports differently from the same panel name.
    expect_setequal(a$genes_snv, b$genes_snv)
    expect_setequal(a$genes_sv,  b$genes_sv)
  }
})

# ---- applies_to: which table a panel gene filters ----

# path to a temporary panel TSV with the given body lines
panel_file = function(...) {
  p = tempfile(fileext = ".tsv")
  writeLines(c(...), p)
  p
}

test_that("applies_to splits the gene sets, and blank means both", {
  p = load_gene_panel(panel_file(
    "gene\tchrom\tstart\tend\tapplies_to",
    "BOTH\tchr1\t100\t200\t",
    "ONLYSNV\t\t\t\tsnv",
    "ONLYSV\tchr2\t300\t400\tsv",
    "SPELLED\tchr3\t500\t600\tboth"))

  expect_true(p$has_scopes)
  expect_setequal(p$genes,     c("BOTH", "ONLYSNV", "ONLYSV", "SPELLED"))
  expect_setequal(p$genes_snv, c("BOTH", "ONLYSNV", "SPELLED"))
  expect_setequal(p$genes_sv,  c("BOTH", "ONLYSV", "SPELLED"))
})

test_that("only SV-scoped rows become intervals", {
  p = load_gene_panel(panel_file(
    "gene\tchrom\tstart\tend\tapplies_to",
    "BOTH\tchr1\t100\t200\t",
    "ONLYSNV\t\t\t\tsnv",
    "ONLYSV\tchr2\t300\t400\tsv"))

  expect_true(p$has_coords)
  expect_setequal(p$interval_gene, c("BOTH", "ONLYSV"))
  iv = panel_intervals(p)
  expect_setequal(iv$gene, c("BOTH", "ONLYSV"))
  # The blank chrom of the snv row must not reach the intervals as "chr" —
  # ensure_chr_prefix("") returns "chr", which is nzchar
  expect_false(any(iv$chrom == "chr"))
})

test_that("a panel with no applies_to column filters both tables (sarcoma's contract)", {
  p = load_gene_panel(panel_file("gene\tchrom\tstart\tend",
                                 "A\tchr1\t100\t200",
                                 "B\tchr2\t300\t400"))
  expect_false(p$has_scopes)
  expect_equal(p$genes_snv, p$genes)
  expect_equal(p$genes_sv,  p$genes)
  expect_equal(length(p$interval_gene), 2L)

  # and the shipped sarcoma panel is that case
  s = resolve_gene_panel("sarcoma", gene_lists_root, "hg38")
  expect_false(isTRUE(s$has_scopes))
  expect_equal(s$genes_snv, s$genes)
  expect_equal(s$genes_sv,  s$genes)
})

test_that("coordinates are required for SV-scoped rows and optional for snv rows", {
  # blank applies_to still needs them
  expect_error(
    load_gene_panel(panel_file("gene\tchrom\tstart\tend\tapplies_to",
                               "OK\tchr1\t100\t200\t",
                               "GAPPY\t\t\t\t")),
    "missing or non-numeric coordinates")
  # so does an explicit sv
  expect_error(
    load_gene_panel(panel_file("gene\tchrom\tstart\tend\tapplies_to",
                               "OK\tchr1\t100\t200\tsv",
                               "GAPPY\t\t\t\tsv")),
    "missing or non-numeric coordinates")
  # an snv row may leave them blank
  expect_silent(
    load_gene_panel(panel_file("gene\tchrom\tstart\tend\tapplies_to",
                               "OK\tchr1\t100\t200\tsv",
                               "GAPPY\t\t\t\tsnv")))
})

test_that("an unrecognised applies_to value errors rather than defaulting", {
  expect_error(
    load_gene_panel(panel_file("gene\tapplies_to", "A\tboth", "B\tsnsv")),
    "unrecognised applies_to")
})

test_that("a coordinate panel scoped entirely to snv is not in coordinate mode", {
  # Nothing to match an SV on, however many coordinate columns it carries.
  p = load_gene_panel(panel_file("gene\tchrom\tstart\tend\tapplies_to",
                                 "A\tchr1\t100\t200\tsnv",
                                 "B\tchr2\t300\t400\tsnv"))
  expect_false(p$has_coords)
  expect_null(panel_intervals(p))
  expect_length(p$genes_sv, 0)
})

test_that("the lymphoid builtin scopes its rearrangement partners away from small variants", {
  for (ref in c("hg38", "t2t")) {
    p = resolve_gene_panel("lymphoid", gene_lists_root, ref)
    expect_true(p$has_scopes)
    # 234: FAM46C was dropped as the former name of the already-listed TENT5C
    expect_length(p$genes, 234)
    expect_length(p$genes_sv, 128)
    expect_length(p$genes_snv, 148)
    expect_length(intersect(p$genes_sv, p$genes_snv), 42)
    # Only the SV-scoped genes carry intervals
    expect_equal(length(p$interval_gene), 128L)

    # IGH is a translocation partner, not a coding-mutation target
    expect_true("IGH" %in% p$genes_sv)
    expect_false("IGH" %in% p$genes_snv)
    # MYD88 is the reverse, and so has no interval to match a breakend on
    expect_true("MYD88" %in% p$genes_snv)
    expect_false("MYD88" %in% p$genes_sv)
    expect_false("MYD88" %in% p$interval_gene)
    # MYC is on both lists
    expect_true(all(c("MYC" %in% p$genes_sv, "MYC" %in% p$genes_snv)))
  }
})

test_that("the sarcoma panel carries its fusion partners with hg38 coordinates", {
  p = resolve_gene_panel("sarcoma", gene_lists_root, "hg38")
  expect_true(p$has_coords)
  expect_equal(p$reference, "hg38")
  expect_equal(length(p$genes), 140L)
  # Canonical symbols, not the aliases the source list used.
  expect_true(all(c("EWSR1", "SS18", "MRTFB", "OGA", "KDR", "FLT4", "ERBB2",
                    "H3-3A", "POU2AF3", "DUX4L10") %in% p$genes))
  expect_false(any(c("MKL2", "MGEA5", "VEGFR2", "VEGFR3", "HER2", "SYT",
                     "H3F3A") %in% p$genes))
  # EWSR1's hg38 span, so a T2T file swapped in here would fail.
  expect_equal(p$chrom[p$interval_gene == "EWSR1"], "chr22")
  expect_equal(p$start[p$interval_gene == "EWSR1"], 29268009L)
})

test_that("load_all_gene_panels skips a panel that ships only for another reference", {
  # lymphoid ships for hg38 and t2t only, so an unrelated reference gets nothing:
  # offering it would mean matching another genome's coordinates.
  expect_message(panels <- load_all_gene_panels(gene_lists_root, "hs1"),
                 "ships only for reference")
  expect_false("lymphoid" %in% names(panels))
})

test_that("load_all_gene_panels panel names are lowercase filenames without extension", {
  panels = load_all_gene_panels(gene_lists_root, "hg38")
  expect_true(all(names(panels) == tolower(names(panels))))
})

test_that("resolve_gene_panel treats 'none' as no filtering", {
  expect_null(resolve_gene_panel("none", gene_lists_root))
  expect_null(resolve_gene_panel("NONE", gene_lists_root))
  expect_null(resolve_gene_panel(" none ", gene_lists_root))
  expect_null(resolve_gene_panel(NULL, gene_lists_root))
  expect_null(resolve_gene_panel(NA_character_, gene_lists_root))
})

test_that("resolve_gene_panel loads the builtin variant for the given reference", {
  p = resolve_gene_panel("lymphoid", gene_lists_root, "hg38")
  expect_true(p$has_coords)
  expect_equal(p$reference, "hg38")
  expect_true("MYC" %in% p$genes)
  # MYC's hg38 span, not the T2T one.
  expect_equal(p$start[p$interval_gene == "MYC"], 127735434L)
  expect_equal(resolve_gene_panel("lymphoid", gene_lists_root, "t2t")$reference, "t2t")
})

test_that("resolve_gene_panel loads a symbol-only panel from a file path", {
  tsv = tempfile(fileext = ".tsv")
  writeLines(c("gene", "BRCA1", "BRCA2"), tsv)
  on.exit(unlink(tsv))
  p = resolve_gene_panel(tsv, gene_lists_root, "hg38")
  expect_false(p$has_coords)
  expect_equal(p$genes, c("BRCA1", "BRCA2"))
  expect_null(panel_intervals(p))
})

test_that("resolve_gene_panel errors on an unknown panel rather than silently unfiltering", {
  expect_error(resolve_gene_panel("nonsense", gene_lists_root, "hg38"), "Gene panel not found")
})

test_that("a headerless one-column panel keeps its first symbol", {
  tsv = tempfile(fileext = ".tsv")
  writeLines(c("MYC", "BCL2"), tsv)
  on.exit(unlink(tsv))
  expect_setequal(load_gene_panel(tsv)$genes, c("MYC", "BCL2"))
})

test_that("a panel with a partial coordinate set is an error, not a silent downgrade", {
  tsv = tempfile(fileext = ".tsv")
  writeLines(c("gene\tchrom\tstart", "MYC\tchr8\t127735434"), tsv)
  on.exit(unlink(tsv))
  expect_error(load_gene_panel(tsv), "but not all of")
})

test_that("a coordinate panel declaring the wrong reference is an error", {
  tsv = tempfile(fileext = ".tsv")
  writeLines(c("# reference: hg38",
               "gene\tchrom\tstart\tend", "MYC\tchr8\t127735434\t127742951"), tsv)
  on.exit(unlink(tsv))
  expect_error(load_gene_panel(tsv, "t2t"), "declares reference")
  p = load_gene_panel(tsv, "hg38")
  expect_true(p$has_coords)
  expect_equal(p$reference, "hg38")
  # A reference column works the same way as the comment line.
  tsv2 = tempfile(fileext = ".tsv")
  writeLines(c("gene\tchrom\tstart\tend\treference",
               "MYC\tchr8\t127735434\t127742951\tgrch38"), tsv2)
  on.exit(unlink(tsv2), add = TRUE)
  expect_error(load_gene_panel(tsv2, "t2t"), "declares reference")
  expect_equal(load_gene_panel(tsv2, "hg38")$reference, "hg38")
})

test_that("a panel that declares no reference loads unverified rather than being guessed", {
  tsv = tempfile(fileext = ".tsv")
  writeLines(c("gene\tchrom\tstart\tend", "MYC\tchr8\t127735434\t127742951"), tsv)
  on.exit(unlink(tsv))
  p = load_gene_panel(tsv, "t2t")
  expect_true(p$has_coords)
  expect_equal(p$reference, "")
})

test_that("a symbol-only panel is reference-agnostic", {
  tsv = tempfile(fileext = ".tsv")
  writeLines(c("# reference: hg38", "gene", "MYC"), tsv)
  on.exit(unlink(tsv))
  expect_equal(load_gene_panel(tsv, "t2t")$genes, "MYC")
})

test_that("a coordinate panel with an unparseable coordinate is an error", {
  tsv = tempfile(fileext = ".tsv")
  writeLines(c("gene\tchrom\tstart\tend", "MYC\tchr8\tnot_a_number\t127742951"), tsv)
  on.exit(unlink(tsv))
  expect_error(load_gene_panel(tsv), "missing or non-numeric")
})

test_that("js_col_index_map emits zero-based positions for the client-side filter", {
  expect_equal(js_col_index_map(c("id", "panel_hit")), '{"id":0,"panel_hit":1}')
  expect_equal(js_col_index_map(character(0)), "{}")
})

# ---- Repeatable --gene-panel ---------------------------------------------
#
# optparse would silently keep only the last value, so the pre-scan is the only thing
# standing between "--gene-panel a --gene-panel b" and a report filtered by b alone.

test_that("extract_repeated_option collects every occurrence in both spellings", {
  got = extract_repeated_option(
    c("--sample-dir", "/x", "--gene-panel", "lymphoid", "--sex", "male",
      "--gene-panel=/tmp/a.tsv", "--gene-panel", "sarcoma"),
    "--gene-panel")
  expect_equal(got$values, c("lymphoid", "/tmp/a.tsv", "sarcoma"))
  # Everything else survives, in order, for parse_args() to see.
  expect_equal(got$rest, c("--sample-dir", "/x", "--sex", "male"))
})

test_that("extract_repeated_option leaves argv alone when the flag is absent", {
  args = c("--sample-dir", "/x", "--help")
  got  = extract_repeated_option(args, "--gene-panel")
  expect_equal(got$values, character(0))
  expect_equal(got$rest, args)
})

test_that("extract_repeated_option rejects a trailing flag with no value", {
  expect_error(extract_repeated_option(c("--sex", "male", "--gene-panel"), "--gene-panel"),
               "requires a value")
})

test_that("unique_panel_name keeps colliding user TSVs separately selectable", {
  expect_equal(unique_panel_name("myeloid", c("lymphoid", "sarcoma")), "myeloid")
  expect_equal(unique_panel_name("lymphoid", c("lymphoid")), "lymphoid-custom")
  expect_equal(unique_panel_name("lymphoid", c("lymphoid", "lymphoid-custom")),
               "lymphoid-custom2")
  expect_equal(unique_panel_name("lymphoid",
                                 c("lymphoid", "lymphoid-custom", "lymphoid-custom2")),
               "lymphoid-custom3")
})

# ---- js_facet_defs (tickbox column filters) -------------------------------

test_that("js_facet_defs orders a levelled column by severity, not by count", {
  d = data.table(impact = c("MODIFIER", "MODIFIER", "MODIFIER", "HIGH", "LOW"))
  out = js_facet_defs(d, "impact", levels = list(impact = IMPACT_LEVELS))
  expect_equal(out, '{"impact":{"sep":null,"values":[["HIGH",1],["LOW",1],["MODIFIER",3]]}}')
})

test_that("js_facet_defs puts a value outside the fixed levels after them", {
  d = data.table(impact = c("HIGH", "WEIRD", "WEIRD"))
  out = js_facet_defs(d, "impact", levels = list(impact = IMPACT_LEVELS))
  # WEIRD is the more common value and still sorts after the levelled one.
  expect_lt(regexpr("HIGH", out, fixed = TRUE), regexpr("WEIRD", out, fixed = TRUE))
})

test_that("js_facet_defs counts rows per token, so a split column oversums nrow()", {
  d = data.table(consequence = c("a,b", "a"))
  out = js_facet_defs(d, "consequence", seps = c(consequence = ","))
  expect_equal(out, '{"consequence":{"sep":",","values":[["a",2],["b",1]]}}')
  # 3 token-rows over 2 table rows: the intended semantics, not a defect.
  expect_gt(sum(as.integer(regmatches(out, gregexpr("[0-9]+", out))[[1]])), nrow(d))
})

test_that("js_facet_defs counts a token repeated in one cell once, and trims whitespace", {
  d = data.table(x = c("a,a", "a, b"))
  out = js_facet_defs(d, "x", seps = c(x = ","))
  expect_equal(out, '{"x":{"sep":",","values":[["a",2],["b",1]]}}')
})

test_that("js_facet_defs collapses NA and empty into one null bucket that sorts last", {
  d = data.table(x = c(NA, "", "  ", "a", "b"))
  out = js_facet_defs(d, "x")
  # One bucket of 3 for the three no-value rows, and last despite being the largest.
  expect_equal(out, '{"x":{"sep":null,"values":[["a",1],["b",1],[null,3]]}}')
})

test_that("js_facet_defs keeps values that share a prefix distinct", {
  # Guards against any future move to substring matching: these two must never merge.
  d = data.table(x = c("splice_region_variant", "splice_acceptor_variant"))
  out = js_facet_defs(d, "x")
  expect_match(out, "splice_region_variant", fixed = TRUE)
  expect_match(out, "splice_acceptor_variant", fixed = TRUE)
})

test_that("js_facet_defs omits a column with too few distinct values, loudly", {
  # Both real cases: `callers` is "" for every row on the VEP text path, and the SV table
  # carries a single caller. The column keeps its plain text filter.
  d = data.table(callers = rep("", 3), caller = rep("severus", 3))
  expect_message(js_facet_defs(d, "callers", seps = c(callers = ",")), "0 distinct")
  expect_message(js_facet_defs(d, "caller"), "1 distinct")
  expect_equal(suppressMessages(js_facet_defs(d, c("callers", "caller"))), "{}")
})

test_that("js_facet_defs omits a column with more distinct values than the payload cap", {
  d = data.table(x = as.character(seq_len(FACET_MAX_VALUES + 1L)))
  expect_message(js_facet_defs(d, "x"), "distinct value")
  expect_equal(suppressMessages(js_facet_defs(d, "x")), "{}")
})

test_that("js_facet_defs reports an absent column rather than dropping it silently", {
  # This is the renamed-facet-column alarm: without it the leftover text box looks
  # intentional and the missing dropdown is invisible.
  d = data.table(impact = c("HIGH", "LOW"))
  expect_message(js_facet_defs(d, "consequence"), "not in the table")
  expect_equal(suppressMessages(js_facet_defs(d, c("impact", "consequence"))),
               '{"impact":{"sep":null,"values":[["HIGH",1],["LOW",1]]}}')
})

test_that("js_facet_defs escapes a quote in a value", {
  expect_equal(js_facet_defs(data.table(x = c('a"b', "c")), "x"),
               '{"x":{"sep":null,"values":[["a\\"b",1],["c",1]]}}')
})

test_that("js_facet_defs returns an empty object for no data and no columns", {
  d = data.table(x = c("a", "b"))
  expect_equal(js_facet_defs(NULL, "x"), "{}")
  expect_equal(js_facet_defs(d[0], "x"), "{}")
  expect_equal(js_facet_defs(d, character(0)), "{}")
})

test_that("js_facet_defs output is deterministic and brace-balanced", {
  d = data.table(x = c("b", "a", "c", "a"), y = c("p,q", "q", "p", "r"))
  out = js_facet_defs(d, c("x", "y"), seps = c(y = ","))
  expect_identical(out, js_facet_defs(d, c("x", "y"), seps = c(y = ",")))
  expect_match(out, "^\\{")
  expect_match(out, "\\}$")
  chars = strsplit(out, "")[[1]]
  expect_equal(sum(chars == "{"), sum(chars == "}"))
  expect_equal(sum(chars == "["), sum(chars == "]"))
})

# ---- --gene-lists-dir: the builtin panel set is a directory the caller chooses ----------

test_that("load_all_gene_panels reads builtins from an arbitrary directory", {
  # What --gene-lists-dir buys the caller: a panel set outside the installed tool tree,
  # still resolved as a *builtin* (collapsed .hg38/.t2t pair, embedded in the report)
  # rather than as a user-supplied file.
  dir = withr::local_tempdir()
  writeLines(c("gene", "MYC", "BCL2"), file.path(dir, "custom.hg38.tsv"))
  writeLines(c("gene", "MYC", "BCL2"), file.path(dir, "custom.t2t.tsv"))

  panels = load_all_gene_panels(dir, "hg38")
  expect_named(panels, "custom")
  expect_setequal(panels[["custom"]]$genes, c("MYC", "BCL2"))
  # The bundled panels are replaced, not merged
  expect_false("lymphoid" %in% names(panels))
})

test_that("builtin_panel_path and resolve_gene_panel honour the given directory", {
  dir = withr::local_tempdir()
  writeLines(c("gene", "TP53"), file.path(dir, "custom.tsv"))

  expect_equal(basename(builtin_panel_path(dir, "custom")), "custom.tsv")
  expect_null(builtin_panel_path(dir, "lymphoid"))
  expect_setequal(resolve_gene_panel("custom", dir)$genes, "TP53")
  # A name that is neither in this directory nor a path is still an error, not silent unfiltering
  expect_error(resolve_gene_panel("lymphoid", dir), "Gene panel not found")
})

test_that("a per-reference builtin is picked from the given directory by suffix", {
  dir = withr::local_tempdir()
  writeLines(c("gene", "MYC"), file.path(dir, "custom.hg38.tsv"))
  writeLines(c("gene", "BCL2"), file.path(dir, "custom.t2t.tsv"))

  expect_setequal(resolve_gene_panel("custom", dir, "hg38")$genes, "MYC")
  expect_setequal(resolve_gene_panel("custom", dir, "t2t")$genes, "BCL2")
})

test_that("panel labels capitalise builtins only, a user list keeps its file stem (REP-13)", {
  panels = load_all_gene_panels(gene_lists_root, "hg38")
  expect_true(isTRUE(panels$lymphoid$builtin))
  f = tempfile(fileext = ".tsv"); writeLines(c("gene", "EWSR1"), f)
  panels$panel_ccs15_custom = load_gene_panel(f, "hg38")
  expect_null(panels$panel_ccs15_custom$builtin)
  expect_equal(panel_label(c("lymphoid", "panel_ccs15_custom", ""), panels),
               c("Lymphoid", "panel_ccs15_custom", ""))
})

test_that("sample_rel_path strips --sample-dir lexically, so staged symlinks stay relative (E-F6)", {
  expect_equal(sample_rel_path(c("/w/x/sample_dir/a/b.tsv", "/elsewhere/c.tsv", NA), "/w/x/sample_dir/"),
               c("a/b.tsv", "/elsewhere/c.tsv", NA))
  expect_null(sample_rel_path(NULL, "/w"))
  expect_equal(sample_rel_path("/w/a", ""), "/w/a")
  # A pipeline-staged file is a symlink out of the sample dir: normalizePath() would leave it absolute
  skip_on_os("windows")
  root = tempfile("sd"); dir.create(file.path(root, "variants"), recursive = TRUE)
  target = tempfile("work", fileext = ".vcf.gz"); file.create(target)
  link = file.path(root, "variants", "somatic.vcf.gz"); file.symlink(target, link)
  on.exit(unlink(c(root, target), recursive = TRUE))
  expect_equal(sample_rel_path(link, root), "variants/somatic.vcf.gz")
  expect_equal(vaf_provenance(link, root)$paths, "variants/somatic.vcf.gz")
})

# --- shared small helpers -----------------------------------------------------

test_that("plural and fmt_int", {
  expect_equal(plural(1, "call"), "1 call")
  expect_equal(plural(0, "call"), "0 calls")
  expect_equal(plural(2L, "copy", "copies"), "2 copies")
  expect_equal(fmt_int(c(1234567, NA, 12, 1234.6)), c("1,234,567", "NA", "12", "1,234"))   # truncates, as kf_int did
})

test_that("fmt_int prints values past the 32-bit integer range", {
  expect_equal(fmt_int(3e10), "30,000,000,000")
  expect_equal(fmt_int(c(2^31, NA, 0)), c("2,147,483,648", "NA", "0"))
  expect_equal(fmt_int(c(-0.4, -1234.6, 5L)), c("0", "-1,234", "5"))
  # bit64 is optional (not in the image), so this is not a skip: CI fails on unexpected skips
  if (requireNamespace("bit64", quietly = TRUE))
    expect_equal(fmt_int(bit64::as.integer64("3000000000")), "3,000,000,000")
})

test_that("dt_format_int separates thousands on display only, and skips absent columns", {
  skip_if_not_installed("DT")
  d = data.table(chrom = c("chr1", "chr2"), pos = c(1234567, 2e10), dp = c(40L, NA), ps = c(9876543L, 1L))
  w = dt_format_int(DT::datatable(d, rownames = FALSE), c("pos", "dp", "absent"))
  # the data stays numeric, so sort, filter and an "export" orthogonal see the number
  expect_identical(w$x$data$pos, d$pos)
  expect_identical(w$x$data$dp, d$dp)
  defs = w$x$options$columnDefs
  rendered = Filter(function(def) !is.null(def$render), defs)
  expect_setequal(vapply(rendered, function(def) as.integer(def$targets), 1L), c(1L, 2L))
  for (def in rendered) {
    expect_match(def$render, "type !== 'display'", fixed = TRUE)
    expect_match(def$render, 'formatRound(data, 0, 3, ",", ', fixed = TRUE)
  }
  # prepended, so these renders win over any later columnDef for the same column
  expect_false(is.null(defs[[1]]$render))
  expect_identical(dt_format_int(DT::datatable(d), "absent")$x$options$columnDefs,
                   DT::datatable(d)$x$options$columnDefs)
})

test_that("js_num keeps 15 significant digits, never scientific or padded", {
  expect_equal(js_num(c(1, 2.5, 1e6, 248956422, 0.1 + 0.2, 1e-7, NA)),
               c("1", "2.5", "1000000", "248956422", "0.3", "0.0000001", "null"))
  expect_equal(js_num(c(1234567.89, 123456789.5, 3e10, -2.25)),
               c("1234567.89", "123456789.5", "30000000000", "-2.25"))
  expect_equal(js_num(c(5L, NA_integer_)), c("5", "null"))
  expect_equal(js_vec(c(1, 2.5)), "[1,2.5]")
})

# ---- JS string literals: hostile text must survive an inline <script> ---------------------------

HOSTILE = c("BCL2\\", 'a"b', "a\nb", "a\rb", "a\tb", "x</script><b>y", "x</SCRIPT >", "<!-- c",
            "p q r", "Ünïcödé β", 'q\\"', "MYC")

# Code points of each element of the JS array literal `lit`, as node evaluates it (`js`) and as
# JSON.parse reads it (`json`); NULL when node is not available
node_values = function(lit) {
  if (!nzchar(Sys.which("node"))) return(NULL)
  f = tempfile(fileext = ".js")
  on.exit(unlink(f))
  src = c(paste0("const lit = ", lit, ";"),
          "const text = require('fs').readFileSync(process.argv[1], 'utf8');",
          "const raw = text.slice(text.indexOf('= ') + 2, text.indexOf(';\\n'));",
          "const line = (k, a) => a.forEach((s) => console.log(k + ' ' + Array.from(s, (c) => c.codePointAt(0)).join(' ')));",
          "line('js', lit); line('json', JSON.parse(raw));")
  writeLines(enc2utf8(src), f, useBytes = TRUE)
  out = system2("node", f, stdout = TRUE)
  key = sub(" .*", "", out)
  cps = lapply(strsplit(sub("^\\S+ ?", "", out), " "), as.integer)
  list(js = cps[key == "js"], json = cps[key == "json"])
}

expect_script_safe = function(lit) {
  expect_false(grepl("</script", lit, ignore.case = TRUE))
  expect_false(grepl("<!--", lit, fixed = TRUE))
  expect_false(grepl("[\n\r]", lit))
  expect_false(grepl(" | ", lit))
}

test_that("js_quote escapes everything an inline script cannot hold, and round-trips", {
  lit = paste0("[", paste(js_quote(HOSTILE), collapse = ","), "]")
  expect_script_safe(lit)
  got = node_values(lit)
  skip_if(is.null(got), "node not available")
  want = lapply(HOSTILE, utf8ToInt)
  expect_equal(got$js, want)
  expect_equal(got$json, want)
})

test_that("js_quote output is unchanged for ordinary text, NA included", {
  expect_equal(js_quote(c("MYC", "chr1", "C11orf95", "p.V600E", "a b", "")),
               c('"MYC"', '"chr1"', '"C11orf95"', '"p.V600E"', '"a b"', '""'))
  expect_equal(js_quote(NA), '"NA"')
  expect_equal(js_quote('a"b'), '"a\\"b"')
})

test_that("every js_quote consumer is safe for hostile text", {
  dt = data.table(a = HOSTILE, n = seq_along(HOSTILE))
  rows = js_rows(dt, c("a", "n"))
  expect_script_safe(rows)
  expect_script_safe(js_vec(HOSTILE))
  expect_script_safe(js_col_index_map(HOSTILE))
  facets = js_facet_defs(data.table(g = rep(HOSTILE, 2)), "g")
  expect_script_safe(facets)
  got = node_values(js_vec(HOSTILE))
  skip_if(is.null(got), "node not available")
  expect_equal(got$js, lapply(HOSTILE, utf8ToInt))
})

test_that("vcf_info_val is length-preserving and keeps an '=' inside a value", {
  info = c("SVTYPE=BND;END=5", "END=7", NA, ".", "input=BRAF|x|p.V600=;sources=a")
  expect_equal(vcf_info_val(info, "END"), c("5", "7", NA, NA, NA))
  expect_equal(vcf_info_val(info, "input"), c(NA, NA, NA, NA, "BRAF|x|p.V600="))
  expect_equal(.info_val(info, "SVTYPE"), c("BND", NA, NA, NA, NA))   # parse_severus.R's name for it
})

test_that("read_vcf_header stops at #CHROM, and a file without one is recognisable", {
  gz = function(lines) { p = tempfile(fileext = ".vcf.gz"); con = gzfile(p, "wb"); writeLines(lines, con); close(con); p }
  ok = gz(c("##fileformat=VCFv4.2", "##source=x", "#CHROM\tPOS", "chr1\t1"))
  expect_equal(read_vcf_header(ok), c("##fileformat=VCFv4.2", "##source=x", "#CHROM\tPOS"))
  no_chrom = gz(c("##fileformat=VCFv4.2", "chr1\t1"))
  expect_equal(read_vcf_header(no_chrom), "##fileformat=VCFv4.2")
  plain = tempfile(fileext = ".vcf"); writeLines(c("##a", "#CHROM"), plain)
  expect_equal(read_vcf_header(plain), c("##a", "#CHROM"))
  # A header longer than one read chunk
  long = gz(c(sprintf("##contig=<ID=c%d>", 1:2500), "#CHROM", "chr1\t1"))
  expect_length(read_vcf_header(long), 2501L)
  empty = tempfile(); file.create(empty)
  expect_equal(read_vcf_header(empty), character(0))
})

test_that("inline_js, js_global and raw_html write exactly what the templates wrote by hand", {
  # Exact bytes written, trailing newline included
  bytes = function(expr) {
    f = tempfile(); sink(f); tryCatch(force(expr), finally = sink())
    readChar(f, file.size(f), useBytes = TRUE)
  }
  js = tempfile(fileext = ".js"); writeLines(c("var a = 1;", "var b = 2;"), js)
  expect_identical(bytes(inline_js(js)),
                   bytes({ cat("<script>\n"); cat(readLines(js), sep = "\n"); cat("\n</script>\n") }))
  # cat(sep = "\n") also ends the last line, hence the blank line before </script>
  expect_identical(bytes(inline_js(js)), "<script>\nvar a = 1;\nvar b = 2;\n\n</script>\n")
  cols = js_col_index_map(c("id", "x"))
  expect_identical(bytes(js_global("SV_COLS", cols)),
                   bytes(cat("<script>window.SV_COLS = ", cols, ";</script>\n", sep = "")))
  expect_identical(bytes(js_global("A", "[1]")), "<script>window.A = [1];</script>\n")
  expect_identical(bytes(raw_html(htmltools::tags$b("x"))), "\n```{=html}\n<b>x</b>\n```\n\n")
})

test_that("dt_enable_filter re-enables one column's filter box and nothing else", {
  skip_if_not_installed("DT")
  df = data.frame(a = c("", ""), b = c("", ""), c = c("x", "y"))
  h = DT::datatable(df, filter = "top", rownames = FALSE)$x$filterHTML
  cells = function(x) regmatches(x, gregexpr("<td\\b[\\s\\S]*?</td>", x, perl = TRUE))[[1]]
  dis = function(x) grepl("<input\\b[^>]*\\sdisabled", cells(x), perl = TRUE)
  # DT disables a character column holding one value, which is why this exists
  expect_equal(dis(h), c(TRUE, TRUE, FALSE))
  expect_equal(dis(dt_enable_filter(h, 1L)), c(TRUE, FALSE, FALSE))
  expect_equal(dis(dt_enable_filter(h, 0L)), c(FALSE, TRUE, FALSE))
  # Only the attribute goes: the rest of the markup is byte-identical
  expect_equal(nchar(h) - nchar(dt_enable_filter(h, 1L)), nchar(" disabled=\"\""))
  # Already enabled, out of range or missing: unchanged
  expect_identical(dt_enable_filter(h, 2L), h)
  expect_identical(dt_enable_filter(h, 3L), h)
  expect_identical(dt_enable_filter(h, integer(0)), h)
  expect_null(dt_enable_filter(NULL, 0L))
})

# ---- detect_reference / resolve_reference --------------------------------------------

write_header = function(lines, gz = TRUE) {
  f = tempfile(fileext = if (gz) ".vcf.gz" else ".vcf")
  con = if (gz) gzfile(f, "w") else file(f, "w")
  writeLines(c(lines, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"), con)
  close(con)
  f
}
CONTIG_HG38 = "##contig=<ID=chr1,length=248956422>"
CONTIG_T2T  = "##contig=<ID=chr1,length=248387328>"

test_that("detect_reference: the smoke-test fixture resolves to hg38", {
  expect_identical(detect_reference(file.path(repo_root, "tests/fixtures/test_SOMATIC_VEP.vcf.gz")), "hg38")
})

test_that("detect_reference: the ##contig chr1 length wins over assembly text", {
  f = write_header(c("##fileformat=VCFv4.2", CONTIG_T2T,
                     "##VEP=\"v116\" cache=\"/refs/vep_cache/homo_sapiens/116_GRCh38\" assembly=\"GRCh38.p14\""))
  expect_identical(detect_reference(f), "t2t")
  f = write_header(c("##fileformat=VCFv4.2", "## assembly version T2T-CHM13v2.0", CONTIG_HG38))
  expect_identical(detect_reference(f), "hg38")
})

test_that("detect_reference: assembly text matches whole tokens, not a bare 38", {
  expect_identical(detect_reference(write_header("## assembly version GRCh38.p14")), "hg38")
  expect_identical(detect_reference(write_header("## assembly version T2T-CHM13v2.0")), "t2t")
  expect_identical(detect_reference(write_header("##reference=x\n##genome_build=hs1")), "t2t")
  expect_identical(detect_reference(write_header("##assembly=hg38")), "hg38")
  # "38" inside a version or a number is not GRCh38
  expect_true(is.na(detect_reference(write_header("##assembly=build_v0.38.1"))))
  # "assembly" inside a path is not an assembly key
  expect_true(is.na(detect_reference(write_header("##reference=/refs/assembly/CHM13/x.fa"))))
  expect_true(is.na(detect_reference(write_header("##reference=/refs/assembly_GRCh38/x.fa"))))
  # Both references named: inconclusive, not whichever is tested first
  expect_true(is.na(detect_reference(write_header("##assembly=/refs/T2T_lifted/GRCh38.fa"))))
})

test_that("detect_reference: no evidence, an unknown chr1 length or a missing file is NA", {
  expect_true(is.na(detect_reference(write_header("##fileformat=VCFv4.2"))))
  expect_true(is.na(detect_reference(write_header("##contig=<ID=chr1,length=249250621>"))))
  expect_true(is.na(detect_reference(tempfile())))
})

test_that("resolve_reference tries each file in turn, then warns and defaults to t2t", {
  text_only = write_header("##fileformat=VCFv4.2")
  vcf = write_header(CONTIG_HG38)
  expect_identical(resolve_reference(c(text_only, vcf)), "hg38")
  expect_identical(resolve_reference(list(NULL, NA_character_, vcf)), "hg38")
  expect_warning(r <- resolve_reference(c(text_only, tempfile())), "--reference")
  expect_identical(r, "t2t")
  expect_warning(r <- resolve_reference(character(0)), "--reference")
  expect_identical(r, "t2t")
})
