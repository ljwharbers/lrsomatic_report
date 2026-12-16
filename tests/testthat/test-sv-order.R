# SV table order (order_svs_by_pathogenicity), its column order (SV_DISPLAY_COLUMNS) and the
# details-panel groups (sv_detail_groups)

sv_ladder_fixture = function() {
  data.table(
    id             = c("lowv", "none", "pfhigh", "onco", "mod", "vephigh", "pfmod", "pflow"),
    svclass        = "DEL",
    impact         = c("LOW", "MODIFIER", NA, NA, "MODERATE", "HIGH", NA, NA),
    padfoot_impact = c(NA, NA, "HIGH", "HIGH_ONCO", NA, NA, "MODERATE", "LOW"),
    padfoot_score  = c(NA, 0, 3, 4, NA, NA, 2, 1),
    support        = 5L,
    locus_sort     = sprintf("001:%011.0f", 1:8)
  )
}

test_that("the order follows the pathogenicity ladder", {
  out = order_svs_by_pathogenicity(sv_ladder_fixture())
  # 1 Padfoot ^HIGH_; 2 Padfoot HIGH / VEP HIGH (score 3 before the unscored); 3 MODERATE
  # (score 2 before NA); 4 LOW (score 1 before NA); 5 the rest
  expect_equal(out$id, c("onco", "pfhigh", "vephigh", "pfmod", "mod", "pflow", "lowv", "none"))
})

test_that("any HIGH_ class is a cancer-gene rating, and the stronger source wins a row", {
  sv = data.table(id = c("a", "b", "c", "d"),
                  impact = c("HIGH", "LOW", "MODERATE", NA),
                  padfoot_impact = c(NA, "HIGH_TSG", "LOW", "HIGH_SOMETHING"))
  expect_equal(order_svs_by_pathogenicity(sv)$id, c("b", "d", "a", "c"))
})

test_that("ties: Padfoot score, then support, descending with NA last, then the locus", {
  sv = data.table(
    id             = c("s4", "s6", "sNA_sup9", "sNA_sup2", "sNA_supNA_l1", "sNA_supNA_l0", "sNA_noloc"),
    padfoot_impact = "HIGH_ONCO",
    padfoot_score  = c(4, 6, NA, NA, NA, NA, NA),
    support        = c(1L, 1L, 9L, 2L, NA, NA, NA),
    locus_sort     = c("001:1", "001:1", "001:1", "001:1", "002:00000000005", "001:00000000005", "")
  )
  out = order_svs_by_pathogenicity(copy(sv))
  expect_equal(out$id, c("s6", "s4", "sNA_sup9", "sNA_sup2", "sNA_supNA_l0", "sNA_supNA_l1", "sNA_noloc"))
})

test_that("without Padfoot columns VEP impact alone orders, and nothing is added or lost", {
  sv = data.table(id = c("x", "y", "z", "w"), svclass = "DEL",
                  impact = c("LOW", "HIGH", NA, "MODERATE"), support = c(1L, 2L, 3L, 4L),
                  locus_sort = c("001:3", "001:2", "001:1", "001:0"))
  before = names(sv)
  out = order_svs_by_pathogenicity(sv)
  expect_equal(out$id, c("y", "w", "x", "z"))
  expect_equal(names(out), before)
  expect_equal(nrow(out), 4L)
})

test_that("the TSV fallback (impact all NA, no support) orders by locus, and keeps every row", {
  sv = data.table(id = c("p", "q", "r"), impact = NA_character_, support = NA_integer_,
                  locus_sort = c("003:1", "001:1", "002:1"), vaf = c(0.1, 0.2, 0.3))
  out = order_svs_by_pathogenicity(copy(sv))
  expect_equal(out$id, c("q", "r", "p"))
  expect_setequal(out$vaf, sv$vaf)
  expect_equal(names(out), names(sv))
  # No locus_sort either: every rule unable to fire leaves the input order (setorderv is stable)
  expect_equal(order_svs_by_pathogenicity(data.table(id = c("b", "a")))$id, c("b", "a"))
})

test_that("order_svs_by_pathogenicity is empty-safe and takes a data.frame", {
  expect_null(order_svs_by_pathogenicity(NULL))
  expect_equal(nrow(order_svs_by_pathogenicity(data.table())), 0L)
  df = data.frame(id = c("a", "b"), impact = c("LOW", "HIGH"))
  expect_equal(order_svs_by_pathogenicity(df)$id, c("b", "a"))
})

test_that("the display column order is clinician first, and absent columns are skipped", {
  expect_equal(SV_DISPLAY_COLUMNS[1:7],
               c("actions", "genes", "role", "impact", "padfoot_impact", "consequence", "svtype"))
  # Where the event is comes after what it does and how strongly it is seen
  expect_lt(match("reads", SV_DISPLAY_COLUMNS), match("svclass", SV_DISPLAY_COLUMNS))
  expect_equal(SV_DISPLAY_COLUMNS[match("svclass", SV_DISPLAY_COLUMNS) + 0:3],
               c("svclass", "locus", "size", "panel_hit"))
  expect_equal(tail(SV_DISPLAY_COLUMNS, 1), "id")
  expect_false(anyDuplicated(SV_DISPLAY_COLUMNS) > 0)
  # As _sv.qmd applies it: unnamed (hidden raw) columns follow in their own order
  d = data.table(id = "1", chrom_a = "chr1", svclass = "DEL", genes = "TP53", actions = NA_character_,
                 locus_sort = "001:1", caller = "severus", panel_hit = "")
  setcolorder(d, intersect(SV_DISPLAY_COLUMNS, names(d)))
  expect_equal(names(d), c("actions", "genes", "svclass", "panel_hit", "caller", "id",
                           "chrom_a", "locus_sort"))
})

test_that("SV detail groups follow the columns present", {
  cols = c("actions", "genes", "svclass", "locus", "size", "panel_hit", "vaf", "support", "id",
           "chrom_a", "pos_a", "chrom_b", "pos_b", "gene_a", "gene_b", "sv_len", "size_bp",
           "locus_sort", "consequence", "impact", "caller")
  g = sv_detail_groups(cols)
  expect_equal(vapply(g, `[[`, "", "label"),
               c("Event", "Breakends", "Genes", "Evidence", "Annotation (VEP)"))
  expect_equal(g[[1]]$columns$name, c("svclass", "locus", "size", "caller", "id"))
  expect_equal(g[[3]]$columns$name, c("genes", "panel_hit"))
  expect_equal(g[[4]]$columns$name, c("vaf", "support"))
  # Padfoot appears with its columns
  g2 = sv_detail_groups(c(cols, "padfoot_impact", "padfoot_score", "role"))
  expect_equal(tail(vapply(g2, `[[`, "", "label"), 1), "Padfoot")
  expect_equal(g2[[3]]$columns$name, c("genes", "role", "panel_hit"))
  # Sort keys and the buttons are in no group (the registration excludes them from "Other")
  grouped = unlist(lapply(SV_DETAIL_GROUPS, function(x) names(x$columns)))
  expect_false(any(c("actions", "locus_sort", "size_bp", "sv_len") %in% grouped))
  expect_false(anyDuplicated(grouped) > 0)
  js = detail_groups_js(g)
  expect_match(js, '^\\[\\{"label":"Event","columns":\\[\\{"name":"svclass","label":"Class"\\}')
})

test_that("a Padfoot score of 0 (not rated) is no score: support decides against unjoined rows", {
  sv = data.table(id = c("zero_low_support", "unjoined_high_support", "rated"),
                  impact = NA_character_, padfoot_impact = NA_character_,
                  padfoot_score = c(0, NA, 1), support = c(2L, 30L, 1L))
  expect_equal(order_svs_by_pathogenicity(sv)$id,
               c("rated", "unjoined_high_support", "zero_low_support"))
})

test_that("within a rank, tier 1 then tier 2 SV key findings come first, before the score", {
  sv = data.table(id = c("plain", "t2", "t1", "joined_b", "t3", "low_t1"),
                  padfoot_impact = c("HIGH_ONCO", "HIGH_ONCO", "HIGH_ONCO", "HIGH_ONCO", "HIGH_ONCO", NA),
                  impact = c(NA, NA, NA, NA, NA, "LOW"),
                  padfoot_score = c(6, 4, 4, 4, 6, NA), support = 5L)
  findings = data.table(type = c("SV", "SV", "SV", "small variant", "SV"),
                        tier = c(2L, 1L, 3L, 1L, 1L),
                        source_id = c("t2, joined_b", "t1", "t3", "plain", "low_t1"))
  # The finding tier only breaks ties within a rank: low_t1 stays in the LOW rank; tier 3 and
  # findings of another type do not count
  expect_equal(order_svs_by_pathogenicity(sv, findings)$id,
               c("t1", "t2", "joined_b", "plain", "t3", "low_t1"))
  # The best tier wins when several findings name one id
  f2 = rbind(findings, data.table(type = "SV", tier = 1L, source_id = "joined_b"))
  expect_equal(order_svs_by_pathogenicity(sv, f2)$id[1:2], c("t1", "joined_b"))
})

test_that("no findings (NULL, empty, or without their columns) leave the ladder as it was", {
  sv = sv_ladder_fixture()
  ref = c("onco", "pfhigh", "vephigh", "pfmod", "mod", "pflow", "lowv", "none")
  expect_equal(order_svs_by_pathogenicity(sv, NULL)$id, ref)
  expect_equal(order_svs_by_pathogenicity(sv, data.table())$id, ref)
  expect_equal(order_svs_by_pathogenicity(sv, data.table(source_id = "none"))$id, ref)
  expect_equal(order_svs_by_pathogenicity(sv, data.table(type = "SV", tier = 2L, source_id = NA_character_))$id, ref)
  expect_length(sv_finding_tiers(NULL), 0L)
})

test_that("the ladder never reorders or alters its input", {
  sv = sv_ladder_fixture()
  before = copy(sv)
  p = sv_pathogenicity_order(sv)
  expect_equal(sv$id[p], c("onco", "pfhigh", "vephigh", "pfmod", "mod", "pflow", "lowv", "none"))
  out = order_svs_by_pathogenicity(sv)
  expect_identical(sv, before)
  expect_false(identical(out$id, sv$id))
})

test_that("sv_display_order() is a permutation of the section table, which keeps its order", {
  sv = data.table(id = c("d1", "t1", "x1"), svclass = c("DEL", "translocation", "DEL"),
                  chrom_a = c("chr2", "chr1", "chr1"), pos_a = c(100L, 500L, 50L),
                  chrom_b = c("chr2", "chr5", "chr1"), pos_b = c(900L, 70L, 800L),
                  sv_len = NA_real_, gene_a = c("A", "B", NA), gene_b = NA_character_,
                  impact = c("HIGH", "HIGH", "HIGH"), support = c(3L, 3L, 3L))
  before = copy(sv)
  chroms = paste0("chr", c(1:22, "X", "Y"))
  # Equal rank, score and support: the locus decides (chr1:50, chr1:500, chr2:100)
  expect_equal(sv$id[sv_display_order(sv, chroms)], c("x1", "t1", "d1"))
  # ... unless a finding breaks the tie first
  f = data.table(type = "SV", tier = 2L, source_id = "d1")
  expect_equal(sv$id[sv_display_order(sv, chroms, f)], c("d1", "x1", "t1"))
  expect_identical(sv, before)
  expect_equal(sv_display_order(NULL), integer(0))
  expect_equal(sv_display_order(sv[0]), integer(0))
})
