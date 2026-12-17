# Copy-number section module: genome-wide CN segments, purity/ploidy, genome-level WGD/LOH
# and per-gene calls for every embedded panel. Parsers live in R/parse_ascat.R.
#
# Contract
#   id "cna"; parse(inputs, section_data, ctx) returns NULL when no CN source, purity/ploidy
#   source, Wakhan solutions table or SAVANA segments file was found, else
#   list(
#     source           = "wakhan" | "ascat" | NA_character_,   # which caller the calls come from
#     purity, ploidy,                                           # of `source` (see precedence below)
#     ploidy_estimated = TRUE when Wakhan segments came without a solutions table and the
#                        ploidy is the length-weighted mean total CN of the autosomes
#     purity_by_source = data.table(source, purity, ploidy, used),   # every source found
#     segments         = data.table(chrom, start, end, cn_a, cn_b, total, minor, conf, sv_ids,
#                                   conf_a, conf_b, cov_a, cov_b, mask),
#                        # Wakhan: cn_a/cn_b = HP1/HP2 state, conf = min of the two haplotype
#                        # confidences, cov_a/cov_b = their median coverage. ASCAT: cn_a/cn_b =
#                        # nMajor/nMinor, conf and coverage NA. Uncapped. mask = "zero coverage" |
#                        # "coverage" | NA: a masked segment keeps its row with cn_a, cn_b, total
#                        # and minor all NA, so every consumer filtering !is.na(total) skips it.
#     genome           = list(wgd, loh_fraction, wgd_source, major2_fraction, autosomal_bp,
#                             ascat_wgd, ascat_loh, ascat_gi),
#     genes            = data.table(panel, gene, chrom, start, end, min_cn, max_cn, min_minor,
#                                   n_segments, call, partial, loh, source, role, expected,
#                                   span_from, call_seg_bp, call_conf),
#                        # call_seg_bp / call_conf: total length and lowest confidence of the
#                        # segments carrying the gene's call (key-findings tier gate)
#                        # call: "amplification" | "homozygous deletion" | "deep deletion" |
#                        # "gain" | "loss" |
#                        # "neutral" | NA (gene span overlaps no segment, n_segments == 0)
#     wakhan_genes     = data.table(chrom, start, end, gene, hp1_state, hp2_state, cov_a, cov_b, total, minor),
#     wakhan_genes_dropped = integer(1),   # rows dropped as state > CNA_MAX_PLAUSIBLE_CN
#     panels_without_coords = character(), # panels contributing no coordinate rows
#     solutions        = data.table(),     # wakhan/solutions_ranks.tsv, ordered by rank
#     profiles         = list(list(rank, purity, ploidy, confidence, path, segments,
#                                  wakhan_genes, n_zero_coverage, n_coverage_masked,
#                                  coverage_check = list(applied, reason, median))),
#                        # every ranked Wakhan profile that parsed, best rank first; the first
#                        # is the one used, whatever its rank
#     wakhan_dir       = character(1),     # NA when there is no Wakhan output
#     wakhan_heatmap   = character(1),     # NA unless the heatmap HTML is present
#     ascat_metrics    = list() | NULL     # parse_ascat_metrics()
#     ascat_segments   = data.table()      # ASCAT's segments even when Wakhan is `source`
#     ascat_ploidy     = numeric(1)        # its ploidy (purityploidy.txt), NA when absent
#     savana_segments  = data.table(chrom, start, end, total, minor)   # parse_savana_segments();
#                        # fractional CN, DISPLAY ONLY (the SAVANA tab): never in `segments`, the
#                        # gene calls, the circos, HMF or key findings. Empty when absent
#     solutions_by_source = data.table(source, rank, purity, ploidy, top),
#                        # the purity x ploidy plot: top = TRUE rows are purity_by_source's, one
#                        # per caller; the rest are Wakhan's other solutions_ranks.tsv rows and
#                        # SAVANA's other ranked_solutions.tsv rows
#     savana_no_fit    = logical(1)        # variants/savana/No_fit_found_PARAMS.tsv present
#   )
#   NULL only when, in addition, no SAVANA segments or no-fit file were found.
#
# Wakhan segments come from the rank's integer_profile.bed, or — Wakhan builds that write
# none — from bed_output/*_copynumbers_segments_HP_{1,2}.bed (parse_wakhan_hp_segments()).
# Masking happens once, in cna_parse()'s profile loop, for every consumer (gene calls, genome
# metrics, ploidy estimate, circos, profile plot, HMF, key findings): a segment with no reads on
# either haplotype is no data, not CN 0; a state-0 segment whose coverage is more than
# CNA_HD_COVERAGE_TOLERANCE x what a clonal homozygous deletion leaves at the profile's purity and
# ploidy (and above CNA_HD_MIN_FRACTION of the median) is not a deletion either (cna_coverage_mask()).
# ASCAT segments are never masked.
#
# Precedence. Segments: the best-ranked readable Wakhan profile, else ASCAT segments_raw.txt.
# Purity/ploidy are those of `source`, so the call thresholds and the segments share one
# ploidy scale; with no segments at all: Wakhan, else ASCAT, else SAVANA (rank 1 of
# _fitted_purity_ploidy.tsv, else of _ranked_solutions.tsv). Wakhan's purity is
# `cell_purity` (fraction of tumour cells, the quantity ASCAT's AberrantCellFraction and
# SAVANA's purity estimate), not `dna_purity` (tumour fraction of the DNA).
#
# Calls (COSMIC Cancer Gene Census CNA definition): ploidy <= CNA_PLOIDY_SPLIT -> amplification
# when total CN >= CNA_AMP_CN_LOW, homozygous deletion when total CN == 0; ploidy above it ->
# amplification when CN >= CNA_AMP_CN_HIGH, homozygous deletion when CN < ploidy -
# CNA_LOSS_OFFSET, named "deep deletion" unless the total CN is 0. Otherwise gain/loss against the expected CN: round(ploidy), and for chrX/chrY
# in a male max(1, round(ploidy / 2)) — 1 at any diploid-ish ploidy, 2 after a WGD. On a male's
# chrX/chrY the deletion side (split and offset alike) is judged on ploidy / 2; the amplification
# cut-offs stay absolute. Pseudoautosomal regions count as autosomal throughout (cna_copy_scale()),
# except that a male's PAR is never called LOH (cna_male_par()).
# A gene spanning several segments: amplification on max_cn, homozygous deletion on min_cn,
# then loss, then gain; partial = TRUE when the per-segment calls disagree.

CNA_PLOIDY_SPLIT     = 2.7
CNA_AMP_CN_LOW       = 5
CNA_AMP_CN_HIGH      = 9
CNA_LOSS_OFFSET      = 2.7
CNA_MAX_PLAUSIBLE_CN = 100
CNA_PROFILE_YCAP     = 6      # profile y axis is capped here; segments above get a marker
CNA_SAVANA_COINCIDE  = 0.05   # SAVANA profile: total and minor this close are each nudged CNA_SAVANA_NUDGE apart
CNA_SAVANA_NUDGE     = 0.07
CNA_SAVANA_MERGE_GAP = 1e6    # rounded SAVANA profile: equal neighbours at most this far apart are merged
CNA_SAVANA_OFF_INTEGER = 0.25 # caption: share of the genome whose SAVANA total is further than this from an integer
CNA_PROFILE_MIN_FRAC = 0.001  # profile only: segments narrower than this genome fraction are
                              # drawn widened (centred) so focal events stay visible
CNA_CALL_LEVELS      = c("amplification", "homozygous deletion", "deep deletion", "loss", "gain",
                         "neutral")
CNA_HD_COVERAGE_TOLERANCE = 1.5    # state 0 masked above this x the clonal-deletion coverage
CNA_HD_MIN_FRACTION       = 0.1    # ... and above this fraction of the median (residual reads near purity 1)
CNA_KF_MIN_SEGMENT_BP     = 50000  # one Wakhan bin; below it or CNA_KF_MIN_CONFIDENCE a CN key finding is tier 3
CNA_KF_MIN_CONFIDENCE     = 0.4

# Display label per call token. The tokens themselves (key findings, tiers, ReConPlot captions,
# the .cna-call--<token> CSS slugs) never change; only the table cell and its footnote print
# these. "loss" is any total CN below the expected one with at least one copy left, which above
# ploidy 2.7 can be more than one copy lost
CNA_CALL_LABELS = c(amplification = "amplification", `homozygous deletion` = "homozygous deletion",
                    `deep deletion` = "deep deletion", loss = "heterozygous loss",
                    gain = "gain", neutral = "neutral")

# Vectorised, unnamed: NA reads "no segment", an unknown token falls through unchanged
cna_call_label = function(call) {
  call = as.character(call)
  out = unname(CNA_CALL_LABELS[call])
  unknown = is.na(out) & !is.na(call)
  out[unknown] = call[unknown]
  out[is.na(call)] = "no segment"
  out
}

# Copies per interval relative to an autosome: 0.5 on a male's chrX/chrY outside the
# pseudoautosomal regions (an interval at least half inside one counts as PAR), else 1.
# Without a reference every chrX/chrY interval of a male is halved
cna_copy_scale = function(chrom, sex = "female", start = NA, end = NA, reference = NULL) {
  n = length(chrom)
  hemi = is_male(sex) & as.character(chrom) %in% c("chrX", "chrY")
  if (any(hemi) && !is.null(reference)) {
    start = rep_len(start, n); end = rep_len(end, n)
    hemi[hemi] = !in_par_region(chrom[hemi], start[hemi], end[hemi], reference, min_fraction = 0.5)
  }
  ifelse(hemi, 0.5, 1)
}

# A male's chrX/chrY interval cna_copy_scale() counts as PAR: two copies, but X and Y reads map to
# one of them, so its allele ratio (LOH) is as unreliable as its copy number
cna_male_par = function(chrom, sex = "female", start = NA, end = NA, reference = NULL)
  is_male(sex) & as.character(chrom) %in% c("chrX", "chrY") &
    cna_copy_scale(chrom, sex, start, end, reference) == 1

# Expected total CN per interval: round(ploidy); halved (min 1) where cna_copy_scale() is 0.5
cna_expected_cn = function(chrom, ploidy, sex = "female", start = NA, end = NA, reference = NULL) {
  scale = cna_copy_scale(chrom, sex, start, end, reference)
  ifelse(scale < 1, pmax(1, round(ploidy * scale)), round(ploidy))
}

# Pure, vectorised: data.table(call, loh). LOH = no minor allele on a non-zero segment where
# two alleles are expected (so a male's hemizygous chrX is not LOH). `scale` (cna_copy_scale())
# moves the deletion side only: it is judged on ploidy x scale; the amplification cut-offs are absolute
cna_call = function(total, minor, ploidy, expected, scale = 1) {
  n = max(length(total), length(minor), length(ploidy), length(expected), length(scale))
  total = rep_len(as.numeric(total), n); minor = rep_len(as.numeric(minor), n)
  ploidy = rep_len(as.numeric(ploidy), n); expected = rep_len(as.numeric(expected), n)
  del_ploidy = ploidy * rep_len(as.numeric(scale), n)
  low = ploidy <= CNA_PLOIDY_SPLIT
  amp = total >= ifelse(low, CNA_AMP_CN_LOW, CNA_AMP_CN_HIGH)
  hd  = ifelse(del_ploidy <= CNA_PLOIDY_SPLIT, total == 0, total < del_ploidy - CNA_LOSS_OFFSET)
  # Above the ploidy split the CGC threshold can fire on CN >= 1: that is a deep, not a homozygous, deletion
  call = fifelse(amp, "amplification",
         fifelse(hd, fifelse(total == 0, "homozygous deletion", "deep deletion"),
         fifelse(total < expected, "loss",
         fifelse(total > expected, "gain", "neutral"))))
  call[is.na(total) | is.na(ploidy) | is.na(expected)] = NA_character_
  loh = !is.na(minor) & !is.na(total) & minor == 0 & total > 0 & !is.na(expected) & expected >= 2
  data.table(call = call, loh = loh)
}

# Coverage fraction a clonal HD leaves (the normal cells' copies only; one copy on a male's
# chrX/chrY outside the PARs: cna_copy_scale())
cna_hd_expected_fraction = function(chrom, purity, ploidy, sex = "female", start = NA, end = NA,
                                    reference = NULL) {
  f = 2 * (1 - purity) / (purity * ploidy + 2 * (1 - purity))
  rep_len(f, length(chrom)) * cna_copy_scale(chrom, sex, start, end, reference)
}

# Length-weighted median of cov_a + cov_b over autosomal segments with reads; NA when none
cna_autosomal_median_coverage = function(seg) {
  cov = seg$cov_a + seg$cov_b
  ok = seg$chrom %in% paste0("chr", 1:22) & !is.na(cov) & cov > 0
  if (!any(ok)) return(NA_real_)
  cov = cov[ok]; len = pmax(0, seg$end[ok] - seg$start[ok] + 1)
  o = order(cov)
  cov[o][which(cumsum(len[o]) >= sum(len) / 2)[1]]
}

# The two rules, row by row (profile segments and Wakhan gene-file rows): "zero coverage" | "coverage" | NA.
# Rows with NA coverage are never masked; the coverage rule needs purity, ploidy and `med`
cna_mask_rows = function(chrom, total, cov_a, cov_b, purity, ploidy, med, sex = "female",
                         start = NA, end = NA, reference = NULL) {
  mask = rep(NA_character_, length(total))
  have = !is.na(cov_a) & !is.na(cov_b)
  mask[have & cov_a == 0 & cov_b == 0] = "zero coverage"
  if (is.na(purity) || is.na(ploidy) || is.na(med)) return(mask)
  expected = cna_hd_expected_fraction(as.character(chrom), purity, ploidy, sex, start, end, reference) * med
  limit = pmax(CNA_HD_COVERAGE_TOLERANCE * expected, CNA_HD_MIN_FRACTION * med)
  mask[is.na(mask) & total %in% 0 & have & cov_a + cov_b > limit] = "coverage"
  mask
}

# list(mask = "zero coverage" | "coverage" | NA, applied, reason, median); the coverage test needs all four inputs
cna_coverage_mask = function(seg, purity, ploidy, sex = "female", reference = NULL) {
  n = nrow(seg)
  have_cov = all(c("cov_a", "cov_b") %in% names(seg)) && n > 0 &&
             any(!is.na(seg$cov_a) & !is.na(seg$cov_b))
  if (!have_cov)
    return(list(mask = rep(NA_character_, n), applied = FALSE, reason = "no Wakhan coverage columns", median = NA_real_))
  med = cna_autosomal_median_coverage(seg)
  reason = if (is.na(purity)) "no purity" else if (is.na(ploidy)) "no ploidy" else
           if (is.na(med)) "no autosomal median coverage" else NA_character_
  list(mask = cna_mask_rows(seg$chrom, seg$total, seg$cov_a, seg$cov_b, purity, ploidy, med, sex,
                            seg$start, seg$end, reference),
       applied = is.na(reason), reason = reason, median = med)
}

# The gene-level footnote's account of what cna_coverage_mask() masked in profile `wk`, or why it could not run
cna_mask_note = function(wk, male = FALSE) {
  f = function(x, d = 3) if (is.na(x)) "NA" else trimws(formatC(x, format = "fg", digits = d))
  cc = wk$coverage_check
  if (identical(cc$reason, "no Wakhan coverage columns"))
    return(paste0("Neither coverage rule could be applied: the Wakhan profile has no coverage columns, so ",
                  "segments without reads and state-0 segments are called on Wakhan's state alone."))
  n0 = wk$n_zero_coverage; nc = wk$n_coverage_masked
  zero = paste0(n0, " Wakhan segment", if (n0 == 1) "" else "s", " with no reads on either haplotype ",
                if (n0 == 1) "is" else "are",
                " no data, not copy number 0, whether or not over a centromere or other reference gap. ")
  cov = if (isTRUE(cc$applied))
    paste0(nc, " segment", if (nc == 1) "" else "s", " at state 0 ", if (nc == 1) "has" else "have",
           " more than ", CNA_HD_COVERAGE_TOLERANCE, "× the coverage a clonal homozygous deletion leaves at purity ",
           f(wk$purity), " and ploidy ", f(wk$ploidy), " — ",
           f(100 * cna_hd_expected_fraction("chr1", wk$purity, wk$ploidy), 2),
           "% of the autosomal median total coverage (", f(cc$median), "×)",
           if (male) ", half that on chrX/chrY outside the pseudoautosomal regions" else "", ", and at least ", 100 * CNA_HD_MIN_FRACTION,
           "% of that median — and ", if (nc == 1) "is" else "are", " not called a deletion. ") else
    paste0("The coverage check of state-0 segments was not applied (", cc$reason,
           "): they are called on Wakhan's state alone. ")
  paste0(zero, cov, "A gene on masked segments only reads “no segment”.")
}

# Genome-level metrics over the autosomes, as fractions of the autosomal length covered by
# segments: WGD when the major allele is >= 2 over more than half of it
cna_genome_metrics = function(segments) {
  na = list(wgd = NA, loh_fraction = NA_real_, major2_fraction = NA_real_, autosomal_bp = 0)
  if (is.null(segments) || nrow(segments) == 0) return(na)
  s = segments[chrom %in% paste0("chr", 1:22) & !is.na(total)]
  if (nrow(s) == 0) return(na)
  len = pmax(0, s$end - s$start + 1)
  covered = sum(len)
  if (covered <= 0) return(na)
  major = pmax(s$cn_a, s$cn_b)
  major2 = sum(len[major >= 2]) / covered
  list(wgd = major2 > 0.5,
       loh_fraction = sum(len[s$minor == 0 & s$total > 0]) / covered,
       major2_fraction = major2, autosomal_bp = covered)
}

.empty_cna_genes = function() {
  data.table(panel = character(), gene = character(), chrom = character(),
             start = numeric(), end = numeric(), min_cn = numeric(), max_cn = numeric(),
             min_minor = numeric(), n_segments = integer(), call = character(),
             partial = logical(), loh = logical(), source = character(),
             role = character(), expected = numeric(), span_from = character(),
             call_seg_bp = numeric(), call_conf = numeric())
}

# Collapse per-segment calls to one gene call: most severe present, in CNA_CALL_LEVELS order
.cna_collapse_call = function(calls) {
  calls = unique(calls[!is.na(calls)])
  if (length(calls) == 0) return(NA_character_)
  CNA_CALL_LEVELS[min(match(calls, CNA_CALL_LEVELS))]
}

# Per-gene calls for every panel. Coordinate rows (panel_gene_intervals(p, "all")) are
# overlapped with `segments`. A panel symbol without coordinates takes the gene's span from
# another embedded list that has one (span_from = that list), and only failing that Wakhan's
# own gene file (`wakhan_genes`, symbol match, called at `wakhan_ploidy`; span_from = "Wakhan
# segment": its coordinates are the segment's, not the gene's). span_from is NA for a list's
# own coordinates. Returns list(genes, panels_without_coords).
cna_gene_calls = function(segments, panels, ploidy, sex, source,
                          wakhan_genes = NULL, wakhan_ploidy = ploidy, reference = NULL) {
  out = list()
  no_coords = character(0)
  have_segs = !is.null(segments) && nrow(segments) > 0 && !is.na(ploidy)
  if (have_segs) {
    segs = segments[!is.na(total), .(chrom, start, end, total, minor,
                                     conf = if ("conf" %in% names(segments)) conf else NA_real_)]
    segs[, seg_bp := end - start + 1]
    setkey(segs, chrom, start, end)
  }
  # Every embedded list's gene spans, for symbols another list leaves without coordinates
  spans = rbindlist(lapply(names(panels), function(nm) {
    v = panel_gene_intervals(panels[[nm]], "all")
    if (nrow(v)) v[, from := nm]
  }))
  for (nm in names(panels)) {
    p = panels[[nm]]
    iv = panel_gene_intervals(p, "all")
    if (nrow(iv) == 0) no_coords = c(no_coords, nm)
    iv[, from := NA_character_]
    # Symbols without coordinates here: borrow the span another list gives the gene
    lend = setdiff(unique(as.character(unlist(p$genes))), iv$gene)
    if (length(lend) > 0 && nrow(spans) > 0) {
      b = spans[toupper(gene) %in% toupper(lend) & from != nm]
      if (nrow(b)) {
        b[, gk := toupper(gene)]
        b = b[b[, .(from1 = from[1]), by = gk], on = "gk"][from == from1]
        b[, gene := lend[match(gk, toupper(lend))]]
        iv = rbind(iv, b[, .(chrom, start, end, gene, from)])
      }
    }
    if (nrow(iv) > 0 && have_segs) {
      g = iv[, .(gstart = min(start), gend = max(end), from = from[1]), by = .(gene, chrom)]
      ov = foverlaps(g, segs, by.x = c("chrom", "gstart", "gend"), type = "any",
                     nomatch = NA)
      # PAR or not is the gene's span, so a segment clipping a PAR does not decide it
      ov[, scale := cna_copy_scale(chrom, sex, gstart, gend, reference)]
      ov[, expected := cna_expected_cn(chrom, ploidy, sex, gstart, gend, reference)]
      cc = cna_call(ov$total, ov$minor, ploidy, ov$expected, ov$scale)
      ov[, `:=`(seg_call = cc$call, seg_loh = cc$loh & !cna_male_par(chrom, sex, gstart, gend, reference))]
      agg = ov[, {
        ok = !is.na(total)
        calls = unique(seg_call[ok])
        gcall = .cna_collapse_call(seg_call[ok])
        carry = ok & seg_call %in% gcall
        list(min_cn = if (any(ok)) min(total[ok]) else NA_real_,
             max_cn = if (any(ok)) max(total[ok]) else NA_real_,
             min_minor = if (any(ok & !is.na(minor))) min(minor[ok], na.rm = TRUE) else NA_real_,
             n_segments = sum(ok),
             call = gcall,
             partial = length(calls[!is.na(calls)]) > 1,
             loh = any(seg_loh[ok]),
             expected = expected[1],
             call_seg_bp = if (any(carry)) sum(seg_bp[carry]) else NA_real_,
             call_conf = if (any(carry & !is.na(conf))) min(conf[carry], na.rm = TRUE) else NA_real_)
      }, by = .(gene, chrom, start = gstart, end = gend, span_from = from)]
      agg[, `:=`(panel = nm, source = source)]
      out[[length(out) + 1L]] = agg
    }
    # Symbols without coordinates: Wakhan's gene file, if it has the symbol
    syms = setdiff(unique(as.character(unlist(p$genes))), iv$gene)
    if (length(syms) > 0 && !is.null(wakhan_genes) && nrow(wakhan_genes) > 0 &&
        !is.na(wakhan_ploidy)) {
      w = wakhan_genes[toupper(gene) %in% toupper(syms)]
      w = w[!duplicated(toupper(gene))]
      if (nrow(w) > 0) {
        w[, expected := cna_expected_cn(chrom, wakhan_ploidy, sex, start, end, reference)]
        cc = cna_call(w$total, w$minor, wakhan_ploidy, w$expected,
                      cna_copy_scale(w$chrom, sex, w$start, w$end, reference))
        out[[length(out) + 1L]] = data.table(
          gene = w$gene, chrom = w$chrom, start = w$start, end = w$end,
          min_cn = w$total, max_cn = w$total, min_minor = w$minor,
          n_segments = as.integer(!is.na(w$total)),
          call = cc$call, partial = FALSE, expected = w$expected,
          loh = cc$loh & !cna_male_par(w$chrom, sex, w$start, w$end, reference),
          panel = nm, source = "wakhan-genes", span_from = "Wakhan segment",
          call_seg_bp = if ("seg_bp" %in% names(w)) w$seg_bp else NA_real_,
          call_conf = if ("seg_conf" %in% names(w)) w$seg_conf else NA_real_)
      }
    }
  }
  genes = if (length(out) > 0) rbindlist(out, fill = TRUE) else .empty_cna_genes()
  genes[, role := NA_character_]
  for (nm in names(panels)) {
    r = panel_roles(panels[[nm]])
    if (nrow(r) > 0) genes[panel == nm, role := r$role[match(gene, r$gene)]]
  }
  genes[, n_segments := as.integer(n_segments)]
  setcolorder(genes, names(.empty_cna_genes()))
  list(genes = genes[], panels_without_coords = no_coords)
}

# ---------------------------------------------------------------------------
# Discovery
# ---------------------------------------------------------------------------

cna_locate = function(sample_dir, sample_id) {
  hits = list.files(sample_dir,
                    pattern = paste0("\\.segments_raw\\.txt$|\\.purityploidy\\.txt$|",
                                     "\\.metrics\\.txt$|_fitted_purity_ploidy\\.tsv$|",
                                     "_ranked_solutions\\.tsv$|_segmented_absolute_copy_number\\.tsv$|",
                                     "^solutions_ranks\\.tsv$"),
                    recursive = TRUE, full.names = TRUE)
  # Prefer a file named for the sample; else the first hit
  pick = function(pattern) {
    h = hits[grepl(pattern, basename(hits))]
    if (length(h) == 0) return(NULL)
    own = h[startsWith(basename(h), paste0(sample_id, ".")) |
            startsWith(basename(h), paste0(sample_id, "_"))]
    if (length(own) > 0) own[1] else h[1]
  }
  seg = pick("\\.segments_raw\\.txt$")
  pp  = pick("\\.purityploidy\\.txt$")
  # metrics.txt is a generic name: only ASCAT's, i.e. beside and prefixed like the
  # purityploidy (or segments) file
  anchor = if (!is.null(pp)) pp else seg
  metrics = if (!is.null(anchor)) {
    f = file.path(dirname(anchor),
                  sub("\\.(purityploidy|segments_raw)\\.txt$", ".metrics.txt", basename(anchor)))
    if (file.exists(f)) f else NULL
  }

  # Wakhan sits at a fixed sample_dir/wakhan (real output and staged layout alike); a
  # solutions table found elsewhere is the fallback
  wdir = file.path(sample_dir, "wakhan")
  if (!dir.exists(wdir)) {
    s = hits[basename(hits) == "solutions_ranks.tsv"]
    wdir = if (length(s) > 0) dirname(s[1]) else NA_character_
  }
  sol = if (!is.na(wdir) && file.exists(file.path(wdir, "solutions_ranks.tsv")))
          file.path(wdir, "solutions_ranks.tsv") else NULL
  heat = if (!is.na(wdir)) Sys.glob(file.path(wdir, "*heatmap_ploidy_purity.html")) else character(0)

  # Ranks to look for: the solutions table's, else rank 1 only
  ranks = data.table(solution_rank = 1L, repository_name = NA_character_)
  if (!is.null(sol)) {
    s = tryCatch(fread(sol, sep = "\t", header = TRUE), error = function(e) NULL)
    if (!is.null(s) && nrow(s) > 0 && "solution_rank" %in% names(s))
      ranks = data.table(solution_rank = as.integer(s$solution_rank),
                         repository_name = if ("repository_name" %in% names(s))
                           as.character(s$repository_name) else NA_character_)
  }
  setorder(ranks, solution_rank)
  profiles = list()
  if (!is.na(wdir)) for (i in seq_len(nrow(ranks))) {
    r = ranks$solution_rank[i]; rn = ranks$repository_name[i]
    bed = locate_wakhan_solution_file(wdir, r, rn, "integer_profile.bed")
    bed_hp2 = NULL
    genes = locate_wakhan_solution_file(wdir, r, rn, file.path("genes", "genes_copynumber_states.bed"))
    if (is.null(bed)) {
      # Builds without integer_profile.bed: per-haplotype segments under bed_output/
      bo = locate_wakhan_solution_file(wdir, r, rn, "bed_output")
      hp = if (!is.null(bo)) Sys.glob(file.path(bo, paste0("*_copynumbers_segments_HP_", 1:2, ".bed")))
           else character(0)
      if (length(hp) != 2) next
      bed = hp[1]; bed_hp2 = hp[2]
      if (is.null(genes) && file.exists(file.path(bo, "genes_copynumber_states.bed")))
        genes = file.path(bo, "genes_copynumber_states.bed")
    }
    profiles[[length(profiles) + 1L]] = list(rank = r, bed = bed, bed_hp2 = bed_hp2, genes = genes)
  }

  list(ascat_segments = seg, ascat_purityploidy = pp, ascat_metrics = metrics,
       savana_purity = pick("_fitted_purity_ploidy\\.tsv$"),
       savana_ranked = pick("_ranked_solutions\\.tsv$"),
       savana_segments = pick("_segmented_absolute_copy_number\\.tsv$"),
       savana_no_fit = { f = file.path(sample_dir, "variants", "savana", "No_fit_found_PARAMS.tsv")
                         if (file.exists(f)) f else NULL },
       wakhan = list(dir = wdir, solutions = sol,
                     heatmap = if (length(heat) > 0) heat[1] else NA_character_,
                     profiles = profiles))
}

# ---------------------------------------------------------------------------
# Parse
# ---------------------------------------------------------------------------

cna_parse = function(inputs, section_data, ctx) {
  sex = if (!is.null(ctx$sex)) as.character(unlist(ctx$sex))[1] else "female"
  w = inputs$wakhan

  solutions = parse_wakhan_solutions(w$solutions)
  sol_row = function(rank) {
    if (is.null(solutions)) return(NULL)
    r = solutions[solution_rank == rank]
    if (nrow(r) == 0) NULL else r[1]
  }
  profiles = Filter(Negate(is.null), lapply(w$profiles, function(p) {
    seg = if (!is.null(p$bed_hp2)) parse_wakhan_hp_segments(p$bed, p$bed_hp2)
          else parse_wakhan_integer_profile(p$bed)
    if (is.null(seg) || nrow(seg) == 0) return(NULL)
    r = sol_row(p$rank)
    purity = if (!is.null(r) && "cell_purity" %in% names(r)) as.numeric(r$cell_purity) else NA_real_
    ploidy = if (!is.null(r)) as.numeric(r$ploidy) else NA_real_
    m = cna_coverage_mask(seg, purity, ploidy, sex, ctx$reference)
    seg[, mask := m$mask]
    seg[!is.na(mask), c("cn_a", "cn_b", "total", "minor") := NA_real_]
    if (all(is.na(seg$total))) return(NULL)
    wg = parse_wakhan_genes(p$genes, CNA_MAX_PLAUSIBLE_CN)
    if (!is.null(wg) && nrow(wg$genes) > 0) {
      # Wakhan copies a row's state from the segment at its start; own coverage 0/0 means no phased hets, not no reads
      g = wg$genes
      het = !(g$cov_a %in% 0 & g$cov_b %in% 0)
      gm = !is.na(cna_mask_rows(g$chrom, g$total, ifelse(het, g$cov_a, NA_real_), ifelse(het, g$cov_b, NA_real_),
                                purity, ploidy, m$median, sex, g$start, g$end, ctx$reference))
      if (any(!is.na(seg$mask))) {
        ms = seg[!is.na(mask), .(chrom, start, end)]
        setkey(ms, chrom, start, end)
        gm[unique(foverlaps(g[, .(i = .I, chrom, start, end = start)], ms, nomatch = NULL)$i)] = TRUE
      }
      wg$genes[gm, c("hp1_state", "hp2_state", "total", "minor") := NA_real_]
    }
    if (!is.null(wg) && nrow(wg$genes) > 0) {
      us = seg[!is.na(total), .(chrom, start, end, stotal = total, conf)]
      setkey(us, chrom, start, end)
      ov = foverlaps(wg$genes[, .(i = .I, chrom, start, end, total)], us, nomatch = NULL)
      # The segments carrying the row's own state, else every segment under it
      ov = ov[, if (any(stotal == total, na.rm = TRUE)) .SD[stotal %in% total] else .SD, by = i]
      sup = ov[, .(seg_bp = sum(end - start + 1), seg_conf = if (all(is.na(conf))) NA_real_ else min(conf, na.rm = TRUE)), by = i]
      wg$genes[, `:=`(seg_bp = NA_real_, seg_conf = NA_real_)]
      wg$genes[sup$i, `:=`(seg_bp = sup$seg_bp, seg_conf = sup$seg_conf)]
      wg$genes[is.na(total), `:=`(seg_bp = NA_real_, seg_conf = NA_real_)]
    }
    list(rank = p$rank, purity = purity, ploidy = ploidy,
         confidence = if (!is.null(r) && "confidence" %in% names(r)) as.numeric(r$confidence) else NA_real_,
         path = p$bed, genes_path = p$genes, segments = seg,
         wakhan_genes = wg,
         n_zero_coverage = sum(seg$mask %in% "zero coverage"),
         n_coverage_masked = sum(seg$mask %in% "coverage"),
         coverage_check = m[c("applied", "reason", "median")])
  }))
  top = if (length(profiles) > 0) profiles[[1]] else NULL

  ascat_seg = parse_ascat_integer_segments(inputs$ascat_segments)
  ascat_pp  = if (!is.null(inputs$ascat_purityploidy))
                parse_ascat_purityploidy(inputs$ascat_purityploidy) else NULL
  ascat_metrics = parse_ascat_metrics(inputs$ascat_metrics)
  # SAVANA's rank 1: the fitted file's, else the ranked file's (the same solution when both exist)
  savana_ranked = parse_savana_solutions(inputs$savana_ranked)
  savana = parse_savana_solutions(inputs$savana_purity)
  savana = if (!is.null(savana)) savana[1] else if (!is.null(savana_ranked)) savana_ranked[1]
  savana_seg = parse_savana_segments(inputs$savana_segments)

  # Purity/ploidy of every source found; Wakhan's from the profile used, else its rank 1
  wk_pp = if (!is.null(top) && !is.null(sol_row(top$rank)))
            list(purity = top$purity, ploidy = top$ploidy, rank = as.integer(top$rank)) else
          if (!is.null(solutions)) {
    r = solutions[1]
    list(purity = if ("cell_purity" %in% names(r)) as.numeric(r$cell_purity) else NA_real_,
         ploidy = as.numeric(r$ploidy), rank = as.integer(r$solution_rank))
  }
  pbs = rbindlist(list(
    if (!is.null(wk_pp)) data.table(source = "wakhan", purity = wk_pp$purity, ploidy = wk_pp$ploidy),
    if (!is.null(ascat_pp) && !(is.na(ascat_pp$purity) && is.na(ascat_pp$ploidy)))
      data.table(source = "ascat", purity = ascat_pp$purity, ploidy = ascat_pp$ploidy),
    if (!is.null(savana)) data.table(source = "savana", purity = savana$purity, ploidy = savana$ploidy)
  ))
  if (nrow(pbs) == 0) pbs = data.table(source = character(), purity = numeric(), ploidy = numeric())
  sbs = cna_solutions_by_source(
    pbs, top_rank = c(wakhan = if (!is.null(wk_pp)) wk_pp$rank else NA_integer_, ascat = 1L,
                             savana = if (!is.null(savana)) savana$rank else NA_integer_),
    alternatives = list(
      if (!is.null(wk_pp)) data.table(source = "wakhan", rank = as.integer(solutions$solution_rank),
        purity = if ("cell_purity" %in% names(solutions)) as.numeric(solutions$cell_purity) else NA_real_,
        ploidy = as.numeric(solutions$ploidy)),
      if (!is.null(savana) && !is.null(savana_ranked))
        savana_ranked[, .(source = "savana", rank, purity, ploidy)]))

  source = if (!is.null(top)) "wakhan" else
           if (!is.null(ascat_seg) && nrow(ascat_seg) > 0) "ascat" else NA_character_
  segments = if (identical(source, "wakhan")) top$segments else
             if (identical(source, "ascat")) ascat_seg else NULL

  if (is.na(source) && nrow(pbs) == 0 && is.null(solutions) && is.null(savana_seg) &&
      is.null(inputs$savana_no_fit)) return(NULL)

  # Purity/ploidy of `source`; with no segments, the first source in precedence order
  pp_src = if (!is.na(source)) source else if (nrow(pbs) > 0) pbs$source[1] else NA_character_
  purity = if (!is.na(pp_src) && pp_src %in% pbs$source) pbs[source == pp_src]$purity[1] else NA_real_
  ploidy = if (!is.na(pp_src) && pp_src %in% pbs$source) pbs[source == pp_src]$ploidy[1] else NA_real_
  if (identical(source, "wakhan") && !is.null(top) && !is.na(top$ploidy)) {
    purity = top$purity; ploidy = top$ploidy
  }
  ploidy_estimated = FALSE
  if (!is.na(source) && is.na(ploidy)) {
    a = segments[chrom %in% paste0("chr", 1:22) & !is.na(total)]
    len = pmax(0, a$end - a$start + 1)
    if (sum(len) > 0) { ploidy = round(sum(a$total * len) / sum(len), 2); ploidy_estimated = TRUE }
  }
  pbs[, used := source == pp_src]

  genome = cna_genome_metrics(segments)
  genome$wgd_source = if (!is.na(source)) source else NA_character_
  genome$ascat_wgd = if (!is.null(ascat_metrics)) ascat_metrics$wgd else NA_real_
  genome$ascat_loh = if (!is.null(ascat_metrics)) ascat_metrics$loh else NA_real_
  genome$ascat_gi  = if (!is.null(ascat_metrics)) ascat_metrics$gi else NA_real_

  wg = if (!is.null(top)) top$wakhan_genes else NULL
  wakhan_genes = if (!is.null(wg)) wg$genes else NULL
  wk_ploidy = if (!is.null(top) && !is.na(top$ploidy)) top$ploidy else ploidy

  panels = if (!is.null(ctx$all_panels)) ctx$all_panels else list()
  gc = cna_gene_calls(segments, panels, ploidy, sex, source, wakhan_genes, wk_ploidy, ctx$reference)

  list(
    source = source, purity = purity, ploidy = ploidy, ploidy_estimated = ploidy_estimated,
    purity_by_source = pbs,
    segments = if (!is.null(segments)) segments else .empty_cn_segments(),
    genome = genome,
    genes = gc$genes,
    wakhan_genes = if (!is.null(wakhan_genes)) wakhan_genes else data.table(),
    wakhan_genes_dropped = if (!is.null(wg)) as.integer(wg$n_dropped) else 0L,
    panels_without_coords = gc$panels_without_coords,
    solutions = if (!is.null(solutions)) solutions else data.table(),
    profiles = profiles,
    wakhan_dir = if (!is.null(w$dir)) w$dir else NA_character_,
    wakhan_heatmap = if (!is.null(w$heatmap)) w$heatmap else NA_character_,
    ascat_metrics = ascat_metrics,
    # Both callers' segments, whichever `source` is: the HMF section calls each separately
    ascat_segments = if (!is.null(ascat_seg)) ascat_seg else .empty_cn_segments(),
    ascat_ploidy = if (!is.null(ascat_pp)) ascat_pp$ploidy else NA_real_,
    savana_segments = if (!is.null(savana_seg)) savana_seg else
      data.table(chrom = character(), start = numeric(), end = numeric(), total = numeric(), minor = numeric()),
    solutions_by_source = sbs,
    savana_no_fit = !is.null(inputs$savana_no_fit)
  )
}

# Top rows are `pbs` itself, so the plot, the printed purity line and the disagreement alert cannot diverge
cna_solutions_by_source = function(pbs, top_rank, alternatives = list()) {
  src = as.character(pbs$source)
  tops = data.table(source = src, rank = as.integer(unname(top_rank[src])),
                    purity = as.numeric(pbs$purity), ploidy = as.numeric(pbs$ploidy),
                    top = rep(TRUE, length(src)))
  alt = rbindlist(Filter(Negate(is.null), alternatives), use.names = TRUE)
  if (nrow(alt) == 0) return(tops)
  tr = tops$rank[match(alt$source, src)]
  alt = alt[alt$source %in% src & (is.na(tr) | is.na(alt$rank) | alt$rank != tr)]
  alt = alt[, .(source = as.character(source), rank = as.integer(rank), purity = as.numeric(purity),
                ploidy = as.numeric(ploidy), top = FALSE)]
  setorder(alt, source, rank)
  rbind(tops, alt)
}

# ---------------------------------------------------------------------------
# Static haplotype-resolved profile (replaces the embedded Wakhan Plotly HTML)
# ---------------------------------------------------------------------------

# Concatenated-genome x axis shared by the profile plots; NULL when no chromosome has a length
cna_genome_axis = function(chromosomes, chrom_lens) {
  chroms = chromosomes[chromosomes %in% names(chrom_lens)]
  if (length(chroms) == 0) return(NULL)
  lens = as.numeric(chrom_lens[chroms])
  off  = setNames(c(0, cumsum(lens)[-length(lens)]), chroms)
  list(chroms = chroms, lens = lens, off = off, total = sum(lens),
       bands = data.table(xmin = off, xmax = off + lens, i = seq_along(chroms))[i %% 2 == 0],
       mids = off + lens / 2)
}

# In place: focal segments widened to CNA_PROFILE_MIN_FRAC, widest first so focal ones draw on top.
# `widen` (recycled over the rows of `long`) limits which short rows are widened
cna_place_segments = function(long, ax, widen = TRUE) {
  long[, `:=`(x = start + ax$off[chrom], xend = end + ax$off[chrom])]
  min_w = CNA_PROFILE_MIN_FRAC * ax$total
  long[, w := xend - x]
  sel = long$w < min_w & rep_len(as.logical(widen), nrow(long))
  long[sel, `:=`(x = (x + xend) / 2 - min_w / 2, xend = (x + xend) / 2 + min_w / 2)]
  long[, `:=`(x = pmax(x, 0), xend = pmin(xend, ax$total))]
  setorder(long, -w)
  long[]
}

cna_profile_frame = function(ax, cap) {
  list(
    bands = ggplot2::geom_rect(data = ax$bands, ggplot2::aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
                               fill = "#f1eee6", colour = NA),
    scales = list(
      ggplot2::scale_x_continuous(breaks = ax$mids, labels = sub("^chr", "", ax$chroms),
                                  expand = c(0, 0), limits = c(0, ax$total)),
      ggplot2::scale_y_continuous(breaks = 0:cap, labels = c(0:(cap - 1), paste0(cap, "+")),
                                  limits = c(-0.35, cap + 0.85), expand = c(0, 0)),
      ggplot2::labs(x = NULL, y = "Copy number"),
      ggplot2::theme_classic(base_size = 10),
      ggplot2::theme(legend.position = "top", legend.justification = "right",
                     legend.margin = ggplot2::margin(0, 0, 0, 0),
                     legend.box.spacing = grid::unit(2, "pt"),
                     legend.title = ggplot2::element_text(size = 8),
                     legend.text = ggplot2::element_text(size = 8),
                     axis.ticks.x = ggplot2::element_blank(),
                     axis.text.x = ggplot2::element_text(size = 7),
                     panel.grid.major.y = ggplot2::element_line(colour = "#e6e2d8", linewidth = 0.25))))
}

# ggplot of cn_a/cn_b along a concatenated genome axis; NULL when nothing is plottable.
# `labels` names the two tracks (HP1/HP2 for Wakhan, major/minor for ASCAT).
cna_profile_plot = function(segments, chromosomes, chrom_lens, labels = c("HP1", "HP2"),
                            cap = CNA_PROFILE_YCAP) {
  if (is.null(segments) || nrow(segments) == 0) return(NULL)
  ax = cna_genome_axis(chromosomes, chrom_lens)
  if (is.null(ax)) return(NULL)
  s = segments[chrom %in% ax$chroms & !is.na(total)]
  if (nrow(s) == 0) return(NULL)

  dodge = 0.09
  long = rbindlist(list(
    s[, .(chrom, start, end, cn = cn_a, conf = conf_a, track = labels[1], dy = dodge)],
    s[, .(chrom, start, end, cn = cn_b, conf = conf_b, track = labels[2], dy = -dodge)]
  ))[!is.na(cn)]
  cna_place_segments(long, ax)
  long[, y := pmin(cn, cap) + dy]
  long[is.na(conf), conf := 1]
  above = long[cn > cap]
  above[, xm := (x + xend) / 2]
  cols = setNames(c("#b3402f", "#0d5c75"), labels)
  fr = cna_profile_frame(ax, cap)

  p = ggplot2::ggplot() +
    fr$bands +
    ggplot2::geom_segment(data = long, ggplot2::aes(x = x, xend = xend, y = y, yend = y,
                                                    colour = track, alpha = conf),
                          linewidth = 1.3, lineend = "butt") +
    ggplot2::scale_colour_manual(values = cols, name = NULL) +
    ggplot2::scale_alpha_continuous(range = c(0.25, 1), limits = c(0, 1), breaks = c(0.25, 0.5, 1),
                                    name = "confidence") +
    ggplot2::guides(alpha = ggplot2::guide_legend(override.aes = list(colour = "#5b6770"))) +
    fr$scales
  if (nrow(above) > 0) {
    p = p +
      ggplot2::geom_point(data = above, ggplot2::aes(x = xm, y = cap + 0.38, colour = track),
                          shape = 17, size = 1.6, show.legend = FALSE) +
      ggplot2::geom_text(data = above, ggplot2::aes(x = xm, y = cap + 0.68, label = cn, colour = track),
                         size = 2.3, show.legend = FALSE)
  }
  p
}

# Total and minor, not major = total - minor, so a segment without a minor estimate still shows its total
cna_total_minor_plot = function(segments, chromosomes, chrom_lens, cap = CNA_PROFILE_YCAP) {
  if (is.null(segments) || nrow(segments) == 0) return(NULL)
  ax = cna_genome_axis(chromosomes, chrom_lens)
  if (is.null(ax)) return(NULL)
  s = as.data.table(segments)[chrom %in% ax$chroms & !is.na(total)]
  if (nrow(s) == 0) return(NULL)

  tracks = c(total = "total", minor = "minor allele")
  # Nudged apart only where total and minor coincide (e.g. both 0), or one line hides the other
  dy = ifelse(!is.na(s$minor) & abs(pmin(s$total, cap) - pmin(s$minor, cap)) < CNA_SAVANA_COINCIDE, CNA_SAVANA_NUDGE, 0)
  long = rbindlist(list(
    s[, .(chrom, start, end, cn = as.numeric(total), track = tracks[["total"]], dy = dy)],
    s[, .(chrom, start, end, cn = as.numeric(minor), track = tracks[["minor"]], dy = -dy)]
  ))[!is.na(cn)]
  long[, track := factor(track, levels = unname(tracks))]
  cna_place_segments(long, ax)
  long[, y := pmin(pmax(cn, 0), cap) + dy]
  above = long[cn > cap]
  above[, `:=`(xm = (x + xend) / 2, label = cna_cap_label(cn))]
  setorder(above, -cn)
  fr = cna_profile_frame(ax, cap)

  p = ggplot2::ggplot() +
    fr$bands +
    ggplot2::geom_segment(data = long, ggplot2::aes(x = x, xend = xend, y = y, yend = y, colour = track),
                          linewidth = 1.3, lineend = "butt") +
    ggplot2::scale_colour_manual(values = setNames(c("#b3402f", "#0d5c75"), unname(tracks)),
                                 breaks = intersect(unname(tracks), as.character(long$track)), name = NULL) +
    fr$scales
  if (nrow(above) > 0) {
    p = p +
      ggplot2::geom_point(data = above, ggplot2::aes(x = xm, y = cap + 0.38, colour = track),
                          shape = 17, size = 1.6, show.legend = FALSE) +
      ggplot2::geom_text(data = above, ggplot2::aes(x = xm, y = cap + 0.68, label = label, colour = track),
                         size = 2.3, check_overlap = TRUE, show.legend = FALSE)
  }
  p
}

# One decimal below 10, so 6.2 above a "6+" axis does not read as 6
cna_cap_label = function(cn) {
  r1 = round(cn, 1)
  ifelse(r1 < 10, formatC(r1, format = "f", digits = 1), as.character(round(cn)))
}

# SAVANA minor-allele gaps on the drawn chromosomes only (a female render drops chrY)
cna_count_no_minor = function(segments, chromosomes, chrom_lens) {
  if (is.null(segments) || nrow(segments) == 0) return(0L)
  drawn = intersect(chromosomes, names(chrom_lens))
  as.integer(sum(segments$chrom %in% drawn & !is.na(segments$total) & is.na(segments$minor)))
}

# SAVANA's fractional segments rounded to integer states and merged, for display only.
# Rows without a total are dropped. A run of equal rounded total on one chromosome, with gaps of
# at most `max_gap`, splits only where two known minors differ; an NA minor joins the sub-run
# before it (the one after it if none precedes) and takes its minor
cna_savana_rounded = function(segments, max_gap = CNA_SAVANA_MERGE_GAP) {
  empty = data.table(chrom = character(), start = numeric(), end = numeric(), total = numeric(),
                     minor = numeric(), n_merged = integer())
  if (is.null(segments) || nrow(segments) == 0) return(empty)
  s = as.data.table(segments)
  s = s[!is.na(total), .(chrom = as.character(chrom), start = as.numeric(start), end = as.numeric(end),
                         total = pmax(round(as.numeric(total)), 0),
                         minor = if ("minor" %in% names(s)) round(as.numeric(minor)) else NA_real_)]
  if (nrow(s) == 0) return(empty)
  s[, minor := pmin(pmax(minor, 0), floor(total / 2))]
  s[, ci := match(chrom, unique(chrom))]
  setorder(s, ci, start)
  n = nrow(s)
  brk = c(TRUE, s$chrom[-1] != s$chrom[-n] | s$total[-1] != s$total[-n] |
                s$start[-1] - s$end[-n] - 1 > max_gap)
  s[, run := cumsum(brk)]
  s[, known := nafill(minor, "locf"), by = run]
  s[, sub := 1L + cumsum(!is.na(minor) & !is.na(shift(known)) & minor != shift(known)), by = run]
  out = s[, .(chrom = chrom[1], start = min(start), end = max(end), total = total[1],
              minor = if (all(is.na(minor))) NA_real_ else minor[!is.na(minor)][1],
              n_merged = .N), by = .(run, sub)]
  out[, c("run", "sub") := NULL]
  out[]
}

# Length-weighted share of the drawn, covered genome whose fractional total is more than `tol`
# from an integer; NA when no segment with a total lies on a drawn chromosome
cna_off_integer_share = function(segments, chromosomes, chrom_lens, tol = CNA_SAVANA_OFF_INTEGER) {
  if (is.null(segments) || nrow(segments) == 0) return(NA_real_)
  drawn = intersect(chromosomes, names(chrom_lens))
  ok = segments$chrom %in% drawn & !is.na(segments$total)
  len = pmax(0, as.numeric(segments$end[ok]) - as.numeric(segments$start[ok]) + 1)
  if (sum(len) <= 0) return(NA_real_)
  tot = as.numeric(segments$total[ok])
  sum(len[abs(tot - round(tot)) > tol]) / sum(len)
}

# The SAVANA caption's numbers, all on the drawn chromosomes: segments in and out of
# cna_savana_rounded(), the rounded table itself, the off-integer share and the no-minor count
cna_savana_profile_summary = function(segments, chromosomes, chrom_lens) {
  drawn = intersect(chromosomes, names(chrom_lens))
  s = if (is.null(segments)) NULL else as.data.table(segments)[chrom %in% drawn & !is.na(total)]
  r = cna_savana_rounded(s)
  list(rounded = r, n_in = if (is.null(s)) 0L else nrow(s), n_out = nrow(r),
       off_integer = cna_off_integer_share(s, chromosomes, chrom_lens),
       n_no_minor = cna_count_no_minor(segments, chromosomes, chrom_lens))
}

# Integer total and minor of cna_savana_rounded(), dodged like cna_profile_plot(). Only focal
# events worth seeing are widened: total 0 or at least CNA_AMP_CN_LOW; other short segments keep their width
cna_rounded_profile_plot = function(segments, chromosomes, chrom_lens, cap = CNA_PROFILE_YCAP) {
  if (is.null(segments) || nrow(segments) == 0) return(NULL)
  ax = cna_genome_axis(chromosomes, chrom_lens)
  if (is.null(ax)) return(NULL)
  s = as.data.table(segments)[chrom %in% ax$chroms & !is.na(total)]
  if (nrow(s) == 0) return(NULL)

  tracks = c(total = "total", minor = "minor allele")
  dodge = 0.09
  s[, focal := total == 0 | total >= CNA_AMP_CN_LOW]
  long = rbindlist(list(
    s[, .(chrom, start, end, cn = as.numeric(total), focal, track = tracks[["total"]], dy = dodge)],
    s[, .(chrom, start, end, cn = as.numeric(minor), focal, track = tracks[["minor"]], dy = -dodge)]
  ))[!is.na(cn)]
  long[, track := factor(track, levels = unname(tracks))]
  cna_place_segments(long, ax, widen = long$focal)
  long[, y := pmin(cn, cap) + dy]
  above = long[cn > cap]
  above[, `:=`(xm = (x + xend) / 2, label = as.character(round(cn)))]
  setorder(above, -cn)
  fr = cna_profile_frame(ax, cap)

  p = ggplot2::ggplot() +
    fr$bands +
    ggplot2::geom_segment(data = long, ggplot2::aes(x = x, xend = xend, y = y, yend = y, colour = track),
                          linewidth = 1.3, lineend = "butt") +
    ggplot2::scale_colour_manual(values = setNames(c("#b3402f", "#0d5c75"), unname(tracks)),
                                 breaks = intersect(unname(tracks), as.character(long$track)), name = NULL) +
    fr$scales
  if (nrow(above) > 0) {
    p = p +
      ggplot2::geom_point(data = above, ggplot2::aes(x = xm, y = cap + 0.38, colour = track),
                          shape = 17, size = 1.6, show.legend = FALSE) +
      ggplot2::geom_text(data = above, ggplot2::aes(x = xm, y = cap + 0.68, label = label, colour = track),
                         size = 2.3, check_overlap = TRUE, show.legend = FALSE)
  }
  p
}

# One row per caller's top solution (purity_by_source order) for the Purity & Ploidy tab, `role`
# worded like the purity x ploidy caption: used for the calls, reported with nothing to call, or neither
cna_purity_table = function(cna) {
  empty = data.table(caller = character(), rank = integer(), purity = numeric(), ploidy = numeric(),
                     role = character())
  pbs = if (!is.null(cna)) cna$purity_by_source
  if (is.null(pbs) || nrow(pbs) == 0) return(empty)
  src = as.character(pbs$source)
  sbs = cna$solutions_by_source
  tops = if (!is.null(sbs) && nrow(sbs) > 0) sbs[top %in% TRUE] else NULL
  rank = if (!is.null(tops)) as.integer(tops$rank[match(src, tops$source)]) else rep(NA_integer_, length(src))
  used = purity_used_source(cna)
  has_calls = !is.null(cna$source) && length(cna$source) == 1 && !is.na(cna$source)
  is_used = !is.na(used) & src == used
  role = ifelse(!is_used, "comparison only",
                if (has_calls) "used for the copy-number calls" else "reported (no segments, nothing called)")
  data.table(caller = ifelse(src %in% names(PURITY_SOURCE_LABELS), PURITY_SOURCE_LABELS[src], src),
             rank = rank, purity = as.numeric(pbs$purity), ploidy = as.numeric(pbs$ploidy), role = role)
}

PURITY_SOURCE_COLOURS = c(wakhan = "#0d5c75", ascat = "#b3402f", savana = "#9a7b1c")

purity_ploidy_plot = function(solutions_by_source, used = NA_character_) {
  if (is.null(solutions_by_source) || nrow(solutions_by_source) == 0) return(NULL)
  d = as.data.table(solutions_by_source)[, .(source = as.character(source),
                                             purity = suppressWarnings(as.numeric(purity)),
                                             ploidy = suppressWarnings(as.numeric(ploidy)),
                                             is_top = as.logical(top))]
  d = d[!is.na(purity) & !is.na(ploidy)]
  if (nrow(d) == 0) return(NULL)
  lab = function(x) ifelse(x %in% names(PURITY_SOURCE_LABELS), PURITY_SOURCE_LABELS[x], x)
  srcs = unique(c(intersect(names(PURITY_SOURCE_LABELS), d$source), d$source))
  cols = setNames(ifelse(srcs %in% names(PURITY_SOURCE_COLOURS), PURITY_SOURCE_COLOURS[srcs], "#5b6770"),
                  lab(srcs))
  d[, `:=`(caller = factor(lab(source), levels = lab(srcs)), purity = pmin(pmax(purity, 0), 1))]
  tops = d[is_top %in% TRUE]
  alts = d[!(is_top %in% TRUE)]
  ring = if (length(used) == 1 && !is.na(used)) tops[source == used][1][!is.na(source)] else tops[0]
  # The used source drawn last, so where two top solutions coincide the ringed point is the visible one
  tops = tops[order(source %in% ring$source)]

  kinds = c(top = "top solution", alt = "other ranked solutions", used = "used for CN calls")
  have = c(top = nrow(tops) > 0, alt = nrow(alts) > 0, used = nrow(ring) > 0)
  kinds_have = unname(kinds[have])
  shape_vals = c(16, 1, 1)[have]
  shape_size = c(3, 1.6, 4.6)[have]
  rng = range(d$ploidy)
  xlim = c(max(0, min(1, floor(2 * rng[1] - 1) / 2)), max(5, ceiling(2 * rng[2] + 1) / 2))

  p = ggplot2::ggplot(mapping = ggplot2::aes(x = ploidy, y = purity))
  if (nrow(alts) > 0)
    p = p + ggplot2::geom_point(data = alts, ggplot2::aes(colour = caller, shape = kinds[["alt"]]),
                                size = 1.6, stroke = 0.7)
  if (nrow(tops) > 0)
    p = p + ggplot2::geom_point(data = tops, colour = "white", size = 4, show.legend = FALSE) +
      ggplot2::geom_point(data = tops, ggplot2::aes(colour = caller, shape = kinds[["top"]]), size = 3)
  if (nrow(ring) > 0)
    p = p + ggplot2::geom_point(data = ring, ggplot2::aes(shape = kinds[["used"]]),
                                colour = "#1f2328", size = 4.6, stroke = 0.8)
  p +
    ggplot2::scale_colour_manual(values = cols, breaks = names(cols), name = NULL) +
    ggplot2::scale_shape_manual(values = setNames(shape_vals, kinds_have), breaks = kinds_have, name = NULL) +
    ggplot2::guides(
      colour = ggplot2::guide_legend(order = 1, override.aes = list(shape = 16, size = 3)),
      shape  = ggplot2::guide_legend(order = 2, override.aes = list(size = shape_size, colour = "#5b6770"))) +
    ggplot2::scale_x_continuous(limits = xlim, breaks = seq(ceiling(xlim[1]), floor(xlim[2]), by = 1)) +
    ggplot2::scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                                expand = ggplot2::expansion(add = 0.04)) +
    ggplot2::labs(x = "Ploidy", y = "Purity") +
    ggplot2::theme_classic(base_size = 10) +
    ggplot2::theme(legend.title = ggplot2::element_text(size = 8),
                   legend.text = ggplot2::element_text(size = 8),
                   legend.key.height = grid::unit(12, "pt"),
                   legend.spacing.y = grid::unit(2, "pt"),
                   panel.grid.major = ggplot2::element_line(colour = "#e6e2d8", linewidth = 0.25))
}

savana_cn_status = function(cna) {
  if (!is.null(cna) && !is.null(cna$savana_segments) && nrow(cna$savana_segments) > 0) return("profile")
  pbs = if (!is.null(cna)) cna$purity_by_source
  if (!is.null(pbs) && "savana" %in% pbs$source) return("no_segments")
  if (!is.null(cna) && isTRUE(cna$savana_no_fit)) "no_fit" else "absent"
}

# "no_segments" must also read true for a pipeline that does not stage the segments file
savana_cn_notice = function(status, sample_id) {
  switch(status,
    absent = "No SAVANA copy-number output was found for this sample (not run, or no purity/ploidy fit).",
    no_fit = paste0("SAVANA found no purity/ploidy fit for this sample (variants/savana/No_fit_found_PARAMS.tsv), ",
                    "so it wrote no copy-number profile."),
    no_segments = paste0("SAVANA's purity/ploidy fit was found, but not its copy-number segments (",
                         "variants/savana/", sample_id, "_segmented_absolute_copy_number.tsv), ",
                         "so no SAVANA profile can be drawn."),
    NULL)
}

register_section(list(
  id     = "cna",
  title  = "Copy number",
  locate = cna_locate,
  parse  = cna_parse
))
