suppressPackageStartupMessages({
  library(data.table)
})

# Genome circos zoom (assets/js/genome_zoom.js): a linear view of one chromosome or region, opened from
# the static genome circos. R builds one payload from the objects draw_circos() was given, so the zoom
# and the ring cannot disagree; the browser draws it. Circlize-free, so the test suite sources it.
#   window.GENOME_ZOOM  the plain index: geometry and sectors (hit targets need nothing inflated)
#   #genome-zoom-data   base64 of the zlib-compressed blob (pileup_blob()); format in genome_zoom.js

# SNV density bin of the zoom (the ring's is CIRCOS_SNV_BIN, 1 Mb)
GENOME_ZOOM_BIN = 1e5
GENOME_ZOOM_DATA_ID = "genome-zoom-data"
GENOME_ZOOM_SV_TYPES = c("DEL", "DUP", "INV", "INS")

.gz_num = function(x) {
  x = suppressWarnings(as.numeric(x))
  x[!is.finite(x)] = NA_real_
  js_num(x)
}

.gz_has = function(dt, cols) is.data.frame(dt) && nrow(dt) > 0 && all(cols %in% names(dt))

# The copy-number segments the ring drew, uncapped where they can be: the CN section's own segments
# when circos_cn_segments() took them (its test, repeated), else its capped ASCAT fallback.
# list(source, capped, segments = data.table(chrom, start, end, major, minor, total)) or NULL
genome_zoom_cn = function(cna, circos_cn) {
  if (is.null(circos_cn) || !.gz_has(circos_cn$segments, "chr")) return(NULL)
  s = if (!is.null(cna)) cna$segments else NULL
  if (.gz_has(s, c("chrom", "start", "end", "total")) && !is.null(cna$source) && !is.na(cna$source)) {
    s = as.data.table(s)[!is.na(total)]
    if (nrow(s) > 0) {
      a = if ("cn_a" %in% names(s)) suppressWarnings(as.numeric(s$cn_a)) else rep(NA_real_, nrow(s))
      b = if ("cn_b" %in% names(s)) suppressWarnings(as.numeric(s$cn_b)) else rep(NA_real_, nrow(s))
      return(list(source = cna$source, capped = FALSE, segments = data.table(
        chrom = ensure_chr_prefix(as.character(s$chrom)), start = as.numeric(s$start), end = as.numeric(s$end),
        major = pmax(a, b), minor = pmin(a, b), total = as.numeric(s$total))))
    }
  }
  g = as.data.table(circos_cn$segments)
  list(source = circos_cn$source, capped = TRUE, segments = data.table(
    chrom = as.character(g$chr), start = as.numeric(g$startpos), end = as.numeric(g$endpos),
    major = as.numeric(g$major_cn), minor = as.numeric(g$minor_cn), total = as.numeric(g$total_cn)))
}

# Gene track rows: every embedded list's genes (all rows with coordinates, whatever applies_to), one row
# per gene and chromosome with the lists holding it, plus the key-finding loci the ring can label that
# no list places (a point at the locus, on no list). list(lists = names, genes = data.table(gene,
# chrom, start, end, lists = list of 0-based list indexes))
genome_zoom_genes = function(all_panels, loci = NULL) {
  empty = data.table(gene = character(), chrom = character(), start = numeric(), end = numeric(),
                     lists = list())
  panels = if (is.null(all_panels)) list() else all_panels[vapply(all_panels, is.list, logical(1))]
  nms = names(panels)
  if (is.null(nms)) nms = character(0)
  iv = rbindlist(lapply(seq_along(panels), function(i) {
    d = panel_gene_intervals(panels[[i]], "all")
    if (nrow(d) == 0) return(NULL)
    d[, li := i - 1L]
  }))
  out = empty
  if (nrow(iv) > 0) {
    iv = iv[!is.na(chrom) & !is.na(start) & !is.na(end) & !is.na(gene) & nzchar(gene)]
    iv[, `:=`(chrom = ensure_chr_prefix(chrom), gkey = toupper(gene))]
    out = iv[, .(gene = gene[1], start = as.numeric(min(start)), end = as.numeric(max(end)),
                 lists = list(sort(unique(li)))), by = .(gkey, chrom)]
    out = out[, .(gene, chrom, start, end, lists)]
  }
  if (.gz_has(loci, c("gene", "chrom", "pos"))) {
    l = as.data.table(loci)[!is.na(pos) & !is.na(chrom) & !toupper(gene) %in% toupper(out$gene)]
    if (nrow(l) > 0)
      out = rbind(out, data.table(gene = as.character(l$gene), chrom = ensure_chr_prefix(as.character(l$chrom)),
                                  start = round(as.numeric(l$pos)), end = round(as.numeric(l$pos)),
                                  lists = rep(list(integer(0)), nrow(l))))
  }
  list(lists = nms, genes = out)
}

# Per-chromosome data for the plotted chromosomes (`sectors$chrom`, ring order). Every input may be
# NULL or empty; a missing one leaves its track out (`tracks`), never an error.
#   snv         chrom/pos/ref/alt (single-base substitutions are counted, as on the ring)
#   sv_circos   SECTION_DATA$sv$circos: nontrans (chrom, pos, end, svtype) and translocations
#               (chrom, pos, chrom2, pos2: every breakend pair with a partner locus)
#   cn          genome_zoom_cn();  genes  genome_zoom_genes()
genome_zoom_data = function(sectors, chrom_lens, cytobands = NULL, snv = NULL, sv_circos = NULL,
                            cn = NULL, genes = NULL, bin = GENOME_ZOOM_BIN) {
  chroms = as.character(sectors$chrom)
  lens = vapply(seq_along(chroms), function(i) {
    l = if (!is.null(chrom_lens) && chroms[i] %in% names(chrom_lens)) as.numeric(chrom_lens[[chroms[i]]]) else NA_real_
    if (is.na(l) || l <= 0) as.numeric(sectors$x1[i]) else l
  }, numeric(1))
  names(lens) = chroms

  dens = bin_snv_density(snv, lens, bin)
  has_snv = nrow(dens) > 0 && sum(dens$n) > 0

  nt = sv_circos$nontrans
  nt = if (.gz_has(nt, c("chrom", "pos", "svtype")))
         as.data.table(nt)[svtype %in% GENOME_ZOOM_SV_TYPES & !is.na(pos) & chrom %in% chroms] else NULL
  if (!is.null(nt)) {
    ends = if ("end" %in% names(nt)) suppressWarnings(as.numeric(nt$end)) else rep(NA_real_, nrow(nt))
    nt = data.table(chrom = nt$chrom, type = nt$svtype, start = as.numeric(nt$pos),
                    end = ifelse(!is.na(ends) & ends > as.numeric(nt$pos), ends, NA_real_))
  }
  tr = sv_circos$translocations
  jn = NULL
  if (.gz_has(tr, c("chrom", "pos", "chrom2", "pos2"))) {
    tr = unique(as.data.table(tr)[!is.na(pos) & !is.na(pos2) & !is.na(chrom2),
                                  .(chrom = as.character(chrom), pos = as.numeric(pos),
                                    chrom2 = as.character(chrom2), pos2 = as.numeric(pos2))])
    # A same-chromosome pair once, an inter-chromosomal one from both of its ends
    jn = rbind(tr, tr[chrom2 != chrom, .(chrom = chrom2, pos = pos2, chrom2 = chrom, pos2 = pos)])
    jn = jn[chrom %in% chroms]
  }
  has_sv = (!is.null(nt) && nrow(nt) > 0) || (!is.null(jn) && nrow(jn) > 0)

  seg = if (!is.null(cn) && .gz_has(cn$segments, c("chrom", "start", "end")))
          as.data.table(cn$segments)[chrom %in% chroms & !is.na(start) & !is.na(end)] else NULL
  has_cn = !is.null(seg) && nrow(seg) > 0

  g = if (!is.null(genes) && .gz_has(genes$genes, c("gene", "chrom", "start", "end")))
        genes$genes[chrom %in% chroms] else NULL
  has_genes = !is.null(g) && nrow(g) > 0

  cyto = if (.gz_has(cytobands, c("chrom", "start", "end"))) as.data.table(cytobands)[chrom %in% chroms] else NULL

  per = lapply(seq_along(chroms), function(i) {
    cc = chroms[i]
    one = list(c = cc, len = lens[[cc]], b = bin)
    one$cyto = if (!is.null(cyto)) cyto[chrom == cc][order(start)] else NULL
    one$d = if (has_snv) dens[chrom == cc]$n else integer(0)
    one$sv = if (!is.null(nt)) nt[chrom == cc][order(start)] else NULL
    one$j = if (!is.null(jn)) jn[chrom == cc][order(pos)] else NULL
    one$cn = if (has_cn) seg[chrom == cc][order(start)] else NULL
    one$g = if (has_genes) g[chrom == cc][order(start)] else NULL
    one
  })
  list(v = 1L, bin = bin, lists = if (!is.null(genes)) as.character(genes$lists) else character(0),
       cn = if (has_cn) list(source = as.character(cn$source), capped = isTRUE(cn$capped)) else NULL,
       tracks = list(snv = has_snv, sv = has_sv, cn = has_cn, genes = has_genes),
       chroms = per)
}

.gz_rows = function(dt, f) {
  if (is.null(dt) || nrow(dt) == 0) return("[]")
  paste0("[", paste0("[", do.call(paste, c(f(dt), sep = ",")), "]", collapse = ","), "]")
}

.gz_bool = function(x) if (isTRUE(x)) "true" else "false"

# The blob's JSON text (strict JSON: it is JSON.parse()d)
genome_zoom_json = function(d) {
  chroms = vapply(d$chroms, function(ch) {
    paste0('{"c":', js_string(ch$c), ',"len":', .gz_num(ch$len), ',"b":', .gz_num(ch$b),
           ',"cyto":', .gz_rows(ch$cyto, function(x) list(.gz_num(x$start), .gz_num(x$end),
                                                         js_string(x$name), js_string(x$stain))),
           ',"d":', if (length(ch$d)) paste0("[", paste(.gz_num(ch$d), collapse = ","), "]") else "[]",
           ',"sv":', .gz_rows(ch$sv, function(x) list(js_string(x$type), .gz_num(x$start), .gz_num(x$end))),
           ',"j":', .gz_rows(ch$j, function(x) list(.gz_num(x$pos), js_string(x$chrom2), .gz_num(x$pos2))),
           ',"cn":', .gz_rows(ch$cn, function(x) list(.gz_num(x$start), .gz_num(x$end), .gz_num(x$major),
                                                     .gz_num(x$minor), .gz_num(x$total))),
           ',"g":', .gz_rows(ch$g, function(x) list(js_string(x$gene), .gz_num(x$start), .gz_num(x$end),
                                                   vapply(x$lists, function(l) paste0("[", paste(as.integer(l), collapse = ","), "]"),
                                                          character(1)))),
           "}")
  }, character(1))
  cn = if (is.null(d$cn)) "null" else
         paste0('{"source":', js_string(d$cn$source), ',"capped":', .gz_bool(d$cn$capped), "}")
  t = d$tracks
  paste0('{"v":', d$v, ',"bin":', .gz_num(d$bin),
         ',"lists":', if (length(d$lists)) paste0("[", paste(js_string(d$lists), collapse = ","), "]") else "[]",
         ',"cn":', cn,
         ',"tracks":{"snv":', .gz_bool(t$snv), ',"sv":', .gz_bool(t$sv), ',"cn":', .gz_bool(t$cn),
         ',"genes":', .gz_bool(t$genes), "}",
         ',"chroms":[', paste(chroms, collapse = ","), "]}")
}

# The plain index the hit targets are built from (window.GENOME_ZOOM); `cn` as in genome_zoom_data()
genome_zoom_index = function(geometry, sectors, bin = GENOME_ZOOM_BIN, cn = NULL) {
  gk = c("width", "height", "cx", "cy", "r_outer", "r_inner")
  geom = paste0("{", paste0(gk, ":", vapply(gk, function(k) .gz_num(geometry[[k]]), character(1)), collapse = ","), "}")
  secs = paste0("[", paste0("[", js_string(sectors$chrom), ",", .gz_num(round(sectors$start_deg, 5)), ",",
                            .gz_num(round(sectors$end_deg, 5)), ",", .gz_num(sectors$x0), ",",
                            .gz_num(sectors$x1), "]", collapse = ","), "]")
  cnj = if (is.null(cn)) "null" else sprintf("{source:%s,capped:%s}", js_string(cn$source), .gz_bool(cn$capped))
  sprintf("{v:1,geom:%s,sectors:%s,bin:%s,cn:%s}", geom, secs, .gz_num(bin), cnj)
}

# Everything the zoom needs, from draw_circos()'s result and the inputs it drew; NULL when there is no
# geometry (no circos, or a PNG render). list(index, blob, data)
build_genome_zoom = function(circos_res, chrom_lens, cytobands = NULL, snv = NULL, sv_circos = NULL,
                             cna = NULL, circos_cn = NULL, all_panels = NULL, loci = NULL) {
  if (is.null(circos_res) || is.null(circos_res$geometry) || !.gz_has(circos_res$sectors, "chrom")) return(NULL)
  d = genome_zoom_data(circos_res$sectors, chrom_lens, cytobands, snv, sv_circos,
                       genome_zoom_cn(cna, circos_cn), genome_zoom_genes(all_panels, loci))
  list(index = genome_zoom_index(circos_res$geometry, circos_res$sectors, d$bin, d$cn),
       blob = pileup_blob(genome_zoom_json(d)), data = d)
}

# The index and the inert data element, for an asis/html context
genome_zoom_scripts = function(Z) {
  if (is.null(Z)) return("")
  paste0("<script>window.GENOME_ZOOM = ", Z$index, ";</script>\n",
         '<script type="application/octet-stream" id="', GENOME_ZOOM_DATA_ID, '">', Z$blob, "</script>\n")
}

# The host genome_zoom.js draws into, under the circos figure
genome_zoom_panel = function(Z) {
  if (is.null(Z)) return(NULL)
  htmltools::tags$section(id = "genome-zoom-panel", class = "gz-panel", hidden = NA, `aria-live` = "polite")
}
