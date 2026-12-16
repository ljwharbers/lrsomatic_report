# Genome circos zoom payload (R/genome_zoom.R): built from the objects the ring is drawn from

gz_sectors = data.table(chrom = c("chr1", "chr2", "chr3"), start_deg = c(450, 300, 200),
                        end_deg = c(310, 210, 100), x0 = 0, x1 = c(2e6, 1e6, 5e5))
gz_lens = c(chr1 = 2e6, chr2 = 1e6, chr3 = 5e5, chrY = 1e6)
gz_cyto = data.frame(chrom = c("chr1", "chr1", "chr2", "chr3", "chrY"), start = c(0, 1e6, 0, 0, 0),
                     end = c(1e6, 2e6, 1e6, 5e5, 1e6), name = c("p11", "q11", "p11", "p11", "p11"),
                     stain = c("gneg", "acen", "gpos50", "gneg", "gneg"))
gz_snv = data.table(chrom = c("chr1", "chr1", "chr1", "chr2", "chr1"), pos = c(5, 200000, 200001, 10, 7),
                    ref = c("A", "C", "G", "T", "AT"), alt = c("G", "T", "A", "C", "A"))
gz_sv = list(
  nontrans = data.table(chrom = c("chr1", "chr1", "chr2", "chrY", "chr1"), pos = c(100, 5000, 20, 1, 9),
                        end = c(900, 5000, 80, 5, 10), svtype = c("DEL", "INS", "DUP", "DEL", "BND"),
                        svlen = 1, circos_pos = 1, circos_col = "#000"),
  translocations = data.table(chrom = c("chr1", "chr1", "chr2"), pos = c(1000, 300, 400),
                              chrom2 = c("chr2", "chr1", "chrY"), pos2 = c(2000, 1800000, 50)))
gz_cna = list(source = "wakhan",
              segments = data.table(chrom = c("chr1", "chr2"), start = c(1, 1), end = c(2e6, 1e6),
                                    cn_a = c(9, 1), cn_b = c(3, NA), total = c(12, 1)))
gz_circos_cn = circos_cn_segments(gz_cna, NULL)
gz_panels = list(
  lymphoid = list(all_chrom = c("chr1", "chr1", "chr2"), all_start = c(100L, 300L, 10L),
                  all_end = c(200L, 400L, 20L), all_gene = c("MYC", "MYC", "BCL2")),
  sarcoma = list(all_chrom = c("chr1"), all_start = 150L, all_end = 250L, all_gene = "myc"))
gz_loci = data.table(gene = c("MYC", "TP53", "FAR"), chrom = c("chr1", "chr3", "chr9"), pos = c(150, 1000.4, 5))

gz_build = function(...) {
  args = list(sectors = gz_sectors, chrom_lens = gz_lens, cytobands = gz_cyto, snv = gz_snv,
              sv_circos = gz_sv, cn = genome_zoom_cn(gz_circos_cn),
              genes = genome_zoom_genes(gz_panels, gz_loci))
  over = list(...)
  args[names(over)] = over
  do.call(genome_zoom_data, args)
}
gz_chrom = function(d, c) d$chroms[[which(vapply(d$chroms, `[[`, "", "c") == c)]]

test_that("the payload has one entry per plotted chromosome, in ring order, with every track", {
  d = gz_build()
  expect_equal(vapply(d$chroms, `[[`, "", "c"), c("chr1", "chr2", "chr3"))
  expect_equal(d$v, 1L)
  expect_equal(d$bin, GENOME_ZOOM_BIN)
  expect_true(all(unlist(d$tracks)))
  c1 = gz_chrom(d, "chr1")
  expect_equal(c1$len, 2e6)
  expect_equal(length(c1$d), 20)
  # Single-base substitutions only; 200000 and 200001 fall in bins 1 and 2 (bin k = k*b+1 .. (k+1)*b)
  expect_equal(c1$d[1:3], c(1L, 1L, 1L))
  expect_equal(sum(c1$d), 3)
  expect_equal(nrow(c1$cyto), 2)
  # The ring's SV types only; an INS keeps no end; a chrY call is not on the plotted set
  expect_equal(c1$sv$type, c("DEL", "INS"))
  expect_true(is.na(c1$sv$end[2]))
  expect_equal(gz_chrom(d, "chr2")$sv$type, "DUP")
})

test_that("junctions are listed under both chromosomes, a same-chromosome pair once", {
  d = gz_build()
  j1 = gz_chrom(d, "chr1")$j
  j2 = gz_chrom(d, "chr2")$j
  expect_equal(nrow(j1), 2)
  expect_true(all(c("chr2", "chr1") %in% j1$chrom2))
  expect_equal(j1[chrom2 == "chr1"]$pos2, 1800000)
  # chr1:1000 <-> chr2:2000 seen from chr2, and chr2:400 -> chrY (not plotted, still listed)
  expect_equal(j2[chrom2 == "chr1"]$pos, 2000)
  expect_equal(j2[chrom2 == "chr1"]$pos2, 1000)
  expect_equal(j2[chrom2 == "chrY"]$pos, 400)
  expect_equal(nrow(gz_chrom(d, "chr3")$j), 0)
})

test_that("copy number is uncapped from the CN section, capped and flagged from the ASCAT fallback", {
  u = genome_zoom_cn(gz_circos_cn)
  expect_false(u$capped)
  expect_equal(u$source, "wakhan")
  expect_equal(u$segments$major, c(9, NA))
  expect_equal(u$segments$minor, c(3, NA))
  expect_equal(u$segments$total, c(12, 1))
  # The ring's own copy was capped
  expect_equal(gz_circos_cn$segments$total_cn[1], 4)

  ascat = data.table(chr = "chr1", startpos = 1, endpos = 100, major_cn = 4, minor_cn = 1, total_cn = 4)
  cc = circos_cn_segments(NULL, ascat)
  k = genome_zoom_cn(cc)
  expect_true(k$capped)
  expect_equal(k$source, "ascat")
  expect_equal(k$segments$total, 4)
  expect_null(genome_zoom_cn(NULL))

  d = gz_build(cn = k)
  expect_true(d$cn$capped)
  expect_match(genome_zoom_json(d), '"cn":{"source":"ascat","capped":true}', fixed = TRUE)
  expect_match(genome_zoom_json(gz_build()), '"cn":{"source":"wakhan","capped":false}', fixed = TRUE)

  # Raw (fractional) copy number keeps the 7 significant digits it always had in the blob
  raw = data.table(chr = "chr1", startpos = 1, endpos = 248956422, major_cn = 1.98234567891,
                   minor_cn = 0.123456789, total_cn = 2.10580246791)
  expect_match(genome_zoom_json(gz_build(cn = genome_zoom_cn(circos_cn_segments(NULL, raw)))),
               '[1,248956422,1.982346,0.1234568,2.105802]', fixed = TRUE)
})

test_that("the index names the Wakhan rank the ring drew; the blob does not", {
  cc = circos_cn_segments(c(gz_cna, list(profiles = list(list(rank = 2L)))), NULL)
  expect_equal(cc$rank, 2L)
  geom = list(width = 576, height = 576, cx = 288, cy = 288, r_outer = 250.5, r_inner = 115.25)
  Z = build_genome_zoom(list(geometry = geom, sectors = gz_sectors), gz_lens, circos_cn = cc)
  expect_true(endsWith(Z$index, 'cn:{source:"wakhan",capped:false,rank:2}}'))
  expect_match(genome_zoom_json(Z$data), '"cn":{"source":"wakhan","capped":false}', fixed = TRUE)
  ascat = data.table(chr = "chr1", startpos = 1, endpos = 100, major_cn = 4, minor_cn = 1, total_cn = 4)
  Z = build_genome_zoom(list(geometry = geom, sectors = gz_sectors), gz_lens, circos_cn = circos_cn_segments(NULL, ascat))
  expect_true(endsWith(Z$index, 'cn:{source:"ascat",capped:true}}'))
})

test_that("genes: every list's genes with their lists, plus key-finding loci on no list", {
  g = genome_zoom_genes(gz_panels, gz_loci)
  expect_equal(g$lists, c("lymphoid", "sarcoma"))
  myc = g$genes[gene == "MYC"]
  expect_equal(nrow(myc), 1)
  expect_equal(c(myc$start, myc$end), c(100, 400))
  expect_equal(myc$lists[[1]], c(0L, 1L))
  tp = g$genes[gene == "TP53"]
  expect_equal(tp$lists[[1]], integer(0))
  expect_equal(tp$start, 1000)
  # FAR is on an unplotted contig: in the gene table, not in the payload
  d = gz_build()
  expect_false("FAR" %in% unlist(lapply(d$chroms, function(ch) ch$g$gene)))
  expect_equal(gz_chrom(d, "chr3")$g$gene, "TP53")
  expect_equal(nrow(genome_zoom_genes(NULL)$genes), 0)
})

test_that("every input NULL, and each alone NULL, degrades to fewer tracks", {
  none = genome_zoom_data(gz_sectors, NULL)
  expect_false(any(unlist(none$tracks)))
  expect_equal(vapply(none$chroms, `[[`, 0, "len"), c(2e6, 1e6, 5e5))   # from the sectors' x-range
  j = genome_zoom_json(none)
  expect_true(startsWith(j, '{"v":1,'))
  expect_match(j, '"cn":null', fixed = TRUE)
  expect_match(j, '"cyto":[],"d":[],"sv":[],"j":[],"cn":[],"g":[]', fixed = TRUE)

  expect_false(gz_build(snv = NULL)$tracks$snv)
  expect_false(gz_build(sv_circos = NULL)$tracks$sv)
  expect_false(gz_build(sv_circos = list(nontrans = data.table(), translocations = data.table()))$tracks$sv)
  expect_false(gz_build(cn = NULL)$tracks$cn)
  expect_false(gz_build(genes = genome_zoom_genes(list()))$tracks$genes)
  expect_false(gz_build(genes = NULL)$tracks$genes)
  expect_true(gz_build(cytobands = NULL)$tracks$snv)
  for (k in c("snv", "sv_circos", "cn", "genes", "cytobands")) {
    a = list(); a[k] = list(NULL)
    expect_silent(genome_zoom_json(do.call(gz_build, a)))
  }

  expect_null(build_genome_zoom(NULL, gz_lens))
  expect_null(build_genome_zoom(list(geometry = NULL, sectors = gz_sectors), gz_lens))
})

test_that("the index and the blob: strict JSON, zlib, and a round trip", {
  geom = list(width = 576, height = 576, cx = 288, cy = 288, r_anchor = 1, r_label = 2, r_max = 3,
              r_outer = 250.5, r_inner = 115.25)
  Z = build_genome_zoom(list(geometry = geom, sectors = gz_sectors), gz_lens, gz_cyto, gz_snv, gz_sv,
                        gz_circos_cn, gz_panels, gz_loci)
  expect_match(Z$index, "^\\{v:1,geom:\\{width:576,height:576,cx:288,cy:288,r_outer:250.5,r_inner:115.25\\}")
  expect_match(Z$index, 'sectors:[["chr1",450,310,0,2000000],', fixed = TRUE)
  expect_true(endsWith(Z$index, 'bin:100000,cn:{source:"wakhan",capped:false}}'))
  expect_match(genome_zoom_index(geom, gz_sectors), "cn:null}", fixed = TRUE)
  raw = base64enc::base64decode(Z$blob)
  expect_equal(as.integer(raw[1]), 0x78)
  txt = rawToChar(memDecompress(raw, type = "gzip"))
  expect_identical(txt, genome_zoom_json(Z$data))
  expect_match(txt, '"lists":["lymphoid","sarcoma"]', fixed = TRUE)
  expect_match(txt, '["MYC",100,400,[0,1]]', fixed = TRUE)
  expect_match(txt, '["TP53",1000,1000,[]]', fixed = TRUE)
  expect_match(txt, '"j":[[300,"chr1",1800000],[1000,"chr2",2000]]', fixed = TRUE)
  expect_match(txt, '"cn":[[1,2000000,9,3,12]]', fixed = TRUE)
  expect_match(txt, '[1,1000000,null,null,1]', fixed = TRUE)
  expect_false(grepl("Inf|NaN|NA[,\\]]", txt))
  # A symbol from a user's file is escaped for JSON.parse and for an inline <script>
  p = list(x = list(all_chrom = "chr1", all_start = 1L, all_end = 2L, all_gene = 'A"B\\</s'))
  j = genome_zoom_json(gz_build(genes = genome_zoom_genes(p)))
  expect_match(j, '"A\\"B\\\\\\u003c/s"', fixed = TRUE)
  s = genome_zoom_scripts(Z)
  expect_match(s, "window.GENOME_ZOOM = {v:1,", fixed = TRUE)
  expect_match(s, sprintf('<script type="application/octet-stream" id="genome-zoom-data">%s</script>', Z$blob), fixed = TRUE)
  expect_equal(genome_zoom_scripts(NULL), "")
  expect_match(as.character(genome_zoom_panel(Z)), 'id="genome-zoom-panel"', fixed = TRUE)
  expect_null(genome_zoom_panel(NULL))
})

test_that("genome_zoom_json() still writes the JS test's fixture byte for byte", {
  source(file.path(repo_root, "tests", "fixtures", "genome_zoom", "make_fixture.R"), local = TRUE)
  f = file.path(repo_root, "tests", "fixtures", "genome_zoom", "blob.json")
  json = genome_zoom_json(genome_zoom_fixture())
  expect_identical(json, readChar(f, file.size(f), useBytes = TRUE))
  b64 = trimws(readLines(file.path(repo_root, "tests", "fixtures", "genome_zoom", "blob_r.b64"), warn = FALSE))
  expect_identical(rawToChar(memDecompress(base64enc::base64decode(b64), type = "gzip")), json)
})

test_that("genes from lists that have round-tripped through Quarto's YAML params", {
  panels = list(a = load_gene_panel(file.path(repo_root, "tests", "fixtures", "overview", "panel_a.hg38.tsv"), "hg38"))
  # A sequence can come back list-typed, an empty gene set as NULL or list()
  panels$listy = list(name = "listy", all_chrom = list("chr8", "chr1"), all_start = list(127735434L, 10L),
                      all_end = list(127742951L, 20L), all_gene = list("myc", "ONE"))
  panels$empty_null = list(name = "empty_null", genes = list("TP53"), all_chrom = NULL, all_start = NULL,
                           all_end = NULL, all_gene = NULL)
  panels$empty_list = list(name = "empty_list", genes = "TP53", all_chrom = list(), all_start = list(),
                           all_end = list(), all_gene = list())
  y = yaml::yaml.load(yaml::as.yaml(panels))
  y$listy = panels$listy
  y$empty_null = panels$empty_null
  y$sentinel = "__all__"
  g = genome_zoom_genes(y)
  # Every list keeps its index, the non-list entry is skipped
  expect_equal(g$lists, c("a", "listy", "empty_null", "empty_list"))
  myc = g$genes[toupper(gene) == "MYC"]
  expect_equal(nrow(myc), 1)
  expect_equal(myc$lists[[1]], c(0L, 1L))
  expect_equal(g$genes[gene == "ONE"]$chrom, "chr1")
  expect_true(all(vapply(g$genes$lists, function(l) all(l %in% c(0L, 1L)), logical(1))))
  expect_type(g$genes$start, "double")
  d = genome_zoom_data(data.table(chrom = c("chr8", "chr1"), x1 = c(1.5e8, 2.5e8)), NULL, genes = g)
  expect_true(d$tracks$genes)
  expect_match(genome_zoom_json(d), '"lists":["a","listy","empty_null","empty_list"]', fixed = TRUE)
})
