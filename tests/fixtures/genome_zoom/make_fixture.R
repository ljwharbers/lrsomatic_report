# blob.json / blob_r.b64 for tests/js/test-genome-zoom.js, from the input below; from the repo root: Rscript tests/fixtures/genome_zoom/make_fixture.R

# chr1 has every track (CN over the ceiling, all SV types, arcs, stubs to chr2 and unplotted chr9), chr2 a little, chr3 nothing
genome_zoom_fixture = function() {
  sectors = data.table(chrom = c("chr1", "chr2", "chr3"), start_deg = c(450, 300, 200),
                       end_deg = c(310, 210, 100), x0 = 0, x1 = c(2e6, 1e6, 5e5))
  lens = c(chr1 = 2e6, chr2 = 1e6, chr3 = 5e5)
  cyto = data.frame(chrom = c(rep("chr1", 5), "chr2", "chr2", "chr3"),
                    start = c(0, 6e5, 9e5, 11e5, 15e5, 0, 4e5, 0),
                    end = c(6e5, 9e5, 11e5, 15e5, 2e6, 4e5, 1e6, 5e5),
                    name = c("p11", "p10", "cen", "q11", "q12", "p11", "q11", "p11"),
                    stain = c("gneg", "gpos50", "acen", "gpos100", "gneg", "gpos25", "gpos75", "gneg"))
  # SNVs per 100 kb bin; a multi-base change is not counted
  per_bin = list(chr1 = c(0, 1, 2, 0, 0, 5, 12, 3, 0, 0, 1, 0, 0, 0, 8, 2, 0, 0, 1, 0), chr2 = c(3, rep(0, 9)))
  snv = rbindlist(lapply(names(per_bin), function(cc) {
    k = per_bin[[cc]]
    b = rep(seq_along(k) - 1, k)
    data.table(chrom = cc, pos = b * 1e5 + 1000 + sequence(k) * 10, ref = "C", alt = "T")
  }))
  snv = rbind(snv, data.table(chrom = "chr1", pos = 50, ref = "CA", alt = "C"))
  sv = list(
    nontrans = data.table(chrom = "chr1", pos = c(15e4, 7e5, 13e5, 16e5, 195e4, 5e5),
                          end = c(4e5, 12e5, 135e4, 16e5, 24e5, 6e5),
                          svtype = c("DEL", "DUP", "INV", "INS", "DEL", "BND")),
    translocations = data.table(chrom = "chr1", pos = c(3e5, 18e5, 5e5, 12e5),
                                chrom2 = c("chr1", "chr1", "chr2", "chr9"), pos2 = c(9e5, 1e5, 25e4, 777000)))
  cna = list(source = "wakhan",
             segments = data.table(chrom = c("chr1", "chr1", "chr1", "chr2"), start = c(0, 8e5, 15e5, 0),
                                   end = c(8e5, 15e5, 2e6, 1e6), cn_a = c(2, 14, 1, 1), cn_b = c(1, NA, 0, 1),
                                   total = c(3, 15, 1, 2)))
  panels = list(
    lymphoid = list(all_chrom = rep("chr1", 3), all_start = c(200000L, 1000000L, 1205000L),
                    all_end = c(260000L, 1020000L, 1206000L), all_gene = c("GENEA", "MYC", "LONGNAMEGENE")),
    sarcoma = list(all_chrom = rep("chr1", 2), all_start = c(210000L, 1000000L),
                   all_end = c(240000L, 1020000L), all_gene = c("GENEB", "MYC")))
  loci = data.table(gene = "DRV", chrom = "chr1", pos = 1700000)
  genome_zoom_data(sectors, lens, cyto, snv, sv, genome_zoom_cn(cna, circos_cn_segments(cna, NULL)),
                   genome_zoom_genes(panels, loci))
}

if (sys.nframe() == 0L) {
  suppressPackageStartupMessages(library(data.table))
  for (f in c("utils", "references", "parse_smallvariants", "parse_severus", "parse_ascat", "pileup", "genome_zoom"))
    source(file.path("R", paste0(f, ".R")))
  json = genome_zoom_json(genome_zoom_fixture())
  dir = file.path("tests", "fixtures", "genome_zoom")
  writeBin(charToRaw(json), file.path(dir, "blob.json"))
  writeLines(pileup_blob(json), file.path(dir, "blob_r.b64"))
}
