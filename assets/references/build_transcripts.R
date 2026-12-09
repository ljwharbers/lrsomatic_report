#!/usr/bin/env Rscript
# Builds assets/references/<reference>/transcripts.tsv.gz, the one-transcript-per-gene exon
# models the read views draw (R/pileup.R, assets/js/pileup.js). Not run at render time: the
# output is checked in. Sources are the annotations the gene lists were built from
# (assets/gene_lists/README.md).
#
#   Rscript assets/references/build_transcripts.R hg38 gencode.v46.basic.annotation.gtf.gz
#   Rscript assets/references/build_transcripts.R t2t  chm13v2.0_RefSeq_Liftoff_v5.1.gtf.gz \
#       chm13v2.0_RefSeq_Liftoff_v5.1.gff3
#
# Transcript choice per gene: MANE Select, else Ensembl canonical (GENCODE tags), else the
# longest CDS, else the longest transcript. The Liftoff GTF carries no tags, so for t2t the
# MANE Select transcript ids are read from the GFF3 of the same release (third argument).
# Coordinates are 1-based inclusive, as in the GTF. Genes without a CDS are kept only when
# they are lncRNA / named non-coding genes on a primary contig; unnamed LOC models are dropped.

suppressPackageStartupMessages(library(data.table))

args = commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: build_transcripts.R <hg38|t2t> <gtf[.gz]> [mane.gff3]")
reference = args[1]
gtf_path  = args[2]
gff3_path = if (length(args) >= 3) args[3] else NA_character_
stopifnot(reference %in% c("hg38", "t2t"), file.exists(gtf_path))

script_dir = dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
out_path   = file.path(script_dir, reference, "transcripts.tsv.gz")

reader = if (grepl("\\.gz$", gtf_path)) "zcat" else "cat"
gtf = fread(cmd = sprintf("%s %s | awk -F'\\t' '$3==\"exon\"||$3==\"CDS\"||$3==\"transcript\"'",
                          reader, shQuote(gtf_path)),
            sep = "\t", header = FALSE, quote = "", select = c(1, 3, 4, 5, 7, 9),
            col.names = c("chrom", "type", "start", "end", "strand", "attr"))
primary = paste0("chr", c(1:22, "X", "Y", "M"))
gtf = gtf[chrom %in% primary]

attr_val = function(x, key) {
  m = regmatches(x, regexpr(sprintf('%s "[^"]*"', key), x))
  out = rep(NA_character_, length(x))
  out[grepl(sprintf('%s "', key), x, fixed = TRUE)] = sub(sprintf('^%s "(.*)"$', key), "\\1", m)
  out
}
gtf[, transcript := attr_val(attr, "transcript_id")]
gtf[, gene       := attr_val(attr, "gene_name")]
gtf = gtf[!is.na(transcript) & !is.na(gene)]

tx = gtf[type == "transcript", .(transcript, gene, chrom, strand, tx_start = start, tx_end = end,
                                 attr)]
# A PAR gene is annotated on chrX and chrY under one name: one model per (gene, chrom)
tx[, rank := 2L]
if (reference == "hg38") {
  tx[grepl('tag "Ensembl_canonical"', attr, fixed = TRUE), rank := 1L]
  tx[grepl('tag "MANE_Select"', attr, fixed = TRUE), rank := 0L]
  tx[, gene_type := attr_val(attr, "gene_type")]
} else {
  if (!is.na(gff3_path)) {
    mane = fread(cmd = sprintf("grep -F 'tag=MANE Select' %s | cut -f9", shQuote(gff3_path)),
                 sep = "\t", header = FALSE, quote = "", col.names = "attr")
    mane_ids = sub("^ID=([^;]+);.*$", "\\1", mane$attr)
    mane_ids = sub("^rna-", "", mane_ids)
    tx[transcript %in% mane_ids, rank := 0L]
    message(sum(tx$rank == 0L), " MANE Select transcripts matched from the GFF3")
  }
  tx[, gene_type := NA_character_]
}
tx[, attr := NULL]

cds = gtf[type == "CDS", .(cds_start = min(start), cds_end = max(end),
                           cds_len = sum(end - start + 1L)), by = transcript]
ex  = gtf[type == "exon"][order(transcript, start),
          .(exon_starts = paste(start, collapse = ","), exon_ends = paste(end, collapse = ","),
            n_exons = .N, tx_len = sum(end - start + 1L)), by = transcript]
tx = merge(tx, cds, by = "transcript", all.x = TRUE)
tx = merge(tx, ex,  by = "transcript")
tx[is.na(cds_len), cds_len := 0L]

setorder(tx, gene, chrom, rank, -cds_len, -tx_len, transcript)
tx = unique(tx, by = c("gene", "chrom"))

# Size: coding genes always; non-coding ones only when named (not a LOC / ENSG placeholder) and,
# where the annotation says so, lncRNA / miRNA / snRNA / snoRNA
noncoding = tx$cds_len == 0L
placeholder = grepl("^(LOC[0-9]+|ENSG[0-9]+|LINC[0-9]+|[A-Z]+[0-9]+\\.[0-9]+)$", tx$gene)
keep_type = is.na(tx$gene_type) | tx$gene_type %in% c("lncRNA", "miRNA", "snRNA", "snoRNA")
tx = tx[!noncoding | (!placeholder & keep_type)]

tx[, choice := c("MANE Select", "Ensembl canonical", "longest")[rank + 1L]]
tx[, chrom := factor(chrom, levels = primary)]
setorder(tx, chrom, tx_start, tx_end)
out = tx[, .(gene, transcript, chrom, strand, tx_start, tx_end, cds_start, cds_end,
             exon_starts, exon_ends, choice)]

dir.create(dirname(out_path), showWarnings = FALSE, recursive = TRUE)
con = gzfile(out_path, "wt", compression = 9)
writeLines(c(sprintf("# reference: %s", reference),
             sprintf("# source: %s", basename(gtf_path)),
             "# one transcript per gene: MANE Select, else Ensembl canonical, else longest CDS, else longest transcript; 1-based inclusive; built by assets/references/build_transcripts.R"),
           con)
write.table(out, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
close(con)
message(nrow(out), " transcripts -> ", out_path, " (", round(file.size(out_path) / 1e6, 2), " MB); ",
        paste(names(table(out$choice)), table(out$choice), collapse = ", "))
