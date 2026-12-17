// Read-view tests (assets/js/pileup.js): the R-compressed blob inflates in the browser format,
// the `reads` evidence cell, read grouping/sorting, coverage, vertical layout, homopolymer runs,
// gene models, read classes per colour mode, sample captions, the legend, and methylation
// (blob v 2: supported versions, offered codes, per-read calls, mark classes, notes, titles, legend).
//
// tests/fixtures/pileup/blob.json is a hand-written blob (window +-10, 12 tumour / 6 normal reads);
// blob_r.b64 is that JSON through R's memCompress(type = "gzip") + base64enc, which pins the
// cross-language format: R's "gzip" is a zlib stream, DecompressionStream("deflate").
// blob_mods.json is a hand-written v 2 blob (CpGs at offsets 1/2, 5/6, 9/10, 13/14, 17/18; 6 tumour
// reads with 5mC + 5hmC and 6mA calls, one of them reverse, one without calls; the normal's methylation
// left out for the size budget); blob_mods_r.b64 was made the same way, from the file's own text:
//
//   Rscript -e 'f = "tests/fixtures/pileup/blob_mods.json"; cat(base64enc::base64encode(memCompress(
//     charToRaw(readChar(f, file.size(f), useBytes = TRUE)), "gzip")), file = "tests/fixtures/pileup/blob_mods_r.b64")'
//
// Plain `node`, no dependencies. Needs Node >= 18 for Blob/DecompressionStream/Response.
//
//   node tests/js/test-pileup.js

const fs = require("fs");
const path = require("path");
const pu = require(path.join(__dirname, "..", "..", "assets", "js", "pileup.js"));

let failed = 0;
const pending = [];
function check(name, got, want) {
  const g = JSON.stringify(got), w = JSON.stringify(want);
  if (g !== w) {
    failed++;
    console.error("FAIL " + name + ": got " + g + ", want " + w);
  }
}

const fx = path.join(__dirname, "..", "fixtures", "pileup");
const blob = JSON.parse(fs.readFileSync(path.join(fx, "blob.json"), "utf8"));
const b64 = fs.readFileSync(path.join(fx, "blob_r.b64"), "utf8");

// R's memCompress(type = "gzip") is zlib-wrapped (78 9c), i.e. "deflate", not "gzip"
const bytes = pu.b64ToBytes(b64);
check("zlib header", [bytes[0], bytes[1]], [0x78, 0x9c]);
if (pu.canDecompress(globalThis)) {
  pending.push(pu.inflateText(bytes, "deflate").then((t) => check("R blob inflates", JSON.parse(t), blob)));
  pending.push(pu.inflateText(bytes).then((t) => check("default format is deflate", JSON.parse(t).k, blob.k)));
} else {
  console.log("skip: this node has no DecompressionStream");
}
check("canDecompress missing", pu.canDecompress({ Blob: function () {}, Response: function () {} }), false);

// Row key from the row's own cells; a numeric pos prints without ".0", escaped cells are unescaped
const cols = { symbol: 0, chrom: 1, pos: 2, ref: 3, alt: 4 };
check("rowKey numeric", pu.rowKey(["BRAF", "chr7", 140753336.0, "A", "T"], cols), "chr7:140753336:A>T");
check("rowKey string pos", pu.rowKey(["BRAF", "chr7", "140753336", "A", "T"], cols), "chr7:140753336:A>T");
check("rowKey indel", pu.rowKey([null, "chr1", 1871655, "TG", "T"], cols), "chr1:1871655:TG>T");
check("rowKey bad pos", pu.rowKey(["x", "chr1", "NA", "A", "T"], cols), null);
check("rowKey no cols", pu.rowKey(["x", "chr1", 1, "A", "T"], { chrom: 1 }), null);

// Index arrays are read through META.fields, never by position
const fields = ["status", "t_dp", "t_ref", "t_alt", "t_alt_fwd", "t_alt_rev", "t_alt_hp1", "t_alt_hp2",
                "t_alt_hp0", "n_dp", "n_alt", "rep", "blob"];
const E = (arr) => pu.indexEntry(arr, fields);
check("indexEntry", E([1, 88, 16, 64, 40, 24, 0, 56, 8, 68, 0, 1, 1]).t_alt_hp2, 56);
check("indexEntry reordered fields", pu.indexEntry([64, 1], ["t_alt", "status"]).t_alt, 64);
check("indexEntry not an array", pu.indexEntry(undefined, fields), null);

// Matched normal, alt reads on HP2
let ev = pu.fmtEvidence(E([1, 88, 16, 64, 40, 24, 0, 56, 8, 68, 0, 1, 1]), true);
check("matched text", ev.text, "T 64/88 · HP2 · N 0/68");
check("matched sort", ev.sort, 64 / 88);
check("matched warn", ev.warn, []);
check("matched html", ev.html.indexOf(">T 64/88 · HP2 · N 0/68<") > 0, true);
check("sentence", pu.evidenceSentence(E([1, 88, 16, 64, 40, 24, 0, 56, 8, 68, 0, 1, 1])),
      "Tumour: 64 of 88 reads over the site are alt-like (73%), 40 forward / 24 reverse; alt reads HP1 0 · HP2 56 · untagged 8. Normal: 0 of 68.");

// Tumour-only: n_* null, no normal part; haplotypes clearly split
ev = pu.fmtEvidence(E([1, 50, 30, 20, 11, 9, 8, 9, 3, null, null, 2, 0]), false);
check("tumour-only text", ev.text, "T 20/50 · HP1+HP2");
check("tumour-only sentence", pu.evidenceSentence(E([1, 50, 30, 20, 11, 9, 8, 9, 3, null, null, 2, 0])).indexOf("Normal"), -1);
// ...and no tag when too few reads are tagged, or the split is lopsided but under 90%
check("few tagged", pu.fmtEvidence(E([1, 40, 38, 2, 1, 1, 1, 1, 0, null, null, 1, 0])).text, "T 2/40");
check("lopsided", pu.fmtEvidence(E([1, 40, 30, 10, 5, 5, 8, 2, 0, null, null, 1, 0])).text, "T 10/40");

// Extraction failed: never "0 alt reads"
ev = pu.fmtEvidence(E([0, 0, 0, 0, 0, 0, 0, 0, 0, null, null, 0, 0]), true);
check("status 0 text", ev.text, "n/a");
check("status 0 sort", ev.sort, -1);
check("status 0 html", /pileup-cell--na/.test(ev.html) && /title="Read extraction failed/.test(ev.html), true);
check("status 0 sentence", pu.evidenceSentence(E([0, 0, 0, 0, 0, 0, 0, 0, 0, null, null, 0, 0])),
      "Read extraction failed for this variant.");

// Strand bias: >= 5 alt reads all on one strand
ev = pu.fmtEvidence(E([1, 30, 24, 6, 6, 0, 0, 0, 6, 25, 0, 1, 1]), true);
check("strand text", ev.text, "T 6/30 · N 0/25 · strand bias");
check("strand warn", ev.warn, ["All 6 alt-like reads are on the forward strand"]);
check("strand mark", /pileup-cell__warn/.test(ev.html), true);
check("4 alt, no strand warning", pu.fmtEvidence(E([1, 30, 26, 4, 0, 4, 0, 0, 4, null, null, 1, 0])).warn, []);

// Alt reads in the matched normal
ev = pu.fmtEvidence(E([1, 40, 30, 10, 5, 5, 0, 0, 10, 35, 3, 1, 1]), true);
check("normal alt text", ev.text, "T 10/40 · N 3/35 · alt in normal");
check("normal alt warn", ev.warn, ["3 alt-like reads in the matched normal"]);
check("1 normal alt read is fine", pu.fmtEvidence(E([1, 40, 30, 10, 5, 5, 0, 0, 10, 35, 1, 1, 1])).warn, []);

// Key not in the index
ev = pu.fmtEvidence(null, true);
check("missing text", ev.text, "");
check("missing sort", ev.sort, -1);
check("missing html", /pileup-cell--none/.test(ev.html) && ev.html.indexOf("–") > 0, true);
check("missing sentence", /^No read evidence was extracted/.test(pu.evidenceSentence(null)), true);

check("homopolymer note", pu.homopolymerNote(E([1, 9, 9, 0, 0, 0, 0, 0, 0, null, null, 6, 1])),
      "Site lies in a 6-bp homopolymer — indel calls here are error-prone.");
check("no homopolymer note", pu.homopolymerNote(E([1, 9, 9, 0, 0, 0, 0, 0, 0, null, null, 3, 1])), "");

// Grouping: HP1 / HP2 / untagged, each alt (2) then other (3) then ref (1) then not covering (0), then start
const t = blob.t.r, idx = (rd) => t.indexOf(rd) + 1;   // 1-based read numbers as in blob.json
let groups = pu.groupReads(blob.t, { group: true, sort: "allele" });
check("groups", groups.map((g) => [g.label, g.hp, g.reads.map(idx)]),
      [["HP1", 1, [6, 7, 8, 9]], ["HP2", 2, [1, 2, 3, 4, 12]], ["untagged", 0, [5, 10, 11]]]);
groups = pu.groupReads(blob.t, { group: false, sort: "start" });
check("ungrouped by start", groups.map((g) => [g.label, g.reads.map(idx)]),
      [["", [1, 2, 3, 5, 6, 7, 8, 9, 10, 11, 12, 4]]]);
groups = pu.groupReads(blob.t, { group: false, sort: "allele" });
check("ungrouped by allele", groups[0].reads.map(idx), [1, 2, 3, 5, 4, 12, 6, 7, 8, 9, 10, 11]);
check("default groups", pu.groupReads(blob.n).map((g) => [g.label, g.reads.length]),
      [["HP1", 2], ["HP2", 2], ["untagged", 2]]);
check("no reads", pu.groupReads({ n: 0, m: 0, r: [] }, { group: false }), []);

// Coverage over the listed reads
const cov = pu.coverage(blob.t, blob.r.length);
check("coverage length", cov.length, 21);
check("coverage site", cov[10], { depth: 11, A: 0, C: 0, G: 1, T: 5, N: 0, del: 0, ins: 0, ref: 5 });
check("coverage deletion", [cov[5].depth, cov[5].del, cov[5].ref, cov[7].del, cov[8].del], [12, 1, 11, 1, 0]);
check("coverage start inside window", [cov[2].depth, cov[3].depth], [11, 12]);
check("coverage extra mismatch", [cov[15].A, cov[15].ref], [1, 10]);
check("coverage insertion", cov[12].ins, 1);
check("coverage normal", pu.coverage(blob.n, 21).map((c) => c.depth).slice(0, 4), [5, 5, 6, 6]);

// Layout: rows per sample, clamped row height, groups stacked below the coverage track
// The fixture's tumour has 14 reads in the window, 12 drawn, 11 of them over the site (allele > 0)
let lay = pu.layoutPileup(blob, { group: true, sort: "allele", dp: { t: 11, n: 6 } });
check("layout samples", lay.samples.map((s) => [s.key, s.label, s.rows, s.groups.length, s.rowH, s.pitch]),
      [["t", "Tumour · all 11 reads over the site drawn, 1 of 3 others", 12, 3, 7, 8],
       ["n", "Normal · 6 reads over the site", 6, 3, 7, 8]]);
check("layout labels without dp", pu.layoutPileup(blob, { group: true }).samples.map((s) => s.label),
      ["Tumour · 12 of 14 reads in the window drawn", "Normal · 6 reads in the window"]);
check("layout winLen", lay.winLen, 21);
check("layout stacked", lay.samples[0].groups[0].y > lay.samples[0].covY &&
      lay.samples[1].y > lay.samples[0].groups[2].y + lay.samples[0].groups[2].height &&
      lay.height > lay.samples[1].groups[2].y, true);
check("layout shown", [lay.samples[0].m, lay.samples[0].n], [12, 14]);
lay = pu.layoutPileup(Object.assign({}, blob, { n: null }), { group: false });
check("tumour-only layout", lay.samples.map((s) => [s.key, s.groups.length]), [["t", 1]]);
const many = { r: blob.r, site: blob.site, t: { n: 400, m: 150, r: Array(150).fill([0, 20, 12, 60, 0, 1, []]) }, n: null };
lay = pu.layoutPileup(many, {});
check("150 reads", [lay.samples[0].rowH, lay.samples[0].pitch, lay.samples[0].rows], [2, 2, 150]);

// Homopolymer runs; an indel's run is looked up from its anchor and the base after it
check("run", pu.homopolymerRun(blob.r, 10), [8, 11]);
check("run of one", pu.homopolymerRun(blob.r, 0), [0, 0]);
check("run at end", pu.homopolymerRun("ACGTT", 4), [3, 4]);
check("run lower case", pu.homopolymerRun("acccg", 2), [1, 3]);
check("run out of range", pu.homopolymerRun("ACG", 7), [7, 7]);
check("indel run after the anchor", pu.siteRun({ r: "GACCCCCT", site: [1, 3, "", 1] }), [2, 6]);
check("snv run at the site", pu.siteRun({ r: "GACCCCCT", site: [1, 1, "T", 1] }), [1, 1]);
check("complex run after the anchor", pu.siteRun({ r: "GACCCCCT", site: [1, 5, "T", 2] }), [2, 6]);
// Complex (type 5, e.g. VCF ATG>AC: anchor A, kref TG, kalt C, span 2): the band covers T and G, not the anchor
check("site spans", [pu.siteSpan([10, 1, "T", 1]), pu.siteSpan([10, 3, "", 3]), pu.siteSpan([10, 4, "TT", 2]),
                     pu.siteSpan([10, 5, "C", 2])],
      [{ from: 10, to: 11 }, { from: 11, to: 14 }, { line: 11 }, { from: 11, to: 13 }]);

// Gene models: [gene, strand, txStart, txEnd, cdsStart, cdsEnd, starts, ends, choice], 1-based inclusive
const G = { source: "test.gtf", tx: {
  "TX1.1": ["FWD", 1, 100, 1000, 150, 900, [100, 400, 800], [200, 500, 1000], "MANE Select"],
  "TX2.1": ["REV", -1, 100, 1000, 150, 900, [100, 400, 800], [200, 500, 1000], "longest"],
  "TX3.1": ["NC", 1, 100, 300, null, null, [100], [300], "longest"] },
  by: { "chr1:201:G>A": ["TX1.1", "TX3.1"] } };
check("genes for a key", pu.genesFor(G, "chr1:201:G>A").map((m) => [m.id, m.gene, m.strand, m.cdsStart]),
      [["TX1.1", "FWD", 1, 150], ["TX3.1", "NC", 1, null]]);
check("genes for an unknown key / no payload", [pu.genesFor(G, "nope"), pu.genesFor(null, "x")], [[], []]);
const fwd = pu.modelOf(G.tx["TX1.1"], "TX1.1"), rev = pu.modelOf(G.tx["TX2.1"], "TX2.1");
// The off-by-one pin: exon 1 ends at 200, so 200 is its last base and 201 (c.N+1 on +) the first of intron 1
check("last exon base", pu.locateInModel(fwd, 200).label, "exon 1 of 3");
check("first intron base", pu.locateInModel(fwd, 201).label, "intron 1 of 2");
check("last intron base / next exon", [pu.locateInModel(fwd, 399).label, pu.locateInModel(fwd, 400).label],
      ["intron 1 of 2", "exon 2 of 3"]);
check("utr", [pu.locateInModel(fwd, 120).label, pu.locateInModel(fwd, 950).label],
      ["exon 1 of 3 (5′ UTR)", "exon 3 of 3 (3′ UTR)"]);
check("reverse strand numbering", [pu.locateInModel(rev, 150).label, pu.locateInModel(rev, 201).label,
                                   pu.locateInModel(rev, 950).label, pu.locateInModel(rev, 120).label],
      ["exon 3 of 3", "intron 2 of 2", "exon 1 of 3 (5′ UTR)", "exon 3 of 3 (3′ UTR)"]);
check("outside", [pu.locateInModel(fwd, 50).kind, pu.locateInModel(fwd, 1001).kind,
                  pu.locateInModel(rev, 50).kind, pu.locateInModel(rev, 1001).kind],
      ["upstream", "downstream", "downstream", "upstream"]);
// Window 151..251 (s = 151, 101 bases): exon 1 covers offsets 0..50, half-open, so offset 50 (base 201) is outside the box
let cm = pu.clipModel(fwd, 151, 101);
check("clip exon to window", cm, { line: [0, 101], exons: [{ from: 0, to: 50, number: 1, cds: [0, 50] }] });
check("clip utr/cds split", pu.clipModel(fwd, 100, 101).exons, [{ from: 0, to: 101, number: 1, cds: [50, 101] }]);
check("clip intron only", pu.clipModel(fwd, 250, 50), { line: [0, 50], exons: [] });
check("clip past the transcript end", pu.clipModel(fwd, 990, 30), { line: [0, 11], exons: [{ from: 0, to: 11, number: 3, cds: null }] });
check("clip reverse exon number", pu.clipModel(rev, 151, 101).exons[0].number, 3);
check("clip non-coding", pu.clipModel(pu.modelOf(G.tx["TX3.1"], "TX3.1"), 90, 30).exons, [{ from: 10, to: 30, number: 1, cds: null }]);
// Site position: SNV at its base, deletion at its first deleted base, insertion at its anchor
check("site position", [pu.sitePos({ s: 191, site: [10, 1, "A", 1] }), pu.sitePos({ s: 191, site: [10, 3, "", 2] }),
                        pu.sitePos({ s: 191, site: [10, 4, "TT", 2] }), pu.sitePos({ s: 191, site: [10, 5, "C", 2] })],
      [201, 202, 201, 202]);
check("caption", pu.modelCaption(fwd, { s: 191, site: [10, 1, "A", 1] }),
      "FWD · TX1.1 (MANE Select) · + strand · intron 1 of 2");
// Layout: a strip above the ruler and one lane per model push everything down; none leaves it as it was
const lay0 = pu.layoutPileup(blob, { group: true });
const layG = pu.layoutPileup(blob, { group: true, genes: pu.genesFor(G, "chr1:201:G>A") });
check("layout without genes", [lay0.rulerY, lay0.refY, lay0.geneY, lay0.samples[0].y], [0, 22, 40, 50]);
check("layout with genes", [layG.stripH, layG.rulerY, layG.refY, layG.geneY, layG.samples[0].y - lay0.samples[0].y,
                            layG.height - lay0.height], [34, 34, 56, 74, 68, 68]);

// Read classes: one colour class per mode; supplementary, MAPQ and the alt accent in every mode.
// read = [st, en, flags (1 rev, 2 supp), mapq, hp, allele, ops]
const rFwdAltHp2 = [0, 20, 12, 60, 2, 2, []], rRevRefHp1 = [0, 20, 13, 60, 1, 1, []];
const rSuppLowOther = [0, 20, 14, 15, 0, 3, []], rZeroOff = [0, 8, 4, 0, 0, 0, []];
// Strand mode is exactly what drawRead() built before colour modes existed
check("readClass strand", [rFwdAltHp2, rRevRefHp1, rSuppLowOther, rZeroOff].map((r) => pu.readClass(r, "strand")),
      ["pileup-read pileup-read--fwd pileup-read--alt",
       "pileup-read pileup-read--rev",
       "pileup-read pileup-read--fwd pileup-read--supp pileup-mq-low",
       "pileup-read pileup-read--fwd pileup-mq-zero"]);
check("readClass haplotype", [rFwdAltHp2, rRevRefHp1, rSuppLowOther, rZeroOff].map((r) => pu.readClass(r, "haplotype")),
      ["pileup-read pileup-read--hp2 pileup-read--alt",
       "pileup-read pileup-read--hp1",
       "pileup-read pileup-read--hp0 pileup-read--supp pileup-mq-low",
       "pileup-read pileup-read--hp0 pileup-mq-zero"]);
check("readClass allele", [rFwdAltHp2, rRevRefHp1, rSuppLowOther, rZeroOff].map((r) => pu.readClass(r, "allele")),
      ["pileup-read pileup-read--al-alt pileup-read--alt",
       "pileup-read pileup-read--al-ref",
       "pileup-read pileup-read--al-other pileup-read--supp pileup-mq-low",
       "pileup-read pileup-read--al-off pileup-mq-zero"]);
check("readClass hp other than 1/2 is untagged", pu.readClass([0, 1, 0, 60, 7, 1, []], "haplotype"),
      "pileup-read pileup-read--hp0");
check("readClass unknown mode falls back to strand", [pu.readClass(rRevRefHp1, "nope"), pu.readClass(rRevRefHp1)],
      ["pileup-read pileup-read--rev", "pileup-read pileup-read--rev"]);
check("readClass modsOn: no colour class", ["strand", "haplotype", "allele"].map((m) => pu.readClass(rFwdAltHp2, m, true))
      .concat([pu.readClass(rSuppLowOther, "allele", true)]),
      ["pileup-read pileup-read--alt", "pileup-read pileup-read--alt", "pileup-read pileup-read--alt",
       "pileup-read pileup-read--supp pileup-mq-low"]);
const colourClasses = (c) => c.split(" ").filter((x) => /^pileup-read--(fwd|rev|hp\d|al-)/.test(x)).length;
check("exactly one colour class", ["strand", "haplotype", "allele"].map((m) =>
  blob.t.r.map((r) => colourClasses(pu.readClass(r, m))).every((k) => k === 1)), [true, true, true]);

check("readTitle", [pu.readTitle(rFwdAltHp2), pu.readTitle(rSuppLowOther), pu.readTitle([0, 1, 1, 0, 0, 0, []])],
      ["Forward strand · MAPQ 60 · HP2 · alt-like",
       "Forward strand · MAPQ 15 · untagged · other allele · supplementary",
       "Reverse strand · MAPQ 0 · untagged · does not cover the site"]);

// Sample captions: n reads in the window, m drawn, dp over the site (R keeps the reads over the site first)
const smp = (n, m) => ({ n: n, m: m, r: [] });
check("caption all drawn", pu.sampleCaption(smp(102, 102), 88, "Tumour"), "Tumour · 88 reads over the site, 14 more in the window");
check("caption all drawn, nothing else in the window", pu.sampleCaption(smp(88, 88), 88, "Normal"), "Normal · 88 reads over the site");
check("caption every read over the site drawn", pu.sampleCaption(smp(230, 150), 88, "Tumour"),
      "Tumour · all 88 reads over the site drawn, 62 of 142 others");
check("caption sampled over the site", pu.sampleCaption(smp(430, 150), 400, "Tumour"),
      "Tumour · 150 of 400 reads over the site drawn (chosen by read name, not allele); 30 more in the window not drawn");
check("caption sampled, nothing else in the window", pu.sampleCaption(smp(400, 150), 400, "Tumour"),
      "Tumour · 150 of 400 reads over the site drawn (chosen by read name, not allele)");
check("caption without dp", [pu.sampleCaption(smp(102, 102), null, "Tumour"), pu.sampleCaption(smp(430, 150), undefined, "Tumour"),
                             pu.sampleCaption(smp(1, 1), "", "Normal")],
      ["Tumour · 102 reads in the window", "Tumour · 150 of 430 reads in the window drawn", "Normal · 1 read in the window"]);
check("caption no reads over the site", [pu.sampleCaption(smp(5, 5), 0, "Normal"), pu.sampleCaption(smp(300, 150), 0, "Tumour")],
      ["Normal · no reads over the site, 5 reads in the window",
       "Tumour · no reads over the site; 150 of 300 reads in the window drawn"]);
check("caption n/m missing: counted from the rows", pu.sampleCaption({ r: blob.n.r }, 6, "Normal"), "Normal · 6 reads over the site");

check("coverage label", [pu.coverageLabel(88, 102, 102), pu.coverageLabel(150, 150, 430), pu.coverageLabel(0, 0, 0)],
      ["[0–88]", "[0–150] drawn", "[0–0]"]);

// Legend: swatches follow the colour mode; the rest is always there, the run and gene lines only when drawn
const legend = (st, genes, run) => pu.legendItems(st, {}, genes, run);
const swatches = (items) => items.filter((i) => i.kind === "swatch").map((i) => i.text);
const always = ["A", "C", "G", "T", "N", "deletion", "insertion", "alt-like read (left edge)",
                "other allele (grey left edge)", "the variant's bases (shaded band)"];
check("legend strand", swatches(legend({ colourBy: "strand", group: true, sort: "allele" }, false, false)),
      ["forward", "reverse"].concat(always));
check("legend haplotype", swatches(legend({ colourBy: "haplotype", group: true, sort: "allele" }, false, true)),
      ["HP1", "HP2", "untagged (no HP tag)"].concat(always, ["homopolymer run at the site (underline)"]));
check("legend allele", swatches(legend({ colourBy: "allele", group: false, sort: "start" }, true, false)),
      ["alt-like", "reference", "other allele", "does not reach the site"].concat(always));
check("legend swatch classes", legend({ colourBy: "allele" }, false, true).filter((i) => i.kind === "swatch")
      .map((i) => i.cls.replace("pileup-sw pileup-sw--", "")),
      ["al-alt", "al-ref", "al-other", "al-off", "a", "c", "g", "t", "n", "del", "ins", "alt-edge", "other-edge", "site", "hp-run"]);
let items = legend({ colourBy: "strand", group: true, sort: "allele" }, true, false);
const texts = (it) => it.filter((i) => i.kind === "text").map((i) => i.text);
check("legend text grouped, with genes", texts(items),
      ["pointed end = read ends here, in its direction; square end at the window edge = continues past it",
       "MAPQ ≥20 solid · 1–19 faded · 0 faint · dashed = supplementary",
       "gene: thick box = coding exon · thin = UTR / non-coding · line = intron, arrows along the strand",
       "Groups: HP1, HP2 from the phasing tag; untagged = not phased. Group counts are reads drawn."]);
check("legend state grouped", items.filter((i) => i.kind === "state").map((i) => i.text),
      ["Colour: strand · order: alt-like reads first · grouped by haplotype"]);
items = legend({ colourBy: "haplotype", group: false, sort: "start" }, false, false);
check("legend text ungrouped, no genes", texts(items).length, 2);
check("legend state ungrouped", items[items.length - 1],
      { kind: "state", cls: "", text: "Colour: haplotype (HP tag) · order: by start position · not grouped" });
check("legend defaults", legend(undefined, false, false).slice(-1)[0].text,
      "Colour: strand · order: alt-like reads first · grouped by haplotype");
check("run drawn from three bases", [pu.runDrawn([4, 5]), pu.runDrawn([4, 6]), pu.runDrawn(pu.siteRun(blob))], [false, true, true]);
check("select values unchanged", [pu.COLOUR_BY.map((o) => o[0]), pu.ORDER_BY.map((o) => o[0])],
      [["strand", "haplotype", "allele"], ["allele", "start"]]);

// --- Methylation (blob v 2) -------------------------------------------------------------------
const mblob = JSON.parse(fs.readFileSync(path.join(fx, "blob_mods.json"), "utf8"));
const mbytes = pu.b64ToBytes(fs.readFileSync(path.join(fx, "blob_mods_r.b64"), "utf8"));
check("mods zlib header", [mbytes[0], mbytes[1]], [0x78, 0x9c]);
if (pu.canDecompress(globalThis)) {
  pending.push(pu.inflateText(mbytes, "deflate").then((t) => check("R mods blob inflates", JSON.parse(t), mblob)));
}

check("blobSupported", [pu.blobSupported(blob), pu.blobSupported(mblob), pu.blobSupported({ v: 3 }),
                        pu.blobSupported({ v: "2" }), pu.blobSupported({}), pu.blobSupported(null)],
      [true, true, false, false, false, false]);

// Offered codes: status ok and calls > 0, always in the order m, h, a
const metaOk = { mods: { status: "ok", samples: { t: { m: "?", h: "?" }, n: { m: "?" } },
                         calls: { m: 183402, h: 183402 }, views: 640 } };
const metaFiber = { mods: { status: "ok", samples: { t: { m: "?", a: "." } }, calls: { a: 900, m: 12 }, views: 20 } };
check("modCodes ok", [pu.modCodes(metaOk), pu.modCodes(metaFiber)], [["m", "h"], ["m", "a"]]);
check("modCodes zero calls", pu.modCodes({ mods: { status: "ok", calls: { m: 0, h: 5, a: 0 } } }), ["h"]);
check("modCodes not ok", ["absent", "unsupported", "off", "failed"].map((s) =>
  pu.modCodes({ mods: { status: s, reason: "x", calls: { m: 5 } } })), [[], [], [], []]);
check("modCodes old report / no calls", [pu.modCodes(undefined), pu.modCodes({}), pu.modCodes({ mods: { status: "ok" } })],
      [[], [], []]);
check("tickedCodes by value, in order", [pu.tickedCodes({ mods: { h: true, m: true } }, metaOk),
                                         pu.tickedCodes({ mods: { m: false, h: true } }, metaOk),
                                         pu.tickedCodes({ mods: { a: true } }, metaOk), pu.tickedCodes({}, metaOk),
                                         pu.tickedCodes({ mods: { m: true } }, undefined)],
      [["m", "h"], ["h"], [], [], []]);
check("modStatusNote", [pu.modStatusNote({ mods: { status: "unsupported", reason: "samtools 1.13 has no --output-mods." } }),
                        pu.modStatusNote({ mods: { status: "failed" } }),
                        pu.modStatusNote({ mods: { status: "off", reason: "--pileup-mods none" } }),
                        pu.modStatusNote({ mods: { status: "absent" } }), pu.modStatusNote(metaOk), pu.modStatusNote(undefined)],
      ["Methylation calls could not be read (samtools 1.13 has no --output-mods) — this is not the same as unmethylated.",
       "Methylation calls could not be read — this is not the same as unmethylated.", null, null, null, null]);

// The data contract's example read: m=0,h=9 at 27; m=9,h=0 at 41; m absent,h=8 at 59; a=9 at 33
const LAY = { C: ["m", "h"], A: ["a"] };
const ex = [0, 100, 12, 60, 2, 2, [50, "T"], [["C", 27, 0, 9, 41, 9, 0, 59, -1, 8], ["A", 33, 9]]];
check("readMods 5mC", pu.readMods(ex, LAY, "m"),
      [{ off: 27, q: 0, other: 0.95, canon: 0 }, { off: 41, q: 9, other: 0.05, canon: 0 },
       { off: 59, q: -1, other: 0.85, canon: 0.15 }]);
check("readMods 5hmC", pu.readMods(ex, LAY, "h"),
      [{ off: 27, q: 9, other: 0.05, canon: 0 }, { off: 41, q: 0, other: 0.95, canon: 0 },
       { off: 59, q: 8, other: 0, canon: 0.15 }]);
check("readMods 6mA", pu.readMods(ex, LAY, "a"), [{ off: 33, q: 9, other: 0, canon: 0.05 }]);
check("readMods nothing to read", [pu.readMods(ex, LAY, "x"), pu.readMods(ex, "budget", "m"), pu.readMods(ex, "error", "m"),
                                   pu.readMods(ex, undefined, "m"), pu.readMods(ex, ["C"], "m"), pu.readMods(ex, {}, "m"),
                                   pu.readMods(ex, { A: ["a"] }, "m"), pu.readMods(blob.t.r[0], LAY, "m"), pu.readMods(null, LAY, "m")],
      [[], [], [], [], [], [], [], [], []]);
// The code order is the sample's: listed h first, the same group reads the other way round
check("readMods follows the layout's order", pu.readMods([0, 9, 0, 60, 0, 1, [], [["C", 3, 9, 0]]], { C: ["h", "m"] }, "m"),
      [{ off: 3, q: 0, other: 0.95, canon: 0 }]);
check("readMods: a position with no code printed is no call", pu.readMods([0, 9, 0, 60, 0, 1, [], [["C", 3, -1, -1, 4, 2, -1]]], LAY, "h"),
      [{ off: 4, q: -1, other: 0.25, canon: 0.75 }]);

const cls = (e) => { const c = pu.modClass(e); return c.kind + c.conf; };
check("modClass hi bins", [5, 6, 7, 8, 9].map((q) => cls({ q: q, other: 0, canon: 1 - (q + 0.5) / 10 })),
      ["hi1", "hi2", "hi2", "hi3", "hi3"]);
check("modClass lo bins", [0, 1, 2, 3, 4].map((q) => cls(pu.readMods([0, 9, 0, 60, 0, 1, [], [["C", 1, q]]], { C: ["m"] }, "m")[0])),
      ["lo3", "lo3", "lo2", "lo2", "lo1"]);
check("modClass: 5mC ticked on a 5hmC base is not unmethylated", pu.readMods(ex, LAY, "m").map(cls), ["amb1", "hi3", "amb1"]);
check("modClass 5hmC", pu.readMods(ex, LAY, "h").map(cls), ["hi3", "amb1", "hi3"]);
check("modClass boundaries", [cls({ q: 4, other: 0, canon: 0.55 }), cls({ q: 4, other: 0.05, canon: 0.5 }),
                              cls({ q: 4, other: 0.45, canon: 0 }), cls({ q: 0, other: 0.05, canon: 0.9 }),
                              cls({ q: 1, other: 0.05, canon: 0.8 }), cls({ q: 3, other: 0.05, canon: 0.6 }),
                              cls({ q: -1, other: 0.05, canon: 0.95 }), cls(null)],
      ["lo1", "lo1", "amb1", "lo3", "lo3", "lo2", "amb1", "amb1"]);

// The fixture: per read and code, as drawn
const mt = mblob.t, ML = mt.mods;
check("fixture 5mC marks", mt.r.map((rd) => pu.readMods(rd, ML, "m").map((e) => e.off + ":" + cls(e))),
      [["1:hi3", "5:amb1", "13:lo3", "17:amb1"], ["2:hi2", "6:lo2", "10:hi3", "14:hi1"], [], ["5:hi2", "13:lo2"], [],
       ["2:lo1", "6:lo3"]]);
check("fixture 5hmC marks", mt.r.map((rd) => pu.readMods(rd, ML, "h").map((e) => e.off + ":" + cls(e))),
      [["1:amb1", "5:hi3", "13:lo3", "17:hi3"], ["2:amb1", "6:lo2", "10:amb1", "14:amb1"], [], ["5:amb1", "13:amb1"], [],
       ["2:lo1", "6:lo3"]]);
check("fixture 6mA marks", mt.r.map((rd) => pu.readMods(rd, ML, "a").map((e) => e.off + ":" + cls(e))),
      [["7:hi3", "12:lo3"], [], [], [], ["12:hi3", "16:lo3"], []]);
// Calls stay on their own base: C for forward reads, the CpG's G for the reverse ones
check("fixture calls on their own base", mt.r.map((rd) => pu.readMods(rd, ML, "m")
  .map((e) => mblob.r.charAt(e.off)).join("")), ["CCCC", "GGGG", "", "CC", "", "GG"]);

check("modNote", [pu.modNote(mblob.n, "Normal", ["m"], metaOk), pu.modNote({ mods: "error", r: [] }, "Tumour", ["m"], metaOk),
                  pu.modNote({ n: 2, m: 2, r: [] }, "Normal", ["m"], metaOk), pu.modNote(mt, "Tumour", ["m", "h", "a"], metaOk),
                  pu.modNote({ mods: { C: ["m"] }, r: [] }, "Tumour", ["h", "a"], metaOk),
                  pu.modNote({ mods: {}, r: [] }, "Tumour", ["m"], metaOk)],
      ["Methylation left out of this view (size budget).", "Methylation could not be read for this view.",
       "The normal alignment carries no methylation calls.", null,
       "No 5hmC or 6mA calls on the tumour reads in this window.", "No 5mC calls on the tumour reads in this window."]);
check("modNote: nothing ticked, no sample, nothing looked for",
      [pu.modNote(mblob.n, "Normal", [], metaOk), pu.modNote(null, "Normal", ["m"], metaOk),
       pu.modNote({ r: [] }, "Normal", ["m"], { mods: { status: "off" } }), pu.modNote({ r: [] }, "Normal", ["m"], undefined)],
      [null, null, null, null]);

check("readTitle with methylation", [pu.readTitle(mt.r[0], ML, ["m", "h"]), pu.readTitle(mt.r[2], ML, ["m"]),
                                     pu.readTitle(mt.r[4], ML, ["a"]), pu.readTitle(mt.r[3], ML, ["h"]),
                                     pu.readTitle([0, 9, 0, 60, 0, 1, [], [["C", 1, 7]]], { C: ["m"] }, ["m"])],
      ["Forward strand · MAPQ 60 · HP1 · alt-like · 5mC: 3 calls, 1 ≥ 50% · 5hmC: 4 calls, 2 ≥ 50%",
       "Forward strand · MAPQ 60 · untagged · reference · 5mC: no calls",
       "Forward strand · MAPQ 60 · untagged · reference · supplementary · 6mA: 2 calls, 1 ≥ 50%",
       "Forward strand · MAPQ 15 · HP2 · alt-like · 5hmC: no calls",
       "Forward strand · MAPQ 60 · untagged · reference · 5mC: 1 call, 1 ≥ 50%"]);
check("readTitle: a string layout has no summary", pu.readTitle(mblob.n.r[0], mblob.n.mods, ["m"]),
      pu.readTitle(mblob.n.r[0]));

// Legend while methylation is shown: neutral bodies replace the colour swatches, then the marks
const modsSt = (mods, extra) => Object.assign({ colourBy: "haplotype", group: true, sort: "allele", mods: mods }, extra || {});
items = pu.legendItems(modsSt({ m: true, h: true }), metaOk, false, false);
check("legend mods ? swatches", swatches(items),
      ["read (grey while methylation is shown)"].concat(always, ["5mC modified", "5mC unmodified", "5hmC modified",
       "5hmC unmodified", "uncertain or another modification (grey outline)"]));
check("legend mods swatch classes", items.filter((i) => i.kind === "swatch").map((i) => i.cls.replace("pileup-sw pileup-sw--", ""))
      .filter((c) => /neutral|mod-/.test(c)), ["neutral", "mod-hi", "mod-lo", "mod-hi", "mod-lo", "mod-amb"]);
check("legend mods ? text", texts(items).slice(0, 4),
      ["paler = less certain", "5mC upper, 5hmC lower half of a mark; thin rows show the likelier one",
       "5mC, 5hmC: no mark = no call", "on reverse-strand reads a CpG's call sits on its G"]);
check("legend mods state", items[items.length - 1].text,
      "Methylation shown: 5mC, 5hmC · order: alt-like reads first · grouped by haplotype");
items = pu.legendItems(modsSt({ a: true }), metaFiber, false, false);
check("legend mods . (6mA only)", [swatches(items).filter((t) => /6mA|uncertain/.test(t)), texts(items).slice(0, 2),
                                   items[items.length - 1].text],
      [["6mA modified", "6mA unmodified", "uncertain or another modification (grey outline)"],
       ["paler = less certain", "6mA: no mark = called unmodified by the caller"],
       "Methylation shown: 6mA · order: alt-like reads first · grouped by haplotype"]);
items = pu.legendItems(modsSt({ m: true, a: true }), metaFiber, false, false);
check("legend mods mixed modes", texts(items).slice(0, 4),
      ["paler = less certain", "5mC: no mark = no call", "6mA: no mark = called unmodified by the caller",
       "on reverse-strand reads a CpG's call sits on its G"]);
// The normal's mode stands in when the tumour has none for the code
check("legend mode from the normal", texts(pu.legendItems(modsSt({ m: true }),
  { mods: { status: "ok", samples: { t: {}, n: { m: "." } }, calls: { m: 3 } } }, false, false))[1],
      "5mC: no mark = called unmodified by the caller");
// No sample states a mode for the code (an inconclusive probe writes {}; calls can name a code the
// probe's reads did not): "?" wording, never a missing line, "undefined" or a throw
check("legend mode unknown falls back to ?", [
  texts(pu.legendItems(modsSt({ m: true }), { mods: { status: "ok", samples: { t: {} }, calls: { m: 3 } } }, false, false))[1],
  texts(pu.legendItems(modsSt({ m: true, h: true }), { mods: { status: "ok", samples: { t: { m: "." }, n: {} },
                                                        calls: { m: 3, h: 2 } } }, false, false)).slice(2, 4),
  texts(pu.legendItems(modsSt({ a: true }), { mods: { status: "ok", calls: { a: 1 } } }, false, false))[1]],
  ["5mC: no mark = no call", ["5mC: no mark = called unmodified by the caller", "5hmC: no mark = no call"],
   "6mA: no mark = no call"]);

// A v1 blob, or nothing ticked, draws exactly as before through the pure paths
const base = { colourBy: "haplotype", group: true, sort: "allele" };
check("legend unticked = no methylation", [pu.legendItems(modsSt({ m: false, h: false }), metaOk, true, true),
                                           pu.legendItems(modsSt({ a: true }), metaOk, true, true),
                                           pu.legendItems(base, undefined, true, true)],
      [pu.legendItems(base, {}, true, true), pu.legendItems(base, {}, true, true), pu.legendItems(base, {}, true, true)]);
check("v1 titles unchanged", blob.t.r.map((rd) => pu.readTitle(rd, blob.t.mods, ["m"])), blob.t.r.map((rd) => pu.readTitle(rd)));
check("v1 titles, nothing ticked", blob.t.r.map((rd) => pu.readTitle(rd, LAY, [])), blob.t.r.map((rd) => pu.readTitle(rd)));
check("v1 reads carry no calls", blob.t.r.map((rd) => pu.readMods(rd, LAY, "m").length).every((n) => n === 0), true);
check("v1 notes", [pu.modNote(blob.t, "Tumour", [], metaOk), pu.modNote(blob.t, "Tumour", ["m"], {})], [null, null]);
check("v2 layout as v1", pu.layoutPileup(mblob, { group: true, dp: { t: 5, n: 3 } }).samples.map((s) => [s.key, s.rows, s.label]),
      [["t", 6, "Tumour · all 5 reads over the site drawn, 1 of 2 others"], ["n", 3, "Normal · 3 reads over the site"]]);

// Read-view button state (row buttons column): enabled only when a drawing is embedded
check("view: no entry", pu.viewAvailability(null).ok, false);
check("view: failed extraction", pu.viewAvailability({ status: 0, blob: 1 }).ok, false);
check("view: counts only", pu.viewAvailability({ status: 1, blob: 0 }).ok, false);
check("view: drawn", pu.viewAvailability({ status: 1, blob: 1 }).ok, true);
check("view: reasons differ", new Set([null, { status: 0 }, { status: 1, blob: 0 }, { status: 1, blob: 1 }]
      .map((e) => pu.viewAvailability(e).why)).size, 4);

// Button-only rows, on a stub document/jQuery that keeps every listener so a row handler cannot hide behind a later one
(function () {
  const mod = path.join(__dirname, "..", "..", "assets", "js", "pileup.js");
  const docH = {}, focused = [];
  let lookups = [], drawH = null;
  function node(tag) {
    return { tagName: String(tag).toUpperCase(), hidden: false, style: {}, textContent: "",
             classList: { add() {}, toggle() {} }, appendChild(c) { c.parentNode = this; return c; },
             setAttribute() {}, addEventListener() {}, contains() { return false; } };
  }
  const tableNode = {}, body = { tagName: "BODY" };
  const panel = Object.assign(node("section"), { hidden: true, getBoundingClientRect: () => ({ top: 0, bottom: 0, height: 0 }) });
  const data = [["BRAF", "chr7", 140753336, "A", "T"], ["TP53", "chr17", 7674220, "C", "T"]];
  const rows = data.map((d) => {
    const tr = { d, classList: { toggle() {} }, focus() { focused.push(tr); },
                 matches: (sel) => sel === "#snv-table tbody tr",
                 closest: (sel) => (sel === "#snv-table tbody tr" ? tr : sel === "#snv-table tbody" ? {} : sel === "table" ? tableNode : null) };
    tr.btn = { tagName: "BUTTON", focus() { focused.push(tr.btn); },
               closest: (sel) => (sel === "a, button, input, select, textarea, label" ? tr.btn : tr.closest(sel)) };
    tr.querySelector = (sel) => (sel === ".row-btn--reads" ? tr.btn : null);
    return tr;
  });
  const cellOf = (tr) => ({ tagName: "TD", closest: (sel) => (sel === "a, button, input, select, textarea, label" ? null : tr.closest(sel)) });
  const api = {
    table: () => ({ body: () => ({ rows }) }),
    row: (tr) => { lookups.push(tr); return { data: () => tr.d }; },
    rows: () => ({ invalidate() {}, data: () => ({ each(fn) { data.forEach(fn); } }) }),
    draw() {}
  };
  const $ = (n) => (n === tableNode ? { DataTable: () => api } : { on(ev, fn) { if (ev === "draw.dt") drawH = fn; } });
  $.fn = { dataTable: { isDataTable: (n) => n === tableNode } };
  const keys = {};
  data.forEach((d) => { keys[pu.rowKey(d, { chrom: 1, pos: 2, ref: 3, alt: 4 })] = [0]; });
  global.window = { PILEUP_META: { fields: ["status"] }, PILEUP_INDEX: keys, SNV_COLS: { symbol: 0, chrom: 1, pos: 2, ref: 3, alt: 4 },
                    jQuery: $, snvTableElem: tableNode, innerHeight: 1000, addEventListener() {} };
  global.document = {
    body, activeElement: body,
    getElementById: (id) => (id === "pileup-panel" ? panel : null),
    createElement: node, createElementNS: (ns, tag) => node(tag), createTextNode: (t) => ({ textContent: t }),
    addEventListener(ev, fn) { (docH[ev] = docH[ev] || []).push(fn); }
  };
  const who = (x) => (x === rows[1].btn ? "button" : x === rows[1] ? "row" : "other");
  const fire = (ev, e) => (docH[ev] || []).forEach((fn) => fn(Object.assign({ preventDefault() {} }, e)));
  try {
    delete require.cache[require.resolve(mod)];
    require(mod);
    drawH({ target: { closest: (sel) => (sel === "#snv-table" ? {} : null) } });
    check("dom: paintRows leaves tr.tabIndex alone", rows.map((tr) => tr.tabIndex), [undefined, undefined]);
    lookups = [];
    rows.forEach((tr) => [tr, cellOf(tr)].forEach((t) => fire("click", { target: t })));
    check("dom: a row click opens nothing", [panel.hidden, lookups.length], [true, 0]);
    lookups = [];
    rows.forEach((tr) => ["Enter", " "].forEach((k) => fire("keydown", { key: k, target: tr })));
    check("dom: Enter/Space on a row opens nothing", [panel.hidden, lookups.length], [true, 0]);
    window.pileupOpenRow(rows[1]);
    check("dom: the read-view button opens the view", panel.hidden, false);
    focused.length = 0;
    fire("keydown", { key: "Escape", target: rows[1].btn });
    check("dom: Escape closes and focuses the open row's button", [panel.hidden, focused.map(who)], [true, ["button"]]);
  } catch (e) {
    failed++;
    console.error("FAIL dom: " + (e && e.stack || e));
  } finally {
    delete global.window;
    delete global.document;
    delete require.cache[require.resolve(mod)];
  }
})();

Promise.all(pending).catch((e) => { failed++; console.error("FAIL " + e); }).then(() => {
  if (failed) { console.error(failed + " check(s) failed"); process.exit(1); }
  console.log("test-pileup: all checks passed (" + pending.length + " async)");
});
