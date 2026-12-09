// Read-view tests (assets/js/pileup.js): the R-compressed blob inflates in the browser format,
// the `reads` evidence cell, read grouping/sorting, coverage, vertical layout, homopolymer runs,
// gene models, read classes per colour mode, sample captions and the legend.
//
// tests/fixtures/pileup/blob.json is a hand-written blob (window +-10, 12 tumour / 6 normal reads);
// blob_r.b64 is that JSON through R's memCompress(type = "gzip") + base64enc, which pins the
// cross-language format: R's "gzip" is a zlib stream, DecompressionStream("deflate").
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
check("site spans", [pu.siteSpan([10, 1, "T", 1]), pu.siteSpan([10, 3, "", 3]), pu.siteSpan([10, 4, "TT", 2])],
      [{ from: 10, to: 11 }, { from: 11, to: 14 }, { line: 11 }]);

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
                        pu.sitePos({ s: 191, site: [10, 4, "TT", 2] })], [201, 202, 201]);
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

Promise.all(pending).catch((e) => { failed++; console.error("FAIL " + e); }).then(() => {
  if (failed) { console.error(failed + " check(s) failed"); process.exit(1); }
  console.log("test-pileup: all checks passed (" + pending.length + " async)");
});
