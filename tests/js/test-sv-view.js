// SV views (assets/js/sv_view.js): the pure half. Plain `node`, no dependencies, like the other
// tests here: the module exports its helpers when `module` exists and skips its DOM half without a
// document. Covered: which pieces are kept and how they are arranged for every orientation, the
// exons on a kept piece on either strand, what is never said (a reading frame, a guessed
// orientation), the reads cell, the read rows, the SVG string, the one-panel read view of a span row
// (blob_span.json, hand-written), and the blob format R writes.
//
// tests/fixtures/sv_view/blob.json is a hand-written v1 blob; blob_r.b64 is its R compression:
//   Rscript -e 'source("R/pileup.R"); f = "tests/fixtures/sv_view/blob.json"; writeLines(pileup_blob(sub("\n$", "", readChar(f, file.size(f)))), "tests/fixtures/sv_view/blob_r.b64")'
//
//   node tests/js/test-sv-view.js

const fs = require("fs"), path = require("path"), zlib = require("zlib");
const sv = require(path.join(__dirname, "..", "..", "assets", "js", "sv_view.js"));
const fx = (f) => path.join(__dirname, "..", "fixtures", "sv_view", f);

let failed = 0;
function check(name, got, want) {
  const g = JSON.stringify(got), w = JSON.stringify(want);
  if (g !== w) { failed++; console.error("FAIL " + name + ": got " + g + ", want " + w); }
}
function truthy(name, got) { if (!got) { failed++; console.error("FAIL " + name); } }

// --- Rows and models --------------------------------------------------------------------------
const COLS = { id: 0, svclass: 1, svtype: 2, chrom_a: 3, pos_a: 4, chrom_b: 5, pos_b: 6, orient_a: 7, orient_b: 8, sv_len: 9, support: 10, caller: 11 };
const row = (id, cls, type, ca, pa, cb, pb, oa, ob, len) => [id, cls, type, ca, pa, cb, pb, oa, ob, len === undefined ? null : len, 5, "severus"];
// FWD: + strand, exons 1-4 ascending. REV: - strand, so its exon 1 is the rightmost box
const FWD = ["FWD", 1, 1000, 9000, 1100, 8900, [1000, 3000, 5000, 8000], [1200, 3200, 5200, 9000], "MANE Select"];
const REV = ["REV", -1, 21000, 29000, 21100, 28900, [21000, 23000, 25000, 28000], [21200, 23200, 25200, 29000], "MANE Select"];
const G = { source: "toy", tx: { F: FWD, R: REV }, by: { tra: [["F"], ["R"], 0], del: [["F"], [], 3] } };

check("rowSv reads by name, orientation as a sign",
      sv.rowSv(row("x", "translocation", "BND", "chr1", 4000, "chr2", 24000, 1, -1), COLS),
      { id: "x", svclass: "translocation", svtype: "BND", ca: "chr1", pa: 4000, cb: "chr2", pb: 24000, oa: 1, ob: -1, len: null, support: 5, vaf: null, caller: "severus" });
check("rowSv: a missing orientation is null, never 0", sv.rowSv(row("x", "INS", "INS", "chr1", 5, "chr1", 5, null, ""), COLS).oa, null);
check("genesFor: no model near a row is known; past the budget, or without a payload, is not",
      [sv.genesFor(G, "nope").known, sv.genesFor(Object.assign({ dropped: ["nope"] }, G), "nope").known, sv.genesFor(null, "tra").known], [true, false, false]);
check("genesFor: models per side", sv.genesFor(G, "tra").a.map((m) => m.gene).concat(sv.genesFor(G, "tra").b.map((m) => m.gene)), ["FWD", "REV"]);

const fwd = sv.modelOf(FWD, "F"), rev = sv.modelOf(REV, "R");
check("exon numbers follow the transcript", [sv.exonNumber(fwd, 0), sv.exonNumber(rev, 0), sv.exonNumber(rev, 3)], [1, 4, 1]);
check("locate: intron on +", sv.locate(fwd, 4000).label, "intron 2 of 3");
check("locate: intron on -", sv.locate(rev, 24000).label, "intron 2 of 3");
check("locate: exon", sv.locate(fwd, 3100).label, "exon 2 of 4");
check("locate: outside names the gene", sv.locate(fwd, 500).label, "500 bp upstream of FWD");
check("exonRange", [sv.exonRange([1, 2, 3]), sv.exonRange([5]), sv.exonRange([1, 2, 4]), sv.exonRange([])], ["exons 1–3", "exon 5", "exons 1–2, 4", ""]);
check("exonsWithin needs the whole exon", sv.exonsWithin(fwd, 2900, 5100), [2]);

// --- Kinds --------------------------------------------------------------------------------------
const kind = (r) => sv.svModel(sv.rowSv(r, COLS), null).kind;
check("kind: oriented pair", kind(row("x", "translocation", "BND", "chr1", 10, "chr2", 20, 1, -1)), "junction");
check("kind: pair without orientation", kind(row("x", "translocation", "BND", "chr1", 10, "chr2", 20, null, null)), "unoriented");
check("kind: one orientation missing", kind(row("x", "translocation", "BND", "chr1", 10, "chr2", 20, 1, null)), "unoriented");
check("kind: INV without STRANDS", kind(row("x", "INV", "INV", "chr1", 10, "chr1", 9000, null, null)), "unoriented");
check("kind: a DEL states its orientation by its type", kind(row("x", "DEL", "DEL", "chr1", 10, "chr1", 900, null, null)), "junction");
check("kind: insertion", kind(row("x", "INS", "INS", "chr1", 10, "chr1", 10, null, null, 300)), "ins");
check("kind: single breakend", kind(row("x", "single breakend", "sBND", "chr1", 10, null, null, 1, null)), "single");
check("kind: single breakend without orientation", kind(row("x", "single breakend", "sBND", "chr1", 10, null, null, null, null)), "unoriented");
check("DEL / DUP orientation from the type", [
  sv.orientations(sv.rowSv(row("x", "DEL", "DEL", "chr1", 10, "chr1", 900, null, null), COLS)),
  sv.orientations(sv.rowSv(row("x", "DUP", "DUP", "chr1", 10, "chr1", 900, null, null), COLS)),
  sv.orientations(sv.rowSv(row("x", "intra-chr breakend", "BND", "chr1", 10, "chr1", 900, null, null), COLS))],
  [{ oa: 1, ob: -1 }, { oa: -1, ob: 1 }, { oa: null, ob: null }]);

// --- The arrangement of the kept pieces: left ends at the junction, right starts there ---------------
const arr = (oa, ob) => sv.svModel(sv.rowSv(row("tra", "translocation", "BND", "chr1", 4000, "chr2", 24000, oa, ob), COLS), sv.genesFor(G, "tra"))
  .pieces.map((p) => p.end + (p.flip ? "r" : ""));
check("+ -: A then B", arr(1, -1), ["A", "B"]);
check("- +: B then A", arr(-1, 1), ["B", "A"]);
check("+ +: A then B reversed", arr(1, 1), ["A", "Br"]);
check("- -: A reversed then B", arr(-1, -1), ["Ar", "B"]);

const tra = sv.svModel(sv.rowSv(row("tra", "translocation", "BND", "chr1", 4000, "chr2", 24000, 1, -1), COLS), sv.genesFor(G, "tra"));
check("two lanes for two contigs", tra.lanes.map((l) => l.chrom), ["chr1", "chr2"]);
check("the kept range runs to the breakpoint", [tra.pieces[0].to, tra.pieces[1].from], [4000, 24000]);
// + strand, left kept: exons 1-2. - strand, right kept: its exons 1-2 too (the rightmost boxes)
check("kept exons on +", sv.pieceFacts(tra.pieces[0], fwd).kept, [1, 2]);
check("kept exons on -", sv.pieceFacts(tra.pieces[1], rev).kept, [1, 2]);
check("opposite strands across a +- junction read towards each other",
      tra.sentences.filter((s) => /opposite directions \(towards each other\)/.test(s)).length, 1);
// The same genes with B kept on its left and drawn reversed: REV now reads left to right, after FWD
const inv = sv.svModel(sv.rowSv(row("tra", "translocation", "BND", "chr1", 4000, "chr2", 24000, 1, 1), COLS), sv.genesFor(G, "tra"));
check("a reversed piece mirrors the direction", sv.pieceFacts(inv.pieces[1], rev).dir, 1);
check("kept exons on a reversed - piece", sv.pieceFacts(inv.pieces[1], rev).kept, [3, 4]);
truthy("same direction names the order", inv.sentences.some((s) => s.indexOf("FWD and REV read in the same direction across the junction, FWD first (exons 1–2 of FWD's 4, then exons 3–4 of REV's 4)") === 0));
// A breakpoint inside an exon: that exon is on neither side whole
const inEx = sv.svModel(sv.rowSv(row("tra", "translocation", "BND", "chr1", 3100, "chr2", 24000, 1, -1), COLS), sv.genesFor(G, "tra"));
check("the broken exon is not kept", sv.pieceFacts(inEx.pieces[0], fwd).kept, [1]);

// What is never said
[tra, inv, inEx].forEach((m, i) => {
  const all = m.sentences.join(" ");
  truthy("no frame claim " + i, !/in[- ]frame|out of frame|5′|3′|fusion/i.test(all.replace("Whether the reading frame is kept is not assessed here.", "")));
});
const unor = sv.svModel(sv.rowSv(row("u", "translocation", "BND", "chr1", 4000, "chr2", 24000, null, null), COLS), sv.genesFor(G, "tra"));
check("unoriented: nothing joined", unor.pieces.length, 0);
truthy("unoriented: says so", /without stating which side of each breakpoint is kept/.test(unor.sentences[0]));

// --- Deletion, duplication, insertion, single breakend ----------------------------------------------
const del = sv.svModel(sv.rowSv(row("del", "DEL", "DEL", "chr1", 2500, "chr1", 5500, 1, -1, 3000), COLS), sv.genesFor(G, "del"));
check("a deletion inside one gene is one lane", [del.lanes.length, del.lanes[0].bps.map((b) => b.end)], [1, ["A", "B"]]);
truthy("deleted exons are named", del.sentences.indexOf("Inside the deleted segment: exons 2–3 of FWD's 4.") >= 0);
truthy("models not drawn are counted", del.sentences.some((s) => /^3 more gene models/.test(s)));
const dup = sv.svModel(sv.rowSv(row("del", "DUP", "DUP", "chr1", 2500, "chr1", 5500, -1, 1, 3000), COLS), sv.genesFor(G, "del"));
check("a tandem duplication joins the end of the segment to its start", dup.pieces.map((p) => [p.end, p.from < p.to, p.bp]), [["B", true, 5500], ["A", true, 2500]]);
truthy("duplication wording", dup.sentences.some((s) => /present twice/.test(s)));
const ins = sv.svModel(sv.rowSv(row("i", "INS", "INS", "chr1", 4000, "chr1", 4000, null, null, 320), COLS), sv.genesFor(G, "del"));
check("insertion pieces", ins.pieces.map((p) => p.role + (p.len ? ":" + p.len : "")), ["kept", "inserted:320", "kept"]);
truthy("insertion sentence", /^An insertion of 320 bp at chr1:4,000/.test(ins.sentences[0]) && ins.sentences[1] === "It lies in intron 2 of 3 of FWD.");
const sgl = sv.svModel(sv.rowSv(row("s", "single breakend", "sBND", "chr1", 4000, null, null, -1, null), COLS), null);
check("single breakend kept on its right: unknown sequence first", sgl.pieces.map((p) => p.role), ["unknown", "kept"]);

// --- The reads cell ---------------------------------------------------------------------------------
const FIELDS = ["status", "t_sup", "t_ref_a", "t_ref_b", "t_sup_hp1", "t_sup_hp2", "t_sup_hp0", "n_sup", "n_ref_a", "n_ref_b", "blob"];
const cell = (arr, hasNormal) => sv.readsCell(sv.indexEntry(arr, FIELDS), hasNormal);
check("cell: both ends, one haplotype, clean normal", cell([1, 18, 21, 30, 0, 17, 1, 0, 40, 41, 1], true).text, "T 18 · 21/30 ref · HP2 · N 0");
check("cell: one breakpoint, no normal", cell([1, 16, 24, null, 1, 1, 14, null, null, null, 1], false).text, "T 16 · 24 ref");
check("cell: both haplotypes", cell([1, 10, 5, 5, 5, 5, 0, null, null, null, 1]).text, "T 10 · 5 ref · HP1+HP2");
truthy("cell: support in the normal is flagged", /svview-cell__warn/.test(cell([1, 10, 5, 5, 0, 0, 10, 9, 5, 5, 1], true).html));
check("cell: a failed extraction is n/a, not zero", [cell([0, null, null, null, null, null, null, null, null, null, 0]).text, cell([0]).sort], ["n/a", -1]);
check("cell: not extracted is empty", cell(null).text, "");
check("cell: sorts on the supporting reads", cell([1, 7, 1, 1, 0, 0, 7, null, null, null, 1]).sort, 7);

// --- The blob R writes, and the read rows -------------------------------------------------------------
const want = JSON.parse(fs.readFileSync(fx("blob.json"), "utf8"));
const got = JSON.parse(zlib.inflateSync(Buffer.from(fs.readFileSync(fx("blob_r.b64"), "utf8").trim(), "base64")).toString("utf8"));
check("R's compression inflates as zlib to the same blob", got, want);
const rows = sv.layoutReads(want.t);
check("one row per read, supporting first", rows.map((r) => [r.link, r.cls, r.segs.length]),
      [[0, 2, 2], [1, 2, 2], [2, 2, 2], [3, 1, 1], [4, 1, 1], [5, 1, 1], [6, 0, 1]]);
check("read classes", [sv.readClass(rows[0], rows[0].segs[1], "evidence"), sv.readClass(rows[4], rows[4].segs[0], "haplotype"),
                       sv.readClass(rows[6], rows[6].segs[0], "evidence")],
      ["svv-read svv-read--sup svv-read--supp", "svv-read svv-read--hp2", "svv-read svv-read--other svv-read--lowmq"]);

// --- The drawing: a string, classes only ----------------------------------------------------------------
const svg = sv.renderSvg(tra, want, { width: 900 });
truthy("svg root", /^<svg xmlns="http:\/\/www.w3.org\/2000\/svg" class="svview-svg" viewBox="0 0 900 [0-9.]+"/.test(svg) && /<\/svg>$/.test(svg));
truthy("no inline colours", !/fill="|stroke="|style="/.test(svg));
check("one bar per segment", (svg.match(/class="svv-read /g) || []).length, 10);
check("two reference lanes, two kept sides, one junction", [(svg.match(/class="svv-chrom"/g) || []).length, (svg.match(/class="svv-keep /g) || []).length, (svg.match(/class="svv-junction"/g) || []).length], [2, 2, 1]);
truthy("gene names carry their drawn direction", svg.indexOf("FWD →") >= 0 && svg.indexOf("← REV") >= 0);
truthy("a reversed piece flips the arrow", sv.renderSvg(inv, null, {}).indexOf("REV →") >= 0);
truthy("CIGAR events are drawn", /class="svv-del"/.test(svg) && /class="svv-ins"/.test(svg));
truthy("text is escaped", sv.renderSvg(sv.svModel(Object.assign(sv.rowSv(row("a<b", "translocation", "BND", "chr1", 4000, "chr2", 24000, 1, -1), COLS)), null), null, {}).indexOf("a&lt;b") >= 0);
truthy("no reads, no read panel", sv.renderSvg(tra, null, {}).indexOf("svv-reads-bg") < 0);
truthy("unoriented draws no result", sv.renderSvg(unor, null, {}).indexOf(">Result<") < 0);
truthy("a lane without models says which case it is",
       sv.renderSvg(sv.svModel(sv.rowSv(row("nope", "translocation", "BND", "chr1", 4000, "chr2", 24000, 1, -1), COLS), sv.genesFor(G, "nope")), null, {}).indexOf("no gene model here") >= 0 &&
       sv.renderSvg(sv.svModel(sv.rowSv(row("nope", "translocation", "BND", "chr1", 4000, "chr2", 24000, 1, -1), COLS), sv.genesFor(null, "nope")), null, {}).indexOf("gene models not embedded for this row") >= 0);

// --- Breakend rows are drawn exactly as before the framed read panel existed ------------------------
// md5 of renderSvg() at 68a94e9; they change only when the schematic or the two-window read panel
// changes on purpose
const md5 = (x) => require("crypto").createHash("md5").update(x).digest("hex");
check("unchanged drawings", [md5(svg), md5(sv.renderSvg(unor, want, { width: 900 })), md5(sv.renderSvg(sgl, null, { width: 900 })), md5(sv.renderSvg(del, null, { width: 900 }))],
      ["9aee01c7f42de9e3c5374010ee5c85b6", "f011ace3626a4252603d2369acd82088", "ac9b6c474dfcc53d3346023d6e9e0620", "f6ccd4231e950555fa9470ebd02d2113"]);

// --- A span row's reads: one panel over the whole event --------------------------------------------
// blob_span.json: the 3 kb deletion above in one frame (chr1:1,900-6,100), two split reads, one read
// with the deletion in its CIGAR, reference reads at either end, a normal
const span = JSON.parse(fs.readFileSync(fx("blob_span.json"), "utf8"));
check("framedSide: only a single side marked fr", [!!sv.framedSide(span), !!sv.framedSide(want), !!sv.framedSide(null)], [true, false, false]);
const ft = sv.frameTrack(del, span.sides[0]);
check("frameTrack: the band is the deleted segment", [ft.band.kind, ft.band.from, ft.band.to, ft.band.label], ["del", 2500, 5500, "deleted · 3 kb"]);
check("frameTrack: models in the frame; the one running past it is also shown whole", [ft.genes.map((m) => m.gene), ft.strip && ft.strip.gene], [["FWD"], "FWD"]);
check("frameTrack: exons wholly inside the deletion are lost", fwd.starts.map((x, i) => ft.lost(fwd, i)), [false, true, true, false]);
const fsvg = sv.renderSvg(del, span, { width: 900 });
truthy("framed: no inline colours", !/fill="|stroke="|style="/.test(fsvg));
check("framed: one read stack per sample, no second window", [(fsvg.match(/class="svv-reads-bg"/g) || []).length, fsvg.indexOf("reads at the breakpoint")], [2, -1]);
check("framed: one band, labelled", [(fsvg.match(/class="svv-band svv-band--del"/g) || []).length, fsvg.indexOf(">deleted · 3 kb</text>") >= 0], [1, true]);
check("framed: a line joins the two segments of each split read", (fsvg.match(/class="svv-link"/g) || []).length, 2);
check("framed: lost exons in the strip and in the lane", (fsvg.match(/svv-exon svv-exon--lost/g) || []).length, 4);
check("framed: both collection windows on the ruler", (fsvg.match(/class="svv-fetch"/g) || []).length, 2);
check("framed: the schematic above is untouched", fsvg.indexOf(sv.renderSvg(del, null, { width: 900 }).replace(/^<svg[^>]*>/, "").replace(/<\/svg>$/, "")) > 0, true);
truthy("framed: the gene is whole in the strip only when it leaves the frame",
       fsvg.indexOf("FWD whole (8 kb)") > 0 && sv.frameTrack(del, Object.assign({}, span.sides[0], { s: 500, e: 9500, bp: [2000, 5000] })).strip === null);
const insBlob = { v: 1, id: "i", sides: [{ c: "chr1", s: 3500, e: 4500, bp: [500], o: [null], k: [1], fr: 1, w: [[0, 1000]] }], t: { n: 1, m: 1, r: [[0, 0, 1001, 48, 60, 1, 2, 0, [500, 320]]] }, n: null };
const isvg = sv.renderSvg(ins, insBlob, { width: 900 });
check("framed insertion: a label and the breakpoint line, no band", [isvg.indexOf(">+320 bp inserted</text>") > 0, /class="svv-band /.test(isvg)], [true, false]);
const invRow = sv.svModel(sv.rowSv(row("del", "INV", "INV", "chr1", 2500, "chr1", 5500, 1, 1, 3000), COLS), sv.genesFor(G, "del"));
check("framed inversion-type row: the stretch is named, never called inverted",
      [sv.frameTrack(invRow, span.sides[0]).band.label, /inverted/i.test(sv.renderSvg(invRow, span, { width: 900 }).split(">Reads across the event")[1])], ["between the breakpoints · 3 kb", false]);
check("framed duplication", sv.frameTrack(dup, span.sides[0]).band.label, "duplicated · 3 kb");
// Only a deletion's reads skip what lies between their parts
check("the line between a read's parts is plain in a deletion, dashed otherwise",
      [/svv-link--same/.test(fsvg), (sv.renderSvg(dup, span, { width: 900 }).match(/class="svv-link svv-link--same"/g) || []).length], [false, 2]);
check("legend words the line by kind", ["del", "dup"].map((k) => sv.legendItems(del, true, "evidence", k).filter((x) => x[0] === "svv-sw svv-link")[0][1]), ["one read, across what it skips", "parts of one read"]);
check("legend names the band", sv.legendItems(del, true, "evidence", "del").map((x) => x[1]).filter((t) => /delet/.test(t)), ["deleted", "exon inside the deletion"]);
check("legend without a frame is as before", sv.legendItems(tra, true, "evidence").length, sv.legendItems(tra, true, "evidence", null).length);
check("legend follows the colour mode", sv.legendItems(tra, true, "haplotype").map((x) => x[1]).filter((t) => /HP|untagged/.test(t)), ["HP1", "HP2", "untagged"]);

if (failed) { console.error(failed + " failed"); process.exit(1); }
console.log("test-sv-view.js: all passed");
