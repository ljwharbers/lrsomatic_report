// node tests/js/test-genome-zoom.js
// The genome circos zoom's pure half (assets/js/genome_zoom.js) and its PNG tool's CSS.
// blob.json / blob_r.b64 are R output (pinned by test-genome-zoom.R); regenerate: Rscript tests/fixtures/genome_zoom/make_fixture.R
"use strict";
var assert = require("assert"), fs = require("fs"), path = require("path"), zlib = require("zlib");
var root = path.join(__dirname, "..", "..");
var z = require(path.join(root, "assets", "js", "genome_zoom.js"));
var tool = require(path.join(root, "bin", "genome_zoom_png.js"));
var fx = function (n) { return path.join(root, "tests", "fixtures", "genome_zoom", n); };
var blob = JSON.parse(fs.readFileSync(fx("blob.json"), "utf8"));
var chr1 = blob.chroms[0], chr3 = blob.chroms[2];
var n = 0;
function test(name, fn) { fn(); n++; }
function count(s, re) { return (s.match(re) || []).length; }
function draw(chr, view, extra) {
  var o = { width: 1000, tracks: blob.tracks, cn: blob.cn, chroms: ["chr1", "chr2", "chr3"] };
  Object.keys(extra || {}).forEach(function (k) { o[k] = extra[k]; });
  return z.renderSvg(chr, view, o);
}
function near(a, b, tol) { assert.ok(Math.abs(a - b) <= (tol || 1e-6), a + " vs " + b); }

test("R's compression is a zlib stream holding the same JSON", function () {
  var raw = Buffer.from(fs.readFileSync(fx("blob_r.b64"), "utf8").trim(), "base64");
  assert.strictEqual(raw[0], 0x78);
  assert.strictEqual(zlib.inflateSync(raw).toString("utf8"), fs.readFileSync(fx("blob.json"), "utf8"));
  assert.deepStrictEqual(JSON.parse(zlib.inflateSync(raw).toString("utf8")), blob);
  assert.deepStrictEqual(tool.inflate(fs.readFileSync(fx("blob_r.b64"), "utf8")), blob);
  assert.ok(z.blobSupported(blob) && !z.blobSupported({ v: 2, chroms: [] }) && !z.blobSupported(null));
});

test("a whole chromosome: classes only, every track, one element per call", function () {
  var r = draw(chr1, z.wholeChrom("chr1", chr1.len)), svg = r.svg;
  assert.ok(/^<svg /.test(svg) && /<\/svg>$/.test(svg));
  assert.ok(!/fill="#|stroke="#|style="/.test(svg), "no inline colours");
  assert.strictEqual(count(svg, /class="gz-band gz-band--/g), 5);
  assert.strictEqual(count(svg, /class="gz-band gz-band--acen"/g), 1);
  assert.strictEqual(count(svg, /class="gz-dens"/g), 1);
  assert.strictEqual(count(svg, /class="gz-sv /g), 5);
  assert.strictEqual(count(svg, /class="gz-sv gz-sv--tick gz-sv--ins"/g), 1);
  assert.strictEqual(count(svg, /class="gz-sv gz-sv--del"/g), 2);
  // Two same-chromosome pairs as arcs, one stub that jumps, one to an unplotted contig that cannot
  assert.strictEqual(count(svg, /<path class="gz-arc" d="M[\d.]+ [\d.]+Q/g), 2);
  assert.strictEqual(count(svg, /class="gz-stub gz-jump" role="button" tabindex="0" data-jump="chr2:250000"/g), 1);
  assert.strictEqual(count(svg, /class="gz-stub gz-stub--nojump"/g), 1);
  // A group, not an img (whose children are presentational): the jumps keep their own names
  assert.ok(/^<svg [^>]*role="group" aria-label="chr1:1–2,000,000"/.test(svg) && !/role="img"/.test(svg));
  assert.ok(/data-jump="chr2:250000" aria-label="Go to chr2:250,000, the partner of the breakend at chr1:500,000"/.test(svg));
  assert.ok(!/data-jump="chr9/.test(svg));
  assert.strictEqual(r.jumps, 1);
  // Nothing ticked: every listed gene; DRV is on no list and not emphasised, so it is not drawn
  ["GENEA", "GENEB", "MYC", "LONGNAMEGENE"].forEach(function (g) { assert.ok(svg.indexOf(">" + g + "</text>") >= 0, g); });
  assert.ok(svg.indexOf("DRV") < 0);
  // Copy number 14 and 15 over the ceiling: drawn at it, one marker for the segment
  assert.strictEqual(count(svg, /class="gz-cn-over"/g), 1);
  assert.ok(/total 15/.test(svg));
  assert.ok(/>10<\/text>/.test(svg));
  assert.strictEqual(r.plot.start, 0);
  assert.strictEqual(r.plot.end, chr1.len);
  assert.ok(r.plot.bottom > r.plot.top);
});

test("ticked lists, custom genes and key-finding emphasis pick the genes", function () {
  var sarc = draw(chr1, z.wholeChrom("chr1", chr1.len), { filter: { lists: [1] } }).svg;
  assert.ok(sarc.indexOf(">GENEB<") >= 0 && sarc.indexOf(">MYC<") >= 0 && sarc.indexOf(">GENEA<") < 0);
  var none = draw(chr1, z.wholeChrom("chr1", chr1.len), { filter: { lists: [] } }).svg;
  assert.ok(/No gene of the shown lists in view/.test(none));
  var cust = draw(chr1, z.wholeChrom("chr1", chr1.len), { filter: { lists: [], custom: ["genea"] } }).svg;
  assert.ok(cust.indexOf(">GENEA<") >= 0 && cust.indexOf(">MYC<") < 0);
  var emph = draw(chr1, z.wholeChrom("chr1", chr1.len), { filter: { lists: [], emph: { DRV: 1, MYC: 2 } } }).svg;
  assert.ok(/class="gz-gene gz-gene--emph gz-gene--t1"><title>DRV/.test(emph));
  assert.ok(/class="gz-gene gz-gene--emph"><title>MYC/.test(emph));
  // the emphasis swatch only when something is emphasised
  assert.ok(/priority 1–2 key-finding gene/.test(emph) && !/priority 1–2 key-finding gene/.test(sarc));
  // a typed gene on no embedded list cannot be drawn, and the notes name it
  var lost = draw(chr1, z.wholeChrom("chr1", chr1.len), { filter: { lists: [], custom: ["nosuch"] } }).svg;
  assert.ok(lost.indexOf(">NOSUCH<") < 0 && /No gene of the shown lists in view/.test(lost));
  assert.deepStrictEqual(z.unplacedGenes(blob.chroms, ["genea", "nosuch", "NOSUCH", ""]), ["nosuch"]);
  var un = z.viewNotes(chr1, z.wholeChrom("chr1", chr1.len), { tracks: blob.tracks, cn: blob.cn, unplaced: ["nosuch"] }).join(" ");
  assert.ok(/Not drawn: nosuch \(typed under Custom…; no embedded gene list gives its position\)/.test(un));
  assert.ok(!/Not drawn/.test(z.viewNotes(chr1, z.wholeChrom("chr1", chr1.len), { tracks: blob.tracks, cn: blob.cn }).join(" ")));
  var g = z.visibleGenes(chr1, { start: 0, end: 300000 }, { lists: null });
  assert.deepStrictEqual(g.map(function (x) { return x.gene; }), ["GENEA", "GENEB"]);
});

test("a zoomed view clips at its edges: an arc leaving the view, a pair spanning it, bars cut", function () {
  var r = draw(chr1, { chrom: "chr1", start: 150000, end: 700000 }), svg = r.svg, P = r.plot;
  // 300000 <-> 900000: one end in view, an arc off the right edge that jumps to the other end
  assert.ok(/class="gz-jump gz-arc-out" role="button" tabindex="0" data-jump="chr1:900000" aria-label="Go to chr1:900,000, the other end of this breakend pair"/.test(svg));
  // 100000 <-> 1800000: both ends outside, either side, a dashed line across
  assert.strictEqual(count(svg, /gz-arc gz-arc--span/g), 1);
  // the chr2 stub at 500000 stays, the chr9 one at 1200000 is out of view
  assert.ok(/data-jump="chr2:250000"/.test(svg) && !/gz-stub--nojump/.test(svg));
  // every SV bar inside the plot; the DUP starting at the right edge keeps a visible width
  var re = /class="gz-sv gz-sv--(\w+)" x="([\d.]+)" y="[\d.]+" width="([\d.]+)"/g, m, types = [];
  while ((m = re.exec(svg))) {
    types.push(m[1]);
    assert.ok(+m[2] >= P.x0 - 0.8 && +m[2] + +m[3] <= P.x1 + 0.8, m[0]);
    assert.ok(+m[3] >= 1.4, m[0]);
  }
  assert.deepStrictEqual(types.sort(), ["del", "dup"]);
  // the copy-number axis follows the segments in view: no 14 in view, so 0-4 and no marker
  assert.ok(!/gz-cn-over/.test(svg) && />4<\/text>/.test(svg) && !/>10<\/text>/.test(svg));
  // density bins clipped to the plot
  var xs = (/class="gz-dens" d="([^"]+)"/.exec(svg)[1].match(/[MLH][\d.]+/g) || []).map(function (t) { return Number(t.slice(1)); });
  assert.ok(xs.length > 4 && xs.every(function (v) { return v >= P.x0 - 0.05 && v <= P.x1 + 0.05; }), xs.join(","));
  assert.ok(/coarse at this zoom/.test(z.viewNotes(chr1, { start: 150000, end: 700000 }, { tracks: blob.tracks, cn: blob.cn }).join(" ")));
  // a jump target is marked
  assert.strictEqual(count(draw(chr1, { chrom: "chr1", start: 0, end: 1e6, mark: 500000 }).svg, /class="gz-mark"/g), 1);
});

test("an empty chromosome says so per track; a missing track is left out", function () {
  var svg = draw(chr3, z.wholeChrom("chr3", chr3.len)).svg;
  ["No gene of the shown lists in view", "No SNVs in view", "No SV calls on chr3", "No copy-number segment in view"].forEach(function (s) {
    assert.ok(svg.indexOf(s) >= 0, s);
  });
  assert.ok(!/gz-sv |gz-arc|gz-stub|gz-dens"/.test(svg.replace(/class="gz-sw gz-[^"]*"/g, "")));
  var bare = draw(chr1, z.wholeChrom("chr1", chr1.len), { tracks: { snv: false, sv: false, cn: false, genes: false } }).svg;
  assert.ok(!/gz-dens|gz-sv|gz-arc|gz-stub|gz-cn|gz-gene/.test(bare));
  assert.strictEqual(count(bare, /class="gz-band /g), 5);
  var notes = z.viewNotes(chr1, z.wholeChrom("chr1", chr1.len), { tracks: { snv: false, sv: false, cn: false, genes: false } }).join(" ");
  assert.ok(/no density track/.test(notes) && /no SV tracks/.test(notes) && /no copy-number track/.test(notes));
  var capped = z.viewNotes(chr1, z.wholeChrom("chr1", chr1.len), { tracks: blob.tracks, cn: { source: "ascat", capped: true } }).join(" ");
  assert.ok(/capped at 4/.test(capped));
  var cs = draw(chr1, z.wholeChrom("chr1", chr1.len), { cn: { source: "ascat", capped: true } }).svg;
  assert.ok(/>4\+<\/text>/.test(cs) && !/gz-cn-over/.test(cs));
  // The Wakhan rank comes from the index (window.GENOME_ZOOM.cn), not the blob; an older report has none
  var wk = function (cn) { return z.viewNotes(chr1, z.wholeChrom("chr1", chr1.len), { tracks: blob.tracks, cn: cn }).join(" "); };
  var ranked = z.zoomCn({ source: "wakhan", capped: false }, { source: "wakhan", capped: false, rank: 2 });
  assert.deepStrictEqual(ranked, { source: "wakhan", capped: false, rank: 2 });
  assert.ok(/Copy number: Wakhan rank-2 haplotype-resolved segments/.test(wk(ranked)));
  var older = wk(z.zoomCn({ source: "wakhan", capped: false }, { source: "wakhan", capped: false }));
  assert.ok(/Copy number: Wakhan haplotype-resolved segments/.test(older) && !/rank/.test(older));
  assert.strictEqual(z.zoomCn(null, { source: "wakhan", rank: 1 }), null);
  assert.deepStrictEqual(z.zoomCn({ source: "ascat", capped: true }, undefined), { source: "ascat", capped: true });
});

// A ring like R/circos.R's: chr1 from 12 o'clock clockwise, the last sector next to the gap, degrees unwrapped
var geom = { width: 576, height: 576, cx: 288, cy: 288, r_outer: 250, r_inner: 120 };
var sectors = [["chr1", 450, 424.3246, 0, 248956422], ["chr2", 422.8246, 397.8466, 0, 242193529],
               ["chrX", 120.4948, 104.402, 0, 156040895], ["chrY", 102.902, 97, 0, 57227415]];
function at(deg, r) { var t = deg * Math.PI / 180; return [geom.cx + r * Math.cos(t), geom.cy - r * Math.sin(t)]; }

test("sectorAt: the band, the sector, the position; gaps and the centre are nothing", function () {
  var p = at(90 - 0.01, 200), h = z.sectorAt(geom, sectors, p[0], p[1]);
  assert.strictEqual(h.chrom, "chr1");
  assert.ok(h.pos > 0 && h.pos < 2e5, String(h.pos));
  near(h.theta, 449.99, 1e-6);
  var q = at((422.8246 + 397.8466) / 2, 130), h2 = z.sectorAt(geom, sectors, q[0], q[1]);
  assert.strictEqual(h2.chrom, "chr2");
  near(h2.pos, 242193529 / 2, 1);
  var y = at(98, 249), hy = z.sectorAt(geom, sectors, y[0], y[1]);
  assert.strictEqual(hy.chrom, "chrY");
  assert.strictEqual(z.sectorAt(geom, sectors, at(423.5, 200)[0], at(423.5, 200)[1]), null);   // gap chr1 | chr2
  assert.strictEqual(z.sectorAt(geom, sectors, at(93, 200)[0], at(93, 200)[1]), null);         // the wide gap
  assert.strictEqual(z.sectorAt(geom, sectors, at(430, 100)[0], at(430, 100)[1]), null);       // inside the band
  assert.strictEqual(z.sectorAt(geom, sectors, at(430, 260)[0], at(430, 260)[1]), null);       // outside it
});

test("ringPoint, what the ring's pointer handlers call: band, gaps, edges, and a drag locked to its sector", function () {
  var mid = at((422.8246 + 397.8466) / 2, 185), h = z.ringPoint(geom, sectors, mid[0], mid[1]);
  assert.deepStrictEqual(Object.keys(h).sort(), ["chrom", "index", "pos"]);
  assert.strictEqual(h.index, 1);
  near(h.pos, 242193529 / 2, 1);
  // the wide gap, an angle no sector holds, the gap between two sectors, inside and outside the band: nothing
  [[96, 200], [300, 200], [423.5, 200], [430, 119.5], [430, 250.5]].forEach(function (a) {
    var p = at(a[0], a[1]);
    assert.strictEqual(z.ringPoint(geom, sectors, p[0], p[1]), null, a.join(","));
  });
  assert.strictEqual(z.ringPoint(geom, sectors, geom.cx, geom.cy), null);
  // on the band's edges, and at a sector's own ends
  assert.strictEqual(z.ringPoint(geom, sectors, at(430, 120)[0], at(430, 120)[1]).chrom, "chr1");
  assert.strictEqual(z.ringPoint(geom, sectors, at(430, 250)[0], at(430, 250)[1]).chrom, "chr1");
  var s0 = at(450, 200), e0 = at(424.3246, 200);
  near(z.ringPoint(geom, sectors, s0[0], s0[1]).pos, 0, 1);
  near(z.ringPoint(geom, sectors, e0[0], e0[1]).pos, 248956422, 1);
  near(z.ringPoint(geom, sectors, at(97, 200)[0], at(97, 200)[1]).pos, 57227415, 1);   // chrY's end, at the gap
  // locked to a sector: any radius, the centre included, and past its ends clamps to the nearer end
  near(z.ringPoint(geom, sectors, at(437.16, 20)[0], at(437.16, 20)[1], 0).pos, 248956422 / 2, 2e5);
  assert.strictEqual(z.ringPoint(geom, sectors, at(451, 400)[0], at(451, 400)[1], 0).pos, 0);
  near(z.ringPoint(geom, sectors, at(423.5, 200)[0], at(423.5, 200)[1], 0).pos, 248956422, 1e-3);
  near(z.ringPoint(geom, sectors, at(423.5, 200)[0], at(423.5, 200)[1], 1).pos, 0, 1e-3);
  assert.strictEqual(z.ringPoint(geom, sectors, 0, 0, 9), null);
  assert.strictEqual(z.ringPoint(geom, sectors, at(98, 200)[0], at(98, 200)[1], 3).chrom, "chrY");
});

test("thetaToPos and posToTheta are inverse and linear, in any wrap; outside clamps to the near end", function () {
  [0, 1, 1234567, 124478211, 248956422].forEach(function (pos) {
    var th = z.posToTheta(sectors[0], pos);
    near(z.thetaToPos(sectors[0], th), pos, 1e-3);
    near(z.thetaToPos(sectors[0], th - 360), pos, 1e-3);
  });
  near(z.posToTheta(sectors[0], 248956422 / 2), (450 + 424.3246) / 2, 1e-9);
  assert.strictEqual(z.thetaToPos(sectors[0], 60), null);
  assert.strictEqual(z.thetaToPos(sectors[0], 91, true), 0);                 // just before chr1's start
  near(z.thetaToPos(sectors[0], 424, true), 248956422, 1e-3);                // just past its end
  var path = z.annularPath(geom, 450, 424.3246, 120, 250);
  assert.ok(/^M[\d. ]+A250 250 0 0 1 [\d. ]+L[\d. ]+A120 120 0 0 0 [\d. ]+Z$/.test(path), path);
  assert.ok(/ 0 1 1 /.test(z.annularPath(geom, 450, 200, 120, 250)));        // a sweep over 180 degrees
});

test("brushToRange: either direction, clamped to the chromosome, never narrower than the minimum", function () {
  assert.deepStrictEqual(z.brushToRange(1e6, 700000, 200000, 10000), { start: 200000, end: 700000 });
  assert.deepStrictEqual(z.brushToRange(1e6, 200000, 700000, 10000), { start: 200000, end: 700000 });
  assert.deepStrictEqual(z.brushToRange(1e6, -5000, 2e6, 10000), { start: 0, end: 1e6 });
  assert.deepStrictEqual(z.brushToRange(1e6, 500000, 500100, 10000), { start: 495050, end: 505050 });
  assert.deepStrictEqual(z.brushToRange(1e6, 999990, 1e6, 10000), { start: 990000, end: 1000000 });
  assert.deepStrictEqual(z.brushToRange(1e6, 3, 1, 10000), { start: 0, end: 10000 });
  assert.deepStrictEqual(z.brushToRange(5000, 100, 200, 10000), { start: 0, end: 5000 });
  assert.strictEqual(z.MIN_SPAN, 10000);
});

test("zoomOut doubles around the centre and stays on the chromosome", function () {
  assert.deepStrictEqual(z.zoomOut({ chrom: "c", start: 400000, end: 600000 }, 1e6), { chrom: "c", start: 300000, end: 700000 });
  assert.deepStrictEqual(z.zoomOut({ chrom: "c", start: 0, end: 300000 }, 1e6), { chrom: "c", start: 0, end: 600000 });
  assert.deepStrictEqual(z.zoomOut({ chrom: "c", start: 900000, end: 1e6 }, 1e6), { chrom: "c", start: 800000, end: 1e6 });
  assert.deepStrictEqual(z.zoomOut({ chrom: "c", start: 0, end: 1e6 }, 1e6), { chrom: "c", start: 0, end: 1e6 });
  assert.deepStrictEqual(z.zoomOut({ chrom: "c", start: 200000, end: 900000 }, 1e6), { chrom: "c", start: 0, end: 1e6 });
  assert.deepStrictEqual(z.fitRange(1e6, 990000, 100000), { start: 900000, end: 1000000 });
});

test("zoomIn halves around the centre, never below the minimum span, clamped to the chromosome", function () {
  assert.deepStrictEqual(z.zoomIn({ chrom: "c", start: 300000, end: 700000 }, 1e6), { chrom: "c", start: 400000, end: 600000 });
  assert.deepStrictEqual(z.zoomIn({ chrom: "c", start: 0, end: 1e6 }, 1e6), { chrom: "c", start: 250000, end: 750000 });
  // the centre is kept until the minimum span
  assert.deepStrictEqual(z.zoomIn({ chrom: "c", start: 490000, end: 506000 }, 1e6), { chrom: "c", start: 493000, end: 503000 });
  assert.deepStrictEqual(z.zoomIn({ chrom: "c", start: 495000, end: 505000 }, 1e6), { chrom: "c", start: 495000, end: 505000 });
  // a view near an end stays on the chromosome
  assert.deepStrictEqual(z.zoomIn({ chrom: "c", start: 994000, end: 1e6 }, 1e6), { chrom: "c", start: 990000, end: 1e6 });
  assert.deepStrictEqual(z.zoomIn({ chrom: "c", start: 0, end: 12000 }, 1e6), { chrom: "c", start: 1000, end: 11000 });
  // a chromosome shorter than the minimum is shown whole
  assert.deepStrictEqual(z.zoomIn({ chrom: "c", start: 0, end: 5000 }, 5000), { chrom: "c", start: 0, end: 5000 });
  // zoom in then out comes back
  var v = { chrom: "c", start: 200000, end: 600000 };
  assert.deepStrictEqual(z.zoomOut(z.zoomIn(v, 1e6), 1e6), v);
  assert.strictEqual(z.DRAG_PX, 4);
});

test("gene labels: emphasised first, a lane each where they collide, none past the last lane", function () {
  var items = [{ gene: "AAAA", cx: 100 }, { gene: "BBBB", cx: 102 }, { gene: "CCCC", cx: 104, emph: true, tier: 1 },
               { gene: "DDDD", cx: 106 }, { gene: "FAR", cx: 400 }];
  z.placeGeneLabels(items, 0, 500, 3, 10);
  var lane = {};
  items.forEach(function (it) { lane[it.gene] = it.lane; });
  assert.strictEqual(lane.CCCC, 0);
  assert.strictEqual(lane.FAR, 0);
  assert.deepStrictEqual([lane.AAAA, lane.BBBB, lane.DDDD].sort(), [-1, 1, 2]);
  // labels stay inside the plot
  var edge = z.placeGeneLabels([{ gene: "EDGEGENE", cx: 498 }], 0, 500, 3, 10)[0];
  assert.ok(edge.lx + edge.w <= 500 + 1e-9);
});

test("the PNG tool resolves every token the drawing uses, from the repo's stylesheets", function () {
  var css = tool.repoCss();
  assert.ok(!/var\(/.test(css) && !/currentColor/.test(css), "no unresolved token");
  // --circos-* come from report.scss: the SV, CN and BND colours are the ring's
  assert.ok(/\.gz-sv--del\{fill: ?#020272/.test(css), "DEL is the ring's navy");
  assert.ok(/\.gz-sv--dup\{fill: ?#e41a1c/.test(css));
  assert.ok(/\.gz-cn--total\{fill: ?#1b1e22/.test(css), "the light total, not the dark-mode override");
  assert.ok(/\.gz-arc\{[^}]*#8a5fa3/.test(css));
  assert.ok(!/#1d2025/.test(css), "dark-mode blocks are skipped");
  // every class in a full drawing has a rule, except the structural groups
  var svg = draw(chr1, { chrom: "chr1", start: 150000, end: 700000 }, { filter: { lists: null, emph: { GENEA: 1 } } }).svg +
            draw(chr1, z.wholeChrom("chr1", chr1.len)).svg;
  var used = {};
  (svg.match(/class="[^"]+"/g) || []).forEach(function (c) { c.slice(7, -1).split(/\s+/).forEach(function (k) { used[k] = true; }); });
  var structural = ["gz-gene", "gz-cnseg", "gz-stub", "gz-arc-out", "gz-sv--tick"];
  Object.keys(used).forEach(function (k) {
    if (structural.indexOf(k) >= 0) return;
    assert.ok(new RegExp("\\." + k + "(\\{|\\s|,|\\.)").test(css), "no rule for ." + k);
  });
  // An SCSS-interpolated custom property has no value here: dropped, so a var() fallback wins over it
  var svvTool = require(path.join(root, "bin", "sv_view_png.js"));
  var scss = ":root { --a: #{$x}; --b: red; --c: 1px #{$y} solid; }\n.gz-t { fill: var(--a, blue); stroke: var(--b); }\n" +
             ".gz-u { fill: var(--c, green); }\n.gz-#{$k} { fill: red; }";
  assert.strictEqual(svvTool.resolveCss(scss, /\.gz/), ".gz-t{fill: blue; stroke: red;}\n.gz-u{fill: green;}");
  assert.deepStrictEqual(svvTool.topRules(":root { --a: #{$x}; --b: 1; }").map(function (r) { return r[1].trim(); }), ["--b: 1;"]);
});

test("helpers", function () {
  assert.strictEqual(z.tickLabel(120000000, 2e7), "120");
  assert.strictEqual(z.tickLabel(120200000, 2e5), "120.2");
  assert.strictEqual(z.tickLabel(120020000, 2e4), "120.02");
  assert.strictEqual(z.cnTop([[0, 1, 2, 1, 3]], false), 4);
  assert.strictEqual(z.cnTop([[0, 1, 6.2, 1, 7.2]], false), 8);
  assert.strictEqual(z.cnTop([[0, 1, 40, 1, 41]], false), z.CN_CEIL);
  assert.strictEqual(z.cnTop([[0, 1, 40, 1, 41]], true), 4);
  assert.strictEqual(z.fmtBp(38785), "38.8 kb");
  // fmt_bp() rounds as R's round() does (1250 -> 1.2 kb), so a row's read view and its table cell agree
  [[1050, "1 kb"], [1150, "1.1 kb"], [1250, "1.2 kb"], [1350, "1.4 kb"], [12350, "12.3 kb"],
   [38750, "38.8 kb"], [2050000, "2 Mb"], [2250000, "2.2 Mb"], [999, "999 bp"]].forEach(function (c) {
    assert.strictEqual(z.fmtBp(c[0]), c[1], String(c[0]));
  });
  assert.strictEqual(z.viewTitle("chr8", 0, 1000, 1000), "chr8:1–1,000 (1 kb, whole chromosome)");
  assert.strictEqual(z.viewTitle("chr8", 29251865, 87755599, 146259331), "chr8:29,251,866–87,755,599 (58.5 Mb)");
});

console.log("test-genome-zoom.js: " + n + " tests passed");
