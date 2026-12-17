// node tests/js/test-sv-view.js
// The SV read views' pure half (assets/js/sv_view.js) and the PNG tool's CSS resolver.
// blob_del_r.b64 is blob_del.json as R compresses it (pileup_blob()); regenerate with
//   Rscript -e 'j = paste(readLines("tests/fixtures/sv_view/blob_del.json"), collapse = "\n");
//               writeLines(base64enc::base64encode(memCompress(charToRaw(j), type = "gzip")), "tests/fixtures/sv_view/blob_del_r.b64")'
"use strict";
var assert = require("assert"), fs = require("fs"), path = require("path"), zlib = require("zlib");
var root = path.join(__dirname, "..", "..");
var v = require(path.join(root, "assets", "js", "sv_view.js"));
var tool = require(path.join(root, "bin", "sv_view_png.js"));
var fx = function (n) { return path.join(root, "tests", "fixtures", "sv_view", n); };
var del = JSON.parse(fs.readFileSync(fx("blob_del.json"), "utf8"));
var tra = JSON.parse(fs.readFileSync(fx("blob_tra.json"), "utf8"));
var n = 0;
function test(name, fn) { fn(); n++; }
function count(s, re) { return (s.match(re) || []).length; }

test("R's compression is a zlib stream holding the same JSON", function () {
  var raw = Buffer.from(fs.readFileSync(fx("blob_del_r.b64"), "utf8").trim(), "base64");
  assert.strictEqual(raw[0], 0x78);
  assert.deepStrictEqual(JSON.parse(zlib.inflateSync(raw).toString("utf8")), del);
});

test("the reads cell: support over informative reads, n/a for a failed extraction, never 0", function () {
  var f = ["status", "t_sup", "t_ref", "n_sup", "n_ref", "blob"];
  assert.strictEqual(v.fmtCell(v.indexEntry([1, 62, 28, 0, 52, 1], f), true).text, "T 62/90 · N 0/52");
  assert.strictEqual(v.fmtCell(v.indexEntry([1, 3, 4, null, null, 1], f), false).text, "T 3/7");
  var na = v.fmtCell(v.indexEntry([0, null, null, null, null, 0], f), true);
  assert.strictEqual(na.text, "n/a");
  assert.strictEqual(na.sort, -1);
  assert.strictEqual(v.fmtCell(null, true).text, "");
  assert.ok(/not embedded/.test(v.fmtCell(v.indexEntry([1, 3, 4, 0, 2, 0], f), true).html));
});

test("panels: one for a linear view, two with a gap for a split view", function () {
  var a = v.layoutPanels(del, 1000), b = v.layoutPanels(tra, 1000);
  assert.strictEqual(a.panels.length, 1);
  assert.strictEqual(b.panels.length, 2);
  assert.ok(b.panels[1].x0 > b.panels[0].x1);
  assert.ok(Math.abs((b.panels[0].x1 - b.panels[0].x0) - (b.panels[1].x1 - b.panels[1].x0)) < 1e-9);
  // offsets map linearly; the base after the last is the panel's right edge
  assert.ok(Math.abs(a.x(0, 0) - a.panels[0].x0) < 1e-9);
  assert.ok(Math.abs(a.x(0, 5000) - a.panels[0].x1) < 1e-9);
});

test("a segment overlapping an earlier one of its read drops a lane; others share one", function () {
  var L = v.layoutPanels(tra, 1000);
  assert.strictEqual(v.readLanes(tra.t.r[2][3], L).n, 2);   // fold-back
  assert.strictEqual(v.readLanes(tra.t.r[0][3], L).n, 1);   // one segment per panel
  assert.strictEqual(v.readLanes(del.t.r[0][3], v.layoutPanels(del, 1000)).n, 1);
});

test("read order and groups: supporting first; the SV-evidence filter drops plain reads", function () {
  var all = v.orderReads(del.t, { groupBy: "evidence" });
  assert.deepStrictEqual(all.map(function (x) { return x.g; }), [0, 0, 1, 2]);
  assert.strictEqual(v.orderReads(del.t, { filter: "sv" }).length, 3);
  assert.deepStrictEqual(v.orderReads(del.t, { groupBy: "hp" }).map(function (x) { return x.g; }), [0, 1, 2, 2]);
});

test("the linear drawing: classes only, the call, coverage, arcs and one row per read", function () {
  var svg = v.renderSvg(del, { width: 1000, title: true }).svg;
  assert.ok(/^<svg /.test(svg) && /<\/svg>$/.test(svg));
  assert.ok(!/fill="#|stroke="#|style="/.test(svg), "no inline colours");
  assert.strictEqual(count(svg, /class="svv-row/g), 7);            // 4 tumour + 3 normal
  assert.strictEqual(count(svg, /class="svv-row svv-row--sup"/g), 2);
  assert.strictEqual(count(svg, /class="svv-cov"/g), 2);
  assert.ok(/svv-arc svv-l1 svv-arc--sup/.test(svg));               // the deletion's arc
  assert.ok(/svv-arc--ins/.test(svg) && /svv-arc--out/.test(svg));  // an insertion tick, a junction leaving the view
  assert.ok(/class="svv-del svv-del--sup"/.test(svg));              // the deletion inside a CIGAR
  assert.ok(/class="svv-ins"/.test(svg) && /class="svv-clip"/.test(svg));
  assert.ok(/DEL 1 kb/.test(svg) && /linear view/.test(svg));
  assert.ok(/2 reads supporting the call/.test(svg));
  assert.strictEqual(count(svg, /class="svv-bp"/g), 2);
  // the normal can be left out, and the filter empties nothing silently
  var t = v.renderSvg(del, { width: 1000, showNormal: false }).svg;
  assert.strictEqual(count(t, /class="svv-row/g), 4);
  assert.strictEqual(count(v.renderSvg(del, { filter: "sv" }).svg, /No read with SV evidence is listed/g), 1);
});

test("the split drawing: two panels, a dashed call across the gap, a cross-panel arc and connector", function () {
  var svg = v.renderSvg(tra, { width: 1000, title: true }).svg;
  assert.ok(/breakpoint split view/.test(svg));
  assert.strictEqual(count(svg, /class="svv-panel-bg"/g), 2);
  assert.ok(/svv-call svv-call--gap/.test(svg));
  assert.ok(/class="svv-arc svv-l6 svv-arc--sup"[^>]* d="M[\d.]+ [\d.]+C/.test(svg), "a cubic arc between panels");
  assert.ok(/svv-link svv-l6 svv-link--sup/.test(svg));
  assert.ok(/svv-flip/.test(svg), "the fold-back's second segment is on the other strand");
  assert.ok(/segment on the other strand/.test(svg));
});

test("a deletion wider than the panel is clipped to it on both sides", function () {
  var b = JSON.parse(JSON.stringify(del));
  b.t.r = [[0, 1, 0, [[0, 0, b.panels[0].e - b.panels[0].s, 24]], [], [[0, 0, -5000, 50000, 0]]]];
  b.t.a = []; b.n = null;
  var L = v.layoutPanels(b, 900).panels[0];
  var m = /class="svv-del" x1="([\d.]+)" x2="([\d.]+)"/.exec(v.renderSvg(b, { width: 900 }).svg);
  assert.ok(m);
  assert.ok(Math.abs(+m[1] - L.x0) < 0.11 && Math.abs(+m[2] - L.x1) < 0.11, m[1] + " " + m[2]);
});

test("an insertion call is one filled marker, even when the caller gave it an END", function () {
  var b = JSON.parse(JSON.stringify(del));
  b.call.t = "INS"; b.call.b = [b.call.a[0], b.call.a[1], null]; b.call.a[2] = null;
  var svg = v.renderSvg(b, { width: 900 }).svg;
  assert.strictEqual(count(svg, /class="svv-call svv-call--fill"/g), 1);
});

test("colour modes swap one class per segment, and the legend follows", function () {
  var s = v.renderSvg(del, { colourBy: "strand" }).svg, h = v.renderSvg(del, { colourBy: "hp" }).svg;
  assert.ok(/svv-seg svv-fwd/.test(s) && /svv-seg svv-rev/.test(s) && !/svv-seg svv-c\d/.test(s));
  assert.ok(/svv-seg svv-hp1/.test(h) && /svv-seg svv-hp2/.test(h) && /svv-seg svv-hp0/.test(h));
  assert.ok(/forward strand/.test(s) && /haplotype 1/.test(h));
  var used = { 0: true, 1: true };
  assert.deepStrictEqual(v.legendItems({ colourBy: "evidence" }, used, false).map(function (x) { return x[0]; }).slice(0, 2), ["svv-c0", "svv-c1"]);
});

test("gene models are drawn in the panel they overlap", function () {
  var genes = { source: "test", tx: { T1: ["GENE1", -1, 11000, 14000, 11500, 13500, [11000, 13000], [11800, 14000], "mane"] },
                by: { "sv_DEL1#0": ["T1"] } };
  var svg = v.renderSvg(del, { genes: genes }).svg;
  assert.ok(/GENE1 ←/.test(svg));
  assert.ok(count(svg, /class="svv-gene-exon"/g) >= 4);   // UTR and coding parts of two exons
  assert.ok(!/svv-gene-exon/.test(v.renderSvg(del, {}).svg));
});

test("helpers", function () {
  assert.strictEqual(v.fmtBp(38785), "38.8 kb");
  // fmt_bp() rounds as R's round() does (1250 -> 1.2 kb), so a row's read view and its table cell agree
  [[1050, "1 kb"], [1150, "1.1 kb"], [1250, "1.2 kb"], [1350, "1.4 kb"], [12350, "12.3 kb"],
   [38750, "38.8 kb"], [2050000, "2 Mb"], [2250000, "2.2 Mb"], [999, "999 bp"]].forEach(function (c) {
    assert.strictEqual(v.fmtBp(c[0]), c[1], String(c[0]));
  });
  assert.strictEqual(v.fmtInt(58590641), "58,590,641");
  assert.strictEqual(v.tickStep(5000, 5), 1000);
  assert.strictEqual(v.callLabel({ t: "BND", cls: "translocation", len: null }), "translocation");
  assert.ok(v.blobSupported(del) && !v.blobSupported({ v: 2, panels: [] }) && !v.blobSupported(null));
});

test("the PNG tool resolves every token of the stylesheet's flat .svv rules", function () {
  var css = tool.resolveCss(fs.readFileSync(path.join(root, "assets", "styles", "_sv_view.scss"), "utf8"));
  assert.ok(/\.svv-c1\{fill: ?#e5362b/.test(css));
  assert.ok(!/var\(/.test(css) && !/currentColor/.test(css), "no unresolved token");
  // every class the drawing uses for colour has a rule
  ["svv-seg", "svv-c0", "svv-c6", "svv-l3", "svv-cov", "svv-call", "svv-clip", "svv-ins", "svv-flip", "svv-bg", "svv-t"].forEach(function (c) {
    assert.ok(css.indexOf("." + c + "{") >= 0 || css.indexOf("." + c + " {") >= 0, c);
  });
  // dark-mode and print blocks are skipped whole
  assert.ok(!/#14181f/.test(css));
});

test("the view button's state (svViewState): enabled only for a row with an embedded view", function () {
  var mod = path.join(root, "assets", "js", "sv_view.js");
  global.window = {
    SV_COLS: { id: 0 },
    SV_VIEW_META: { fields: ["status", "t_sup", "t_ref", "n_sup", "n_ref", "blob"] },
    SV_VIEW_INDEX: { ok: [1, 5, 9, null, null, 1], failed: [0, null, null, null, null, 0], budget: [1, 5, 9, null, null, 0] }
  };
  try {
    delete require.cache[require.resolve(mod)];
    require(mod);
    var st = global.window.svViewState;
    assert.deepStrictEqual(st(["ok"]).ok, true);
    assert.strictEqual(st(["failed"]).ok, false);
    assert.ok(/could not be extracted/.test(st(["failed"]).why));
    assert.ok(/left out/.test(st(["budget"]).why));
    assert.ok(/No reads/.test(st(["missing"]).why));
    // no document under node: the DOM half (and so svViewOpenRow) is never set up
    assert.strictEqual(global.window.svViewOpenRow, undefined);
    delete global.window.SV_VIEW_INDEX;
    assert.strictEqual(st(["ok"]), null);
  } finally {
    delete global.window;
    delete require.cache[require.resolve(mod)];
  }
});

test("SV rows: a click or key on the row opens nothing, the view button (svViewOpenRow) toggles the view", function () {
  var mod = path.join(root, "assets", "js", "sv_view.js");
  var docH = {}, drawH = null, lookups = [];
  function row(id) {
    return { id: id, tabIndex: -1, classList: { toggle: function () {} },
             matches: function (sel) { return sel === "#sv-table tbody tr"; },
             closest: function (sel) { return sel === "#sv-table tbody" ? {} : null; } };
  }
  var rows = [row("a"), row("b")];
  var api = {
    table: function () { return { body: function () { return { rows: rows }; } }; },
    row: function (tr) { lookups.push(tr); return { data: function () { return [tr.id]; } }; },
    rows: function () { return { invalidate: function () {} }; },
    draw: function () {}
  };
  var tableNode = {};
  var $ = function (node) {
    return node === tableNode ? { DataTable: function () { return api; } }
                              : { on: function (ev, fn) { if (ev === "draw.dt") drawH = fn; } };
  };
  $.fn = { dataTable: { isDataTable: function (node) { return node === tableNode; } } };
  global.window = {
    SV_COLS: { id: 0 }, SV_VIEW_META: { fields: [] }, SV_VIEW_INDEX: {},
    jQuery: $, svTableElem: tableNode, addEventListener: function () {}
  };
  global.document = {
    readyState: "complete",
    getElementById: function () { return null; },
    addEventListener: function (ev, fn) { (docH[ev] = docH[ev] || []).push(fn); }
  };
  function cell(tr) {
    return { closest: function (sel) { return sel === "#sv-table tbody tr" ? tr : sel === "#sv-table tbody" ? {} : null; },
             matches: function () { return false; } };
  }
  try {
    delete require.cache[require.resolve(mod)];
    require(mod);
    drawH({ target: tableNode });
    // sv_view.js leaves the rows' focusability to the breakend circos (_sv.qmd)
    assert.deepStrictEqual(rows.map(function (tr) { return tr.tabIndex; }), [-1, -1]);
    // Every listener is run, so a row handler cannot hide behind a later one for the same event
    lookups = [];
    (docH.click || []).forEach(function (fn) {
      [rows[0], cell(rows[0])].forEach(function (t) { fn({ target: t, preventDefault: function () {} }); });
    });
    assert.deepStrictEqual(lookups, [], "a row click opened a view");
    (docH.keydown || []).forEach(function (fn) {
      ["Enter", " "].forEach(function (k) { fn({ key: k, target: rows[0], preventDefault: function () {} }); });
    });
    assert.deepStrictEqual(lookups, [], "Enter/Space on a row reached api.row()");
    assert.strictEqual(typeof window.svViewOpenRow, "function");
    lookups = [];
    window.svViewOpenRow(rows[1]);
    assert.ok(lookups.indexOf(rows[1]) >= 0);
  } finally {
    delete global.window;
    delete global.document;
    delete require.cache[require.resolve(mod)];
  }
});

console.log("test-sv-view.js: " + n + " tests passed");
