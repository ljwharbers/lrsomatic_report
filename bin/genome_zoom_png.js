#!/usr/bin/env node
// The genome circos zoom as a PNG, from a rendered report: the embedded blob is inflated and drawn by
// the shipped assets/js/genome_zoom.js (the same renderSvg() the browser runs), styled with the
// report's own CSS, and rasterised by rsvg-convert. For figures, and for looking at the zoom where
// there is no browser.
//
//   node bin/genome_zoom_png.js report.html --list
//   node bin/genome_zoom_png.js report.html --region chr8[:120000000-135000000] --out dir
//                                           [--lists lymphoid,sarcoma] [--width 1200] [--svg]
//   node bin/genome_zoom_png.js --blob blob.json --region chr8 --out dir    (CSS from the repo)
// --lists ticks those gene lists (default: none ticked, so every embedded list's genes are drawn and
// none is emphasised), as the chips in the report would.
"use strict";
var fs = require("fs"), path = require("path"), zlib = require("zlib"), vm = require("vm");
var cp = require("child_process");
var root = path.join(__dirname, "..");
var zoom = require(path.join(root, "assets", "js", "genome_zoom.js"));
var svgCss = require(path.join(__dirname, "sv_view_png.js"));
var SELECT = /\.gz\b/;

function args(argv) {
  var a = { _: [] };
  for (var i = 0; i < argv.length; i++) {
    if (argv[i].slice(0, 2) !== "--") { a._.push(argv[i]); continue; }
    var k = argv[i].slice(2), flag = ["list", "svg"].indexOf(k) >= 0;
    a[k] = flag ? true : argv[++i];
  }
  return a;
}

// report.scss holds the --circos-* tokens the partial refers to, so both are read
function repoCss() {
  var st = path.join(root, "assets", "styles");
  return svgCss.resolveCss(fs.readFileSync(path.join(st, "report.scss"), "utf8") + "\n" +
                           fs.readFileSync(path.join(st, "_genome_zoom.scss"), "utf8"), SELECT);
}

function inflate(b64) { return JSON.parse(zlib.inflateSync(Buffer.from(String(b64).trim(), "base64")).toString("utf8")); }

function loadReport(file) {
  var html = fs.readFileSync(file, "utf8");
  var m = /<script type="application\/octet-stream" id="genome-zoom-data">([\s\S]*?)<\/script>/.exec(html);
  if (!m) throw new Error("no genome zoom is embedded in " + file);
  var sandbox = { window: {} }, d = /<script>(window\.CIRCOS_DRIVERS[\s\S]*?)<\/script>/.exec(html);
  if (d) vm.runInNewContext(d[1], sandbox);
  var css = svgCss.resolveCss(svgCss.reportCss(html), SELECT);
  return { blob: inflate(m[1]), drivers: sandbox.window.CIRCOS_DRIVERS || null,
           css: /\.gz-dens/.test(css) ? css : repoCss() };
}

function parseRegion(spec, blob) {
  var m = /^([^:]+)(?::([\d,]+)-([\d,]+))?$/.exec(String(spec || "").trim());
  if (!m) throw new Error("region must be chrN or chrN:start-end, not " + spec);
  var chr = null;
  blob.chroms.forEach(function (c) { if (c.c === m[1]) chr = c; });
  if (!chr) throw new Error(m[1] + " is not in the zoom data");
  if (!m[2]) return { chr: chr, view: zoom.wholeChrom(chr.c, chr.len) };
  var r = zoom.brushToRange(chr.len, Number(m[2].replace(/,/g, "")), Number(m[3].replace(/,/g, "")), zoom.MIN_SPAN);
  return { chr: chr, view: { chrom: chr.c, start: r.start, end: r.end } };
}

// Emphasis as the browser computes it: the circos driver rows matching the ticked lists
function emphasis(drivers, lists) {
  var out = {};
  if (!drivers || !lists.length) return out;
  var kf = require(path.join(root, "assets", "js", "key_findings.js"));
  var cd = require(path.join(root, "assets", "js", "circos_drivers.js"));
  cd.circosDriverLabels(drivers.rows, drivers.anchors, { panels: lists, customGenes: [], all: false }, kf.kfRowMatches, false)
    .forEach(function (g) { out[String(g.gene).toUpperCase()] = g.tier; });
  return out;
}

function main() {
  var a = args(process.argv.slice(2)), rep;
  if (a.blob) rep = { blob: JSON.parse(fs.readFileSync(a.blob, "utf8")), drivers: null, css: repoCss() };
  else if (a._[0]) rep = loadReport(a._[0]);
  else { console.error("usage: genome_zoom_png.js report.html --list | --region chrN[:a-b] --out dir"); process.exit(1); }
  if (!zoom.blobSupported(rep.blob)) throw new Error("unsupported zoom blob (v " + rep.blob.v + ")");
  if (a.list) {
    console.log(["chrom", "length", "snv", "sv", "junctions", "cn", "genes"].join("\t"));
    rep.blob.chroms.forEach(function (c) {
      var n = (c.d || []).reduce(function (s, v) { return s + v; }, 0);
      console.log([c.c, c.len, n, (c.sv || []).length, (c.j || []).length, (c.cn || []).length, (c.g || []).length].join("\t"));
    });
    return;
  }
  var reg = parseRegion(a.region, rep.blob);
  var lists = a.lists ? a.lists.split(",").filter(Boolean) : [];
  var filter = { lists: lists.length ? lists.map(function (l) { return rep.blob.lists.indexOf(l); }).filter(function (i) { return i >= 0; }) : null,
                 custom: [], emph: emphasis(rep.drivers, lists) };
  var res = zoom.renderSvg(reg.chr, reg.view, { width: Number(a.width) || 1200, title: true, css: rep.css,
                                                tracks: rep.blob.tracks, cn: rep.blob.cn, filter: filter,
                                                chroms: rep.blob.chroms.map(function (c) { return c.c; }) });
  var out = a.out || ".", name = String(a.region).replace(/[^\w.-]+/g, "_");
  fs.mkdirSync(out, { recursive: true });
  var svg = path.join(out, name + ".svg"), png = path.join(out, name + ".png");
  fs.writeFileSync(svg, res.svg);
  cp.execFileSync("rsvg-convert", ["-z", "2", "-b", "white", svg, "-o", png]);
  if (!a.svg) fs.unlinkSync(svg);
  console.log(png);
}

if (require.main === module) main();
module.exports = { repoCss: repoCss, parseRegion: parseRegion, inflate: inflate };
