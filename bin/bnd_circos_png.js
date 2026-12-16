#!/usr/bin/env node
// The breakend circos of a rendered report as a PNG: window.BND_DATA is drawn by the shipped
// assets/js/bnd_circos.js (the same render() the browser runs, over a minimal DOM), styled with the
// report's own CSS, and rasterised by rsvg-convert. For figures, and for looking at the plot where
// there is no browser. Prints the label placement measured from the drawn connectors.
//
//   node bin/bnd_circos_png.js report.html --out dir [--width 1400] [--genes all|none] [--svg]
//                                          [--js path/to/bnd_circos.js]
//
// --genes all (default) labels every gene the report ships, the most a reader can tick; none
// draws the arcs only. --js draws with another copy of the script, e.g. an older commit's.
"use strict";
var fs = require("fs"), path = require("path"), vm = require("vm"), cp = require("child_process");
var tool = require(path.join(__dirname, "sv_view_png.js"));

function args(argv) {
  var a = { _: [] };
  for (var i = 0; i < argv.length; i++) {
    if (argv[i].slice(0, 2) !== "--") { a._.push(argv[i]); continue; }
    var k = argv[i].slice(2);
    a[k] = k === "svg" ? true : argv[++i];
  }
  return a;
}

function reportCss(html) {
  var out = [], re = /data:text\/css,([^"']*)/g, m;
  while ((m = re.exec(html))) { try { out.push(decodeURIComponent(m[1])); } catch (e) { /* not ours */ } }
  return out.join("\n");
}

// The .bnd-* plot rules, without the .bnd-circos container prefix, every var() resolved against the light theme
function bndCss(css) {
  var rules = tool.topRules(css), vars = {};
  rules.forEach(function (r) {
    r[1].split(";").forEach(function (d) {
      var m = /^\s*(--[\w-]+)\s*:\s*([^;]+?)\s*$/.exec(d);
      if (m && !(m[1] in vars)) vars[m[1]] = m[2].trim();
    });
  });
  var sub = function (s) {
    for (var k = 0; k < 5 && s.indexOf("var(") >= 0; k++)
      s = s.replace(/var\(\s*(--[\w-]+)\s*(?:,\s*([^()]*))?\)/g, function (_, name, fb) { return vars[name] || fb || "currentColor"; });
    return s;
  };
  var out = rules.map(function (r) { return [r[0].replace(/^\.bnd-circos\s+/, ""), r[1]]; })
    .filter(function (r) { return /^\.bnd-(link|sector|band|gene|chrom)/.test(r[0]) && !/[#\[:]/.test(r[0]); })
    .map(function (r) { return r[0] + "{" + sub(r[1].replace(/\s+/g, " ").trim()) + "}"; });
  return { css: out.join("\n"), ink: sub("var(--color-text, #1b1e22)") };
}

// Just enough DOM for bnd_circos.js: element nodes with attributes, children and text
function Node(name) { this.name = name; this.attrs = {}; this.children = []; this.textContent = ""; this.className = ""; }
Node.prototype.setAttribute = function (k, v) { this.attrs[k] = String(v); };
Node.prototype.appendChild = function (c) { this.children.push(c); return c; };
Node.prototype.insertBefore = function (c, ref) {
  var i = this.children.indexOf(ref);
  if (i < 0) this.children.push(c); else this.children.splice(i, 0, c);
  return c;
};
Node.prototype.removeChild = function (c) { this.children = this.children.filter(function (x) { return x !== c; }); };
Object.defineProperty(Node.prototype, "firstChild", { get: function () { return this.children[0] || null; } });

function esc(s) { return String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/"/g, "&quot;"); }

function serialise(n, top) {
  var a = Object.keys(n.attrs).map(function (k) { return " " + k + "=\"" + esc(n.attrs[k]) + "\""; }).join("");
  return "<" + n.name + a + top + ">" + esc(n.textContent || "") +
         n.children.map(function (c) { return serialise(c, ""); }).join("") + "</" + n.name + ">";
}

function walk(n, f) { f(n); n.children.forEach(function (c) { walk(c, f); }); }

// Placement measured from the drawing itself: connector shifts and the closest pair of labels (seam included)
function measure(svg) {
  var shifts = [], angles = [], markers = 0;
  var ang = function (p) { return Math.atan2(-(p[1] - 500), p[0] - 500) * 180 / Math.PI; };
  walk(svg, function (n) {
    var c = n.attrs["class"];
    if (c === "bnd-gene-body") markers++;
    if (c === "bnd-gene-line") {
      var p = n.attrs.points.split(" ").map(function (q) { return q.split(",").map(Number); });
      var d = Math.abs(ang(p[0]) - ang(p[1]));
      shifts.push(Math.min(d, 360 - d));
    }
    if (c === "bnd-gene-label") angles.push(((ang([Number(n.attrs.x), Number(n.attrs.y)]) % 360) + 360) % 360);
  });
  shifts.sort(function (a, b) { return a - b; });
  angles.sort(function (a, b) { return a - b; });
  var sep = Infinity;
  for (var i = 0; i < angles.length; i++)
    sep = Math.min(sep, (i + 1 < angles.length ? angles[i + 1] : angles[0] + 360) - angles[i]);
  return {
    markers: markers, labels: angles.length, connectors: shifts.length,
    median_shift: shifts.length ? shifts[shifts.length >> 1] : 0,
    max_shift: shifts.length ? shifts[shifts.length - 1] : 0,
    over_15: shifts.filter(function (d) { return d > 15; }).length,
    min_sep: angles.length > 1 ? sep : null
  };
}

function main() {
  var a = args(process.argv.slice(2));
  if (!a._[0]) {
    console.error("usage: bnd_circos_png.js report.html --out dir [--width 1400] [--genes all|none] [--svg] [--js bnd_circos.js]");
    process.exit(1);
  }
  var file = a._[0], html = fs.readFileSync(file, "utf8");
  var m = /<script>(window\.BND_DATA=[\s\S]*?)<\/script>/.exec(html);
  if (!m) throw new Error("no breakend circos is embedded in " + file);
  var ctx = { window: {}, Set: Set, Map: Map, Math: Math };
  ctx.document = { createElementNS: function (ns, n) { return new Node(n); }, createElement: function (n) { return new Node(n); } };
  vm.createContext(ctx);
  var w = /const SV_PANEL_WINDOW_BND = ([0-9.e+]+);/.exec(html);
  if (w) vm.runInContext("var SV_PANEL_WINDOW_BND = " + Number(w[1]) + ";", ctx);
  vm.runInContext(m[1], ctx);
  var js = a.js || path.join(__dirname, "..", "assets", "js", "bnd_circos.js");
  vm.runInContext(fs.readFileSync(js, "utf8"), ctx, { filename: js });

  var D = ctx.window.BND_DATA;
  var genes = new Set(a.genes === "none" ? [] : (D.genes || []).map(function (r) { return r[3]; }));
  var host = new Node("div");
  var stats = ctx.window.bndCircos.render(host, null, genes, new Set());
  var svg = host.children[0];
  if (!svg || svg.name !== "svg") throw new Error("nothing drawn: " + (host.children[0] ? host.children[0].textContent : "empty"));

  var st = bndCss(reportCss(html));
  var style = new Node("style");
  style.textContent = st.css;
  svg.children.unshift(style);
  svg.attrs.width = "1000";
  svg.attrs.height = "1000";
  svg.attrs.style = "color:" + st.ink;
  var out = a.out || ".", name = path.basename(file).replace(/_report\.html$|\.html$/, "") + "_bnd_circos";
  fs.mkdirSync(out, { recursive: true });
  var svgFile = path.join(out, name + ".svg"), png = path.join(out, name + ".png");
  fs.writeFileSync(svgFile, serialise(svg, " xmlns=\"http://www.w3.org/2000/svg\""));
  cp.execFileSync("rsvg-convert", ["-w", String(Number(a.width) || 1400), "-b", "white", svgFile, "-o", png]);
  if (!a.svg) fs.unlinkSync(svgFile);
  var meas = measure(svg);
  console.log(png);
  console.log(JSON.stringify({ render: stats, drawn: meas }));
}

if (require.main === module) main();
module.exports = { bndCss: bndCss, measure: measure };
