#!/usr/bin/env node
// SV read views as PNG files, from a rendered report: the embedded views are inflated and drawn by
// the shipped assets/js/sv_view.js (the same renderSvg() the browser runs), styled with the report's
// own CSS, and rasterised by rsvg-convert. For figures, and for looking at the views where there is
// no browser.
//
//   node bin/sv_view_png.js report.html --list
//   node bin/sv_view_png.js report.html --out dir [--ids id1,id2 | --each-type] [--width 1200]
//                                       [--colour-by evidence|strand|hp] [--filter all|sv] [--svg]
//   node bin/sv_view_png.js --blob view.json --out dir       (one blob as JSON, CSS from the repo)
"use strict";
var fs = require("fs"), path = require("path"), zlib = require("zlib"), vm = require("vm");
var cp = require("child_process");
var view = require(path.join(__dirname, "..", "assets", "js", "sv_view.js"));

function args(argv) {
  var a = { _: [] };
  for (var i = 0; i < argv.length; i++) {
    if (argv[i].slice(0, 2) !== "--") { a._.push(argv[i]); continue; }
    var k = argv[i].slice(2), flag = ["list", "each-type", "svg"].indexOf(k) >= 0;
    a[k] = flag ? true : argv[++i];
  }
  return a;
}

// Top-level rules of a stylesheet: [selector, body]. @-blocks (dark mode, print) are skipped whole;
// a rule with nested braces (SCSS) is skipped too
function topRules(css) {
  // SCSS interpolation (#{$x}) has braces but is not a block. A declaration holding one has no CSS value
  // here, so it is dropped (a placeholder would beat a var() fallback); what is left (a selector) is blanked
  css = css.replace(/\/\*[\s\S]*?\*\//g, "").replace(/(^|[;{}\s])\/\/[^\n]*/g, "$1")
           .replace(/[\w-]+\s*:[^;{}]*(?:#\{[^{}]*\}[^;{}]*)+;?/g, "").replace(/#\{[^{}]*\}/g, "#");
  var out = [], i = 0, n = css.length;
  while (i < n) {
    var open = css.indexOf("{", i);
    if (open < 0) break;
    var depth = 1, j = open + 1;
    while (j < n && depth > 0) { if (css[j] === "{") depth++; else if (css[j] === "}") depth--; j++; }
    var sel = css.slice(i, open).trim().split(";").pop().trim(), body = css.slice(open + 1, j - 1);
    if (sel && sel[0] !== "@" && body.indexOf("{") < 0) out.push([sel, body]);
    i = j;
  }
  return out;
}

// The rules whose selector matches `select` (default: the .svv rules) with every var() resolved
// against the light-theme custom properties
function resolveCss(css, select) {
  select = select || /\.svv/;
  var rules = topRules(css), vars = {};
  rules.forEach(function (r) {
    r[1].split(";").forEach(function (d) {
      var m = /^\s*(--[\w-]+)\s*:\s*([^;]+?)\s*(\/\/.*)?$/.exec(d);
      if (m && !(m[1] in vars)) vars[m[1]] = m[2].trim();
    });
  });
  var sub = function (s) {
    for (var k = 0; k < 5 && s.indexOf("var(") >= 0; k++)
      s = s.replace(/var\(\s*(--[\w-]+)\s*(?:,\s*([^()]*))?\)/g, function (_, name, fb) { return vars[name] || fb || "currentColor"; });
    return s;
  };
  return rules.filter(function (r) { return select.test(r[0]) && !/:hover|#|\[/.test(r[0]) && !/--[\w-]+\s*:/.test(r[1]); })
              .map(function (r) { return r[0] + "{" + sub(r[1].replace(/\/\/.*$/gm, "").replace(/\s+/g, " ").trim()) + "}"; })
              .join("\n");
}

function reportCss(html) {
  var out = [], re = /data:text\/css,([^"']*)/g, m;
  while ((m = re.exec(html))) { try { out.push(decodeURIComponent(m[1])); } catch (e) { /* not ours */ } }
  return out.join("\n");
}

function loadReport(file) {
  var html = fs.readFileSync(file, "utf8");
  var m = /<script type="application\/json" id="sv-view-data">([\s\S]*?)<\/script>/.exec(html);
  if (!m) throw new Error("no SV views are embedded in " + file);
  var map = JSON.parse(m[1]), sandbox = { window: {} };
  var s = /<script>(window\.SV_VIEW_META[\s\S]*?)<\/script>/.exec(html);
  if (s) vm.runInNewContext(s[1], sandbox);
  var css = resolveCss(reportCss(html));
  return { map: map, genes: sandbox.window.SV_VIEW_GENES || null, index: sandbox.window.SV_VIEW_INDEX || {}, css: css };
}

function inflate(b64) { return JSON.parse(zlib.inflateSync(Buffer.from(b64, "base64")).toString("utf8")); }

function repoCss() {
  return resolveCss(fs.readFileSync(path.join(__dirname, "..", "assets", "styles", "_sv_view.scss"), "utf8"));
}

function draw(blob, opts, css, genes, outDir, name) {
  var res = view.renderSvg(blob, { width: Number(opts.width) || 1200, title: true, genes: genes, css: css,
                                   colourBy: opts["colour-by"] || "evidence", filter: opts.filter || "all",
                                   groupBy: opts["group-by"] || "evidence" });
  var svg = path.join(outDir, name + ".svg"), png = path.join(outDir, name + ".png");
  fs.writeFileSync(svg, res.svg);
  cp.execFileSync("rsvg-convert", ["-z", "2", "-b", "white", svg, "-o", png]);
  if (!opts.svg) fs.unlinkSync(svg);
  return png;
}

function main() {
  var a = args(process.argv.slice(2));
  if (a.blob) {
    fs.mkdirSync(a.out || ".", { recursive: true });
    var b = JSON.parse(fs.readFileSync(a.blob, "utf8"));
    console.log(draw(b, a, repoCss(), null, a.out || ".", String(b.id).replace(/[^\w.-]+/g, "_")));
    return;
  }
  if (!a._[0]) { console.error("usage: sv_view_png.js report.html --list | --out dir [--ids a,b | --each-type]"); process.exit(1); }
  var rep = loadReport(a._[0]), ids = Object.keys(rep.map);
  var css = rep.css && /\.svv-seg/.test(rep.css) ? rep.css : repoCss();
  var info = ids.map(function (id) {
    var blob = inflate(rep.map[id]);
    return { id: id, blob: blob, type: blob.call.cls && blob.call.cls !== blob.call.t ? blob.call.cls : blob.call.t,
             kind: blob.kind, sup: blob.t.sup, ref: blob.t.ref, nsup: blob.n ? blob.n.sup : null, len: blob.call.len };
  });
  if (a.list) {
    console.log(["id", "type", "view", "length", "t_sup", "t_ref", "n_sup"].join("\t"));
    info.forEach(function (x) { console.log([x.id, x.type, x.kind, x.len === null ? "" : x.len, x.sup, x.ref, x.nsup === null ? "" : x.nsup].join("\t")); });
    return;
  }
  var pick = info;
  if (a.ids) { var want = a.ids.split(","); pick = info.filter(function (x) { return want.indexOf(x.id) >= 0; }); }
  else if (a["each-type"]) {
    var best = {};
    info.forEach(function (x) { if (!best[x.type] || x.sup > best[x.type].sup) best[x.type] = x; });
    pick = Object.keys(best).map(function (k) { return best[k]; });
  }
  var out = a.out || ".";
  fs.mkdirSync(out, { recursive: true });
  pick.forEach(function (x) {
    console.log(draw(x.blob, a, css, rep.genes, out, (x.type + "_" + x.id).replace(/[^\w.-]+/g, "_")));
  });
}

if (require.main === module) main();
module.exports = { topRules: topRules, resolveCss: resolveCss, reportCss: reportCss };
