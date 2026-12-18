// Genome circos zoom: click a chromosome on the static circos image (or drag along its sector) and a
// linear panel under the figure shows that chromosome or region: ruler, ideogram, genes, SNV density,
// structural variants and copy number, drawn from the same objects the ring is drawn from.
//
// Inlined at the end of templates/per_sample.qmd after circos_drivers.js; reads what R/genome_zoom.R emits:
//   window.GENOME_ZOOM   {v: 1, geom: {width, height, cx, cy, r_outer, r_inner}, sectors: [sector], bin,
//                        cn: {source, capped, rank} | null}   rank: the Wakhan profile drawn; absent for ASCAT
//                                                             and in reports from before it was added
//                        sector = [chrom, startDeg, endDeg, x0, x1]: circlize's degrees (counter-clockwise
//                        from 3 o'clock, start > end) at the ends of the chromosome's x-range
//   #genome-zoom-data    inert base64 of one zlib-deflated JSON blob (R's memCompress(type = "gzip"))
//   svg.circos-zoom-hits the hit-target overlay on .circos-plate (under the driver labels' overlay)
//   #genome-zoom-panel   the host <section> under the circos figure
// The blob is {v: 1, bin, lists: [gene list name], cn: {source, capped}, tracks: {snv, sv, cn, genes},
//              chroms: [chrom]}, chroms in ring order;
//   chrom = {c, len, b: bin, cyto: [[start, end, name, stain]], d: [SNVs per bin], sv: [[type, start, end]],
//            j: [[pos, chrom2, pos2]], cn: [[start, end, major, minor, total]], g: [[gene, start, end, [list]]]}
//   cyto   0-based half-open, from the reference's cytoband asset
//   d      bin k holds positions k*b+1 .. (k+1)*b; per Mb = n * 1e6 / b
//   sv     DEL | DUP | INV | INS; end null for a single site
//   j      every breakend pair with a partner locus touching this chromosome: a same-chromosome pair once,
//          an inter-chromosomal one under both of its chromosomes (pos is always the end on this one)
//   cn     uncapped unless cn.capped (major / minor = the higher / lower allele, null when unknown)
//   g      list = indexes into lists; [] for a key-finding gene that is on no embedded list
//
// renderSvg() returns the drawing as a string, so the same function runs under node
// (bin/genome_zoom_png.js, tests/js/test-genome-zoom.js). The SVG carries classes only; every colour is
// a token in assets/styles/_genome_zoom.scss.
(function () {
  "use strict";

  var ML = 92, MR = 14;                   // left gutter (track names), right margin
  var RULER_H = 30, IDEO_H = 16, GENE_LANES = 3, GENE_LANE_H = 11, DENS_H = 46;
  var SV_LANE_H = 9, SV_TYPES = ["INS", "DEL", "INV", "DUP"], JUNC_H = 58, CN_H = 74;
  var CN_CEIL = 10;                       // copy-number axis ceiling; higher values are drawn at it, marked
  var MIN_SPAN = 10000;                   // narrowest view, bp
  var DRAG_PX = 4;                        // a press that moves less than this (screen px) is a click
  var COARSE_SPAN = 2e6;                  // below this the 100 kb density bins are called coarse
  var STAINS = ["gneg", "gpos25", "gpos50", "gpos75", "gpos100", "acen", "gvar", "stalk"];
  var SV_NAMES = { INS: "insertion", DEL: "deletion", INV: "inversion", DUP: "duplication" };
  var CN_SOURCES = { wakhan: "Wakhan haplotype-resolved segments", ascat: "ASCAT allele-specific segments" };

  function esc(s) {
    return String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;").replace(/"/g, "&quot;");
  }
  function r1(x) { return Math.round(x * 10) / 10; }
  function fmtInt(n) { return String(Math.round(n)).replace(/\B(?=(\d{3})+(?!\d))/g, ","); }
  // R's round() for fmt_bp(): the nearer candidate in double arithmetic, a tie to even (roundR() in full_table.js)
  function roundHalfEven(x, d) {
    if (!isFinite(x) || x === 0) return x;
    if (x < 0) return -roundHalfEven(-x, d);
    var p = Math.pow(10, d), x10 = p * x, i10 = Math.floor(x10);
    var xd = i10 / p, xu = Math.ceil(x10) / p;
    var du = xu - x, dd = x - xd;
    return (du < dd || (du === dd && i10 % 2 === 1)) ? xu : xd;
  }
  function fmtBp(n) {
    n = Math.abs(n);
    if (n >= 1e6) return roundHalfEven(n / 1e6, 1) + " Mb";
    if (n >= 1e3) return roundHalfEven(n / 1e3, 1) + " kb";
    return Math.round(n) + " bp";
  }
  function fmtNum(v) { return v >= 100 ? fmtInt(v) : String(Math.round(v * 10) / 10); }
  function tw(s, size) { return String(s).length * size * 0.56; }
  // "chr8:1–146,259,331 (146.3 Mb, whole chromosome)": the view's 0-based start shown 1-based
  function viewTitle(chrom, start, end, len) {
    return chrom + ":" + fmtInt(Math.max(0, start) + 1) + "–" + fmtInt(end) + " (" + fmtBp(end - start) +
           (start <= 0 && end >= len ? ", whole chromosome" : "") + ")";
  }
  function mod(a, n) { return ((a % n) + n) % n; }
  function clamp(v, lo, hi) { return Math.max(lo, Math.min(hi, v)); }

  // --- ring geometry ---------------------------------------------------------------------------

  function sectorObj(sec) { return { chrom: sec[0], s: Number(sec[1]), e: Number(sec[2]), x0: Number(sec[3]), x1: Number(sec[4]) }; }

  // Angle of a position in a sector, in the sector's own (unwrapped) degrees
  function posToTheta(sec, pos) {
    var S = sectorObj(sec);
    return S.s - (pos - S.x0) / (S.x1 - S.x0) * (S.s - S.e);
  }

  // Position at an angle (any wrap). Outside the sector: null, or the nearer end when `clampIt`
  function thetaToPos(sec, theta, clampIt) {
    var S = sectorObj(sec), w = S.s - S.e, d = mod(S.s - theta, 360);
    if (d > w + 1e-9) {
      if (!clampIt) return null;
      d = (d - w) < (360 - d) ? w : 0;
    }
    return S.x0 + d / w * (S.x1 - S.x0);
  }

  // The sector under an SVG point inside the hit band: {index, chrom, theta, pos} or null
  function sectorAt(geom, sectors, x, y) {
    var dx = x - geom.cx, dy = geom.cy - y, r = Math.sqrt(dx * dx + dy * dy);
    if (r < geom.r_inner || r > geom.r_outer) return null;
    var theta = Math.atan2(dy, dx) * 180 / Math.PI;
    for (var i = 0; i < sectors.length; i++) {
      var S = sectorObj(sectors[i]), d = mod(S.s - theta, 360);
      if (d <= S.s - S.e) return { index: i, chrom: S.chrom, theta: S.s - d, pos: thetaToPos(sectors[i], theta) };
    }
    return null;
  }

  // An overlay point (SVG units) as {index, chrom, pos}: the sector under it in the band, or, with `lock`, clamped into that sector
  function ringPoint(geom, sectors, x, y, lock) {
    if (lock === undefined || lock === null) {
      var hit = sectorAt(geom, sectors, x, y);
      return hit ? { index: hit.index, chrom: hit.chrom, pos: hit.pos } : null;
    }
    var sec = sectors[lock];
    if (!sec) return null;
    return { index: lock, chrom: sec[0], pos: thetaToPos(sec, Math.atan2(geom.cy - y, x - geom.cx) * 180 / Math.PI, true) };
  }

  function pt(geom, deg, r) {
    var t = deg * Math.PI / 180;
    return r1(geom.cx + r * Math.cos(t)) + " " + r1(geom.cy - r * Math.sin(t));
  }
  // An annular sector from a0 clockwise to a1 (a0 > a1), radii r0 < r1, as SVG path data
  function annularPath(geom, a0, a1, r0, r1_) {
    var large = Math.abs(a0 - a1) > 180 ? 1 : 0;
    return "M" + pt(geom, a0, r1_) + "A" + r1(r1_) + " " + r1(r1_) + " 0 " + large + " 1 " + pt(geom, a1, r1_) +
           "L" + pt(geom, a1, r0) + "A" + r1(r0) + " " + r1(r0) + " 0 " + large + " 0 " + pt(geom, a0, r0) + "Z";
  }

  // --- views -----------------------------------------------------------------------------------

  // A range of `span` bp centred on `centre`, shifted (not shrunk) to stay inside [0, len]
  function fitRange(len, centre, span) {
    span = Math.min(Math.max(span, Math.min(MIN_SPAN, len)), len);
    var lo = centre - span / 2;
    lo = clamp(lo, 0, len - span);
    return { start: Math.round(lo), end: Math.round(lo + span) };
  }

  // A dragged range in either direction, clamped to the chromosome, at least `minSpan` wide
  function brushToRange(len, a, b, minSpan) {
    var lo = clamp(Math.min(a, b), 0, len), hi = clamp(Math.max(a, b), 0, len);
    minSpan = minSpan === undefined ? MIN_SPAN : minSpan;
    if (hi - lo >= minSpan) return { start: Math.round(lo), end: Math.round(hi) };
    return fitRange(len, (lo + hi) / 2, minSpan);
  }

  function zoomOut(view, len) {
    var r = fitRange(len, (view.start + view.end) / 2, (view.end - view.start) * 2);
    return { chrom: view.chrom, start: r.start, end: r.end };
  }

  function zoomIn(view, len) {
    var r = fitRange(len, (view.start + view.end) / 2, (view.end - view.start) / 2);
    return { chrom: view.chrom, start: r.start, end: r.end };
  }

  function wholeChrom(chrom, len) { return { chrom: chrom, start: 0, end: len }; }

  // --- genes -----------------------------------------------------------------------------------

  // Genes to draw: every embedded list's genes when filter.lists is null (nothing ticked), else the ticked
  // lists' and the typed custom genes; key-finding genes (filter.emph: {GENE: tier}) always, emphasised
  function visibleGenes(chr, view, filter) {
    filter = filter || {};
    var lists = filter.lists, custom = {}, emph = filter.emph || {}, out = [];
    (filter.custom || []).forEach(function (g) { custom[String(g).toUpperCase()] = true; });
    (chr.g || []).forEach(function (g) {
      var key = String(g[0]).toUpperCase(), ls = g[3] || [], tier = emph[key];
      var show = tier !== undefined || custom[key] ||
                 (lists === null || lists === undefined ? ls.length > 0 : ls.some(function (i) { return lists.indexOf(i) >= 0; }));
      if (!show || g[2] < view.start || g[1] > view.end) return;
      out.push({ gene: g[0], start: g[1], end: g[2], emph: tier !== undefined, tier: tier === undefined ? null : tier });
    });
    return out;
  }

  // Typed Custom… genes with no row on any chromosome (no embedded list places them), in typed order
  function unplacedGenes(chroms, custom) {
    var have = {}, seen = {}, out = [];
    (chroms || []).forEach(function (c) { (c.g || []).forEach(function (g) { have[String(g[0]).toUpperCase()] = true; }); });
    (custom || []).forEach(function (g) {
      var k = String(g).toUpperCase();
      if (k && !have[k] && !seen[k]) { seen[k] = true; out.push(String(g)); }
    });
    return out;
  }

  // Greedy label lanes: emphasised genes first (best tier), then left to right. Each item needs `cx`
  // (its centre in px); gets `lane` (-1: no room, the gene keeps its box) and `lx` (label left edge)
  function placeGeneLabels(items, x0, x1, lanes, size) {
    lanes = lanes || GENE_LANES; size = size || 9.5;
    var occ = [], order = items.map(function (it, i) { return { it: it, i: i }; });
    for (var l = 0; l < lanes; l++) occ.push([]);
    order.sort(function (a, b) {
      return (b.it.emph ? 1 : 0) - (a.it.emph ? 1 : 0) || (a.it.tier || 9) - (b.it.tier || 9) ||
             a.it.cx - b.it.cx || a.i - b.i;
    });
    order.forEach(function (o) {
      var it = o.it, w = tw(it.gene, size), lx = clamp(it.cx - w / 2, x0, Math.max(x0, x1 - w));
      it.lane = -1; it.lx = lx; it.w = w;
      for (var k = 0; k < lanes; k++) {
        if (!occ[k].some(function (q) { return lx < q[1] + 4 && lx + w > q[0] - 4; })) {
          occ[k].push([lx, lx + w]); it.lane = k; break;
        }
      }
    });
    return items;
  }

  // --- notes -----------------------------------------------------------------------------------

  function cnTop(segs, capped) {
    if (capped) return 4;
    var m = 4;
    (segs || []).forEach(function (c) { [c[2], c[3], c[4]].forEach(function (v) { if (v !== null && v > m) m = v; }); });
    return Math.min(CN_CEIL, Math.ceil(m));
  }

  // The blob's cn with the index's Wakhan rank, when the index has one
  function zoomCn(blobCn, indexCn) {
    if (!blobCn || !indexCn || indexCn.rank == null) return blobCn;
    return { source: blobCn.source, capped: blobCn.capped, rank: indexCn.rank };
  }

  function viewNotes(chr, view, opts) {
    opts = opts || {};
    var t = opts.tracks || {}, out = [], span = view.end - view.start, b = chr.b || 1e5;
    if (t.genes !== false) {
      out.push("Genes: those of the ticked gene lists (every embedded list when none is ticked) and typed Custom… genes that an embedded list places, bold for a priority 1–2 key finding; a gene whose name does not fit keeps its box.");
      var un = opts.unplaced || [];
      if (un.length) out.push("Not drawn: " + un.join(", ") + " (typed under Custom…; no embedded gene list gives " + (un.length === 1 ? "its" : "their") + " position).");
    }
    if (t.snv !== false) {
      var s = "SNV density: somatic single-nucleotide variants per " + fmtBp(b) + " bin, shown per Mb; the axis is scaled to the densest bin in view.";
      if (span < COARSE_SPAN) s += " The bins are coarse at this zoom: the view spans about " + Math.max(1, Math.round(span / b)) + " of them.";
      out.push(s);
    } else out.push("No somatic SNVs were found, so there is no density track.");
    if (t.sv !== false) out.push("Structural variants: the calls the circos SV ring and links draw; a breakend pair on this chromosome is an arc, one to another chromosome a stub naming it (click it to go there).");
    else out.push("No structural-variant calls were found, so there are no SV tracks.");
    var cn = opts.cn || {};
    if (t.cn !== false) {
      var src = cn.source === "wakhan" && cn.rank != null ? "Wakhan rank-" + cn.rank + " haplotype-resolved segments"
        : CN_SOURCES[cn.source] || cn.source || "copy-number segments";
      out.push(cn.capped
        ? "Copy number: " + src + ", capped at 4 as on the ring (the uncapped values were not available)."
        : "Copy number: " + src + ", uncapped (the ring caps at 4); values above " + CN_CEIL + " are drawn at " + CN_CEIL + " and marked.");
    } else out.push("No copy-number segments were found, so there is no copy-number track.");
    return out;
  }

  // --- drawing ---------------------------------------------------------------------------------

  function tickStep(len, target) {
    var raw = len / target, mag = Math.pow(10, Math.floor(Math.log(raw) / Math.LN10)), f = raw / mag;
    return (f < 1.5 ? 1 : f < 3.5 ? 2 : f < 7.5 ? 5 : 10) * mag;
  }
  function tickLabel(t, step) {
    var dig = Math.max(0, Math.ceil(-Math.log(step / 1e6) / Math.LN10 - 1e-9));
    return (t / 1e6).toFixed(Math.min(dig, 4));
  }

  // opts: {width, title, tracks, cn: {source, capped}, filter: {lists, custom, emph}, css}
  // Returns {svg, width, height, plot: {x0, x1, top, bottom, start, end}}
  function renderSvg(chr, view, opts) {
    opts = opts || {};
    var W = Math.max(400, opts.width || 1000), X0 = ML, X1 = W - MR, T = opts.tracks || {};
    var s = clamp(view.start, 0, chr.len), e = clamp(view.end, 0, chr.len);
    if (e - s < 1) { s = Math.max(0, s - 0.5); e = s + 1; }
    var px = (X1 - X0) / (e - s), o = [], y = 0;
    var x = function (p) { return X0 + (p - s) * px; };
    var xc = function (p) { return clamp(x(p), X0, X1); };
    var text = function (xx, yy, str, cls, anchor) {
      return '<text x="' + r1(xx) + '" y="' + r1(yy) + '" class="gz-t' + (cls ? " " + cls : "") + '"' +
             (anchor ? ' text-anchor="' + anchor + '"' : "") + ">" + esc(str) + "</text>";
    };
    // Track names flush left; lane names, axis ranges and ticks flush against the plot
    var gutter = function (yy, str) { o.push(text(6, yy, str, "gz-t--dim")); };
    var sub = function (yy, str, cls) { o.push(text(X0 - 6, yy, str, cls || "gz-t--tick", "end")); };
    var rect = function (cls, xx, yy, w, h, tip) {
      return '<rect class="' + cls + '" x="' + r1(xx) + '" y="' + r1(yy) + '" width="' + r1(Math.max(w, 0)) + '" height="' + r1(h) + '"' +
             (tip ? "><title>" + esc(tip) + "</title></rect>" : "/>");
    };

    if (opts.title) {
      o.push(text(X0, y + 15, viewTitle(chr.c, s, e, chr.len), "gz-t--title"));
      y += 26;
    }

    // Ruler
    var ry = y + RULER_H - 6, step = tickStep(e - s, 8);
    o.push('<line class="gz-axis" x1="' + X0 + '" x2="' + X1 + '" y1="' + ry + '" y2="' + ry + '"/>');
    for (var t = Math.ceil(s / step) * step; t <= e; t += step) {
      var tx = x(t);
      o.push('<line class="gz-axis" x1="' + r1(tx) + '" x2="' + r1(tx) + '" y1="' + (ry - 4) + '" y2="' + ry + '"/>');
      if (tx - X0 > 14 && X1 - tx > 14) o.push(text(tx, ry - 7, tickLabel(t, step), "gz-t--tick", "middle"));
    }
    gutter(ry - 4, "Mb");
    var top = y; y += RULER_H;

    // Ideogram
    var iy = y + 2;
    o.push(rect("gz-ideo-bg", X0, iy, X1 - X0, IDEO_H - 4));
    (chr.cyto || []).forEach(function (bd) {
      if (bd[1] <= s || bd[0] >= e) return;
      var a = xc(bd[0]), b = xc(bd[1]), st = STAINS.indexOf(bd[3]) >= 0 ? bd[3] : "gneg";
      o.push(rect("gz-band gz-band--" + st, a, iy, b - a, IDEO_H - 4, bd[2] + " (" + st + ")"));
      if (b - a > tw(bd[2], 7.5) + 6) o.push(text((a + b) / 2, iy + IDEO_H - 7.5, bd[2], "gz-t--band" + (st === "gpos75" || st === "gpos100" ? " gz-t--band-inv" : ""), "middle"));
    });
    o.push(rect("gz-ideo-frame", X0, iy, X1 - X0, IDEO_H - 4));
    gutter(iy + 9, chr.c);
    y += IDEO_H + 4;

    // Genes
    var anyEmph = false;
    if (T.genes !== false) {
      var genes = visibleGenes(chr, { start: s, end: e }, opts.filter).map(function (g) {
        var a = xc(g.start), b = xc(g.end);
        if (b - a < 2) { var m = (a + b) / 2; a = m - 1; b = m + 1; }
        g.a = a; g.b = b; g.cx = (a + b) / 2;
        return g;
      });
      placeGeneLabels(genes, X0, X1, GENE_LANES, 9.5);
      var used = 0;
      genes.forEach(function (g) { if (g.lane + 1 > used) used = g.lane + 1; });
      var boxY = y + used * GENE_LANE_H + 3;
      gutter(boxY + 6, "genes");
      if (!genes.length) o.push(text(X0, boxY + 7, "No gene of the shown lists in view.", "gz-t--dim"));
      genes.sort(function (p, q) { return (p.emph ? 1 : 0) - (q.emph ? 1 : 0); });
      anyEmph = genes.some(function (g) { return g.emph; });
      genes.forEach(function (g) {
        var cls = "gz-gene" + (g.emph ? " gz-gene--emph" : "") + (g.tier === 1 ? " gz-gene--t1" : "");
        o.push('<g class="' + cls + '"><title>' + esc(g.gene + " · " + chr.c + ":" + fmtInt(g.start) + "–" + fmtInt(g.end) +
               (g.emph ? " · priority " + g.tier + " key finding" : "")) + "</title>");
        o.push(rect("gz-gene-box", g.a, boxY, g.b - g.a, 7));
        if (g.lane >= 0) o.push(text(g.lx, boxY - 3 - g.lane * GENE_LANE_H, g.gene, "gz-t--gene"));
        o.push("</g>");
      });
      y = boxY + 7 + 8;
    }

    // SNV density
    if (T.snv !== false) {
      var b = chr.b || 1e5, d = chr.d || [], k0 = Math.floor(s / b), k1 = Math.min(d.length - 1, Math.floor((e - 1) / b));
      var base = y + DENS_H, vmax = 0;
      for (var k = k0; k <= k1; k++) if (d[k] > vmax) vmax = d[k];
      var perMb = vmax * 1e6 / b;
      gutter(y + 12, "SNVs / Mb");
      sub(y + 24, "0–" + fmtNum(perMb));
      o.push('<line class="gz-axis gz-axis--faint" x1="' + X0 + '" x2="' + X1 + '" y1="' + base + '" y2="' + base + '"/>');
      if (vmax > 0) {
        var grp = Math.max(1, Math.ceil(1 / (b * px))), path = "M" + r1(xc(k0 * b)) + " " + base;
        for (var g0 = k0; g0 <= k1; g0 += grp) {
          var gm = 0;
          for (var kk = g0; kk < Math.min(g0 + grp, k1 + 1); kk++) if (d[kk] > gm) gm = d[kk];
          var hy = r1(base - (DENS_H - 4) * gm / vmax);
          path += "L" + r1(xc(g0 * b)) + " " + hy + "H" + r1(xc(Math.min((g0 + grp) * b, chr.len)));
        }
        o.push('<path class="gz-dens" d="' + path + "V" + base + 'Z"/>');
      } else o.push(text(X0 + 4, base - 6, "No SNVs in view.", "gz-t--dim"));
      y = base + 8;
    }

    // Structural variants: one lane per type, then the junctions
    var jumps = 0;
    if (T.sv !== false) {
      var svs = chr.sv || [];
      gutter(y + SV_LANE_H * 2 + 3, "SVs");
      SV_TYPES.forEach(function (ty, li) {
        var ly = y + li * SV_LANE_H;
        sub(ly + 7, ty, "gz-t--lane");
        o.push('<line class="gz-lane" x1="' + X0 + '" x2="' + X1 + '" y1="' + r1(ly + SV_LANE_H / 2) + '" y2="' + r1(ly + SV_LANE_H / 2) + '"/>');
        svs.forEach(function (v) {
          if (v[0] !== ty) return;
          var a0 = v[1], a1 = v[2] === null || v[2] === undefined || v[2] < v[1] ? v[1] : v[2];
          if (a1 < s || a0 > e) return;
          var tip = SV_NAMES[ty] + " · " + chr.c + ":" + fmtInt(a0) + (a1 > a0 ? "–" + fmtInt(a1) + " (" + fmtBp(a1 - a0) + ")" : "");
          if (ty === "INS" || a1 === a0) o.push(rect("gz-sv gz-sv--tick gz-sv--" + ty.toLowerCase(), x(a0) - 1, ly + 1, 2, SV_LANE_H - 2, tip));
          else {
            var xa = xc(a0), xb = xc(a1);
            if (xb - xa < 1.5) { xa = (xa + xb) / 2 - 0.75; xb = xa + 1.5; }
            o.push(rect("gz-sv gz-sv--" + ty.toLowerCase(), xa, ly + 1.5, xb - xa, SV_LANE_H - 3, tip));
          }
        });
      });
      y += SV_TYPES.length * SV_LANE_H + 6;

      // Stub labels in two rows at the top, the arcs below them
      var jb = y + JUNC_H, jtop = y + 24, labels = [], drawn = 0;
      gutter(y + JUNC_H / 2 + 3, "junctions");
      o.push('<line class="gz-axis gz-axis--faint" x1="' + X0 + '" x2="' + X1 + '" y1="' + jb + '" y2="' + jb + '"/>');
      var known = opts.chroms || null;
      (chr.j || []).forEach(function (jn) {
        var p = jn[0], c2 = jn[1], p2 = jn[2], here = p >= s && p <= e;
        if (c2 === chr.c) {
          var here2 = p2 >= s && p2 <= e, lo = Math.min(p, p2), hi = Math.max(p, p2);
          var tip = "breakend pair · " + chr.c + ":" + fmtInt(lo) + " ↔ " + fmtInt(hi) + " (" + fmtBp(hi - lo) + ")";
          if (here && here2) {
            var xa = x(lo), xb = x(hi), h = clamp(Math.abs(xb - xa) * 0.5, 6, JUNC_H - 30);
            if (xb - xa < 6) { var mid = (xa + xb) / 2; xa = mid - 3; xb = mid + 3; }
            drawn++;
            o.push('<path class="gz-arc" d="M' + r1(xa) + " " + jb + "Q" + r1((xa + xb) / 2) + " " + r1(jb - 2 * h) + " " + r1(xb) + " " + jb + '"><title>' + esc(tip) + "</title></path>");
          } else if (here || here2) {
            var pin = here ? p : p2, pout = here ? p2 : p, xi = x(pin), xe = pout < s ? X0 : X1, ty0 = jtop + 5;
            var dir = pout < s ? -1 : 1;
            o.push('<g class="gz-jump gz-arc-out" role="button" tabindex="0" data-jump="' + esc(chr.c + ":" + Math.round(pout)) +
                   '" aria-label="' + esc("Go to " + chr.c + ":" + fmtInt(pout) + ", the other end of this breakend pair") + '"><title>' + esc(tip + " · the other end is outside the view: click to go there") + "</title>" +
                   '<path class="gz-arc" d="M' + r1(xi) + " " + jb + "C" + r1(xi) + " " + r1(ty0) + " " + r1((xi + xe) / 2) + " " + r1(ty0) + " " + r1(xe) + " " + r1(ty0) + '"/>' +
                   '<path class="gz-arrow" d="M' + r1(xe - dir * 5) + " " + r1(ty0 - 3.5) + "L" + r1(xe) + " " + r1(ty0) + "L" + r1(xe - dir * 5) + " " + r1(ty0 + 3.5) + '"/></g>');
            jumps++; drawn++;
          } else if (lo < s && hi > e) {
            drawn++;
            o.push('<path class="gz-arc gz-arc--span" d="M' + X0 + " " + jtop + "H" + X1 + '"><title>' + esc(tip + " · both ends are outside the view") + "</title></path>");
          }
        } else if (here) {
          var sx = x(p), can = !known || known.indexOf(c2) >= 0, lab = c2.replace(/^chr/, "");
          var lw = tw(lab, 8.5), row = 0;
          while (row < 2 && labels.some(function (q) { return q[2] === row && sx - lw / 2 < q[1] + 2 && sx + lw / 2 > q[0] - 2; })) row++;
          var showLab = row < 2;
          if (showLab) labels.push([sx - lw / 2, sx + lw / 2, row]);
          var lyy = y + 8 + row * 10;
          o.push('<g class="gz-stub' + (can ? " gz-jump" : " gz-stub--nojump") + '"' + (can ? ' role="button" tabindex="0" data-jump="' + esc(c2 + ":" + Math.round(p2)) +
                 '" aria-label="' + esc("Go to " + c2 + ":" + fmtInt(p2) + ", the partner of the breakend at " + chr.c + ":" + fmtInt(p)) + '"' : "") +
                 "><title>" + esc("breakend · " + chr.c + ":" + fmtInt(p) + " ↔ " + c2 + ":" + fmtInt(p2) + (can ? " · click to go there" : " (not on the circos)")) + "</title>" +
                 '<rect class="gz-hit" x="' + r1(sx - 5) + '" y="' + r1(y) + '" width="10" height="' + r1(jb - y) + '"/>' +
                 '<line class="gz-stub-line" x1="' + r1(sx) + '" x2="' + r1(sx) + '" y1="' + jb + '" y2="' + r1(showLab ? lyy + 3 : jtop) + '"/>' +
                 (showLab ? text(sx, lyy + 1, lab, "gz-t--stub", "middle") : "") + "</g>");
          if (can) jumps++;
          drawn++;
        }
      });
      if (!(chr.j || []).length && !svs.length) o.push(text(X0 + 4, jb - 6, "No SV calls on " + chr.c + ".", "gz-t--dim"));
      else if (!drawn) o.push(text(X0 + 4, jb - 6, "No breakend junction in view.", "gz-t--dim"));
      y = jb + 8;
    }

    // Copy number
    if (T.cn !== false) {
      var segs = (chr.cn || []).filter(function (c) { return c[1] >= s && c[0] <= e; });
      var ctop = cnTop(segs, opts.cn && opts.cn.capped), cbase = y + CN_H - 8;
      var cy = function (v) { return cbase - Math.min(v, ctop) / ctop * (CN_H - 12); };
      var every = ctop <= 6 ? 1 : 2;
      gutter(y + 12, "copy number");
      for (var gl = 0; gl <= ctop; gl += every) {
        o.push('<line class="gz-grid' + (gl === 0 ? " gz-grid--base" : "") + '" x1="' + X0 + '" x2="' + X1 + '" y1="' + r1(cy(gl)) + '" y2="' + r1(cy(gl)) + '"/>');
        o.push(text(X0 - 4, cy(gl) + 3, gl === ctop && opts.cn && opts.cn.capped ? gl + "+" : String(gl), "gz-t--tick", "end"));
      }
      var anySeg = false;
      segs.forEach(function (c) {
        anySeg = true;
        var xa = xc(c[0]), xb = Math.max(xc(c[1]), xa + 1), w = xb - xa;
        var tip = chr.c + ":" + fmtInt(c[0]) + "–" + fmtInt(c[1]) + " · total " + (c[4] === null ? "NA" : fmtNum(c[4])) +
                  (c[2] !== null ? " · major " + fmtNum(c[2]) : "") + (c[3] !== null ? " · minor " + fmtNum(c[3]) : "");
        o.push("<g class=\"gz-cnseg\"><title>" + esc(tip) + "</title>");
        if (c[2] !== null) o.push(rect("gz-cn gz-cn--major", xa, cy(c[2]) - 4, w, 3));
        if (c[3] !== null) o.push(rect("gz-cn gz-cn--minor", xa, cy(c[3]) + 1, w, 3));
        if (c[4] !== null) o.push(rect("gz-cn gz-cn--total", xa, cy(c[4]) - 1, w, 2));
        if (!(opts.cn && opts.cn.capped) && [c[2], c[3], c[4]].some(function (v) { return v !== null && v > ctop; })) {
          var mx = (xa + xb) / 2, my = cy(ctop) - 6;
          o.push('<path class="gz-cn-over" d="M' + r1(mx - 3.5) + " " + r1(my + 4) + "L" + r1(mx) + " " + r1(my - 1) + "L" + r1(mx + 3.5) + " " + r1(my + 4) + 'Z"/>');
        }
        o.push("</g>");
      });
      if (!anySeg) o.push(text(X0 + 4, cbase - 6, "No copy-number segment in view.", "gz-t--dim"));
      y = cbase + 10;
    }
    var bottom = y;

    // The locus a jump arrived at
    if (view.mark !== null && view.mark !== undefined && view.mark >= s && view.mark <= e)
      o.push('<line class="gz-mark" x1="' + r1(x(view.mark)) + '" x2="' + r1(x(view.mark)) + '" y1="' + (top + RULER_H - 6) + '" y2="' + (bottom - 6) + '"/>');

    // Legend
    var items = [];
    if (T.genes !== false) items.push(["gz-sw gz-sw--gene", "gene"]);
    if (anyEmph) items.push(["gz-sw gz-sw--gene-emph", "priority 1–2 key-finding gene"]);
    if (T.snv !== false) items.push(["gz-sw gz-dens", "SNV density"]);
    if (T.sv !== false) {
      SV_TYPES.forEach(function (ty) { items.push(["gz-sw gz-sv--" + ty.toLowerCase(), ty]); });
      items.push(["gz-sw gz-sw--bnd", "breakend junction"]);
    }
    if (T.cn !== false) items.push(["gz-sw gz-cn--major", "major"], ["gz-sw gz-cn--minor", "minor"], ["gz-sw gz-cn--total", "total copy number"]);
    var lx = X0, ly = y + 10, leg = [];
    items.forEach(function (it) {
      var wdt = 15 + tw(it[1], 9.5) + 14;
      if (lx + wdt > X1 && lx > X0) { lx = X0; ly += 15; }
      leg.push(rect(it[0], lx, ly - 8, 11, 8));
      leg.push(text(lx + 15, ly, it[1], "gz-t--dim"));
      lx += wdt;
    });
    y = ly + 8;
    if (opts.title) {
      viewNotes(chr, { start: s, end: e }, opts).forEach(function (n) { y += 14; leg.push(text(X0, y, n, "gz-t--note")); });
      y += 6;
    }

    var head = '<svg xmlns="http://www.w3.org/2000/svg" class="gz" viewBox="0 0 ' + W + " " + y + '" width="' + W + '" height="' + y +
               '" role="group" aria-label="' + esc(chr.c + ":" + fmtInt(s + 1) + "–" + fmtInt(e)) + '">' +
               (opts.css ? "<style>" + opts.css + "</style>" : "") +
               '<rect class="gz-bg" x="0" y="0" width="' + W + '" height="' + y + '"/>' +
               '<rect class="gz-plot-bg" x="' + X0 + '" y="' + (top + RULER_H) + '" width="' + (X1 - X0) + '" height="' + (bottom - top - RULER_H - 4) + '"/>';
    return { svg: head + o.join("") + leg.join("") + "</svg>", width: W, height: y, jumps: jumps,
             plot: { x0: X0, x1: X1, top: top + RULER_H, bottom: bottom - 4, start: s, end: e } };
  }

  function blobSupported(blob) { return !!blob && typeof blob === "object" && blob.v === 1 && Array.isArray(blob.chroms); }

  var api = { renderSvg: renderSvg, sectorAt: sectorAt, ringPoint: ringPoint, thetaToPos: thetaToPos, posToTheta: posToTheta,
              annularPath: annularPath, brushToRange: brushToRange, zoomOut: zoomOut, zoomIn: zoomIn, fitRange: fitRange,
              wholeChrom: wholeChrom, visibleGenes: visibleGenes, unplacedGenes: unplacedGenes, placeGeneLabels: placeGeneLabels,
              viewNotes: viewNotes, zoomCn: zoomCn, viewTitle: viewTitle, cnTop: cnTop, tickStep: tickStep, tickLabel: tickLabel, fmtBp: fmtBp,
              blobSupported: blobSupported, MIN_SPAN: MIN_SPAN, DRAG_PX: DRAG_PX, CN_CEIL: CN_CEIL, SV_TYPES: SV_TYPES };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  if (typeof window !== "undefined") window.genomeZoom = api;
  if (typeof document === "undefined") return;

  // --- DOM -------------------------------------------------------------------------------------
  var Z = window.GENOME_ZOOM, hits = document.querySelector("svg.circos-zoom-hits");
  var panel = document.getElementById("genome-zoom-panel");
  if (!Z || !hits || !panel || !Z.geom || !Z.sectors) return;
  var NS = "http://www.w3.org/2000/svg", G = Z.geom;
  var state = { view: null, blob: null, byChrom: {}, token: 0, panels: { panels: [], customGenes: [], all: true } };
  var ui = null, selLayer = null, loading = null, resizeTimer = null;

  function el(name, attrs, parent) {
    var n = document.createElementNS(NS, name);
    Object.keys(attrs || {}).forEach(function (k) { n.setAttribute(k, attrs[k]); });
    if (parent) parent.appendChild(n);
    return n;
  }
  function h(tag, cls, parent, txt) {
    var n = document.createElement(tag);
    if (cls) n.className = cls;
    if (txt !== undefined) n.textContent = txt;
    if (parent) parent.appendChild(n);
    return n;
  }
  function svgPoint(svg, ev) {
    var m = svg.getScreenCTM();
    if (!m) return null;
    var p = svg.createSVGPoint();
    p.x = ev.clientX; p.y = ev.clientY;
    return p.matrixTransform(m.inverse());
  }
  function sectorIndex(chrom) {
    for (var i = 0; i < Z.sectors.length; i++) if (Z.sectors[i][0] === chrom) return i;
    return -1;
  }
  function canDecompress() { return typeof window.DecompressionStream === "function" && typeof window.Response === "function"; }
  function b64ToBytes(b64) {
    var bin = atob(b64), out = new Uint8Array(bin.length);
    for (var i = 0; i < bin.length; i++) out[i] = bin.charCodeAt(i);
    return out;
  }
  // R's memCompress(type = "gzip") writes a zlib stream, which is DecompressionStream's "deflate"
  function loadBlob() {
    if (state.blob) return Promise.resolve(state.blob);
    if (loading) return loading;
    var node = document.getElementById("genome-zoom-data");
    if (!node) return Promise.reject(new Error("no data"));
    var stream = new Blob([b64ToBytes((node.textContent || "").trim())]).stream().pipeThrough(new window.DecompressionStream("deflate"));
    loading = new window.Response(stream).text().then(function (txt) {
      var blob = JSON.parse(txt);
      if (!blobSupported(blob)) throw new Error("unsupported");
      state.blob = blob;
      blob.chroms.forEach(function (c) { state.byChrom[c.c] = c; });
      return blob;
    });
    loading.catch(function () { loading = null; });
    return loading;
  }

  // --- ring overlay ----------------------------------------------------------------------------
  hits.setAttribute("viewBox", "0 0 " + G.width + " " + G.height);
  selLayer = el("g", { "class": "circos-zoom-sel" }, hits);
  var hitPaths = Z.sectors.map(function (sec, i) {
    var p = el("path", { "class": "circos-zoom-hit", d: annularPath(G, Number(sec[1]), Number(sec[2]), G.r_inner, G.r_outer),
                         role: "button", tabindex: "0", "aria-label": "Show " + sec[0] + " in the zoom panel",
                         "data-chrom": sec[0], "data-index": String(i) }, hits);
    el("title", {}, p).textContent = sec[0] + ": click to zoom in, or drag along the ring to choose a region";
    p.addEventListener("keydown", function (ev) {
      if (ev.key === "Enter" || ev.key === " ") { ev.preventDefault(); openChrom(sec[0]); }
    });
    return p;
  });

  function dragging(on) { document.documentElement.classList.toggle("gz-dragging", !!on); }

  // One drag at a time, keyed on its pointer; a touch is only ever a tap on the whole chromosome
  var drag = null;
  hits.addEventListener("pointerdown", function (ev) {
    var target = ev.target && ev.target.closest ? ev.target.closest(".circos-zoom-hit") : null;
    if (drag || !target || (ev.pointerType !== "touch" && ev.button !== 0)) return;
    var q = svgPoint(hits, ev);
    if (!q) return;
    var at = ringPoint(G, Z.sectors, q.x, q.y) || ringPoint(G, Z.sectors, q.x, q.y, Number(target.getAttribute("data-index")));
    if (!at) return;
    drag = { id: ev.pointerId, touch: ev.pointerType === "touch", i: at.index, a: at.pos, b: null,
             cx: ev.clientX, cy: ev.clientY, moved: false, node: target };
    if (drag.touch) return;
    try { target.setPointerCapture(ev.pointerId); } catch (err) { /* capture is a nicety */ }
    dragging(true);
    ev.preventDefault();
  });
  function endDrag(ev, commit) {
    var d = drag;
    drag = null;
    dragging(false);
    try { d.node.releasePointerCapture(d.id); } catch (err) { /* already released */ }
    if (!commit) { paintRing(state.view); return; }
    var chrom = Z.sectors[d.i][0];
    if (d.touch || !d.moved || d.b === null) { openChrom(chrom); return; }
    var r = brushToRange(Number(Z.sectors[d.i][4]), d.a, d.b, MIN_SPAN);
    open({ chrom: chrom, start: r.start, end: r.end });
  }
  hits.addEventListener("pointermove", function (ev) {
    if (!drag || ev.pointerId !== drag.id) return;
    if (drag.touch) return;
    // The button went up where no pointerup reached us
    if (ev.buttons === 0) { endDrag(ev, true); return; }
    if (!drag.moved && Math.abs(ev.clientX - drag.cx) + Math.abs(ev.clientY - drag.cy) < DRAG_PX) return;
    drag.moved = true;
    var q = svgPoint(hits, ev), at = q ? ringPoint(G, Z.sectors, q.x, q.y, drag.i) : null;
    if (!at) return;
    drag.b = at.pos;
    paintRing({ chrom: at.chrom, start: Math.min(drag.a, drag.b), end: Math.max(drag.a, drag.b) }, true);
  });
  // A touch the browser took for a scroll ends in pointercancel; one that reaches pointerup is a tap
  hits.addEventListener("pointerup", function (ev) { if (drag && ev.pointerId === drag.id) endDrag(ev, true); });
  ["pointercancel", "lostpointercapture"].forEach(function (type) {
    hits.addEventListener(type, function (ev) { if (drag && ev.pointerId === drag.id) endDrag(ev, false); });
  });

  function paintRing(view, brushing) {
    while (selLayer.firstChild) selLayer.removeChild(selLayer.firstChild);
    if (!view) return;
    var i = sectorIndex(view.chrom);
    if (i < 0) return;
    var sec = Z.sectors[i];
    el("path", { "class": "circos-zoom-open", d: annularPath(G, Number(sec[1]), Number(sec[2]), G.r_inner, G.r_outer) }, selLayer);
    var x0 = Number(sec[3]), x1 = Number(sec[4]);
    if (brushing || view.start > x0 || view.end < x1) {
      var a0 = posToTheta(sec, clamp(view.start, x0, x1)), a1 = posToTheta(sec, clamp(view.end, x0, x1));
      if (a0 - a1 < 0.25) { var m = (a0 + a1) / 2; a0 = m + 0.125; a1 = m - 0.125; }
      el("path", { "class": "circos-zoom-region" + (brushing ? " is-brushing" : ""), d: annularPath(G, a0, a1, G.r_inner, G.r_outer) }, selLayer);
    }
  }

  // --- panel -----------------------------------------------------------------------------------
  function button(parent, label, title, fn) {
    var b = h("button", "gz-panel__btn", parent, label);
    b.type = "button"; b.title = title;
    b.addEventListener("click", fn);
    return b;
  }
  function skeleton() {
    panel.textContent = "";
    var head = h("div", "gz-panel__head", panel);
    ui = { title: h("h4", "gz-panel__title", head) };
    ui.title.setAttribute("tabindex", "-1");
    ui.title.setAttribute("aria-live", "polite");
    var ctl = h("div", "gz-panel__controls", head);
    ui.prev = button(ctl, "◀ previous", "Previous chromosome", function () { step(-1); });
    ui.next = button(ctl, "next ▶", "Next chromosome", function () { step(1); });
    ui.zin = button(ctl, "zoom in", "Zoom in ×2 around the centre", function () {
      var c = current();
      if (c) open(zoomIn(state.view, c.len));
    });
    ui.out = button(ctl, "zoom out", "Zoom out ×2 around the centre", function () {
      var c = current();
      if (c) open(zoomOut(state.view, c.len));
    });
    ui.whole = button(ctl, "whole chromosome", "Show the whole chromosome", function () { if (state.view) openChrom(state.view.chrom); });
    button(ctl, "close", "Close the zoom panel", close);
    ui.msg = h("p", "gz-panel__msg", panel);
    ui.msg.setAttribute("aria-live", "polite");
    ui.fig = h("div", "gz-panel__figure", panel);
    ui.hint = h("p", "gz-panel__hint", panel, "Drag across the tracks to zoom into a region; hover for details.");
    ui.notes = h("div", "gz-panel__notes", panel);
    ui.fig.addEventListener("click", function (ev) {
      var j = ev.target && ev.target.closest ? ev.target.closest("[data-jump]") : null;
      if (j) jumpTo(j.getAttribute("data-jump"));
    });
    ui.fig.addEventListener("keydown", function (ev) {
      var j = ev.target && ev.target.closest ? ev.target.closest("[data-jump]") : null;
      if (j && (ev.key === "Enter" || ev.key === " ")) { ev.preventDefault(); jumpTo(j.getAttribute("data-jump")); }
    });
    ui.fig.addEventListener("pointerdown", startBrush);
  }
  function current() { return state.view ? state.byChrom[state.view.chrom] || null : null; }
  function emphasis() {
    var D = window.CIRCOS_DRIVERS, cd = window.circosDrivers, kf = window.keyFindings, out = {};
    if (!D || !cd || !kf) return out;
    cd.circosDriverLabels(D.rows, D.anchors, state.panels, kf.kfRowMatches, !!window.SV_SHOW_RESCUED)
      .forEach(function (g) { out[String(g.gene).toUpperCase()] = g.tier; });
    return out;
  }
  function geneFilter() {
    var st = state.panels || {}, lists = null;
    if (!st.all) lists = (st.panels || []).map(function (p) { return state.blob.lists.indexOf(p); }).filter(function (i) { return i >= 0; });
    return { lists: lists, custom: st.customGenes || [], emph: emphasis() };
  }
  // Focus left in the panel on a node a redraw replaced or disabled goes to the title, not to the page
  function keepFocus(was) {
    var f = document.activeElement;
    if (was && (!f || !panel.contains(f) || f.disabled)) ui.title.focus();
  }
  function redraw() {
    var c = current();
    if (!ui || !c) return;
    if (brush) endBrush(false);
    var f = document.activeElement, was = !!f && f !== ui.title && panel.contains(f);
    var v = state.view, width = Math.max(640, Math.floor(ui.fig.clientWidth || 1000));
    var res = renderSvg(c, v, { width: width, tracks: state.blob.tracks, cn: state.blob.cn, filter: geneFilter(),
                                chroms: Object.keys(state.byChrom) });
    ui.fig.innerHTML = res.svg;
    ui.plot = res.plot;
    var whole = v.start <= 0 && v.end >= c.len;
    var title = viewTitle(c.c, v.start, v.end, c.len);
    if (ui.title.textContent !== title) ui.title.textContent = title;
    var i = sectorIndex(v.chrom);
    ui.prev.disabled = i <= 0;
    ui.next.disabled = i < 0 || i >= Z.sectors.length - 1;
    ui.zin.disabled = v.end - v.start <= Math.min(MIN_SPAN, c.len);
    ui.out.disabled = whole;
    ui.whole.disabled = whole;
    ui.notes.textContent = "";
    var un = unplacedGenes(state.blob.chroms, (state.panels || {}).customGenes);
    viewNotes(c, v, { tracks: state.blob.tracks, cn: zoomCn(state.blob.cn, Z.cn), unplaced: un }).forEach(function (n) { h("p", null, ui.notes, n); });
    keepFocus(was);
  }
  // The panel sits under a tall figure: bring it into view when it opens, or when it is off screen
  function reveal() {
    if (!state.reveal) return;
    state.reveal = false;
    if (typeof panel.scrollIntoView === "function") panel.scrollIntoView({ block: "nearest" });
  }
  function offScreen() {
    if (typeof panel.getBoundingClientRect !== "function") return false;
    var r = panel.getBoundingClientRect(), vh = window.innerHeight || document.documentElement.clientHeight || 0;
    return r.bottom <= 0 || r.top >= vh;
  }
  function message(text) {
    ui.msg.textContent = text;
    ui.fig.textContent = "";
    ui.plot = null;
    reveal();
  }
  function open(view) {
    if (!ui) skeleton();
    var token = ++state.token;
    if (panel.hidden || offScreen()) state.reveal = true;
    panel.hidden = false;
    state.view = view;
    paintRing(view);
    if (!canDecompress()) { message("The zoom needs a newer browser (one with DecompressionStream)."); return; }
    if (!state.blob) ui.msg.textContent = "Loading…";
    loadBlob().then(function () {
      if (token !== state.token) return;
      var c = state.byChrom[view.chrom];
      if (!c) { message("There is no data for " + view.chrom + "."); return; }
      // Opened before the blob was read: the sector's x-range stood in for the length
      if (view.whole) { view.start = 0; view.end = c.len; }
      ui.msg.textContent = "";
      redraw();
      reveal();
    }).catch(function (err) {
      if (token !== state.token) return;
      message(err && err.message === "unsupported" ? "This zoom cannot be drawn by this version of the report." : "The zoom data could not be read.");
    });
  }
  function openChrom(chrom) {
    var i = sectorIndex(chrom);
    if (i < 0) return;
    var c = state.byChrom[chrom], v = wholeChrom(chrom, c ? c.len : Number(Z.sectors[i][4]));
    v.whole = true;
    open(v);
  }
  function step(d) {
    if (!state.view) return;
    var i = sectorIndex(state.view.chrom) + d;
    if (i >= 0 && i < Z.sectors.length) openChrom(Z.sectors[i][0]);
  }
  function jumpTo(spec) {
    var m = /^(.*):(\d+)$/.exec(spec || "");
    if (!m || !state.view) return;
    var c = state.byChrom[m[1]];
    if (!c) return;
    var pos = Number(m[2]), r = fitRange(c.len, pos, state.view.end - state.view.start);
    open({ chrom: m[1], start: r.start, end: r.end, mark: pos });
  }
  function close() {
    var i = state.view ? sectorIndex(state.view.chrom) : -1;
    if (brush) endBrush(false);
    state.view = null; state.token++; state.reveal = false;
    panel.hidden = true;
    paintRing(null);
    if (i >= 0 && typeof hitPaths[i].focus === "function") hitPaths[i].focus();
  }

  // Drag across the panel to zoom into the range: mouse and pen only (touch scrolls; the zoom buttons cover it)
  var brush = null;
  function endBrush(commit) {
    var b = brush;
    brush = null;
    dragging(false);
    document.removeEventListener("pointermove", brushMove);
    document.removeEventListener("pointerup", brushUp);
    document.removeEventListener("pointercancel", brushCancel);
    if (b.rect && b.rect.parentNode) b.rect.parentNode.removeChild(b.rect);
    if (!state.view || state.view.chrom !== b.chrom) return;
    if (!commit || !b.moved || b.last === undefined) { paintRing(state.view); return; }
    var r = brushToRange(b.len, b.toPos(b.x), b.toPos(b.last), MIN_SPAN);
    open({ chrom: b.chrom, start: r.start, end: r.end });
  }
  function brushMove(ev) {
    if (!brush || ev.pointerId !== brush.id) return;
    if (!state.view || !brush.svg.isConnected) { endBrush(false); return; }
    if (ev.buttons === 0) { endBrush(true); return; }
    if (!brush.moved && Math.abs(ev.clientX - brush.cx) < DRAG_PX) return;
    brush.moved = true;
    var q = svgPoint(brush.svg, ev), P = brush.plot;
    if (!q) return;
    if (!brush.rect) brush.rect = el("rect", { "class": "gz-brush", y: P.top, height: P.bottom - P.top }, brush.svg);
    var a = clamp(Math.min(brush.x, q.x), P.x0, P.x1), z = clamp(Math.max(brush.x, q.x), P.x0, P.x1);
    brush.rect.setAttribute("x", a); brush.rect.setAttribute("width", Math.max(0, z - a));
    brush.last = q.x;
    paintRing({ chrom: brush.chrom, start: brush.toPos(a), end: brush.toPos(z) }, true);
  }
  function brushUp(ev) { if (brush && ev.pointerId === brush.id) endBrush(!!state.view && brush.svg.isConnected); }
  function brushCancel(ev) { if (brush && ev.pointerId === brush.id) endBrush(false); }
  function startBrush(ev) {
    if (brush || ev.pointerType === "touch" || ev.button !== 0 || !ui.plot || !state.view) return;
    if (ev.target.closest && ev.target.closest("[data-jump]")) return;
    var svg = ui.fig.querySelector("svg.gz"), c = current();
    if (!svg || !c) return;
    var p0 = svgPoint(svg, ev);
    if (!p0 || p0.y < ui.plot.top - 30 || p0.y > ui.plot.bottom) return;
    var P = ui.plot;
    brush = { id: ev.pointerId, svg: svg, plot: P, chrom: state.view.chrom, len: c.len, x: p0.x, cx: ev.clientX,
              moved: false, rect: null,
              toPos: function (xx) { return P.start + (clamp(xx, P.x0, P.x1) - P.x0) / (P.x1 - P.x0) * (P.end - P.start); } };
    ev.preventDefault();
    dragging(true);
    document.addEventListener("pointermove", brushMove);
    document.addEventListener("pointerup", brushUp);
    document.addEventListener("pointercancel", brushCancel);
  }

  window.genomeZoom.open = open;
  window.genomeZoom.close = close;
  if (typeof window.registerPanelListener === "function")
    window.registerPanelListener(function (s) { if (s) { state.panels = s; if (state.view && state.blob) redraw(); } });
  document.addEventListener("sv-rescue-change", function () { if (state.view && state.blob) redraw(); });
  window.addEventListener("resize", function () {
    clearTimeout(resizeTimer);
    resizeTimer = setTimeout(function () { if (state.view && state.blob) redraw(); }, 150);
  });
})();
