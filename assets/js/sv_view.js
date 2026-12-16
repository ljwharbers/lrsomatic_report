// SV read views: the reads behind a row of the SV table, drawn in the manner of JBrowse 2's SV
// visualisation: linked long reads (a read's alignments on one row, joined where the read jumps),
// per-read arcs, coverage, the call as a line with feet, and a breakpoint split view (one panel per
// breakpoint) when the two ends are far apart or on different chromosomes.
//
// Inlined at the end of templates/per_sample.qmd; reads what R/sv_view.R emits:
//   window.SV_VIEW_META   {v, window, maxReads, hasNormal, minIndel, minClip, fields}
//   window.SV_VIEW_INDEX  {svId: [counts named by META.fields]}
//   window.SV_VIEW_GENES  {source, tx: {id: [gene, strand, txStart, txEnd, cdsStart, cdsEnd, [starts], [ends], choice]},
//                          by: {"svId#panel": [ids]}} | null
//   #sv-view-data         inert JSON {svId: base64 of zlib-deflated blob JSON}
//   #sv-view-panel        the host <section> under #sv-table
// A blob is {v, id, kind: "linear" | "split", call: {t, cls, len, a: [panel, off, orient], b},
//            panels: [{c, s, e}], t: sample, n: sample | null};
// sample = {n, m, sup, ref, cov: [[depth per bin] per panel], a: [arc], r: [read]}
//   arc  = [panelA, offA, panelB, offB, class, reads, supports, insLen?]  (panelB -1: other end not in view)
//   read = [hp, class, supports, [seg], [junction], [indel]]
//   seg  = [panel, start, end, flags]   flags 1 reverse, 2 / 4 clipped left / right, 8 / 16 runs past the
//                                       panel's left / right edge, 32 low MAPQ
//   junction = [from, to, class, supports]  indexes into the read's segs, in read order (-1: not in view)
//   indel = [seg, 0 deletion | 1 insertion, offset (negative: starts left of the panel), length, supports]
// Classes: 0 none, 1 deletion-type, 2 insertion, 3 duplication-type, 4 / 5 the two inversion junctions,
// 6 other chromosome. Support and class are decided in R and never re-derived here.
//
// renderSvg() returns the drawing as a string, on purpose: the same function runs under node
// (bin/sv_view_png.js, tests/js/test-sv-view.js), where there is no DOM. The SVG carries classes
// only; every colour is a token in assets/styles/_sv_view.scss.
(function () {
  "use strict";

  var CLS_KEY = ["none", "del", "ins", "dup", "invl", "invr", "tra"];
  var CLS_LABEL = ["no SV evidence", "deletion-type", "insertion", "duplication-type",
                   "inversion junction (ends kept on the left)", "inversion junction (ends kept on the right)",
                   "other chromosome"];
  var COLOUR_BY = [["evidence", "SV evidence"], ["strand", "strand"], ["hp", "haplotype"]];
  var GROUP_BY = [["evidence", "evidence"], ["hp", "haplotype"]];
  var DEFAULT_FIELDS = ["status", "t_sup", "t_ref", "n_sup", "n_ref", "blob"];
  var ML = 78, MR = 12, GAP = 40;      // left gutter, right margin, gap between split panels
  var ROW = 7, ROW_GAP = 2;            // read lane height and spacing
  var COV_H = 36, ARC_H = 54, CALL_H = 30, GENE_LANE = 20, MAX_GENE_LANES = 3;

  function num(x) { return x === null || x === undefined || x === "" || isNaN(Number(x)) ? null : Number(x); }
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
  function nReads(k) { return fmtInt(k) + (k === 1 ? " read" : " reads"); }
  function tw(s, size) { return String(s).length * size * 0.56; }

  function indexEntry(arr, fields) {
    if (!arr) return null;
    var f = fields || DEFAULT_FIELDS, e = {};
    for (var i = 0; i < f.length; i++) e[f[i]] = num(arr[i]);
    return e;
  }

  // The table's `reads` cell: supporting reads over supporting + reference, tumour then normal.
  // A failed extraction is "n/a", never 0
  function fmtCell(e, hasNormal) {
    if (!e) return { html: "", text: "", sort: -1 };
    if (e.status === 0 || e.t_sup === null) return { html: '<span class="svv-cell svv-cell--na" title="The reads could not be extracted for this row">n/a</span>', text: "n/a", sort: -1 };
    var part = function (label, sup, ref) { return label + " " + sup + "/" + (sup + (ref || 0)); };
    var text = part("T", e.t_sup, e.t_ref);
    if (hasNormal !== false && e.n_sup !== null) text += " · " + part("N", e.n_sup, e.n_ref);
    var tip = "Reads supporting the call / reads supporting it or aligned straight across a breakpoint" +
              (e.blob ? "" : "; the view itself is not embedded");
    return { html: '<span class="svv-cell' + (e.blob ? "" : " svv-cell--nodraw") + '" title="' + esc(tip) + '">' + esc(text) + "</span>",
             text: text, sort: e.t_sup };
  }

  // --- geometry --------------------------------------------------------------------------------

  // Panels side by side; x(k, off) maps an offset from a panel's start to pixels
  function layoutPanels(blob, width) {
    var n = blob.panels.length, usable = width - ML - MR - GAP * (n - 1), pw = usable / n;
    var panels = blob.panels.map(function (p, k) {
      var len = p.e - p.s + 1, x0 = ML + k * (pw + GAP);
      return { k: k, c: p.c, s: p.s, e: p.e, len: len, x0: x0, x1: x0 + pw, px: pw / len };
    });
    return { panels: panels, x: function (k, off) { var p = panels[k]; return p.x0 + off * p.px; } };
  }

  // A "nice" tick step giving about `target` ticks over `len` bases
  function tickStep(len, target) {
    var raw = len / target, mag = Math.pow(10, Math.floor(Math.log(raw) / Math.LN10)), f = raw / mag;
    return (f < 1.5 ? 1 : f < 3.5 ? 2 : f < 7.5 ? 5 : 10) * mag;
  }

  // Lanes of one read: a segment that overlaps an earlier one of the same read in x (a fold-back, a
  // duplication's second copy) drops to the next lane
  function readLanes(segs, L) {
    var lanes = [], out = [];
    segs.forEach(function (s) {
      var a = L.x(s[0], s[1]), b = L.x(s[0], s[2] + 1), l = 0;
      for (;; l++) {
        if (!lanes[l]) { lanes[l] = []; break; }
        if (!lanes[l].some(function (q) { return a < q[1] + 1 && b > q[0] - 1; })) break;
      }
      lanes[l].push([a, b]);
      out.push({ a: a, b: b, lane: l, rev: (s[3] & 1) === 1, flags: s[3], k: s[0] });
    });
    return { segs: out, n: lanes.length || 1 };
  }

  function colourClass(rd, seg, first, colourBy) {
    if (colourBy === "strand") return seg.rev ? "svv-rev" : "svv-fwd";
    if (colourBy === "hp") return "svv-hp" + (rd[0] === 1 || rd[0] === 2 ? rd[0] : 0);
    var c = "svv-c" + rd[1];
    // An inversion read's segment on the other strand than its first: JBrowse's "inverted split read"
    if ((rd[1] === 4 || rd[1] === 5) && first && seg.rev !== first.rev) c += " svv-flip";
    return c;
  }

  function groupOf(rd, groupBy) {
    if (groupBy === "hp") return rd[0] === 1 ? 0 : rd[0] === 2 ? 1 : 2;
    return rd[2] ? 0 : rd[1] > 0 ? 1 : 2;
  }
  var GROUP_LABEL = { evidence: ["supporting", "other SV", "no SV"], hp: ["HP1", "HP2", "untagged"] };

  // Reads in drawing order with their group; R already sorted supporting first, then by class and position
  function orderReads(sample, opts) {
    var rs = (sample && sample.r) || [];
    if (opts.filter === "sv") rs = rs.filter(function (r) { return r[2] || r[1] > 0; });
    var g = opts.groupBy === "hp" ? "hp" : "evidence";
    return rs.map(function (r, i) { return { r: r, g: groupOf(r, g), i: i }; })
             .sort(function (a, b) { return a.g - b.g || a.i - b.i; });
  }

  function readTitle(rd) {
    var parts = [rd[2] ? "supports the call" : rd[1] > 0 ? "other SV evidence" : "no SV evidence"];
    if (rd[1] > 0) parts.push(CLS_LABEL[rd[1]]);
    if (rd[0] === 1 || rd[0] === 2) parts.push("HP" + rd[0]);
    parts.push(rd[3].length + (rd[3].length === 1 ? " alignment" : " alignments") + " in view");
    (rd[5] || []).forEach(function (d) { parts.push((d[1] ? "insertion " : "deletion ") + fmtBp(d[3])); });
    return parts.join(" · ");
  }

  function callLabel(call) {
    var t = call.t || "SV", size = call.len ? " " + fmtBp(call.len) : "";
    if (call.cls && call.cls !== call.t) return call.cls + size;
    return t + size;
  }

  // Which classes a drawing uses, for the legend
  function classesUsed(samples) {
    var used = {};
    samples.forEach(function (s) {
      if (!s) return;
      (s.r || []).forEach(function (r) { used[r[1]] = true; });
      (s.a || []).forEach(function (a) { used[a[4]] = true; });
    });
    return used;
  }

  function legendItems(opts, used, hasFlip) {
    var items = [];
    if (opts.colourBy === "strand") {
      items.push(["svv-fwd", "forward strand"], ["svv-rev", "reverse strand"]);
    } else if (opts.colourBy === "hp") {
      items.push(["svv-hp1", "haplotype 1"], ["svv-hp2", "haplotype 2"], ["svv-hp0", "untagged"]);
    } else {
      for (var c = 0; c < CLS_LABEL.length; c++) if (c === 0 || used[c]) items.push(["svv-c" + c, CLS_LABEL[c]]);
      if (hasFlip) items.push(["svv-c4 svv-flip", "segment on the other strand"]);
    }
    items.push(["svv-clip", "clipped end"], ["svv-ins", "insertion in the read"], ["svv-call-sw", "the call (feet on the kept side)"]);
    return items;
  }

  // --- drawing ---------------------------------------------------------------------------------

  // opts: {width, colourBy, groupBy, filter: "all" | "sv", showNormal, title, genes: SV_VIEW_GENES, css, facts}
  function renderSvg(blob, opts) {
    opts = opts || {};
    var W = opts.width || 1000, L = layoutPanels(blob, W), o = [], y = 0;
    var colourBy = opts.colourBy || "evidence";
    var samples = [["Tumour", blob.t]];
    if (blob.n && opts.showNormal !== false) samples.push(["Normal", blob.n]);
    var text = function (x, yy, s, cls, anchor) {
      return '<text x="' + r1(x) + '" y="' + r1(yy) + '" class="svv-t' + (cls ? " " + cls : "") + '"' +
             (anchor ? ' text-anchor="' + anchor + '"' : "") + ">" + esc(s) + "</text>";
    };
    var gutter = function (yy, s) { o.push(text(ML - 8, yy, s, "svv-t--dim", "end")); };

    // Title
    if (opts.title) {
      var call = blob.call, ends = [call.a, call.b].filter(Boolean).map(function (e) {
        var p = blob.panels[e[0]]; return p ? p.c + ":" + fmtInt(p.s + e[1]) : "";
      }).filter(function (s, i, all) { return s && all.indexOf(s) === i; });
      o.push(text(ML, y + 15, blob.id + " · " + callLabel(call), "svv-t--title"));
      o.push(text(ML, y + 30, ends.join("  ↔  ") + (blob.kind === "split" ? "   ·   breakpoint split view" : "   ·   linear view"), "svv-t--dim"));
      y += 40;
    }

    // Panel header and ruler
    L.panels.forEach(function (p) {
      o.push(text((p.x0 + p.x1) / 2, y + 11, p.c + ":" + fmtInt(p.s) + "–" + fmtInt(p.e) + " (" + fmtBp(p.len) + ")", "svv-t--head", "middle"));
      var ry = y + 28, step = tickStep(p.len, 5), t0 = Math.ceil(p.s / step) * step;
      o.push('<line class="svv-axis" x1="' + r1(p.x0) + '" x2="' + r1(p.x1) + '" y1="' + ry + '" y2="' + ry + '"/>');
      for (var t = t0; t <= p.e; t += step) {
        var tx = p.x0 + (t - p.s) * p.px;
        o.push('<line class="svv-axis" x1="' + r1(tx) + '" x2="' + r1(tx) + '" y1="' + (ry - 4) + '" y2="' + ry + '"/>');
        if (tx - p.x0 > 28 && p.x1 - tx > 28) o.push(text(tx, ry - 6, fmtInt(t), "svv-t--tick", "middle"));
      }
    });
    y += 34;
    var tracksTop = y;

    // The call: a line with a foot on the side each end keeps
    var cy0 = y + 14, cy1 = y + CALL_H - 4, c = blob.call;
    var endX = function (e) { return e && e[0] >= 0 ? L.x(e[0], e[1]) : null; };
    var xa = endX(c.a), xb = endX(c.b), FOOT = 12;
    var foot = function (x, orient) {
      var d = "M" + r1(x) + " " + cy0 + "V" + cy1;
      if (orient === 1 || orient === -1) d += "h" + (orient === 1 ? -FOOT : FOOT);
      return d;
    };
    gutter(cy1, "call");
    // An insertion is one site, whatever the caller wrote as its END
    if (c.t === "INS" && xa !== null) xb = null;
    if (xa !== null && xb !== null) {
      var joined = c.a[0] === c.b[0];
      o.push('<path class="svv-call' + (joined ? "" : " svv-call--gap") + '" d="M' + r1(xa) + " " + cy0 + "H" + r1(xb) + '"/>');
      o.push('<path class="svv-call" d="' + foot(xa, c.a[2]) + foot(xb, c.b[2]) + '"/>');
      o.push(text((xa + xb) / 2, cy0 - 4, callLabel(c), "svv-t--call", "middle"));
    } else if (xa !== null) {
      if (c.t === "INS") {
        o.push('<path class="svv-call svv-call--fill" d="M' + r1(xa - 5) + " " + cy0 + "h10l-5 " + (cy1 - cy0) + 'z"/>');
      } else {
        o.push('<path class="svv-call" d="' + foot(xa, c.a[2]) + '"/>');
      }
      o.push(text(xa + 9, cy0 + 4, callLabel(c), "svv-t--call"));
    }
    y += CALL_H;

    // Genes
    var G = opts.genes, anyGene = false, laneRows = 0, geneOut = [];
    L.panels.forEach(function (p) {
      var ids = G && G.by && G.by[blob.id + "#" + p.k] || [], lanes = [];
      ids.forEach(function (id) {
        var m = G.tx[id];
        if (!m) return;
        var s = Math.max(m[2], p.s), e = Math.min(m[3], p.e);
        if (e < s) return;
        var x0 = p.x0 + (s - p.s) * p.px, x1 = p.x0 + (e - p.s + 1) * p.px;
        var label = m[0] + (m[1] < 0 ? " ←" : " →"), lx1 = Math.max(x1, x0 + tw(label, 10) + 4), l = 0;
        for (; l < MAX_GENE_LANES; l++) {
          if (!lanes[l]) { lanes[l] = []; break; }
          if (!lanes[l].some(function (q) { return x0 < q[1] + 6 && lx1 > q[0] - 6; })) break;
        }
        if (l >= MAX_GENE_LANES) return;
        lanes[l].push([x0, lx1]);
        anyGene = true;
        var gy = y + l * GENE_LANE, mid = gy + 14;
        geneOut.push('<g class="svv-gene"><title>' + esc(m[0] + " (" + id + ", " + (m[1] < 0 ? "reverse" : "forward") + " strand)") + "</title>");
        geneOut.push(text(Math.min(x0, p.x1 - tw(label, 10)), gy + 8, label, "svv-t--gene"));
        geneOut.push('<line class="svv-gene-line" x1="' + r1(x0) + '" x2="' + r1(x1) + '" y1="' + mid + '" y2="' + mid + '"/>');
        for (var i = 0; i < m[6].length; i++) {
          var es = Math.max(m[6][i], p.s), ee = Math.min(m[7][i], p.e);
          if (ee < es) continue;
          var box = function (a, b, h) {
            if (b < a) return;
            var bx = p.x0 + (a - p.s) * p.px, bw = Math.max(0.8, (b - a + 1) * p.px);
            geneOut.push('<rect class="svv-gene-exon" x="' + r1(bx) + '" y="' + r1(mid - h / 2) + '" width="' + r1(bw) + '" height="' + h + '"/>');
          };
          if (m[4] === null || m[5] === null) { box(es, ee, 5); continue; }
          box(es, Math.min(ee, m[4] - 1), 5);
          box(Math.max(es, m[4]), Math.min(ee, m[5]), 10);
          box(Math.max(es, m[5] + 1), ee, 5);
        }
        geneOut.push("</g>");
      });
      laneRows = Math.max(laneRows, lanes.length);
    });
    if (anyGene) {
      gutter(y + 17, "genes");
      o.push(geneOut.join(""));
      y += laneRows * GENE_LANE + 4;
    }

    // Samples
    var hasFlip = false, bodyStart = y;
    samples.forEach(function (sm) {
      var label = sm[0], s = sm[1] || { n: 0, m: 0, sup: 0, ref: 0, cov: [], a: [], r: [] };
      y += 6;
      o.push('<line class="svv-rule" x1="' + ML + '" x2="' + (W - MR) + '" y1="' + y + '" y2="' + y + '"/>');
      var listed = orderReads(s, opts);
      o.push(text(ML, y + 14, label, "svv-t--sample"));
      o.push(text(ML + tw(label, 11) + 12, y + 14,
                  nReads(s.sup) + " supporting the call · " + fmtInt(s.ref) + " reference at a breakpoint · " +
                  listed.length + " of " + nReads(s.n) + " in view listed", "svv-t--dim"));
      y += 20;

      // Coverage
      var cmax = 1;
      (s.cov || []).forEach(function (bins) { bins.forEach(function (d) { if (d > cmax) cmax = d; }); });
      gutter(y + 10, "coverage");
      gutter(y + 22, "0–" + fmtInt(cmax));
      L.panels.forEach(function (p) {
        var bins = (s.cov || [])[p.k] || [];
        if (!bins.length) return;
        var bw = (p.x1 - p.x0) / bins.length, base = y + COV_H, d = "M" + r1(p.x0) + " " + base;
        bins.forEach(function (v, i) {
          var hh = r1(base - (COV_H - 2) * v / cmax);
          d += "L" + r1(p.x0 + i * bw) + " " + hh + "H" + r1(p.x0 + (i + 1) * bw);
        });
        o.push('<path class="svv-cov" d="' + d + "V" + base + 'z"/>');
      });
      y += COV_H + 4;

      // Read connections: one arc per junction, thicker the more reads share it
      gutter(y + ARC_H / 2 + 3, "junctions");
      var base = y + ARC_H, arcs = (s.a || []).slice().sort(function (a, b) { return a[6] - b[6] || a[5] - b[5]; });
      o.push('<line class="svv-axis svv-axis--faint" x1="' + ML + '" x2="' + (W - MR) + '" y1="' + base + '" y2="' + base + '"/>');
      arcs.forEach(function (a) {
        var x0 = L.x(a[0], a[1]), sw = r1(Math.min(4.5, 1 + Math.log(a[5]) / Math.LN2 * 0.6));
        var cls = "svv-arc svv-l" + a[4] + (a[6] ? " svv-arc--sup" : " svv-arc--other");
        var tip = "<title>" + esc(nReads(a[5]) + " · " + CLS_LABEL[a[4]] + (a[6] ? " · supports the call" : "") +
                                  (a[7] ? " · about " + fmtBp(a[7]) + " inserted" : "")) + "</title>";
        var d;
        if (a[2] < 0) {
          d = "M" + r1(x0) + " " + base + "V" + (y + 8) + "m-3 4l3 -4l3 4";
          cls += " svv-arc--out";
        } else if (a[4] === 2 && a[0] === a[2] && a[1] === a[3]) {
          d = "M" + r1(x0) + " " + base + "V" + (base - 16) + "m-4 -6h8l-4 6z";
          cls += " svv-arc--ins";
        } else {
          var x1 = L.x(a[2], a[3]);
          if (a[0] === a[2]) {
            var h = Math.max(8, Math.min(ARC_H - 6, Math.abs(x1 - x0) * 0.4));
            d = "M" + r1(x0) + " " + base + "Q" + r1((x0 + x1) / 2) + " " + r1(base - 2 * h) + " " + r1(x1) + " " + base;
          } else {
            var top = r1(base - (ARC_H - 6) / 0.75);
            d = "M" + r1(x0) + " " + base + "C" + r1(x0) + " " + top + " " + r1(x1) + " " + top + " " + r1(x1) + " " + base;
          }
        }
        o.push('<path class="' + cls + '" stroke-width="' + sw + '" d="' + d + '">' + tip + "</path>");
      });
      y += ARC_H + 6;

      // Reads
      if (!listed.length) {
        o.push(text(ML, y + 10, s.n ? "No read with SV evidence is listed." : "No reads over this view.", "svv-t--dim"));
        y += 16;
      }
      // Rows: reads of one group share a row where they do not overlap (a read with a fold-back keeps rows to itself)
      var lastG = -1, glabels = GROUP_LABEL[opts.groupBy === "hp" ? "hp" : "evidence"], rows = [], gTop = y;
      listed.forEach(function (it) {
        var rd = it.r, lay = readLanes(rd[3], L), hgt = lay.n * (ROW + ROW_GAP);
        if (it.g !== lastG) {
          y = gTop + rows.length * (ROW + ROW_GAP) + (lastG >= 0 ? 4 : 0);
          gTop = y; rows = [];
          o.push(text(ML - 8, y + ROW, glabels[it.g], "svv-t--group", "end"));
          lastG = it.g;
        }
        var xa0 = Infinity, xb0 = -Infinity;
        lay.segs.forEach(function (sg) { xa0 = Math.min(xa0, sg.a); xb0 = Math.max(xb0, sg.b); });
        xa0 -= 12; xb0 += 12;
        var r = 0;
        if (lay.n > 1) r = rows.length;
        else for (; r < rows.length; r++) if (!rows[r].some(function (q) { return xa0 < q[1] && xb0 > q[0]; })) break;
        for (var rr = r; rr < r + lay.n; rr++) { if (!rows[rr]) rows[rr] = []; rows[rr].push(lay.n > 1 ? [-Infinity, Infinity] : [xa0, xb0]); }
        y = gTop + r * (ROW + ROW_GAP);
        var ymid = function (sg) { return y + sg.lane * (ROW + ROW_GAP) + ROW / 2; };
        o.push('<g class="svv-row' + (rd[2] ? " svv-row--sup" : "") + '"><title>' + esc(readTitle(rd)) + "</title>");
        var hx = Math.max(ML, xa0 + 10), hw = Math.min(W - MR, xb0 - 10) - hx;
        o.push('<rect class="svv-hit" x="' + r1(hx) + '" y="' + y + '" width="' + r1(Math.max(1, hw)) + '" height="' + (hgt - ROW_GAP) + '"/>');
        if (rd[2]) o.push('<rect class="svv-supmark" x="' + (ML - 5) + '" y="' + y + '" width="3" height="' + hgt + '"/>');
        // Connectors first, so the segments sit on top of their ends
        (rd[4] || []).forEach(function (j) {
          var a = j[0] >= 0 ? lay.segs[j[0]] : null, b = j[1] >= 0 ? lay.segs[j[1]] : null;
          var cls = "svv-link svv-l" + j[2] + (j[3] ? " svv-link--sup" : "");
          if (a && b) {
            var ax = a.rev ? a.a : a.b, bx = b.rev ? b.b : b.a, ay = ymid(a), by = ymid(b);
            var da = a.rev ? -1 : 1, db = b.rev ? -1 : 1, reach = Math.max(8, Math.min(40, Math.abs(bx - ax) * 0.3));
            var straight = a.lane === b.lane && (bx - ax) * da > 0 && da === db;
            o.push('<path class="' + cls + '" d="M' + r1(ax) + " " + r1(ay) +
                   (straight ? "H" + r1(bx)
                             : "C" + r1(ax + da * reach) + " " + r1(ay) + " " + r1(bx - db * reach) + " " + r1(by) + " " + r1(bx) + " " + r1(by)) + '"/>');
          } else if (a || b) {
            var sg = a || b, out = a ? (a.rev ? -1 : 1) : (b.rev ? 1 : -1), ex = out > 0 ? sg.b : sg.a;
            o.push('<path class="' + cls + ' svv-link--out" d="M' + r1(ex) + " " + r1(ymid(sg)) + "h" + (out * 7) + '"/>');
            o.push('<circle class="svv-dot svv-l' + j[2] + '" cx="' + r1(ex + out * 8.5) + '" cy="' + r1(ymid(sg)) + '" r="1.6"/>');
          }
        });
        lay.segs.forEach(function (sg) {
          var yy = y + sg.lane * (ROW + ROW_GAP), w = sg.b - sg.a, tip = Math.min(3, w / 2);
          var cls = "svv-seg " + colourClass(rd, sg, lay.segs[0], colourBy) + (sg.flags & 32 ? " svv-lowq" : "");
          if (cls.indexOf("svv-flip") >= 0) hasFlip = true;
          var pl = sg.rev && !(sg.flags & 8) ? tip : 0, pr = !sg.rev && !(sg.flags & 16) ? tip : 0;
          o.push('<path class="' + cls + '" d="M' + r1(sg.a + pl) + " " + yy + "H" + r1(sg.b - pr) +
                 (pr ? "L" + r1(sg.b) + " " + r1(yy + ROW / 2) + "L" + r1(sg.b - pr) + " " + (yy + ROW) : "V" + (yy + ROW)) +
                 "H" + r1(sg.a + pl) + (pl ? "L" + r1(sg.a) + " " + r1(yy + ROW / 2) : "") + 'z"/>');
          if (sg.flags & 2) o.push('<rect class="svv-clip" x="' + r1(sg.a) + '" y="' + (yy - 1) + '" width="2.2" height="' + (ROW + 2) + '"/>');
          if (sg.flags & 4) o.push('<rect class="svv-clip" x="' + r1(sg.b - 2.2) + '" y="' + (yy - 1) + '" width="2.2" height="' + (ROW + 2) + '"/>');
        });
        (rd[5] || []).forEach(function (d) {
          var sg = lay.segs[d[0]];
          if (!sg) return;
          var yy = y + sg.lane * (ROW + ROW_GAP), dx = L.x(sg.k, d[2]);
          if (d[1]) {
            o.push('<rect class="svv-ins" x="' + r1(dx - 1.2) + '" y="' + (yy - 1.5) + '" width="2.4" height="' + (ROW + 3) + '"/>');
          } else {
            // Clipped to the panel on both sides: a deletion may start before it and end after it
            var pp = L.panels[sg.k], de = Math.min(dx + d[3] * pp.px, pp.x1);
            dx = Math.max(dx, pp.x0);
            var dw = Math.max(1, de - dx);
            o.push('<rect class="svv-gap" x="' + r1(dx) + '" y="' + (yy - 0.5) + '" width="' + r1(dw) + '" height="' + (ROW + 1) + '"/>');
            o.push('<line class="svv-del' + (d[4] ? " svv-del--sup" : "") + '" x1="' + r1(dx) + '" x2="' + r1(dx + dw) + '" y1="' + r1(yy + ROW / 2) + '" y2="' + r1(yy + ROW / 2) + '"/>');
          }
        });
        o.push("</g>");
      });
      y = gTop + rows.length * (ROW + ROW_GAP) + 6;
    });

    // Breakpoint guides through every track
    var guides = [];
    [c.a, c.b].forEach(function (e) {
      var gx = endX(e);
      if (gx !== null) guides.push('<line class="svv-bp" x1="' + r1(gx) + '" x2="' + r1(gx) + '" y1="' + (tracksTop + CALL_H - 4) + '" y2="' + (y - 4) + '"/>');
    });

    // Legend
    var items = legendItems({ colourBy: colourBy }, classesUsed(samples.map(function (x) { return x[1]; })), hasFlip);
    var lx = ML, ly = y + 12, leg = [];
    items.forEach(function (it) {
      var wdt = 16 + tw(it[1], 10) + 14;
      if (lx + wdt > W - MR && lx > ML) { lx = ML; ly += 16; }
      leg.push('<rect class="svv-sw ' + it[0] + '" x="' + r1(lx) + '" y="' + (ly - 8) + '" width="11" height="8"/>');
      leg.push(text(lx + 15, ly, it[1], "svv-t--dim"));
      lx += wdt;
    });
    y = ly + 10;

    var head = '<svg xmlns="http://www.w3.org/2000/svg" class="svv" viewBox="0 0 ' + W + " " + y + '" width="' + W + '" height="' + y +
               '" role="img" aria-label="' + esc("Reads behind " + blob.id) + '">' +
               (opts.css ? "<style>" + opts.css + "</style>" : "") +
               '<rect class="svv-bg" x="0" y="0" width="' + W + '" height="' + y + '"/>';
    // Panel backgrounds under everything, guides over the tracks
    var bgs = L.panels.map(function (p) {
      return '<rect class="svv-panel-bg" x="' + r1(p.x0) + '" y="' + tracksTop + '" width="' + r1(p.x1 - p.x0) + '" height="' + (bodyStart - tracksTop + (ly - 16 - bodyStart)) + '"/>';
    }).join("");
    return { svg: head + bgs + o.join("") + guides.join("") + leg.join("") + "</svg>", width: W, height: y };
  }

  function blobSupported(blob) { return !!blob && typeof blob === "object" && blob.v === 1 && Array.isArray(blob.panels); }

  var api = { renderSvg: renderSvg, layoutPanels: layoutPanels, readLanes: readLanes, orderReads: orderReads,
              legendItems: legendItems, fmtCell: fmtCell, indexEntry: indexEntry, callLabel: callLabel,
              readTitle: readTitle, tickStep: tickStep, fmtBp: fmtBp, fmtInt: fmtInt, blobSupported: blobSupported,
              CLS_LABEL: CLS_LABEL, CLS_KEY: CLS_KEY };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  if (typeof window === "undefined") return;

  // --- table cell ------------------------------------------------------------------------------
  function meta() { return window.SV_VIEW_META || {}; }
  function rowId(row) {
    var cols = window.SV_COLS || {};
    return row && cols.id !== undefined && row[cols.id] !== null && row[cols.id] !== undefined ? String(row[cols.id]) : null;
  }
  function entryFor(id) {
    var idx = window.SV_VIEW_INDEX;
    return idx && id !== null && Object.prototype.hasOwnProperty.call(idx, id) ? indexEntry(idx[id], meta().fields) : null;
  }
  window.svViewCell = function (row, type) {
    var numeric = type === "sort" || type === "type";
    try {
      var f = fmtCell(entryFor(rowId(row)), meta().hasNormal);
      return type === "display" ? f.html : numeric ? f.sort : f.text;
    } catch (err) { return numeric ? -1 : ""; }
  };
  // The view button of the row buttons column (_sv.qmd): {ok, why}, or null before SV_VIEW_INDEX
  // exists. Pure in the row, like svViewCell, since DT renders a cell once per <tr>; the reasons
  // are those openView() prints for the same row
  window.svViewState = function (row) {
    try {
      if (!window.SV_VIEW_INDEX) return null;
      var e = entryFor(rowId(row));
      if (!e) return { ok: false, why: "No reads were extracted for this row" };
      if (e.status === 0) return { ok: false, why: "The reads could not be extracted for this row" };
      if (!e.blob) return { ok: false, why: "The view of this row was left out to keep the report small" };
      return { ok: true, why: "Show the reads and layout of this rearrangement" };
    } catch (err) { return null; }
  };
  if (typeof document === "undefined" || !window.SV_VIEW_INDEX) return;

  // --- DOM -------------------------------------------------------------------------------------
  var state = { id: null, blob: null, token: 0, colourBy: "evidence", groupBy: "evidence", filter: "all", showNormal: true };
  var dataMap = null, cache = {}, ui = null, resizeTimer = null;

  function table() {
    try {
      var $ = window.jQuery, node = window.svTableElem;
      return node && $ && $.fn.dataTable && $.fn.dataTable.isDataTable(node) ? $(node).DataTable() : null;
    } catch (err) { return null; }
  }
  // Selection class and keyboard focusability, re-applied on every draw: Scroller recycles <tr> nodes
  function paintRows() {
    var host = document.getElementById("sv-table"), t = table();
    if (host) host.classList.add("svv-enabled");
    if (!t) return;
    Array.prototype.forEach.call(t.table().body().rows, function (tr) {
      var d = t.row(tr).data();
      if (d) tr.tabIndex = 0;
      tr.classList.toggle("svv-selected", !!d && state.id !== null && rowId(d) === state.id);
    });
  }
  function h(tag, cls, parent, txt) {
    var n = document.createElement(tag);
    if (cls) n.className = cls;
    if (txt !== undefined) n.textContent = txt;
    if (parent) parent.appendChild(n);
    return n;
  }
  function select(parent, label, options, value, onChange) {
    var lab = h("label", "svv-ctl", parent);
    h("span", "svv-ctl__label", lab, label);
    var sel = h("select", "svv-ctl__select", lab);
    options.forEach(function (op) { var e = h("option", null, sel, op[1]); e.value = op[0]; });
    sel.value = value;
    sel.addEventListener("change", function () { onChange(sel.value); redraw(); });
    return sel;
  }
  function tick(parent, label, checked, onChange) {
    var lab = h("label", "svv-ctl svv-ctl--tick", parent), box = h("input", null, lab);
    box.type = "checkbox"; box.checked = checked;
    h("span", "svv-ctl__label", lab, label);
    box.addEventListener("change", function () { onChange(box.checked); redraw(); });
    return lab;
  }
  function skeleton(p) {
    p.textContent = "";
    var head = h("div", "svv-panel__head", p);
    ui = { title: h("h4", "svv-panel__title", head) };
    var close = h("button", "svv-panel__close", head, "Close");
    close.type = "button";
    close.addEventListener("click", function () { closeView(); });
    ui.facts = h("p", "svv-panel__facts", p);
    var ctl = h("div", "svv-panel__controls", p);
    select(ctl, "Colour reads by", COLOUR_BY, state.colourBy, function (v) { state.colourBy = v; });
    select(ctl, "Group reads by", GROUP_BY, state.groupBy, function (v) { state.groupBy = v; });
    tick(ctl, "only reads with SV evidence", state.filter === "sv", function (v) { state.filter = v ? "sv" : "all"; });
    ui.normal = tick(ctl, "show the normal", state.showNormal, function (v) { state.showNormal = v; });
    ui.msg = h("p", "svv-panel__msg", p);
    ui.fig = h("div", "svv-panel__figure", p);
    ui.note = h("p", "svv-panel__note", p,
                "Each row is one read: its alignments in read order, joined where the read jumps. Coverage, arcs and counts use every read over the view; the rows are a sample of them.");
  }
  function b64ToBytes(b64) {
    var bin = atob(b64), out = new Uint8Array(bin.length);
    for (var i = 0; i < bin.length; i++) out[i] = bin.charCodeAt(i);
    return out;
  }
  function canDecompress() { return typeof window.DecompressionStream === "function" && typeof window.Response === "function"; }
  // R's memCompress(type = "gzip") writes a zlib stream, which is DecompressionStream's "deflate"
  function loadBlob(id) {
    if (cache[id]) return Promise.resolve(cache[id]);
    if (!dataMap) {
      var node = document.getElementById("sv-view-data");
      dataMap = node ? JSON.parse(node.textContent || "{}") : {};
    }
    if (!Object.prototype.hasOwnProperty.call(dataMap, id)) return Promise.resolve(null);
    var stream = new Blob([b64ToBytes(dataMap[id])]).stream().pipeThrough(new window.DecompressionStream("deflate"));
    return new window.Response(stream).text().then(function (txt) { cache[id] = JSON.parse(txt); return cache[id]; });
  }
  function redraw() {
    if (!ui || !state.blob) return;
    var width = Math.max(640, Math.floor(ui.fig.clientWidth || 1000));
    ui.normal.hidden = !state.blob.n;
    ui.fig.innerHTML = renderSvg(state.blob, { width: width, colourBy: state.colourBy, groupBy: state.groupBy,
                                               filter: state.filter, showNormal: state.showNormal,
                                               genes: window.SV_VIEW_GENES }).svg;
  }
  function openView(id) {
    var p = document.getElementById("sv-view-panel");
    if (!p) return;
    if (!ui) skeleton(p);
    state.id = id; state.blob = null;
    var token = ++state.token, e = entryFor(id);
    p.hidden = false;
    ui.title.textContent = "Reads behind " + id;
    ui.fig.textContent = "";
    ui.facts.textContent = e ? fmtCell(e, meta().hasNormal).text + " (supporting / supporting + reference)" : "";
    paintRows();
    if (!e) { ui.msg.textContent = "No reads were extracted for this row."; return; }
    if (e.status === 0) { ui.msg.textContent = "The reads could not be extracted for this row (see the note under the table)."; return; }
    if (!e.blob) { ui.msg.textContent = "The view of this row was left out to keep the report small; the counts above still apply."; return; }
    if (!canDecompress()) { ui.msg.textContent = "Drawing the reads needs a newer browser (one with DecompressionStream); the counts above still apply."; return; }
    ui.msg.textContent = "Loading…";
    loadBlob(id).then(function (blob) {
      if (token !== state.token) return;
      if (!blobSupported(blob)) { ui.msg.textContent = "This view cannot be drawn by this version of the report."; return; }
      ui.msg.textContent = "";
      state.blob = blob;
      redraw();
    }).catch(function () { if (token === state.token) ui.msg.textContent = "The view could not be read."; });
  }
  function closeView() {
    var p = document.getElementById("sv-view-panel");
    state.id = null; state.blob = null; state.token++;
    if (p) p.hidden = true;
    paintRows();
  }
  window.svView = { open: openView, close: closeView };

  function activateRow(tr) {
    var t = table(), id = t ? rowId(t.row(tr).data()) : null;
    if (id === null) return;
    if (state.id === id) closeView(); else openView(id);
  }
  // The view button (row buttons column, _sv.qmd) goes through here: the same toggle as a row click
  window.svViewOpenRow = function (tr) {
    if (tr && tr.closest && tr.closest("#sv-table tbody")) activateRow(tr);
  };
  // The row click is shared with the breakend circos' selection (_sv.qmd), which keeps its own state.
  // Clicks on the row's controls (the row buttons, links) are theirs, not the row's
  document.addEventListener("click", function (ev) {
    var tr = ev.target && ev.target.closest ? ev.target.closest("#sv-table tbody tr") : null;
    if (!tr || ev.target.closest("a, button, input, select, textarea, label")) return;
    if (window.getSelection && String(window.getSelection()).length > 0) return;   // drag-selecting text
    activateRow(tr);
  });
  // Only a key on the row itself: Enter or Space on a row button stays that button's
  document.addEventListener("keydown", function (ev) {
    var t = ev.target;
    if (!(t && t.matches && t.matches("#sv-table tbody tr")) || (ev.key !== "Enter" && ev.key !== " ")) return;
    ev.preventDefault();
    activateRow(t);
  });
  if (window.jQuery) {
    window.jQuery(document).on("draw.dt", function (e) { if (e.target === window.svTableElem) paintRows(); });
  }
  window.addEventListener("resize", function () {
    clearTimeout(resizeTimer);
    resizeTimer = setTimeout(redraw, 150);
  });
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", paintRows); else paintRows();
  // A table that drew before svViewOpenRow/svViewState existed has row buttons without the view button
  var t0 = table();
  if (t0) { t0.rows().invalidate(); t0.draw(false); }
})();
