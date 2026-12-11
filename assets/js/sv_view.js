// SV views: for a row of the SV table, a schematic of how the rearrangement joins the genome and,
// when the report carries read evidence, the reads at its breakpoints. Opened by a click on a row of
// #sv-table, drawn into #sv-view-panel under it (templates/sections/_sv.qmd).
//
// Inlined at the end of templates/per_sample.qmd; reads what R/sv_view.R emits:
//   window.SV_COLS          name -> index of the SV table's row arrays (orient_a / orient_b are hidden columns)
//   window.SV_VIEW_GENES    {source, tx: {id: model}, by: {svId: [[ids near A], [ids near B], more]},
//                            dropped: [svIds past the model budget]} | null (no models for this reference)
//   window.SV_VIEW_FUSIONS  {svId: text} | null   HMF's fusion call, quoted, never derived here
//   window.SV_VIEW_META     {v, window, maxReads, hasNormal, tol, fields}     only with read evidence
//   window.SV_VIEW_INDEX    {svId: [counts named by META.fields]}
//   #sv-view-data           inert JSON {svId: base64 of zlib-deflated blob JSON}
// A blob is {v, id, sides: [{c, s, e, bp: [offsets], o: [orientations], k: [1 = end A, 2 = end B]}],
// t: {n, m, r: [segment]}, n: same | null}; segment = [side, start, end (half-open window offsets),
// flags (1 reverse, 2 supplementary, 4 clipped at its left edge, 8 at its right, 16 continues left of
// the window, 32 right), mapq, hp, class (2 supports the junction, 1 runs through a breakpoint
// untouched, 0 other), link (the read's number in this sample: segments of one read share it),
// [offset, length, ...]? (CIGAR insertions > 0 / deletions < 0)]. Classes are decided in R.
// A deletion, duplication or insertion (and a short inversion-type row) has one side with "fr": 1: a
// frame over the whole event, in which the same reads are drawn at their full length, and
// "w": [[start, end], ...], the windows (frame offsets) the reads were collected in. Such a view is one
// panel with the gene models above the reads and the event marked across it (frameTrack()).
//
// Orientation convention (R/parse_severus.R): +1 the retained sequence ends at the breakpoint (its
// left side is kept), -1 it starts there. The schematic states geometry only: which side is kept,
// which exons lie on it, how the kept pieces are joined. It never guesses a missing orientation and
// never states a reading frame. renderSvg() returns a string so that it can be run and looked at
// without a browser; pure helpers are exported for tests/js/test-sv-view.js.
(function () {
  "use strict";

  var SPAN_TYPES = { DEL: 1, DUP: 1, INV: 1 };
  var FLANK = 25000;          // bp either side of a breakpoint outside any gene model
  var ONE_LANE_MAX = 200000;  // two breakpoints on one contig this close share a reference lane
  var MAX_ROWS_PX = 260;      // height budget of one sample's read stack

  function num(x) { return x === null || x === undefined || x === "" || isNaN(Number(x)) ? null : Number(x); }
  function esc(s) {
    return String(s === null || s === undefined ? "" : s)
      .replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;").replace(/"/g, "&quot;");
  }
  function fmtInt(n) { return String(Math.round(n)).replace(/\B(?=(\d{3})+(?!\d))/g, ","); }
  function fmtBp(n) {
    n = Math.abs(n);
    if (n >= 1e6) return (Math.round(n / 1e5) / 10) + " Mb";
    if (n >= 1e3) return (Math.round(n / 100) / 10) + " kb";
    return Math.round(n) + " bp";
  }
  function r1(x) { return Math.round(x * 10) / 10; }

  // --- The row -------------------------------------------------------------------------------
  function rowSv(row, cols) {
    cols = cols || {};
    var get = function (nm) { return cols[nm] === undefined ? null : row[cols[nm]]; };
    var str = function (nm) { var v = get(nm); return v === null || v === undefined ? "" : String(v); };
    var orient = function (nm) { var v = num(get(nm)); return v === null || v === 0 ? null : (v > 0 ? 1 : -1); };
    return { id: str("id"), svclass: str("svclass"), svtype: str("svtype"),
             ca: str("chrom_a"), pa: num(get("pos_a")), cb: str("chrom_b"), pb: num(get("pos_b")),
             oa: orient("orient_a"), ob: orient("orient_b"), len: num(get("sv_len")),
             support: num(get("support")), vaf: num(get("vaf")), caller: str("caller") };
  }

  // --- Gene models (the encoding of pileup_gene_json() in R/pileup.R) -----------------------------
  function modelOf(a, id) {
    if (!a) return null;
    return { id: id || "", gene: a[0], strand: a[1] < 0 ? -1 : 1, txStart: a[2], txEnd: a[3],
             cdsStart: num(a[4]), cdsEnd: num(a[5]), starts: a[6] || [], ends: a[7] || [], choice: a[8] || "" };
  }
  function genesFor(G, id) {
    // known: the models were looked up for this row (none near it is then a finding, not a gap in the payload)
    if (!G || !G.by || !G.tx) return { a: [], b: [], more: 0, known: false };
    if (!Object.prototype.hasOwnProperty.call(G.by, id)) return { a: [], b: [], more: 0, known: (G.dropped || []).indexOf(id) < 0 };
    var e = G.by[id], get = function (ids) {
      return (ids || []).map(function (t) { return modelOf(G.tx[t], t); }).filter(Boolean);
    };
    return { a: get(e[0]), b: get(e[1]), more: Number(e[2]) || 0, known: true };
  }
  // Exon number in transcript order: exon i (0-based, ascending) of n is i + 1 on +, n - i on -
  function exonNumber(m, i) { return m.strand < 0 ? m.starts.length - i : i + 1; }
  function holds(m, pos) { return pos >= m.txStart && pos <= m.txEnd; }

  // Where a position falls in a model
  function locate(m, pos) {
    var n = m.starts.length;
    if (!holds(m, pos)) {
      var before = (pos < m.txStart) === (m.strand > 0);
      return { kind: "outside", label: fmtBp(before ? Math.abs(m.txStart - pos) : Math.abs(pos - m.txEnd)) +
               (before ? " upstream of " : " downstream of ") + m.gene };
    }
    if (pos < m.txStart || pos > m.txEnd) return { kind: "outside", label: "" };
    for (var i = 0; i < n; i++) {
      if (pos >= m.starts[i] && pos <= m.ends[i])
        return { kind: "exon", number: exonNumber(m, i), of: n, label: "exon " + exonNumber(m, i) + " of " + n };
      if (i + 1 < n && pos > m.ends[i] && pos < m.starts[i + 1]) {
        var j = m.strand < 0 ? n - 1 - i : i + 1;
        return { kind: "intron", number: j, of: n - 1, label: "intron " + j + " of " + (n - 1) };
      }
    }
    return { kind: "exon", label: "" };
  }

  // Exons lying wholly inside [from, to] (genomic, inclusive), as transcript exon numbers
  function exonsWithin(m, from, to) {
    var out = [];
    for (var i = 0; i < m.starts.length; i++) if (m.starts[i] >= from && m.ends[i] <= to) out.push(exonNumber(m, i));
    return out.sort(function (x, y) { return x - y; });
  }
  // "exons 1-7", "exon 5", "exons 1-3, 6" ...
  function exonRange(list) {
    if (!list.length) return "";
    var runs = [], s = list[0], p = list[0];
    for (var i = 1; i <= list.length; i++) {
      if (i < list.length && list[i] === p + 1) { p = list[i]; continue; }
      runs.push(s === p ? String(s) : s + "–" + p);
      s = p = list[i];
    }
    return (list.length === 1 ? "exon " : "exons ") + runs.join(", ");
  }

  // --- The model: what is kept and how it is joined ---------------------------------------------
  // kind: "junction" (two oriented breakpoints: every DEL / DUP, and a breakend pair or inversion with a
  // stated orientation), "single" (one oriented breakend), "ins", "unoriented" (drawn as loci only)
  function svKind(sv) {
    if (sv.pa === null) return "none";
    if (sv.svtype === "INS") return "ins";
    if (sv.svclass === "single breakend" || sv.pb === null || !sv.cb) return sv.oa === null ? "unoriented" : "single";
    return sv.oa !== null && sv.ob !== null ? "junction" : "unoriented";
  }

  // Orientation of both ends; a DEL or DUP states it by its type when the table carries none
  function orientations(sv) {
    var oa = sv.oa, ob = sv.ob;
    if ((oa === null || ob === null) && sv.pb !== null && sv.cb === sv.ca && sv.svclass === sv.svtype) {
      var lowA = sv.pa <= sv.pb;
      if (sv.svtype === "DEL") { oa = lowA ? 1 : -1; ob = -oa; }
      if (sv.svtype === "DUP") { oa = lowA ? -1 : 1; ob = -oa; }
    }
    return { oa: oa, ob: ob };
  }

  // The window a reference lane shows around its breakpoints: the gene models holding one, else a flank
  function laneWindow(chrom, positions, models) {
    var lo = Math.min.apply(null, positions), hi = Math.max.apply(null, positions), from = null, to = null;
    models.forEach(function (m) {
      if (!positions.some(function (p) { return holds(m, p); })) return;
      from = from === null ? m.txStart : Math.min(from, m.txStart);
      to = to === null ? m.txEnd : Math.max(to, m.txEnd);
    });
    var span = hi - lo, pad = Math.max(span * 0.25, 500);
    if (from === null) { from = lo - (span > 0 ? pad : FLANK); to = hi + (span > 0 ? pad : FLANK); }
    from = Math.min(from, lo - pad); to = Math.max(to, hi + pad);
    var m5 = (to - from) * 0.04;
    return { chrom: chrom, from: Math.max(1, Math.floor(from - m5)), to: Math.ceil(to + m5) };
  }
  function inWindow(models, w) {
    var seen = {};
    return models.filter(function (m) {
      if (seen[m.id] || m.txEnd < w.from || m.txStart > w.to) return false;
      seen[m.id] = true;
      return true;
    });
  }

  function svModel(sv, genes) {
    genes = genes || { a: [], b: [], more: 0, known: false };
    var all = genes.a.concat(genes.b), o = orientations(sv);
    sv = Object.assign({}, sv, { oa: o.oa, ob: o.ob });
    var kind = svKind(sv), model = { kind: kind, sv: sv, lanes: [], pieces: [], genesKnown: !!genes.known, more: genes.more || 0 };
    model.models = inWindow(all, { from: -Infinity, to: Infinity });   // every model offered for the row, each once
    if (kind === "none") return model;
    var two = sv.pb !== null && !!sv.cb && kind !== "ins" && sv.svclass !== "single breakend";
    var bpA = { end: "A", chrom: sv.ca, pos: sv.pa, orient: kind === "ins" ? null : sv.oa };
    var bpB = two ? { end: "B", chrom: sv.cb, pos: sv.pb, orient: sv.ob } : null;
    var oneLane = two && sv.ca === sv.cb &&
      (Math.abs(sv.pb - sv.pa) <= ONE_LANE_MAX || all.some(function (m) { return holds(m, sv.pa) && holds(m, sv.pb); }));
    var mkLane = function (bps, models) {
      var w = laneWindow(bps[0].chrom, bps.map(function (b) { return b.pos; }), models);
      return { chrom: w.chrom, from: w.from, to: w.to, bps: bps, genes: inWindow(models, w) };
    };
    if (oneLane) model.lanes.push(mkLane(sv.pa <= sv.pb ? [bpA, bpB] : [bpB, bpA], all));
    else {
      model.lanes.push(mkLane([bpA], two ? genes.a : all));
      if (two) model.lanes.push(mkLane([bpB], genes.b));
    }
    bpA.lane = 0; if (bpB) bpB.lane = oneLane ? 0 : 1;
    model.bps = bpB ? [bpA, bpB] : [bpA];
    // The kept piece of an oriented breakpoint: left of it (+1) or right of it (-1), within its lane
    var piece = function (bp, flip) {
      var L = model.lanes[bp.lane], from = bp.orient > 0 ? L.from : bp.pos, to = bp.orient > 0 ? bp.pos : L.to;
      return { role: "kept", end: bp.end, chrom: bp.chrom, from: from, to: to, flip: !!flip, bp: bp.pos, orient: bp.orient,
               genes: L.genes.filter(function (m) { return m.txEnd >= from && m.txStart <= to; }) };
    };
    if (kind === "junction") {
      // The left piece ends at the junction, the right one starts there; a piece whose kept side points
      // the other way is drawn reversed
      if (bpA.orient > 0) model.pieces = [piece(bpA, false), piece(bpB, bpB.orient > 0)];
      else if (bpB.orient > 0) model.pieces = [piece(bpB, false), piece(bpA, false)];
      else model.pieces = [piece(bpA, true), piece(bpB, false)];
    } else if (kind === "single") {
      var unknown = { role: "unknown", genes: [] };
      model.pieces = bpA.orient > 0 ? [piece(bpA, false), unknown] : [unknown, piece(bpA, false)];
    } else if (kind === "ins") {
      var L0 = model.lanes[0], gl = L0.genes;
      model.pieces = [
        { role: "kept", end: "A", chrom: sv.ca, from: L0.from, to: sv.pa, flip: false, bp: sv.pa, orient: 1,
          genes: gl.filter(function (m) { return m.txStart <= sv.pa; }) },
        { role: "inserted", len: sv.len === null ? null : Math.abs(sv.len), genes: [] },
        { role: "kept", end: "A", chrom: sv.ca, from: sv.pa, to: L0.to, flip: false, bp: sv.pa, orient: -1,
          genes: gl.filter(function (m) { return m.txEnd >= sv.pa; }) }];
    }
    model.sentences = svSentences(model);
    return model;
  }

  // What a kept piece holds of a gene the breakpoint falls in
  function pieceFacts(p, m) {
    var loc = locate(m, p.bp);
    // Whole exons on the kept side; the exon a breakpoint falls in is on neither side whole
    var kept = m.starts.map(function (s, i) {
      return (p.orient > 0 ? m.ends[i] < p.bp : m.starts[i] > p.bp) ? exonNumber(m, i) : null;
    });
    kept = kept.filter(function (x) { return x !== null; }).sort(function (x, y) { return x - y; });
    // Drawn direction of transcription: the strand, mirrored on a reversed piece
    return { gene: m.gene, id: m.id, where: loc.label, kind: loc.kind, kept: kept, n: m.starts.length,
             dir: m.strand * (p.flip ? -1 : 1) };
  }
  function keptText(f) {
    if (!f.kept.length) return "no whole exon of " + f.gene;
    if (f.kept.length === f.n) return "all " + f.n + " exons of " + f.gene;
    return exonRange(f.kept) + " of " + f.gene + "'s " + f.n;
  }
  function sideName(bp) { return bp.chrom + ":" + fmtInt(bp.pos); }

  // Plain sentences describing the geometry. Never a reading frame, never a guessed orientation
  function svSentences(model) {
    var sv = model.sv, out = [], kind = model.kind;
    var held = function (p) { return (p.genes || []).filter(function (m) { return holds(m, p.bp); }); };
    var describe = function (p) {
      var side = p.orient > 0 ? "left of" : "right of";
      var g = held(p).map(function (m) {
        var f = pieceFacts(p, m);
        return "breakpoint in " + f.where + " of " + m.gene + ", " + keptText(f) + " on the kept side";
      });
      return "the sequence " + side + " " + p.chrom + ":" + fmtInt(p.bp) + (p.flip ? " (drawn reversed)" : "") +
             (g.length ? " (" + g.join("; ") + ")" : "");
    };
    if (kind === "unoriented") {
      out.push(model.bps.length > 1
        ? "The caller reports a junction between " + sideName(model.bps[0]) + " and " + sideName(model.bps[1]) +
          " without stating which side of each breakpoint is kept, so the joined result is not drawn."
        : "The caller reports a breakend at " + sideName(model.bps[0]) + " without stating which side is kept.");
      return out;
    }
    var kept = model.pieces.filter(function (p) { return p.role === "kept"; });
    if (kind === "ins") {
      out.push("An insertion" + (sv.len !== null ? " of " + fmtBp(sv.len) : "") + " at " + sideName(model.bps[0]) +
               "; the sequence either side is kept. The inserted sequence itself is not shown.");
      model.lanes[0].genes.filter(function (m) { return holds(m, sv.pa); }).forEach(function (m) {
        out.push("It lies in " + locate(m, sv.pa).label + " of " + m.gene + ".");
      });
      return out;
    }
    if (kind === "single") {
      out.push("A single breakend: " + describe(kept[0]) + " is joined to sequence the caller could not place.");
      return out;
    }
    out.push("Joined: " + describe(model.pieces[0]) + " to " + describe(model.pieces[1]) + ".");
    var same = sv.ca === sv.cb, lo = Math.min(sv.pa, sv.pb), hi = Math.max(sv.pa, sv.pb);
    if (same && sv.svtype === "DEL") {
      out.push("The " + fmtBp(hi - lo) + " between the breakpoints is absent from this allele.");
      model.lanes[0].genes.forEach(function (m) {
        if (m.txStart >= lo && m.txEnd <= hi) out.push("Inside the deleted segment: all of " + m.gene + ".");
        else { var ex = exonsWithin(m, lo, hi); if (ex.length) out.push("Inside the deleted segment: " + exonRange(ex) + " of " + m.gene + "'s " + m.starts.length + "."); }
      });
    } else if (same && sv.svtype === "DUP") {
      out.push("The " + fmtBp(hi - lo) + " between the breakpoints is present twice, the second copy following the first.");
      model.lanes[0].genes.forEach(function (m) {
        if (m.txStart >= lo && m.txEnd <= hi) out.push("Inside the duplicated segment: all of " + m.gene + ".");
        else { var ex = exonsWithin(m, lo, hi); if (ex.length) out.push("Inside the duplicated segment: " + exonRange(ex) + " of " + m.gene + "'s " + m.starts.length + "."); }
      });
    } else if (same && model.pieces.some(function (p) { return p.flip; })) {
      out.push("One piece is joined in reverse: an inversion-type junction. A reciprocal junction, if called, is its own row.");
    }
    // Two genes across the junction: do they read the same way?
    var gl = held(model.pieces[0]), gr = held(model.pieces[1]);
    if (gl.length && gr.length && gl[0].id !== gr[0].id) {
      var fl = pieceFacts(model.pieces[0], gl[0]), fr = pieceFacts(model.pieces[1], gr[0]);
      if (fl.dir === fr.dir) {
        var first = fl.dir > 0 ? fl : fr, second = fl.dir > 0 ? fr : fl;
        out.push(first.gene + " and " + second.gene + " read in the same direction across the junction, " + first.gene +
                 " first (" + keptText(first) + ", then " + keptText(second) + "). Whether the reading frame is kept is not assessed here.");
      } else {
        out.push(fl.gene + " and " + fr.gene + " read in opposite directions (" +
                 (fl.dir > 0 ? "towards" : "away from") + " each other), so no transcript runs from one into the other.");
      }
    }
    if (model.more > 0) out.push(model.more + " more gene model" + (model.more === 1 ? "" : "s") + " in this region " + (model.more === 1 ? "is" : "are") + " not drawn.");
    return out;
  }

  // --- Read evidence: the table cell ---------------------------------------------------------------
  function indexEntry(arr, fields) {
    if (!arr) return null;
    var e = {};
    (fields || []).forEach(function (f, i) { e[f] = arr[i] === undefined ? null : arr[i]; });
    return e;
  }
  // "T 19 · 36 ref · HP2 · N 0": supporting reads, reads through the breakpoint untouched (both ends
  // when they differ), the haplotype holding the supporting reads, supporting reads in the normal
  function readsCell(e, hasNormal) {
    if (!e) return { text: "", html: "", sort: -1 };
    if (Number(e.status) !== 1) return { text: "n/a", html: '<span class="svview-cell svview-cell--na" title="The reads could not be extracted; this is not a count of zero">n/a</span>', sort: -1 };
    var sup = num(e.t_sup) || 0, ra = num(e.t_ref_a) || 0, rb = num(e.t_ref_b);
    var ref = rb === null || rb === ra ? String(ra) : ra + "/" + rb;
    var parts = ["T " + sup, ref + " ref"];
    var h1 = num(e.t_sup_hp1) || 0, h2 = num(e.t_sup_hp2) || 0;
    if (h1 + h2 >= 3) {
      if (h1 >= 0.9 * (h1 + h2)) parts.push("HP1"); else if (h2 >= 0.9 * (h1 + h2)) parts.push("HP2");
      else if (Math.min(h1, h2) >= 0.25 * (h1 + h2)) parts.push("HP1+HP2");
    }
    var warn = "";
    if (hasNormal !== false && num(e.n_sup) !== null) {
      parts.push("N " + e.n_sup);
      if (Number(e.n_sup) >= 2) warn = "supporting reads in the normal";
    }
    var text = parts.join(" · ");
    var title = sup + " reads support the junction; " + ra + (rb !== null ? " / " + rb : "") + " run through the breakpoint" +
                (rb !== null ? "s (A / B)" : "") + " untouched" + (warn ? "; " + warn : "");
    return { text: text, sort: sup,
             html: '<span class="svview-cell' + (sup === 0 ? " svview-cell--none" : "") + '" title="' + esc(title) + '">' + esc(text) +
                   (warn ? ' <span class="svview-cell__warn" title="' + esc(warn) + '">!</span>' : "") + "</span>" };
  }

  // --- Read evidence: layout ------------------------------------------------------------------------
  // One row per read (link), so a read split across two windows sits on one line in both
  function layoutReads(sample) {
    var segs = (sample && sample.r) || [], rows = {}, order = [];
    segs.forEach(function (s) {
      var k = s[7];
      if (!rows[k]) { rows[k] = { link: k, cls: s[6], hp: s[5], segs: [] }; order.push(rows[k]); }
      rows[k].segs.push(s);
    });
    order.sort(function (a, b) { return b.cls - a.cls || a.link - b.link; });
    return order;
  }
  // --- Read evidence: one panel over a span row ---------------------------------------------------
  function framedSide(blob) {
    return blob && blob.sides && blob.sides.length === 1 && blob.sides[0].fr ? blob.sides[0] : null;
  }
  // What a framed panel shows besides its reads: the gene models in the frame, the first of them whole
  // when it runs past the frame (strip), and the event (band). An inversion-type row is one junction,
  // so its band is "between the breakpoints", never "inverted"
  function frameTrack(model, side) {
    var sv = model.sv, from = side.s, to = side.e;
    var bps = (side.bp || []).map(function (o) { return from + o; });
    var lo = Math.min.apply(null, bps), hi = Math.max.apply(null, bps), band;
    if (sv.svtype === "INS") band = { kind: "ins", label: "+" + (sv.len === null ? "?" : fmtBp(sv.len)) + " inserted" };
    else if (sv.svtype === "DEL") band = { kind: "del", label: "deleted · " + fmtBp(hi - lo) };
    else if (sv.svtype === "DUP") band = { kind: "dup", label: "duplicated · " + fmtBp(hi - lo) };
    else band = { kind: "inv", label: "between the breakpoints · " + fmtBp(hi - lo) };
    band.from = lo; band.to = hi;
    var genes = inWindow(model.models || [], { from: from, to: to });
    var strip = genes.filter(function (m) { return m.txStart < from || m.txEnd > to; })[0] || null;
    return { chrom: side.c, from: from, to: to, genes: genes, strip: strip, band: band,
             lost: function (m, i) { return band.kind === "del" && m.starts[i] >= lo && m.ends[i] <= hi; } };
  }

  function readClass(row, seg, colourBy) {
    var c = "svv-read";
    if (colourBy === "haplotype") c += " svv-read--" + (row.hp === 1 ? "hp1" : row.hp === 2 ? "hp2" : "hp0");
    else c += " svv-read--" + (row.cls === 2 ? "sup" : row.cls === 1 ? "ref" : "other");
    if (seg[3] & 2) c += " svv-read--supp";
    if (Number(seg[4]) < 20) c += " svv-read--lowmq";
    return c;
  }

  // --- Drawing: an SVG string --------------------------------------------------------------------
  function renderSvg(model, blob, opts) {
    opts = opts || {};
    var W = Math.max(480, opts.width || 900), ML = 8, MR = 8, inner = W - ML - MR, y = 0, out = [];
    var colourBy = opts.colourBy || "evidence";
    var push = function (s) { out.push(s); };
    var text = function (x, yy, s, cls, anchor) {
      push('<text x="' + r1(x) + '" y="' + r1(yy) + '" class="' + (cls || "svv-text") + '"' + (anchor ? ' text-anchor="' + anchor + '"' : "") + ">" + esc(s) + "</text>");
    };
    var rect = function (x, yy, w, h, cls, title) {
      push('<rect x="' + r1(x) + '" y="' + r1(yy) + '" width="' + r1(Math.max(w, 0.6)) + '" height="' + r1(h) + '" class="' + cls + '"' +
           (title ? "><title>" + esc(title) + "</title></rect>" : "/>"));
    };
    var line = function (x1, y1, x2, y2, cls) {
      push('<line x1="' + r1(x1) + '" y1="' + r1(y1) + '" x2="' + r1(x2) + '" y2="' + r1(y2) + '" class="' + cls + '"/>');
    };
    var endCls = function (e) { return e === "B" ? "svv-b" : "svv-a"; };
    // A gene on a track: intron line, exon boxes, name with the direction it reads in on the drawing
    var gene = function (m, X, lo, hi, yy, flip, x0, x1, lost) {
      var a = Math.max(m.txStart, lo), b = Math.min(m.txEnd, hi);
      if (b < a) return;
      var xa = X(a), xb = X(b), l = Math.min(xa, xb), r = Math.max(xa, xb);
      line(l, yy + 4, r, yy + 4, "svv-gene-line");
      for (var i = 0; i < m.starts.length; i++) {
        var s = Math.max(m.starts[i], lo), e = Math.min(m.ends[i], hi);
        if (e < s) continue;
        var p = X(s), q = X(e + 1);
        rect(Math.min(p, q), yy, Math.abs(q - p), 8, "svv-exon" + (lost && lost(m, i) ? " svv-exon--lost" : ""), m.gene + " exon " + exonNumber(m, i) + " of " + m.starts.length);
      }
      var dir = m.strand * (flip ? -1 : 1), label = dir > 0 ? m.gene + " →" : "← " + m.gene;
      var cx = Math.min(Math.max((l + r) / 2, x0 + 30), x1 - 30);
      text(cx, yy + 19, label, "svv-gene-name", "middle");
    };

    // Reference lanes
    y += 12; text(ML, y, "Reference", "svv-head");
    model.lanes.forEach(function (L, li) {
      y += 16;
      text(ML, y, L.chrom + ":" + fmtInt(L.from) + "–" + fmtInt(L.to) + " (" + fmtBp(L.to - L.from) + " shown)", "svv-sub");
      y += 30;
      var X = function (g) { return ML + (g - L.from) / (L.to - L.from) * inner; };
      rect(ML, y, inner, 8, "svv-chrom");
      L.bps.forEach(function (bp) {
        if (bp.orient === null) return;
        var a = bp.orient > 0 ? L.from : bp.pos, b = bp.orient > 0 ? bp.pos : L.to;
        rect(X(a), y, X(b) - X(a), 8, "svv-keep " + endCls(bp.end),
             "kept: " + (bp.orient > 0 ? "left of " : "right of ") + bp.chrom + ":" + fmtInt(bp.pos));
      });
      if (L.bps.length === 2 && SPAN_TYPES[model.sv.svtype] && model.sv.svtype !== "INV")
        rect(X(L.bps[0].pos), y - 3, X(L.bps[1].pos) - X(L.bps[0].pos), 14,
             model.sv.svtype === "DEL" ? "svv-span svv-span--del" : "svv-span svv-span--dup",
             model.sv.svtype === "DEL" ? "deleted" : "duplicated");
      L.bps.forEach(function (bp, bi) {
        // Two breakpoints in one lane: the first label goes left of its line and the second right of its own,
        // so they cannot run into each other; a first one too near the margin for that stays right, and the
        // second is then raised when it would land on it
        var x = X(bp.pos), both = L.bps.length === 2, x0 = both ? X(L.bps[0].pos) : x, firstFits = x0 >= ML + 110;
        var right = both ? (bi === 0 && firstFits) : x > ML + inner - 120;
        var up = both && bi === 1 && !firstFits && x - x0 < 110;
        line(x, y - (up ? 20 : 9), x, y + 17, "svv-bp " + endCls(bp.end));
        text(x + (right ? -4 : 4), up ? y - 14 : y - 3, bp.end + " " + fmtInt(bp.pos), "svv-bp-label " + endCls(bp.end), right ? "end" : "start");
      });
      y += 14;
      L.genes.forEach(function (m) { gene(m, X, L.from, L.to, y, false, ML, ML + inner); y += 26; });
      if (!L.genes.length) { text(ML, y + 10, model.genesKnown ? "no gene model here" : "gene models not embedded for this row", "svv-muted"); y += 16; }
    });

    // The joined result
    if (model.pieces.length) {
      y += 22; text(ML, y, "Result", "svv-head");
      y += 26;
      var kept = model.pieces.filter(function (p) { return p.role === "kept"; }).length;
      var small = model.pieces.length - kept, wSmall = 90, gap = 3;
      var wKept = (inner - small * wSmall - gap * (model.pieces.length - 1)) / Math.max(kept, 1), x = ML, maxG = 0;
      model.pieces.forEach(function (p, pi) {
        var w = p.role === "kept" ? wKept : wSmall;
        if (p.role === "unknown") { rect(x, y, w, 10, "svv-unknown"); text(x + w / 2, y - 5, "unplaced sequence", "svv-sub", "middle"); }
        else if (p.role === "inserted") { rect(x, y, w, 10, "svv-inserted"); text(x + w / 2, y - 5, "+" + (p.len === null ? "?" : fmtBp(p.len)), "svv-sub", "middle"); }
        else {
          var x0 = x, X = p.flip ? function (g) { return x0 + (p.to - g) / (p.to - p.from) * w; }
                                 : function (g) { return x0 + (g - p.from) / (p.to - p.from) * w; };
          rect(x, y, w, 10, "svv-piece " + endCls(p.end));
          text(x + w / 2, y - 5, p.chrom + (p.flip ? " (reversed)" : "") + " · " + fmtBp(p.to - p.from) + " shown", "svv-sub", "middle");
          p.genes.forEach(function (m, gi) { gene(m, X, p.from, p.to, y + 16 + gi * 26, p.flip, x, x + w); });
          maxG = Math.max(maxG, p.genes.length);
        }
        if (pi > 0) line(x - gap / 2, y - 14, x - gap / 2, y + 16, "svv-junction");
        x += w + gap;
      });
      y += 16 + maxG * 26;
    }

    // Reads of a span row: one panel over the whole event, gene models above, the event marked across it
    var fside = framedSide(blob);
    if (fside) {
      var tr = frameTrack(model, fside), tot = fside.e - fside.s + 1, band = tr.band;
      var FX = function (off) { return ML + Math.max(0, Math.min(off, tot)) / tot * inner; };
      var GX = function (g) { return FX(g - fside.s); };
      y += 22;
      text(ML, y, "Reads across the event · " + tr.chrom + ":" + fmtInt(tr.from) + "–" + fmtInt(tr.to) + " (" + fmtBp(tr.to - tr.from) + " shown)", "svv-head");
      if (tr.strip) {
        var sm = tr.strip, SX = function (g) { return ML + (g - sm.txStart) / Math.max(sm.txEnd - sm.txStart, 1) * inner; };
        y += 14; text(ML, y, sm.gene + " whole (" + fmtBp(sm.txEnd - sm.txStart) + "); the outlined part is the panel below", "svv-sub");
        y += 8;
        gene(sm, SX, sm.txStart, sm.txEnd, y, false, ML, ML + inner, tr.lost);
        var wa = SX(Math.max(tr.from, sm.txStart)), wb = SX(Math.min(tr.to, sm.txEnd));
        rect(wa - 1, y - 3, Math.max(wb - wa, 1) + 2, 14, "svv-strip-win");
        y += 24;
      }
      y += 16;
      var bandTop = y - 10, slot = out.length, under = [];
      push("");   // the read backgrounds and, over them, the band go behind everything drawn below; the band's height is known at the end
      var bx = (GX(band.from) + GX(band.to)) / 2;
      // An insertion is a point: its label sits beside the breakpoint line, not on it
      if (band.kind === "ins") text(bx + (bx > ML + inner - 110 ? -4 : 4), y, band.label, "svv-band-label svv-band-label--ins", bx > ML + inner - 110 ? "end" : "start");
      else text(Math.min(Math.max(bx, ML + 60), ML + inner - 60), y, band.label, "svv-band-label svv-band-label--" + band.kind, "middle");
      y += 8;
      tr.genes.forEach(function (m) { gene(m, GX, tr.from, tr.to, y, false, ML, ML + inner, tr.lost); y += 26; });
      if (!tr.genes.length) { text(ML, y + 8, model.genesKnown ? "no gene model here" : "gene models not embedded for this row", "svv-muted"); y += 14; }
      // Ruler: the frame, and where on it the reads were collected
      y += 4; line(ML, y, ML + inner, y, "svv-ruler");
      (fside.w || []).forEach(function (w) {
        rect(FX(w[0]), y - 1.5, Math.max(FX(w[1]) - FX(w[0]), 2), 3, "svv-fetch", "reads were collected here, around a breakpoint");
      });
      y += 11; text(ML, y, fmtInt(tr.from), "svv-sub"); text(ML + inner, y, fmtInt(tr.to), "svv-sub", "end");
      [["t", "Tumour"], ["n", "Normal"]].forEach(function (smp) {
        var sample = blob[smp[0]];
        if (!sample) return;
        var rows = layoutReads(sample), pitch = Math.max(2, Math.min(7, Math.floor(MAX_ROWS_PX / Math.max(rows.length, 1)))), hh = Math.max(1.4, pitch - 1);
        y += 18;
        text(ML, y, smp[1] + " · " + sample.n + " read" + (sample.n === 1 ? "" : "s") + " reaching a breakpoint" +
                    (sample.m < sample.n ? ", " + sample.m + " drawn" : ""), "svv-head");
        var top = y + 6, h = Math.max(rows.length * pitch, 10);
        under.push('<rect x="' + r1(ML) + '" y="' + r1(top) + '" width="' + r1(inner) + '" height="' + r1(h) + '" class="svv-reads-bg"/>');
        rows.forEach(function (row, ri) {
          var yy = top + ri * pitch, segs = row.segs.slice().sort(function (a, b) { return a[1] - b[1] || a[2] - b[2]; });
          // Segments of one read, joined by a thin line. Only in a deletion is that stretch skipped by the
          // read; in a duplication or an inversion-type junction the read turns back there, so the line is
          // dashed and only says "same read"
          for (var k = 1; k < segs.length; k++)
            if (segs[k][1] > segs[k - 1][2])
              line(FX(segs[k - 1][2]), yy + hh / 2, FX(segs[k][1]), yy + hh / 2, band.kind === "del" ? "svv-link" : "svv-link svv-link--same");
          segs.forEach(function (g) {
            var xa = FX(g[1]), xw = Math.max(FX(g[2]) - xa, 1.5);
            rect(xa, yy, xw, hh, readClass(row, g, colourBy));
            if (g[3] & 4) rect(xa - 1, yy - 0.5, 2, hh + 1, "svv-clip");
            if (g[3] & 8) rect(xa + xw - 1, yy - 0.5, 2, hh + 1, "svv-clip");
            var ops = g[8] || [];
            for (var i = 0; i + 1 < ops.length; i += 2) {
              if (ops[i + 1] < 0) rect(FX(ops[i]), yy + hh / 2 - 0.5, FX(ops[i] - ops[i + 1]) - FX(ops[i]), 1, "svv-del");
              else rect(FX(ops[i]) - 0.75, yy - 0.5, 1.5, hh + 1, "svv-ins", "insertion of " + ops[i + 1] + " bp");
            }
          });
        });
        y = top + h + 2;
      });
      out[slot] = under.join("");
      if (band.kind !== "ins")
        out[slot] += '<rect x="' + r1(GX(band.from)) + '" y="' + r1(bandTop) + '" width="' + r1(Math.max(GX(band.to) - GX(band.from), 1.5)) +
                    '" height="' + r1(y - bandTop) + '" class="svv-band svv-band--' + band.kind + '"><title>' + esc(band.label) + "</title></rect>";
      fside.bp.forEach(function (b, bi) {
        var e = fside.k && fside.k[bi] === 2 ? "B" : "A", both = fside.bp.length === 2;
        line(FX(b), bandTop, FX(b), y + 2, "svv-bp " + endCls(e));
        text(FX(b) + (both ? (bi === 0 ? -3 : 3) : 0), y + 12, e + " " + fmtInt(fside.s + b), "svv-bp-label " + endCls(e), both ? (bi === 0 ? "end" : "start") : "middle");
      });
      y += 14;
    } else if (blob && blob.sides && blob.sides.length) {
      var ns = blob.sides.length, pg = 14, pw = (inner - pg * (ns - 1)) / ns;
      var total = blob.sides.map(function (s) { return s.e - s.s + 1; });
      [["t", "Tumour"], ["n", "Normal"]].forEach(function (smp) {
        var sample = blob[smp[0]];
        if (!sample) return;
        var rows = layoutReads(sample), pitch = Math.max(2, Math.min(7, Math.floor(MAX_ROWS_PX / Math.max(rows.length, 1)))), hh = Math.max(1.4, pitch - 1);
        y += 22;
        text(ML, y, smp[1] + " reads at the breakpoint" + (ns > 1 || blob.sides[0].bp.length > 1 ? "s" : "") + " · " + sample.n + " in view" +
                    (sample.m < sample.n ? ", " + sample.m + " drawn" : ""), "svv-head");
        y += 6;
        var top = y + 12, h = Math.max(rows.length * pitch, 10);
        blob.sides.forEach(function (s, si) {
          var px = ML + si * (pw + pg), X = function (off) { return px + off / total[si] * pw; };
          text(px, y + 8, s.c + ":" + fmtInt(s.s) + "–" + fmtInt(s.e), "svv-sub");
          rect(px, top, pw, h, "svv-reads-bg");
          rows.forEach(function (row, ri) {
            var yy = top + ri * pitch;
            row.segs.forEach(function (g) {
              if (g[0] !== si) return;
              rect(X(g[1]), yy, X(g[2]) - X(g[1]), hh, readClass(row, g, colourBy));
              if (g[3] & 4) rect(X(g[1]) - 1, yy - 0.5, 2, hh + 1, "svv-clip");
              if (g[3] & 8) rect(X(g[2]) - 1, yy - 0.5, 2, hh + 1, "svv-clip");
              var ops = g[8] || [];
              for (var i = 0; i + 1 < ops.length; i += 2) {
                if (ops[i + 1] < 0) rect(X(ops[i]), yy + hh / 2 - 0.5, X(Math.min(ops[i] - ops[i + 1], total[si])) - X(ops[i]), 1, "svv-del");
                else rect(X(ops[i]) - 0.75, yy - 0.5, 1.5, hh + 1, "svv-ins", "insertion of " + ops[i + 1] + " bp");
              }
            });
          });
          s.bp.forEach(function (b, bi) {
            var e = s.k && s.k[bi] === 2 ? "B" : "A";
            line(X(b), top - 2, X(b), top + h + 2, "svv-bp " + endCls(e));
            text(X(b), top + h + 12, e, "svv-bp-label " + endCls(e), "middle");
          });
        });
        y = top + h + 14;
      });
    }
    y += 6;
    return '<svg xmlns="http://www.w3.org/2000/svg" class="svview-svg" viewBox="0 0 ' + W + " " + r1(y) + '" width="' + W + '" height="' + r1(y) +
           '" role="img" aria-label="' + esc("Rearrangement schematic of " + model.sv.id) + '">' + (opts.style ? "<style>" + opts.style + "</style>" : "") +
           out.join("") + "</svg>";
  }

  // `frame`: the band kind of a framed read panel (frameTrack().band.kind), when the view is one
  function legendItems(model, hasReads, colourBy, frame) {
    var out = [["svv-sw svv-a", "kept, end A"]];
    if (model.bps && model.bps.length > 1) out.push(["svv-sw svv-b", "kept, end B"]);
    out.push(["svv-sw svv-exon", "exon"]);
    if (hasReads) {
      if (colourBy === "haplotype") out.push(["svv-sw svv-read--hp1", "HP1"], ["svv-sw svv-read--hp2", "HP2"], ["svv-sw svv-read--hp0", "untagged"]);
      else out.push(["svv-sw svv-read--sup", "supports the junction"], ["svv-sw svv-read--ref", "runs through a breakpoint"], ["svv-sw svv-read--other", "other"]);
      out.push(["svv-sw svv-clip", "clipped edge"], ["svv-sw svv-ins", "insertion"]);
      if (frame) {
        if (frame === "del") out.push(["svv-sw svv-band--del", "deleted"], ["svv-sw svv-exon--lost", "exon inside the deletion"]);
        if (frame === "dup") out.push(["svv-sw svv-band--dup", "duplicated"]);
        if (frame === "inv") out.push(["svv-sw svv-band--inv", "between the breakpoints"]);
        out.push(["svv-sw svv-link", frame === "del" ? "one read, across what it skips" : "parts of one read"], ["svv-sw svv-fetch", "where reads were collected"]);
      }
    }
    return out;
  }

  var api = { rowSv: rowSv, modelOf: modelOf, genesFor: genesFor, exonNumber: exonNumber, locate: locate,
              exonsWithin: exonsWithin, exonRange: exonRange, svKind: svKind, orientations: orientations,
              svModel: svModel, pieceFacts: pieceFacts, svSentences: svSentences, indexEntry: indexEntry,
              readsCell: readsCell, layoutReads: layoutReads, readClass: readClass, renderSvg: renderSvg,
              legendItems: legendItems, fmtBp: fmtBp, framedSide: framedSide, frameTrack: frameTrack };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  if (typeof window === "undefined") return;
  window.svView = api;

  function meta() { return window.SV_VIEW_META || {}; }
  window.svReadsCell = function (row, type) {
    var numeric = type === "sort" || type === "type";
    try {
      if (!window.SV_VIEW_INDEX) return numeric ? -1 : "";
      var id = rowSv(row, window.SV_COLS).id, idx = window.SV_VIEW_INDEX;
      var c = readsCell(indexEntry(Object.prototype.hasOwnProperty.call(idx, id) ? idx[id] : null, meta().fields), meta().hasNormal);
      return type === "display" ? c.html : numeric ? c.sort : c.text;
    } catch (err) { return numeric ? -1 : ""; }
  };
  if (typeof document === "undefined") return;

  // --- DOM -----------------------------------------------------------------------------------
  var state = { id: null, row: null, blob: null, token: 0, colourBy: "evidence" };
  var dataMap = null, blobCache = {}, resizeTimer = null;

  function panel() { return document.getElementById("sv-view-panel"); }
  function h(tag, cls, parent, text) {
    var n = document.createElement(tag);
    if (cls) n.className = cls;
    if (text !== undefined) n.textContent = text;
    if (parent) parent.appendChild(n);
    return n;
  }
  function svApi() {
    try {
      var $ = window.jQuery;
      return window.svTableElem && $ && $.fn.dataTable.isDataTable(window.svTableElem) ? $(window.svTableElem).DataTable() : null;
    } catch (err) { return null; }
  }
  function paintRows() {
    var t = svApi();
    if (!t) return;
    Array.prototype.forEach.call(t.table().body().rows, function (tr) {
      var d = t.row(tr).data();
      tr.classList.toggle("svview-selected", !!d && state.id !== null && rowSv(d, window.SV_COLS).id === state.id);
    });
  }
  function loadBlob(id) {
    if (!window.SV_VIEW_INDEX) return Promise.resolve(null);
    if (blobCache[id]) return Promise.resolve(blobCache[id]);
    if (dataMap === null) {
      var host = document.getElementById("sv-view-data");
      try { dataMap = host ? JSON.parse(host.textContent) : {}; } catch (err) { dataMap = {}; }
    }
    var b64 = dataMap[id];
    if (!b64 || typeof DecompressionStream === "undefined") return Promise.resolve(null);
    var bin = atob(b64), bytes = new Uint8Array(bin.length);
    for (var i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
    var stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream("deflate"));
    return new Response(stream).text().then(function (txt) {
      var blob = JSON.parse(txt);
      if (!blob || blob.v !== 1) return null;
      blobCache[id] = blob;
      return blob;
    }).catch(function () { return null; });
  }

  function draw() {
    var p = panel();
    if (!p || state.row === null) return;
    var sv = rowSv(state.row, window.SV_COLS), model = svModel(sv, genesFor(window.SV_VIEW_GENES, sv.id));
    p.textContent = "";
    var head = h("div", "svview-panel__head", p);
    h("div", "svview-panel__title", head,
      sv.id + " · " + sv.svclass + " · " + sv.ca + ":" + fmtInt(sv.pa) + (sv.pb !== null && sv.cb ? " ↔ " + sv.cb + ":" + fmtInt(sv.pb) : "") +
      (sv.caller ? " · " + sv.caller : ""));
    var ctl = h("div", "svview-panel__controls", head);
    if (state.blob) {
      var lab = h("label", "svview-ctl", ctl, "Colour reads by: "), sel = h("select", null, lab);
      [["evidence", "evidence"], ["haplotype", "haplotype"]].forEach(function (o) { h("option", null, sel, o[1]).value = o[0]; });
      sel.value = state.colourBy;
      sel.addEventListener("change", function () { state.colourBy = sel.value; draw(); });
    }
    var x = h("button", "svview-panel__close", ctl, "Close");
    x.type = "button";
    x.addEventListener("click", function () { close(); });
    var ul = h("ul", "svview-panel__facts", p);
    (model.sentences || []).forEach(function (s) { h("li", null, ul, s); });
    var fu = window.SV_VIEW_FUSIONS && window.SV_VIEW_FUSIONS[sv.id];
    if (fu) h("li", "svview-panel__hmf", ul, "HMF fusion rule (LINX): " + fu + ".");
    var e = window.SV_VIEW_INDEX ? indexEntry(window.SV_VIEW_INDEX[sv.id], meta().fields) : null;
    if (window.SV_VIEW_INDEX) {
      var note = !e ? "Reads were not extracted for this row (see the SV views note under the table)."
        : Number(e.status) !== 1 ? "The reads for this row could not be extracted; that is not a count of zero."
        : readsCell(e, meta().hasNormal).text + (sv.support !== null ? " · caller support " + sv.support : "") +
          (state.blob ? "" : Number(e.blob) === 1 ? "" : " · counts only: this view is past the embedding budget");
      h("li", "svview-panel__reads", ul, "Reads: " + note);
    }
    var fig = h("div", "svview-panel__figure", p);
    fig.innerHTML = renderSvg(model, state.blob, { width: Math.max(480, Math.min(1100, p.clientWidth - 24)), colourBy: state.colourBy });
    var lg = h("div", "svview-legend", p);
    var fs = framedSide(state.blob);
    legendItems(model, !!state.blob, state.colourBy, fs ? frameTrack(model, fs).band.kind : null).forEach(function (it) {
      var s = h("span", "svview-legend__item", lg);
      h("span", it[0], s);
      s.appendChild(document.createTextNode(" " + it[1]));
    });
    h("p", "svview-panel__caveat", p,
      "Drawn from the caller's coordinates and orientations; not to scale between loci. Gene models are one transcript per gene, matched by position." +
      (fs && fs.w && fs.w.some(function (w) { return w[0] > 0 || w[1] < fs.e - fs.s; })
        ? " The reads are those reaching a breakpoint (the marked stretches of the ruler), drawn at their full length: a part of the panel without reads was not sampled, which is not a coverage of zero." : ""));
  }

  function open(row) {
    var p = panel();
    if (!p) return;
    var id = rowSv(row, window.SV_COLS).id, token = ++state.token;
    state.id = id; state.row = row; state.blob = null;
    p.hidden = false;
    draw();
    paintRows();
    loadBlob(id).then(function (blob) {
      if (token !== state.token || !blob) return;
      state.blob = blob;
      draw();
    });
  }
  function close() {
    var p = panel();
    state.id = null; state.row = null; state.blob = null; state.token++;
    if (p) { p.hidden = true; p.textContent = ""; }
    paintRows();
  }

  // Delegated: the table may not exist yet, and Scroller recycles its rows. The circos selection in
  // _sv.qmd listens for the same click and keeps its own state
  document.addEventListener("click", function (e) {
    if (!e.target.closest || !panel()) return;
    var tr = e.target.closest("#sv-table tbody tr");
    if (!tr || e.target.closest("a, button, input, select, textarea, label")) return;
    if (window.getSelection && String(window.getSelection()).length > 0) return;
    var t = svApi(), d = t && t.row(tr).data();
    if (!d) return;
    if (rowSv(d, window.SV_COLS).id === state.id) close(); else open(d);
  });
  document.addEventListener("keydown", function (e) {
    var p = panel();
    if (e.key === "Escape" && p && !p.hidden && (p.contains(e.target) || e.target === document.body)) close();
  });
  window.addEventListener("resize", function () {
    if (state.row === null) return;
    clearTimeout(resizeTimer);
    resizeTimer = setTimeout(draw, 150);
  });
  if (window.jQuery) {
    window.jQuery(document).on("draw.dt", function (e) { if (e.target === window.svTableElem) paintRows(); });
    // The reads cells drew before svReadsCell existed
    var t0 = svApi();
    if (t0 && window.SV_VIEW_INDEX) { t0.rows().invalidate(); t0.draw(false); }
  }
})();
