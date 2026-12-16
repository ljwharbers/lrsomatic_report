// Read views: an IGV-like pileup under the small-variant table, plus the `reads` evidence cell.
//
// Inlined at the end of templates/per_sample.qmd (like full_table.js); reads what R/pileup.R emits:
//   window.PILEUP_META   {v, window, maxReads, mode, hasNormal, fields: [...]}
//   window.PILEUP_INDEX  {"chr7:140753336:A>T": [counts named by META.fields], ...}
//   #pileup-data         inert JSON {key: base64 of zlib-deflated blob JSON}, parsed on first use
//   #pileup-panel        the host <section> under #snv-table, filled here
// A blob is {v, k, c, s, r, site: [offset, type, alt, len], t: {n, m, mods?, r: [read]}, n: same | null};
// read = [st, en, flags (1 rev, 2 supp, 4 continues left, 8 continues right), mapq, hp, allele, ops, mods?],
// ops a flat [off, val, ...] list: "A" mismatch, -3 deletion starting at off, "+TT"/"+12" insertion after off.
// Methylation (blob v 2, blobSupported()): a sample's `mods` is absent (not extracted), the code lists
// per base family ({"C": ["m", "h"], "A": ["a"]}; {} = none in this window), or "budget" / "error".
// A read with calls has an 8th element, one group per family: [family, off, q..., off, q..., ...], one
// q per code in the sample's order for that family: 0-9 probability bin (q >= 5 <=> P >= 0.5), -1 =
// that code was not printed there. Calls sit on their own base (a reverse read's CpG call is on the G).
// PILEUP_META.mods = {status: ok | absent | unsupported | off | failed, samples, calls, views, reason}.
// Allele classes are decided in R and never re-derived here. Everything is a no-op without
// window.PILEUP_INDEX, since reports without read views inline the same script. Pure helpers are
// exported for tests/js/test-pileup.js; the DOM half only runs when a document exists.
(function () {
  "use strict";

  var SVG_NS = "http://www.w3.org/2000/svg";
  var DEFAULT_FIELDS = ["status", "t_dp", "t_ref", "t_alt", "t_alt_fwd", "t_alt_rev", "t_alt_hp1",
                        "t_alt_hp2", "t_alt_hp0", "n_dp", "n_alt", "rep", "blob"];
  // Haplotype tag in the cell: one haplotype when it holds >= 90% of >= 3 tagged alt reads,
  // "HP1+HP2" when each holds >= 25% of them, nothing in between
  // These thresholds are stated in the README ("What is extracted"): change both together
  var HP_MIN_TAGGED = 3, HP_ONE_SIDE = 0.9, HP_SPLIT = 0.25;
  var STRAND_MIN_ALT = 5, NORMAL_MIN_ALT = 2, HOMOPOLYMER_NOTE = 4, NONREF_STACK = 0.2;
  var ALLELE_RANK = { 2: 0, 3: 1, 1: 2, 0: 3 };
  var ALLELE_NAME = { 0: "does not cover the site", 1: "reference", 2: "alt-like", 3: "other allele" };
  var BASES = { A: 1, C: 1, G: 1, T: 1, N: 1 };

  function num(x) { return x === null || x === undefined || x === "" || isNaN(Number(x)) ? null : Number(x); }
  function esc(s) {
    return String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;").replace(/"/g, "&quot;");
  }
  // DT cells are HTML-escaped text; undo that (and drop any markup) before keying or printing
  function plain(v) {
    if (v === null || v === undefined) return "";
    return String(v).replace(/<[^>]*>/g, "").replace(/&lt;/g, "<").replace(/&gt;/g, ">")
      .replace(/&quot;/g, '"').replace(/&#39;/g, "'").replace(/&amp;/g, "&").trim();
  }

  function rowKey(row, cols) {
    if (!row || !cols) return null;
    var c = cols.chrom, p = cols.pos, r = cols.ref, a = cols.alt;
    if (c === undefined || p === undefined || r === undefined || a === undefined) return null;
    var pos = num(plain(row[p]));
    if (pos === null) return null;
    return plain(row[c]) + ":" + String(pos) + ":" + plain(row[r]) + ">" + plain(row[a]);
  }

  function indexEntry(arr, fields) {
    if (!Array.isArray(arr)) return null;
    fields = fields || DEFAULT_FIELDS;
    var e = {};
    for (var i = 0; i < fields.length; i++) e[fields[i]] = arr[i] === undefined ? null : arr[i];
    return e;
  }

  function hpTag(e) {
    var h1 = num(e.t_alt_hp1), h2 = num(e.t_alt_hp2);
    if (h1 === null || h2 === null || h1 + h2 < HP_MIN_TAGGED) return "";
    var tagged = h1 + h2;
    if (h1 >= HP_ONE_SIDE * tagged) return "HP1";
    if (h2 >= HP_ONE_SIDE * tagged) return "HP2";
    return Math.min(h1, h2) >= HP_SPLIT * tagged ? "HP1+HP2" : "";
  }

  function showNormal(e, hasNormal) { return hasNormal !== false && num(e.n_dp) !== null; }

  // [short label for the text/filter form, sentence for the tooltip]
  function warnings(e, hasNormal) {
    var w = [], alt = num(e.t_alt), f = num(e.t_alt_fwd), r = num(e.t_alt_rev), na = num(e.n_alt);
    if (alt !== null && alt >= STRAND_MIN_ALT && f !== null && r !== null && (f === 0 || r === 0)) {
      w.push(["strand bias", "All " + alt + " alt-like reads are on the " +
              (f === 0 ? "reverse" : "forward") + " strand"]);
    }
    if (showNormal(e, hasNormal) && na !== null && na >= NORMAL_MIN_ALT) {
      w.push(["alt in normal", na + " alt-like reads in the matched normal"]);
    }
    return w;
  }

  function pct(a, b) { return Math.round(100 * a / b) + "%"; }

  function evidenceSentence(e, hasNormal) {
    if (!e) return "No read evidence was extracted for this variant (only the default table's variants are extracted).";
    if (Number(e.status) !== 1) return "Read extraction failed for this variant.";
    var dp = num(e.t_dp), alt = num(e.t_alt), f = num(e.t_alt_fwd), r = num(e.t_alt_rev);
    var h1 = num(e.t_alt_hp1), h2 = num(e.t_alt_hp2), h0 = num(e.t_alt_hp0), out;
    if (!dp) out = "Tumour: no reads cover the site.";
    else {
      out = "Tumour: " + (alt || 0) + " of " + dp + " reads over the site are alt-like (" + pct(alt || 0, dp) + ")";
      if (f !== null && r !== null) out += ", " + f + " forward / " + r + " reverse";
      if (alt && h1 !== null && h2 !== null) {
        out += "; alt reads HP1 " + h1 + " · HP2 " + h2 + " · untagged " + (h0 === null ? 0 : h0);
      }
      out += ".";
    }
    if (showNormal(e, hasNormal)) {
      var nd = num(e.n_dp), na = num(e.n_alt) || 0;
      out += " Normal: " + na + " of " + nd + (na && nd ? " (" + pct(na, nd) + ")" : "") + ".";
    }
    return out;
  }

  function homopolymerNote(e) {
    var rep = e ? num(e.rep) : null;
    return rep !== null && rep >= HOMOPOLYMER_NOTE
      ? "Site lies in " + (/^(8|11|18)/.test(String(rep)) ? "an " : "a ") + rep + "-bp homopolymer — indel calls here are error-prone." : "";
  }

  // Whether a row's read-view button can draw reads: {ok, why} from its PILEUP_INDEX entry (null = no
  // entry). `why` is the button's tooltip. Counts without a drawing (no blob: size budget or
  // --pileup key) still disable it; clicking the row shows those counts
  function viewAvailability(e) {
    if (!e) return { ok: false, why: "No read view: reads were not extracted for this variant" };
    if (Number(e.status) !== 1) return { ok: false, why: "No read view: read extraction failed for this variant" };
    if (!Number(e.blob)) {
      return { ok: false, why: "No read view embedded for this variant (size budget or --pileup mode); click the row for its read counts" };
    }
    return { ok: true, why: "Show the reads around this variant" };
  }

  // The `reads` cell: {text (filter/export), html (display), warn: [sentences], sort: alt fraction or -1}
  function fmtEvidence(e, hasNormal) {
    if (!e) {
      return { text: "", warn: [], sort: -1, html: '<span class="pileup-cell pileup-cell--none" ' +
               'title="No read evidence was extracted for this variant">–</span>' };
    }
    if (Number(e.status) !== 1) {
      return { text: "n/a", warn: [], sort: -1, html: '<span class="pileup-cell pileup-cell--na" ' +
               'title="Read extraction failed for this variant">n/a</span>' };
    }
    var dp = num(e.t_dp), alt = num(e.t_alt);
    var parts = ["T " + (alt === null ? "?" : alt) + "/" + (dp === null ? "?" : dp)];
    var hp = hpTag(e);
    if (hp) parts.push(hp);
    if (showNormal(e, hasNormal)) parts.push("N " + (num(e.n_alt) === null ? "?" : num(e.n_alt)) + "/" + num(e.n_dp));
    var w = warnings(e, hasNormal), core = parts.join(" · ");
    var html = '<span class="pileup-cell" title="' + esc(evidenceSentence(e, hasNormal)) + '">' + esc(core);
    if (w.length) {
      html += ' <span class="pileup-cell__warn" title="' +
              esc(w.map(function (x) { return x[1]; }).join("; ")) + '">!</span>';
    }
    return { text: core + w.map(function (x) { return " · " + x[0]; }).join(""), html: html + "</span>",
             warn: w.map(function (x) { return x[1]; }),
             sort: dp && alt !== null ? alt / dp : -1 };
  }

  function b64ToBytes(b64) {
    var bin = atob(String(b64).replace(/[^A-Za-z0-9+/=]/g, ""));
    var out = new Uint8Array(bin.length);
    for (var i = 0; i < bin.length; i++) out[i] = bin.charCodeAt(i);
    return out;
  }
  function canDecompress(g) {
    g = g || (typeof window !== "undefined" ? window : globalThis);
    return typeof g.DecompressionStream === "function" && typeof g.Response === "function" &&
           typeof g.Blob === "function";
  }
  // R's memCompress(type = "gzip") writes a zlib stream, which is DecompressionStream's "deflate"
  function inflateText(bytes, format) {
    var s = new Blob([bytes]).stream().pipeThrough(new DecompressionStream(format || "deflate"));
    return new Response(s).text();
  }

  function eachOp(ops, fn) {
    if (!Array.isArray(ops)) return;
    for (var k = 0; k + 1 < ops.length; k += 2) fn(Number(ops[k]), ops[k + 1]);
  }
  function hpOf(rd) { var h = Number(rd[4]); return h === 1 || h === 2 ? h : 0; }

  // Groups HP1 / HP2 / untagged (or one unlabelled group), each alt-first (2, 3, 1, 0) then by start
  function groupReads(sample, opts) {
    opts = opts || {};
    var reads = (sample && sample.r) || [], byStart = opts.sort === "start";
    var idx = reads.map(function (r, i) { return i; });
    idx.sort(function (i, j) {
      var a = reads[i], b = reads[j];
      if (!byStart) {
        var d = (ALLELE_RANK[a[5]] === undefined ? 4 : ALLELE_RANK[a[5]]) -
                (ALLELE_RANK[b[5]] === undefined ? 4 : ALLELE_RANK[b[5]]);
        if (d) return d;
      }
      return (a[0] - b[0]) || (i - j);
    });
    var sorted = idx.map(function (i) { return reads[i]; });
    if (opts.group === false) return sorted.length ? [{ hp: -1, label: "", reads: sorted }] : [];
    return [[1, "HP1"], [2, "HP2"], [0, "untagged"]].map(function (g) {
      return { hp: g[0], label: g[1], reads: sorted.filter(function (rd) { return hpOf(rd) === g[0]; }) };
    }).filter(function (g) { return g.reads.length > 0; });
  }

  // Per position over the listed reads: depth (deletions included), A/C/G/T/N = mismatching read
  // bases, del = deleted, ins = insertions after it, ref = depth minus all of those
  function coverage(sample, winLen) {
    var cov = [], i;
    for (i = 0; i < winLen; i++) cov.push({ depth: 0, A: 0, C: 0, G: 0, T: 0, N: 0, del: 0, ins: 0, ref: 0 });
    ((sample && sample.r) || []).forEach(function (rd) {
      var st = Math.max(0, rd[0]), en = Math.min(winLen - 1, rd[1]);
      for (var p = st; p <= en; p++) cov[p].depth++;
      eachOp(rd[6], function (off, val) {
        if (typeof val === "number") {
          for (var q = off; q < off - val; q++) if (q >= st && q <= en) cov[q].del++;
        } else if (String(val).charAt(0) === "+") {
          if (off >= 0 && off < winLen) cov[off].ins++;
        } else if (off >= st && off <= en) {
          var b = String(val).toUpperCase();
          cov[off][BASES[b] ? b : "N"]++;
        }
      });
    });
    cov.forEach(function (c) { c.ref = Math.max(0, c.depth - c.A - c.C - c.G - c.T - c.N - c.del); });
    return cov;
  }

  function homopolymerRun(ref, offset) {
    ref = String(ref || "").toUpperCase();
    if (offset < 0 || offset >= ref.length) return [offset, offset];
    var b = ref.charAt(offset), s = offset, e = offset;
    while (s > 0 && ref.charAt(s - 1) === b) s--;
    while (e < ref.length - 1 && ref.charAt(e + 1) === b) e++;
    return [s, e];
  }
  // An indel's or complex allele's offset is its anchor; the run it sits in starts at the next base, so take the longer of the two
  function siteRun(blob) {
    var o = blob.site[0], run = homopolymerRun(blob.r, o);
    if (blob.site[1] >= 3) {
      var nx = homopolymerRun(blob.r, o + 1);
      if (nx[1] - nx[0] > run[1] - run[0]) run = nx;
    }
    return run;
  }
  // Site columns in window offsets: [from, to) to shade, or a single boundary for an insertion
  function siteSpan(site) {
    var o = site[0], t = site[1], n = Math.max(1, Number(site[3]) || 1);
    if (t === 4) return { line: o + 1 };
    // Deletions and complex alleles: R places the site at the anchor (pileup_sites()), the change starts one base on
    if (t === 3 || t === 5) return { from: o + 1, to: o + 1 + n };
    return { from: o, to: o + n };
  }

  // --- gene models (window.PILEUP_GENES, R/pileup.R) ------------------------------------------
  // A model arrives as [gene, strand, txStart, txEnd, cdsStart, cdsEnd, [exon starts], [exon ends], choice],
  // genomic, 1-based inclusive, exons ascending whatever the strand
  function modelOf(a, id) {
    if (!a) return null;
    return { id: id || "", gene: a[0], strand: a[1] < 0 ? -1 : 1, txStart: a[2], txEnd: a[3],
             cdsStart: num(a[4]), cdsEnd: num(a[5]), starts: a[6] || [], ends: a[7] || [], choice: a[8] || "" };
  }
  function genesFor(G, key) {
    if (!G || !G.by || !G.tx || !Object.prototype.hasOwnProperty.call(G.by, key)) return [];
    return G.by[key].map(function (id) { return modelOf(G.tx[id], id); }).filter(Boolean);
  }
  // Exon number in transcript order: exon i (0-based, ascending) of n is i + 1 on +, n - i on -
  function exonNumber(m, i) { return m.strand < 0 ? m.starts.length - i : i + 1; }

  // The model clipped to a window starting at genomic `s`, `len` bases long, as half-open window
  // offsets: exon [a, b] covers offsets a - s to b - s + 1, so the base after an exon's last (c.N+1
  // on the + strand) is the first offset outside its box
  function clipModel(m, s, len) {
    var clip = function (a, b) {
      var from = Math.max(a - s, 0), to = Math.min(b - s + 1, len);
      return to > from ? [from, to] : null;
    };
    var out = { line: clip(m.txStart, m.txEnd), exons: [] };
    for (var i = 0; i < m.starts.length; i++) {
      var box = clip(m.starts[i], m.ends[i]);
      if (!box) continue;
      var cds = m.cdsStart === null || m.cdsEnd === null ? null
        : (Math.max(m.starts[i], m.cdsStart) <= Math.min(m.ends[i], m.cdsEnd)
           ? clip(Math.max(m.starts[i], m.cdsStart), Math.min(m.ends[i], m.cdsEnd)) : null);
      out.exons.push({ from: box[0], to: box[1], number: exonNumber(m, i), cds: cds });
    }
    return out;
  }

  // Where a genomic position falls in the model: exon k of n (and which UTR, in a coding
  // transcript), intron k of n - 1, or outside it
  function locateInModel(m, pos) {
    var n = m.starts.length;
    if (pos < m.txStart || pos > m.txEnd) {
      var before = (pos < m.txStart) === (m.strand > 0);
      return { kind: before ? "upstream" : "downstream", label: before ? "upstream" : "downstream" };
    }
    for (var i = 0; i < n; i++) {
      if (pos >= m.starts[i] && pos <= m.ends[i]) {
        var utr = null;
        if (m.cdsStart !== null && m.cdsEnd !== null) {
          if (pos < m.cdsStart) utr = m.strand > 0 ? "5′ UTR" : "3′ UTR";
          else if (pos > m.cdsEnd) utr = m.strand > 0 ? "3′ UTR" : "5′ UTR";
        }
        var k = exonNumber(m, i);
        return { kind: "exon", number: k, of: n, utr: utr,
                 label: "exon " + k + " of " + n + (utr ? " (" + utr + ")" : "") };
      }
      if (i + 1 < n && pos > m.ends[i] && pos < m.starts[i + 1]) {
        var j = m.strand < 0 ? n - 1 - i : i + 1;
        return { kind: "intron", number: j, of: n - 1, label: "intron " + j + " of " + (n - 1) };
      }
    }
    return { kind: "exon", label: "" };
  }
  // Genomic position of the site: the first changed base, or the anchor of an insertion
  function sitePos(blob) {
    var sp = siteSpan(blob.site);
    return blob.s + (sp.line !== undefined ? sp.line - 1 : sp.from);
  }
  function modelCaption(m, blob) {
    var where = locateInModel(m, sitePos(blob)).label;
    return m.gene + " · " + m.id + (m.choice ? " (" + m.choice + ")" : "") + " · " +
           (m.strand < 0 ? "− strand" : "+ strand") + (where ? " · " + where : "");
  }

  // --- read colours, captions, legend ------------------------------------------------------------
  // The two selects: [value, what the reader sees]. The values are state; groupReads() reads `sort`
  var COLOUR_BY = [["strand", "strand"], ["haplotype", "haplotype (HP tag)"], ["allele", "allele at the site"]];
  var ORDER_BY = [["allele", "alt-like reads first"], ["start", "by start position"]];
  var ALLELE_CLASS = { 0: "al-off", 1: "al-ref", 2: "al-alt", 3: "al-other" };
  function optionText(list, v) {
    for (var i = 0; i < list.length; i++) if (list[i][0] === v) return list[i][1];
    return list[0][1];
  }
  // The homopolymer run at the site is underlined only from three bases up
  function runDrawn(run) { return !!run && run[1] - run[0] >= 2; }

  // A read's classes: what drawRead() always set (strand tint, supplementary, MAPQ bin, alt accent)
  // with the strand tint replaced by the colour mode's one class. modsOn (methylation marks drawn)
  // leaves the body neutral, so no colour class at all. Strand stays visible in every mode through
  // the pointed end and the hover title
  function readColour(rd, colourBy) {
    if (colourBy === "haplotype") return "hp" + hpOf(rd);
    if (colourBy === "allele") return ALLELE_CLASS[rd[5]] || "al-off";
    return (rd[2] | 0) & 1 ? "rev" : "fwd";
  }
  function readClass(rd, colourBy, modsOn) {
    var f = rd[2] | 0, mq = Number(rd[3]), cls = ["pileup-read"];
    if (!modsOn) cls.push("pileup-read--" + readColour(rd, colourBy));
    if (f & 2) cls.push("pileup-read--supp");
    if (!(mq >= 20)) cls.push(mq >= 1 ? "pileup-mq-low" : "pileup-mq-zero");
    if (rd[5] === 2) cls.push("pileup-read--alt");
    return cls.join(" ");
  }

  // --- methylation (blob v 2) ----------------------------------------------------------------------
  var MOD_ORDER = ["m", "h", "a"];
  var MOD_LABEL = { m: "5mC", h: "5hmC", a: "6mA" };
  var MOD_BASE = { m: "C", h: "C", a: "A" };
  var MOD_MODE_TEXT = { "?": "no mark = no call", ".": "no mark = called unmodified by the caller" };
  function modLabel(c) { return MOD_LABEL[c] || c; }

  // v 1: no methylation; v 2: methylation keys. Anything newer is drawn by nothing here
  function blobSupported(blob) { return !!blob && typeof blob === "object" && (blob.v === 1 || blob.v === 2); }
  function isLayout(x) { return !!x && typeof x === "object" && !Array.isArray(x); }
  function modsMeta(meta) { return meta && isLayout(meta.mods) ? meta.mods : null; }

  // The codes a reader can tick: m, h, a in that order, only those with calls somewhere in the report
  function modCodes(meta) {
    var mm = modsMeta(meta);
    if (!mm || mm.status !== "ok" || !isLayout(mm.calls)) return [];
    return MOD_ORDER.filter(function (c) { return Number(mm.calls[c]) > 0; });
  }
  // Ticked, by value (unticking leaves a false entry), in modCodes() order
  function tickedCodes(state, meta) {
    var on = (state && state.mods) || {};
    return modCodes(meta).filter(function (c) { return on[c] === true; });
  }
  // The panel's one line when methylation was looked for and could not be read; nothing for off/absent
  function modStatusNote(meta) {
    var mm = modsMeta(meta);
    if (!mm || (mm.status !== "unsupported" && mm.status !== "failed")) return null;
    var why = mm.reason ? String(mm.reason).trim().replace(/\.+$/, "") : "";
    return "Methylation calls could not be read" + (why ? " (" + why + ")" : "") +
           " — this is not the same as unmethylated.";
  }

  // The family a code travels in, and its place among that family's codes
  function modFamily(layout, code) {
    if (!isLayout(layout)) return null;
    for (var f in layout) {
      if (!Object.prototype.hasOwnProperty.call(layout, f) || !Array.isArray(layout[f])) continue;
      var at = layout[f].indexOf(code);
      if (at >= 0) return { base: f, codes: layout[f], at: at };
    }
    return null;
  }
  // One read's calls for one code: [{off, q, other, canon}]. q is -1 where only a sibling code of the
  // family was printed. Probabilities are bin midpoints, (q + 0.5) / 10, summed in twentieths so that
  // 1 - 0.95 is 0.05 and not 0.050000000000000044: other = the siblings', canon = what is left unmodified
  function readMods(rd, layout, code) {
    var fam = modFamily(layout, code), out = [];
    if (!fam || !rd || !Array.isArray(rd[7])) return out;
    var k = fam.codes.length;
    rd[7].forEach(function (grp) {
      if (!Array.isArray(grp) || grp[0] !== fam.base) return;
      for (var i = 1; i + k < grp.length; i += k + 1) {
        var all = 0, sib = 0, printed = false;
        for (var j = 0; j < k; j++) {
          var q = Number(grp[i + 1 + j]);
          if (!(q >= 0)) continue;
          printed = true;
          all += 2 * q + 1;
          if (j !== fam.at) sib += 2 * q + 1;
        }
        if (!printed) continue;
        var own = Number(grp[i + 1 + fam.at]);
        out.push({ off: Number(grp[i]), q: own >= 0 ? own : -1, other: sib / 20, canon: Math.max(0, 20 - all) / 20 });
      }
    });
    return out;
  }
  // hi: the code itself at P >= 0.5; lo: unmodified at >= 0.5; amb: neither, or the code was not printed
  // here (only a sibling was), or a sibling dominates (5mC ticked on a 5hmC base is not "unmethylated").
  // conf bins the deciding probability: 3 >= 0.8, 2 >= 0.6, 1 >= 0.5; amb draws as an outline, conf 1
  function modClass(e) {
    var q = e ? Number(e.q) : -1;
    if (q >= 5) return { kind: "hi", conf: q >= 8 ? 3 : q >= 6 ? 2 : 1 };
    var c = q >= 0 ? Math.round(Number(e.canon) * 20) : -1;
    if (c >= 10) return { kind: "lo", conf: c >= 16 ? 3 : c >= 12 ? 2 : 1 };
    return { kind: "amb", conf: 1 };
  }
  // One sample's note while codes are ticked, or null. label is "Tumour" / "Normal"
  function modNote(sample, label, ticked, meta) {
    if (!sample || !ticked || !ticked.length) return null;
    var lay = sample.mods, who = String(label || "").toLowerCase();
    if (lay === "budget") return "Methylation left out of this view (size budget).";
    if (lay === "error") return "Methylation could not be read for this view.";
    if (lay === undefined || lay === null) {
      var mm = modsMeta(meta);
      return mm && mm.status === "ok" ? "The " + who + " alignment carries no methylation calls." : null;
    }
    if (!isLayout(lay)) return null;
    var missing = ticked.filter(function (c) { return !modFamily(lay, c); });
    return missing.length ? "No " + missing.map(modLabel).join(" or ") + " calls on the " + who +
                            " reads in this window." : null;
  }
  // "5mC: 6 calls, 5 ≥ 50%" per ticked code, for the read's hover title
  function modSummary(rd, layout, codes) {
    if (!isLayout(layout)) return [];
    return (codes || []).map(function (c) {
      var calls = readMods(rd, layout, c).filter(function (e) { return e.q >= 0; });
      var hi = calls.filter(function (e) { return e.q >= 5; }).length;
      return modLabel(c) + ": " + (calls.length ? calls.length + (calls.length === 1 ? " call, " : " calls, ") +
                                   hi + " ≥ 50%" : "no calls");
    });
  }

  // layout / codes only while methylation is ticked: the sample's `mods` and tickedCodes()
  function readTitle(rd, layout, codes) {
    var f = rd[2] | 0, hp = hpOf(rd);
    return [(f & 1) ? "Reverse strand" : "Forward strand", "MAPQ " + rd[3], hp ? "HP" + hp : "untagged",
            ALLELE_NAME[rd[5]] || "allele unknown"].concat(f & 2 ? ["supplementary"] : [],
                                                         modSummary(rd, layout, codes)).join(" · ");
  }

  function nReads(k) { return k + (k === 1 ? " read" : " reads"); }
  // A sample's caption. n = reads in the window, m = reads drawn, dp = reads over the site (the
  // index's t_dp / n_dp, counted before downsampling). R keeps the reads over the site first and
  // then fills up with the others by read name, so when m < n either every read over the site is
  // drawn, or only reads over the site are. Without dp the caption speaks of the window only
  function sampleCaption(smp, dp, label) {
    var rows = ((smp && smp.r) || []).length;
    var n = num(smp && smp.n) === null ? rows : num(smp.n), m = num(smp && smp.m) === null ? rows : num(smp.m);
    var head = label + " · ";
    dp = num(dp);
    if (dp === null) return head + (m < n ? m + " of " + nReads(n) + " in the window drawn" : nReads(n) + " in the window");
    dp = Math.min(dp, n);
    var others = n - dp;
    if (m >= n) {
      if (!dp) return head + "no reads over the site, " + nReads(n) + " in the window";
      return head + nReads(dp) + " over the site" + (others ? ", " + others + " more in the window" : "");
    }
    if (!dp) return head + "no reads over the site; " + m + " of " + nReads(n) + " in the window drawn";
    if (dp <= m) return head + "all " + nReads(dp) + " over the site drawn, " + (m - dp) + " of " + others + " others";
    return head + m + " of " + nReads(dp) + " over the site drawn (chosen by read name, not allele)" +
           (others ? "; " + others + " more in the window not drawn" : "");
  }

  // The coverage track's scale, in the gutter: it counts the reads drawn, which says so when that is not all
  function coverageLabel(max, m, n) {
    return "[0–" + max + "]" + (num(m) !== null && num(n) !== null && m < n ? " drawn" : "");
  }

  // How a code's unmarked positions read, from the tumour's MM mode, else the normal's ("?" or ".").
  // Neither (R writes {} for an alignment whose probe was inconclusive) reads as "?": no mark = no
  // call never lets a missing mark pass for unmethylated
  function modMode(meta, code) {
    var s = (modsMeta(meta) || {}).samples || {};
    var t = s.t && s.t[code], n = s.n && s.n[code];
    return MOD_MODE_TEXT[t] ? t : MOD_MODE_TEXT[n] ? n : "?";
  }
  // The methylation part of the legend, for the ticked codes
  function modLegend(codes, meta, sw, tx) {
    codes.forEach(function (c) { sw("mod-hi", modLabel(c) + " modified"); sw("mod-lo", modLabel(c) + " unmodified"); });
    sw("mod-amb", "uncertain or another modification (grey outline)");
    tx("paler = less certain");
    var byBase = {};
    codes.forEach(function (c) { (byBase[MOD_BASE[c]] = byBase[MOD_BASE[c]] || []).push(c); });
    Object.keys(byBase).forEach(function (b) {
      var cs = byBase[b];
      if (cs.length > 1) {
        tx(cs.map(modLabel).join(" upper, ") + " lower half of a mark; thin rows show the likelier one");
      }
    });
    var byMode = {}, modes = [];
    codes.forEach(function (c) {
      var m = modMode(meta, c);
      if (!m) return;
      if (!byMode[m]) { byMode[m] = []; modes.push(m); }
      byMode[m].push(modLabel(c));
    });
    modes.forEach(function (m) { tx(byMode[m].join(", ") + ": " + MOD_MODE_TEXT[m]); });
    if (byBase.C) tx("on reverse-strand reads a CpG's call sits on its G");
  }

  // The legend of one drawn view, as data: {kind: "swatch" | "text" | "state", cls, text}. "state"
  // is printed only (the controls it repeats are hidden in print). `meta` is PILEUP_META; the
  // ticked methylation codes come from state.mods. While any is ticked the read bodies are neutral,
  // so the colour mode's swatches give way to one neutral swatch
  function legendItems(state, meta, hasGenes, siteRunDrawn) {
    state = state || {};
    var colourBy = state.colourBy || "strand", out = [], codes = tickedCodes(state, meta);
    var sw = function (c, t) { out.push({ kind: "swatch", cls: "pileup-sw pileup-sw--" + c, text: t }); };
    var tx = function (t) { out.push({ kind: "text", cls: "", text: t }); };
    if (codes.length) {
      sw("neutral", "read (grey while methylation is shown)");
    } else if (colourBy === "haplotype") {
      sw("hp1", "HP1"); sw("hp2", "HP2"); sw("hp0", "untagged (no HP tag)");
    } else if (colourBy === "allele") {
      sw("al-alt", "alt-like"); sw("al-ref", "reference"); sw("al-other", "other allele");
      sw("al-off", "does not reach the site");
    } else {
      sw("fwd", "forward"); sw("rev", "reverse");
    }
    ["A", "C", "G", "T", "N"].forEach(function (b) { sw(b.toLowerCase(), b); });
    sw("del", "deletion");
    sw("ins", "insertion");
    sw("alt-edge", "alt-like read (left edge)");
    sw("other-edge", "other allele (grey left edge)");
    sw("site", "the variant's bases (shaded band)");
    if (siteRunDrawn) sw("hp-run", "homopolymer run at the site (underline)");
    if (codes.length) modLegend(codes, meta, sw, tx);
    tx("pointed end = read ends here, in its direction; square end at the window edge = continues past it");
    tx("MAPQ ≥20 solid · 1–19 faded · 0 faint · dashed = supplementary");
    if (hasGenes) tx("gene: thick box = coding exon · thin = UTR / non-coding · line = intron, arrows along the strand");
    var grouped = state.group !== false;
    if (grouped) tx("Groups: HP1, HP2 from the phasing tag; untagged = not phased. Group counts are reads drawn.");
    out.push({ kind: "state", cls: "", text: (codes.length ? "Methylation shown: " + codes.map(modLabel).join(", ")
                                                           : "Colour: " + optionText(COLOUR_BY, colourBy)) +
               " · order: " + optionText(ORDER_BY, state.sort) + " · " + (grouped ? "grouped by haplotype" : "not grouped") });
    return out;
  }

  var RULER_H = 22, REF_H = 18, SAMPLE_GAP = 10, LABEL_H = 15, COV_H = 30, GROUP_GAP = 5;
  var STRIP_H = 34, GENE_LANE_H = 17;
  function rowHeight(rows) { return Math.max(2, Math.min(7, Math.floor(300 / Math.max(rows, 1)))); }

  // Vertical layout only (x depends on the container width): y of every block, row height per sample.
  // opts: group, sort (groupReads), genes, dp = {t, n} reads over the site for the captions
  function layoutPileup(blob, opts) {
    // With gene models: a whole-transcript strip above the ruler (the first model, the variant's own
    // gene when it has one) and one lane per model under the reference. Without, the layout is unchanged
    var genes = (opts && opts.genes) || [], dps = (opts && opts.dp) || {};
    var stripH = genes.length ? STRIP_H : 0, geneY = stripH + RULER_H + REF_H;
    var y = geneY + genes.length * GENE_LANE_H, samples = [];
    [["t", "Tumour"], ["n", "Normal"]].forEach(function (s) {
      var smp = blob[s[0]];
      if (!smp) return;
      var rows = (smp.r || []).length, h = rowHeight(rows), groups = groupReads(smp, opts);
      var n = num(smp.n) === null ? rows : num(smp.n), m = num(smp.m) === null ? rows : num(smp.m);
      var out = { key: s[0], label: sampleCaption(smp, dps[s[0]], s[1]), n: n, m: m, rows: rows, rowH: h,
                  pitch: h + (h >= 4 ? 1 : 0), groups: groups, y: y + SAMPLE_GAP };
      out.covY = out.y + LABEL_H;
      out.covH = COV_H;
      y = out.covY + COV_H + 4;
      groups.forEach(function (g) { g.y = y; g.height = g.reads.length * out.pitch; y += g.height + GROUP_GAP; });
      samples.push(out);
    });
    return { winLen: String(blob.r || "").length, stripY: 0, stripH: stripH, rulerY: stripH,
             refY: stripH + RULER_H, refH: REF_H, geneY: geneY, geneLaneH: GENE_LANE_H, genes: genes,
             samples: samples, height: y + 4 };
  }

  var api = { rowKey: rowKey, indexEntry: indexEntry, fmtEvidence: fmtEvidence,
              evidenceSentence: evidenceSentence, homopolymerNote: homopolymerNote,
              b64ToBytes: b64ToBytes, canDecompress: canDecompress, inflateText: inflateText,
              groupReads: groupReads, coverage: coverage, layoutPileup: layoutPileup,
              homopolymerRun: homopolymerRun, siteRun: siteRun, siteSpan: siteSpan,
              modelOf: modelOf, genesFor: genesFor, clipModel: clipModel, locateInModel: locateInModel,
              sitePos: sitePos, modelCaption: modelCaption, readClass: readClass, readTitle: readTitle,
              sampleCaption: sampleCaption, coverageLabel: coverageLabel, legendItems: legendItems,
              runDrawn: runDrawn, COLOUR_BY: COLOUR_BY, ORDER_BY: ORDER_BY,
              blobSupported: blobSupported, modCodes: modCodes, tickedCodes: tickedCodes,
              modStatusNote: modStatusNote, readMods: readMods, modClass: modClass, modNote: modNote,
              MOD_LABEL: MOD_LABEL, viewAvailability: viewAvailability };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  if (typeof window === "undefined") return;

  function meta() { return window.PILEUP_META || {}; }
  var memo = { idx: null, ev: {} };
  function evidenceFor(key) {
    var idx = window.PILEUP_INDEX;
    if (memo.idx !== idx) { memo.idx = idx; memo.ev = {}; }
    var k = String(key);
    if (!memo.ev[k]) {
      var arr = key !== null && Object.prototype.hasOwnProperty.call(idx, k) ? idx[k] : null;
      var entry = indexEntry(arr, meta().fields);
      memo.ev[k] = { entry: entry, fmt: fmtEvidence(entry, meta().hasNormal) };
    }
    return memo.ev[k];
  }

  window.pileupCell = function (row, type) {
    var numeric = type === "sort" || type === "type";
    try {
      if (!window.PILEUP_INDEX) return numeric ? -1 : "";
      var f = evidenceFor(rowKey(row, window.SNV_COLS)).fmt;
      return type === "display" ? f.html : numeric ? f.sort : f.text;
    } catch (err) {
      return numeric ? -1 : "";
    }
  };
  // The read-view button of the row buttons column (_smallvariants.qmd): {ok, why}, or null before PILEUP_INDEX exists. Pure in the row, like pileupCell, since DT renders a cell once per <tr>
  window.pileupViewState = function (row) {
    try {
      if (!window.PILEUP_INDEX) return null;
      return viewAvailability(evidenceFor(rowKey(row, window.SNV_COLS)).entry);
    } catch (err) {
      return null;
    }
  };
  window.pileupOpen = function (key) { if (window.PILEUP_INDEX && key) open(String(key), null); };
  if (typeof document === "undefined") return;

  // --- DOM -----------------------------------------------------------------------------------
  var GUTTER = 74;   // fits "untagged · 150" at 9 px
  // mods: methylation code -> ticked. Like the other controls it lasts across variants, not across visits
  var state = { key: null, row: null, blob: null, token: 0, colourBy: "haplotype", group: true, sort: "allele",
                mods: {}, width: 0 };
  var dataMap = null, blobCache = {}, ui = null, resizeTimer = null;

  function el(name, attrs, parent, text) {
    var n = document.createElementNS(SVG_NS, name);
    for (var k in attrs) if (attrs[k] !== null && attrs[k] !== undefined) n.setAttribute(k, attrs[k]);
    if (text !== undefined) n.textContent = text;
    if (parent) parent.appendChild(n);
    return n;
  }
  function h(tag, cls, parent, text) {
    var n = document.createElement(tag);
    if (cls) n.className = cls;
    if (text !== undefined) n.textContent = text;
    if (parent) parent.appendChild(n);
    return n;
  }
  function r1(x) { return Math.round(x * 10) / 10; }
  function baseCls(b) { b = String(b).toUpperCase(); return "pileup-b-" + (BASES[b] ? b : "N"); }

  function dtApi(node) {
    try {
      var $ = window.jQuery;
      return node && $ && $.fn.dataTable && $.fn.dataTable.isDataTable(node) ? $(node).DataTable() : null;
    } catch (err) { return null; }
  }
  function snvApi() {
    var host = document.getElementById("snv-table");
    return dtApi(window.snvTableElem ||
                 (host && (host.querySelector(".dataTables_scrollBody table") || host.querySelector("table"))));
  }

  // Selection class and keyboard focusability, re-applied on every draw: Scroller recycles <tr>s
  function paintRows(t) {
    var host = document.getElementById("snv-table");
    if (host) host.classList.add("pileup-enabled");
    if (!t) return;
    Array.prototype.forEach.call(t.table().body().rows, function (tr) {
      var d = t.row(tr).data();
      if (d) tr.tabIndex = 0;
      tr.classList.toggle("pileup-selected", !!d && state.key !== null && rowKey(d, window.SNV_COLS) === state.key);
    });
  }

  function findRow(key) {
    var t = snvApi(), hit = null;
    if (!t) return null;
    t.rows().data().each(function (d) { if (!hit && rowKey(d, window.SNV_COLS) === key) hit = d; });
    return hit;
  }

  function skeleton(p) {
    if (ui) return ui;
    ui = {};
    p.tabIndex = -1;   // focus lands here when stepping recycles the focused row
    var head = h("div", "pileup-panel__head", p);
    ui.title = h("div", "pileup-panel__title", head);
    var ctl = h("div", "pileup-panel__controls", head);
    var select = function (label, opts, value) {
      var l = h("label", "pileup-ctl", ctl, label + " "), s = h("select", null, l);
      opts.forEach(function (o) { h("option", null, s, o[1]).value = o[0]; });
      s.value = value;
      return s;
    };
    ui.colour = select("Colour reads by:", COLOUR_BY, state.colourBy);
    ui.colourHint = h("span", "pileup-ctl__hint", ui.colour.parentNode, " (reads grey while methylation is shown)");
    ui.colourHint.hidden = true;
    var lab = h("label", "pileup-ctl", ctl);
    lab.title = "HP1 and HP2 are the phasing tags on each read; untagged reads could not be phased";
    ui.group = h("input", null, lab);
    ui.group.type = "checkbox";
    ui.group.checked = state.group;
    lab.appendChild(document.createTextNode(" Group by haplotype"));
    ui.sort = select("Order:", ORDER_BY, state.sort);
    // Methylation: one tick per code the report carries calls for, all off until the reader asks
    ui.mods = {};
    var codes = modCodes(meta());
    if (codes.length) {
      var mg = h("span", "pileup-ctl pileup-mods", ctl, "Methylation:");
      mg.setAttribute("role", "group");
      mg.title = "Per-read modification calls from the MM/ML tags, drawn on their own base";
      codes.forEach(function (c) {
        var ml = h("label", "pileup-mods__opt", mg), cb = h("input", null, ml);
        cb.type = "checkbox";
        cb.checked = state.mods[c] === true;
        ml.appendChild(document.createTextNode(" " + modLabel(c)));
        cb.addEventListener("change", function () { state.mods[c] = cb.checked; syncMods(); redraw(); });
        ui.mods[c] = cb;
      });
    }
    ui.prev = h("button", "pileup-btn", ctl, "‹ prev");
    ui.next = h("button", "pileup-btn", ctl, "next ›");
    ui.close = h("button", "pileup-btn pileup-btn--close", ctl, "close");
    [ui.prev, ui.next, ui.close].forEach(function (b) { b.type = "button"; });
    ui.prev.setAttribute("aria-label", "Previous variant in the table");
    ui.next.setAttribute("aria-label", "Next variant in the table");
    ui.close.setAttribute("aria-label", "Close the read view");
    ui.evidence = h("p", "pileup-panel__evidence", p);
    ui.notes = h("p", "pileup-panel__note", p);
    ui.modNotes = h("p", "pileup-panel__note", p);   // per view, filled in redraw() (needs the blob)
    ui.modStatus = h("p", "pileup-panel__note", p);
    say(ui.modStatus, modStatusNote(meta()) || "");
    ui.plot = h("div", "pileup-panel__plot", p);
    ui.legend = h("p", "pileup-legend", p);   // filled per redraw (legendItems)
    ui.colour.addEventListener("change", function () { state.colourBy = ui.colour.value; redraw(); });
    ui.group.addEventListener("change", function () { state.group = ui.group.checked; redraw(); });
    ui.sort.addEventListener("change", function () { state.sort = ui.sort.value; redraw(); });
    ui.prev.addEventListener("click", function () { step(-1); });
    ui.next.addEventListener("click", function () { step(1); });
    ui.close.addEventListener("click", function () { close(true); });
    if (window.ResizeObserver) new ResizeObserver(onResize).observe(ui.plot);
    window.addEventListener("resize", onResize);
    syncMods();
    return ui;
  }

  // While methylation is shown the read bodies are neutral, so the colour select has nothing to
  // do; state.colourBy is left alone and comes back when the last tick is cleared
  function syncMods() {
    var on = tickedCodes(state, meta()).length > 0;
    ui.colour.disabled = on;
    ui.colourHint.hidden = !on;
  }

  function onResize() {
    clearTimeout(resizeTimer);
    resizeTimer = setTimeout(function () {
      if (state.blob && ui && Math.floor(ui.plot.clientWidth) !== state.width) redraw();
    }, 150);
  }

  function say(node, text) { node.textContent = text; node.hidden = !text; }
  function reveal(p) {
    var r = p.getBoundingClientRect();
    if (r.top < 0 || r.bottom > window.innerHeight) {
      p.scrollIntoView({ block: r.height > window.innerHeight ? "start" : "nearest", behavior: "smooth" });
    }
  }

  function open(key, row, stepping) {
    var p = document.getElementById("pileup-panel");
    if (!p || !window.PILEUP_INDEX) return;
    skeleton(p);
    var cols = window.SNV_COLS || {};
    row = row || findRow(key);
    state.key = key; state.row = row; state.blob = null;
    var token = ++state.token, ev = evidenceFor(key).entry;
    ui.title.textContent = "";
    if (row && cols.symbol !== undefined) h("strong", null, ui.title, plain(row[cols.symbol]) || "—");
    ["hgvsc", "hgvsp"].forEach(function (c) {
      if (row && cols[c] !== undefined && plain(row[cols[c]])) h("span", "pileup-panel__hgvsp", ui.title, plain(row[cols[c]]));
    });
    h("code", null, ui.title, key);
    say(ui.evidence, evidenceSentence(ev, meta().hasNormal));
    var cautions = [homopolymerNote(ev)].concat(evidenceFor(key).fmt.warn.map(function (w) { return "Caution: " + w + "."; }));
    say(ui.notes, cautions.filter(Boolean).join(" "));
    say(ui.modNotes, "");
    ui.plot.textContent = "";
    ui.legend.hidden = true;
    p.hidden = false;
    paintRows(snvApi());
    if (!stepping) reveal(p);
    if (!ev || Number(ev.status) !== 1) return;
    if (!dataMap) {
      var holder = document.getElementById("pileup-data");
      try { dataMap = holder ? JSON.parse(holder.textContent) : {}; } catch (err) { dataMap = {}; }
    }
    var b64 = Object.prototype.hasOwnProperty.call(dataMap, key) ? dataMap[key] : null;
    var msg = h("p", "pileup-panel__status", ui.plot);
    if (!Number(ev.blob) || !b64) { msg.textContent = "No read view embedded for this variant (size budget or --pileup mode)."; return; }
    if (!canDecompress()) { msg.textContent = "Drawing the reads needs a newer browser (one with DecompressionStream); the counts above still apply."; return; }
    msg.textContent = "Loading reads…";
    var got = blobCache[key] ? Promise.resolve(blobCache[key])
      : inflateText(b64ToBytes(b64), "deflate").then(function (t) { return (blobCache[key] = JSON.parse(t)); });
    got.then(function (blob) {
      if (token !== state.token) return;
      if (!blobSupported(blob)) {
        msg.textContent = "This read view was written by a newer version of the report and cannot be drawn here.";
        return;
      }
      state.blob = blob;
      redraw();   // how many reads are drawn is in each sample's caption
      if (!stepping) reveal(p);   // again, now that the plot has its height
    }).catch(function (err) {
      if (token === state.token) msg.textContent = "Could not unpack the read view (" + err.message + ").";
    });
  }

  function close(focusRow) {
    var p = document.getElementById("pileup-panel"), key = state.key;
    if (p) p.hidden = true;
    state.key = null; state.blob = null; state.token++;
    var t = snvApi();
    paintRows(t);
    if (!focusRow || !t) return;
    Array.prototype.some.call(t.table().body().rows, function (tr) {
      var d = t.row(tr).data();
      if (d && rowKey(d, window.SNV_COLS) === key) { tr.focus(); return true; }
      return false;
    });
  }

  // Position of the open variant among the filtered, ordered rows
  function position() {
    var t = snvApi();
    if (!t || state.key === null) return null;
    var sel = t.rows({ search: "applied", order: "applied" });
    var data = sel.data().toArray(), at = -1;
    for (var i = 0; i < data.length && at < 0; i++) if (rowKey(data[i], window.SNV_COLS) === state.key) at = i;
    return { t: t, data: data, idx: sel.indexes().toArray(), at: at };
  }
  // No disabled state at the ends: a focused button that turns disabled drops focus and keys with it
  function step(d) {
    var pos = position();
    if (!pos || !pos.data.length) return;
    var j = pos.at < 0 ? (d > 0 ? 0 : pos.data.length - 1) : pos.at + d;
    if (j < 0 || j >= pos.data.length) return;
    var r = pos.t.row(pos.idx[j]), node = r.node(), body = node && node.closest(".dataTables_scrollBody");
    var visible = false;
    if (node && body) {
      var a = node.getBoundingClientRect(), b = body.getBoundingClientRect();
      visible = a.top >= b.top && a.bottom <= b.bottom;
    }
    try { if (!visible && r.scrollTo) r.scrollTo(false); } catch (err) { /* Scroller absent */ }
    var key = rowKey(pos.data[j], window.SNV_COLS), p = document.getElementById("pileup-panel");
    if (!key) return;
    open(key, pos.data[j], true);
    if (p && !p.contains(document.activeElement)) p.focus({ preventScroll: true });
  }

  function redraw() {
    if (!ui || !state.blob) return;
    state.width = Math.floor(ui.plot.clientWidth);
    ui.plot.textContent = "";
    var ev = evidenceFor(state.key).entry || {}, ticked = tickedCodes(state, meta());
    var lay = layoutPileup(state.blob, { group: state.group, sort: state.sort,
                                         genes: genesFor(window.PILEUP_GENES, state.key),
                                         dp: { t: ev.t_dp, n: ev.n_dp } });
    ui.plot.appendChild(drawPileup(state.blob, lay, Math.max(320, state.width || 800), ticked));
    drawLegend(legendItems(state, meta(), lay.genes.length > 0, runDrawn(siteRun(state.blob))));
    // A view-wide "budget" is written to both samples: say it once
    var notes = [];
    [["t", "Tumour"], ["n", "Normal"]].forEach(function (s) {
      var n = modNote(state.blob[s[0]], s[1], ticked, meta());
      if (n && notes.indexOf(n) < 0) notes.push(n);
    });
    say(ui.modNotes, notes.join(" "));
  }

  function drawLegend(items) {
    ui.legend.textContent = "";
    items.forEach(function (it) {
      var n = h("span", "pileup-legend__item" + (it.kind === "state" ? " pileup-legend__state" : ""), ui.legend);
      if (it.kind === "swatch") h("span", it.cls, n);
      n.appendChild(document.createTextNode(it.text));
    });
    ui.legend.hidden = false;
  }

  function drawPileup(blob, lay, W, ticked) {
    var L = Math.max(lay.winLen, 1), px = (W - GUTTER) / L, H = lay.height;
    var X = function (o) { return r1(GUTTER + o * px); };
    ticked = ticked || [];
    var svg = el("svg", { "class": "pileup-svg" + (ticked.length ? " pileup-svg--mods" : ""), width: W, height: H,
                          viewBox: "0 0 " + W + " " + H,
                          role: "img", "aria-label": "Reads at " + blob.k });
    if (lay.genes && lay.genes.length) drawStrip(svg, lay.genes[0], blob, lay, W);
    // Ruler: chromosome, then ticks at round positions roughly every 90 px
    var g = el("g", { "class": "pileup-ruler", transform: lay.rulerY ? "translate(0," + lay.rulerY + ")" : null }, svg);
    el("text", { x: 2, y: 13, "class": "pileup-gutter-label" }, g, blob.c);
    el("line", { x1: GUTTER, x2: W, y1: 18.5, y2: 18.5 }, g);
    var raw = L / Math.max(2, Math.floor((W - GUTTER) / 90)), mag = Math.pow(10, Math.floor(Math.log10(raw)));
    var stp = [1, 2, 5, 10].map(function (m) { return m * mag; }).filter(function (s) { return s >= raw; })[0] || 10 * mag;
    stp = Math.max(1, Math.round(stp));
    for (var o = (stp - (blob.s % stp)) % stp; o < L; o += stp) {
      var tx = X(o + 0.5);
      el("line", { x1: tx, x2: tx, y1: 15, y2: 18.5 }, g);
      if (tx < W - 34) el("text", { x: tx, y: 12, "text-anchor": "middle" }, g, (blob.s + o).toLocaleString("en-US"));
    }
    // Reference: letters when they fit, colour blocks otherwise; the site's homopolymer run underlined
    var rg = el("g", { "class": "pileup-ref" }, svg), ry = lay.refY;
    el("text", { x: 2, y: ry + 11, "class": "pileup-gutter-label" }, rg, "Ref");
    for (var i = 0; i < L; i++) {
      var b = blob.r.charAt(i);
      if (px >= 7) el("text", { x: X(i + 0.5), y: ry + 11, "text-anchor": "middle", "class": "pileup-letter " + baseCls(b) }, rg, b);
      else el("rect", { x: X(i), y: ry + 3, width: r1(Math.max(px, 0.6)), height: 9, "class": baseCls(b) }, rg);
    }
    var run = siteRun(blob);
    if (runDrawn(run)) el("line", { x1: X(run[0]), x2: X(run[1] + 1), y1: ry + 15, y2: ry + 15, "class": "pileup-hp-run" }, rg);

    (lay.genes || []).forEach(function (m, k) { drawGene(svg, m, blob, lay.geneY + k * lay.geneLaneH, L, X, px, W); });

    lay.samples.forEach(function (s) {
      var smp = blob[s.key], sg = el("g", { "class": "pileup-sample pileup-sample--" + s.key }, svg);
      var mk = ticked.length ? { codes: ticked, layout: smp.mods } : null;   // a string layout draws no marks
      if (s.key !== lay.samples[0].key) el("line", { x1: 0, x2: W, y1: s.y - 4.5, y2: s.y - 4.5, "class": "pileup-sep" }, sg);
      el("text", { x: 2, y: s.y + 11, "class": "pileup-sample-label" }, sg, s.label);
      drawCoverage(sg, coverage(smp, L), s, X, px, blob);
      var lastLabel = -Infinity;
      s.groups.forEach(function (gr) {
        if (gr.label) {
          var ly = Math.max(gr.y + 8, lastLabel + 10);
          if (ly <= gr.y + gr.height + GROUP_GAP + 4) {
            el("text", { x: 2, y: ly, "class": "pileup-group-label" }, sg, gr.label + " · " + gr.reads.length);
            lastLabel = ly;
          }
        }
        gr.reads.forEach(function (rd, k) { drawRead(sg, rd, X, px, gr.y + k * s.pitch, s.rowH, blob, mk); });
      });
    });
    // The site band goes on top, translucent, through every track below the ruler
    var sp = siteSpan(blob.site);
    if (sp.line !== undefined) {
      var sw = Math.max(4, px * 0.6);   // translucent, so the insertion I-beams stay visible through it
      el("rect", { x: r1(X(sp.line) - sw / 2), y: lay.refY, width: r1(sw), height: H - lay.refY, "class": "pileup-site pileup-site--ins" }, svg);
    }
    else el("rect", { x: X(sp.from), y: lay.refY, width: r1(Math.max((sp.to - sp.from) * px, 1.5)), height: H - lay.refY, "class": "pileup-site" }, svg);
    return svg;
  }

  function clipLabel(t, n) { t = String(t); return t.length > n ? t.slice(0, n - 1) + "…" : t; }

  // One transcript in the window: intron line with strand chevrons, exons as thin boxes (UTR) with
  // the coding part thick, and the exon number where the box is wide enough to hold it
  function drawGene(svg, m, blob, y, L, X, px, W) {
    var g = el("g", { "class": "pileup-gene" }, svg), mid = y + 8, c = clipModel(m, blob.s, L);
    el("title", {}, g, modelCaption(m, blob));
    el("text", { x: 2, y: mid + 3.5, "class": "pileup-gutter-label pileup-gene-name" }, g, clipLabel(m.gene, 12));
    if (!c.line) return;
    var x0 = X(c.line[0]), x1 = X(c.line[1]);
    el("line", { x1: x0, x2: x1, y1: mid, y2: mid, "class": "pileup-gene-line" }, g);
    var d = "", dir = m.strand < 0 ? -1 : 1;
    for (var cx = Math.max(x0, GUTTER) + 22; cx < x1 - 6; cx += 44) {
      d += "M" + r1(cx - 2.5 * dir) + " " + (mid - 3) + "L" + r1(cx + 2.5 * dir) + " " + mid + "L" + r1(cx - 2.5 * dir) + " " + (mid + 3);
    }
    // Chevrons under the boxes: they mark the strand along introns; inside an exon the strip's caption says it
    if (d) el("path", { d: d, "class": "pileup-gene-chevron" }, g);
    c.exons.forEach(function (e) {
      el("rect", { x: X(e.from), y: mid - 3, width: r1(Math.max((e.to - e.from) * px, 1)), height: 6, "class": "pileup-exon pileup-exon--utr" }, g);
      if (e.cds) el("rect", { x: X(e.cds[0]), y: mid - 6.5, width: r1(Math.max((e.cds[1] - e.cds[0]) * px, 1)), height: 13, "class": "pileup-exon pileup-exon--cds" }, g);
    });
    c.exons.forEach(function (e) {
      var w = (e.to - e.from) * px;
      if (w >= 46) el("text", { x: r1((X(e.from) + X(e.to)) / 2), y: mid + 3.5, "text-anchor": "middle",
                                "class": "pileup-exon-label" + (e.cds ? " pileup-exon-label--cds" : "") }, g, "exon " + e.number);
    });
  }

  // The whole transcript above the ruler, at its own scale: every exon, a bracket for the window
  // and a marker at the variant, with the caption saying which transcript and which exon or intron
  function drawStrip(svg, m, blob, lay, W) {
    var g = el("g", { "class": "pileup-strip" }, svg), y = lay.stripY, mid = y + 23;
    var span = Math.max(m.txEnd - m.txStart + 1, 1), w = W - GUTTER - 2;
    var SX = function (pos) { return r1(GUTTER + Math.max(0, Math.min(1, (pos - m.txStart) / span)) * w); };
    el("text", { x: 2, y: mid + 3.5, "class": "pileup-gutter-label pileup-gene-name" }, g, clipLabel(m.gene, 12));
    el("text", { x: GUTTER, y: y + 10, "class": "pileup-strip-caption" }, g, modelCaption(m, blob));
    el("line", { x1: GUTTER, x2: GUTTER + w, y1: mid, y2: mid, "class": "pileup-gene-line" }, g);
    for (var i = 0; i < m.starts.length; i++) {
      var a = SX(m.starts[i]), b = SX(m.ends[i] + 1);
      el("rect", { x: a, y: mid - 4, width: r1(Math.max(b - a, 1)), height: 8, "class": "pileup-exon pileup-exon--cds" }, g);
    }
    var px0 = SX(sitePos(blob) + 0.5);
    el("path", { d: "M" + r1(px0 - 4) + " " + (mid - 10) + "L" + r1(px0 + 4) + " " + (mid - 10) + "L" + px0 + " " + (mid - 4) + "Z",
                 "class": "pileup-strip-marker" }, g);
    el("line", { x1: px0, x2: px0, y1: mid - 4, y2: mid + 6, "class": "pileup-strip-marker-line" }, g);
  }

  function drawCoverage(parent, cov, s, X, px, blob) {
    var max = 0, g = el("g", { "class": "pileup-coverage" }, parent), base = s.covY + s.covH;
    cov.forEach(function (c) { if (c.depth > max) max = c.depth; });
    el("text", { x: 2, y: s.covY + 9, "class": "pileup-gutter-label" }, g, coverageLabel(max, s.m, s.n));
    if (!max) return;
    var w = r1(Math.max(px - (px >= 4 ? 1 : 0), 0.6)), pre = s.m < s.n ? "drawn reads: " : "";
    cov.forEach(function (c, i) {
      if (!c.depth) return;
      var tip = pre + (blob.s + i).toLocaleString("en-US") + ": depth " + c.depth + " · ref " + c.ref +
                " · A " + c.A + " C " + c.C + " G " + c.G + " T " + c.T + (c.N ? " N " + c.N : "") + " · del " + c.del;
      var stack = (c.depth - c.ref) / c.depth >= NONREF_STACK, bar = el("g", null, g), y = base;
      el("title", null, bar, tip);
      (stack ? [["ref", "pileup-cov"], ["A", "pileup-b-A"], ["C", "pileup-b-C"], ["G", "pileup-b-G"], ["T", "pileup-b-T"],
                ["N", "pileup-b-N"], ["del", "pileup-del-fill"]] : [["depth", "pileup-cov"]]).forEach(function (k) {
        var hh = c[k[0]] / max * s.covH;
        if (hh <= 0) return;
        y -= hh;
        el("rect", { x: X(i), y: r1(y), width: w, height: r1(hh), "class": k[1] }, bar);
      });
    });
  }

  function segPath(x0, x1, y, hh, left, right) {
    var a = Math.min(4, hh * 0.6, (x1 - x0) / 3), m = r1(y + hh / 2), l = left ? a : 0, r = right ? a : 0;
    return "M" + r1(x0 + l) + "," + y + "H" + r1(x1 - r) +
           (r ? "L" + r1(x1) + "," + m + "L" + r1(x1 - r) + "," + (y + hh) : "V" + (y + hh)) +
           "H" + r1(x0 + l) + (l ? "L" + r1(x0) + "," + m : "") + "Z";
  }

  // mk = {codes, layout} while methylation is ticked: the body goes neutral and the marks are drawn
  // over the mismatches, under the insertion I-beams and the left-edge accents
  function drawRead(parent, rd, X, px, y, hh, blob, mk) {
    var st = rd[0], en = rd[1], f = rd[2] | 0, rev = !!(f & 1);
    var g = el("g", { "class": readClass(rd, state.colourBy, !!mk) }, parent);
    el("title", null, g, mk ? readTitle(rd, mk.layout, mk.codes) : readTitle(rd));
    var dels = [], marks = [];
    eachOp(rd[6], function (off, val) {
      if (typeof val === "number") dels.push([off, -val]); else marks.push([off, String(val)]);
    });
    dels.sort(function (a, b) { return a[0] - b[0]; });
    var segs = [], cur = st;
    dels.forEach(function (d) {
      var a = Math.max(d[0], cur), b = Math.min(d[0] + d[1], en + 1);   // clamped to the read
      if (b <= a) return;
      if (a > cur) segs.push([cur, a - 1]);
      el("line", { x1: X(a), x2: X(b), y1: r1(y + hh / 2), y2: r1(y + hh / 2), "class": "pileup-del" }, g);
      cur = b;
    });
    if (cur <= en) segs.push([cur, en]);
    segs.forEach(function (sg, k) {
      el("path", { d: segPath(X(sg[0]), X(sg[1] + 1), y, hh, rev && !(f & 4) && k === 0,
                              !rev && !(f & 8) && k === segs.length - 1), "class": "pileup-body" }, g);
    });
    var letters = hh >= 7 && px >= 7;
    marks.forEach(function (m) {
      var off = m[0], v = m[1];
      if (v.charAt(0) === "+") return;
      el("rect", { x: X(off), y: y, width: r1(Math.max(px, 1)), height: hh, "class": "pileup-mm " + baseCls(v) }, g);
      if (letters) el("text", { x: X(off + 0.5), y: y + hh - 0.8, "text-anchor": "middle", "class": "pileup-mm-letter" }, g, v.toUpperCase());
    });
    if (mk) drawMods(g, rd, mk, X, px, y, hh, String(blob.r || "").length);
    marks.forEach(function (m) {
      var off = m[0], v = m[1];
      if (v.charAt(0) !== "+") return;
      var ins = v.slice(1), n = /^\d+$/.test(ins) ? Number(ins) : ins.length, ix = X(off + 1);
      var sf = r1(Math.min(3, Math.max(1.5, px * 0.3)));   // serif half-width
      var p = el("path", { d: "M" + (ix - sf) + "," + y + "H" + (ix + sf) + "M" + ix + "," + y + "V" + (y + hh) +
                              "M" + (ix - sf) + "," + (y + hh) + "H" + (ix + sf), "class": "pileup-ins" }, g);
      el("title", null, p, (/^\d+$/.test(ins) ? "insertion" : "+" + ins) + " (" + n + " bp)");
    });
    // Left-edge accents in every colour mode: alt-like in the site colour, other allele in grey
    if (rd[5] === 2) el("rect", { x: X(st), y: y, width: 2, height: hh, "class": "pileup-alt-edge" }, g);
    else if (rd[5] === 3) el("rect", { x: X(st), y: y, width: 2, height: hh, "class": "pileup-other-edge" }, g);
  }

  // One rect per call per ticked code, classes only. From row height 4 a mark is inset (70% of the
  // row, centred, narrower than the base) so it never reads as a full-height mismatch box; thinner
  // rows get the full height. Two ticked codes of one family (5mC + 5hmC) split the mark, first code
  // on top; on thin rows only the likelier code of the two is drawn (the first on a tie)
  function drawMods(g, rd, mk, X, px, y, hh, L) {
    if (!isLayout(mk.layout) || !Array.isArray(rd[7])) return;
    var thin = hh < 4, w = Math.max(px * 0.7, 1.2), mh = thin ? hh : hh * 0.7, y0 = thin ? y : y + (hh - mh) / 2;
    var mark = function (e, yy, hk) {
      if (!(e.off >= 0 && e.off < L)) return;
      var c = modClass(e);
      el("rect", { x: r1(X(e.off) + (px - w) / 2), y: r1(yy), width: r1(w), height: r1(hk),
                   "class": "pileup-mod pileup-mod--" + c.kind + " pileup-mod--c" + c.conf }, g);
    };
    var fams = {}, order = [];
    mk.codes.forEach(function (c) {
      var fam = modFamily(mk.layout, c);
      if (!fam) return;
      if (!fams[fam.base]) { fams[fam.base] = []; order.push(fam.base); }
      fams[fam.base].push(c);
    });
    order.forEach(function (b) {
      var cs = fams[b], per = cs.map(function (c) { return readMods(rd, mk.layout, c); });
      if (cs.length > 1 && thin) {
        var best = {}, offs = [];
        per.forEach(function (list) {
          list.forEach(function (e) {
            if (!best[e.off]) { best[e.off] = e; offs.push(e.off); } else if (e.q > best[e.off].q) best[e.off] = e;
          });
        });
        offs.forEach(function (o) { mark(best[o], y0, mh); });
        return;
      }
      var hk = mh / cs.length;
      per.forEach(function (list, k) { list.forEach(function (e) { mark(e, y0 + k * hk, hk); }); });
    });
  }

  // --- Wiring: delegated, since #snv-table may not exist yet when this script runs ------------
  function isField(t) {
    var tag = t && t.tagName;
    return tag === "SELECT" || tag === "TEXTAREA" ||
           (tag === "INPUT" && ["checkbox", "radio", "button"].indexOf(t.type) < 0);
  }
  function activateRow(tr) {
    var t = dtApi(tr.closest("table")), d = t && t.row(tr).data(), key = d && rowKey(d, window.SNV_COLS);
    if (!key) return;
    var p = document.getElementById("pileup-panel");
    if (key === state.key && p && !p.hidden) close(false); else open(key, d);
  }
  // The read-view button (row buttons column) goes through here: the same toggle as a row click
  window.pileupOpenRow = function (tr) {
    if (window.PILEUP_INDEX && tr && tr.closest && tr.closest("#snv-table tbody")) activateRow(tr);
  };
  document.addEventListener("click", function (e) {
    if (!window.PILEUP_INDEX || !e.target.closest) return;
    var tr = e.target.closest("#snv-table tbody tr");
    if (!tr || e.target.closest("a, button, input, select, textarea, label")) return;
    if (window.getSelection && String(window.getSelection()).length > 0) return;   // drag-selecting text
    activateRow(tr);
  });
  document.addEventListener("keydown", function (e) {
    if (!window.PILEUP_INDEX) return;
    var t = e.target, p = document.getElementById("pileup-panel");
    var onRow = !!(t && t.matches && t.matches("#snv-table tbody tr"));
    if (onRow && (e.key === "Enter" || e.key === " ")) { e.preventDefault(); activateRow(t); return; }
    if (!p || p.hidden || !(onRow || p.contains(t) || t === document.body)) return;
    if (e.key === "Escape") close(true);
    else if ((e.key === "ArrowLeft" || e.key === "ArrowRight") && !isField(t) && t !== document.body) {
      e.preventDefault();
      step(e.key === "ArrowLeft" ? -1 : 1);
    }
  });
  if (window.jQuery) {
    // The table is identified by its host: snvTableElem is only set in initComplete, after the first draw
    window.jQuery(document).on("draw.dt", function (e) {
      if (window.PILEUP_INDEX && e.target.closest && e.target.closest("#snv-table")) paintRows(dtApi(e.target));
    });
  }
  if (window.PILEUP_INDEX) {
    var t0 = snvApi();
    if (t0) { t0.rows().invalidate(); t0.draw(false); }   // drew before pileupCell existed
    paintRows(t0);
  }
})();
