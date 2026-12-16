// Breakend circos gene labels (assets/js/bnd_circos.js): which genes get a label, where it goes,
// and the drawing over a minimal DOM.
//
// Plain `node`, no dependencies, like test-circos-drivers.js.
//
//   node tests/js/test-bnd-circos.js

const fs = require("fs");
const path = require("path");
const vm = require("vm");
const file = path.join(__dirname, "..", "..", "assets", "js", "bnd_circos.js");
const bc = require(file);

let failed = 0;
function check(name, got, want) {
  const g = JSON.stringify(got), w = JSON.stringify(want);
  if (g !== w) {
    failed++;
    console.error("FAIL " + name + ": got " + g + ", want " + w);
  }
}

const GAP = bc.MIN_LABEL_SEP_DEG, MAX = bc.MAX_LABEL_SHIFT_DEG, WIN = bc.DEFAULT_WINDOW_BP;
const CHROMS = ["chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7", "chr8", "chr9", "chr10",
                "chr11", "chr12", "chr13", "chr14", "chr15", "chr16", "chr17", "chr18", "chr19",
                "chr20", "chr21", "chr22", "chrX", "chrY"];
const LENS = [248956422, 242193529, 198295559, 190214555, 181538259, 170805979, 159345973,
              145138636, 138394717, 133797422, 135086622, 133275309, 114364328, 107043718,
              101991189, 90338345, 83257441, 80373285, 58617616, 64444167, 46709983, 50818468,
              156040895, 57227415];
const lenOf = {};
CHROMS.forEach((c, i) => { lenOf[c] = LENS[i]; });
const sectors = bc.layout(CHROMS, (c) => lenOf[c]);

function circ(a, b) { const d = Math.abs(a - b) % 360; return Math.min(d, 360 - d); }
function labelled(out) { return out.filter((g) => g.labelAngle !== null); }
function minSep(out) {
  const a = labelled(out).map((g) => bc.clockwise(g.labelAngle)).sort((p, q) => p - q);
  let m = Infinity;
  for (let i = 0; i < a.length; i++) m = Math.min(m, (i + 1 < a.length ? a[i + 1] : a[0] + 360) - a[i]);
  return a.length > 1 ? m : Infinity;
}
function maxShift(out) {
  return labelled(out).reduce((m, g) => Math.max(m, circ(g.at, g.labelAngle)), 0);
}
function names(out) { return labelled(out).map((g) => g.gene).sort(); }
const gene = (chrom, start, end, name, panels) => ({ chrom: chrom, start: start, end: end, gene: name, panels: panels || "p" });
const link = (id, ca, pa, cb, pb) => ({ id: id, svclass: "translocation", chromA: ca, posA: pa, chromB: cb, posB: pb });

// ---- a sparse plot labels everything on its own gene -----------------------------------------
const sparse = [gene("chr1", 50e6, 50.1e6, "A"), gene("chr5", 100e6, 100.2e6, "B"),
                gene("chr9", 20e6, 20.05e6, "C"), gene("chr14", 70e6, 70.1e6, "D"),
                gene("chrX", 10e6, 10.1e6, "E")];
const sparseLinks = [link("s1", "chr1", 50.05e6, "chr5", 100.1e6), link("s2", "chr9", 20e6, "chr14", 70e6)];
let out = bc.labelGenes(sparse, sparseLinks, sectors, new Set(), WIN);
check("sparse: every gene labelled", names(out), ["A", "B", "C", "D", "E"]);
check("sparse: each label at its gene's own angle", out.every((g) => g.labelAngle === g.at), true);
check("sparse: a breakend inside the gene is distance 0", out.filter((g) => g.gene === "A")[0].dist, 0);
check("sparse: no breakend on the chromosome is Infinity", out.filter((g) => g.gene === "E")[0].dist, Infinity);

// ---- duplicate rows of one gene are one marker and one label ---------------------------------
out = bc.labelGenes([gene("chr11", 108222823, 108369102, "ATM", "hmf_driver"),
                     gene("chr11", 108223044, 108369102, "ATM", "lymphoid")],
                    [link("d", "chr11", 108300000, "chr2", 1e6)], sectors, new Set(), WIN);
check("duplicates: one entry with the union span and both lists",
      out.map((g) => [g.gene, g.start, g.end, g.panels]), [["ATM", 108222823, 108369102, "hmf_driver,lymphoid"]]);

// ---- priority: a crowded locus where only some labels fit ------------------------------------
// One breakend at chr1:50 Mb (link L1) and one at chr1:51.8 Mb (L2); 20 fillers 500 kb away
const crowd = [gene("chr1", 49.99e6, 50.01e6, "INSIDE"), gene("chr1", 50.9e6, 50.95e6, "FAR"),
               gene("chr1", 52.7e6, 52.75e6, "SEL")];
for (let i = 0; i < 20; i++) {
  const s = 50.5e6 + i * 1000;
  crowd.push(gene("chr1", s, s + 500, "F" + String(i).padStart(2, "0")));
}
const crowdLinks = [link("L1", "chr1", 50e6, "chr8", 1e6), link("L2", "chr1", 51.8e6, "chr8", 2e6)];
out = bc.labelGenes(crowd, crowdLinks, sectors, new Set(), WIN);
const nCrowd = labelled(out).length;
check("crowd: fewer labels than genes", nCrowd > 1 && nCrowd < crowd.length, true);
check("crowd: a breakend inside the gene wins over one 900 kb away",
      [names(out).indexOf("INSIDE") >= 0, names(out).indexOf("FAR") >= 0], [true, false]);
check("crowd: without a selection SEL (900 kb from L2) loses to the fillers", names(out).indexOf("SEL"), -1);
check("crowd: unlabelled genes keep their marker", out.length, crowd.length);
let sel = bc.labelGenes(crowd, crowdLinks, sectors, new Set(["L2"]), WIN);
check("crowd: a selected row's gene wins", names(sel).indexOf("SEL") >= 0, true);
check("crowd: and the labelled count does not grow", labelled(sel).length, nCrowd);
check("crowd: a selected id whose link is filtered out gives no priority",
      names(bc.labelGenes(crowd, crowdLinks.slice(0, 1), sectors, new Set(["L2"]), WIN)).indexOf("SEL"), -1);
check("crowd: a selection beyond the window gives no priority",
      names(bc.labelGenes(crowd, crowdLinks, sectors, new Set(["L2"]), 5e5)).indexOf("SEL"), -1);
check("crowd: limits hold", [minSep(out) >= GAP - 1e-9, maxShift(out) <= MAX + 1e-9], [true, true]);
// Labels keep the clockwise order of their genes, so connectors never cross (angles fall clockwise; this cluster spills past 12 o'clock)
const ord = labelled(out).slice().sort((p, q) => bc.clockwise(p.at) - bc.clockwise(q.at) || (p.gene < q.gene ? -1 : 1));
check("crowd: label order follows gene order",
      ord.every((g, i) => i === 0 || g.labelAngle < ord[i - 1].labelAngle), true);

// ---- placeLabels on hand-set priorities ------------------------------------------------------
const tied = [];
for (let i = 0; i < 30; i++) tied.push({ gene: "T" + String(i).padStart(2, "0"), chrom: "chr1", at: 80, dist: 1e5 });
let pl = bc.placeLabels(tied);
check("placeLabels: name breaks a distance tie", labelled(pl).map((g) => g.gene).sort(),
      tied.slice(0, labelled(pl).length).map((g) => g.gene));
check("placeLabels: capacity at one spot is 2*MAX/GAP + 1", labelled(pl).length, Math.floor(2 * MAX / GAP) + 1);
check("placeLabels: input not mutated", tied.every((g) => !("labelAngle" in g)), true);
check("placeLabels: a cluster is centred on its genes",
      Math.abs(labelled(pl).reduce((s, g) => s + g.labelAngle, 0) / labelled(pl).length - 80) < 1e-9, true);

// ---- the 0/360 seam ---------------------------------------------------------------------------
// Dense at the start of chr1 (just clockwise of 12 o'clock) and at the end of chrY (just before it)
const seam = [];
for (let i = 0; i < 12; i++) seam.push(gene("chr1", i * 2e5, i * 2e5 + 1000, "S" + String(i).padStart(2, "0")));
for (let i = 0; i < 12; i++) {
  const s = LENS[23] - 1e6 - i * 2e5;
  seam.push(gene("chrY", s, s + 1000, "Y" + String(i).padStart(2, "0")));
}
out = bc.labelGenes(seam, [link("z", "chr1", 1e5, "chrY", LENS[23] - 1e6)], sectors, new Set(), WIN);
check("seam: no two labels closer than the minimum across 0/360", minSep(out) >= GAP - 1e-9, true);
check("seam: no label past the maximum shift", maxShift(out) <= MAX + 1e-9, true);

// ---- a real-size crowd: 255 genes over 24 sectors --------------------------------------------
let seed = 7;
const rnd = () => { seed = (seed * 1103515245 + 12345) % 2147483648; return seed / 2147483648; };
const big = [], bigLinks = [];
for (let i = 0; i < 400; i++) {
  const a = Math.floor(rnd() * 24), b = Math.floor(rnd() * 24);
  bigLinks.push(link("B" + i, CHROMS[a], Math.floor(rnd() * LENS[a]), CHROMS[b], Math.floor(rnd() * LENS[b])));
}
for (let i = 0; i < 255; i++) {
  const l = bigLinks[Math.floor(rnd() * bigLinks.length)];
  const s = Math.max(0, l.posA + Math.floor((rnd() - 0.5) * 2e6));
  big.push(gene(l.chromA, s, s + Math.floor(rnd() * 2e5), "G" + String(i).padStart(3, "0")));
}
const t0 = Date.now();
out = bc.labelGenes(big, bigLinks, sectors, new Set(["B3", "B17"]), WIN);
const ms = Date.now() - t0;
check("big: finishes quickly (" + ms + " ms)", ms < 3000, true);
check("big: no two labels closer than the minimum", minSep(out) >= GAP - 1e-9, true);
check("big: no label past the maximum shift", maxShift(out) <= MAX + 1e-9, true);
check("big: never more labels than fit on the circle", labelled(out).length <= Math.floor(360 / GAP), true);
check("big: some labels are left out", labelled(out).length < out.length, true);
const again = bc.labelGenes(big, bigLinks, sectors, new Set(["B3", "B17"]), WIN);
check("big: calling twice gives the same result", JSON.stringify(again), JSON.stringify(out));

// ---- drawing: markers for every gene, a <title> on each, a label and connector per labelled ---
function Node(name) { this.name = name; this.attrs = {}; this.children = []; this.textContent = ""; }
Node.prototype.setAttribute = function (k, v) { this.attrs[k] = String(v); };
Node.prototype.appendChild = function (c) { this.children.push(c); return c; };
Node.prototype.insertBefore = function (c, ref) {
  const i = this.children.indexOf(ref);
  if (i < 0) this.children.push(c); else this.children.splice(i, 0, c);
  return c;
};
Node.prototype.removeChild = function (c) { this.children = this.children.filter((x) => x !== c); };
Object.defineProperty(Node.prototype, "firstChild", { get: function () { return this.children[0] || null; } });
function all(n, cls, acc) {
  acc = acc || [];
  if (n.attrs && n.attrs["class"] === cls) acc.push(n);
  n.children.forEach((c) => all(c, cls, acc));
  return acc;
}
const ctx = { window: {}, Set: Set, Map: Map, Math: Math,
              document: { createElementNS: (ns, n) => new Node(n), createElement: (n) => new Node(n) } };
vm.createContext(ctx);
ctx.window.BND_DATA = {
  chromosomes: CHROMS, lengths: LENS, cytobands: [],
  links: bigLinks.map((l) => [l.id, l.svclass, l.chromA, l.posA, l.chromB, l.posB]),
  genes: big.map((g) => [g.chrom, g.start, g.end, g.gene, g.panels])
};
vm.runInContext(fs.readFileSync(file, "utf8"), ctx);
const host = new Node("div");
const stats = ctx.window.bndCircos.render(host, null, new Set(big.map((g) => g.gene)), new Set(["B3", "B17"]));
const bodies = all(host, "bnd-gene-body");
check("render: genes counts the markers drawn", [stats.genes, bodies.length], [out.length, out.length]);
check("render: labelled counts the labels and connectors drawn",
      [stats.labelled, all(host, "bnd-gene-label").length, all(host, "bnd-gene-line").length],
      [labelled(out).length, labelled(out).length, labelled(out).length]);
check("render: every marker carries a <title> naming its gene",
      bodies.every((b) => b.children.length === 1 && b.children[0].name === "title" &&
                          b.children[0].textContent.indexOf(b.attrs["data-gene"]) === 0), true);
const empty = ctx.window.bndCircos.render(new Node("div"), new Set(), new Set(), new Set());
check("render: an empty filter reports zero labels", empty, { arcs: 0, genes: 0, labelled: 0, chroms: 0 });

// A user list's mixed-case gene: rowGenes() in _sv.qmd hands over upper-cased names
const mctx = { window: {}, Set: Set, Map: Map, Math: Math,
               document: { createElementNS: (ns, n) => new Node(n), createElement: (n) => new Node(n) } };
vm.createContext(mctx);
mctx.window.BND_DATA = {
  chromosomes: ["chr8", "chr14"], lengths: [145138636, 107043718], cytobands: [],
  links: [["m1", "translocation", "chr8", 127736000, "chr14", 105590000]],
  genes: [["chr8", 127735434, 127742951, "C11orf95", "user"]]
};
vm.runInContext(fs.readFileSync(file, "utf8"), mctx);
const mixed = mctx.window.bndCircos.render(new Node("div"), null, new Set(["C11ORF95"]), new Set());
check("render: a mixed-case gene matches its upper-cased row gene", mixed.genes, 1);

if (failed) { console.error(failed + " check(s) failed"); process.exit(1); }
console.log("test-bnd-circos.js: all checks passed");
