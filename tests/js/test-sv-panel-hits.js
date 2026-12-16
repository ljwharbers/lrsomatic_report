// SV panel_hit labels and their role decoration (svPanelHits / svPanelHitLabel /
// svPanelHitRole / svPanelHitHtml), which live inline in the `panel-js-data` chunk of
// templates/per_sample.qmd rather than in assets/js/. The test lifts that chunk's raw-string
// JS block out of the .qmd and runs it in a vm with the constants R would emit before it, so
// it exercises the shipped code rather than a copy.
//
// What it guards: the role is display-only. The bare labels — what the row filter, the
// search/sort/export renders, rowGenes() in _sv.qmd and the breakend circos gene track read —
// must not change when window.GENE_ROLES is filled, and the display HTML must be escaped.
//
//   node tests/js/test-sv-panel-hits.js

const fs = require("fs");
const path = require("path");
const vm = require("vm");

const QMD = path.join(__dirname, "..", "..", "templates", "per_sample.qmd");
const qmd = fs.readFileSync(QMD, "utf8");

// The block opens right after the window.GENE_ROLES line and runs to the raw string's end
const start = qmd.indexOf('cat(r"----(\n// Checked panels');
const end = start < 0 ? -1 : qmd.indexOf(')----")', start);
if (start < 0 || end < 0) {
  console.error("could not find the panel-js-data JS block in per_sample.qmd");
  process.exit(1);
}
const SRC = qmd.slice(start + 'cat(r"----('.length, end);

let failed = 0;
function check(name, got, want) {
  const g = JSON.stringify(got), w = JSON.stringify(want);
  if (g !== w) {
    failed++;
    console.error("FAIL " + name + ": got " + g + ", want " + w);
  }
}

function load(roles, panels, defaults) {
  const sandbox = {
    console,
    GENE_PANELS: panels,
    DEFAULT_PANELS: defaults,
    SV_PANEL_WINDOW_BND: 1000000,
    SV_PANEL_WINDOW_OTHER: 100000,
    BND_SVTYPES: ["BND", "sBND"],
    window: { GENE_ROLES: roles }
  };
  vm.createContext(sandbox);
  vm.runInContext(SRC, sandbox, { filename: QMD + " (panel-js-data)" });
  return sandbox.window;
}

const COLS = { id: 0, svtype: 1, chrom_a: 2, pos_a: 3, gene_a: 4, chrom_b: 5, pos_b: 6, gene_b: 7 };
// A translocation with MYC 200 kb from side B, and a symbol-annotated side A
const bnd = ["sv1", "BND", "chr14", 105600000, "IGHM,PVT1", "chr8", 127535000, null];
// A deletion swallowing RB1
const del = ["sv2", "DEL", "chr13", 48000000, "RB1", "chr13", 49000000, "RB1"];

const coordPanel = {
  symbols: new Set(["MYC", "RB1"]), symbolsSv: new Set(["MYC", "RB1"]), hasCoords: true,
  intervals: [["chr8", 127735434, 127742951, "MYC"], ["chr13", 48303747, 48481890, "RB1"]]
};
const symPanel = {
  symbols: new Set(["PVT1", "IGHM", "X<Y"]), symbolsSv: new Set(["PVT1", "IGHM", "X<Y"]),
  hasCoords: false, intervals: []
};
const roles = { MYC: "oncogene", RB1: "TSG", PVT1: "oncogene/TSG", "X<Y": "a&b" };

// --- one coordinate panel -----------------------------------------------------------------------
const bare = load({}, { lymphoid: coordPanel }, ["lymphoid"]);
const w = load(roles, { lymphoid: coordPanel }, ["lymphoid"]);

check("labels unchanged by GENE_ROLES (BND)", w.svPanelHits(bnd, COLS), bare.svPanelHits(bnd, COLS));
check("labels unchanged by GENE_ROLES (DEL)", w.svPanelHits(del, COLS), bare.svPanelHits(del, COLS));
check("bare BND label", w.svPanelHitLabel(bnd, COLS), "MYC (B, 200.4 kb)");
check("bare DEL label", w.svPanelHitLabel(del, COLS), "RB1 (span, direct)");

check("role of a one-gene label", w.svPanelHitRole("MYC (B, 200.4 kb)"), "oncogene");
check("role of a tagged label", w.svPanelHitRole("RB1 (span, direct) [lymphoid]"), "TSG");
check("no role", w.svPanelHitRole("BCL6 (A, direct)"), "");
check("no roles at all", bare.svPanelHitRole("MYC (B, 200.4 kb)"), "");

check("display HTML (BND)", w.svPanelHitHtml(bnd, COLS),
      'MYC (B, 200.4 kb) <span class="cell-pill">oncogene</span>');
check("display HTML without roles", bare.svPanelHitHtml(bnd, COLS), "MYC (B, 200.4 kb)");

// rowGenes() in _sv.qmd parses the bare labels; it must still get gene names only
const rowGenes = (win, row) => win.svPanelHits(row, COLS)
  .map((lab) => lab.split(" (")[0]).join(",").split(",")
  .map((g) => g.trim().toUpperCase()).filter((g) => g.length > 0);
check("rowGenes unaffected", rowGenes(w, bnd), ["MYC"]);

// --- several panels, one symbol-only: multi-gene labels, " [name]" tags, escaping ----------------
const multi = load(roles, { lymphoid: coordPanel, sym: symPanel }, ["lymphoid", "sym"]);
const bareMulti = load({}, { lymphoid: coordPanel, sym: symPanel }, ["lymphoid", "sym"]);
check("multi-panel labels unchanged", multi.svPanelHits(bnd, COLS), bareMulti.svPanelHits(bnd, COLS));
check("multi-panel bare label", multi.svPanelHitLabel(bnd, COLS),
      "MYC (B, 200.4 kb) [lymphoid], IGHM,PVT1 (A, direct) [sym]");
check("multi-gene label names its genes", multi.svPanelHitRole("IGHM,PVT1 (A, direct) [sym]"),
      "PVT1: oncogene/TSG");
check("multi-panel display HTML", multi.svPanelHitHtml(bnd, COLS),
      'MYC (B, 200.4 kb) [lymphoid] <span class="cell-pill">oncogene</span>, ' +
      'IGHM,PVT1 (A, direct) [sym] <span class="cell-pill">PVT1: oncogene/TSG</span>');
check("rowGenes unaffected (multi)", rowGenes(multi, bnd), ["MYC", "IGHM", "PVT1"]);

// A symbol and a role from a user's TSV are escaped in the display HTML
const odd = ["sv3", "BND", "chr1", 100, "X<Y", "chr2", 200, null];
check("escaped display HTML", multi.svPanelHitHtml(odd, COLS),
      'X&lt;Y (A, direct) [sym] <span class="cell-pill">a&amp;b</span>');
check("bare label stays raw", multi.svPanelHitLabel(odd, COLS), "X<Y (A, direct) [sym]");

// --- a missing position is missing, not 0 (sv_panel_hits() drops the row: pmin() with NA is NA) ----
const nearStart = {
  symbols: new Set(["NEAR0", "ATPOS"]), symbolsSv: new Set(["NEAR0", "ATPOS"]), hasCoords: true,
  intervals: [["chr10", 1000, 2000, "NEAR0"], ["chr10", 4999000, 5001000, "ATPOS"]]
};
const np = load({}, { p: nearStart }, ["p"]);
[null, undefined, ""].forEach(function (v) {
  const delNoEnd = ["sv4", "DEL", "chr10", 5000000, null, "chr10", v, null];
  check("non-BND with pos_b " + JSON.stringify(v) + ": no hit", np.svPanelHits(delNoEnd, COLS), []);
  const delNoStart = ["sv5", "DEL", "chr10", v, null, "chr10", 5000000, null];
  check("non-BND with pos_a " + JSON.stringify(v) + ": no hit", np.svPanelHits(delNoStart, COLS), []);
  const bndNoB = ["sv6", "BND", "chr10", 5000000, null, "chr10", v, null];
  check("BND with pos_b " + JSON.stringify(v) + ": side A only", np.svPanelHits(bndNoB, COLS),
        ["ATPOS (A, direct)"]);
});

// --- nothing ticked -------------------------------------------------------------------------------
const none = load(roles, { lymphoid: coordPanel }, []);
check("no panel: no labels", none.svPanelHits(bnd, COLS), []);
check("no panel: empty display", none.svPanelHitHtml(bnd, COLS), "");

if (failed) {
  console.error("sv panel hits: " + failed + " check(s) failed");
  process.exit(1);
}
console.log("sv panel hits: all checks passed");
