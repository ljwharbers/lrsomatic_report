// The SV table's `genes` cell (svGenesLabel), which stores nothing: it is built in the browser from
// gene_a/gene_b/svclass, inline in the `panel-js-data` chunk of templates/per_sample.qmd. The test
// lifts that chunk's raw-string JS block out of the .qmd, as test-sv-panel-hits.js does, and takes
// SV_JUNCTION_CLASSES from R/parse_severus.R, which is what the chunk emits it from.
//
// What it guards: a span merges both sides once each, a junction labels them, an empty side is
// omitted — the column R used to store (sv_display_columns()), byte for byte.
//
//   node tests/js/test-sv-genes.js

const fs = require("fs");
const path = require("path");
const vm = require("vm");

const ROOT = path.join(__dirname, "..", "..");
const QMD = path.join(ROOT, "templates", "per_sample.qmd");
const qmd = fs.readFileSync(QMD, "utf8");

const start = qmd.indexOf('cat(r"----(\n// Checked panels');
const end = start < 0 ? -1 : qmd.indexOf(')----")', start);
if (start < 0 || end < 0) {
  console.error("could not find the panel-js-data JS block in per_sample.qmd");
  process.exit(1);
}
const SRC = qmd.slice(start + 'cat(r"----('.length, end);

const rsrc = fs.readFileSync(path.join(ROOT, "R", "parse_severus.R"), "utf8");
const m = rsrc.match(/^SV_JUNCTION_CLASSES = c\(([^)]*)\)/m);
if (!m) {
  console.error("could not find SV_JUNCTION_CLASSES in R/parse_severus.R");
  process.exit(1);
}
const JUNCTION = m[1].split(",").map((s) => s.trim().replace(/^"|"$/g, ""));

let failed = 0;
function check(name, got, want) {
  const g = JSON.stringify(got), w = JSON.stringify(want);
  if (g !== w) {
    failed++;
    console.error("FAIL " + name + ": got " + g + ", want " + w);
  }
}

const sandbox = {
  console,
  GENE_PANELS: {},
  DEFAULT_PANELS: [],
  SV_PANEL_WINDOW_BND: 1000000,
  SV_PANEL_WINDOW_OTHER: 100000,
  BND_SVTYPES: ["BND", "sBND"],
  SV_JUNCTION_CLASSES: JUNCTION,
  window: { GENE_ROLES: {} }
};
vm.createContext(sandbox);
vm.runInContext(SRC, sandbox, { filename: QMD + " (panel-js-data)" });
const label = sandbox.window.svGenesLabel;

check("junction classes read from R", JUNCTION, ["translocation", "intra-chr breakend", "single breakend"]);

// The display_rows() fixture of tests/testthat/test-severus.R: one row per svclass
const COLS = { svclass: 0, gene_a: 1, gene_b: 2 };
const rows = [
  ["DEL", "RB1,GPC5", "GPC5,PTEN"],
  ["DUP", "CDKN2A", null],
  ["INS", "BCL11A", null],
  ["translocation", "BCL2", "MYC"],
  ["intra-chr breakend", "TP53", null],
  ["single breakend", null, null]
];
const got = rows.map((r) => label(r, COLS));
check("span: both edges of one span, deduplicated", got[0], "RB1, GPC5, PTEN");
check("span: one side", got[1], "CDKN2A");
check("INS is a span", got[2], "BCL11A");
// Which partner carries which gene is the point of a translocation
check("junction: sides labelled", got[3], "A: BCL2 · B: MYC");
check("junction: the empty side is omitted, not blank", got[4], "A: TP53");
check("no gene at all", got[5], "");

// R's split: "," only, trimws(), empties dropped, first occurrence kept (case-sensitive)
check("span: whitespace and empties", label(["DEL", " RB1 ,, RB1,", "\tPTEN\n,RB1"], COLS), "RB1, PTEN");
check("span: case is kept distinct", label(["DEL", "MYC,myc", ""], COLS), "MYC, myc");
check("junction: a gene on both sides is listed on both", label(["translocation", "EWSR1,EWSR1", "EWSR1"], COLS),
      "A: EWSR1 · B: EWSR1");
check("junction: only side B", label(["translocation", "", "MYC,PVT1"], COLS), "B: MYC,PVT1");
// Cells arrive HTML-escaped from DT; "&amp;" carries a ";" that must not split a gene
check("escaped cells stay whole", label(["DEL", "A&amp;B;C,D", null], COLS), "A&amp;B;C, D");
// An unknown or missing svclass is a span, as `%in%` makes it in R
check("NA svclass is a span", label([null, "X", "Y"], COLS), "X, Y");
check("columns resolved by name", label(["Z", "B1", "translocation"], { gene_b: 0, gene_a: 1, svclass: 2 }),
      "A: B1 · B: Z");
check("no column map", label(["DEL"], undefined), "");

if (failed) {
  console.error(failed + " check(s) failed");
  process.exit(1);
}
console.log("test-sv-genes.js: all checks passed");
