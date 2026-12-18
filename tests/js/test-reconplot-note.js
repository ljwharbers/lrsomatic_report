// ReConPlot "nothing shown" note (assets/js/reconplot_note.js): the strings in
// tests/fixtures/reconplot/notes.tsv, which test-reconplot.R holds reconplot_hidden_note() to.
//
//   node tests/js/test-reconplot-note.js

const fs = require("fs");
const path = require("path");
const { rpNoteText } = require("../../assets/js/reconplot_note.js");

const FX = path.join(__dirname, "..", "fixtures", "reconplot");
function tsv(f) {
  const [head, ...rows] = fs.readFileSync(path.join(FX, f), "utf8").split("\n").filter((l) => l.length);
  const cols = head.split("\t");
  return rows.map((r) => Object.fromEntries(r.split("\t").map((v, i) => [cols[i], v])));
}

const shorts = Object.fromEntries(tsv("kind_short.tsv").map((r) => [r.kind, r.short]));
const cases = tsv("notes.tsv");
let failed = 0;
if (cases.length < 6) { console.error("FAIL: too few cases in notes.tsv"); failed++; }
for (const c of cases) {
  const kinds = c.kinds.split(";"), panels = c.panels.split(";"), tiers = c.ss_tier.split(";");
  const on = c.on ? c.on.split(",") : [], lists = c.lists ? c.lists.split(",") : [];
  const figs = kinds.map((k, i) => ({
    kinds: k.split(","),
    ssTier: tiers[i] === "NA" ? null : Number(tiers[i]),
    listed: panels[i].split(",").some((p) => lists.indexOf(p) >= 0)
  }));
  const off = ["chromothripsis", "padfoot", "finding"].filter((k) => on.indexOf(k) < 0);
  const got = rpNoteText(figs, off, shorts, Number(c.min_tier), 3);
  if (got !== c.expected) {
    failed++;
    console.error("FAIL " + c.case + "\n  got:  " + got + "\n  want: " + c.expected);
  }
}
if (failed) { console.error(failed + " failure(s)"); process.exit(1); }
console.log("reconplot note: all " + cases.length + " cases passed");
