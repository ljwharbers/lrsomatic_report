// Pure builders of the row details panel (assets/js/row_details.js).
//
// Plain `node`, no dependencies, like test-key-findings.js: the module exports its builders when
// `module` exists and skips its DOM half without a document. Covered: grouping and the "Other"
// group, hidden columns, empty values, no double escaping, id links, column renders, row keys
// and prev/next.
//
//   node tests/js/test-row-details.js

const path = require("path");
const rd = require(path.join(__dirname, "..", "..", "assets", "js", "row_details.js"));

let failed = 0;
function check(name, got, want) {
  const g = JSON.stringify(got), w = JSON.stringify(want);
  if (g !== w) {
    failed++;
    console.error("FAIL " + name + ": got " + g + ", want " + w);
  }
}
function has(name, hay, needle, want) {
  const got = String(hay).indexOf(needle) >= 0;
  if (got !== (want === undefined ? true : want)) {
    failed++;
    console.error("FAIL " + name + ": " + (got ? "found" : "missing") + " " + JSON.stringify(needle) +
                  " in " + JSON.stringify(hay));
  }
}

// A row as DT holds it: character cells already HTML-escaped, numbers as numbers, NA as null
const cols = { actions: 0, symbol: 1, hgvsc: 2, "VAF%": 3, dp: 4, clinvar_id: 5, dbsnp: 6,
               cosmic: 7, hidden_x: 8, am_score: 9, chrom: 10, pos: 11, ref: 12, alt: 13, flag: 14 };
const row = [null, "TP53", "c.35G&gt;T", 45.7, 40, "12345,67890", "rs121913529",
             "COSV57014428,COSM1", "secret", 0.98765, "chr17", 7675088, "C", "T", true];
const groups = [
  { label: "Variant", columns: [{ name: "symbol", label: "Gene" }, { name: "chrom", label: "Chromosome" },
                                { name: "pos", label: "Position" }, { name: "missing_col", label: "Gone" }] },
  { label: "Evidence", columns: [{ name: "VAF%", label: "VAF (%)" }, { name: "dp", label: "Depth" },
                                 { name: "reads", label: "Reads" }] },
  { label: "Empty", columns: [{ name: "not_here", label: "Nope" }] },
  { label: "Known variant", columns: [{ name: "clinvar_id", label: "ClinVar ID" }, { name: "dbsnp", label: "dbSNP" },
                                      { name: "cosmic", label: "COSMIC" }] }
];

// --- grouping -------------------------------------------------------------------------------
const gs = rd.buildGroups(cols, groups, ["actions"]);
check("group labels", gs.map(g => g.label), ["Variant", "Evidence", "Known variant", "Other"]);
check("absent columns dropped", gs[0].columns.map(c => c.name), ["symbol", "chrom", "pos"]);
check("Other: every unlisted column in table order, actions excluded",
      gs[3].columns.map(c => c.name), ["hgvsc", "hidden_x", "am_score", "ref", "alt", "flag"]);
check("Other labels are the column names", gs[3].columns[0].label, "hgvsc");
check("idx carried", gs[1].columns[0].idx, 3);
check("a column listed twice is shown once",
      rd.buildGroups({ a: 0 }, [{ label: "G1", columns: ["a"] }, { label: "G2", columns: ["a"] }]).map(g => g.label),
      ["G1"]);
check("no groups at all: everything in Other",
      rd.buildGroups({ b: 1, a: 0 }, null).map(g => [g.label, g.columns.map(c => c.name)]), [["Other", ["a", "b"]]]);

// --- the panel body ---------------------------------------------------------------------------
const opts = { links: { clinvar_id: "clinvar", dbsnp: "dbsnp", cosmic: "cosmic" }, exclude: ["actions"] };
const html = rd.detailsHtml(row, cols, groups, opts);
has("hidden column listed", html, ">secret<");
has("no double escaping of cell HTML", html, "c.35G&gt;T");
has("no double escaping (negative)", html, "&amp;gt;", false);
has("number kept", html, ">45.7<");
has("long decimals trimmed to three", html, ">0.988<");
has("boolean as yes", html, ">yes<");
has("integer position as is", html, ">7675088<");
has("labels escaped", rd.detailsHtml(row, cols, [{ label: "A<b>", columns: [{ name: "symbol", label: "x&y" }] }]),
    "A&lt;b&gt;");
has("labels escaped (dt)", rd.detailsHtml(row, cols, [{ label: "A", columns: [{ name: "symbol", label: "x&y" }] }]),
    ">x&amp;y</dt>");
has("actions never listed", html, 'title="actions"', false);
has("clinvar links, one per id", html,
    '<a href="https://www.ncbi.nlm.nih.gov/clinvar/variation/12345/" target="_blank" rel="noopener"');
has("second clinvar id", html, "clinvar/variation/67890/");
has("dbsnp link", html, 'href="https://www.ncbi.nlm.nih.gov/snp/rs121913529"');
has("cosmic COSV link", html, 'href="https://cancer.sanger.ac.uk/cosmic/search?q=COSV57014428"');
has("cosmic COSM link", html, "search?q=COSM1");
has("group sections", html, '<section class="row-details__group"><div class="row-details__group-title">Variant</div>');
has("dt/dd structure", html, '<div class="row-details__item"><dt title="symbol">Gene</dt><dd>TP53</dd></div>');

// --- empty values: a muted dash, never omitted --------------------------------------------------
const empty = [null, null, "", NaN, null, "NA", "  ", null, null, null, "chr1", 1, "A", "G", null];
const eh = rd.detailsHtml(empty, cols, groups, opts);
const nDash = eh.split(rd.MISSING).length - 1;
check("every empty value is a dash", nDash, 10);
has("dash is muted", rd.MISSING, 'class="row-details__na"');
has("zero is a value, not empty", rd.detailsHtml([0], { n: 0 }, null), "<dd>0</dd>");
has("false is a value", rd.detailsHtml([false], { n: 0 }, null), "<dd>no</dd>");

// --- links: only ids of the right shape ---------------------------------------------------------
check("non-id token stays text", rd.linkify("rs1,novel", "dbsnp"),
      '<a href="https://www.ncbi.nlm.nih.gov/snp/rs1" target="_blank" rel="noopener" title="Open rs1 in dbSNP">rs1</a>, novel');
check("unknown kind leaves the value", rd.linkify("x", "nope"), "x");
check("escaped token is unescaped for the URL only", rd.linkify("COSV1&amp;", "cosmic"), "COSV1&amp;");

// --- renders --------------------------------------------------------------------------------------
const rcols = { reads: 0, symbol: 1 };
has("render wins", rd.detailsHtml([null, "G"], rcols, null, { render: { reads: () => '<span class="pileup-cell">T 3/9</span>' } }),
    '<dd><span class="pileup-cell">T 3/9</span></dd>');
has("render null falls back to the value", rd.detailsHtml(["v", "G"], rcols, null, { render: { reads: () => null } }),
    "<dd>v</dd>");
has("render that throws falls back", rd.detailsHtml([null, "G"], rcols, null, { render: { reads: () => { throw new Error("x"); } } }),
    rd.MISSING);

// --- keys and prev/next ---------------------------------------------------------------------------
const kc = ["symbol", "chrom", "pos", "ref", "alt"];
const k1 = rd.rowKeyOf(row, cols, kc);
check("key from plain cells", k1, ["TP53", "chr17", "7675088", "C", "T"].join("␟"));
check("same variant, other gene: other key",
      rd.rowKeyOf(row.map((v, i) => (i === 1 ? "TP53-AS1" : v)), cols, kc) === k1, false);
check("escaped and unescaped cells give one key",
      rd.rowKeyOf(["A&gt;B"], { x: 0 }, ["x"]), rd.rowKeyOf(["A>B"], { x: 0 }, ["x"]));
check("missing key column: null", rd.rowKeyOf(row, cols, ["nope"]), null);
check("no row: null", rd.rowKeyOf(null, cols, kc), null);

const keys = ["a", "b", "c"];
check("next", rd.neighbour(keys, "a", 1), 1);
check("prev", rd.neighbour(keys, "b", -1), 0);
check("next at the end", rd.neighbour(keys, "c", 1), -1);
check("prev at the start", rd.neighbour(keys, "a", -1), -1);
check("from a filtered-out row, next is the first", rd.neighbour(keys, "zz", 1), 0);
check("from a filtered-out row, prev is the last", rd.neighbour(keys, "zz", -1), 2);
check("nothing shown", rd.neighbour([], "a", 1), -1);

check("default title from the key cells", rd.defaultTitle(row, cols, ["symbol", "hgvsc"]), "TP53 c.35G&gt;T");

// --- panelParts: what open() writes and a refresh compares (the SV table's panel_hit) -------------
const svCols = { actions: 0, genes: 1, panel_hit: 2, id: 3, locus_sort: 4, sv_len: 5 };
// genes and panel_hit store "" and are renders, as svGenesLabel() and svPanelHitHtml() are
const svRow = [null, "", "", "severus_BND1_1", "008:00127000000", -500];
let ticked = [];
const genesOf = () => "MYC";
const svCfg = {
  keyColumns: ["id"],
  title: (r, c) => "<strong>" + genesOf(r, c) + "</strong>",
  // Reads state outside the row, as svPanelHitHtml() reads the ticked panels
  render: { genes: genesOf, panel_hit: () => ticked.join(", ") || null },
  exclude: ["actions", "locus_sort", "size_bp", "sv_len"]
};
const svGroups = [{ label: "Genes", columns: [{ name: "genes", label: "Breakend genes" }, { name: "panel_hit", label: "Panel hit" }] },
                  { label: "Event", columns: [{ name: "id", label: "Record ID" }] }];
const p0 = rd.panelParts(svCfg, svRow, svCols, svGroups);
check("panelParts title", p0.title, "<strong>MYC</strong>");
has("genes from its render, not the empty stored cell", p0.body, '<dt title="genes">Breakend genes</dt><dd>MYC</dd>');
has("panel_hit with nothing ticked is a dash", p0.body, '<dt title="panel_hit">Panel hit</dt><dd>' + rd.MISSING);
has("sort keys excluded", p0.body, "locus_sort", false);
has("sv_len excluded", p0.body, "sv_len", false);
has("no Other group when everything else is grouped", p0.body, ">Other<", false);
ticked = ["MYC (A, direct)"];
const p1 = rd.panelParts(svCfg, svRow, svCols, svGroups);
check("a panel change changes the body, not the title", [p1.title === p0.title, p1.body === p0.body], [true, false]);
has("refreshed panel_hit", p1.body, "<dd>MYC (A, direct)</dd>");
check("same state, same HTML (no rewrite on a plain scroll draw)",
      rd.panelParts(svCfg, svRow, svCols, svGroups).body, p1.body);
check("a title that throws falls back to the key cells",
      rd.panelParts({ keyColumns: ["id"], title: () => { throw new Error("x"); } }, svRow, svCols, svGroups).title,
      "severus_BND1_1");
check("no title and no key: a generic title",
      rd.panelParts({}, svRow, svCols, svGroups).title, "Row details");
has("default exclude is the buttons column", rd.panelParts({}, svRow, svCols, svGroups).body, 'title="actions"', false);

if (failed) {
  console.error(failed + " check(s) failed");
  process.exit(1);
}
console.log("test-row-details.js: all checks passed");
