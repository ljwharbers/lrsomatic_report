// Display-only cell clipping (assets/js/cell_clip.js).
//
// Plain `node`, no dependencies. What matters is that the renderers shorten nothing but the
// "display" rendering, that the full value is always recoverable from it, and that neither a
// "+k" count nor side B of a breakend can be hidden by the clip.
//
//   node tests/js/test-cell-clip.js
//   node tests/js/test-cell-clip.js report.html   # also run over a rendered report's rows

const fs = require("fs");
const path = require("path");
const cc = require(path.join(__dirname, "..", "..", "assets", "js", "cell_clip.js"));

let failed = 0;
function check(name, got, want) {
  const g = JSON.stringify(got), w = JSON.stringify(want);
  if (g !== w) {
    failed++;
    if (failed <= 20) console.error("FAIL " + name + ": got " + g + ", want " + w);
  }
}
const text = (html) => String(html).replace(/<[^>]*>/g, "");
const titles = (html) => (String(html).match(/title="[^"]*"/g) || [])
  .map((t) => t.slice(7, -1).replace(/&quot;/g, '"'));

// ── cellClip ──
const long = "splice_region_variant,splice_polypyrimidine_tract_variant,intron_variant";
check("short passes through", cc.cellClip("missense_variant", "display", 24), "missense_variant");
["sort", "type", "filter", "export"].forEach((t) => {
  check("clip " + t + " untouched", cc.cellClip(long, t, 24), long);
  check("list " + t + " untouched", cc.cellList(long, t, 2, 40, ","), long);
  check("sides " + t + " untouched", cc.cellSides("A: X,Y,Z · B: W", t, 3, 2, 36), "A: X,Y,Z · B: W");
});
[null, ""].forEach((v) => {
  check("clip blank", cc.cellClip(v, "display", 24), v);
  check("list blank", cc.cellList(v, "display", 2, 40, ","), v);
  check("sides blank", cc.cellSides(v, "display", 3, 2, 36), v);
});
const clipped = cc.cellClip(long, "display", 24);
check("clip keeps the whole text", text(clipped), long);
check("clip title is the full value", titles(clipped), [long]);
check("clip carries the cap", /max-width:24ch/.test(clipped), true);
const q = 'a"b' + "x".repeat(30);
check("quotes survive the title round trip", titles(cc.cellClip(q, "display", 10)), [q]);
check("no raw quote inside title", /title="a&quot;b/.test(cc.cellClip(q, "display", 10)), true);
// An already-escaped entity is passed through whole, never cut
const ent = "A&amp;B" + "x".repeat(30);
check("entity intact", text(cc.cellClip(ent, "display", 4)), ent);

// ── cellList ──
check("list within n is plain", cc.cellList("a,b", "display", 2, 40, ","), "a,b");
const l = cc.cellList(long, "display", 2, 40, ",");
check("list shows first n and a count", text(l),
      "splice_region_variant, splice_polypyrimidine_tract_variant +1");
check("list titles carry the full value", titles(l), [long, long]);
// The count must follow the clipped span, not sit inside it
check("count outside the clip", /<\/span><span class="cell-more"/.test(l), true);
check("count not inside the clip", /cell-clip[^>]*>[^<]*\+1/.test(l), false);
check("list tolerates spaces",
      text(cc.cellList("A (x), B (y), C (z), D (w)", "display", 3, 36, ",")), "A (x), B (y), C (z) +1");

// ── cellSides ──
check("span is a plain list", text(cc.cellSides("G1, G2, G3, G4, G5", "display", 3, 2, 36)), "G1, G2, G3 +2");
check("short span untouched", cc.cellSides("G1, G2", "display", 3, 2, 36), "G1, G2");
check("short junction untouched", cc.cellSides("A: MYC · B: IGH", "display", 3, 2, 36), "A: MYC · B: IGH");
check("one-sided junction", cc.cellSides("B: IGH", "display", 3, 2, 36), "B: IGH");
const full = "A: G1,G2,G3,G4,G5,G6 · B: H1,H2,H3";
const j = cc.cellSides(full, "display", 3, 2, 36);
check("both sides survive, each with its count", text(j), "A: G1, G2 +4 · B: H1, H2 +1");
check("junction titles carry the full cell", titles(j).every((t) => t === full), true);
check("only the long side is shortened",
      text(cc.cellSides("A: G1,G2,G3,G4 · B: IGH", "display", 3, 2, 36)), "A: G1, G2 +2 · B: IGH");
check("each side has its own cap", (j.match(/max-width:18ch/g) || []).length, 2);

// ── Optional: every row of a rendered report ──
// Reads the DT widget payloads and applies each table's renderers to its real cells. The
// caps here must be kept in step with _smallvariants.qmd / _sv.qmd by hand; the invariants
// (non-display untouched, full value always in the display or its title) hold for any cap.
if (process.argv[2]) {
  const html = fs.readFileSync(process.argv[2], "utf8");
  const spec = {
    "snv-table": {
      ref: (d, t) => cc.cellClip(d, t, 12), alt: (d, t) => cc.cellClip(d, t, 12),
      consequence: (d, t) => cc.cellClip(d, t, 24), clinvar: (d, t) => cc.cellClip(d, t, 24)
    },
    "sv-table": {
      genes: (d, t) => cc.cellSides(d, t, 3, 2, 36),
      padfoot_genes: (d, t) => cc.cellList(d, t, 3, 36, ","),
      consequence: (d, t) => cc.cellList(d, t, 2, 40, ",")
    }
  };
  const re = /<script type="application\/json" data-for="(snv-table|sv-table)">([\s\S]*?)<\/script>/g;
  let m, cells = 0, shortened = 0, tables = 0;
  while ((m = re.exec(html)) !== null) {
    tables++;
    const x = JSON.parse(m[2]).x;
    const names = (x.container.match(/<th[^>]*>[\s\S]*?<\/th>/g) || []).map((h) => text(h).trim());
    Object.keys(spec[m[1]]).forEach((col) => {
      const k = names.indexOf(col);
      if (k < 0) return;
      const fn = spec[m[1]][col];
      x.data[k].forEach((v) => {
        cells++;
        ["sort", "type", "filter", "export"].forEach((t) => check(col + " " + t, fn(v, t), v));
        const d = fn(v, "display");
        if (v === null || v === "") { check(col + " blank", d, v); return; }
        // Complete but respaced ("A: X,Y" shown as "A: X, Y") is not a shortening
        if (d === v || d.replace(/, /g, ",") === String(v).replace(/, /g, ",")) return;
        shortened++;
        // Whatever was cut, the complete value is one hover away
        check(col + " full value in title", titles(d).every((t) => t === String(v)) && titles(d).length > 0, true);
        if (col === "genes" && /^[AB]: /.test(v) && v.indexOf(" · B: ") >= 0)
          check(col + " keeps side B", / · B: /.test(text(d)), true);
      });
    });
  }
  check("found both tables", tables, 2);
  console.log("report rows: " + cells + " cells checked, " + shortened + " shortened");
}

if (failed > 0) {
  console.error(failed + " check(s) failed");
  process.exit(1);
}
console.log("test-cell-clip.js: all checks passed");
