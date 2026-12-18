// ReConPlot "nothing shown" note as a pure function; R twin reconplot_hidden_note(), both held to tests/fixtures/reconplot/notes.tsv.
// figs: [{kinds, ssTier (null: none), listed (a key finding of a ticked list)}]; off: unticked reason kinds
(function () {
  function plural(n) { return n + (n === 1 ? " figure" : " figures"); }
  function rpNoteText(figs, off, shorts, minTier, loosest) {
    var has = function (f, k) { return f.kinds.indexOf(k) >= 0; };
    var tierOk = function (f) { return f.ssTier !== null && f.ssTier !== undefined ? f.ssTier <= minTier : minTier >= loosest; };
    var adds = { chromothripsis: tierOk, padfoot: function () { return true; }, finding: function (f) { return f.listed; } };
    var parts = [];
    ["chromothripsis", "padfoot", "finding"].forEach(function (k) {
      if (off.indexOf(k) < 0) return;
      var n = figs.filter(function (f) { return has(f, k) && adds[k](f); }).length;
      if (n) parts.push(plural(n) + " with " + shorts[k]);
    });
    var out = "No figure matches the ticked reasons, ShatterSeek tier and gene list(s).";
    if (parts.length) out += " Not ticked: " + parts.join("; ") + ". Tick a reason under \u201cShow figures for\u201d above to show its figures.";
    var it = function (n) { return n === 1 ? "it" : "them"; };
    var tier = figs.filter(function (f) { return has(f, "chromothripsis") && !tierOk(f); }).length;
    if (tier) out += " " + plural(tier) + " with a chromothripsis call outside the selected ShatterSeek tier: choose a looser" +
                     " tier under \u201cShow calls meeting\u201d (Genome instability)" +
                     (off.indexOf("chromothripsis") >= 0 ? " and tick the chromothripsis reason" : "") + " to show " + it(tier) + ".";
    var need = figs.filter(function (f) { return has(f, "finding") && !f.listed; }).length;
    if (need) out += " " + plural(need) + " with a priority 1\u20132 key finding of a gene list that is not ticked: tick the list" +
                     (off.indexOf("finding") >= 0 ? " and the key-finding reason" : "") + " to show " + it(need) + ".";
    if (!parts.length && !tier && !need) out += " Tick a list or a reason to show its chromosomes.";
    return out;
  }
  if (typeof module !== "undefined" && module.exports) module.exports = { rpNoteText: rpNoteText };
  if (typeof window !== "undefined") window.rpNoteText = rpNoteText;
})();
