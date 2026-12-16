// Row details: every column of one table row, grouped, in a panel under the table. Table-agnostic;
// the small-variant table registers from templates/sections/_smallvariants.qmd, the SV table from
// templates/sections/_sv.qmd, and any other DataTables widget can do the same.
//
// Registration (before or after this script runs, so a section can register from its own chunk):
//   (window.rowDetailsQueue = window.rowDetailsQueue || []).push({
//     tableId:    "snv-table",              // the DT widget's elementId (host <div id>)
//     cols:       window.SNV_COLS,          // name -> index map, or a function returning it
//     groups:     window.SNV_DETAIL_GROUPS, // [{label, columns: [{name, label}]}], or a function
//     keyColumns: ["symbol", "chrom", "pos", "ref", "alt"],  // row identity (selection, prev/next);
//                                           // or key: function (row, cols) { return string; }
//     title:      function (row, cols) { return html; },     // optional; default: the key cells
//     links:      { clinvar_id: "clinvar", dbsnp: "dbsnp", cosmic: "cosmic" },  // LINKS kinds
//     render:     { reads: function (row, cols) { return html or null; } },     // per-column HTML
//     exclude:    ["actions"],              // never listed (default ["actions"])
//     actions:    { "row-btn--reads": function (tr, row, api) {} }, // other row buttons, by class
//     refresh:    true                      // optional: re-render the open panel after each draw
//                                           // when its HTML changed (a render reading state outside
//                                           // the row, e.g. the SV table's panel_hit)
//   });
// Markup it expects:
//   - a details button in each row, rendered by the table's own column render:
//       <button type="button" class="row-btn row-btn--details" aria-expanded="false" ...>
//     (constant markup; this script sets aria-expanded and the row class on every draw)
//   - the empty host directly under the table, from row_details_panel() in R/utils.R:
//       <section class="row-details" data-table="<tableId>" hidden aria-live="polite">
//     found by its data-table attribute, never by an id
// The selected row carries .row-details-selected, re-applied on every draw.dt (Scroller recycles
// <tr>s), keyed by keyColumns rather than by node or DT row index ("Show all" re-adds every row).
// Handlers are delegated from document: DT's header clone duplicates anything inside the table.
//
// Cell values are inserted as HTML. DT already HTML-escapes character cells (escape = TRUE in R),
// and full_table.js escapes the rows "Show all" adds the same way, so escaping them again would
// print "c.35G&amp;gt;T"; every label and title built here is escaped. An empty value is shown as
// a muted dash, never left out: an absent annotation must not read as a negative result.
//
// The pure builders are exported for tests/js/test-row-details.js; the DOM half only runs when a
// document exists.
(function () {
  "use strict";

  var MISSING = '<span class="row-details__na" title="No value in this row">—</span>';

  function esc(s) {
    return String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;")
                    .replace(/"/g, "&quot;");
  }
  // A cell's text without markup or escaping, for keys and URLs
  function plain(v) {
    if (v === null || v === undefined) return "";
    return String(v).replace(/<[^>]*>/g, "").replace(/&lt;/g, "<").replace(/&gt;/g, ">")
      .replace(/&quot;/g, '"').replace(/&#39;/g, "'").replace(/&amp;/g, "&").trim();
  }
  function isMissing(v) {
    if (v === null || v === undefined) return true;
    if (typeof v === "number") return !isFinite(v);
    if (typeof v === "string") { var t = v.trim(); return t === "" || t === "NA"; }
    return false;
  }
  // Numbers as the table would show them, minus thousands separators: at most three decimals
  function fmtValue(v) {
    if (typeof v === "number") return Number.isInteger(v) ? String(v) : String(Number(v.toFixed(3)));
    if (typeof v === "boolean") return v ? "yes" : "no";
    return String(v);
  }

  // Link kinds for id columns; a token not matching `re` stays plain text
  var LINKS = {
    clinvar: { re: /^[0-9]+$/, title: "ClinVar",
               url: function (id) { return "https://www.ncbi.nlm.nih.gov/clinvar/variation/" + encodeURIComponent(id) + "/"; } },
    dbsnp:   { re: /^rs[0-9]+$/i, title: "dbSNP",
               url: function (id) { return "https://www.ncbi.nlm.nih.gov/snp/" + encodeURIComponent(id); } },
    cosmic:  { re: /^COS[VMN][0-9]+$/i, title: "COSMIC",
               url: function (id) { return "https://cancer.sanger.ac.uk/cosmic/search?q=" + encodeURIComponent(id); } }
  };

  // Comma-separated ids as links; `v` is cell HTML (escaped text), so the link text is used as is
  function linkify(v, kind) {
    var L = LINKS[kind];
    if (!L) return String(v);
    return String(v).split(",").map(function (tok) {
      tok = tok.trim();
      var id = plain(tok);
      if (!L.re.test(id)) return tok;
      return '<a href="' + esc(L.url(id)) + '" target="_blank" rel="noopener" title="' +
             esc("Open " + id + " in " + L.title) + '">' + tok + "</a>";
    }).filter(function (t) { return t !== ""; }).join(", ");
  }

  // The groups to show for a table: R's groups restricted to columns in `cols` (in group order),
  // then every other column of `cols` (in table order, `exclude` left out) as a trailing "Other"
  // group. Empty groups are dropped. -> [{label, columns: [{name, label, idx}]}]
  function buildGroups(cols, groups, exclude) {
    cols = cols || {};
    exclude = exclude || [];
    var seen = {}, out = [];
    (groups || []).forEach(function (g) {
      var cs = [];
      (g.columns || []).forEach(function (c) {
        var nm = typeof c === "string" ? c : c.name;
        if (cols[nm] === undefined || seen[nm] || exclude.indexOf(nm) >= 0) return;
        seen[nm] = true;
        cs.push({ name: nm, label: (typeof c === "object" && c.label) || nm, idx: cols[nm] });
      });
      if (cs.length) out.push({ label: g.label, columns: cs });
    });
    var rest = Object.keys(cols).filter(function (nm) { return !seen[nm] && exclude.indexOf(nm) < 0; })
      .sort(function (a, b) { return cols[a] - cols[b]; })
      .map(function (nm) { return { name: nm, label: nm, idx: cols[nm] }; });
    if (rest.length) out.push({ label: "Other", columns: rest });
    return out;
  }

  // One value as HTML: a column render first (null/"" falls through), a link kind, then the value
  function valueHtml(row, cols, col, opts) {
    var r = opts.render && opts.render[col.name];
    if (typeof r === "function") {
      var got = null;
      try { got = r(row, cols); } catch (err) { got = null; }
      if (got !== null && got !== undefined && got !== "") return String(got);
    }
    var v = row ? row[col.idx] : null;
    if (isMissing(v)) return MISSING;
    var html = fmtValue(v);
    var kind = opts.links && opts.links[col.name];
    return kind ? linkify(html, kind) : html;
  }

  // The panel body for one row: one <section class="row-details__group"> per group, each a <dl>
  function detailsHtml(row, cols, groups, opts) {
    opts = opts || {};
    var gs = buildGroups(cols, groups, opts.exclude || ["actions"]);
    return gs.map(function (g) {
      return '<section class="row-details__group"><div class="row-details__group-title">' + esc(g.label) +
        '</div><dl class="row-details__list">' +
        g.columns.map(function (c) {
          return '<div class="row-details__item"><dt title="' + esc(c.name) + '">' + esc(c.label) +
                 "</dt><dd>" + valueHtml(row, cols, c, opts) + "</dd></div>";
        }).join("") + "</dl></section>";
    }).join("");
  }

  // Row identity from `keyColumns` (plain text, so escaping cannot make two keys differ); null when
  // a key column is missing from the map
  function rowKeyOf(row, cols, keyColumns) {
    if (!row || !cols || !keyColumns || !keyColumns.length) return null;
    var parts = [];
    for (var i = 0; i < keyColumns.length; i++) {
      var idx = cols[keyColumns[i]];
      if (idx === undefined) return null;
      parts.push(plain(row[idx]));
    }
    return parts.join("␟");
  }

  // Index of the row `d` steps from `current` in `keys` (the filtered, ordered rows); -1 at an end.
  // From a key no longer shown, next is the first row and prev the last
  function neighbour(keys, current, d) {
    if (!keys || !keys.length) return -1;
    var at = current === null || current === undefined ? -1 : keys.indexOf(current);
    var j = at < 0 ? (d > 0 ? 0 : keys.length - 1) : at + d;
    return j >= 0 && j < keys.length ? j : -1;
  }

  // Default title: the key columns' cells, escaped as they come (cell HTML)
  function defaultTitle(row, cols, keyColumns) {
    return (keyColumns || []).map(function (nm) {
      var v = cols && cols[nm] !== undefined ? row[cols[nm]] : null;
      return isMissing(v) ? "" : fmtValue(v);
    }).filter(Boolean).join(" ");
  }

  // The panel's title and body HTML for one row under a registration `cfg` (groups already
  // resolved): what open() writes, and what a refresh compares against
  function panelParts(cfg, row, cols, groups) {
    var title = "";
    try { title = typeof cfg.title === "function" ? cfg.title(row, cols) : ""; } catch (err) { title = ""; }
    return {
      title: title || defaultTitle(row, cols, cfg.keyColumns) || "Row details",
      body: detailsHtml(row, cols, groups, { links: cfg.links, render: cfg.render,
                                             exclude: cfg.exclude || ["actions"] })
    };
  }

  var api = { esc: esc, plain: plain, isMissing: isMissing, fmtValue: fmtValue, LINKS: LINKS,
              linkify: linkify, buildGroups: buildGroups, detailsHtml: detailsHtml,
              rowKeyOf: rowKeyOf, neighbour: neighbour, defaultTitle: defaultTitle,
              panelParts: panelParts, MISSING: MISSING };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  if (typeof window === "undefined" || typeof document === "undefined") return;

  // --- DOM -----------------------------------------------------------------------------------
  var REG = {};   // tableId -> {cfg, key, ui}

  function val(x) { return typeof x === "function" ? x() : x; }
  function colsOf(r) { return val(r.cfg.cols) || {}; }

  function dtApi(node) {
    try {
      var $ = window.jQuery;
      return node && $ && $.fn.dataTable && $.fn.dataTable.isDataTable(node) ? $(node).DataTable() : null;
    } catch (err) { return null; }
  }
  // The body table (with scrollX the header lives in a separate table that is not the DataTable)
  function tableApi(r) {
    var host = document.getElementById(r.cfg.tableId);
    if (!host) return null;
    return dtApi(host.querySelector(".dataTables_scrollBody table") || host.querySelector("table.dataTable"));
  }
  function panelOf(r) {
    var all = document.querySelectorAll("section.row-details");
    for (var i = 0; i < all.length; i++) if (all[i].getAttribute("data-table") === r.cfg.tableId) return all[i];
    return null;
  }
  function keyOf(r, row) {
    if (typeof r.cfg.key === "function") {
      try { var k = r.cfg.key(row, colsOf(r)); return k === undefined ? null : k; } catch (err) { return null; }
    }
    return rowKeyOf(row, colsOf(r), r.cfg.keyColumns);
  }

  function register(cfg) {
    if (!cfg || !cfg.tableId) return;
    REG[cfg.tableId] = { cfg: cfg, key: null, ui: null, row: null, html: null };
  }

  function h(tag, cls, parent, text) {
    var n = document.createElement(tag);
    if (cls) n.className = cls;
    if (text !== undefined) n.textContent = text;
    if (parent) parent.appendChild(n);
    return n;
  }

  function skeleton(r, p) {
    if (r.ui) return r.ui;
    var ui = r.ui = {};
    p.tabIndex = -1;
    var head = h("div", "row-details__head", p);
    ui.title = h("div", "row-details__title", head);
    var ctl = h("div", "row-details__controls", head);
    ui.prev = h("button", "row-details__btn", ctl, "‹ prev");
    ui.next = h("button", "row-details__btn", ctl, "next ›");
    ui.close = h("button", "row-details__btn row-details__btn--close", ctl, "close");
    [ui.prev, ui.next, ui.close].forEach(function (b) { b.type = "button"; });
    ui.prev.setAttribute("aria-label", "Details of the previous row in the table");
    ui.next.setAttribute("aria-label", "Details of the next row in the table");
    ui.close.setAttribute("aria-label", "Close the details");
    ui.body = h("div", "row-details__body", p);
    ui.prev.addEventListener("click", function () { step(r, -1); });
    ui.next.addEventListener("click", function () { step(r, 1); });
    ui.close.addEventListener("click", function () { close(r, true); });
    return ui;
  }

  // Selected-row class and the button's aria-expanded, on the rows DT currently has in the DOM
  function paint(r, t) {
    t = t || tableApi(r);
    if (!t) return;
    Array.prototype.forEach.call(t.table().body().rows, function (tr) {
      var d = t.row(tr).data();
      var on = !!d && r.key !== null && keyOf(r, d) === r.key;
      tr.classList.toggle("row-details-selected", on);
      var b = tr.querySelector("button.row-btn--details");
      if (b) b.setAttribute("aria-expanded", on ? "true" : "false");
    });
  }

  function reveal(p) {
    var b = p.getBoundingClientRect();
    if (b.top < 0 || b.bottom > window.innerHeight) {
      p.scrollIntoView({ block: b.height > window.innerHeight ? "start" : "nearest", behavior: "smooth" });
    }
  }

  function open(r, row, stepping) {
    var p = panelOf(r);
    if (!p || !row) return;
    var ui = skeleton(r, p);
    r.key = keyOf(r, row);
    r.row = row;
    write(r, ui, panelParts(r.cfg, row, colsOf(r), val(r.cfg.groups)));
    p.hidden = false;
    paint(r);
    if (!stepping) reveal(p);
  }

  function write(r, ui, parts) {
    ui.title.innerHTML = parts.title;
    ui.body.innerHTML = parts.body;
    r.html = parts.title + "\u0000" + parts.body;
  }

  // cfg.refresh: the open panel re-rendered from the row it was opened on. Only when the HTML
  // changed: Scroller draws on scroll, and rewriting the panel would drop a text selection in it
  function refresh(r) {
    if (!r.cfg.refresh || r.key === null || !r.row || !r.ui) return;
    var p = panelOf(r);
    if (!p || p.hidden) return;
    var parts = panelParts(r.cfg, r.row, colsOf(r), val(r.cfg.groups));
    if (parts.title + "\u0000" + parts.body !== r.html) write(r, r.ui, parts);
  }

  function close(r, focusButton) {
    var p = panelOf(r), key = r.key;
    if (p) p.hidden = true;
    r.key = null;
    r.row = null;
    r.html = null;
    var t = tableApi(r);
    paint(r, t);
    if (!focusButton || !t || key === null) return;
    Array.prototype.some.call(t.table().body().rows, function (tr) {
      var d = t.row(tr).data();
      if (!d || keyOf(r, d) !== key) return false;
      var b = tr.querySelector("button.row-btn--details");
      if (b) b.focus();
      return true;
    });
  }

  function step(r, d) {
    var t = tableApi(r);
    if (!t) return;
    var sel = t.rows({ search: "applied", order: "applied" });
    var data = sel.data().toArray(), idx = sel.indexes().toArray();
    var keys = data.map(function (x) { return keyOf(r, x); });
    var j = neighbour(keys, r.key, d);
    if (j < 0) return;
    var row = t.row(idx[j]), node = row.node(), body = node && node.closest(".dataTables_scrollBody");
    var visible = false;
    if (node && body) {
      var a = node.getBoundingClientRect(), b = body.getBoundingClientRect();
      visible = a.top >= b.top && a.bottom <= b.bottom;
    }
    try { if (!visible && row.scrollTo) row.scrollTo(false); } catch (err) { /* Scroller absent */ }
    open(r, data[j], true);
  }

  function regFor(el) {
    for (var id in REG) {
      if (Object.prototype.hasOwnProperty.call(REG, id) && el.closest("#" + id + " tbody")) return REG[id];
    }
    return null;
  }

  document.addEventListener("click", function (e) {
    if (!e.target || !e.target.closest) return;
    var btn = e.target.closest("button.row-btn");
    if (!btn || btn.disabled) return;
    var r = regFor(btn), tr = btn.closest("tr");
    if (!r || !tr) return;
    var t = dtApi(tr.closest("table")), row = t && t.row(tr).data();
    if (!row) return;
    if (btn.classList.contains("row-btn--details")) {
      var p = panelOf(r);
      if (p && !p.hidden && r.key !== null && keyOf(r, row) === r.key) close(r, false);
      else open(r, row);
      return;
    }
    var acts = r.cfg.actions || {};
    Object.keys(acts).some(function (cls) {
      if (!btn.classList.contains(cls) || typeof acts[cls] !== "function") return false;
      acts[cls](tr, row, t);
      return true;
    });
  });

  document.addEventListener("keydown", function (e) {
    if (e.key !== "Escape") return;
    var tg = e.target;
    Object.keys(REG).forEach(function (id) {
      var r = REG[id], p = panelOf(r);
      if (!p || p.hidden) return;
      var inTable = tg && tg.closest && tg.closest("#" + id);
      if (p.contains(tg) || inTable || tg === document.body) close(r, !!inTable || p.contains(tg));
    });
  });

  function bindDraw() {
    if (!window.jQuery) return;
    window.jQuery(document).on("draw.dt", function (e) {
      if (!e.target || !e.target.closest) return;
      Object.keys(REG).forEach(function (id) {
        // Also with nothing open: a <tr> painted while it was out of the DOM comes back on a later draw
        if (e.target.closest("#" + id)) { paint(REG[id], dtApi(e.target)); refresh(REG[id]); }
      });
    });
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", bindDraw);
  else bindDraw();

  // Adopt anything registered before this script ran; later pushes register directly
  var queued = window.rowDetailsQueue;
  window.rowDetailsQueue = { push: function () { Array.prototype.forEach.call(arguments, register); } };
  if (Array.isArray(queued)) queued.forEach(register);
  window.rowDetails = { register: register, api: api,
                        open: function (tableId, row) { if (REG[tableId]) open(REG[tableId], row); },
                        close: function (tableId) { if (REG[tableId]) close(REG[tableId], false); } };
})();
