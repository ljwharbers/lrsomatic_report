// Display-only width control for the Scroller tables (small variants, SVs).
//
// Scroller forces `white-space: nowrap` on every body cell, so a column is as wide as its
// single longest value. These are DataTables `render` callbacks that shorten what a cell
// *shows* and nothing else: every type but "display" (sort, filter, type, export) returns the
// data untouched, so searching, facets and the CSV keep the full string.
//
// Clipping is CSS (max-width + ellipsis on .cell-clip), never a substring: DT has already
// HTML-escaped the value, and cutting a string can split an entity. A "+k" count is a
// sibling of the clipped span, not a child, so the ellipsis cannot swallow it.
//
// Exported for node (tests/js/test-cell-clip.js) and attached to window for the report.
(function (root) {
  "use strict";

  function attr(s) { return String(s).replace(/"/g, "&quot;"); }

  // `shown` clipped to maxCh, with `full` as the tooltip. Plain text when nothing is hidden
  function clipSpan(shown, full, maxCh) {
    if (shown === full && shown.length <= maxCh) return shown;
    return '<span class="cell-clip" style="max-width:' + maxCh + 'ch" title="' + attr(full) +
           '">' + shown + "</span>";
  }

  function more(k, full) {
    return '<span class="cell-more" title="' + attr(full) + '"> +' + k + "</span>";
  }

  function blank(data) { return data === null || data === undefined || data === ""; }

  function items(s, sep) {
    return String(s).split(sep).map(function (x) { return x.trim(); })
                    .filter(function (x) { return x.length > 0; });
  }

  // One long value: clip it, full value on hover
  function cellClip(data, type, maxCh) {
    if (type !== "display" || blank(data)) return data;
    const s = String(data);
    return clipSpan(s, s, maxCh);
  }

  // A separated list: the first n items, then "+k" for the rest
  function listHtml(s, full, n, maxCh, sep) {
    const it = items(s, sep);
    if (it.length <= n) return clipSpan(s, full, maxCh);
    return clipSpan(it.slice(0, n).join(", "), full, maxCh) + more(it.length - n, full);
  }

  function cellList(data, type, n, maxCh, sep) {
    if (type !== "display" || blank(data)) return data;
    const s = String(data);
    return listHtml(s, s, n, maxCh, sep || ",");
  }

  // The SV `genes` column. A breakend reads "A: g1,g2 · B: g3" (sv_display_columns() in
  // R/parse_severus.R), and which partner carries which gene is the point, so each side is
  // shortened on its own and keeps its label; a first-n cut over the whole cell would drop
  // side B. A contiguous type has no sides and is an ordinary list of nSpan genes.
  const SIDE_SEP = " · ";
  const SIDE_RE = /^([AB]): (.*)$/;

  function cellSides(data, type, nSpan, nSide, maxCh) {
    if (type !== "display" || blank(data)) return data;
    const s = String(data);
    const sides = s.split(SIDE_SEP);
    const parsed = sides.map(function (x) { return SIDE_RE.exec(x); });
    if (parsed.some(function (m) { return m === null; })) return listHtml(s, s, nSpan, maxCh, ",");
    const per = Math.max(8, Math.floor(maxCh / sides.length));
    return parsed.map(function (m) {
      const it = items(m[2], ",");
      const shown = m[1] + ": " + it.slice(0, nSide).join(", ");
      const whole = it.length <= nSide;
      // Complete and short: plain text, so most cells carry no markup at all
      if (whole && shown.length <= per) return shown;
      const clipped = '<span class="cell-clip" style="max-width:' + per + 'ch" title="' +
                      attr(s) + '">' + shown + "</span>";
      return clipped + (whole ? "" : more(it.length - nSide, s));
    }).join(SIDE_SEP);
  }

  const api = { cellClip: cellClip, cellList: cellList, cellSides: cellSides };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  if (root) { root.cellClip = cellClip; root.cellList = cellList; root.cellSides = cellSides; }
})(typeof window !== "undefined" ? window : null);
