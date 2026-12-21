// Full-size view for figures marked img.fig-zoom-trigger (CoRAL amplicon plots, templates/sections/_instability.qmd):
// one shared <dialog> showing the clicked image's own data URI, so nothing is embedded twice. showModal() gives
// Esc, the focus trap and focus return; a backdrop click and the close button also close it.
(function () {
  if (typeof document === "undefined" || window.figZoomReady) return;
  window.figZoomReady = true;
  var dlg = null, img, cap, actual, scroll;

  function build() {
    dlg = document.createElement("dialog");
    dlg.className = "fig-zoom";
    dlg.tabIndex = -1;
    dlg.setAttribute("aria-label", "Figure at full size");
    scroll = document.createElement("div");
    var bar = document.createElement("div");
    bar.className = "fig-zoom__bar";
    cap = document.createElement("span");
    cap.className = "fig-zoom__caption";
    actual = document.createElement("button");
    actual.type = "button";
    actual.className = "fig-zoom__btn";
    actual.setAttribute("aria-pressed", "false");
    actual.textContent = "Actual size";
    actual.addEventListener("click", function () {
      var fx = (scroll.scrollLeft + scroll.clientWidth / 2) / scroll.scrollWidth;
      var fy = (scroll.scrollTop + scroll.clientHeight / 2) / scroll.scrollHeight;
      var on = dlg.classList.toggle("fig-zoom--actual");
      actual.setAttribute("aria-pressed", on ? "true" : "false");
      // Keep the point at the centre of the view where it was
      scroll.scrollLeft = fx * scroll.scrollWidth - scroll.clientWidth / 2;
      scroll.scrollTop = fy * scroll.scrollHeight - scroll.clientHeight / 2;
    });
    var close = document.createElement("button");
    close.type = "button";
    close.className = "fig-zoom__btn";
    close.textContent = "Close";
    close.addEventListener("click", function () { dlg.close(); });
    bar.appendChild(cap);
    bar.appendChild(actual);
    bar.appendChild(close);
    scroll.className = "fig-zoom__scroll";
    img = document.createElement("img");
    img.alt = "";
    scroll.appendChild(img);
    dlg.appendChild(bar);
    dlg.appendChild(scroll);
    dlg.addEventListener("click", function (e) { if (e.target === dlg) dlg.close(); });
    dlg.addEventListener("close", function () { img.removeAttribute("src"); });
    document.body.appendChild(dlg);
  }

  function open(trigger) {
    if (!dlg) build();
    var fc = trigger.closest("figure") && trigger.closest("figure").querySelector("figcaption");
    cap.textContent = fc ? fc.textContent : "";
    img.alt = trigger.alt || "";
    img.src = trigger.src;
    dlg.classList.remove("fig-zoom--actual");
    actual.setAttribute("aria-pressed", "false");
    dlg.showModal();
    scroll.scrollLeft = 0;
    scroll.scrollTop = 0;
    // Focus the dialog, not its first button, so the key that opened it cannot also press a button
    dlg.focus();
  }

  document.addEventListener("click", function (e) {
    var t = e.target.closest && e.target.closest("img.fig-zoom-trigger");
    if (t) open(t);
  });
  function isTrigger(t) { return t && t.matches && t.matches("img.fig-zoom-trigger"); }
  // Enter opens on keydown and Space on keyup, as a native button does
  document.addEventListener("keydown", function (e) {
    if (!isTrigger(e.target)) return;
    if (e.key === "Enter") { e.preventDefault(); open(e.target); }
    else if (e.key === " ") e.preventDefault();
  });
  document.addEventListener("keyup", function (e) {
    if (e.key === " " && isTrigger(e.target)) { e.preventDefault(); open(e.target); }
  });
})();
