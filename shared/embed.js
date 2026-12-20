/* Shared by every figure.
   1. Table titles: each wide table's caption moves out of the table into a
      paragraph above it, so on a phone the title wraps and only the table
      scrolls sideways. The paragraph keeps the caption's id, so code that
      writes the title by id still works, and the table is labelled by it.
   2. When a figure is shown inside another page, mark it (html.embedded, for
      the stacked layout in base.css), tell that page how tall the figure is so
      the frame fits it exactly, and tell it once the figure has loaded and can
      take "live-figure-view" messages. Harmless when opened by itself. */
(function () {
  "use strict";
  var n = 0;
  Array.prototype.forEach.call(document.querySelectorAll(".wide > table"), function (t) {
    var cap = t.querySelector(":scope > caption"), wrap = t.parentNode;
    var sc = document.createElement("div"); sc.className = "tscroll";
    wrap.insertBefore(sc, t); sc.appendChild(t); wrap.classList.add("split");
    if (!cap) return;
    var p = document.createElement("p"); p.className = "tcap";
    p.id = cap.id || ("tcap" + (++n)); cap.removeAttribute("id");
    p.innerHTML = cap.innerHTML; wrap.insertBefore(p, sc); t.removeChild(cap);
    t.setAttribute("aria-labelledby", p.id);
  });
  if (window.parent === window) return;
  document.documentElement.classList.add("embedded");
  var last = 0;
  function post() {
    var h = Math.ceil(document.body.getBoundingClientRect().height);
    if (h && h !== last) { last = h; window.parent.postMessage({ type: "live-figure-height", height: h }, "*"); }
  }
  if (window.ResizeObserver) new ResizeObserver(post).observe(document.body);
  window.addEventListener("load", function () { post(); window.parent.postMessage({ type: "live-figure-ready" }, "*"); });
  post();
})();
