/* Applied before first paint to avoid a flash of the wrong theme. */
(function () {
  try {
    var t = localStorage.getItem('seqtool.theme');
    if (t === 'light' || t === 'dark') document.documentElement.dataset.theme = t;
  } catch (e) { /* storage blocked */ }
})();
