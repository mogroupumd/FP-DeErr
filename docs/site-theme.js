/* FP-DeErr light/dark switch. The theme itself is applied before the page draws by the small inline script in each
   page's <head>; this file only wires the header button and remembers the choice (localStorage "fpdeerr-theme"). */
(function () {
  'use strict';
  var KEY = 'fpdeerr-theme', root = document.documentElement;
  function current() { return root.getAttribute('data-theme') === 'light' ? 'light' : 'dark'; }
  function label(btn) {
    var next = current() === 'light' ? 'dark' : 'light';
    btn.setAttribute('aria-label', 'Switch to ' + next + ' theme');
    btn.setAttribute('title', 'Switch to ' + next + ' theme');
    btn.setAttribute('aria-pressed', current() === 'light' ? 'true' : 'false');
  }
  function set(theme) {
    if (theme === 'light') root.setAttribute('data-theme', 'light'); else root.removeAttribute('data-theme');
    try { localStorage.setItem(KEY, theme); } catch (e) {}
    document.querySelectorAll('.theme-toggle').forEach(label);
  }
  function init() {
    document.querySelectorAll('.theme-toggle').forEach(function (btn) {
      label(btn);
      btn.addEventListener('click', function () { set(current() === 'light' ? 'dark' : 'light'); });
    });
    // phones: the nav links and the tab rows scroll sideways inside their bar. Fade the edge that has more to show,
    // and start the nav scrolled so the current page's link is visible.
    var strips = document.querySelectorAll('nav .nav-links, .tab-bar');
    function edges(el) {
      var max = el.scrollWidth - el.clientWidth;
      el.classList.toggle('sx-l', max > 2 && el.scrollLeft > 2);
      el.classList.toggle('sx-r', max > 2 && el.scrollLeft < max - 2);
    }
    strips.forEach(function (el) {
      var cur = el.matches('.nav-links') ? el.querySelector('a.nav-highlight') : null;
      if (cur && el.scrollWidth > el.clientWidth) {
        var x = cur.getBoundingClientRect().left - el.getBoundingClientRect().left + el.scrollLeft;
        el.scrollLeft = Math.max(0, x - (el.clientWidth - cur.offsetWidth) / 2);
      }
      edges(el);
      el.addEventListener('scroll', function () { edges(el); }, { passive: true });
    });
    window.addEventListener('resize', function () { strips.forEach(edges); });
    // another open tab changed the theme
    window.addEventListener('storage', function (e) {
      if (e.key === KEY) set(e.newValue === 'light' ? 'light' : 'dark');
    });
  }
  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', init); else init();
})();
