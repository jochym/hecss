(function () {
  var version = window.HECSS_DOCS_VERSION;
  var header = document.querySelector('.md-header__inner');
  if (!version || !header) return;
  var badge = document.createElement('span');
  badge.className = 'md-header__version';
  badge.textContent = 'v' + version;
  header.insertBefore(badge, header.querySelector('.md-header__source'));
})();
