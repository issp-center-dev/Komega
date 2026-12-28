/* Version switch and version notes of the published Komega manuals.
 *
 * This file is copied to the ROOT of the published site by doc/publish_site.py
 * and is loaded from there by every page of every version, so that a change
 * here also reaches the versions which were published earlier.  It reads
 * versions.json (same directory) and
 *   - replaces the link "All versions" in the sidebar by a list of the
 *     versions, each leading to the same page of that version (or to its
 *     first page when that version does not have the page);
 *   - adds a link to the PDF of the version, when there is one;
 *   - adds a note at the top of the pages of the development version and of
 *     releases which are not the newest one.
 * Without versions.json (a page opened from disk, a local build) nothing is
 * changed and the link "All versions" stays.
 */
(function () {
  'use strict';
  var script = document.currentScript;
  var nav = document.querySelector('nav[data-komega-versions]');
  if (!script || !nav || !window.fetch || !/^https?:$/.test(location.protocol)) { return; }

  var root = new URL('.', script.src).href;            // .../Komega/
  if (location.href.indexOf(root) !== 0) { return; }
  var current = location.href.slice(root.length).split('/')[0];   // "latest", "3.0.0", "stable"
  var lang = nav.getAttribute('data-lang') === 'ja' ? 'ja' : 'en';
  var page = nav.getAttribute('data-page') || 'index';
  var TEXT = {
    en: {
      label: 'Version', stable: 'stable', development: 'development', pdf: 'PDF of this version',
      dev: ['This is the manual of the development version.'],
      old: ['This is the manual of version ', ', which is not the latest release.'],
      see: [' See the ', '.'],
      link: ['manual of the latest release (', ')']
    },
    ja: {
      label: 'バージョン', stable: '最新リリース版', development: '開発版', pdf: 'このバージョンのPDF',
      dev: ['これは開発版のマニュアルである.'],
      old: ['これはバージョン ', ' のマニュアルであり, 最新のリリース版ではない.'],
      see: [' 最新のリリース版については', 'を参照のこと.'],
      link: ['バージョン ', ' のマニュアル']
    }
  }[lang];

  function url(path, name) { return root + path + '/' + lang + '/' + name + '.html'; }

  /* the same page of another version if it exists there, else its first page */
  function samePage(path, use) {
    var target = url(path, page), fallback = url(path, 'index');
    if (page === 'index') { use(target); return; }
    fetch(target, { method: 'HEAD' })
      .then(function (r) { use(r.ok ? target : fallback); })
      .catch(function () { use(fallback); });
  }

  function addStyle() {
    var style = document.createElement('style');
    style.textContent =
      '.sidebar-version label{display:block;margin:0 0 .25rem;font-size:var(--sidebar-caption-font-size,.8rem);' +
      'color:var(--color-foreground-secondary,#5a5c63);text-align:left}' +
      '.sidebar-version select{display:block;width:100%;min-height:44px;padding:.4rem .5rem;font:inherit;' +
      'font-size:var(--sidebar-item-font-size,.9rem);color:var(--color-foreground-primary,#000);' +
      'background:var(--color-background-primary,#fff);border:1px solid var(--color-brand-primary,#1b6b1f);' +
      'border-radius:.25rem}' +
      '.sidebar-version select:focus-visible{outline:2px solid var(--color-brand-primary,#1b6b1f);outline-offset:2px}' +
      '.sidebar-version a.komega-pdf{display:block;min-width:0;margin-top:.5rem}' +
      '.komega-version-note{margin:0 0 1.25rem;padding:.75rem 1rem;border:1px solid var(--color-brand-primary,#1b6b1f);' +
      'border-left-width:.4rem;border-radius:.25rem;background:var(--color-background-secondary,#f8f9fb);' +
      'color:var(--color-foreground-primary,#000)}' +
      '.komega-version-note a{color:var(--color-brand-content,#17641b);text-decoration:underline}';
    document.head.appendChild(style);
  }

  function build(data) {
    var versions = (data && data.versions) || [];
    var stable = data && data.stable;
    var entries = [];
    if (stable) { entries.push({ path: 'stable', text: TEXT.stable + ' (' + stable + ')' }); }
    versions.forEach(function (v) {
      entries.push({ path: v.path, text: v.kind === 'development' ? v.name + ' (' + TEXT.development + ')' : v.name });
    });
    if (!entries.length) { return; }
    addStyle();

    /* the switch */
    var label = document.createElement('label');
    var select = document.createElement('select');
    select.id = 'komega-version-select';
    label.htmlFor = select.id;
    label.textContent = TEXT.label;
    entries.forEach(function (e) {
      var option = document.createElement('option');
      option.value = e.path;
      option.textContent = e.text;
      option.selected = e.path === current;
      select.appendChild(option);
    });
    select.addEventListener('change', function () {
      samePage(select.value, function (target) { location.href = target; });
    });
    while (nav.firstChild) { nav.removeChild(nav.firstChild); }
    nav.appendChild(label);
    nav.appendChild(select);

    /* the PDF of this version */
    var name = current === 'stable' ? stable : current;
    var entry = versions.filter(function (v) { return v.name === name; })[0];
    if (entry && entry.pdf) {
      var pdf = document.createElement('a');
      pdf.className = 'komega-pdf';
      pdf.href = root + current + '/' + lang + '/komega.pdf';
      pdf.textContent = TEXT.pdf;
      nav.appendChild(pdf);
    }

    /* the note on the development version and on old releases */
    if (!entry || current === 'stable') { return; }
    /* the texts are templates in two parts, so that the number of the
       version and the link can stand inside the sentence; everything is
       inserted as text, never as HTML */
    var text;
    if (entry.kind === 'development') { text = TEXT.dev[0]; }
    else if (stable && entry.name !== stable) { text = TEXT.old[0] + entry.name + TEXT.old[1]; }
    else { return; }
    var note = document.createElement('aside');
    note.className = 'komega-version-note';
    note.setAttribute('role', 'note');
    if (stable) {
      var a = document.createElement('a');
      a.href = url('stable', 'index');
      a.textContent = TEXT.link[0] + stable + TEXT.link[1];
      note.appendChild(document.createTextNode(text + TEXT.see[0]));
      note.appendChild(a);
      note.appendChild(document.createTextNode(TEXT.see[1]));
      samePage('stable', function (target) { a.href = target; });
    } else {
      note.appendChild(document.createTextNode(text));
    }
    var place = document.querySelector('.article-container') || document.querySelector('[role="main"]') || document.body;
    place.insertBefore(note, place.firstChild);
  }

  fetch(root + 'versions.json', { cache: 'no-cache' })
    .then(function (r) { return r.ok ? r.json() : null; })
    .then(function (data) { if (data) { build(data); } })
    .catch(function () { /* no list of versions: the static link stays */ });
}());
