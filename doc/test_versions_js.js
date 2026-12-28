/* Run site/versions.js (the copy at the root of an assembled site) on pages
 * of that site, with a small stand-in for the browser.
 *
 *   node test_versions_js.js SITE [--full]
 *
 * SITE is a site assembled by publish_site.py.  What is expected is derived
 * from its versions.json and from its files.  The pages are read for the
 * attributes of the switch and for the address of the script, so the
 * templates are tested with it.  With --full the site must have an old
 * release, a PDF, and a page which an older version does not have.
 * Called by test_publish_site.py.
 */
'use strict';
const fs = require('fs');
const path = require('path');
const vm = require('vm');

const site = path.resolve(process.argv[2] || '');
const full = process.argv[3] === '--full';
const ROOT = 'https://example.invalid/Komega/';
const code = fs.readFileSync(path.join(site, 'versions.js'), 'utf8');
const data = JSON.parse(fs.readFileSync(path.join(site, 'versions.json'), 'utf8'));
let checks = 0;
const seen = {};

function fail(what) { console.log('FAIL: versions.js: ' + what); process.exit(1); }
function expect(cond, what) { checks += 1; if (!cond) { fail(what); } }
function exists(rel) { return fs.existsSync(path.join(site, rel)); }

/* an element which has what versions.js uses, and no innerHTML */
function element(tag) {
  const e = {
    tagName: tag, childNodes: [], attributes: {}, listeners: {}, textContent: '',
    get firstChild() { return this.childNodes[0] || null; },
    appendChild(c) { this.childNodes.push(c); return c; },
    removeChild(c) { this.childNodes.splice(this.childNodes.indexOf(c), 1); return c; },
    insertBefore(c, ref) { const i = this.childNodes.indexOf(ref); this.childNodes.splice(i < 0 ? this.childNodes.length : i, 0, c); return c; },
    setAttribute(k, v) { this.attributes[k] = String(v); },
    getAttribute(k) { return k in this.attributes ? this.attributes[k] : null; },
    addEventListener(k, f) { this.listeners[k] = f; },
    text() { return this.textContent + this.childNodes.map((c) => c.text()).join(''); }
  };
  for (const k of ['innerHTML', 'outerHTML']) {
    Object.defineProperty(e, k, { set() { fail('versions.js sets ' + k); } });
  }
  e.insertAdjacentHTML = () => fail('versions.js calls insertAdjacentHTML');
  return e;
}

/* load one page: returns what the script left behind */
async function load(rel, options) {
  options = options || {};
  const html = fs.readFileSync(path.join(site, rel), 'utf8');
  const tag = (html.match(/<nav[^>]*data-komega-versions[^>]*>/) || [])[0];
  const src = (html.match(/<script[^>]*src="([^"]*versions\.js)"/) || [])[1];
  expect(tag && src, rel + ' has the switch and loads versions.js');
  const pageUrl = (options.root || ROOT) + rel.split(path.sep).join('/');
  const nav = element('nav');
  for (const m of tag.matchAll(/([a-z-]+)="([^"]*)"/g)) { nav.attributes[m[1]] = m[2]; }
  const fallbackLink = element('a');
  fallbackLink.textContent = 'All versions';
  nav.appendChild(fallbackLink);
  const article = element('div'), first = element('h1'), head = element('head');
  article.appendChild(first);
  const location = { href: pageUrl, protocol: new URL(pageUrl).protocol };
  const document = {
    currentScript: { src: new URL(src, pageUrl).href },
    head: head, body: element('body'),
    createElement: element,
    createTextNode(t) { const n = element('#text'); n.textContent = t; return n; },
    querySelector(sel) {
      if (sel === 'nav[data-komega-versions]') { return nav; }
      return sel === '.article-container' ? article : null;
    }
  };
  const requests = [];
  async function fetch(url, init) {
    requests.push(((init && init.method) || 'GET') + ' ' + url);
    if (options.fetch) { return options.fetch(url); }
    if (url.indexOf(ROOT) !== 0) { throw new Error('request outside the site: ' + url); }
    const file = url.slice(ROOT.length);
    if (file === 'versions.json' && options.data) { return { ok: true, json: async () => options.data }; }
    if (!exists(file)) { return { ok: false, status: 404 }; }
    return { ok: true, json: async () => JSON.parse(fs.readFileSync(path.join(site, file), 'utf8')) };
  }
  const window = { fetch: fetch };
  vm.runInNewContext(code, { document, window, location, fetch, URL });
  for (let i = 0; i < 20; i += 1) { await new Promise((r) => setImmediate(r)); }
  return { nav, article, first, head, location, requests, fallbackLink, src: document.currentScript.src };
}

async function settle() { for (let i = 0; i < 20; i += 1) { await new Promise((r) => setImmediate(r)); } }

async function page(dir, lang, name) {
  const rel = path.join(dir, lang, name + '.html');
  const p = await load(rel);
  const where = rel + ': ';
  const stable = data.stable;
  const release = dir === 'stable' ? stable : dir;
  const entry = data.versions.filter((v) => v.name === release)[0];
  expect(p.src === ROOT + 'versions.js', where + 'the script is the one at the root of the site (' + p.src + ')');
  expect(p.requests[0] === 'GET ' + ROOT + 'versions.json', where + 'versions.json of the root is read');

  /* the switch */
  const label = p.nav.childNodes[0], select = p.nav.childNodes[1];
  expect(label && label.tagName === 'label' && select && select.tagName === 'select' && label.htmlFor === select.id,
    where + 'the static link is replaced by a labelled select');
  expect(label.textContent === (lang === 'ja' ? 'バージョン' : 'Version'), where + 'label in the language of the page');
  const options = select.childNodes;
  expect(options.length === data.versions.length + (stable ? 1 : 0), where + 'one option per version, and stable');
  expect(options.filter((o) => o.selected).length === 1 && options.filter((o) => o.selected)[0].value === dir,
    where + 'the selected option is ' + dir);
  if (stable) {
    expect(options[0].value === 'stable' && options[0].textContent.indexOf('(' + stable + ')') > 0,
      where + 'the option of stable names its release');
    expect(lang !== 'ja' || options[0].textContent === '最新リリース版 (' + stable + ')', where + 'Japanese name of stable');
  }

  /* the PDF of this version: only when the file is there */
  const pdfs = p.nav.childNodes.filter((c) => c.className === 'komega-pdf');
  const pdfFile = dir + '/' + lang + '/komega.pdf';
  expect(pdfs.length === (exists(pdfFile) ? 1 : 0), where + 'PDF link ' + (exists(pdfFile) ? 'present' : 'absent'));
  if (pdfs.length) {
    expect(pdfs[0].href === ROOT + pdfFile, where + 'PDF link leads to ' + pdfFile);
    seen.pdf = true;
  } else { seen.nopdf = true; }
  if (dir === 'stable') { expect(Boolean(entry && entry.pdf) === pdfs.length > 0, where + 'stable is recognised as ' + stable); seen.stable = true; }

  /* the notes */
  const note = p.article.childNodes[0] === p.first ? null : p.article.childNodes[0];
  const old = entry.kind === 'release' && dir !== 'stable' && release !== stable;
  if (entry.kind === 'development' || old) {
    expect(note && note.className === 'komega-version-note' && note.getAttribute('role') === 'note'
      && p.article.childNodes[1] === p.first, where + 'a note stands before the text of the page');
    const text = note.text();
    if (old) {
      seen.old = true;
      expect(text === (lang === 'ja'
        ? 'これはバージョン ' + release + ' のマニュアルであり, 最新のリリース版ではない. 最新のリリース版についてはバージョン ' + stable + ' のマニュアルを参照のこと.'
        : 'This is the manual of version ' + release + ', which is not the latest release. See the manual of the latest release (' + stable + ').'),
        where + 'note of an old release: ' + text);
    } else if (stable) {
      seen.dev = true;
      expect(text === (lang === 'ja'
        ? 'これは開発版のマニュアルである. 最新のリリース版についてはバージョン ' + stable + ' のマニュアルを参照のこと.'
        : 'This is the manual of the development version. See the manual of the latest release (' + stable + ').'),
        where + 'note of the development version: ' + text);
    } else {
      seen.devonly = true;
      expect(text === (lang === 'ja' ? 'これは開発版のマニュアルである.' : 'This is the manual of the development version.')
        && note.childNodes.filter((c) => c.tagName === 'a').length === 0, where + 'note without a release: ' + text);
    }
    const links = note.childNodes.filter((c) => c.tagName === 'a');
    if (stable) {
      const same = 'stable/' + lang + '/' + name + '.html';
      expect(links.length === 1 && links[0].href === ROOT + (exists(same) ? same : 'stable/' + lang + '/index.html'),
        where + 'the note leads to the same page of stable, or to its first page');
    }
  } else {
    expect(note === null, where + 'no note on the newest release');
    seen.nonote = true;
  }

  /* choosing another version: the same page there, or its first page */
  for (const o of options) {
    if (o.value === dir) { continue; }
    select.value = o.value;
    select.listeners.change();
    await settle();
    const same = o.value + '/' + lang + '/' + name + '.html';
    const there = exists(same);
    expect(p.location.href === ROOT + (there ? same : o.value + '/' + lang + '/index.html'),
      where + 'switch to ' + o.value + ' -> ' + p.location.href);
    if (!there) { seen.fallback = true; }
    if (name.indexOf('/') > 0 && there) { seen.nested = true; }
  }
}

async function unchanged(what, rel, options) {
  const p = await load(rel, options);
  expect(p.nav.childNodes.length === 1 && p.nav.childNodes[0] === p.fallbackLink && p.article.childNodes.length === 1
    && p.head.childNodes.length === 0, what + ': the static link stays, no switch, no note, no style');
  return p;
}

(async function () {
  const dirs = data.versions.map((v) => v.path).concat(data.stable ? ['stable'] : []);
  for (const dir of dirs) {
    for (const lang of ['en', 'ja']) {
      for (const name of ['index', 'overview', 'tutorial/ss', 'reference/solvers', 'new_page']) {
        if (exists(path.join(dir, lang, name + '.html'))) { await page(dir, lang, name); }
      }
    }
  }
  const some = path.join(dirs[0], 'en', 'tutorial', 'ss.html');
  const p = await unchanged('page opened from disk (file:)', some, { root: 'file:///home/someone/site/' });
  expect(p.requests.length === 0, 'file: nothing is requested');
  await unchanged('versions.json missing (404)', some, { fetch: async () => ({ ok: false, status: 404 }) });
  await unchanged('the request fails', some, { fetch: async () => { throw new Error('network'); } });
  await unchanged('versions.json is not JSON', some, { fetch: async () => ({ ok: true, json: async () => { throw new SyntaxError('x'); } }) });
  await unchanged('versions.json without versions', some, { data: { stable: null, versions: [] } });

  /* names are inserted as text */
  const evil = '<img src=x onerror=alert(1)>';
  const q = await load(some, { data: { stable: evil, versions: [
    { name: dirs[0], path: dirs[0], kind: 'development', pdf: false },
    { name: evil, path: evil, kind: 'release', pdf: false }] } });
  const opts = q.nav.childNodes[1].childNodes;
  expect(opts.length === 3 && opts[2].textContent === evil && opts[0].textContent.indexOf(evil) > 0
    && q.article.childNodes[0].text().indexOf(evil) > 0, 'a name with markup appears as text (textContent), not as HTML');

  const need = full ? ['pdf', 'stable', 'old', 'dev', 'nonote', 'fallback', 'nested'] : [];
  for (const k of need) { expect(seen[k], '--full: the site has a case of "' + k + '"'); }
  console.log('ok: versions.js run on the pages of ' + dirs.join(', ') + ': ' + checks + ' checks (cases: '
    + Object.keys(seen).sort().join(', ') + ')');
}()).catch((e) => fail(e.stack || String(e)));
