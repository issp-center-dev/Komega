#!/usr/bin/env python3
"""Assemble the published site of the Komega manuals (the gh-pages branch).

Layout of the site:

  index.html            choice of the language and of the version
  versions.json         the versions: name, path, kind, pdf; and which is stable
  versions.js           version switch and version notes, loaded by every page
  .nojekyll
  latest/{en,ja}/       the manual of the development version (branch master)
  X.Y.Z/{en,ja}/        the manual of release X.Y.Z (tag vX.Y.Z)
  stable/{en,ja}/       a copy of the newest release
  <v>/{en,ja}/komega.pdf   the PDF of each version (when it was built)
  library/, software/   stubs and PDF copies at the addresses used before 3.0.0;
                        they lead to stable/, or to latest/ before the first release

Commands:

  publish_site.py update --site SITE --html HTML --version V [--pdf-en F --pdf-ja F]
      Put the manual built in HTML (it contains en/ and ja/) into SITE as
      version V ("latest" or X.Y.Z) and rewrite everything which depends on
      the list of the versions.  Only V/ (and stable/, when V is the newest
      release) is replaced; the directories of the other versions are kept.
      A release needs both PDF files.  Everything at the root of SITE which
      this script does not manage is removed (the site of 2020 in the first
      run), except .git and CNAME.

      The list of the versions is taken from the directories which are on
      the site (latest and X.Y.Z with en/index.html and ja/index.html), not
      from the versions.json found there: two updates applied in either
      order give the same site.  A version is "latest" or X.Y.Z, nothing
      else; a pre-release name such as 3.1.0rc1 is refused.  SITE and what
      this script manages in it must be real directories and files: a
      symbolic link at the root of SITE, in a version which is kept, in HTML
      or in place of a PDF is refused before anything is changed.

  publish_site.py check SITE
      Check the assembled site: the list of the versions against the
      directories, every local link of every page (including the stubs and
      the page of the versions), and the targets of the version switch.

The HTML must have been built with KOMEGA_DOC_VERSION set (see doc/README.md).
"""
import argparse
import filecmp
import html
import json
import os
import re
import shutil
import sys
from html.parser import HTMLParser

import make_redirects

HERE = os.path.dirname(os.path.abspath(__file__))
LANGS = ('en', 'ja')
KEEP = ('.git', 'CNAME')                       # never touched at the root of the site
ROOT_FILES = ('index.html', 'versions.json', 'versions.js', '.nojekyll')
OLD_PDFS = ('library/%s/_build/latex/komega.pdf', 'software/%s/_build/latex/shiftk.pdf')
RELEASE = re.compile(r'(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)')   # used with fullmatch


def release_key(name):
    return tuple(int(x) for x in name.split('.'))


def kind_of(name):
    """'development', 'release', or None for a name which is not a version"""
    if not isinstance(name, str):
        return None
    if name == 'latest':
        return 'development'
    return 'release' if RELEASE.fullmatch(name) else None


def refuse(what):
    sys.exit('publish_site: refused: ' + what)


def no_links(path, what):
    """path is not a symbolic link and contains none"""
    if os.path.islink(path):
        refuse('%s (%s) is a symbolic link' % (what, path))
    for d, dirs, files in os.walk(path):
        for name in dirs + files:
            if os.path.islink(os.path.join(d, name)):
                refuse('%s contains a symbolic link: %s' % (what, os.path.join(d, name)))


def site_versions(site):
    """The versions which are on the site: from its directories."""
    out = []
    for name in os.listdir(site):
        path = os.path.join(site, name)
        if kind_of(name) and all(os.path.isfile(os.path.join(path, lang, 'index.html')) for lang in LANGS):
            out.append({'name': name, 'path': name, 'kind': kind_of(name),
                        'pdf': all(os.path.isfile(os.path.join(path, lang, 'komega.pdf')) for lang in LANGS)})
    return sort_versions(out)


def sort_versions(versions):
    return sorted(versions, key=lambda v: (0,) if v['kind'] == 'development'
                  else (1,) + tuple(-x for x in release_key(v['name'])))


def remove(path):
    if os.path.isdir(path) and not os.path.islink(path):
        shutil.rmtree(path)
    else:
        os.remove(path)


def stable_of(versions):
    releases = [v['name'] for v in versions if v['kind'] == 'release']
    return max(releases, key=release_key) if releases else None


def index_page(versions, stable):
    """The page at the root of the site: no script, works from disk."""
    default = 'stable' if stable else 'latest'
    what = {'en': 'released version %s' % stable, 'ja': 'リリース版 %s' % stable} if stable else \
           {'en': 'development version', 'ja': '開発版'}
    rows = []
    listed = ([{'name': 'stable (%s)' % stable, 'path': 'stable',
                'pdf': next(v for v in versions if v['name'] == stable).get('pdf')}] if stable else []) + versions
    for v in listed:
        name = v['name'] + (' (development)' if v.get('kind') == 'development' else '')
        cells = ['<th scope="row">%s</th>' % html.escape(name)]
        for lang, label in (('en', 'English'), ('ja', '日本語')):
            links = ['<a href="%s/%s/index.html" hreflang="%s">HTML</a>' % (v['path'], lang, lang)]
            if v.get('pdf'):
                links.append('<a href="%s/%s/komega.pdf" hreflang="%s">PDF</a>' % (v['path'], lang, lang))
            cells.append('<td>%s</td>' % ' · '.join(
                l.replace('">', '" aria-label="%s, %s, %s">' % (html.escape(name), label, 'HTML' if 'index.html' in l else 'PDF'), 1)
                for l in links))
        rows.append('    <tr>' + ''.join(cells) + '</tr>')
    return '''<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Kω manual</title>
<style>
  body { font-family: system-ui, -apple-system, "Segoe UI", "Hiragino Sans", "Noto Sans JP", sans-serif;
         max-width: 40rem; margin: 3rem auto; padding: 0 1.5rem; line-height: 1.6;
         color: #1c1c1c; background: #ffffff; }
  h1 { font-size: 1.6rem; }
  h2 { font-size: 1.2rem; margin-top: 2.5rem; }
  ul { list-style: none; padding: 0; }
  li { margin: 0.75rem 0; }
  a { color: #17641b; }
  .main a { display: inline-block; padding: 0.6rem 1rem; border: 1px solid #17641b; border-radius: 0.25rem;
            text-decoration: none; font-weight: 600; }
  table { border-collapse: collapse; width: 100%%; }
  th, td { text-align: left; padding: 0.6rem 0.5rem; border-bottom: 1px solid #c9ccd1; }
  @media (prefers-color-scheme: dark) {
    body { color: #e8e8e8; background: #131416; }
    a, .main a { color: #a6dc68; border-color: #a6dc68; }
    th, td { border-color: #4a4d52; }
  }
</style>
</head>
<body>
<h1>Kω manual</h1>
<ul class="main">
  <li><a href="%(d)s/en/index.html" hreflang="en">Manual in English (%(en)s)</a></li>
  <li><a href="%(d)s/ja/index.html" hreflang="ja" lang="ja">日本語マニュアル (%(ja)s)</a></li>
</ul>
<h2>All versions <span lang="ja">/ すべてのバージョン</span></h2>
<table>
  <thead>
    <tr><th scope="col">Version</th><th scope="col">English</th><th scope="col" lang="ja">日本語</th></tr>
  </thead>
  <tbody>
%(rows)s
  </tbody>
</table>
</body>
</html>
''' % {'d': default, 'en': html.escape(what['en']), 'ja': html.escape(what['ja']), 'rows': '\n'.join(rows)}


def update(site, built, version, pdfs):
    kind = kind_of(version)
    if not kind:
        refuse('the version must be "latest" or X.Y.Z, not %r' % version)
    site = os.path.abspath(site)
    for lang in LANGS:
        no_links(os.path.join(built, lang), 'the HTML')
        page = os.path.join(built, lang, 'index.html')
        if not os.path.isfile(page):
            sys.exit('publish_site: %s does not exist' % page)
        with open(page, encoding='utf-8') as f:
            if 'data-komega-versions' not in f.read():
                sys.exit('publish_site: %s was built without KOMEGA_DOC_VERSION' % page)
    has_pdf = all(pdfs.get(lang) for lang in LANGS)
    for lang in LANGS:
        if pdfs.get(lang) and (os.path.islink(pdfs[lang]) or not os.path.isfile(pdfs[lang])):
            refuse('%s does not exist or is not a regular file' % pdfs[lang])
    if kind == 'release' and not has_pdf:
        sys.exit('publish_site: a release needs --pdf-en and --pdf-ja')
    # the site is a real directory, nothing at its root is a symbolic link,
    # and the versions which are kept contain none: then nothing below is
    # removed, written or read outside the site
    if os.path.islink(site) or (os.path.exists(site) and not os.path.isdir(site)):
        refuse('the site (%s) is a symbolic link or not a directory' % site)
    os.makedirs(site, exist_ok=True)
    real = os.path.realpath(site)
    for name in sorted(os.listdir(site)):
        path = os.path.join(site, name)
        if os.path.islink(path) or os.path.dirname(os.path.realpath(path)) != real:
            refuse('%s at the root of the site is a symbolic link' % name)

    # 1. the versions already on the site
    versions = [v for v in site_versions(site) if v['name'] != version]
    for v in versions:
        no_links(os.path.join(site, v['path']), 'the version %s of the site' % v['name'])
    kept = set(v['path'] for v in versions) | set(KEEP)

    # 2. remove what this script does not manage (the site of 2020 in the
    #    first run) and what it writes again below
    for name in sorted(os.listdir(site)):
        if name not in kept:
            if name not in ROOT_FILES + ('stable', 'library', 'software', version):
                print('publish_site: removing %s (not part of the versioned site)' % name)
            remove(os.path.join(site, name))

    # 3. this version
    for lang in LANGS:
        shutil.copytree(os.path.join(built, lang), os.path.join(site, version, lang))
        if has_pdf:
            shutil.copyfile(pdfs[lang], os.path.join(site, version, lang, 'komega.pdf'))
    versions.append({'name': version, 'path': version, 'kind': kind, 'pdf': has_pdf})
    versions = sort_versions(versions)

    # 4. stable: a copy of the newest release
    stable = stable_of(versions)
    if stable:
        shutil.copytree(os.path.join(site, stable), os.path.join(site, 'stable'))

    # 5. the files at the root
    with open(os.path.join(site, 'versions.json'), 'w', encoding='utf-8') as f:
        json.dump({'stable': stable, 'versions': versions}, f, indent=2)
        f.write('\n')
    shutil.copyfile(os.path.join(HERE, 'site', 'versions.js'), os.path.join(site, 'versions.js'))
    with open(os.path.join(site, 'index.html'), 'w', encoding='utf-8') as f:
        f.write(index_page(versions, stable))
    open(os.path.join(site, '.nojekyll'), 'w').close()

    # 6. the addresses used before 3.0.0
    default = 'stable' if stable else 'latest'
    if os.path.isdir(os.path.join(site, default)):
        make_redirects.main(site, default)
        for lang in LANGS:
            pdf = os.path.join(site, default, lang, 'komega.pdf')
            if os.path.isfile(pdf):
                for old in OLD_PDFS:
                    target = os.path.join(site, old % lang)
                    os.makedirs(os.path.dirname(target), exist_ok=True)
                    shutil.copyfile(pdf, target)
    print('publish_site: %s updated; versions: %s; stable: %s'
          % (version, ', '.join(v['name'] for v in versions), stable))


class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links = []

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        for key in ('href', 'src'):
            if a.get(key):
                self.links.append(a[key])
        if tag == 'meta' and (a.get('http-equiv') or '').lower() == 'refresh':
            m = re.search(r'url=(.*)$', a.get('content') or '', re.I)
            if m:
                self.links.append(m.group(1).strip())


def tree(path):
    out = set()
    for d, _, files in os.walk(path):
        for f in files:
            out.add(os.path.relpath(os.path.join(d, f), path))
    return out


def check(site):
    errors = []
    site = os.path.abspath(site)
    with open(os.path.join(site, 'versions.json'), encoding='utf-8') as f:
        data = json.load(f)
    versions, stable = data['versions'], data['stable']
    for v in versions:
        if not kind_of(v.get('name')) or v.get('path') != v['name'] or v.get('kind') != kind_of(v['name']):
            print('publish_site check: versions.json: %r is not a version' % (v,), file=sys.stderr)
            return 1
    names = [v['name'] for v in versions]
    paths = [v['path'] for v in versions] + (['stable'] if stable else [])
    if versions != site_versions(site):
        errors.append('versions.json does not list the versions which are on the site (%s)'
                      % ', '.join(v['name'] for v in site_versions(site)))
    for d, dirs, files in os.walk(site):
        if d == site and '.git' in dirs:
            dirs.remove('.git')
        for name in dirs + files:
            if os.path.islink(os.path.join(d, name)):
                errors.append('%s is a symbolic link' % os.path.relpath(os.path.join(d, name), site))

    # the list of the versions against the directories
    if stable != stable_of(versions):
        errors.append('versions.json: stable is %s, the newest release is %s' % (stable, stable_of(versions)))
    for v in versions:
        for lang in LANGS:
            if not os.path.isfile(os.path.join(site, v['path'], lang, 'index.html')):
                errors.append('%s/%s/index.html is missing' % (v['path'], lang))
            pdf = os.path.isfile(os.path.join(site, v['path'], lang, 'komega.pdf'))
            if pdf != bool(v.get('pdf')):
                errors.append('%s/%s/komega.pdf: versions.json says pdf=%s' % (v['path'], lang, v.get('pdf')))
    if stable:
        a, b = os.path.join(site, stable), os.path.join(site, 'stable')
        if tree(a) != tree(b) or filecmp.cmpfiles(a, b, sorted(tree(a)), shallow=False)[1:] != ([], []):
            errors.append('stable/ is not a copy of %s/' % stable)
    elif os.path.exists(os.path.join(site, 'stable')):
        errors.append('stable/ exists without a release')
    allowed = set(paths) | set(ROOT_FILES) | set(KEEP) | {'library', 'software'}
    for name in sorted(set(os.listdir(site)) - allowed):
        errors.append('%s at the root of the site is not managed' % name)

    # every local link of every page
    pages = links = 0
    for rel in sorted(tree(site)):
        if not rel.endswith('.html') or rel.split(os.sep)[0] == '.git':
            continue
        pages += 1
        parser = Links()
        with open(os.path.join(site, rel), encoding='utf-8') as f:
            parser.feed(f.read())
        for link in parser.links:
            if re.match(r'^[a-zA-Z][a-zA-Z0-9+.-]*:', link) or link.startswith(('#', '//')):
                continue
            links += 1
            target = os.path.normpath(os.path.join(site, os.path.dirname(rel), link.split('#')[0].split('?')[0]))
            if os.path.isdir(target):
                target = os.path.join(target, 'index.html')
            if not (target.startswith(site + os.sep) and os.path.isfile(target)):
                errors.append('%s: link %s does not lead to a file of the site' % (rel, link))

    # the version switch and the notes: from every page of every version to
    # the same page of every other version, or to its first page
    same = first = 0
    for a in paths:
        for lang in LANGS:
            for rel in tree(os.path.join(site, a, lang)):
                if not rel.endswith('.html') or rel.startswith('_'):
                    continue
                for b in paths:
                    if os.path.isfile(os.path.join(site, b, lang, rel)):
                        same += 1
                    elif os.path.isfile(os.path.join(site, b, lang, 'index.html')):
                        first += 1
                    else:
                        errors.append('switch from %s/%s/%s to %s: no page' % (a, lang, rel, b))
    for e in errors:
        print('publish_site check: ' + e, file=sys.stderr)
    if errors:
        return 1
    print('publish_site check: versions %s, stable %s; %d pages, %d local links, all resolve; '
          'version switch: %d targets are the same page, %d fall back to the first page'
          % (', '.join(names), stable, pages, links, same, first))
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    sub = parser.add_subparsers(dest='command', required=True)
    u = sub.add_parser('update')
    u.add_argument('--site', required=True)
    u.add_argument('--html', required=True)
    u.add_argument('--version', required=True)
    u.add_argument('--pdf-en')
    u.add_argument('--pdf-ja')
    c = sub.add_parser('check')
    c.add_argument('site')
    args = parser.parse_args()
    if args.command == 'update':
        update(args.site, args.html, args.version, {'en': args.pdf_en, 'ja': args.pdf_ja})
        return 0
    return check(args.site)


if __name__ == '__main__':
    sys.exit(main())
