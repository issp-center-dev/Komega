#!/usr/bin/env python3
"""Test doc/publish_site.py on a scratch directory, without publishing.

Usage: python3 test_publish_site.py HTML WORK
  HTML: a manual built with KOMEGA_DOC_VERSION set (contains en/ and ja/);
        the same build is used for every version of the test.
  WORK: a scratch directory (removed and created again).

The sequence is the life of the site:
  1. first run on a tree like the gh-pages branch of 2020  -> latest only
  2. tag v3.0.0                                            -> 3.0.0 and stable
  3. master again                                          -> only latest changes
  4. tag v3.0.1                                            -> stable moves, 3.0.0 stays
  5. 3.0.0 built again (backfill)                          -> stable stays 3.0.1
After each step "publish_site.py check" verifies every local link of the site.
"""
import hashlib
import json
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
LEGACY = ['.nojekyll', 'index.html', 'http2https.sh', 'CNAME',
          'library/en/conf.py', 'library/en/index.rst', 'library/en/_build/html/index.html',
          'library/en/_build/html/komega_usage_en.html', 'library/en/_build/doctrees/index.doctree',
          'library/en/_build/latex/komega.pdf', 'library/ja/_build/html/komega_usage_ja.html',
          'software/en/_build/html/shiftk_flow_en.html', 'software/ja/_build/latex/shiftk.pdf',
          'software/figs/flow.pdf', '.git/HEAD']


def run(*args, ok=True):
    p = subprocess.run([sys.executable, os.path.join(HERE, 'publish_site.py')] + list(args),
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    if (p.returncode == 0) != ok:
        sys.exit('FAIL: publish_site.py %s -> %d\n%s' % (' '.join(args), p.returncode, p.stdout))
    return p.stdout


def digest(path):
    """one hash of a directory tree (names and contents)"""
    h = hashlib.sha256()
    for d, dirs, files in os.walk(path):
        dirs.sort()
        for f in sorted(files):
            full = os.path.join(d, f)
            h.update(os.path.relpath(full, path).encode())
            with open(full, 'rb') as fh:
                h.update(fh.read())
    return h.hexdigest()


def expect(cond, what):
    if not cond:
        sys.exit('FAIL: ' + what)
    print('ok: ' + what)


def main(built, work):
    if os.path.exists(work):
        shutil.rmtree(work)
    site = os.path.join(work, 'site')
    for rel in LEGACY:
        os.makedirs(os.path.dirname(os.path.join(site, rel)), exist_ok=True)
        with open(os.path.join(site, rel), 'w') as f:
            f.write('2020\n')
    pdf = {}
    for lang in ('en', 'ja'):
        pdf[lang] = os.path.join(work, 'komega_%s.pdf' % lang)
        with open(pdf[lang], 'w') as f:
            f.write('%PDF-1.4 test ' + lang + '\n')
    with_pdf = ['--pdf-en', pdf['en'], '--pdf-ja', pdf['ja']]
    # the version 3.0.0 of the test is HTML; the later ones have one page more,
    # for the fall-back of the version switch
    old = built
    built = os.path.join(work, 'html_with_one_more_page')
    shutil.copytree(old, built)
    for lang in ('en', 'ja'):
        shutil.copyfile(os.path.join(built, lang, 'contact.html'), os.path.join(built, lang, 'new_page.html'))
    def versions():
        with open(os.path.join(site, 'versions.json'), encoding='utf-8') as f:
            return json.load(f)
    def stub():
        with open(os.path.join(site, 'library', 'en', '_build', 'html', 'komega_usage_en.html')) as f:
            return f.read()

    # 1. first run: latest, without PDF (a LaTeX failure must not block it)
    out = run('update', '--site', site, '--html', built, '--version', 'latest')
    print(run('check', site).strip())
    expect(sorted(os.listdir(site)) == ['.git', '.nojekyll', 'CNAME', 'index.html', 'latest', 'library',
                                        'software', 'versions.js', 'versions.json'],
           'first run: the root holds latest/, the stubs and the root files; .git and CNAME are kept')
    expect('removing http2https.sh' in out, 'first run: the removal of the 2020 files is reported')
    expect(not os.path.exists(os.path.join(site, 'library', 'en', 'conf.py'))
           and not os.path.exists(os.path.join(site, 'library', 'en', '_build', 'doctrees'))
           and not os.path.exists(os.path.join(site, 'software', 'figs')),
           'first run: sources and build products of 2020 are gone')
    expect(versions() == {'stable': None, 'versions': [
        {'name': 'latest', 'path': 'latest', 'kind': 'development', 'pdf': False}]}, 'first run: versions.json')
    expect('../../../../latest/en/reference/solvers.html' in stub(), 'first run: the stubs lead to latest/')
    expect(not os.path.exists(os.path.join(site, 'library', 'en', '_build', 'latex', 'komega.pdf')),
           'first run without PDF: no file at the old PDF address')
    first = digest(site)
    run('update', '--site', site, '--html', built, '--version', 'latest')
    expect(digest(site) == first, 'the same run again changes nothing')

    # a release without PDF is refused, and so is a build without the switch
    run('update', '--site', site, '--html', built, '--version', '3.0.0', ok=False)
    run('update', '--site', site, '--html', built, '--version', 'v3.0.0', *with_pdf, ok=False)
    expect(digest(site) == first, 'a refused update leaves the site unchanged')

    # 2. tag v3.0.0 (without the additional page)
    latest = digest(os.path.join(site, 'latest'))
    run('update', '--site', site, '--html', old, '--version', '3.0.0', *with_pdf)
    print(run('check', site).strip())
    expect(versions()['stable'] == '3.0.0' and [v['name'] for v in versions()['versions']] == ['latest', '3.0.0'],
           'tag 3.0.0: versions.json lists latest and 3.0.0, stable is 3.0.0')
    expect(digest(os.path.join(site, 'stable')) == digest(os.path.join(site, '3.0.0')), 'tag 3.0.0: stable/ is a copy')
    expect(digest(os.path.join(site, 'latest')) == latest, 'tag 3.0.0: latest/ is untouched')
    expect('../../../../stable/en/reference/solvers.html' in stub(), 'tag 3.0.0: the stubs lead to stable/')
    expect(os.path.isfile(os.path.join(site, 'software', 'ja', '_build', 'latex', 'shiftk.pdf'))
           and os.path.isfile(os.path.join(site, '3.0.0', 'en', 'komega.pdf')),
           'tag 3.0.0: PDF in the version and at the old addresses')
    with open(os.path.join(site, 'index.html'), encoding='utf-8') as f:
        expect('href="stable/en/index.html"' in f.read(), 'tag 3.0.0: the first page of the site leads to stable/')

    # 3. master again, now with PDF
    before = {d: digest(os.path.join(site, d)) for d in ('3.0.0', 'stable')}
    run('update', '--site', site, '--html', built, '--version', 'latest', *with_pdf)
    print(run('check', site).strip())
    expect(before == {d: digest(os.path.join(site, d)) for d in ('3.0.0', 'stable')},
           'master again: 3.0.0/ and stable/ are untouched')
    expect(versions()['versions'][0] == {'name': 'latest', 'path': 'latest', 'kind': 'development', 'pdf': True},
           'master again: latest now has its PDF')

    # 4. tag v3.0.1
    before = {d: digest(os.path.join(site, d)) for d in ('3.0.0', 'latest')}
    run('update', '--site', site, '--html', built, '--version', '3.0.1', *with_pdf)
    print(run('check', site).strip())
    expect(before == {d: digest(os.path.join(site, d)) for d in ('3.0.0', 'latest')},
           'tag 3.0.1: 3.0.0/ and latest/ are untouched')
    expect(versions()['stable'] == '3.0.1'
           and [v['name'] for v in versions()['versions']] == ['latest', '3.0.1', '3.0.0'],
           'tag 3.0.1: stable is 3.0.1; 3.0.0 stays in the list as an old release (it gets the note)')
    expect(digest(os.path.join(site, 'stable')) == digest(os.path.join(site, '3.0.1')), 'tag 3.0.1: stable/ moved')
    expect(os.path.isfile(os.path.join(site, 'stable', 'en', 'new_page.html'))
           and not os.path.isfile(os.path.join(site, '3.0.0', 'en', 'new_page.html')),
           'a page which 3.0.0 does not have: the switch falls back to its first page (counted by check)')

    # 5. backfill of the old release
    run('update', '--site', site, '--html', old, '--version', '3.0.0', *with_pdf)
    print(run('check', site).strip())
    expect(versions()['stable'] == '3.0.1' and digest(os.path.join(site, 'stable')) == digest(os.path.join(site, '3.0.1')),
           'backfill of 3.0.0: stable stays 3.0.1')

    # the checker itself finds a broken link
    os.remove(os.path.join(site, 'latest', 'ja', 'overview.html'))
    expect('does not lead to a file' in run('check', site, ok=False), 'check reports a link to a missing page')
    print('PASS: publish_site')


if __name__ == '__main__':
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]))
