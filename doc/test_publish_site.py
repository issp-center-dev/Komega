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
Then:
  - versions.js itself is run by test_versions_js.js (node) on the site of
    step 2 and of step 5.  Without node this part is skipped, unless
    KOMEGA_REQUIRE_NODE=1 (set in CI), which makes its absence a failure;
  - names which are not versions and symbolic links are refused, and files
    outside the site are neither changed nor copied;
  - two updates give the same site in either order, and publish_push.sh
    assembles again when another run has pushed first (needs git).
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


def versions_js(site, *options):
    node = shutil.which('node')
    if not node:
        if os.environ.get('KOMEGA_REQUIRE_NODE'):
            sys.exit('FAIL: node is required to test versions.js (KOMEGA_REQUIRE_NODE is set)')
        print('SKIP: versions.js is not executed (no node)')
        return
    p = subprocess.run([node, os.path.join(HERE, 'test_versions_js.js'), site] + list(options),
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    print(p.stdout.strip())
    if p.returncode:
        sys.exit('FAIL: test_versions_js.js')


def legacy(site):
    for rel in LEGACY:
        os.makedirs(os.path.dirname(os.path.join(site, rel)), exist_ok=True)
        with open(os.path.join(site, rel), 'w') as f:
            f.write('2020\n')


def contains(path, text):
    """some file below path contains text"""
    for d, _, files in os.walk(path):
        for f in files:
            with open(os.path.join(d, f), 'rb') as fh:
                if text in fh.read():
                    return True
    return False


def guards(built, work, with_pdf):
    """Names which are not versions, and symbolic links: refused, and nothing
    outside the site is changed or copied into it."""
    secret = b'SENTINEL-OUTSIDE-THE-SITE'
    outside = os.path.join(work, 'outside')
    for lang in ('en', 'ja'):
        os.makedirs(os.path.join(outside, lang))
        with open(os.path.join(outside, lang, 'index.html'), 'wb') as f:
            f.write(b'<nav data-komega-versions></nav>' + secret)
    with open(os.path.join(outside, 'sentinel.txt'), 'wb') as f:
        f.write(secret)
    kept = digest(outside)

    def fresh(name):
        site = os.path.join(work, name)
        run('update', '--site', site, '--html', built, '--version', 'latest')
        run('update', '--site', site, '--html', built, '--version', '3.0.0', *with_pdf)
        return site

    def refused(site, what, *args, html=built):
        before = digest(site)
        out = run('update', '--site', site, '--html', html, *(args or ('--version', 'latest')), ok=False)
        expect(digest(site) == before and digest(outside) == kept and 'refused' in out and 'Traceback' not in out,
               'refused, site and outside unchanged: ' + what)

    site = fresh('guard_names')
    for bad in ('', '.', '..', 'stable', 'Latest', '3.0', '3.0.0.1', 'v3.0.0', '03.0.0', '3.0.0/', '3.0.0/..',
                '../outside', '3.0.0\n', '3.1.0rc1', '3.1.0-rc1', '３.０.０'):
        refused(site, 'version %r' % bad, '--version', bad, *with_pdf)

    link = os.path.join(work, 'guard_site_link')
    os.symlink(outside, link)
    before = digest(outside)
    run('update', '--site', link, '--html', built, '--version', 'latest', ok=False)
    run('update', '--site', link + os.sep, '--html', built, '--version', 'latest', ok=False)
    expect(digest(outside) == before == kept, 'refused: the site is a symbolic link; its target is unchanged')

    for name in ('3.0.0', 'latest', 'stable', 'library', 'software', 'versions.json', 'index.html', '3.0.1', 'other'):
        site = fresh('guard_root_' + name.replace('.', '_'))
        path = os.path.join(site, name)
        if os.path.isdir(path):
            shutil.rmtree(path)
        elif os.path.exists(path):
            os.remove(path)
        os.symlink(os.path.join(outside, 'sentinel.txt') if '.' in name and not name[0].isdigit() else outside, path)
        refused(site, '%s at the root is a symbolic link to the outside' % name,
                '--version', '3.0.1' if name in ('3.0.0', 'latest') else 'latest', *with_pdf)

    site = fresh('guard_nested_file')
    os.symlink(os.path.join(outside, 'sentinel.txt'), os.path.join(site, '3.0.0', 'en', 'leak.html'))
    refused(site, 'a file of a kept version is a symbolic link (stable/ would get a copy of its target)')
    site = fresh('guard_nested_dir')
    os.symlink(outside, os.path.join(site, '3.0.0', 'ja', 'leak'))
    refused(site, 'a directory of a kept version is a symbolic link')

    site = fresh('guard_html')
    for kind in ('file', 'dir', 'lang'):
        html = os.path.join(work, 'html_link_' + kind)
        shutil.copytree(built, html)
        if kind == 'file':
            os.symlink(os.path.join(outside, 'sentinel.txt'), os.path.join(html, 'en', 'leak.html'))
        elif kind == 'dir':
            os.symlink(outside, os.path.join(html, 'ja', 'leak'))
        else:
            shutil.rmtree(os.path.join(html, 'en'))
            os.symlink(os.path.join(outside, 'en'), os.path.join(html, 'en'))
        refused(site, 'the HTML contains a symbolic link (%s)' % kind, html=html)
    pdf = os.path.join(work, 'link.pdf')
    os.symlink(os.path.join(outside, 'sentinel.txt'), pdf)
    refused(site, 'a PDF is a symbolic link', '--version', '3.0.1', '--pdf-en', pdf, '--pdf-ja', pdf)

    # versions.json of the site is not trusted: the directories are
    site = fresh('guard_json')
    with open(os.path.join(site, 'versions.json'), 'w') as f:
        json.dump({'stable': '../outside', 'versions': [
            {'name': '../outside', 'path': '../outside', 'kind': 'release', 'pdf': True},
            {'name': '9.9.9', 'path': '../outside', 'kind': 'release', 'pdf': True},
            {'name': 'x', 'path': '3.0.0', 'kind': 'release'}, 'junk']}, f)
    expect('is not a version' in run('check', site, ok=False), 'check refuses a versions.json with other names')
    run('update', '--site', site, '--html', built, '--version', 'latest')
    run('check', site)
    with open(os.path.join(site, 'versions.json')) as f:
        data = json.load(f)
    expect(data['stable'] == '3.0.0' and [v['name'] for v in data['versions']] == ['latest', '3.0.0']
           and digest(outside) == kept and not contains(site, secret),
           'a versions.json with paths to the outside is ignored: the list comes from the directories')
    os.symlink(os.path.join(outside, 'sentinel.txt'), os.path.join(site, 'latest', 'en', 'leak.html'))
    expect('is a symbolic link' in run('check', site, ok=False), 'check reports a symbolic link in the site')

    # order of the releases: by number, not by text
    site = os.path.join(work, 'order')
    for v in ('3.0.9', '3.0.10', '3.0.2', '2.9.99'):
        run('update', '--site', site, '--html', built, '--version', v, *with_pdf)
    run('check', site)
    with open(os.path.join(site, 'versions.json')) as f:
        data = json.load(f)
    expect(data['stable'] == '3.0.10' and [v['name'] for v in data['versions']] == ['3.0.10', '3.0.9', '3.0.2', '2.9.99']
           and digest(os.path.join(site, 'stable')) == digest(os.path.join(site, '3.0.10')),
           '3.0.9 < 3.0.10: stable is 3.0.10, and the later backfills of 3.0.2 and 2.9.99 do not move it')


def interleave(built, old, work, with_pdf):
    """Runs which do not know of each other: the result does not depend on
    their order, and a run which loses the race for the push assembles again."""
    steps = {'latest': ('--html', built, '--version', 'latest'),
             '3.0.0': ('--html', old, '--version', '3.0.0') + tuple(with_pdf),
             '3.0.1': ('--html', built, '--version', '3.0.1') + tuple(with_pdf)}
    results = {}
    for order in (('latest', '3.0.0', '3.0.1'), ('3.0.1', 'latest', '3.0.0'), ('3.0.0', '3.0.1', 'latest'),
                  ('3.0.1', '3.0.0', 'latest')):
        site = os.path.join(work, 'order_' + '_'.join(order).replace('.', ''))
        legacy(site)
        for v in order:
            run('update', '--site', site, *steps[v])
        run('check', site)
        results[order] = digest(site)
    expect(len(set(results.values())) == 1, 'latest, 3.0.0 and 3.0.1 published in four different orders: the same site')
    sequential = os.path.join(work, 'order_latest_300_301')

    git = shutil.which('git')
    if not git:
        print('SKIP: publish_push.sh is not tested (no git)')
        return

    def g(*args, cwd=None):
        return subprocess.run([git, '-c', 'user.name=test', '-c', 'user.email=test@example.invalid',
                               '-c', 'init.defaultBranch=gh-pages', '-c', 'commit.gpgsign=false'] + list(args),
                              cwd=cwd, check=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              universal_newlines=True).stdout

    remote = os.path.join(work, 'remote.git')
    g('init', '-q', '--bare', remote)
    seed = os.path.join(work, 'seed')
    legacy(seed)
    shutil.rmtree(os.path.join(seed, '.git'))
    g('init', '-q', seed)
    g('add', '-A', cwd=seed)
    g('commit', '-q', '-m', 'the site of 2020', cwd=seed)
    g('push', '-q', remote, 'HEAD:gh-pages', cwd=seed)
    a, b = os.path.join(work, 'run_a'), os.path.join(work, 'run_b')
    for clone in (a, b):
        g('clone', '-q', '--branch', 'gh-pages', remote, clone)   # both start from the same state

    def push(clone, message, *args):
        p = subprocess.run(['sh', os.path.join(HERE, 'publish_push.sh'), clone, message] + list(args),
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True,
                           env=dict(os.environ, KOMEGA_PUBLISH_WAIT='0'))
        if p.returncode:
            sys.exit('FAIL: publish_push.sh %s\n%s' % (message, p.stdout))
        return p.stdout

    # run A (latest) is about to push when run B (3.0.0) pushes: a pre-push
    # hook of A's clone lets B run at exactly that moment, once
    hook = os.path.join(a, '.git', 'hooks', 'pre-push')
    marker = os.path.join(work, 'b_has_run')
    with open(hook, 'w') as f:
        f.write('#!/bin/sh\n[ -e "%s" ] && exit 0\n: > "%s"\n'
                'unset GIT_DIR GIT_WORK_TREE GIT_INDEX_FILE GIT_PREFIX\n'
                'KOMEGA_PUBLISH_WAIT=0 sh "%s" "%s" "Manual 3.0.0" %s >"%s" 2>&1 || exit 1\nexit 0\n'
                % (marker, marker, os.path.join(HERE, 'publish_push.sh'), b,
                   ' '.join('"%s"' % x for x in steps['3.0.0']), os.path.join(work, 'run_b.log')))
    os.chmod(hook, 0o755)
    out = push(a, 'Manual latest', *steps['latest'])
    expect(os.path.exists(marker) and 'assembling again' in out,
           'publish_push.sh: the push of latest is rejected because 3.0.0 was pushed meanwhile; it assembles again')
    out = push(b, 'Manual 3.0.1', *steps['3.0.1'])          # b is behind by one commit: fetched first
    final = os.path.join(work, 'final')
    g('clone', '-q', '--branch', 'gh-pages', remote, final)
    log = g('log', '--format=%s', cwd=final).split('\n')
    shutil.rmtree(os.path.join(final, '.git'))
    shutil.copytree(sequential, os.path.join(work, 'sequential'))
    shutil.rmtree(os.path.join(work, 'sequential', '.git'))
    expect(digest(final) == digest(os.path.join(work, 'sequential')),
           'publish_push.sh: the branch after the race equals the site of the sequential runs')
    expect(log[:4] == ['Manual 3.0.1', 'Manual latest', 'Manual 3.0.0', 'the site of 2020'],
           'publish_push.sh: one commit per run on top of the other, no force push, the history is kept')
    out = push(a, 'Manual latest', *steps['latest'])
    expect('nothing to commit' in out and g('log', '--format=%s', '-1', 'gh-pages', cwd=remote).strip() == 'Manual 3.0.1',
           'publish_push.sh: a run which changes nothing adds no commit')
    g('config', 'receive.denyNonFastForwards', 'true', cwd=remote)
    with open(os.path.join(remote, 'hooks', 'pre-receive'), 'w') as f:
        f.write('#!/bin/sh\nexit 1\n')
    os.chmod(os.path.join(remote, 'hooks', 'pre-receive'), 0o755)
    p = subprocess.run(['sh', os.path.join(HERE, 'publish_push.sh'), a, 'Manual 3.0.2', '--html', built,
                        '--version', '3.0.2'] + list(with_pdf), stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                       universal_newlines=True, env=dict(os.environ, KOMEGA_PUBLISH_WAIT='0', KOMEGA_PUBLISH_TRIES='3'))
    expect(p.returncode != 0 and p.stdout.count('assembling again') == 2 and 'giving up' in p.stdout,
           'publish_push.sh: a push which is always rejected fails after the given number of attempts')


def expect(cond, what):
    if not cond:
        sys.exit('FAIL: ' + what)
    print('ok: ' + what)


def main(built, work):
    if os.path.exists(work):
        shutil.rmtree(work)
    site = os.path.join(work, 'site')
    legacy(site)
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
        with open(os.path.join(built, lang, 'contact.html'), encoding='utf-8') as f:
            page = f.read()
        if 'data-page="contact"' not in page:
            sys.exit('FAIL: contact.html has no data-page="contact"')
        with open(os.path.join(built, lang, 'new_page.html'), 'w', encoding='utf-8') as f:
            f.write(page.replace('data-page="contact"', 'data-page="new_page"'))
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
    with open(os.path.join(site, 'index.html'), encoding='utf-8') as f:
        page = f.read()
    expect('href="latest/en/index.html"' in page and 'stable' not in page,
           'first run: the first page of the site leads to latest/ and has no link to stable/')
    expect(not os.path.exists(os.path.join(site, 'stable')), 'first run: there is no stable/ before a release')
    versions_js(site)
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

    with open(os.path.join(site, 'library', 'en', '_build', 'html', 'index.html')) as f:
        expect('stable/en/index.html' in f.read(), 'tag 3.0.0: the first page at the old address leads to stable/')
    versions_js(site)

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

    versions_js(site, '--full')
    guards(built, work, with_pdf)
    interleave(built, old, work, with_pdf)

    # the checker itself finds a broken link
    os.remove(os.path.join(site, 'latest', 'ja', 'overview.html'))
    expect('does not lead to a file' in run('check', site, ok=False), 'check reports a link to a missing page')
    print('PASS: publish_site')


if __name__ == '__main__':
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]))
