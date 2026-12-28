#!/usr/bin/env python3
"""Check that the English and the Japanese manual have the same structure.

Compared, page by page: the set of pages, the labels (``.. _name:``), the
entries of the toctrees and the files pulled in by literalinclude / include
(with their options, e.g. start-after / end-before / lines) and figure
(flow_en.png and flow_ja.png count as the same figure).  The link to
the other language in the sidebar relies on the pages having the same names.

Usage: python3 check_parity.py        (exit status 1 if something differs)
"""
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def pages(lang):
    root = os.path.join(HERE, lang)
    found = {}
    for d, _, files in os.walk(root):
        for f in files:
            if f.endswith('.rst'):
                path = os.path.join(d, f)
                found[os.path.relpath(path, root)] = open(path, encoding='utf-8').read()
    return found


def items(text):
    labels = sorted(re.findall(r'^\.\. _([^:\n]+):[ \t\r]*$', text, re.M))
    # included files with the options which select a part of them
    # (literalinclude: start-after, end-before, lines, language, ...)
    files = []
    lines = text.split('\n')
    for i, line in enumerate(lines):
        m = re.match(r'^(\s*)\.\. (literalinclude|include|figure|image)::\s*(\S+)', line)
        if not m:
            continue
        entry = re.sub(r'_(en|ja)\.', '_LANG.', m.group(3))
        if m.group(2) in ('literalinclude', 'include'):
            options = []
            for opt in lines[i + 1:]:
                o = re.match(r'^\s+:([a-z-]+):\s*(.*?)\s*$', opt)
                if not o:
                    break
                options.append('%s=%s' % (o.group(1), o.group(2)))
            entry += ' [' + ', '.join(sorted(options)) + ']'
        files.append(entry)
    files.sort()
    toc = []
    for block in re.findall(r'^\.\. toctree::\s*\n((?:[ \t]+\S.*\n|[ \t]*\n)*)', text, re.M):
        toc += [e.strip() for e in block.splitlines()
                if e.strip() and not e.strip().startswith(':')]
    return {'labels': labels, 'included files': files, 'toctree entries': toc}


def main():
    en, ja = pages('en'), pages('ja')
    errors = []
    for p in sorted(set(en) - set(ja)):
        errors.append('page only in en: ' + p)
    for p in sorted(set(ja) - set(en)):
        errors.append('page only in ja: ' + p)
    for p in sorted(set(en) & set(ja)):
        a, b = items(en[p]), items(ja[p])
        for key in a:
            if a[key] != b[key]:
                only_en = [x for x in a[key] if x not in b[key]]
                only_ja = [x for x in b[key] if x not in a[key]]
                detail = 'only in en: %s; only in ja: %s' % (only_en, only_ja) \
                    if only_en or only_ja else 'same entries, different order or number'
                errors.append('%s: %s differ (%s)' % (p, key, detail))
    for e in errors:
        print('check_parity: ' + e, file=sys.stderr)
    if errors:
        return 1
    print('check_parity: %d pages, same pages, labels, toctrees and included files in en and ja'
          % len(en))
    return 0


if __name__ == '__main__':
    sys.exit(main())
