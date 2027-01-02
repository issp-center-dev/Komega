#!/usr/bin/env python3
"""CITATION.cff against configure.ac and NEWS.md ("make -C doc check").

The version of CITATION.cff must be the newest release listed in NEWS.md
("## X.Y.Z (YYYY-MM-DD)"), with the date of that heading, and it must not be
newer than the version of configure.ac.  A DOI of the software itself must
not be in the file with a version it was not issued for: the file has no
"doi:" and no "identifiers:" at its top level unless the line carries the
comment "# concept DOI".
"""
import os
import re
import sys

top = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')


def read(name):
    with open(os.path.join(top, name), encoding='utf-8') as f:
        return f.read()


def number(v):
    return tuple(int(x) for x in v.split('.'))


errors = []
cff = read('CITATION.cff')


def top_level(key):
    m = re.search(r'^%s:[ \t]*(.*)$' % re.escape(key), cff, re.M)
    if not m:
        errors.append('CITATION.cff: no top-level "%s"' % key)
        return ''
    return m.group(1).split(' #')[0].strip().strip('"\'')


version = top_level('version')
date = top_level('date-released')

m = re.search(r'^AC_INIT\(\[komega\],\s*\[([0-9.]+)\]', read('configure.ac'), re.M)
if not m:
    errors.append('configure.ac: version not found')
conf = m.group(1) if m else ''

releases = re.findall(r'^## ([0-9]+\.[0-9]+\.[0-9]+) \((\d{4}-\d{2}-\d{2})\)',
                      read('NEWS.md'), re.M)
if not releases:
    errors.append('NEWS.md: no heading "## X.Y.Z (YYYY-MM-DD)"')
elif version:
    news_version, news_date = releases[0]
    if version != news_version:
        errors.append('CITATION.cff has version %s, the newest release in '
                      'NEWS.md is %s' % (version, news_version))
    elif date != news_date:
        errors.append('CITATION.cff has date-released %s, NEWS.md gives %s '
                      'for %s' % (date, news_date, version))
if version and conf and number(version) > number(conf):
    errors.append('CITATION.cff has version %s, configure.ac %s'
                  % (version, conf))

for line in cff.splitlines():
    if re.match(r'(doi|identifiers):', line) and '# concept DOI' not in line:
        errors.append('CITATION.cff: top-level "%s" (only the concept DOI may '
                      'be written there, marked "# concept DOI")'
                      % line.split(':')[0])

if os.path.exists(os.path.join(top, '.zenodo.json')):
    errors.append('.zenodo.json exists: Zenodo would use it instead of '
                  'CITATION.cff')

for e in errors:
    print('check_citation: ' + e, file=sys.stderr)
if errors:
    sys.exit(1)
print('check_citation: CITATION.cff %s (%s) agrees with NEWS.md; '
      'configure.ac has %s' % (version, date, conf))
