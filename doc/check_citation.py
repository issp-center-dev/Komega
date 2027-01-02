#!/usr/bin/env python3
"""CITATION.cff against configure.ac and NEWS.md ("make -C doc check").

- "version" (X.Y.Z) and "date-released" (YYYY-MM-DD) of CITATION.cff must be
  those of the newest release listed in NEWS.md ("## X.Y.Z (YYYY-MM-DD)"),
  and the version must not be newer than the one of configure.ac.
- A DOI of one version of the software must not be in the file (it would be
  carried into the next version): no top-level "doi", and "identifiers" only
  on a line marked "# concept DOI".  DOIs inside "references" are not
  looked at.
- There must be no .zenodo.json: Zenodo would use it instead of CITATION.cff.

Only the top-level keys are read, with the little YAML that is needed for
them (plain or quoted keys and scalars, comments, lists with or without
indentation).  A line at the top level
that is written in another way (escapes in a quoted key, "? key", flow
mappings, ...) is refused, so that a key can not pass unseen;
test_check_citation.py holds the cases.
"""
import datetime
import os
import re
import sys

KEY = re.compile(r'''^(?:"([^"]*)"|'([^']*)'|([A-Za-z0-9_-]+))[ \t]*:(?:[ \t]+(.*))?$''')
VERSION = re.compile(r'[0-9]+\.[0-9]+\.[0-9]+$')
DATE = re.compile(r'[0-9]{4}-[0-9]{2}-[0-9]{2}$')
MARK = '# concept DOI'


def top_level(cff):
    """([(key, value, comment)] of the lines that start a top-level key,
    [lines at the top level that are not understood])."""
    out = []
    unknown = []
    for line in cff.splitlines():
        line = line.rstrip()
        if not line or line[0] in ' \t#' or line in ('---', '...'):
            continue
        if out and (line == '-' or line.startswith('- ')):
            continue     # item of a list written without indentation
        m = KEY.match(line)
        if not m or '\\' in (m.group(1) or ''):
            unknown.append(line)
            continue
        key = m.group(1) or m.group(2) or m.group(3)
        rest = (m.group(4) or '').strip()
        comment = ''
        if rest[:1] in ('"', "'"):
            end = rest.find(rest[0], 1)
            if end < 0:
                value, tail = None, ''
            else:
                value, tail = rest[1:end], rest[end + 1:].strip()
            if tail[:1] == '#':
                comment = tail
            elif tail:
                value = None
        elif rest[:1] == '#':
            value, comment = '', rest
        else:
            parts = re.split(r'[ \t]+(?=#)', rest, maxsplit=1)
            value = parts[0].strip()
            comment = parts[1] if len(parts) > 1 else ''
        out.append((key, value, comment))
    return out, unknown


def number(v):
    return tuple(int(x) for x in v.split('.'))


def check(cff, configure_ac, news, zenodo_json=False):
    """Return (errors, version, date, version of configure.ac)."""
    errors = []
    keys, unknown = top_level(cff)
    for line in unknown:
        errors.append('CITATION.cff: top-level line not understood by this '
                      'check (write it as "key: value"): %s' % line)

    def scalar(name, pattern, what):
        found = [v for k, v, _ in keys if k == name]
        if len(found) != 1:
            errors.append('CITATION.cff: "%s" must be given once at the top '
                          'level (found %d times)' % (name, len(found)))
            return ''
        if found[0] is None or not pattern.match(found[0]):
            errors.append('CITATION.cff: "%s" is not %s' % (name, what))
            return ''
        return found[0]

    version = scalar('version', VERSION, 'a version X.Y.Z')
    date = scalar('date-released', DATE, 'a date YYYY-MM-DD')
    if date:
        try:
            datetime.date(*(int(x) for x in date.split('-')))
        except ValueError:
            errors.append('CITATION.cff: "date-released" %s is not a day of '
                          'the calendar' % date)
            date = ''

    m = re.search(r'^AC_INIT\(\[komega\],\s*\[([0-9]+\.[0-9]+\.[0-9]+)\]',
                  configure_ac, re.M)
    conf = m.group(1) if m else ''
    if not conf:
        errors.append('configure.ac: version not found')

    releases = re.findall(
        r'^## ([0-9]+\.[0-9]+\.[0-9]+) \(([0-9]{4}-[0-9]{2}-[0-9]{2})\)[ \t]*\r?$',
        news, re.M)
    if not releases:
        errors.append('NEWS.md: no heading "## X.Y.Z (YYYY-MM-DD)"')
    elif version:
        news_version, news_date = releases[0]
        if version != news_version:
            errors.append('CITATION.cff has version %s, the newest release in '
                          'NEWS.md is %s' % (version, news_version))
        elif date and date != news_date:
            errors.append('CITATION.cff has date-released %s, NEWS.md gives '
                          '%s for %s' % (date, news_date, version))
    if version and conf and number(version) > number(conf):
        errors.append('CITATION.cff has version %s, configure.ac %s'
                      % (version, conf))

    for key, _, comment in keys:
        if key == 'doi':
            errors.append('CITATION.cff: top-level "doi" (it names one '
                          'version; the concept DOI goes under "identifiers")')
        elif key == 'identifiers' and not comment.startswith(MARK):
            errors.append('CITATION.cff: "identifiers" without the mark "%s" '
                          'on its line (no DOI of one version there)' % MARK)

    if zenodo_json:
        errors.append('.zenodo.json exists: Zenodo would use it instead of '
                      'CITATION.cff')
    return errors, version, date, conf


def main():
    top = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')

    def read(name):
        with open(os.path.join(top, name), encoding='utf-8') as f:
            return f.read()

    try:
        texts = [read(n) for n in ('CITATION.cff', 'configure.ac', 'NEWS.md')]
    except (OSError, UnicodeError) as e:
        print('check_citation: %s' % e, file=sys.stderr)
        return 1
    errors, version, date, conf = check(
        *texts, zenodo_json=os.path.exists(os.path.join(top, '.zenodo.json')))
    for e in errors:
        print('check_citation: ' + e, file=sys.stderr)
    if errors:
        return 1
    print('check_citation: CITATION.cff %s (%s) agrees with NEWS.md; '
          'configure.ac has %s' % (version, date, conf))
    return 0


if __name__ == '__main__':
    sys.exit(main())
