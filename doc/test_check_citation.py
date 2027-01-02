#!/usr/bin/env python3
"""Cases for check_citation.py ("make -C doc check")."""
import sys
import unittest

from check_citation import check

CFF = '''cff-version: 1.2.0
title: "Kω"
version: 3.0.0
date-released: "2026-12-28"
references:
  - type: article
    doi: "10.1016/j.cpc.2020.107536"
'''
CONF = 'AC_INIT([komega], [3.0.0], [someone@example.org])\n'
NEWS = '''# Changes

## Unreleased

- something

## 3.0.0 (2026-12-28)

## 2.0.0 (2017-01-01)
'''


def errors(cff=CFF, conf=CONF, news=NEWS, zenodo=False):
    return check(cff, conf, news, zenodo)[0]


class Accepted(unittest.TestCase):

    def test_base(self):
        self.assertEqual(check(CFF, CONF, NEWS),
                         ([], '3.0.0', '2026-12-28', '3.0.0'))

    def test_configure_ahead(self):
        self.assertEqual(errors(conf=CONF.replace('3.0.0', '3.1.0')), [])

    def test_crlf(self):
        self.assertEqual(errors(cff=CFF.replace('\n', '\r\n'),
                                news=NEWS.replace('\n', '\r\n')), [])

    def test_comments_and_quotes(self):
        for line in ('version: 3.0.0 # newest', 'version: 3.0.0\t# newest',
                     'version: "3.0.0"', "version: '3.0.0'  # newest",
                     '"version": 3.0.0', 'version : 3.0.0'):
            with self.subTest(line=line):
                self.assertEqual(errors(cff=CFF.replace('version: 3.0.0', line)), [])

    def test_concept_doi(self):
        cff = CFF + ('identifiers:  # concept DOI\n  - type: doi\n'
                     '    value: 10.5281/zenodo.1\n')
        self.assertEqual(errors(cff=cff), [])

    def test_nested_doi_is_not_top_level(self):
        self.assertEqual(errors(), [])

    def test_list_without_indentation(self):
        cff = CFF.replace('  - type: article\n    doi:', '- type: article\n  doi:')
        self.assertNotEqual(cff, CFF)
        self.assertEqual(errors(cff=cff), [])

    def test_document_markers_and_leap_day(self):
        cff = '---\n' + CFF.replace('2026-12-28', '2028-02-29') + '...\n'
        self.assertEqual(errors(cff=cff, news=NEWS.replace('2026-12-28', '2028-02-29')), [])


class Refused(unittest.TestCase):

    def one(self, expected, **kw):
        e = errors(**kw)
        self.assertEqual(len(e), 1, e)
        self.assertIn(expected, e[0])

    def test_version(self):
        for new in ('version: ""', 'version:', 'version: 3.0', 'version: v3.0.0',
                    'version: "3.0.0', 'version: "3.0.0" x', 'other: 1'):
            with self.subTest(new=new):
                self.one('"version"', cff=CFF.replace('version: 3.0.0', new))

    def test_version_twice(self):
        self.one('found 2 times', cff=CFF + 'version: 3.0.0\n')

    def test_date(self):
        for new in ('date-released: 2026-12-8', 'date-released: ""', 'x: 1'):
            with self.subTest(new=new):
                self.one('"date-released"',
                         cff=CFF.replace('date-released: "2026-12-28"', new))

    def test_other_version(self):
        self.one('newest release in NEWS.md is 3.0.0',
                 cff=CFF.replace('version: 3.0.0', 'version: 2.0.0'))

    def test_other_date(self):
        self.one('NEWS.md gives 2026-12-28',
                 cff=CFF.replace('2026-12-28', '2026-12-29'))

    def test_newer_than_configure(self):
        e = errors(cff=CFF.replace('version: 3.0.0', 'version: 3.0.1'),
                   news=NEWS.replace('## 3.0.0 (', '## 3.0.1 ('))
        self.assertEqual(len(e), 1, e)
        self.assertIn('configure.ac 3.0.0', e[0])

    def test_doi(self):
        for line in ('doi: 10.5281/zenodo.2', '"doi": "10.5281/zenodo.2"',
                     "'doi' : 10.5281/zenodo.2",
                     'doi: 10.5281/zenodo.1  # concept DOI'):
            with self.subTest(line=line):
                self.one('top-level "doi"', cff=CFF + line + '\n')

    def test_key_written_in_another_way(self):
        for text in ('"d\\u006fi": "10.5281/zenodo.2"', '? doi\n: "10.5281/zenodo.2"',
                     '{doi: 10.5281/zenodo.2}', '? identifiers\n: []',
                     '"identifiers" # concept DOI\n  : []'):
            with self.subTest(text=text):
                e = errors(cff=CFF + text + '\n')
                self.assertTrue(e)
                self.assertTrue(all('not understood' in x for x in e), e)

    def test_calendar(self):
        for d in ('2026-99-99', '2026-13-01', '2026-02-30', '2027-02-29'):
            with self.subTest(d=d):
                self.one('calendar', cff=CFF.replace('2026-12-28', d),
                         news=NEWS.replace('2026-12-28', d))

    def test_doi_after_list_without_indentation(self):
        cff = CFF.replace('  - type: article\n    doi:', '- type: article\n  doi:')
        self.one('top-level "doi"', cff=cff + 'doi: 10.5281/zenodo.2\n')
        self.one('not understood', cff='- a\n' + CFF)

    def test_identifiers(self):
        for line in ('identifiers:', '"identifiers":', 'identifiers: # DOI'):
            with self.subTest(line=line):
                self.one('"identifiers"', cff=CFF + line
                         + '\n  - type: doi\n    value: 10.5281/zenodo.2\n')

    def test_no_release_in_news(self):
        self.one('NEWS.md', news='# Changes\n\n## Unreleased\n')

    def test_configure(self):
        self.one('configure.ac', conf='AC_INIT([komega])\n')

    def test_zenodo_json(self):
        self.one('.zenodo.json', zenodo=True)


if __name__ == '__main__':
    unittest.main(argv=sys.argv[:1])
