#!/usr/bin/env python3
"""Write redirect stubs at the addresses of the manuals before 3.0.0.

Until 2.0.0 there were four manuals, published as
  library/{en,ja}/_build/html/komega_<page>_{en,ja}.html
  software/{en,ja}/_build/html/shiftk_<page>_{en,ja}.html
Since 3.0.0 there is one manual per language, {en,ja}/<page>.html.
This script writes one small HTML file per old page which sends the reader to
the new page, so that old links and bookmarks keep working.  Anchors inside
the old pages (#...) cannot be kept: the reader lands at the top of the new page.

Usage: python3 make_redirects.py SITE_ROOT
       (SITE_ROOT contains en/ and ja/, e.g. _build/html)
"""
import os
import sys

LIBRARY = {
    'index': 'index', 'genindex': 'genindex', 'search': 'search',
    'komega_overview': 'overview', 'komega_algorithm': 'algorithm',
    'komega_workflow': 'reference/workflow', 'komega_install': 'install',
    'komega_usage': 'reference/solvers', 'komega_tutorial': 'tutorial/index',
    'komega_copyright': 'license', 'komega_contact': 'contact',
    'komega_ref': 'references',
}
SOFTWARE = {
    'index': 'app/index', 'genindex': 'genindex', 'search': 'search',
    'shiftk_overview': 'app/index', 'shiftk_copy': 'app/license',
    'shiftk_env': 'app/prerequisite', 'shiftk_flow': 'app/flow',
    'shiftk_lib': 'app/library', 'shiftk_format': 'app/format',
    'shiftk_contact': 'contact',
}
STUB = """<!DOCTYPE html>
<html lang="{lang}">
<head>
<meta charset="utf-8">
<title>{text}</title>
<link rel="canonical" href="{target}">
<meta http-equiv="refresh" content="0; url={target}">
</head>
<body>
<p><a href="{target}">{text}</a></p>
</body>
</html>
"""
TEXT = {'en': 'This page has moved.', 'ja': 'このページは移動しました.'}


def main(root):
    count = 0
    for manual, table in (('library', LIBRARY), ('software', SOFTWARE)):
        for lang in ('en', 'ja'):
            old_dir = os.path.join(root, manual, lang, '_build', 'html')
            os.makedirs(old_dir, exist_ok=True)
            for old, new in table.items():
                if not os.path.isfile(os.path.join(root, lang, new + '.html')):
                    sys.exit('make_redirects: %s/%s.html does not exist' % (lang, new))
                name = old if old in ('index', 'genindex', 'search') else '%s_%s' % (old, lang)
                target = '../../../../%s/%s.html' % (lang, new)
                with open(os.path.join(old_dir, name + '.html'), 'w', encoding='utf-8') as f:
                    f.write(STUB.format(lang=lang, target=target, text=TEXT[lang]))
                count += 1
    print('make_redirects: %d stubs written under %s' % (count, root))


if __name__ == '__main__':
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
