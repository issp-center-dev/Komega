# Settings shared by the English and the Japanese manual of Komega.
# doc/en/conf.py and doc/ja/conf.py import everything from this file and then
# set what depends on the language.
import os
import re

_here = os.path.dirname(os.path.abspath(__file__))

# The version is read from configure.ac so that it is written in one place.
with open(os.path.join(_here, '..', 'configure.ac'), encoding='utf-8') as _f:
    release = re.search(r'AC_INIT\(\[komega\],\s*\[([^\]]+)\]', _f.read()).group(1)
version = '.'.join(release.split('.')[:2])

project = 'Kω'
author = 'Kω developers'
copyright = '2016- The University of Tokyo'

extensions = [
    'sphinx.ext.mathjax',
    'sphinx_copybutton',
    'sphinx_design',
    'myst_parser',          # only for the release notes (NEWS.md)
]
needs_sphinx = '7.0'

master_doc = 'index'
source_suffix = {'.rst': 'restructuredtext'}
exclude_patterns = ['_build']
templates_path = ['../_templates']
pygments_style = 'default'
pygments_dark_style = 'github-dark'
numfig = True
# NEWS.md is included below the title of the release-notes page, without its
# own first-level heading
suppress_warnings = ['myst.header']

# "$ " is a shell prompt in the examples: it is not copied, and neither is the
# output shown below a command.
copybutton_prompt_text = r'\$ '
copybutton_prompt_is_regexp = True
copybutton_only_copy_prompt_lines = True
# ... but the lines which continue a command ("\" at the end) are
copybutton_line_continuation_character = '\\'

# -- HTML ---------------------------------------------------------------------
html_theme = 'furo'
html_static_path = ['../_static']
html_css_files = ['komega.css']
html_logo = '../figs/komega.svg'
html_favicon = '../figs/komega.svg'
html_show_sphinx = False
html_copy_source = False
html_sidebars = {
    '**': [
        'sidebar/brand.html',
        'sidebar/language.html',     # doc/_templates/sidebar/language.html
        'sidebar/version.html',      # only in builds for publication
        'sidebar/search.html',
        'sidebar/scroll-start.html',
        'sidebar/navigation.html',
        'sidebar/scroll-end.html',
    ]
}
html_theme_options = {
    'sidebar_hide_name': False,
    'navigation_with_keys': True,
    'light_css_variables': {
        'color-brand-primary': '#1b6b1f',
        'color-brand-content': '#17641b',
        'color-brand-visited': '#5b4a8a',
    },
    'dark_css_variables': {
        'color-brand-primary': '#9bd45a',
        'color-brand-content': '#a6dc68',
        'color-brand-visited': '#c3b5ea',
    },
    'footer_icons': [],
}

# -- LaTeX (PDF) --------------------------------------------------------------
latex_logo = '../figs/komega.png'
latex_show_urls = 'footnote'
latex_elements = {
    'papersize': 'a4paper',
    'pointsize': '10pt',
    'extraclassoptions': 'oneside',
    'fncychap': '',
    # Latin Modern is part of every TeX distribution (the default of Sphinx,
    # TeX Gyre, is a separate package)
    'fontpkg': r'\usepackage{lmodern}',
    # one level of sections in the table of contents; the logo of the title
    # page at a fixed width; long lines of the code blocks are wrapped
    'preamble': r'''
\setcounter{tocdepth}{1}
\AtBeginDocument{\renewcommand{\sphinxlogo}{\sphinxincludegraphics[width=4.5cm]{komega.png}\par}}
\sphinxsetup{verbatimforcewraps=true}
''',
}


# Builds for publication (doc/publish_site.py) set KOMEGA_DOC_VERSION to the
# directory of the version on the site: "latest" for the development version,
# the version number for a release.  It adds the version switch to the sidebar.
doc_version = os.environ.get('KOMEGA_DOC_VERSION', '')


def version_label(lang):
    """The version in the title: "3.0.0", or "3.0.0 (development)" for latest."""
    if doc_version == 'latest':
        return release + {'en': ' (development)', 'ja': ' (開発版)'}[lang]
    return release


def language_settings(lang):
    """html_context of one language: the links to the other language and to
    the other versions."""
    other = {'en': ('ja', '日本語'), 'ja': ('en', 'English')}[lang]
    return {
        'other_language': other[0],
        'other_language_label': other[1],
        'language_nav_label': {'en': 'Language', 'ja': '言語'}[lang],
        'doc_version': doc_version,
        'version_nav_label': {'en': 'Version', 'ja': 'バージョン'}[lang],
        'version_index_label': {'en': 'All versions', 'ja': 'すべてのバージョン'}[lang],
    }


def _choose_first_page(app):
    """index.rst is the entry page of the HTML manual (cards, tabs, sections of
    its own); the PDF starts from pdf.rst, which is only the list of the chapters."""
    if app.builder.format == 'latex':
        app.config.root_doc = app.config.master_doc = 'pdf'
        app.config.exclude_patterns.append('index.rst')
    else:
        app.config.exclude_patterns.append('pdf.rst')


def setup(app):
    app.connect('builder-inited', _choose_first_page)
    return {'parallel_read_safe': True}
