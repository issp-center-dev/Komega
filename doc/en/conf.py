# Configuration of the "en" manual of Komega.
# The settings shared by the two languages are in ../conf_common.py.
import os
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from conf_common import *          # noqa: E402,F401,F403
from conf_common import language_settings, latex_elements, version_label   # noqa: E402

language = 'en'
html_title = 'Kω ' + version_label(language) + ' manual'
html_context = language_settings(language)
numfig_format = {'figure': 'Fig. %s', 'table': 'Table %s', 'code-block': 'Listing %s'}

latex_documents = [
    ('pdf', 'komega.tex', r'$K\omega$ manual', '', 'manual'),
]

# pdflatex: the letter omega of "Kω" in running text (the release notes)
latex_elements = dict(latex_elements, classoptions=',openany')
latex_elements['preamble'] += r'''
\DeclareUnicodeCharacter{03C9}{\ensuremath{\omega}}
'''
