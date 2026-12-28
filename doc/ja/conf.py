# Configuration of the "ja" manual of Komega.
# The settings shared by the two languages are in ../conf_common.py.
import os
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from conf_common import *          # noqa: E402,F401,F403
from conf_common import language_settings, latex_elements, version_label   # noqa: E402

language = 'ja'
html_title = 'Kω ' + version_label(language) + ' マニュアル'
html_context = language_settings(language)
numfig_format = {'figure': '図 %s', 'table': '表 %s', 'code-block': 'リスト %s'}

latex_documents = [
    ('pdf', 'komega.tex', r'$K\omega$ マニュアル', '', 'manual'),
]

# uplatex + dvipdfmx (the default engine of Sphinx for Japanese)
latex_elements = dict(latex_elements, classoptions=',dvipdfmx,openany')
