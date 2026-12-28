# The manual of Kω: how it is built and published

For maintainers. The manual itself is in `en/` and `ja/` (reStructuredText, Sphinx).

## Layout

| Path | Content |
|---|---|
| `en/`, `ja/` | The pages. The two directories have the same pages, labels and toctrees (`check_parity.py`). |
| `en/index.rst`, `en/pdf.rst` | First page of the HTML manual (cards, tabs) and first page of the PDF (list of the chapters). |
| `conf_common.py`, `en/conf.py`, `ja/conf.py` | Sphinx configuration: shared part and what depends on the language. The version is read from `../configure.ac`. |
| `_static/komega.css`, `_templates/sidebar/` | Additions to the furo theme: link to the other language, version switch. |
| `Makefile` | `html`, `pdf`, `latex`, `check`, `redirects`, `site-test`, `clean`. |
| `requirements.txt` | Python packages for the build. |
| `publish_site.py`, `site/versions.js`, `make_redirects.py`, `test_publish_site.py` | Assembly of the published site and its test. |

## Building

```sh
python3 -m pip install -r doc/requirements.txt
make docs                 # at the top level: HTML and PDF of both languages in doc/_build
make -C doc html          # HTML only, warnings are errors: doc/_build/html/{en,ja}
make -C doc check         # en and ja have the same structure
make -C doc site-test     # test of the assembly of the published site
```

The PDF needs LaTeX with `latexmk`: `pdflatex` for English, `uplatex` and `dvipdfmx` for Japanese
(Debian/Ubuntu: `latexmk texlive-latex-recommended texlive-latex-extra texlive-fonts-recommended lmodern texlive-lang-japanese`).
In an out-of-tree build `make docs` writes below the build directory.

When a page is added, add it in both languages and to the toctree of both;
the page of the other language is linked by its file name.

## Publication

`.github/workflows/docs-publish.yml` publishes to the `gh-pages` branch,
https://issp-center-dev.github.io/Komega/ :

| Event | Result on the site |
|---|---|
| push to `master` (which touches `doc/`, `example/`, `NEWS.md`, `configure.ac`) | `latest/` is replaced |
| push of a tag `vX.Y.Z` | `X.Y.Z/` is written; `stable/` becomes a copy of the newest release |
| "Run workflow" by hand, with a ref and a version | that version is built from that ref (to rebuild one, or to add one) |

The directory of a release has no `v` (`3.0.0/`): it is the version of `configure.ac`, which the
manual shows in its title, and the workflow refuses a tag whose number differs from `configure.ac`.

```
index.html  versions.json  versions.js  .nojekyll
latest/{en,ja}/...      3.0.0/{en,ja}/...      stable/{en,ja}/...
<version>/{en,ja}/komega.pdf
library/..., software/...     stubs and PDF copies at the addresses used before 3.0.0
```

- A run replaces only the directory of its version; the other versions are not rebuilt.
- `stable/` is a copy, not a redirect: GitHub Pages has neither server redirects nor symbolic
  links, and with a copy every address below `stable/` is a real page.
- `versions.js` is at the root and is loaded from there by every page of every version. It reads
  `versions.json` and builds the version switch of the sidebar (same page in the other version,
  or its first page if the page does not exist there), the link to the PDF, and the notes
  "development version" / "old version". A change of `site/versions.js` therefore reaches the
  versions published earlier with the next run; the site is always assembled by the
  `publish_site.py` of `master`.
- Builds for publication set `KOMEGA_DOC_VERSION` (`latest` or `X.Y.Z`); only then do the pages
  contain the version switch. A local build has no switch, and a published page opened from
  disk keeps the plain link "All versions".
- A release is not published without its PDF. For `latest`, a failure of LaTeX does not stop
  the HTML; the run ends with a warning.
- The root of `gh-pages` is managed by `publish_site.py`: anything else there is removed by the
  next run, except `CNAME`.
- After a release, raise the version in `configure.ac` on `master`: until then `latest` shows the
  number of the release with "(development)".
- Refs older than 3.0.0 cannot be built by this workflow (they have no `doc/Makefile` of this kind).

To try the assembly locally:

```sh
cd doc
KOMEGA_DOC_VERSION=latest make html BUILDDIR=/tmp/kw
python3 publish_site.py update --site /tmp/kw/site --html /tmp/kw/html --version latest
python3 publish_site.py check /tmp/kw/site
python3 -m http.server -d /tmp/kw/site        # the switch needs http, not file://
```
