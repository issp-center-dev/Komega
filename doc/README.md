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
| `publish_site.py`, `site/versions.js`, `make_redirects.py`, `publish_push.sh` | Assembly of the published site, and the push to `gh-pages` with its retry. |
| `test_publish_site.py`, `test_versions_js.js` | Their tests (`make -C doc site-test`). |

## Building

```sh
python3 -m pip install -r doc/requirements.txt
make -C doc html          # HTML, warnings are errors: doc/_build/html/{en,ja}
make -C doc pdf           # PDF: doc/_build/latex/{en,ja}/komega.pdf
make -C doc check         # en and ja have the same structure; CITATION.cff agrees with NEWS.md
make -C doc site-test     # test of the assembly of the published site
make docs                 # at the top level, after ./configure: the same as "make -C doc html pdf"
```

`doc/Makefile` is a plain Makefile: the `make -C doc ...` commands work in a fresh checkout,
without `./configure`. `make docs` is a target of the top-level Makefile, which exists only
after `./configure`.
`site-test` runs `versions.js` with node if there is one (otherwise that part is skipped; with
`KOMEGA_REQUIRE_NODE=1`, as in CI, its absence is an error) and needs git for the test of
`publish_push.sh`.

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
| every push to `master` | `latest/` is replaced (no commit on `gh-pages` if nothing changed) |
| push of a tag `vX.Y.Z` | `X.Y.Z/` is written; `stable/` becomes a copy of the newest release |
| "Run workflow" by hand, with a ref and a version | that version is built from that ref (to rebuild one, or to add one) |

There is no `paths` filter on the push to `master`: the manual is made from `doc/`, `example/`
(the code shown in the tutorials), `NEWS.md` and `configure.ac`, and such a list would have to
follow the pages by hand; a run which changes nothing costs a few minutes and adds no commit.

### First run

The first push to `master` which contains the workflow **replaces the whole public site**:
one commit on `gh-pages` removes everything which is there now (the site of 2020: its HTML and
PDF, the Sphinx sources and build products committed there, `index.html`, `http2https.sh`) and
writes `latest/`, the root files and the stubs at the old addresses. The history of `gh-pages`
is kept, and `git revert` of that commit on `gh-pages` brings the old site back. The next
push to `master` publishes again, so to keep the restored site, first disable the workflow
"Publish the manuals" (Actions) or remove it from `master`.

`stable/` appears with the first release tag `vX.Y.Z`. Until then the first page of the site
and the old addresses lead to `latest/`, and addresses below `stable/` do not exist. So tag the
release soon after merging: between the two, the site shows only the development version.

### Rebuilding or adding a version by hand

GitHub → Actions → "Publish the manuals" → "Run workflow", with

| ref | version | effect |
|---|---|---|
| `v3.0.0` | `3.0.0` | `3.0.0/` is built again from the tag (needed only when its pages themselves must change: `versions.js` and the root files reach every version without it) |
| `master` | `latest` | the same as a push to `master` |

`stable/` stays a copy of the newest release whatever is rebuilt: rebuilding `3.0.0` when
`3.0.1` exists does not move it. A tag older than 3.0.0 cannot be built (the run stops at once
with a message: the manual has had this layout since 3.0.0). A version is `latest` or `X.Y.Z`;
pre-release names such as `3.1.0rc1` are refused, by the workflow and by `publish_site.py`.

### Layout of the site and rules

The directory of a release has no `v` (`3.0.0/`): it is the version of `configure.ac`, which the
manual shows in its title, and the workflow refuses a tag whose number differs from `configure.ac`.

```
index.html  versions.json  versions.js  .nojekyll
latest/{en,ja}/...      3.0.0/{en,ja}/...      stable/{en,ja}/...
<version>/{en,ja}/komega.pdf
library/..., software/...     stubs and PDF copies at the addresses used before 3.0.0
```

- A run replaces only the directory of its version; the other versions are not rebuilt.
  The list of the versions (`versions.json`) is made from the directories which are on the
  branch, so two runs give the same site in either order.
- Runs for the same target (`latest`, or one tag) wait for each other; runs for different
  targets do not. The branch is never force-pushed: `publish_push.sh` adds one commit, and when
  another run has pushed first it fetches the branch and assembles again (5 attempts).
- `publish_site.py` refuses symbolic links (the site itself, anything at its root, in a kept
  version, in the HTML) before it changes anything.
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
- After a release, raise the version in `configure.ac` and `configure` on `master`: until then `latest` shows the
  number of the release with "(development)".

To try the assembly locally:

```sh
cd doc
KOMEGA_DOC_VERSION=latest make html BUILDDIR=/tmp/kw
python3 publish_site.py update --site /tmp/kw/site --html /tmp/kw/html --version latest
python3 publish_site.py check /tmp/kw/site
python3 -m http.server -d /tmp/kw/site        # the switch needs http, not file://
```

## Release procedure (maintainers)

The version is written in `configure.ac`, in the committed `configure`, in `NEWS.md` and in
`CITATION.cff`; the `conf.py` files read it from `configure.ac`. `CITATION.cff` describes the
newest release: on `master` between two releases it still names the last one.

### Before the tag

1. Set the version in `configure.ac` and in the committed `configure` (every place where
   `configure` has the old number; `configure` was made by autoconf 2.69 and is otherwise edited
   by hand in step with `configure.ac`, because a newer autoconf rewrites the whole file), in the
   download links of `README.md` / `README_ja.md` and in `doc/komega.doxygen`.
   `git grep -n 'X\.Y\.Z'` with the old number shows the other places that name a version.
2. In `NEWS.md`, turn "Unreleased" into `## X.Y.Z (YYYY-MM-DD)` with the date of the release.
3. In `CITATION.cff`, set `version` and `date-released` to the same two values. Do not write the
   DOI of one version there (no top-level `doi`): with the GitHub–Zenodo link it is issued only
   when the release is published, and the file would carry it into the next version.
4. In the citation examples (`README.md`, `README_ja.md`, `doc/{en,ja}/references.rst`), set the
   version, the year and the address of the release, and remove the version DOI of the previous
   release (`git grep -n -i 'zenodo' -- README.md README_ja.md doc/en doc/ja CITATION.cff` shows
   what is there). The badge with the concept DOI stays.
5. `make -C doc check` (it runs `check_citation.py`: `CITATION.cff` against `NEWS.md` and
   `configure.ac`, no version DOI, no `.zenodo.json`). Then, because `configure.ac` is now newer
   than the committed generated files and `make` would try to run the autotools again:

   ```sh
   touch aclocal.m4
   touch configure config.h.in Makefile.in src/Makefile.in test/Makefile.in app/src/Makefile.in
   ./configure && make distcheck
   tar tzf komega-X.Y.Z.tar.gz | grep CITATION.cff      # must show the file
   ```
6. Do not add `.zenodo.json`: Zenodo would take its metadata from that file instead of
   `CITATION.cff`.

### Publishing

1. Merge these changes to `master` and wait for CI.
2. Push the tag `vX.Y.Z` (the manuals `X.Y.Z/` and `stable/` are built from it, see above).
3. Make `komega-X.Y.Z.tar.gz` with `./configure && make distcheck` in a clean checkout of the tag
   (the `touch` lines above first), not from the tree used before the merge, and publish the GitHub release
   of that tag with it attached. Zenodo reacts to the publication of a release (not a draft,
   not a pre-release), not to the tag alone.

### After the release is published

1. Once the GitHub–Zenodo link is enabled, look at the record Zenodo made: title, authors and
   their order, version, date, licence, that it was made from the tag `vX.Y.Z`, and that the
   version DOI and the concept DOI resolve to that record and to the newest version.
   The authors and the licence tell whether Zenodo read `CITATION.cff` (otherwise it takes the
   contributors of GitHub); look at this again at the first release whose `CITATION.cff` has
   `identifiers`.
   The link archives the snapshot of the repository at the tag that GitHub makes, not the
   attached `komega-X.Y.Z.tar.gz`: the file on Zenodo is therefore not the distribution tarball
   (no checksum to compare), and it has `CITATION.cff` because the file is in the repository.
   If the distribution tarball itself is to be archived, that is an upload by hand.
2. In a commit on `master` (the tag is not moved, the release is not re-published):
   add the version DOI to the citation examples of that version; when the concept DOI is new,
   add its badge to `README.md` and `README_ja.md` and write it in `CITATION.cff` as

   ```yaml
   identifiers:  # concept DOI
     - type: doi
       value: 10.5281/zenodo.NNNNNNN
       description: All versions of the software
   ```

   (`check_citation.py` accepts `identifiers` only with this mark on its line.)
   No placeholder DOI and no empty badge before the DOI exists.
   The manuals `X.Y.Z/` and `stable/` were built from the tag and keep the citation without a
   DOI (version and address of the release); `latest/` shows the DOI. To put it into `X.Y.Z/`
   and `stable/` as well, run "Publish the manuals" by hand with `master` (or the full hash of
   this commit) as ref and `X.Y.Z` as version before the next step; the two then show the pages
   of that commit, so do it only while `master` differs from the tag by this commit alone.
3. Raise the version in `configure.ac` and `configure` on `master`
   (see "Layout of the site and rules").

Zenodo does not archive releases that were published before the link was enabled, so 3.0.0 is
not registered by enabling it. Whether and how 3.0.0 is registered, and whether a record made
by hand can be in one series (one concept DOI) with the records the link makes later, has to be
settled with Zenodo before anything is published there; this procedure does not assume it.
