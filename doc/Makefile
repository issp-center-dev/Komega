# Build the manuals of Komega (English and Japanese).
#
#   make html        HTML of both languages in _build/html/{en,ja}
#   make pdf         PDF of both languages in _build/latex/{en,ja}/komega.pdf
#   make check       the two languages have the same pages and labels
#   make redirects   stubs at the addresses of the manuals before 3.0.0
#   make clean
#
# The Python packages are listed in requirements.txt.
SPHINXBUILD ?= sphinx-build
SPHINXOPTS  ?= -W --keep-going
PYTHON      ?= python3
BUILDDIR    ?= _build
LANGS        = en ja

.PHONY: all html pdf latex check redirects clean

all: html pdf

html:
	@for l in $(LANGS); do \
	  $(SPHINXBUILD) -b html $(SPHINXOPTS) -d $(BUILDDIR)/doctrees/$$l $$l $(BUILDDIR)/html/$$l || exit 1; \
	done
	cp index.html $(BUILDDIR)/html/index.html
	@echo "HTML: $(BUILDDIR)/html/index.html"

latex:
	@for l in $(LANGS); do \
	  $(SPHINXBUILD) -b latex $(SPHINXOPTS) -d $(BUILDDIR)/doctrees/latex-$$l $$l $(BUILDDIR)/latex/$$l || exit 1; \
	done

pdf: latex
	@for l in $(LANGS); do \
	  $(MAKE) -C $(BUILDDIR)/latex/$$l all-pdf LATEXMKOPTS="-interaction=nonstopmode -halt-on-error" || exit 1; \
	done
	@echo "PDF: $(BUILDDIR)/latex/en/komega.pdf $(BUILDDIR)/latex/ja/komega.pdf"

check:
	$(PYTHON) check_parity.py

redirects:
	$(PYTHON) make_redirects.py $(BUILDDIR)/html

clean:
	rm -rf $(BUILDDIR)
