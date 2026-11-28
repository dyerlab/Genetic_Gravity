# Build PDF versions of the manuscript and supplement, formatted for
# submission to Molecular Ecology.
#
#   make            build pdf/index.pdf and pdf/supplemental.pdf
#   make index      main text only
#   make supplement supplement only
#   make clean      remove built PDFs
#
# Requires pandoc and a XeLaTeX install (TinyTeX works).
#
# Main text (review copy): 12 pt, double spaced, 1in margins, continuous
# line numbers, running title and page numbers in the header; title page,
# abstract and main text on separate pages; references with hanging
# indent; each table and each figure (with its legend) on its own page.
#   pdf/me-manuscript.tex   preamble (line numbers, header, running title)
#   pdf/me-layout.lua       page breaks, hanging indent, one item per page
#
# Supporting Information: published as supplied, so 11 pt, 1.15 spacing,
# no line numbers, page numbers and a short header.
#   pdf/me-supplement.tex   preamble
#
# The previous preprint-style layout used pdf/pdf-preamble.tex and
# pdf/pagebreaks.lua; both are left in place but no longer used.

PANDOC   ?= pandoc
OUTDIR   := pdf
FILTER   := $(OUTDIR)/me-layout.lua
MS_PRE   := $(OUTDIR)/me-manuscript.tex
SI_PRE   := $(OUTDIR)/me-supplement.tex

COMMON_OPTS := --pdf-engine=xelatex \
               -V title= \
               -V geometry:margin=1in \
               -V mainfont="Palatino" \
               -V mathfont="STIX Two Math" \
               -V colorlinks=true \
               --lua-filter=$(FILTER)

MS_OPTS := $(COMMON_OPTS) -V fontsize=12pt -V linestretch=2 -H $(MS_PRE)
SI_OPTS := $(COMMON_OPTS) -V fontsize=11pt -V linestretch=1.15 -H $(SI_PRE)

MEDIA := $(wildcard media/*)

.PHONY: all index supplement clean

all: index supplement

index: $(OUTDIR)/index.pdf
supplement: $(OUTDIR)/supplemental.pdf

$(OUTDIR)/index.pdf: index.md index.meta.yml $(FILTER) $(MS_PRE) $(MEDIA)
	$(PANDOC) $< --metadata-file=index.meta.yml $(MS_OPTS) -o $@

$(OUTDIR)/supplemental.pdf: supplemental.md supplemental.meta.yml $(FILTER) $(SI_PRE) $(MEDIA)
	$(PANDOC) $< --metadata-file=supplemental.meta.yml $(SI_OPTS) -o $@

clean:
	rm -f $(OUTDIR)/index.pdf $(OUTDIR)/supplemental.pdf
