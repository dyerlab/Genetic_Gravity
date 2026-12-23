# Build PDF versions of the manuscript and its supplement, formatted for submission to Molecular Ecology.
#
#   make            build both PDFs in pdf/
#   make manuscript pdf/GeneticGravity.pdf
#   make supplement pdf/GeneticGravity_supplemental.pdf
#   make clean      remove built PDFs
#
# Requires pandoc and a XeLaTeX install (TinyTeX works).
#
# Manuscript (review copy): 12 pt, double spaced, 1in
# margins, continuous line numbers, running title (`runningtitle` in the
# .meta.yml) and page numbers in the header; title page, abstract and
# main text on separate pages; references with hanging indent; each
# table and each figure (with its legend) on its own page.
#   pdf/me-manuscript.tex   preamble (line numbers, header)
#   pdf/me-layout.lua       page breaks, hanging indent, one item per page,
#                           running title from metadata
#
# Supporting Information: published as supplied, so 11 pt, 1.15 spacing,
# no line numbers, page numbers and a short header.
#   pdf/me-supplement.tex   preamble
#
# Each source <name>.md has its metadata in <name>.meta.yml and builds
# pdf/<name>.pdf.  Every source is passed through pdf/code-cells.pl, which turns code boxes exported from a word
# processor (one-cell tables with vertical-tab line breaks, which XeLaTeX
# rejects) into fenced R code blocks.
#
# The previous preprint-style layout used pdf/pdf-preamble.tex and
# pdf/pagebreaks.lua; both are left in place but no longer used.

SHELL       := /bin/bash
.SHELLFLAGS := -o pipefail -c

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

PERL    ?= perl
PREP    := $(OUTDIR)/code-cells.pl

MS      := GeneticGravity
SI      := GeneticGravity_supplemental

MEDIA   := $(wildcard media/*.png media/v2/*.png)

.PHONY: all manuscript supplement clean

all: manuscript supplement

manuscript: $(OUTDIR)/$(MS).pdf
supplement: $(OUTDIR)/$(SI).pdf

$(OUTDIR)/$(MS).pdf: $(MS).md $(MS).meta.yml $(FILTER) $(PREP) $(MS_PRE) $(MEDIA)
	$(PERL) $(PREP) < $< | $(PANDOC) -f markdown --metadata-file=$(MS).meta.yml $(MS_OPTS) -o $@

$(OUTDIR)/$(SI).pdf: $(SI).md $(SI).meta.yml $(FILTER) $(PREP) $(SI_PRE) $(MEDIA)
	$(PERL) $(PREP) < $< | $(PANDOC) -f markdown --metadata-file=$(SI).meta.yml $(SI_OPTS) -o $@

clean:
	rm -f $(OUTDIR)/$(MS).pdf $(OUTDIR)/$(SI).pdf
