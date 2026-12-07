# Build PDF versions of the manuscript, its supplement and the gstudio
# Computer Note, formatted for submission to Molecular Ecology.
#
#   make            build all three PDFs in pdf/
#   make manuscript pdf/Dyer_GeneticGravity.pdf
#   make supplement pdf/Dyer_GeneticGravity_supplemental.pdf
#   make note       pdf/gstudio_1.17.pdf (from computer_note/)
#   make clean      remove built PDFs
#
# Requires pandoc and a XeLaTeX install (TinyTeX works).
#
# Manuscript and Computer Note (review copies): 12 pt, double spaced, 1in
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
# Sources are GeneticGravity.md and GeneticGravity_supplemental.md; the
# metadata files and the PDFs carry the Dyer_ prefix.  Every source is passed
# through pdf/code-cells.pl, which turns code boxes exported from a word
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

MS      := Dyer_GeneticGravity
SI      := Dyer_GeneticGravity_supplemental
MS_SRC  := GeneticGravity.md
SI_SRC  := GeneticGravity_supplemental.md
NOTE    := gstudio_1.17
NOTEDIR := computer_note

MEDIA      := $(wildcard media/*.png media/v2/*.png)
NOTE_MEDIA := $(wildcard $(NOTEDIR)/media/*)

.PHONY: all manuscript supplement note clean

all: manuscript supplement note

manuscript: $(OUTDIR)/$(MS).pdf
supplement: $(OUTDIR)/$(SI).pdf
note:       $(OUTDIR)/$(NOTE).pdf

$(OUTDIR)/$(MS).pdf: $(MS_SRC) $(MS).meta.yml $(FILTER) $(PREP) $(MS_PRE) $(MEDIA)
	$(PERL) $(PREP) < $< | $(PANDOC) -f markdown --metadata-file=$(MS).meta.yml $(MS_OPTS) -o $@

$(OUTDIR)/$(SI).pdf: $(SI_SRC) $(SI).meta.yml $(FILTER) $(PREP) $(SI_PRE) $(MEDIA)
	$(PERL) $(PREP) < $< | $(PANDOC) -f markdown --metadata-file=$(SI).meta.yml $(SI_OPTS) -o $@

# Images in the note are relative to computer_note/.
$(OUTDIR)/$(NOTE).pdf: $(NOTEDIR)/$(NOTE).md $(NOTEDIR)/$(NOTE).meta.yml $(FILTER) $(PREP) $(MS_PRE) $(NOTE_MEDIA)
	$(PERL) $(PREP) < $< | $(PANDOC) -f markdown --metadata-file=$(NOTEDIR)/$(NOTE).meta.yml \
	  --resource-path=$(NOTEDIR) $(MS_OPTS) -o $@

clean:
	rm -f $(OUTDIR)/$(MS).pdf $(OUTDIR)/$(SI).pdf $(OUTDIR)/$(NOTE).pdf
