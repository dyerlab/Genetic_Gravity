# Build PDF versions of the manuscript, its supplement and the gstudio
# Computer Note, formatted for submission to Molecular Ecology.
#
#   make            build all three PDFs in pdf/
#   make manuscript pdf/Dyer_GeneticGravity.pdf
#   make supplement pdf/Dyer_GeneticGravity_supplemental.pdf
#   make note       pdf/gstudio_1.16.pdf (from computer_note/)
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

MS      := Dyer_GeneticGravity
SI      := Dyer_GeneticGravity_supplemental
NOTE    := gstudio_1.16
NOTEDIR := computer_note

MEDIA      := $(wildcard media/*)
NOTE_MEDIA := $(wildcard $(NOTEDIR)/media/*)

.PHONY: all manuscript supplement note clean

all: manuscript supplement note

manuscript: $(OUTDIR)/$(MS).pdf
supplement: $(OUTDIR)/$(SI).pdf
note:       $(OUTDIR)/$(NOTE).pdf

$(OUTDIR)/$(MS).pdf: $(MS).md $(MS).meta.yml $(FILTER) $(MS_PRE) $(MEDIA)
	$(PANDOC) $< --metadata-file=$(MS).meta.yml $(MS_OPTS) -o $@

$(OUTDIR)/$(SI).pdf: $(SI).md $(SI).meta.yml $(FILTER) $(SI_PRE) $(MEDIA)
	$(PANDOC) $< --metadata-file=$(SI).meta.yml $(SI_OPTS) -o $@

# Images in the note are relative to computer_note/.
$(OUTDIR)/$(NOTE).pdf: $(NOTEDIR)/$(NOTE).md $(NOTEDIR)/$(NOTE).meta.yml $(FILTER) $(MS_PRE) $(NOTE_MEDIA)
	$(PANDOC) $< --metadata-file=$(NOTEDIR)/$(NOTE).meta.yml \
	  --resource-path=$(NOTEDIR) $(MS_OPTS) -o $@

clean:
	rm -f $(OUTDIR)/$(MS).pdf $(OUTDIR)/$(SI).pdf $(OUTDIR)/$(NOTE).pdf
