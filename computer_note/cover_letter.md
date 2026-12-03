Rodney J. Dyer  
School of Life Sciences and Sustainability  
Virginia Commonwealth University  
Richmond, Virginia 23284  
rjdyer@vcu.edu

December 3, 2026

Dear Editors,

Please consider the enclosed Computer Note, "gstudio 1.16.1: Population Graphs, genetic gravity and tidy population-genetic analysis in R," for publication in *Heredity*.

gstudio is the R successor to GeneticStudio (Dyer, 2009, *Molecular Ecology Resources*, https://doi.org/10.1111/j.1755-0998.2008.02384.x), and this note is the first description of the R package itself. Version 1.16 is a substantial update. It folds the separate popgraph package into gstudio, so that Population Graphs and conditional genetic distance share one data model with the diversity, structure and distance estimators. It also rebuilds the interface around four gateway functions that name the estimator in the call and return plain data frames, matrices and standard `htest` objects. Finally, it adds *genetic gravity*, a set of tools that recovers the direction of gene flow from the undirected topology of a Population Graph, together with design diagnostics and design-matched null models for calibrating the directional tests.

The note is written for *Heredity*'s readers rather than for software users alone. The worked example uses the *Araptus attenuatus* data distributed with the package because they carry the problems of real studies: missing genotypes, deeply divergent lineages, and loci with from one to ten alleles per lineage. Across those loci, *G*~ST~ sits at or near the ceiling set by within-population heterozygosity while *G*′~ST~ and *D*~est~ approach one, and the note uses that spread to show how the choice of estimator should follow the question and how inferences are integrated across loci with different divergence structure.

The method behind genetic gravity is derived and evaluated in a companion manuscript, Dyer (2026), "Genetic Gravity: Extracting the Direction of Gene Flow from Population Graphs," bioRxiv, https://doi.org/10.64898/2026.11.28.769910, which I am submitting to *Molecular Ecology* on the same day as this note. The two papers do not overlap in content. The companion paper contains the derivation, the individual-based simulations and the hypothesis tests on the *Araptus* data; this note describes the software, its design, inputs and outputs, and a descriptive worked example, and cites the companion paper for the method.

The note meets the requirements for a Computer Note:

- **Software:** gstudio 1.16.1 is open source (GPL ≥ 2), written entirely in R, and available at https://github.com/dyerlab/gstudio. This release is archived on Zenodo at https://doi.org/10.5281/zenodo.24780545.
- **Manual:** every exported function has a help page with examples, and the package includes two vignettes and a documentation website (https://dyerlab.github.io/gstudio/).
- **Test data:** the *Araptus* genotypes are distributed with the package as `arapat`, along with several other example data sets. The script that produces every number, table and figure in the worked example is in the `computer_note/` folder of https://github.com/dyerlab/Genetic_Gravity.
- **Length:** the abstract is 248 words and the main text about 3,150 words, with two tables, two figures and 29 references.

I would like this manuscript posted on the journal's preprint service. If the companion paper is useful in review, the bioRxiv version above is the text submitted to *Molecular Ecology*.

This manuscript has not been published and is not under consideration elsewhere. I am the sole author, the work received no specific funding, and I declare no conflict of interest.

==Suggested reviewers (optional): [name, affiliation, email]; [name, affiliation, email]; [name, affiliation, email].==

Thank you for your consideration.

Sincerely,

Rodney J. Dyer  
==[title]==  
Virginia Commonwealth University  
ORCID: https://orcid.org/0000-0003-4707-3453
