Rodney J. Dyer  
School of Life Sciences and Sustainability  
Virginia Commonwealth University  
Richmond, Virginia 23284  
rjdyer@vcu.edu

December 3, 2026

Dear Editors,

Please consider the enclosed Computer Note, "gstudio 1.16.1: Population Graphs, genetic gravity and tidy population-genetic analysis in R," for publication in *Heredity*.  gstudio is the R successor to GeneticStudio (Dyer, 2009, *Molecular Ecology Resources*, ~[https://doi.org/10.1111/j.1755-0998.2008.02384.x](https://doi.org/10.1111/j.1755-0998.2008.02384.x)~), and this note is the first description of the R package itself. Version 1.16 is a substantial update. It folds the separate popgraph package into gstudio, so Population Graphs and conditional genetic distance share one data model; all data input/output is configured to fit a tidy workflow with the diversity, structure, relatedness, and distance estimators. It also includes all the analyses needed to estimate *genetic gravity.* The method behind genetic gravity is derived and evaluated in a companion manuscript, Dyer (2026), "Genetic Gravity: Extracting the Direction of Gene Flow from Population Graphs," bioRxiv, ~[https://doi.org/10.64898/2026.11.28.769910](https://doi.org/10.64898/2026.11.28.769910)~, which is being submitted to *Molecular Ecology*. The two papers do not overlap in content; this one defines the tools developed for the analysis, and the companion paper presents the derivation, individual-based simulations, and hypothesis tests on the *Araptus* data.  

The note meets the requirements for a Computer Note.  The package is open source (GPL ≥ 2), written entirely in R, and available at ~[https://github.com/dyerlab/gstudio](https://github.com/dyerlab/gstudio)~. This release is archived on Zenodo at ~[https://doi.org/10.5281/zenodo.24780545](https://doi.org/10.5281/zenodo.24780545)~.  The package contains full documentation, vignettes, and a full website (~[https://dyerlab.github.io/gstudio/](https://dyerlab.github.io/gstudio/)~).  The package includes several datasets to demonstrate the analyses. The script that produces every number, table and figure in the worked example is in the `computer_note/` folder of ~[https://github.com/dyerlab/Genetic_Gravity](https://github.com/dyerlab/Genetic_Gravity)~. 

I would like to post this manuscript on the journal's preprint service. If the companion paper is useful in review, the bioRxiv version above is the text submitted to *Molecular Ecology*.  This manuscript has not been published and is not under consideration elsewhere. I am the sole author, the work received no specific funding, and I declare no conflict of interest.

Sincerely,

Rodney J. Dyer  
Professor 
Virginia Commonwealth University  
ORCID: https://orcid.org/0000-0003-4707-3453
