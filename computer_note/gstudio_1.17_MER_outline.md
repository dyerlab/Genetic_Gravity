# gstudio 1.17 for Molecular Ecology Resources: restructuring outline (draft, 2026-12-07)

Target: Resource Article, subject area *Computer Programs* ("substantial update of an existing program"; Dyer 2009, MER 9:110–113, was GeneticStudio). Limit 8,000 words (Abstract–Discussion). Aim for about 6,000–6,500 so revisions have room. Current draft: about 3,400 words of counted text in the Heredity layout (`gstudio_1.17.md`).

Models: PopGenHelpR (MER 2026; evaluation against mmod/StAMPP on three data sets, short Results) and cgsim (MER 2025; simulator validated against theory, then applied to an empirical case). Framing of the abstract after rehh 2.0 (what limited the old tools, what changed, a measured gain).

---

## Title page

- **Title** (key words within the first 65 characters, no abbreviations). Options:
  1. *Population Graphs, Directional Gene Flow and Forward Simulation in R: gstudio 1.17*
  2. *Conditional Genetic Networks and the Direction of Gene Flow in R: gstudio 1.17*
  3. *Integrating Population Graphs Into Population Genetic Analysis in R: gstudio 1.17*
- **Running title** (< 45 characters): *gstudio 1.17: graphs, gravity, simulation* (41).
- Author, affiliation, ORCID, corresponding author. Keywords (4–6): Population Graphs; conditional genetic distance; asymmetric gene flow; forward-time simulation; landscape genetics; R package.

## Abstract (≤ 250 words)

Need (two tools, one data model missing; no tool reads direction from conditional covariance; simulations of unknown drift rate) → what 1.17 does (popgraph merged into gstudio's locus model; genetic gravity with two calibrated tests, diagnostics and design-matched nulls; individual-based simulator with explicit mating rule) → evaluation in numbers (estimators agree with mmod/hierfstat to rounding; Population Graph analyses that the separate package lacked, run on the same data objects from genotypes to maps; simulator matches Wright–Fisher drift and exact island F_ST; matrix engine about 40× faster) → worked example (*Araptus*) → availability (GitHub, Zenodo snapshot, CRAN when accepted).

## 1 Introduction (about 900 words)

1. Two representations of genetic structure: locus/stratum summaries and conditional-covariance networks; why researchers move between them (keep the current opening).
2. History in one paragraph: GeneticStudio (Dyer 2009, MER), gstudio 0.1 on CRAN (2011), popgraph (Dyer 2013) as a separate package; the cost of the split.
3. What was missing: direction of gene flow from a Population Graph (genetic gravity; companion paper in *Molecular Ecology*), study-design diagnostics and design-matched nulls, and a simulator whose drift rate is explicit.
4. Aims of this paper: describe the design, evaluate correctness and speed against existing software and theory, and show the workflow on a real data set. One sentence on what is *not* here (derivations and the simulation study of genetic gravity are in the companion paper).

## 2 Materials and Methods (about 2,300 words)

### 2.1 Data model and tidy workflows
Locus class, missing data, ploidy, operators; seven estimator families with `mode =`; tidy/broom output; standard formats (GENEPOP, STRUCTURE, CDPOP import; GENEPOP/STRUCTURE export). Table 1 (functions by task) stays.

### 2.2 Population Graphs
`population_graph()` on the locus model, decoration, bootstrap edge support, congruence, contortion, GIS export (sf, GeoJSON, KML), animation. Say which analyses are new since the separate popgraph package and how the merger lets one data object run from genotypes through the graph to maps and isolation tests (shown in 3.2).

### 2.3 Genetic gravity
Neighborhood weights, degree-neutral bandwidth, Δ, S, dcGD, the two tests, degree share. Keep as now but shorter; equations in a Box (as PopGenHelpR's Box 1): w_{j|i}, b_i, Δ, S, dcGD.

### 2.4 Study design: diagnostics and design-matched nulls
`popgraph_diagnostics()`, `popgraph_null()`, `tune_Ne()`, `locus_subsample_null()`, `optimal_sampling()`.

### 2.5 Forward-time simulator
Current 1.17 text (mating rule, migration models, engines, census hooks), plus the validation design used in 3.3.

### 2.6 Evaluation (new)
- **E1 Estimators.** `genetic_diversity()` and `genetic_structure()` against mmod (Gst, G″st, Dest) and hierfstat (Ho, Hs, Ht, Fis, Fst) on arapat (microsatellite-like, missing data) and a simulated SNP panel; maximum absolute difference per statistic.
- **E2 Integration and additional Population Graph analyses.** No timing or head-to-head comparison with the archived popgraph package. Instead: (a) an inventory of the graph functions added since the separate package (from its archived NAMESPACE, read without installing it), and (b) one continuous workflow on arapat from the locus data frame to the graph and back: `population_graph(decorate = TRUE)`, bootstrap edge support (`permute_popgraph()`), isolation by graph distance against isolation by distance (`genetic_isolation(mode = c("IBD", "IBGD"))`), edge contortion against geography (`edge_contortion()`), topological congruence between two locus subsets or lineages (`congruence_topology()`, `test_congruence()`), and export to sf/GeoJSON for a map. Report what each step adds, with the numbers from arapat.
- **E3 Simulator.** Figure 3 checks (drift, finite island, speed).
- **E4 Scaling.** Run time of `population_graph()`, `gravity_field()`, `source_sink_test()` and `popgraph_null()` as the numbers of populations (10–50) and loci (20–5,000 SNPs) grow, on one core, with the hardware stated (as cgsim did).
- **E5 Worked example.** *Araptus attenuatus*, the current analysis.

## 3 Results (about 1,500 words)

### 3.1 Agreement with existing estimators (E1; Table 2)
### 3.2 Integration and additional Population Graph analyses (E2; Table 3 inventory of graph functions new since popgraph; Figure 4 graph workflow)
### 3.3 Simulator checks and speed (E3; Figure 3)
### 3.4 Scaling (E4; Figure 5)
### 3.5 Worked example: *Araptus attenuatus* (E5; Table 4 diversity by lineage, Figures 1 and 2)
Current four bullet results rewritten as prose: diversity and differentiation (with the Hs ceiling on Gst), graph topology and diagnostics, descriptive gravity field.

## 4 Discussion (about 900 words)

1. What the merger buys: one data model from locus to graph to GIS; reproducibility.
2. Genetic gravity in practice: read direction at the population level, calibrate with design-matched nulls, report degree share (points the reader to the companion paper).
3. The simulator: why the mating rule is required (drift rate), parental migration for matching theory, what the island excess under other settings means.
4. Comparison with existing software (current section, moved here): adegenet, poppr, hierfstat, mmod, diveRsity/divMigrate, graph4lg, tidypopgen, GeNetIt; what is unique.
5. Limitations and plans: pure R (speed limits for very large SNP panels; matrix engine as the route), ploidy limits of some tests, two-dimensional evaluation of gravity still to come, CRAN release.

## End matter

- **Acknowledgements** (funding source and grant number now that there is funding).
- **References** (any consistent style; keep APA).
- **Data Accessibility and Benefit-Sharing**
  - *Data Accessibility Statement:* gstudio source on GitHub (dyerlab/gstudio), version 1.17.0 snapshot on Zenodo (DOI at tagging), documentation site, CRAN when released; scripts and outputs for every number in this paper in `computer_note/` of dyerlab/Genetic_Gravity (Zenodo snapshot at tagging); *Araptus* genotypes distributed with gstudio as `arapat` (Garrick et al. 2013).
  - *Benefit-Sharing Statement:* the *Araptus* samples were collected in Mexico by Garrick et al. (2013); benefits accrue from open sharing of the software, data and results. Check what Garrick et al. reported for permits and collaborators before submission.
- **Author Contributions**: R.J.D. designed and wrote the software, performed the analyses and wrote the paper.
- **AI disclosure** (Wiley policy): a sentence saying how AI tools were used in editing the manuscript and in writing analysis scripts, wording to be decided by Rodney.
- **Tables and figures:** Table 1 functions by task; Table 2 estimator agreement; Table 3 graph functions new since popgraph; Table 4 *Araptus* diversity by lineage. Figure 1 *Araptus* Population Graph; Figure 2 gravity field; Figure 3 simulator checks; Figure 4 graph workflow on *Araptus* (E2, new); Figure 5 scaling (E4, new). Box 1 gravity equations; Box 2 worked-example code. (Numbering as in `gstudio_1.17_MER.md`, which is the reference from now on.)
- **Cover letter:** fit to scope (Computer Programs; update of GeneticStudio/gstudio, previously in MER); companion paper uploaded "for review only"; preprint status.

## New computation needed (for the local agent, once this outline is agreed)

E1, E2 and E4 are new; E3 and E5 are done. E2 reads the archived popgraph NAMESPACE from its CRAN source tarball only (no install, no timing).
