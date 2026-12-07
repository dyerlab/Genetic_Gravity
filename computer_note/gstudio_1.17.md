# gstudio **==1.17==: Integrating conditional covariance topologies into landscape and population genetic analyses**

**Author:** 		Rodney J. Dyer

		School of Life Sciences and Sustainability

		Virginia Commonwealth University

		[rjdyer@vcu.edu](mailto:rjdyer@vcu.edu)

**Article type:** 	Computer Note

**Running title:** gstudio ==1.17==: Unified graphs and genetic gravity

# **Abstract**

This update to the gstudio R library is a major expansion of a tool designed to integrate Population Graph analysis into more formal spatial analysis of genetic marker data and introduce a new suite of analyses ==to extract the direction of== gene flow. The library is built on a custom locus data type that integrates a wide variety of genetic marker types with standard base R, spatial (sf & terra), and tidy (dplyr) based workflows. The addition of genetic gravity analyses provides a novel analysis of asymmetric connectivity, ==with== sampling diagnostics, design-matched symmetric nulls, and gravity-field and source–sink surface plots. ==A forward-time, individual-based simulator, in which the mating rule is an explicit choice, runs on the same data structures, with a fast matrix engine and census hooks for long runs; it generated the simulations of the companion study.== I demonstrate the workflow for common population genetic and genetic gravity analysis on 363 *Araptus attenuatus* bark beetle samples from 39 sites genotyped at eight nuclear loci. gstudio is open source (GPL ≥ 2), written in pure R, and documented through help pages, vignettes, unit tests, and an online reference manual ([https\://dyerlab.github.io/gstudio/](https://dyerlab.github.io/gstudio/)).

**Keywords:** Population Graphs, genetic gravity, conditional genetic distance, asymmetric gene flow, landscape genetics, R package

**Introduction**

Analyses of spatial and population genetic structure move back and forth between two representations. The first is a set of estimators computed across loci and strata, such as allelic richness, heterozygosity, GST, Dest, and pairwise or isolation-by-distance models. The second is a network topology estimated from the joint conditional genetic covariance among all populations. For most of their history I maintained these as separate tools: gstudio (since v0.1) for locus- and stratum-level work and popgraph for conditional-covariance graphs. That split created friction every time a researcher moved between genetic summaries, graph topologies, spatial layers, and isolation analyses.

Version ==1.17== removes the split. Rather than treating locus summaries and graph topology as competing descriptions, it treats them as two views of the same data and adds tools to ask which way gene flow moves. Three changes matter:

**1\. Merger of popgraph into gstudio:** The standalone popgraph package is deprecated. Population Graphs, conditional genetic distance (cGD), and spatial and temporal exports now run on gstudio's locus and data-frame model.

**2\. Genetic gravity:** New functions extract directional asymmetry from undirected Population Graphs using local neighborhood weights, source–sink scores, and directional conditional genetic distance (dcGD). Two asymmetry tests, design diagnostics, and design-matched null calibration guard against reading direction into noise.

**3\. Integrated simulation and documentation:** ==A native forward-time, individual-based simulator, checked against drift and island-model expectations, generates data that pass directly to every estimator in the package. The package ships with== vignettes, unit tests, and a ==13-chapter== online book whose worked examples run in both tidy and base R.

This note covers the software architecture, the core functions, and a worked example on arapat. The mathematical derivations, simulation benchmarks, and hypothesis tests for genetic gravity are in the companion study.

# **Design and implementation**

## **Unified data model and tidy workflows**

A locus column stores genotypes, ploidy, and explicit missing data inside ordinary data frames or tibbles. The column supports both standard and genetic operators: c(), \[, and is.na() behave as expected, \+ creates offspring, and \- subtracts parental alleles. It holds codominant strings, two-column formats, SNP counts or probabilities, AFLP presence–absence, and allozyme data. read\_population(), to\_genepop(), and to\_structure() handle standard file formats, and column\_class() finds the genetic columns so loci can be subset or passed through dplyr pipelines (group\_by(), summarise()).

Seven core function families do most of the work: genetic\_diversity(), genetic\_structure(), genetic\_distance(), genetic\_isolation(), genetic\_autocorrelation(), genetic\_relatedness(), and genetic\_pedigree(). Each takes a mode \= argument that selects the estimator (Table 1\) and returns a data.frame, matrix, or htest object that works with ggplot2 and broom::tidy() (statistic, p.value, conf.low, conf.high).

## **Duality of locus summaries and Population Graphs**

Locus summaries and Population Graphs answer different questions. A stratum-level estimate of diversity, differentiation, or isolation collapses each population, or each pair, into a single number. A Population Graph keeps only the direct conditional dependencies among strata, given every other sampled population. The graph complements those summaries; it does not replace them. population\_graph() builds a popgraph object (which inherits from igraph) directly from a gstudio data frame and stratum column, so the full igraph toolkit is available alongside decorate\_graph(). Other functions bootstrap edge support (permute\_popgraph()), compare topologies across graphs (congruence\_topology(), test\_congruence()), compare source–sink scores (gravity\_congruence()), and flag edges with anomalous spatial covariance (edge\_contortion()). Topologies and their attributes export to simple features (to\_sf()), GeoJSON (to\_geojson()), and KML (to\_kml()), and animate\_popgraphs() animates them across time or data slices.

## **Genetic gravity on conditional neighborhoods**

An undirected edge carries a single conditional distance (cGD, eij), but the two populations it joins sit in different local neighborhoods. That difference is the signal. gstudio places a Gaussian stochastic-neighbor-embedding kernel over each node's retained neighbors, with local bandwidth bi \= γ(si/ki) set by node strength si and degree ki, and computes neighborhood weights wj\|i. The edge gravity asymmetry is then Δi→j \= wi\|j − wj\|i, which is positive when *i* exerts more relative pull on *j* and so acts more like a source. Least-squares inversion on the graph Laplacian turns these asymmetries into component-centered source–sink scores, *Si*. Unlike covariate-driven landscape gravity models such as GeNetIt, genetic gravity needs no external covariates. It works from the Population Graph alone.

Node degree is the obvious confound. Raw asymmetry can simply restate the graph's degree distribution and masquerade as directional gene flow. To keep degree out of directional inference, gstudio uses a degree-neutral bandwidth multiplier (γ \= 1/2) by default, and a local-mean bandwidth (γ \= 1\) when the goal is to describe overall network weight. The outputs report the *degree share* and the R² of Δi→j on the degree-only baseline Δ⁰i→j \= 1/kj − 1/ki, so the user can see how much of the field degree still explains. The functions are:

* source\_sink\_scores(), gravity\_field(), gravity\_edges(), and gravity\_surface(): Compute node gravity, source–sink scores, edge asymmetries, and degree-share diagnostics across bandwidths. plot() draws source–sink surfaces and directed arrows in graph or geographic coordinates.  
* dcgd() and genetic\_distance(mode \= "dcGD"): Partition cGD into directional distances pij, which are shorter in the direction of gene flow, and return them as a directed graph or an asymmetric matrix.  
* source\_sink\_test() and msr\_null(): Test for a monotonic trend in S along a stratum covariate, using Moran spectral randomization on the graph as the null.  
* ibgd(mode \= "dcGD"): Compares directional isolation by graph distance against symmetric IBGD (cGD) and returns ΔR² and the ratio of forward to reverse slopes.

## **Diagnostics and design-matched nulls**

Direction is easy to over-read in a thin data set, so the diagnostics come first. popgraph\_diagnostics() checks the design against simulation guides: sample sizes, loci, alleles, expected heterozygotes per locus per stratum (n·HS), connected components, leaves, and degree share. optimal\_sampling() answers the parallel question for differentiation variance. popgraph\_null() then simulates symmetric Wright–Fisher datasets matched to the study's design and observed GST (with tune\_Ne() choosing effective sizes that match observed diversity) and returns calibrated cutoffs, p-values, and degree-structure percentiles. Finally, locus\_subsample\_null() tests how sensitive the results are to having fewer polymorphic loci.

## **Individual-based forward simulations**

gstudio includes an individual-based, forward-time stochastic simulator that works directly on gstudio populations. make\_population(), make\_populations(), and make\_loci() initialize demes with specified sizes, ploidies, and allele frequencies. migration\_matrix() builds island, one- and two-dimensional stepping-stone, directional stepping-stone, or distance-based migration matrices, and migration\_event() schedules demographic or migration shifts. mutation\_model() and mutate\_loci() add mutation ==(infinite alleles, k alleles, or stepwise)==, mixed\_mating() sets the ==selfing rate==, and simulate\_pop() steps populations through discrete generations.

==Version 1.17 makes the parts of the model that set the rate of drift explicit. The mating rule is a required argument: mating = "wright\_fisher" draws each offspring's parents with replacement (effective size about N), "equal\_family" gives every adult the same number of offspring (about 2N − 1 in an isolated deme), and a user-supplied function provides any other scheme. Migration either moves adults before mating (migration\_model = "individual") or, as offspring dispersal after mating, draws each offspring's source deme from the migration matrix (migration\_model = "parental"). The second form keeps every deme at its census size, so drift and migration do not interact through fluctuating deme sizes. In both, each deme produces exactly N offspring every generation.==

==Long runs need speed and a way to summarize them as they go. A matrix engine (engine = "matrix") runs the same model on integer allele matrices (as\_genotype\_matrix()) about 40 times faster than on locus columns (0.0018 s per generation for 25 demes of 100 diploids at 20 loci, against 0.071–0.076 s), and builds a Population Graph from a census about 29 times faster (Figure 3C). Functions passed as on\_census and stop\_when summarize a run at each census, or end it, without storing every generation. They run with the random-number state saved and restored, so a seed gives the same simulated populations whatever a census computes, and a run can be repeated later with a different summary. The companion study's simulations (100 replicate lineages of 25 demes of 100 diploids over 4,000 generations) used Wright–Fisher mating, parental migration and the matrix engine.==

==Figure 3 checks the simulator against expectations. In isolated demes, heterozygosity decayed at the rate expected for an effective size of N under Wright–Fisher mating (implied 50.7–51.0 for N = 50) and of 2N − 1 under equal family sizes (97.7–98.6 against 99), with both engines. In a finite island model, Wright–Fisher mating with parental migration, the setting of the companion study, reproduced the exact equilibrium F\_ST at every migration rate (mean ratio 1.00). With individual migration or equal family sizes F\_ST ran 8–26% above the expectation, more so as migration rose, although the realized migration rate stayed within 6% of the nominal rate. The help page for simulate\_pop() notes this, and the parental model is the one to use when a simulation must match island or stepping-stone theory. The design-matched nulls of popgraph\_null() come from a separate, frequency-based Wright–Fisher generator (wf\_frequencies(), wf\_genotypes()), which is faster when only allele frequencies are needed.==

## **Additional modules and I/O**

The package also covers parentage and kinship (paternity(), parent\_finder(), bad\_parents(), genetic\_pedigree(), genetic\_relatedness()), two-generation pollen structure (genetic\_structure(mode \= "PhiFT")), spatial autocorrelation and standard IBD/IBGD (genetic\_autocorrelation(), genetic\_isolation()), Hardy–Weinberg and rarefaction tests (hwe.test(), rarefaction.test()), multilocus assignment (multilocus\_assignment()), interactive leaflet frequency maps (addAlleleFrequencies()), and spatial and format exports (to\_sf(), to\_geojson(), to\_kml(), to\_jgf(), to\_json(), to\_genepop(), to\_structure()). Every workflow starts from the same input: a data frame with one row per individual, one or more locus columns, and optional stratum and coordinate (Longitude, Latitude) columns.

# **Worked example: *Araptus attenuatus***

The arapat dataset holds 363 beetles from 39 sites genotyped at eight codominant loci, with missing data at six loci. The beetles fall into three lineages (Cape: 75 beetles, 14 sites; Mainland: 36 beetles, 3 sites; Peninsula: 252 beetles, 34 sites), whose mtDNA divergence supports alternate species designations.  Individuals from alternative lineages co-exist in 12 sites. The code below runs locus summaries, creates a Population Graph, runs graph diagnostics, and estimates genetic gravity to identify asymmetric connectivity due to post-Pleistocene range expansion hypothesized by Garrick et al. ==(2013)==.

| library(gstudio)library(dplyr)data(arapat)arapat \|\>  group\_by(Species) \|\>  genetic\_diversity(mode \= c("A", "Ae", "He", "Ho", "Fis"))arapat \|\>  genetic\_structure(stratum \= "Species", mode \= "Dest")graph \<- population\_graph(arapat, stratum \= "Population", decorate \= TRUE)plot(graph, layout \= strata\_coordinates(arapat))popgraph\_diagnostics(arapat, graph \= graph)field \<- gravity\_field(graph, gamma \= c(1, 0.5))plot(field, layout \= strata\_coordinates(arapat)) |
| :---- |

* **Locus diversity and differentiation:** Peninsula had the highest mean diversity (4.88 alleles, HE \= 0.494) and Cape the lowest (2.63 alleles, HE \= 0.235, one monomorphic locus). FIS was positive in every lineage (0.30–0.52), reflecting sub-structure pooled within lineages (Table 2). Differentiation among lineages was marked (multilocus GST \= 0.38, p \= 0.001; pairwise GST 0.25–0.38; Peninsula among-site GST \= 0.43), and standardized metrics were even higher (G'ST \= 0.72, Dest \= 0.54). The gap was widest at diverse loci such as MP20 (HE \= 0.62, GST \= 0.28, G'ST \= 0.99, Dest \= 0.99) and AML (HE \= 0.60, GST \= 0.30, G'ST \= 0.98, Dest \= 0.97) and narrowest at the low-diversity ZMP (HE \= 0.17, GST \= 0.16, G'ST \= 0.20), the ceiling that within-population diversity places on GST (Hedrick, 2005; Jost, 2008).  
* **Graph topology and diagnostics:** The 39-site Population Graph had 71 edges in four components: Mainland, northern Peninsula, southern Peninsula–Cape, and a Cape dyad (Figure 1). Only 4 edges cross lineages, and conditional genetic distance tracks geography (cGD–distance Spearman ρ \= 0.51 across 340 connected pairs). popgraph\_diagnostics() reported thin sampling per site (4–19 beetles, median 10; median n·HS \= 3.3, with 38 of 39 sites below 5), four components that require within-component testing, eight polymorphic loci, and a degree share of 0.38 at γ \= 1/2.  
* **Descriptive gravity field:** Using individuals from the Peninsular group only, genetic gravity and source-sink estimates were derived for both γ \= 1 (degree share 0.80, cor(S, k) \= 0.67) and γ \= 1/2 (degree share 0.38, cor(S, k) \= 0.50), which retained the broad rank order of S (ρ \= 0.91) but reversed 11 of the 71 edge orientations (Figure 2). The field places higher scores at central peninsular sites and lower scores to the south. This view is exploratory. A directional claim needs a within-component test against an a priori hypothesis, calibrated with popgraph\_null(), which the companion study provides.

# **Comparison with existing software**

This is a significant update to this analysis library, though several R packages overlap in some functionality.  The adegenet and poppr libraries use S4 objects for multivariate and clonal analyses instead of raw data frames.  The hierfstat computes hierarchical F-statistics, mmod computes standardized differentiation statistics, diveRsity estimates pairwise relative migration with divMigrate, graph4lg builds and compares a wide variety of graph structures (including a conditional-independence graph), and tidypopgen provides a tidy interface for biallelic SNPs. This latest update stands apart by integrating multi-marker genetic data types into standard data frame workflows, Population Graphs derivation, diagnostics, and analysis, cGD and GIS exports, native forward-time individual-based simulation, and genetic gravity with degree-share diagnostics and design-matched null calibration.

# **Availability and reproducibility**

The gstudio ==1.17== library requires R (version ==4.1==+).  Its installation depends on the following common libraries: ggplot2, dplyr, igraph, sf, jsonlite, and MASS, with kinship2, leaflet, and ggraph as optional dependencies. It contains no compiled code, is licensed under GPL (≥ 2), and ships with help pages, vignettes, unit tests, and a ==13-chapter== book at [https\://dyerlab.github.io/gstudio/](https://dyerlab.github.io/gstudio/). The complete source code for the package is provided on GitHub ([https\://github.com/dyerlab/gstudio](https://github.com/dyerlab/gstudio)), and the latest version is archived on Zenodo (==[DOI of the 1.17.0 archive, added at submission]==). The package bundles ==eight== datasets (arapat, aflp\_arapat, ==baja,== gravity, lopho, cornus, cornus\_florida, and targaryen).  The code that reproduces this note is in computer\_note/R/note\_arapat.R at [https\://github.com/dyerlab/Genetic\_Gravity](https://github.com/dyerlab/Genetic_Gravity) along with ==the simulator checks (computer\_note/R/note\_simulator.R) and== the code for the companion manuscript describing the new genetic gravity approach.  This work was not supported through any funding and the author claims no conflicts of interest.

# **Tables**

**Table 1\.** Main functions of gstudio ==1.17.0==, by task. Estimators are chosen with mode \=.

| Task | Functions | Estimators or output |
| :---- | :---- | :---- |
| Data | locus(), as.locus(), read\_population(), write\_population(), column\_class(), frequencies() | codominant, two-column, SNP, AFLP and allozyme input; GENEPOP and STRUCTURE import/export |
| Diversity | genetic\_diversity() | A, Ae, A95, He, Ho, Hi, Hes, Hos, Ht, Fis, Pe, Sh, Pex, Dm |
| Structure | genetic\_structure() | Gst (Nei, 1973), Gst′ (Hedrick, 2005), Dest (Jost, 2008), Fst, PhiST, PhiFT (Smouse et al., 2001); pairwise and permutation tests |
| Distance | genetic\_distance(), dcgd(), strata\_distance(), centroid\_distance() | AMOVA, Bray, Bruvo, Nei, Dps, Euclidean, Jaccard, cGD, dcGD |
| Relatedness and parentage | genetic\_relatedness(), paternity(), parent\_finder(), bad\_parents(), genetic\_pedigree() | pairwise relatedness; paternity; pedigree inbreeding and kinship |
| Population Graphs | population\_graph(), popgraph(), decorate\_graph(), ibgd(), plot(), animate\_popgraphs(), congruence\_topology(), test\_congruence(), gravity\_congruence(), permute\_popgraph(), edge\_contortion() | popgraph/igraph object; isolation by graph distance (htest); graph congruence, edge support, and contortion |
| Genetic gravity | source\_sink\_scores(), gravity\_field(), gravity\_edges(), gravity\_surface(), dcgd(), source\_sink\_test(), msr\_null(), ibgd(mode \= "dcGD") | gravity and source–sink score; directed dcGD graph; gradient test and directional isolation comparison (htest); source–sink surfaces |
| Study design | popgraph\_diagnostics(), popgraph\_null(), tune\_Ne(), locus\_subsample\_null(), optimal\_sampling() | sampling checklist; information-loss null; design-matched null distributions, cutoffs and p-values |
| Spatial and export | strata\_coordinates(), to\_sf(), to\_geojson(), to\_kml(), to\_jgf(), to\_json(), to\_genepop(), to\_structure(), addAlleleFrequencies() | sf objects; GIS, JSON/JGF, and population-genetics formats; leaflet maps |
| Isolation and tests | genetic\_isolation(), genetic\_autocorrelation(), hwe.test(), rarefaction.test(), multilocus\_assignment() | isolation by distance (IBD, IBGD, dcGD); autocorrelation; Hardy–Weinberg, rarefaction, and assignment |
| Simulation | make\_population(), make\_populations(), make\_loci(), migration\_matrix(), migration\_event(), mutation\_model(), mutate\_loci(), mixed\_mating(), migrate(), mate(), simulate\_pop(), ==as\_genotype\_matrix(),== wf\_frequencies(), wf\_genotypes() | forward-time, individual-based and Wright–Fisher datasets under island, stepping-stone, directional and distance-based migration==; Wright–Fisher, equal-family or user-defined mating; data-frame and matrix engines; census hooks== |

**Table 2\.** Genetic diversity of the three *Araptus attenuatus* lineages: sites, beetles (N), polymorphic loci of eight, and means over loci of the number of alleles (A), effective number of alleles (Ae), expected (HE) and observed (HO) heterozygosity; FIS \= 1 − HO/HE from the means. From genetic\_diversity() on the data grouped by lineage.

| Lineage | Sites | N | Polymorphic | A | Ae | HE | HO | FIS |
| :---- | ----: | ----: | ----: | ----: | ----: | ----: | ----: | ----: |
| Cape | 14 | 75 | 7 | 2.63 | 1.39 | 0.235 | 0.112 | 0.522 |
| Mainland | 3 | 36 | 8 | 3.63 | 1.98 | 0.361 | 0.254 | 0.295 |
| Peninsula | 34 | 252 | 8 | 4.88 | 2.21 | 0.494 | 0.273 | 0.447 |

# **Figures**

![](media/fig1-popgraph-arapat.png)

**Figure 1\.** Population Graph of 39 *Araptus attenuatus* sites drawn at their geographic coordinates with plot(). Node color is the lineage of the majority of beetles at the site; node size is within-site genetic variance (Dyer & Nason, 2004). Edges join sites that remain genetically dependent conditional on all other sites. The graph has four components: the Mainland sites, nine northern peninsular sites, a southern component of peninsular and Cape sites, and a Cape dyad.

![](media/fig2-gravity-field-arapat.png)

**Figure 2\.** Gravity field of the Population Graph in Figure 1 at the local mean (γ \= 1, left) and the degree-neutral bandwidth (γ \= 1/2, right). The surface interpolates the source–sink score, S, within each component (red, sources; blue, sinks). Arrows on the graph edges point from source to sink. The degree share and the correlation of S with node degree, k, are printed above each panel: at γ \= 1, the field largely restates the graph’s topology, and at γ \= 1/2, about two-fifths of the variance in edge asymmetries is still set by degree.

![](media/fig3-simulator-checks.png)

**Figure 3\.** ==Checks of the forward-time simulator in gstudio 1.17.0 (simulate\_pop()) against population-genetic expectations, and its speed. (A) Loss of heterozygosity in 40 isolated demes of N = 50 diploids at 20 biallelic loci starting at p = 0.5: the ratio H\_t/H\_0 over 100 generations (means of 10 replicates) under Wright–Fisher mating and equal family sizes, for the data-frame (circles) and matrix (triangles) engines. Lines, Wright's (1931) expectation for an effective size of N (solid) and 2N − 1 (dashed). (B) Equilibrium F\_ST in a finite island model of 20 demes of N = 50 at 0.5–4 migrants per deme per generation, relative to the exact finite-island recursion with effective size N (Wright–Fisher) or 2N − 1 (equal family sizes); means of 10 replicates, each averaging 10 censuses taken every 20 generations after 300 generations, ± 2 SE. Colors, migration of adults before mating (individual) or of offspring after mating (parental); shapes, engine; dashed line, agreement. (C) Time on one core for 25 demes of 100 diploids at 20 loci with stepping-stone migration (m = 0.025 each way): seconds per generation under each migration model, and seconds to build one Population Graph from a census, for each engine (medians of 5 runs).==

# **References**

Carter, E. J., Tysall, E. E., Hodgson, J. A., & Manica, A. (2026). tidypopgen: Tidy population genetics in R. Methods in Ecology and Evolution, 17, 480–487. https\://doi.org/10.1111/2041-210x.70204

Csardi, G., & Nepusz, T. (2006). The igraph software package for complex network research: interJournal, Complex Systems, 1695\.

DiLeo, M. F., Siu, J. C., Rhodes, M. K., López-Villalobos, A., Redwine, A., Ksiazek, K., & Dyer, R. J. (2014). The gravity of pollination: Integrating at-site features into spatial analysis of contemporary pollen movement. Molecular Ecology, 23\. https\://doi.org/10.1111/mec.12839

Dyer, R. J. (2007). The evolution of genetic topologies. Theoretical Population Biology, 71, 71–79.

Dyer, R. J. (2009). GeneticStudio: a suite of programs for spatial analysis of genetic-marker data. Molecular Ecology Resources, 9, 110–113. https\://doi.org/10.1111/j.1755-0998.2008.02384.x

Dyer, R. J. (2011). gstudio: GeneticStudio packages for R (Version 0.1) \[Computer software\]. CRAN. https\://cran.r-project.org/src/contrib/Archive/gstudio/gstudio\_0.1.tar.gz

Dyer, R. J. (2013). popgraph: An R package for estimating conditional genetic covariance. https\://github.com/dyerlab/popgraph/

Dyer, R. J. (2015). Population graphs and landscape genetics. Annual Review of Ecology, Evolution, and Systematics, 46, 327–342. https\://doi.org/10.1146/annurev-ecolsys-112414-054150

Dyer, R. J. (2026). Genetic gravity: extracting the direction of gene flow from Population Graphs. bioRxiv. https\://doi.org/10.64898/2026.11.28.769910

Dyer, R. J., & Nason, J. D. (2004). Population graphs: the graph theoretic shape of genetic structure. Molecular Ecology, 13, 1713–1727.

Dyer, R. J., Nason, J. D., & Garrick, R. C. (2010). Landscape modeling of gene flow: improved power using conditional genetic distance derived from the topology of population networks. Molecular Ecology, 19, 3746–3759. https\://doi.org/10.1111/j.1365-294X.2010.04748.x

Evans, J. S., & Murphy, M. A. (2026). GeNetIt: Spatial graph-theoretic genetic gravity modeling. R package version 0.1-7. https\://CRAN.R-project.org/package=GeNetIt

Garrick, R. C., Nason, J. D., Fernández-Manjarrés, J. F., & Dyer, R. J. (2013). Ecological coassociations influence species' responses to past climatic change: an example from a Sonoran Desert bark beetle. Molecular Ecology, 22, 3345–3361.

Goudet, J. (2005). hierfstat, a package for R to compute and test hierarchical F-statistics. Molecular Ecology Notes, 5, 184–186.

Hedrick, P. W. (2005). A standardized genetic differentiation measure. Evolution, 59, 1633–1638.

Hinton, G. E., & Roweis, S. T. (2003). Stochastic neighbor embedding. In S. Becker, S. Thrun, & K. Obermayer (Eds.), Advances in Neural Information Processing Systems 15 (pp. 857–864). MIT Press.

Jombart, T. (2008). adegenet: a R package for the multivariate analysis of genetic markers. Bioinformatics, 24, 1403–1405.

Jost, L. (2008). G\_ST and its relatives do not measure differentiation. Molecular Ecology, 17, 4015–4026.

Kamvar, Z. N., Tabima, J. F., & Grünwald, N. J. (2014). Poppr: an R package for genetic analysis of populations with clonal, partially clonal, and/or sexual reproduction. PeerJ, 2, e281.

Keenan, K., McGinnity, P., Cross, T. F., Crozier, W. W., & Prodöhl, P. A. (2013). diveRsity: an R package for the estimation and exploration of population genetics parameters and their associated errors. Methods in Ecology and Evolution, 4, 782–788.

Meirmans, P. G., & Hedrick, P. W. (2011). Assessing population structure: F\_ST and related measures. Molecular Ecology Resources, 11, 5–18. https\://doi.org/10.1111/j.1755-0998.2010.02927.x

Murphy, M. A., Dezzani, R., Pilliod, D. S., & Storfer, A. (2010). Landscape genetics of high mountain frog metapopulations. Molecular Ecology, 19, 3634–3649.

Nei, M. (1973). Analysis of gene diversity in subdivided populations. Proceedings of the National Academy of Sciences, 70, 3321–3323.

Pebesma, E. (2018). Simple features for R: standardized support for spatial vector data. The R Journal, 10, 439–446.

Savary, P., Foltête, J.-C., Moal, H., Vuidel, G., & Garnier, S. (2021). graph4lg: a package for constructing and analyzing graphs for landscape genetics in R. Methods in Ecology and Evolution, 12, 539–547. https\://doi.org/10.1111/2041-210X.13530

Smouse, P. E., Dyer, R. J., Westfall, R. D., & Sork, V. L. (2001). Two-generation analysis of pollen flow across a landscape I: male gamete heterogeneity among females. Evolution, 55, 260–271.

Sundqvist, L., Keenan, K., Zackrisson, M., Prodöhl, P., & Kleinhans, D. (2016). Directional genetic differentiation and relative migration. Ecology and Evolution, 6, 3461–3475.

Wagner, H. H., & Dray, S. (2015). Generating spatially constrained null models for irregularly spaced data using Moran spectral randomization methods. Methods in Ecology and Evolution, 6, 1169–1178.

Whitlock, M. C. (2011). G′\_ST and D do not replace F\_ST. Molecular Ecology, 20, 1083–1091. https\://doi.org/10.1111/j.1365-294X.2010.04996.x

Winter, D. J. (2012). MMOD: an R library for the calculation of population differentiation statistics. Molecular Ecology Resources, 12, 1158–1160.

==Wright, S. (1931). Evolution in Mendelian populations. Genetics, 16, 97–159.==
