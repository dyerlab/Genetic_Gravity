# Population Graphs, Directional Gene Flow and Forward Simulation in R: gstudio 1.17

**Running title:** gstudio 1.17: graphs, gravity, simulation

**Author:** Rodney J. Dyer, School of Life Sciences and Sustainability, Virginia Commonwealth University, Richmond, Virginia, USA. ORCID 0000-0003-4707-3453. Corresponding author: rjdyer@vcu.edu

**Article type:** Resource Article (Computer Programs)

# Abstract

This major update to the *gstudio* R package adds a full suite of Population Graph analyses, a complete forward-time stochastic simulation framework, and a novel set of approaches for estimating asymmetric connectivity using conditional covariance that work in base R, tidy, and spatial workflows. Population Graph analyses include conditional genetic distance, bootstrap edge support, topological congruence, and GIS export. An individual-based, forward-time simulator, in which the mating rule that sets the rate of drift is a required choice, runs on the same data structures.  The inclusion of genetic gravity analyses, new in this release, reads the direction of gene flow from a Population Graph, with two tests, sampling diagnostics and design-matched null data sets, for calibrating them. Population genetic estimators were evaluated to match mmod and hierfstat to rounding error wherever definitions coincide; the simulator reproduced Wright–Fisher drift and the exact island-model $F_{ST}$, and a benchmark using Population Graph of 50 populations and 5,000 SNPs took under two minutes on one core. A worked example on 363 *Araptus attenuatus* bark beetles from 39 sites shows the workflow from genotypes to a Population Graph, its diagnostics and a gravity field. *gstudio* is open source (GPL ≥ 2), archived on Zenodo and documented online.

**Keywords:** Population Graphs; conditional genetic distance; asymmetric gene flow; forward-time simulation; landscape genetics; R package

# Introduction

Analyses of spatial and population genetic structure move back and forth between two representations. The first is a set of estimators computed across loci and strata, such as allelic richness, heterozygosity, G~ST~, D~est~, and pairwise or isolation-by-distance models. The second is a network topology estimated from the joint conditional genetic covariance among all populations (Dyer & Nason, 2004). ==The two answer different questions. A stratum-level estimate collapses each population, or each pair, into a single number; a Population Graph keeps only the direct dependencies among populations, given every other sampled population, and so separates populations that exchange genes directly from those connected only through others (Dyer, 2007, 2015).==

==The software for these two views grew up apart. GeneticStudio (Dyer, 2009) introduced standalone programs for the spatial analysis of genetic-marker data; gstudio carried its estimators into R in 2011 (Dyer, 2011), and Population Graphs and conditional genetic distance (cGD; Dyer et al., 2010) followed in a separate package, popgraph (Dyer, 2013).== That split created friction every time a researcher moved between genetic summaries, graph topologies, spatial layers, and isolation analyses: data had to be converted between object types, graph attributes had to be rebuilt by hand, and results from one package could not be passed to the other.

==Three things were also missing. First, a Population Graph is undirected, yet many processes that shape connectivity are not: prevailing winds and currents, river networks, source–sink gradients and range expansions all bias the direction of gene flow. Genetic gravity, developed in a companion paper (Dyer, 2026), reads that direction from the neighborhoods of the two populations that each edge joins. Second, the directional tests need calibration for each study's design, and nothing in the existing packages produced design-matched null data. Third, simulating data to check a method requires a simulator whose rate of drift is known, and the earlier gstudio simulator left the mating rule, and with it the effective size, implicit.==

==Version 1.17 addresses all of these. It folds popgraph into gstudio's locus data model, adds genetic gravity with its diagnostics and nulls, and rebuilds the forward-time simulator around an explicit mating rule. Here I describe the design of the package, evaluate it against existing software and population-genetic theory, and show the workflow on a real data set. The derivation of genetic gravity and its simulation study are in the companion paper; this paper concerns the software.==

# 2 Materials and Methods

## 2.1 Data model and tidy workflows

A locus data type stores genotypes, ploidy, and explicit missing data inside ordinary data frames or tibbles.  Both standard and genetic operators: c(), \[, and is.na() behave as expected; + creates offspring genotypes, and − subtracts parental alleles for paternity. Genetic markers may be represented as codominant strings, two-column formats, SNP counts (or probabilities), AFLP presence–absence, and allozyme data. read\_population() imports these and GENEPOP, STRUCTURE and CDPOP files, to\_genepop() and to\_structure() export to the standard formats.

Seven core function families do most of the work: genetic\_diversity(), genetic\_structure(), genetic\_distance(), genetic\_isolation(), genetic\_autocorrelation(), genetic\_relatedness(), and genetic\_pedigree(). Each takes a mode = argument that selects the estimator (Table 1) and returns a data.frame, matrix, or htest object that works with ggplot2 and broom::tidy() (statistic, p.value, conf.low, conf.high). Examples throughout the documentation are given in both tidy (piped) and conventional R coding styles.

## 2.2 Population Graphs

The population\_graph() builds a popgraph object (which inherits from igraph; ==Csardi & Nepusz, 2006==) directly from a gstudio data frame of genotypes and a designated stratum.  Additional graph, node, and edge-level attributes may be added to the Population Graph using decorate\_graph().  Other functions bootstrap edge support (permute\_popgraph()), compare topologies across graphs (congruence\_topology(), test\_congruence()), compare source–sink scores (gravity\_congruence()), and measure how far each edge's genetic distance departs from its geographic length (edge\_contortion()). ==genetic\_isolation() tests isolation by distance (IBD) and by graph distance (IBGD) from the same data frame.== Topologies export with their node attributes and edge weights to simple features (to\_sf(), which can also return the shortest path between every pair of sites as a line with its cGD; ==Pebesma, 2018==), GeoJSON (to\_geojson()), and KML (to\_kml()), ==plot() returns a ggplot that can be drawn over a map==, and animate\_popgraphs() animates graphs across time or data slices. ==Table 3 lists the graph functions added since the separate popgraph package.==

## 2.3 Genetic gravity

An undirected edge carries a single conditional distance (cGD, e~ij~), but the two populations it joins sit in different local neighborhoods. That difference is the signal. gstudio places a Gaussian stochastic-neighbor-embedding kernel (Hinton & Roweis, 2003) over each node's retained neighbors, with a local bandwidth set by node strength and degree, and computes neighborhood weights w~j|i~ (Box 1). The edge asymmetry Δ~i→j~ is positive when *i* exerts more relative pull on *j* and so acts more like a source, and a least-squares inversion on the graph Laplacian turns these asymmetries into component-centered source–sink scores, *S~i~*. Unlike covariate-driven landscape gravity models (Murphy et al., 2010; ==DiLeo et al., 2014==) such as GeNetIt (Evans & Murphy, 2026), genetic gravity needs no external covariates; it works from the Population Graph alone.

Node degree is the obvious confound. Raw asymmetry can simply restate the graph's degree distribution and masquerade as directional gene flow. To keep degree out of directional inference, gstudio uses a degree-neutral bandwidth multiplier (γ = ½) by default, and a local-mean bandwidth (γ = 1) when the goal is to describe overall network weight. The outputs report the *degree share*, the R² of Δ~i→j~ on its degree-only baseline (Box 1), so the user can see how much of the field degree still explains. The functions are:

* source\_sink\_scores(), gravity\_field(), gravity\_edges(), and gravity\_surface(): node gravity, source–sink scores, edge asymmetries, and degree-share diagnostics across bandwidths. plot() draws source–sink surfaces and directed arrows in graph or geographic coordinates==; gravity\_surface() returns the surface as a grid or a terra raster.==
* dcgd() and genetic\_distance(mode = "dcGD"): partition cGD into directional distances, shorter in the direction of gene flow, returned as a directed graph or an asymmetric matrix.
* source\_sink\_test() and msr\_null(): a test for a monotonic trend in *S* along a stratum covariate, using Moran spectral randomization on the graph as the null (Wagner & Dray, 2015).
* ibgd(mode = "dcGD"): compares directional isolation by graph distance against symmetric IBGD (cGD) and returns ΔR² and the ratio of forward to reverse slopes.

==**Box 1. Genetic gravity.** For population *i* with retained neighbors N(*i*), edge weights (cGD) e~ij~, degree k~i~ and strength s~i~ = Σ~j∈N(i)~ e~ij~:==

==$$w_{j\mid i}=\frac{\exp\!\left(-e_{ij}^{2}/2b_i^{2}\right)}{\sum_{k\in N(i)}\exp\!\left(-e_{ik}^{2}/2b_i^{2}\right)},\qquad b_i=\gamma\,\frac{s_i}{k_i},$$==

==$$\Delta_{i\rightarrow j}=w_{i\mid j}-w_{j\mid i},\qquad \Delta^{0}_{i\rightarrow j}=\frac{1}{k_j}-\frac{1}{k_i}.$$==

==Δ~i→j~ > 0 when *i* carries more weight in *j*'s neighborhood than *j* in *i*'s. As γ → ∞ every weight tends to 1/k~i~ and Δ~i→j~ reduces to the topological floor Δ⁰~i→j~; the degree share is the R² of Δ~i→j~ on Δ⁰~i→j~. The source–sink scores *S* are the least-squares solution of S~i~ − S~j~ ≈ Δ~i→j~ over all edges, centered within each connected component. dcGD splits each edge's cGD into two directed parts in proportion to the neighborhood weights. Derivations and the simulation study are in Dyer (2026).==

## 2.4 Study design: diagnostics and design-matched nulls

Direction is easy to over-read in a thin data set, so the diagnostics come first. popgraph\_diagnostics() checks the design against simulation guides: sample sizes, loci, alleles, expected heterozygotes per locus per stratum (n·H~S~), connected components, leaves, and degree share. optimal\_sampling() answers the parallel question for differentiation variance. popgraph\_null() then simulates symmetric Wright–Fisher data sets matched to the study's design and observed G~ST~ (with tune\_Ne() choosing effective sizes that match observed diversity) and returns calibrated cutoffs, p-values, and degree-structure percentiles. ==These nulls come from a frequency-based Wright–Fisher generator (wf\_frequencies(), wf\_genotypes()), which is faster than the individual-based simulator when only allele frequencies are needed.== Finally, locus\_subsample\_null() tests how sensitive the results are to having fewer polymorphic loci.

## 2.5 Forward-time simulator

gstudio includes an individual-based, forward-time stochastic simulator that works directly on gstudio populations. make\_population(), make\_populations(), and make\_loci() initialize demes with specified sizes, ploidies, and allele frequencies. migration\_matrix() builds island, one- and two-dimensional stepping-stone, directional stepping-stone, or distance-based migration matrices, and migration\_event() schedules demographic or migration shifts. mutation\_model() and mutate\_loci() add mutation (infinite alleles, k alleles, or stepwise), mixed\_mating() sets the selfing rate, and simulate\_pop() steps populations through discrete generations.

Version 1.17 makes the parts of the model that set the rate of drift explicit. The mating rule is a required argument: mating = "wright\_fisher" draws each offspring's parents with replacement (effective size about N), "equal\_family" gives every adult the same number of offspring (about 2N − 1 in an isolated deme), and a user-supplied function provides any other scheme. Migration either moves adults before mating (migration\_model = "individual") or, as offspring dispersal after mating, draws each offspring's source deme from the migration matrix (migration\_model = "parental"). The second form keeps every deme at its census size, so drift and migration do not interact through fluctuating deme sizes. In both, each deme produces exactly N offspring every generation.

Long runs need speed and a way to summarize them as they go. A matrix engine (engine = "matrix") runs the same model on integer allele matrices (as\_genotype\_matrix()). Functions passed as on\_census and stop\_when summarize a run at each census, or end it, without storing every generation. They run with the random-number state saved and restored, so a seed gives the same simulated populations whatever a census computes, and a run can be repeated later with a different summary. The companion study's simulations (100 replicate lineages of 25 demes of 100 diploids over 4,000 generations) used Wright–Fisher mating, parental migration and the matrix engine.

## 2.6 Other modules

The package also covers parentage and kinship (paternity(), parent\_finder(), bad\_parents(), genetic\_pedigree(), genetic\_relatedness()), two-generation pollen structure (genetic\_structure(mode = "PhiFT"); Smouse et al., 2001), spatial autocorrelation (genetic\_autocorrelation()), Hardy–Weinberg and rarefaction tests (hwe.test(), rarefaction.test()), multilocus assignment (multilocus\_assignment()), interactive leaflet frequency maps (addAlleleFrequencies()), and format exports (to\_jgf(), to\_json(), to\_genepop(), to\_structure()). Every workflow starts from the same input: a data frame with one row per individual, one or more locus columns, and optional stratum and coordinate (Longitude, Latitude) columns.

## 2.7 Evaluation

==I evaluated the release in five ways. All scripts, inputs and outputs are in the repository listed under Data Accessibility; every analysis used gstudio 1.17.0 in R 4.6.0 on an Apple M4 Max (36 GB RAM, macOS).==

==*Estimators (E1).* I compared genetic\_diversity() and genetic\_structure() with mmod (Winter, 2012) and hierfstat (Goudet, 2005) on four data sets: the *Araptus attenuatus* genotypes distributed with gstudio (arapat; 363 individuals, 39 sites, eight codominant loci with missing data), by site and by lineage; the gravity data set (2,500 individuals, 25 populations, 20 biallelic loci, no missing data); and a simulated panel of 25 stepping-stone demes of 20 diploids at 1,000 biallelic loci with 5% of genotypes missing at random. Genotypes were passed to both packages as adegenet genind objects (Jombart, 2008). Allele counts, observed and expected heterozygosity, F~IS~, H~S~, H~T~, G~ST~, G′~ST~, D~est~ and F~ST~ were compared per stratum and locus, per locus and multilocus. Where the packages define a statistic differently, I also recomputed the other package's value from gstudio's own allele frequencies under that package's definition, which separates differences in definition from differences in computation.==

==*Population Graphs (E2).* I listed the graph functions exported by the last release of the separate popgraph package and by gstudio 1.17.0, and ran one continuous workflow on arapat from the locus data frame: a decorated Population Graph, bootstrap edge support (999 resamples), isolation by distance against isolation by graph distance, edge contortion, topological congruence between graphs built from complementary halves of the loci (all 35 ways of splitting the eight loci into two sets of four), and export to simple features and GeoJSON.==

==*Simulator (E3).* I checked simulate\_pop() against three expectations under each mating rule, migration model and engine: the loss of heterozygosity in 40 isolated demes of 50 diploids over 100 generations (Wright, 1931); equilibrium F~ST~ in a finite island model of 20 demes of 50 at 0.5–4 migrants per deme per generation, against the exact finite-island recursion (10 replicates, each averaging 10 censuses taken every 20 generations after 300 generations); and the time per generation for 25 demes of 100 diploids at 20 loci.==

==*Scaling (E4).* I timed graph construction, the gravity field, both directional tests and the design-matched null on simulated stepping-stone data with 10, 25 and 50 populations of 20 individuals and 20, 100, 500, 1,000 and 5,000 biallelic loci, on one core with one BLAS thread (median of three runs where time allowed; the design-matched null was timed on 19 null data sets and not run where a smaller panel had already taken more than 600 s).==

==*Worked example (E5).* I analyzed arapat as a user would: locus summaries by lineage, a Population Graph of all 39 sites, its diagnostics, and a descriptive gravity field.==

# 3 Results

## 3.1 Agreement with existing estimators

==Where gstudio and the other package define a statistic the same way, the values agreed to rounding error in all four data sets (largest absolute difference 5 × 10⁻¹³; Table 2): allele counts and observed heterozygosity against hierfstat, and H~S~, H~T~, G~ST~ and D~est~, per locus and multilocus, against mmod. The remaining differences follow from definitions. hierfstat's statistics include Nei's (1987) corrections for sample size and observed heterozygosity, so its H~S~ per stratum differed from gstudio's expected heterozygosity by up to 0.03 (more at sites with one or two genotyped beetles), its F~IS~ by up to 0.14, and its F~ST~ from gstudio's G~ST~ by up to 0.027. mmod's Gst\_Hedrick() returns the G″~ST~ of Meirmans & Hedrick (2011), not Hedrick's (2005) G′~ST~ (up to 0.064 apart). mmod sets D~est~ = 0 at monomorphic loci, where gstudio returns NA, which lowers mmod's harmonic mean over loci (by 0.022 for the SNP panel). In every case, the other package's formula applied to gstudio's allele frequencies reproduced its values to rounding error. gstudio's Fst mode, which also uses Nei's (1987) terms, matched hierfstat in every data set but arapat by site (up to 0.11), because gstudio leaves out strata with fewer than three genotypes at a locus.==

## 3.2 Integration and additional Population Graph analyses

==gstudio 1.17.0 exports 45 functions for Population Graphs and genetic gravity. Twenty-four were carried over from the separate popgraph package, 15 of them from its last CRAN release (1.4) and nine from later releases on GitHub (to 1.6.1); one was renamed; and 20 are new: nine for genetic gravity, four for study design, two for isolation by graph distance, three for display, and one each for construction and export (Table 3). Nine popgraph functions were not carried over, mostly ggplot2 geoms and sp exports whose roles are now taken by plot() and the sf exports.==

==On arapat, one data frame carried the analysis from genotypes to a map (Figure 4). The decorated graph had 39 nodes and 71 edges in four components, with site coordinates and lineage attached to the nodes. Bootstrap support (999 resamples of individuals within sites, 23 s) had a median of 0.69 (range 0.27–1.00): 51 edges appeared in at least half of the bootstrap graphs and 13 in at least 95%, and the four edges joining Peninsula and Cape sites had support of 0.36, 0.56, 0.74 and 0.90. Across all sites, isolation by distance (Nei's distance against great-circle distance; Mantel r = 0.56, p = 0.001, 741 pairs) and isolation by graph distance (cGD; r = 0.55, p = 0.001, 340 connected pairs) were of similar strength. Within the Peninsula lineage (27 sites with at least four peninsular beetles), isolation by distance was strong (r = 0.72, p = 0.001, 351 pairs) and isolation by graph distance weak (r = 0.18, p = 0.081, 129 pairs). edge\_contortion() compared each edge's cGD with the cGD expected at its length under the graph's isolation by graph distance (cGD = 6.33 + 0.050 km), centred on the graph's edges so that 0 marks a typical edge. Six edges were compressed and one extended, with 95% bootstrap intervals (999 resamples) excluding zero; the other 64 spanned zero. Four of the compressed edges were where lineages meet: the two Mainland edges, including the most compressed, between sites 102 and 32 (contortion 1.44, interval 0.90–2.39), and two of the four Peninsula–Cape edges. The one extended edge, between Peninsula sites 153 and 58 (228 km, contortion −1.66), had full bootstrap support. The size of contortion was unrelated to bootstrap support (Spearman ρ = −0.05). Comparing each edge instead with the graph-wide ratio of cGD to km (mode = "graph") mostly sorted edges by length (Spearman ρ with km −0.89, against −0.60 for the comparison with isolation by graph distance). Graphs built from complementary halves of the loci shared a median of 29 edges (range 21–40) against about 7 expected by chance, and both the overlap and the correlation of their cGD (median r = 0.72) were significant in all 35 splits. The graph exported to simple features and GeoJSON as 39 points and 71 lines with their edge weights and read back unchanged.==

## 3.3 Simulator checks and speed

In isolated demes, heterozygosity decayed at the rate expected for an effective size of N under Wright–Fisher mating (implied 50.7–51.0 for N = 50) and of 2N − 1 under equal family sizes (97.7–98.6 against 99), with both engines (Figure 3A). In a finite island model, Wright–Fisher mating with parental migration, the setting of the companion study, reproduced the exact equilibrium F~ST~ at every migration rate (mean ratio 1.00; Figure 3B). With individual migration or equal family sizes F~ST~ ran 8–26% above the expectation, more so as migration rose, although the realized migration rate stayed within 6% of the nominal rate in every combination. The matrix engine took 0.0018 s per generation for 25 demes of 100 diploids at 20 loci, against 0.071–0.076 s for the locus-column engine, about 40 times faster, and built a Population Graph from a census in 0.019 s against 0.55 s (Figure 3C).

## 3.4 Scaling

==Once a graph exists, the gravity analyses are fast and do not depend on the number of loci (Figure 5): gravity\_field() and ibgd(mode = "dcGD") took about 0.005 s and source\_sink\_test() with 999 randomizations 0.02–0.1 s at every size. Building the graph grew almost linearly with the number of loci (slope about 1.1 on log–log axes), from 0.04 s for 10 populations at 20 loci to 16 s for 50 populations at 1,000 loci and 99 s at 5,000. The design-matched null is the bottleneck. Each null data set took 0.5–0.8 s at 20 loci and 25–46 s at 1,000 loci, growing linearly with loci, so a 999-replicate null for 1,000 SNPs would take 7–13 hours on one core; with 10 populations, 5,000 loci took about 2 minutes per data set. As loci were added, the simulated stepping-stone graphs thinned toward the K − 1 edges of the stepping stone itself.==

## 3.5 Worked example: *Araptus attenuatus*

The arapat data set holds 363 beetles from 39 sites genotyped at eight codominant loci, with missing data at six loci. The beetles fall into three lineages (Cape: 75 beetles, 14 sites; Mainland: 36 beetles, 3 sites; Peninsula: 252 beetles, 34 sites), whose mtDNA divergence supports alternate species designations, and individuals from different lineages co-occur at 12 sites (Garrick et al., 2013). ==Box 2 gives the code for the analyses below.==

==*Diversity and differentiation.*== Peninsula had the highest mean diversity (4.88 alleles, H~E~ = 0.494) and Cape the lowest (2.63 alleles, H~E~ = 0.235, one monomorphic locus). F~IS~ was positive in every lineage (0.30–0.52), reflecting substructure pooled within lineages (Table 4). Differentiation among lineages was marked (multilocus G~ST~ = 0.38, p = 0.001; pairwise G~ST~ 0.25–0.38; Peninsula among-site G~ST~ = 0.43), and the standardized measures were higher still (G′~ST~ = 0.72, D~est~ = 0.54). The gap was widest at diverse loci such as MP20 (H~E~ = 0.62, G~ST~ = 0.28, G′~ST~ = 0.99, D~est~ = 0.99) and AML (H~E~ = 0.60, G~ST~ = 0.30, G′~ST~ = 0.98, D~est~ = 0.97) and narrowest at the low-diversity ZMP (H~E~ = 0.17, G~ST~ = 0.16, G′~ST~ = 0.20), ==because within-population diversity caps G~ST~ (Hedrick, 2005; Jost, 2008). The estimator should follow the question, and G~ST~ is best reported beside a standardized measure (Meirmans & Hedrick, 2011; Whitlock, 2011).==

==*Graph topology and diagnostics.*== The 39-site Population Graph had 71 edges in four components: Mainland, northern Peninsula, southern Peninsula–Cape, and a Cape dyad (Figure 1). Only 4 edges cross lineages, and conditional genetic distance tracks geography (cGD–distance Spearman ρ = 0.51 across 340 connected pairs). popgraph\_diagnostics() reported thin sampling per site (4–19 beetles, median 10; median n·H~S~ = 3.3, with 38 of 39 sites below 5), four components that require within-component testing, eight polymorphic loci, and a degree share of 0.38 at γ = ½.

==*Descriptive gravity field.*== ==On the full graph==, the local-mean bandwidth (γ = 1; degree share 0.80, cor(*S*, k) = 0.67) and the degree-neutral bandwidth (γ = ½; degree share 0.38, cor(*S*, k) = 0.50) retained the broad rank order of *S* (ρ = 0.91) but reversed 11 of the 71 edge orientations (Figure 2). The field places higher scores at central peninsular sites and lower scores to the south. This view is exploratory. A directional claim needs a within-component test against an *a priori* hypothesis, calibrated with popgraph\_null(), which the companion study provides.

==**Box 2. The worked example in R.**==

```r
library(gstudio)
library(dplyr)
data(arapat)
arapat |>
  group_by(Species) |>
  genetic_diversity(mode = c("A", "Ae", "He", "Ho", "Fis"))
arapat |> genetic_structure(stratum = "Species", mode = "Dest")
graph <- population_graph(arapat, stratum = "Population", decorate = TRUE)
plot(graph, layout = strata_coordinates(arapat))
popgraph_diagnostics(arapat, graph = graph)
field <- gravity_field(graph, gamma = c(1, 0.5))
plot(field, layout = strata_coordinates(arapat))
```

# 4 Discussion

==Merging Population Graphs into gstudio's data model changes what an analysis looks like more than what any single function computes. A study can now run from genotypes to diversity and structure, to a graph with its site attributes, to isolation and congruence tests and a map, without leaving one data frame or rebuilding attributes by hand. On arapat, that path ran from bootstrap support for each edge, through isolation tests and contortion, to a GeoJSON file, and showed which parts of the topology are robust: most edges were supported by both the bootstrap and independent halves of the loci, while the four edges between lineages varied widely in support. The estimators agree with established packages wherever definitions coincide, and where they do not, the difference is one of definition that the user can see and choose, so moving to the integrated workflow does not change the numbers a user would report.==

==Genetic gravity adds a question the earlier tools could not ask. Its use carries three cautions, set out in the companion paper. Direction is read most reliably at the level of populations, from the source–sink scores and their surface, not from single edges. The degree share should be reported with every gravity field, because a large share means the scores mostly restate which sites are hubs, as in the arapat field at the local mean. And the directional isolation comparison needs a cutoff calibrated for the study's own sites, sample sizes and loci, which popgraph\_null() provides; the uncalibrated rule ΔR² > 0 fires too often in small or thinly sampled graphs.==

==The simulator now asks the user to choose the mating rule because that choice sets the rate of drift, and an implicit rule hides the effective size of every simulated deme. Wright–Fisher mating with offspring (parental) dispersal matched both the decay of heterozygosity and the exact island equilibrium, so it is the setting to use when simulated data must match standard theory, as for checking a method. Moving whole adults in random numbers, or giving every adult the same family size, changes the realized drift–migration balance, and F~ST~ then runs above the island expectation even though the realized migration rate is correct. These are legitimate models of different biology, but they are not the island model. The matrix engine and the census hooks make long, replicated runs practical: the companion study's 100 lineages of 4,000 generations kept only the per-census summaries and can be regenerated exactly from their seeds.==

*Comparison with existing software.* Several R packages overlap with parts of gstudio. adegenet (Jombart, 2008) and poppr (Kamvar et al., 2014) use S4 objects for multivariate and clonal analyses instead of data frames; hierfstat (Goudet, 2005) computes hierarchical F-statistics; mmod (Winter, 2012) computes standardized differentiation statistics; diveRsity (Keenan et al., 2013) estimates directional relative migration with divMigrate (Sundqvist et al., 2016); graph4lg (Savary et al., 2021) builds and compares many kinds of landscape-genetic graphs, including a conditional-independence graph; and tidypopgen (Carter et al., 2026) provides a tidy interface for biallelic SNPs. gstudio differs in combining multi-marker locus data in ordinary data frames, Population Graphs with their diagnostics, cGD and GIS export, a forward-time simulator on the same data structures, and genetic gravity with degree-share diagnostics and design-matched calibration.

*Limitations.* gstudio is written in R without compiled code, which keeps it portable but limits speed on large panels: graph construction remained practical at 5,000 SNPs, but a full design-matched null for 1,000 SNPs could take longer, depending on the machine.  Such nulls should be run in parallel (popgraph\_null() has a cores argument) or with fewer replicates for a first look. The genotype-matrix route is the place to extend. Some tests (for example, the exact Hardy–Weinberg test) are implemented for diploids only. Genetic gravity has been evaluated on one-dimensional stepping-stone simulations and one empirical system; two-dimensional landscapes remain to be tested.

# Acknowledgements

==[People to thank; funding source and grant number.]==

# References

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

==Nei, M. (1987). *Molecular evolutionary genetics*. Columbia University Press.==

==Nei, M., & Chesser, R. K. (1983). Estimation of fixation indices and gene diversities. *Annals of Human Genetics*, 47, 253–259.==

Pebesma, E. (2018). Simple features for R: standardized support for spatial vector data. The R Journal, 10, 439–446.

Savary, P., Foltête, J.-C., Moal, H., Vuidel, G., & Garnier, S. (2021). graph4lg: a package for constructing and analyzing graphs for landscape genetics in R. Methods in Ecology and Evolution, 12, 539–547. https\://doi.org/10.1111/2041-210X.13530

Smouse, P. E., Dyer, R. J., Westfall, R. D., & Sork, V. L. (2001). Two-generation analysis of pollen flow across a landscape I: male gamete heterogeneity among females. Evolution, 55, 260–271.

Sundqvist, L., Keenan, K., Zackrisson, M., Prodöhl, P., & Kleinhans, D. (2016). Directional genetic differentiation and relative migration. Ecology and Evolution, 6, 3461–3475.

Wagner, H. H., & Dray, S. (2015). Generating spatially constrained null models for irregularly spaced data using Moran spectral randomization methods. Methods in Ecology and Evolution, 6, 1169–1178.

Whitlock, M. C. (2011). G′\_ST and D do not replace F\_ST. Molecular Ecology, 20, 1083–1091. https\://doi.org/10.1111/j.1365-294X.2010.04996.x

Winter, D. J. (2012). MMOD: an R library for the calculation of population differentiation statistics. Molecular Ecology Resources, 12, 1158–1160.

==Wright, S. (1931). Evolution in Mendelian populations. Genetics, 16, 97–159.==

# Data Accessibility and Benefit-Sharing

## Data Accessibility Statement

==The gstudio source code is on GitHub (https://github.com/dyerlab/gstudio), where development continues; version 1.17.0 is archived on Zenodo ([DOI at tagging]), and the documentation, vignettes and online book are at https://dyerlab.github.io/gstudio/. The scripts, inputs and outputs for every number, table and figure in this paper are in the computer\_note/ folder of https://github.com/dyerlab/Genetic\_Gravity (archived on Zenodo, [DOI at tagging]). The *Araptus attenuatus* genotypes (Garrick et al., 2013) are distributed with gstudio as the arapat data set.==

## Benefit-Sharing Statement

==Benefits from this research accrue from the open sharing of the software, data and results described above. [Check the permits and collaborators reported by Garrick et al. (2013) for the Mexican samples before submission.]==

# Author Contributions

==R.J.D. designed and wrote the software, performed the analyses and wrote the paper.==

# Use of AI tools

==[Statement required by Wiley policy; wording to be decided by the author.]==

# Conflict of Interest

The author declares no conflicts of interest.

# Tables

**Table 1\.** Main functions of gstudio 1.17.0, by task. Estimators are chosen with mode \=.

| Task                      | Functions                                                    | Estimators or output                                         |
|---------------------------|--------------------------------------------------------------|--------------------------------------------------------------|
| Data                      | locus(), as.locus(), read\_population(), write\_population(), column\_class(), frequencies() | codominant, two-column, SNP, AFLP and allozyme input; GENEPOP and STRUCTURE import/export; CDPOP import |
| Diversity                 | genetic\_diversity()                                         | A, Ae, A95, He, Ho, Hi, Hes, Hos, Ht, Fis, Pe, Sh, Pex, Dm   |
| Structure                 | genetic\_structure()                                         | Gst (Nei, 1973), Gst′ (Hedrick, 2005), Dest (Jost, 2008), Fst, PhiST, PhiFT (Smouse et al., 2001); pairwise and permutation tests |
| Distance                  | genetic\_distance(), dcgd(), strata\_distance(), centroid\_distance() | AMOVA, Bray, Bruvo, Nei, Dps, Euclidean, Jaccard, cGD, dcGD  |
| Relatedness and parentage | genetic\_relatedness(), paternity(), parent\_finder(), bad\_parents(), genetic\_pedigree() | pairwise relatedness; paternity; pedigree inbreeding and kinship |
| Population Graphs         | population\_graph(), popgraph(), decorate\_graph(), ibgd(), plot(), animate\_popgraphs(), congruence\_topology(), test\_congruence(), gravity\_congruence(), permute\_popgraph(), edge\_contortion() | popgraph/igraph object; isolation by graph distance (htest); graph congruence, edge support, and contortion |
| Genetic gravity           | source\_sink\_scores(), gravity\_field(), gravity\_edges(), gravity\_surface(), dcgd(), source\_sink\_test(), msr\_null(), ibgd(mode \= "dcGD") | gravity and source–sink score; directed dcGD graph; gradient test and directional isolation comparison (htest); source–sink surfaces |
| Study design              | popgraph\_diagnostics(), popgraph\_null(), tune\_Ne(), locus\_subsample\_null(), optimal\_sampling() | sampling checklist; information-loss null; design-matched null distributions, cutoffs and p-values |
| Spatial and export        | strata\_coordinates(), to\_sf(), to\_geojson(), to\_kml(), to\_jgf(), to\_json(), to\_genepop(), to\_structure(), addAlleleFrequencies() | sf objects; GIS, JSON/JGF, and population-genetics formats; leaflet maps |
| Isolation and tests       | genetic\_isolation(), genetic\_autocorrelation(), hwe.test(), rarefaction.test(), multilocus\_assignment() | isolation by distance (IBD, IBGD, dcGD); autocorrelation; Hardy–Weinberg, rarefaction, and assignment |
| Simulation                | make\_population(), make\_populations(), make\_loci(), migration\_matrix(), migration\_event(), mutation\_model(), mutate\_loci(), mixed\_mating(), migrate(), mate(), simulate\_pop(), ==as\_genotype\_matrix(),== wf\_frequencies(), wf\_genotypes() | forward-time, individual-based and Wright–Fisher datasets under island, stepping-stone, directional and distance-based migration==; Wright–Fisher, equal-family or user-defined mating; data-frame and matrix engines; census hooks== |

**Table 2\.** ==Agreement of gstudio 1.17.0 with hierfstat 0.5.11 and mmod 1.3.3: largest absolute difference over all strata and loci compared, in four data sets (arapat by site and by lineage; gravity; a simulated panel of 1,000 SNPs with 5% missing genotypes). Same definition: both packages compute the statistic the same way. Different definition: the last column gives the difference after the other package's formula is applied to gstudio's own allele frequencies.==

| Statistic | Reference function | Definition | Largest difference: sites / lineages / gravity / SNP panel | After applying the reference formula |
| :---- | :---- | :---- | :---: | :---: |
| Alleles per stratum | hierfstat nb.alleles() | same | 0 / 0 / 0 / 0 | — |
| H~O~ per stratum | hierfstat basic.stats() | same | ≤ 5 × 10⁻¹³ in all | — |
| H~S~, H~T~ per locus (Nei & Chesser, 1983) | mmod diff\_stats() | same | ≤ 4 × 10⁻¹⁶ in all | — |
| G~ST~ per locus and multilocus | mmod diff\_stats() | same | ≤ 1 × 10⁻¹⁵ in all | — |
| D~est~ per locus† and from mean H~S~, H~T~ | mmod diff\_stats(), D\_Jost() | same | ≤ 1 × 10⁻¹⁵ in all | — |
| D~est~, harmonic mean over loci | mmod D\_Jost() | mmod counts D = 0 at monomorphic loci | 2 × 10⁻¹⁶ / 2 × 10⁻¹⁶ / 7 × 10⁻⁴ / 0.022 | 0 (polymorphic loci) |
| H~E~ vs H~S~ per stratum | hierfstat basic.stats() | Nei (1987) corrections | 0.50‡ / 0.023 / 0.003 / 0.027 | ≤ 5 × 10⁻¹³ |
| F~IS~ per stratum | hierfstat basic.stats() | 1 − H~O~/H~E~ vs 1 − H~O~/H~S~ (Nei, 1987) | 0.14 / 0.017 / 0.005 / 0.038 | ≤ 5 × 10⁻¹³ |
| G~ST~ vs F~ST~ per locus | hierfstat basic.stats() | Nei (1987) corrections | 0.027 / 0.004 / 5 × 10⁻⁴ / 0.007 | ≤ 6 × 10⁻¹³ |
| G′~ST~ (Hedrick, 2005) vs G″~ST~ | mmod Gst\_Hedrick() | G″~ST~ of Meirmans & Hedrick (2011) | 0.005 / 0.064 / 0.010 / 0.009 | ≤ 2 × 10⁻¹⁵ |
| F~ST~ mode vs F~ST~ per locus | hierfstat basic.stats() | same formula; gstudio drops strata with < 3 genotypes at a locus | 0.11 / 5 × 10⁻¹³ / 7 × 10⁻¹³ / 5 × 10⁻¹³ | — |

==† Monomorphic loci: NA in gstudio, 0 in mmod. ‡ Sites with one or two genotyped beetles.==

**Table 3\.** ==Population Graph and genetic gravity functions in gstudio 1.17.0 that were not in the separate popgraph package (last CRAN release 1.4; last GitHub release 1.6.1), by task. Twenty-four further functions were carried over and one renamed (read.popgraph() → read\_popgraph()).==

| Task | New functions |
| :---- | :---- |
| Construction | population\_graph() |
| Genetic gravity | neighbourhood\_weights(), gravity\_edges(), source\_sink\_scores(), gravity\_field(), gravity\_surface(), dcgd(), source\_sink\_test(), msr\_null(), gravity\_congruence() |
| Isolation by graph distance | ibgd(), genetic\_isolation() |
| Study design | popgraph\_diagnostics(), popgraph\_null(), tune\_Ne(), locus\_subsample\_null() |
| Display | plot.popgraph(), plot\_nodes(), animate\_popgraphs() |
| Export | to\_jgf() |

**Table 4\.** Genetic diversity of the three *Araptus attenuatus* lineages: sites, beetles (N), polymorphic loci of eight, and means over loci of the number of alleles (A), effective number of alleles (Ae), expected (HE) and observed (HO) heterozygosity; FIS \= 1 − HO/HE from the means. From genetic\_diversity() on the data grouped by lineage. ==Lineages co-occur at 12 sites, so the Sites column sums to 51 for the 39 sampled sites.==

| Lineage | Sites | N | Polymorphic | A | Ae | HE | HO | FIS |
| :---- | ----: | ----: | ----: | ----: | ----: | ----: | ----: | ----: |
| Cape | 14 | 75 | 7 | 2.63 | 1.39 | 0.235 | 0.112 | 0.522 |
| Mainland | 3 | 36 | 8 | 3.63 | 1.98 | 0.361 | 0.254 | 0.295 |
| Peninsula | 34 | 252 | 8 | 4.88 | 2.21 | 0.494 | 0.273 | 0.447 |

# Figures

![](media/fig1-popgraph-arapat.png)

**Figure 1\.** Population Graph of 39 *Araptus attenuatus* sites drawn at their geographic coordinates with plot(). Node color is the lineage of the majority of beetles at the site; node size is within-site genetic variance (Dyer & Nason, 2004). Edges join sites that remain genetically dependent conditional on all other sites. The graph has four components: the Mainland sites, nine northern peninsular sites, a southern component of peninsular and Cape sites, and a Cape dyad.

![](media/fig2-gravity-field-arapat.png)

**Figure 2\.** Gravity field of the Population Graph in Figure 1 at the local mean (γ \= 1, left) and the degree-neutral bandwidth (γ \= 1/2, right). The surface interpolates the source–sink score, S, within each component (red, sources; blue, sinks). Arrows on the graph edges point from source to sink. The degree share and the correlation of S with node degree, k, are printed above each panel: at γ \= 1, the field largely restates the graph’s topology, and at γ \= 1/2, about two-fifths of the variance in edge asymmetries is still set by degree.

![](media/fig3-simulator-checks.png)

**Figure 3\.** ==Checks of the forward-time simulator in gstudio 1.17.0 (simulate\_pop()) against population-genetic expectations, and its speed. (A) Loss of heterozygosity in 40 isolated demes of N = 50 diploids at 20 biallelic loci starting at p = 0.5: the ratio H\_t/H\_0 over 100 generations (means of 10 replicates) under Wright–Fisher mating and equal family sizes, for the data-frame (circles) and matrix (triangles) engines. Lines, Wright's (1931) expectation for an effective size of N (solid) and 2N − 1 (dashed). (B) Equilibrium F\_ST in a finite island model of 20 demes of N = 50 at 0.5–4 migrants per deme per generation, relative to the exact finite-island recursion with effective size N (Wright–Fisher) or 2N − 1 (equal family sizes); means of 10 replicates, each averaging 10 censuses taken every 20 generations after 300 generations, ± 2 SE. Colors, migration of adults before mating (individual) or of offspring after mating (parental); shapes, engine; dashed line, agreement. (C) Time on one core for 25 demes of 100 diploids at 20 loci with stepping-stone migration (m = 0.025 each way): seconds per generation under each migration model, and seconds to build one Population Graph from a census, for each engine (medians of 5 runs).==

![](media/fig4-graph-workflow-arapat.png)

==**Figure 4\.** One workflow on the *Araptus attenuatus* data. (A) The Population Graph of 39 sites at their coordinates, node color by lineage; edge width shows bootstrap support (999 resamples of individuals within sites) and edge color shows contortion against the graph's isolation by graph distance (red compressed, blue extended), solid where its 95% bootstrap interval excludes zero and dashed where it spans zero. (B) Isolation by distance (Nei's distance, top; 741 pairs) and by graph distance (cGD, bottom; 340 connected pairs) against great-circle distance, with least-squares lines.==

![](media/fig5-scaling.png)

==**Figure 5\.** Run time (seconds, log scale) of five functions against the number of biallelic loci for 10, 25 and 50 populations of 20 individuals simulated on a stepping stone; one core and one BLAS thread on an Apple M4 Max. source\_sink\_test() used 999 Moran spectral randomizations and popgraph\_null() 19 null data sets; popgraph\_null() was not run at 5,000 loci for 25 and 50 populations. Points are medians of three runs where time allowed.==
