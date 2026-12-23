# Supplementary Materials

**Genetic Gravity: Extracting the Direction of Gene Flow from Population Graphs**

Rodney J. Dyer

These Supplementary Materials hold the derivations, simulation details, and full results behind the main text. Items cited without "(main text)" are in this document. Terms follow the main text: a *lineage* is one of 50 independent *burn-in* histories, each continued under every forward scenario; a *census* is the Population Graph from one saved generation of a lineage; a *phase core* is the middle half of a lineage's *ascent*, *plateau* or *decay* phase; and the *informative horizon* marks the onset of *decay*. Unless stated otherwise, analyses use the degree-neutral bandwidth ($\gamma=\tfrac{1}{2}$).

- S1. Notation
- S2. The model: Markov properties, the asymmetry, the topological floor, the source–sink score, identities, source–sink surfaces
- S3. Simulations and phases: design, trend fitting, phase boundaries, information loss, the *Symmetric* baseline
- S4. Directional signal under asymmetric migration
- S5. Source–sink gradient test: details, calibration, detection, rejected nulls
- S6. Directional isolation by graph distance: procedure, fits, error rates
- S7. Specificity and agreement of the two tests
- S8. Bandwidth: sensitivity and per-graph tuning
- S9. Comparison with `divMigrate`
- S10. Sampling intensity: power, false positives and design-specific calibration; checks on the *Araptus attenuatus* case study
- S11. Recommendations for practice
- S12. Scope and limitations

## S1. Notation

Populations are centroids in multivariate genetic space. The $K\times K$ Euclidean distance matrix $D$ is double-centered with $H=I-\frac{1}{K}\mathbf{1}\mathbf{1}^{T}$ to give the covariance matrix $C=-\frac{1}{2}HD^{2}H$ (Gower, 1966; Dyer et al., 2004). An edge $e_{ij}$ is retained when its partial correlation (from $C^{-1}$) is significant, marking a dependency between $i$ and $j$ that intermediate populations cannot explain (Dyer & Nason, 2004). $N(i)$ is the neighbor set of node $i$ and $k_{i}=|N(i)|$ its degree. Symbols are listed in Table S1.

**Table S1.** Mathematical notation used throughout.

| Symbol                        | Description                                                  |
|:-----------------------------:|--------------------------------------------------------------|
|  $K$                          | Number of populations (strata)                               |
|  $N$                          | Census number of diploid individuals in a deme (simulations) or population |
| $N_e$                         | Size parameter of the Wright–Fisher generator used for the design-matched nulls: the number of diploids whose $2N_e$ gene copies are drawn each generation. Used only for those nulls and for the island-model expression $F_{ST}\approx1/(4N_em+1)$ |
| $m$                           | Per-generation migration rate; on the stepping stone, the fraction of a deme's individuals moving to a given neighbor. Migrants per deme per generation are $N\times m$, with census $N$ |
| $L$                           | Number of loci                                               |
| $D$                           | $K\times K$ matrix of inter-centroid Euclidean distances in genetic space |
| $C$                           | Double-centered covariance matrix derived from $D$           |
| $H$                           | Idempotent centering operator  $I-\frac{1}{K}\mathbf{1}\mathbf{1}^{T}$ |
| $G=\{V,E\}$                   | Population Graph with vertex set $V$ and edge set $E$        |
| $N(i)$                        | Neighbor set of node $i$ in $G$                              |
| $k_{i}$                       | Topological degree of node $i$                               |
| $e_{ij}$                      | Symmetric edge weight between populations $i$ and $j$        |
| $b_{i}$                       | Local genetic-gravity bandwidth of the node $i$              |
| $w_{j\mid i}$                 | Neighborhood weight: $j$'s weight in $i$'s neighborhood (a Gaussian stochastic-neighbor-embedding conditional probability) |
| $\Delta_{i\rightarrow j}$     | Gravity asymmetry along an edge, $w_{i\mid j}-w_{j\mid i}$; positive when $i$ is the source and $j$ the sink |
| $\Delta^{0}_{i\rightarrow j}$ | Topological (no-direction-limit) component of $\Delta_{i\rightarrow j}$, $1/k_{j}-1/k_{i}$ |
| $g_{i}$                       | Gravity of population $i$, $\sum_{j\in N(i)} w_{i\mid j}$ (total weight $i$ holds in its neighbors' neighborhoods) |
| $g_{i}-1$                     | Source–sink balance of population $i$ ($>0$ source, $<0$ sink); sums to zero over the graph because $\sum_i g_i=K$ |
| $S_{i}$                       | Source-sink score: population scores whose pairwise differences best reproduce the gravity asymmetries, $S_{i}-S_{j}\approx\Delta_{i\rightarrow j}$; high $S$ = source |
| $n_{i}$                       | Orientation imbalance of population $i$: the number of its edges on which it is the upstream endpoint minus the number on which it is the downstream endpoint; the part of $\|E\|\bar{\Delta}$ reproduced by $S$ equals $\sum_i S_i n_i$ |
| $\bar{\Delta}$                | Mean gravity asymmetry over all retained edges, each written with $i$ upstream of $j$ along the hypothesized axis of flow, $\|E\|^{-1}\sum\limits_{(i,j)\in E}^{}\Delta_{i\rightarrow j}$; requires an axis, so it is used descriptively in the simulations only |
| $p_{ij}$                      | Directional conditional genetic distance (dcGD), $e_{ij}\,w_{j\mid i}/(w_{j\mid i}+w_{i\mid j})$; shorter in the direction of gene flow |
| $\bar{C}_D$                   | Mean degree centrality of the Population Graph, averaged over nodes |
| $s_{i}$                       | Strength (weighted degree) of node $i$, $\sum_{j\in N(i)}e_{ij}$ |
| $\gamma$                      | Bandwidth multiplier, $b_i=\gamma s_i/k_i$; $\tfrac{1}{2}$ degree-neutral, $1$ local mean |
| Degree share                  | $R^2$ of $\Delta_{i\rightarrow j}$ on $\Delta^{0}_{i\rightarrow j}$: the share of the index set by node degree |
| $Nm$                          | `divMigrate`'s relative migration statistic (Alcalá et al., 2014; Sundqvist et al., 2016); an estimate from differentiation, not the product $N\times m$ |
| $D_G$                         | Graph diameter: longest shortest-path distance between any two nodes in the Population Graph |

## S2. The model

### S2.1 Markov properties of Population Graphs

A Population Graph is a Markov independence graph, and three of its properties (*global*, *pairwise*, and *local*) are salient to deriving direction from the topology. The *global* property states that populations joined by an edge ($A\leftrightarrow B$) are not genetically independent, whether through ongoing gene flow or recent common ancestry; once gene flow stops, drift and other processes move them toward independence. Populations joined only through others (e.g., $A\leftrightarrow B\leftrightarrow C$) are conditionally independent, $P(A,C\mid B)=P(A\mid B)P(C\mid B)$. Under the *pairwise* property, two non-adjacent populations are independent given *all* other populations, and each edge depends on all the data simultaneously, and adding or removing a population requires re-estimating the whole topology. That is what separates a Population Graph from pairwise estimators of structure: subsets of locales cannot be treated as independent units. Under the *local* Markov property (an extension of the *pairwise* property), each population is independent of the rest given its neighbors. An edge therefore records a direct relationship between two populations, given all sampled data.

### S2.2 Reading asymmetry, $w_{j\mid i}$

Each edge is read from both ends: $w_{j\mid i}$ from $i$'s neighborhood with bandwidth $b_i$, and $w_{i\mid j}$ from $j$'s with $b_j$. The neighborhoods differ, so the weights differ, and their difference is the gravity asymmetry,
$$
\Delta_{i\rightarrow j} = w_{i\mid j}-w_{j\mid i},
$$
$i$'s pull on $j$ minus $j$'s pull on $i$. When it is positive, $i$ holds more weight in $j$'s neighborhood than $j$ holds in $i$'s, and $i$ reads as the source. The asymmetry comes from the neighborhoods, not the edge. The bandwidth $b_i$ is $i$'s native distance scale and $w_{j\mid i}$ measures how near the edge is on that scale, so one edge weight $e_{ij}$ can be near from $i$'s side (large $b_i$) and far from $j$'s (small $b_j$). Bandwidth contrast alone does not identify the source; direction is read from $\Delta_{i\rightarrow j}$.

### S2.3 Bandwidth is not degree

The parameter $\Delta_{i\rightarrow j}$ is a deterministic function of the graph topology. The question is whether it carries biological direction or only topological position. Topology contributes even under symmetric migration; its contribution is largest at low-degree nodes and independent of gene flow. Directional gene flow also contributes through neighborhood scale, though not in the expected direction. Under asymmetric migration the source, not the sink, more often carries the smaller bandwidth (57–59% of edges at peak asymmetry): as a source exports its structure, its neighbors come to resemble it, shortening its edges and narrowing its kernel. Separately, and even under symmetric migration, the endpoint with the larger bandwidth tends to read as the source ($\Delta_{i\rightarrow j}>0$ when $b_i>b_j$), because a flatter kernel spreads weight away from the nearest neighbor. That is a property of the kernel, not of gene flow. The two effects oppose each other, so neither bandwidth alone sets direction; their combination with the edge distances does.

The split can be written down. When node $i$'s neighbor distances are equal, $w_{j\mid i}=1/k_{i}$ and the asymmetry reduces to a term set by degree alone,
$$
\Delta_{i\rightarrow j}^{0} = \frac{1}{k_{j}}-\frac{1}{k_{i}} = \frac{k_{i}-k_{j}}{k_{i} k_{j}},
$$
which is zero when the endpoints share the same degree, grows with the imbalance and is largest at low-degree nodes; a leaf ($k_{i}=1$, so $w_{j\mid i}=1$) is the extreme case. Writing $\Delta_{i\rightarrow j}=\Delta_{i\rightarrow j}^{0}+\delta_{i\rightarrow j}$, direction lives entirely in $\delta_{i\rightarrow j}$. It arises when a node's neighbor distances are unequal and, secondarily, from $b_{i}\ne b_{j}$ (it is non-zero even with one shared bandwidth); importantly, $\Delta_{i\rightarrow j}^{0}$ does not change with migration. The floor is itself a difference of population values, $\Delta^{0}_{i\rightarrow j}=S^{0}_{i}-S^{0}_{j}$ with $S^{0}_{i}=-1/k_{i}$, under which hubs read as sources and leaves as sinks, the pattern $S$ shows under symmetric migration at the local mean (main text). Every scenario branches from the same *burn-in* topology, so the floor cancels in any contrast with the *Symmetric* null in the simulation results (an inference noted to be unattainable in real data sets); a degree artifact cannot separate scenarios that share exactly the same topology, and the simulations compare against that null rather than against zero.

### S2.4 Least-squares source–sink score

The source–sink score (main text) minimizes
$$
\sum_{(i,j)\in E}\left(\Delta_{i\rightarrow j}-(S_{i}-S_{j})\right)^{2}.
$$
Let $B$ be the $|E|\times K$ edge–population incidence matrix, with $+1$ for each edge's first population and $-1$ for its second. The order does not matter, because reversing an edge negates both its row of $B$ and its $\Delta$. The objective is $\lvert \Delta - BS \rvert^{2}$, with normal equations $B^{T}B\,S=B^{T} \Delta$. $B^{T}B$ is the unweighted graph Laplacian $L$ (degrees on the diagonal, $-1$ for each edge), and the $i^{th}$ entry of $B^{T} \Delta$ is $\sum_{j\in N(i)}\Delta_{i\rightarrow j}=g_i-1$, so
$$
S = L^{+}(\mathbf{g}-\mathbf{1}),
$$
where $L^{+}$ is the Moore–Penrose pseudoinverse. $L$ is singular, since adding a constant within a component changes no difference; the pseudoinverse centers each component at zero, so scores compare only within a component. Only 7 of 7,000 analyzed census graphs had more than one component. A fragmented empirical graph should be analyzed component by component, as in the *Araptus* case study.  The balance $g_i-1$ is the local signal, and $S$ is its integral over the topology, the potential whose local imbalance is the gravity balance. This is identical to the construction of HodgeRank, which recovers a global ranking from pairwise comparisons on a graph by projecting them onto gradient flows (Jiang et al., 2011).

What the fit leaves, $\Delta_{i\rightarrow j}-(S_i-S_j)$, is the *non-directional residual*: the circulating part of the asymmetries that no ordering of populations can reproduce, present where the graph has cycles. It is orthogonal to the fit, so the two shares of $\sum\Delta_{i\rightarrow j}^{2}$ add to one. At the degree-neutral bandwidth the residual holds a median 38% of $\sum\Delta_{i\rightarrow j}^{2}$ under *Symmetric* migration, 36–38% during *ascent*, 30–31% on the asymmetric *plateau* and 13% in *Redistributed* *decay* (censuses every 50 generations). The ordering therefore reproduces 60–70% of the edge-level variation, and more as direction builds. At the local mean the residual is a median 15–19% (*burn-in* 18.8%, *Symmetric* 19.1%, *Obstructed* 17.8%, *Redistributed* 14.7%; interquartile ranges within 8–23%), because the degree floor it carries is itself a difference of population values. On a tree, which has no cycles, the residual would be zero.

### S2.5 Identities

The identities in Table S2 were checked numerically, in the sign convention used throughout (higher = more of a source), on 20 census graphs: 10 *burn-in* graphs at generation 1999 and 10 *Redistributed* graphs at generation 2454.

**Table S2.** Identities of the neighborhood weights, gravity and source–sink score, with the largest absolute numerical error over the 20 graphs.

| Identity | Max. abs. error |
| :---- | :---: |
| Each population's neighborhood weights sum to one, $\sum_{j\in N(i)}w_{j\mid i}=1$ | $4\times10^{-16}$ |
| The source–sink balance is the sum of a population's edge asymmetries, $g_i-1=\sum_{j\in N(i)}\Delta_{i\rightarrow j}$ | $4\times10^{-16}$ |
| The balance sums to zero over the graph, $\sum_i(g_i-1)=0$ | $1\times10^{-15}$ |
| With one bandwidth $b$ shared by all populations, $\Delta_{i\rightarrow j}=K_{ij}\left(1/d_{j}-1/d_{i}\right)$, where $K_{ij}=\exp(-e_{ij}^{2}/2b^{2})$ and $d_{i}=\sum_{k\in N(i)}K_{ik}$ | $1\times10^{-16}$ |
| On a spanning tree the source–sink score reproduces every asymmetry (non-directional residual = 0) | $3\times10^{-15}$ |
| The part of $\|E\|\bar{\Delta}$ reproduced by $S$ equals $\sum_i S_i n_i$ | $7\times10^{-16}$ |

With one shared bandwidth, $w_{i\mid j}=K_{ij}/d_j$ and $w_{j\mid i}=K_{ij}/d_i$, so $i$ is the source for $j$ exactly when $d_i>d_j$, that is, when $i$'s neighbors are closer, more numerous, or both. Each asymmetry is then $K_{ij}$ times a difference of population values ($-1/d_i$ and $-1/d_j$), so an ordering weighted by $K_{ij}$ reproduces every asymmetry, and the unweighted fit that defines $S$ reproduces most of them. The telescoping identity follows from writing each edge upstream-first: summing $S_i-S_j$ over edges adds $S_i$ once for each edge on which $i$ is upstream and subtracts it once for each edge on which it is downstream.

### S2.6 Source–sink surfaces

In graph or geographic space, the surface is a Gaussian kernel-weighted (Nadaraya–Watson) average of the scores on a 140 × 140 grid spanning the populations, with a smoothing bandwidth of 1.2 times the median nearest-neighbor distance in that space. Because $S$ is centered within components, each cell draws only on the nearest component, and cells more than one bandwidth outside a component's convex hull are left empty. The smoother averages neighbors, so the surface at a population approximates its $S_i$ rather than reproducing it. Either the graph-space or the geographic version can be exported as a raster with gstudio.

## S3. Simulations and phases

### S3.1 Simulation design

The simulations are individual-based and were run with the forward-time simulator in gstudio (version 1.17.0). Each lineage tracks $K=25$ demes of $N=100$ diploid individuals (census size) on a one-dimensional stepping stone, scored at $L=20$ independently segregating, codominant, biallelic loci, intended to mimic the SNP panels now common in population and landscape genetic studies. Starting allele frequencies are random for each locus; generations are discrete; each generation every deme produces exactly $N$ offspring under a Wright–Fisher model without selfing; and there is no mutation, so only migration and drift act. Every lineage first runs a 2,000-generation *burn-in* of symmetric stepping-stone migration ($m_{i\rightarrow i+1}=m_{i\leftarrow i+1}=0.025$; pairs are ordered $(i,i{+}1)$ and the arrow gives forward or reverse flow) and then seven branches from its generation-2000 population (main text, Table 1). A census was taken every 25 generations: a Population Graph (Dyer & Nason, 2004), from which the neighborhood weights, asymmetries, source–sink scores, both tests, mean degree centrality ($\bar{C}_D$) and diameter ($D_G$) were recorded, together with $H_S$, $G_{ST}$ and the number of polymorphic loci per deme. All branches of a lineage share one random-number stream from generation 2000, and the census analyses do not alter it, so each lineage can be regenerated exactly from its seed. One hundred lineages were run: lineages 1–50 fixed the analysis settings and lineages 51–100 tested them.

### S3.2 Phase delineation

The goal was to separate simulation phases based on common population genetic parameters rather than on measures of Population Graph topology.

**End of *ascent*.** The $H_e$ gradient at each census is the slope of within-deme expected heterozygosity on deme index (interior demes 3–23), smoothed within each lineage by a penalized spline ($k=10$) over the 25-generation censuses of generations 2025–4000. *Ascent* ends when that gradient has completed 90% of its rise from the *burn-in* level (the mean over generations 1900–2000). A rise is counted as directional when it exceeds the 95th percentile of the rises in the symmetric ($m=0.025$) branch, as it did in 76 of 100 *Redistributed* and 69 of 100 *Obstructed* lineages. The rest were held in *ascent* until *decay*. Dating them from their own 90% points instead moves *plateau*-core rates by at most 4.5 percentage points but *ascent*-core rates by up to 21, because those points fall early and shrink the *ascent* cores to their first censuses.

**Onset of *decay*.** *Decay* begins when demes carry, on average, fewer than 4.5 polymorphic loci, the informative horizon of Figure S1 (Section S3.3). No symmetric ($m=0.025$) lineage crossed it (1 and 3 of 100 at 0.5 and 0.25 migrants per deme per generation, after generation 3475); every *Redistributed* lineage did (median generation 2875, IQR 2800–2981), and 98 of 100 *Obstructed* lineages did (3550, IQR 3400–3694).

**Phase cores and sensitivity.** The main-text summaries use each lineage's phase core (the middle half of the interval between its boundaries), a phase still running at generation 4000 (2 of 69 *Obstructed* *plateaus*), or for ones that ended when every locus fixed (54 *Redistributed* branches, median generation 3712) I used the middle half of what was observed. Cores sharpen the contrast between phases (*plateau* source–sink rejection 55% and 57%, against 49% and 52% over full phases; directional detection 86% and 83%, against 80%). Ending *ascent* at 80% or 95% of the rise moved estimates of the *plateau* by at most 4 percentage points. A horizon at 6 loci lowered *plateau* source–sink rejection by up to 6 points; at 8 the *plateau* shortened (median length 525 to 300 generations under *Redistributed* and 800 to 350 under *Obstructed* migration) and its rejection rate fell to 39% and 41%, with directional detection at 82% and 77%. Under every variant, every *plateau* lineage placed the sources upstream (median $r(S,x)$ −0.72 to −0.78), every *plateau* detection had a slope ratio below one, and every census flagged by both tests agreed on direction.

### S3.3 Information loss and the asymmetry signal

As lineages approach fixation, fewer loci stay polymorphic, and a graph built from fewer informative loci could show larger asymmetries for that reason alone. To separate the two, I rebuilt symmetric ($m=0.025$) graphs from random subsets of 2–12 polymorphic loci, giving the asymmetry expected from information content at each level of remaining polymorphism, and evaluated every *Redistributed* census against that reference (Figure S1). At the degree-neutral bandwidth the null $\overline{|\Delta_{i\rightarrow j}|}$ is 0.98 times the symmetric reference with 8–12 polymorphic loci per deme, 1.06 times with 6–8, 1.21 times with 4.5–6 and 1.47 times with 3.5–4.5, so information loss inflates the index by more than 10% below about 6.5 loci. The informative horizon at 4.5 loci therefore marks where most demes are fixed, not where inflation begins. *Plateau* cores sit at a median of 7–8 polymorphic loci per deme (IQR 6.5–9.2), where inflation is about 6%, and the phase conclusions hold with the horizon at 6 or 8 (Section S3.2). The signed asymmetry is not a product of information loss: between 4.5 and 12 loci, *Redistributed* $\bar{\Delta}$ lay above the null's 90% range in 82–94% of censuses. The same check applies to empirical data: rebuild the graph from random subsets of loci.

![](media/v2/fig-S1.png)

**Figure S1.** Directional signal against information loss ($\gamma=\tfrac{1}{2}$). Mean absolute (top) and signed (bottom) asymmetry for every *Redistributed* census with a Population Graph (points; 7,298 censuses, generations 2025–4000, 100 lineages) against the mean number of loci polymorphic within demes. Line and band: median and 90% range of the same quantities for *Symmetric* ($m=0.025$) graphs rebuilt from random subsets of 2–12 metapopulation-polymorphic loci (three subsets per size, censuses at generations 2500 and 3000 of every lineage; 4,800 graphs), in half-locus bins with at least 20 graphs: the values expected from information content alone. Dashed line: the informative horizon (4.5 polymorphic loci per deme).

### S3.4 *Symmetric* baseline

Under symmetric migration, $\bar{C}_D$ reaches its asymptote within about 1,000 generations ($\tau=306$) and stays flat to generation 4000, and diameter follows its *burn-in* projection ($\tau=618$) until about generation 2700 before drifting down by about one unit (Figure S2), so every lineage enters the forward phase from a comparable topology. Mean $|\Delta_{i\rightarrow j}|$ relaxes more slowly ($\tau=1{,}280$ generations) and is still rising at the end of the *burn-in* and across the branch, reflecting structure built by drift and migration with no direction. The signed mean stays at zero (symmetric, $m=0.025$: $\bar{\Delta}=0.0005$, 95% CI $-0.0002$ to $0.0012$; every symmetric rate's interval includes zero), an order of magnitude below the asymmetric values.

![](media/v2/fig-S2.png)

**Figure S2.** *Symmetric* Population Graphs through the *burn-in* (generations 25–2000) and the *Symmetric* ($m=0.025$) branch (2025–4000): mean degree centrality $\bar{C}_D$, diameter $D_G$ and mean $|\Delta_{i\rightarrow j}|$ ($\gamma=\tfrac{1}{2}$). Orange line, mean over the 100 lineages at each census (every 25 generations); shading, ±1 SD across lineages. Dark line, exponential approach to equilibrium, $y = y_\infty + (y_0 - y_\infty)e^{-t/\tau}$, fitted to the *burn-in* mean (solid) and projected across the branch (dashed); $\tau$ = 306, 618 and 1,280 generations. The vertical dashed line marks the end of the *burn-in*. $\bar{C}_D$ is at its asymptote well before generation 2000; diameter follows its projection until about generation 2700 and then drifts down by about one unit; mean $|\Delta_{i\rightarrow j}|$ is still rising at generation 2000 and continues to rise across the branch.

The bandwidth sets how much of the topological floor the index carries. At the local mean, $S$ tracks the degree-only score under symmetric migration (median correlation with $S^0$ 0.81–0.85; 0.49 and 0.36 in the *Redistributed* and *Obstructed* *plateau* cores), so hubs read as sources and leaves as sinks without any directional gene flow. At the degree-neutral bandwidth, the correlation is 0.02–0.16 under symmetric migration (0.10 in the $m=0.025$ branch) and −0.02 and −0.17 in the asymmetric *plateau* cores. A pendant population (one connected to the topology by a single edge) has a neighborhood weight of 1, so it is a sink by construction; pendants were rare (0.1% of symmetric and 3–8% of asymmetric *plateau* censuses) and never the strongest source.

## S4. Directional signal under asymmetric migration

### S4.1 *Redistributed* phases

Every *Redistributed* lineage reached *decay* within the window; 76 had a *plateau*, and the other 24 were held in *ascent* until *decay*. In the 76, *ascent* ended at a median of generation 2350 (IQR 2300–2425) and the *plateau* lasted 525 generations (450–600); *decay* began at a median of 2875 (2800–2981), and 54 branches later fixed every locus (median generation 3712). Across the three phase cores, $\bar{C}_D$ fell from 0.303 to 0.283 and 0.210 (symmetric 0.313); diameter peaked at a median of 14.9 near generation 2450 and fell from 14.0 in *ascent* and 13.3 on the *plateau* to 4.2 in *decay* (symmetric 13.7); and mean $|\Delta_{i\rightarrow j}|$ rose from 0.048 (symmetric 0.041) to 0.068 and 0.184. Sustained directional bias in a closed system both makes gene flow asymmetric and homogenizes the metapopulation. Part of the late rise is information loss (Section S3.3); the *plateau* values are inflated by about 6%.

### S4.2 Directional balance vs. backflow suppression

*Obstructed* migration keeps the forward rate but halves the net bias (0.015 against 0.030) and lowers total migration (0.035 against 0.050), so it should pass through the same phases more slowly, and it did (main text, Figure 3). *Ascent* ended a median of 725 generations after the switch (generation 2725, IQR 2575–2900) against 350, and *decay* began 1,550 generations after it against 875: about twice as late, close to the two-fold difference in net bias, though total migration also differs. Diameter rose further (7.4 against 4.1 units per lineage; median peak 17.4 near generation 2675). On the *plateau*, though, the two scenarios matched ($\bar{C}_D$ 0.270 against 0.283; mean $|\Delta_{i\rightarrow j}|$ 0.074 against 0.068; $\bar{\Delta}$ 0.033 against 0.035): net bias in migration sets the pace, not the strength of the signal.

$\bar{\Delta}$ carried the imposed direction through *ascent* and the *plateau* in both scenarios: positive in 97–100% of lineages, with phase-core medians of 0.015–0.016 in *ascent* and 0.033–0.035 on the *plateau*. After the horizon the scenarios part. Under *Obstructed* migration the ordering of $S$ held ($r(S,x)<0$ in 86% of *decay* censuses). Under *Redistributed* migration $\bar{\Delta}$ turned negative in 92% of lineages (*decay*-core median −0.079) and the source–sink ordering did not survive: $r(S,x)$ was negative in 47% of *decay* censuses (median 0.02) and in 40% of lineages on average. As demes fix, the band of sources follows the remaining variation downstream (Section S4.3), so late asymmetries no longer describe the imposed flow.

### S4.3 Source–sink scores through time

Under symmetric migration the terminal demes read as mild sinks and their neighbors as weak sources (median $S$ −0.04 and +0.02), an edge effect of the stepping stone: the ends do not have fewer neighbors (median degree 7 at the ends and in the interior). The interior is neutral (median $r(S,x)$ −0.02 to 0.00). Once asymmetry is imposed the downstream end deepens into a sink within about 250 generations and a band of sources forms at demes 2–3 (main text, Figure 3). Under *Obstructed* migration it stays at demes 2–4 through generation 3800. Under *Redistributed* migration it moves downstream once *decay* begins, to deme 14 by generation 3200, 19 by 3500 and 21 by 3800, and the share of censuses with sources upstream falls from 96% (generations 2300–3000) to 58% (3000–3700) and 27% (3700–4000).

## S5. Source–sink gradient test

### S5.1 Test details

The test asks whether source–sink scores change monotonically along a hypothesized covariate $x$, such as position along a suspected axis of flow, as they should if gene flow is differentially biased in one direction. A rejection says that a gradient exists, and the sign of $r(S,x)$ says which way it runs. The statistic is Spearman's $r(S,x)$, with $S$ at the degree-neutral bandwidth (main text); scores within $10^{-10}\max|S|$ of one another are tied before ranking, so floating-point near-ties do not decide the ranks. High $S$ marks a source, so $r(S,x)<0$ places the sources at low $x$ (upstream, when $x$ increases downstream). The null keeps the spectral power of $S$ on the census's own Population Graph: Moran spectral randomization (Wagner & Dray, 2015) on the kernel-weighted adjacency $\exp(-e_{ij}^{2}/2\bar b^{2})$, where $\bar b$ is the mean retained edge weight, with $B=999$ randomizations, two-sided at $\alpha=0.05$. Because the null reproduces the smoothness that $S$ inherits from drift on the graph, a rejection means a gradient along the covariate *beyond* what drift produces. Power is the rejection rate on the same census grid under the *Redistributed* and *Obstructed* scenarios, by each lineage's phase (main text; Section S3.2). In main-text Figure 3, $S$ and the test come from every census (every 25 generations from generation 1800), pooled into 100-generation bins with lineage-clustered intervals.

### S5.2 Calibration

False-positive rates come from the *burn-in* (generations 1000–2000) and the five symmetric branches (generations 2025–4000; main text, Table 2). At $\alpha=0.05$, the test was rejected in 1.5% of *burn-in* censuses (lineage-clustered 95% CI 1.1–1.9%) and 2.1–3.5% across the five symmetric rates, with every upper limit at or below 4.3%. It was conservative at $\alpha=0.01$ (0.2–0.9%). False positives clustered slightly more in some lineages as migration fell (design effects 1.2–3.9; 1.4 at 2.5 migrants per deme per generation), and at the lower rates the source–sink rate rose slightly from the first to the second half of the branches (to 3.6–4.2%), still below 5% (Table S3). At the local mean, the same null held 3.1–5.5%. Disconnected graphs (24 of 44,100 symmetric censuses) were randomized whole.

**Table S3.** False-positive rates (%) under symmetric migration: source–sink test at $\alpha=0.05$ and the uncalibrated rule $\Delta R^2>0$, at the degree-neutral bandwidth for the first and second halves of each branch (generations 2025–3000 and 3025–4000; 4,000 censuses each) and at the local mean ($\gamma=1$) for the full branch (8,000 censuses; *burn-in* generations 1000–2000, 4,100), with 95% lineage-clustered intervals.

| Sample | Source–sink, 2025–3000 | Source–sink, 3025–4000 | Source–sink, $\gamma=1$ | $\Delta R^2>0$, 2025–3000 | $\Delta R^2>0$, 3025–4000 | $\Delta R^2>0$, $\gamma=1$ |
| :---- | :---: | :---: | :---: | :---: | :---: | :---: |
| *Burn-in* ($m$ = 0.025) | — | — | 3.1 [2.5, 3.7] | — | — | 1.6 [1.1, 2.1] |
| $m$ = 0.050 | 2.1 [1.7, 2.6] | 2.1 [1.7, 2.5] | 4.7 [4.1, 5.3] | 1.7 [1.1, 2.4] | 3.4 [2.4, 4.5] | 2.0 [1.5, 2.5] |
| $m$ = 0.025 | 2.1 [1.7, 2.6] | 2.5 [2.0, 3.1] | 4.7 [4.2, 5.3] | 2.8 [1.8, 4.0] | 2.9 [1.8, 4.2] | 2.6 [1.9, 3.4] |
| $m$ = 0.010 | 2.0 [1.5, 2.6] | 3.6 [2.9, 4.4] | 5.5 [4.6, 6.3] | 6.6 [4.7, 8.6] | 5.9 [3.9, 8.3] | 6.0 [4.6, 7.7] |
| $m$ = 0.005 | 2.7 [2.1, 3.5] | 4.0 [3.2, 4.9] | 5.2 [4.5, 6.0] | 10.9 [8.0, 14.3] | 9.3 [6.8, 12.2] | 7.8 [6.0, 10.0] |
| $m$ = 0.0025 | 2.7 [2.0, 3.5] | 4.2 [3.2, 5.4] | 4.6 [3.7, 5.6] | 17.9 [13.7, 22.2] | 14.0 [10.4, 17.9] | 11.9 [9.5, 14.4] |

### S5.3 Permutation nulls for $\Delta_{i\rightarrow j}$

Before settling on the two tests (main text), I evaluated significance tests built directly on the asymmetry index, with the index at the local mean ($\gamma=1$). Neither was usable.

- **Graph-level rewiring null** (mean $|\Delta_{i\rightarrow j}|$ against degree-preserving rewiring with shuffled edge weights; 6,805 censuses). It was rejected in no *burn-in* or symmetric census and in no *ascent* or *plateau* census under asymmetric migration; it was rejected only in *decay* (*Obstructed* 10.6%, 95% CI 5.6–16.2%; *Redistributed* 32.6%, 26.8–38.7%), as the graph fragmented. Stepping-stone graphs are degree-assortative and locally smooth, so the observed graph sat a median 2.5–3.2 SD *below* the rewired null. The null responds to fragmentation, not to direction.
- **Edge-level label-permutation null** (individuals permuted among populations, graph refit on the fixed topology; 95,067 edges from 1,000 *burn-in* censuses). Under symmetric migration, 8.3% of edges were significant at $\alpha=0.05$. Centering on the null mean raised the rate to 23.6%, and it rose with the difference in degree between an edge's ends: 15% when the degrees were equal, 19% at 1–2, 32% at 3–5 and 52% above 5. Permuted, panmictic data flatten each node's kernel, so the null centers on the degree term $\Delta^{0}_{i\rightarrow j}$, and it is too narrow even where that term is zero.

The common cause is that $\Delta_{i\rightarrow j}$ carries node-level structure (degree and bandwidth) and a drift-generated, spatially smooth trend that a null built by exchanging parts of one graph does not reproduce. The two tests in the main text avoid the problem in different ways: the directional isolation comparison sets two descriptions that carry the same node-level structure against each other, and the source–sink test's spectral null keeps the smoothness of the census's own graph (Section S5.2). Because neither null is usable, both were removed from gstudio; the code that produced these results is kept with the analysis scripts of this study.

## S6. Directional isolation by graph distance (dIBGD)

### S6.1 Procedure

1. **Fit standard IBGD.** Estimate the Population Graph and regress all-pairs cGD (shortest paths over $e_{ij}$) on pairwise spatial separation $|dx_{ij}|$, giving $R^2_{cGD}$. If asymmetry is not suspected, stop here.
2. **Compute directional distances.** Form the directed graph with arc costs $p_{ij}$ (dcGD at the degree-neutral bandwidth; main text) and compute all-pairs directed shortest paths, so the distance from $i$ to $j$ can differ from that from $j$ to $i$.
3. **Fit the directional model.** Direction is needed on both sides of the regression: in the response (dcGD over ordered pairs $i\neq j$) and in the separation. A hypothesized axis of flow (downstream, a prevailing wind or current, an expansion front; here the stepping stone) makes each ordered pair *forward* ($j$ downstream of $i$) or *reverse*. The model $\text{dcGD}_{ij} \sim |dx_{ij}| + |dx_{ij}| \cdot r_{ij}$, with $r_{ij}=1$ for reverse pairs, gives separate forward and reverse slopes and a fit $R^2_{dcGD}$ adjusted for the extra slope.
4. **Compare the fits.** Judge $\Delta R^2 = R^2_{dcGD} - R^2_{cGD}$ against a cutoff simulated for the study's design (Section S10.3; main text; the simulation is in gstudio). At the full simulated design and 2.5 or more migrants per deme per generation, the uncalibrated rule $\Delta R^2>0$ held a near-nominal false-positive rate, but not under stronger drift (Section S6.3). A result below the cutoff is an absence of evidence for asymmetry, not evidence of symmetry.
5. **Describe the asymmetry.** Where the directional fit is supported, $b_{fwd}/b_{rev}$ gives the direction and relative strength of isolation: a ratio below one means genetic distance accumulates more slowly downstream.

### S6.2 Isolation by graph distance by phase

The phases also show in the graph's main downstream use, isolation by graph distance (IBGD). Standard IBGD, the $R^2$ of cGD on $|dx|$, stays flat under symmetric migration (median 0.81) but weakens under asymmetry: in the phase cores, under *Redistributed* migration from 0.77 in *ascent* to 0.64 on the *plateau* and 0.25 in *decay*, and under *Obstructed* migration from 0.75 to 0.64 and 0.46 (main text, Figure 4, top; Table 3). Part of the loss is directional structure that the direction-aware dcGD model recovers: on the *plateau* its adjusted fit exceeded that of standard IBGD (0.73 against 0.64 in both scenarios), whereas under symmetric migration it fell well short (0.50–0.52 against 0.81). Splitting each edge into two directional observations adds scatter that one undirected distance does not have, so the direction-aware model loses to cGD unless gene flow has a direction. That reversal is what makes the comparison a test. The supported claim is narrower than "dcGD fits better than cGD": standard IBGD weakens under asymmetric gene flow, part of the loss is directional structure, and a direction-aware model exceeds the symmetric fit when, and largely only when, gene flow is asymmetric. For ordinary isolation by distance, with no hypothesis about direction, cGD remains the right distance.

### S6.3 False positives and detection

Under symmetric migration at 2.5 or more migrants per deme per generation, the directional model rarely beat standard IBGD: in 2.7% of *burn-in* censuses (lineage-clustered 95% CI 1.9–3.6%) and 2.6–2.9% of the symmetric branches at 5 and 2.5 migrants, with median $\Delta R^2$ of −0.29 to −0.31. There the rule $\Delta R^2>0$ is close to nominal without calibration. Under stronger drift it is not: the rate rose to 6.3%, 10.1% and 16.0% at 1, 0.5 and 0.25 migrants (main text, Table 2; Section S7.1) while the source–sink test stayed at 2.8–3.5%, so a directional fit there needs a design-matched cutoff and the source–sink test behind it. Requiring $b_{fwd}/b_{rev}<1$ post hoc would cut the rate to 1.7% at 2.5 migrants but only to 5.6% and 9.8% at 0.5 and 0.25; because the rule was found in these data, it is reported, not adopted.

Under asymmetric migration, the comparison tracked the phases: the directional model was preferred in 35% and 38% of *ascent*, 86% and 83% of *plateau* and 58% and 73% of *decay* phase-core censuses (*Redistributed*, *Obstructed*; main text, Table 3). Every detection in *ascent*, on the *plateau* and in *Obstructed* *decay* had a slope ratio below one, and 98% in *Redistributed* *decay* (*plateau* medians 0.06 and 0.08, against 0.91 over all symmetric censuses). A preferred symmetric fit is not evidence against asymmetry: 14–17% of *plateau* censuses still favored cGD. The slope ratio separates *plateau* censuses from symmetric ones well (AUC 0.98–0.99) but would need a threshold simulated for each design, so I use it to describe a detected asymmetry, not to test for one.

## S7. Specificity and agreement of the tests

### S7.1 Differentiation without direction

The index should respond to the direction of gene flow, not the amount of structure. Four further symmetric branches, at 5, 1, 0.5 and 0.25 migrants per deme per generation against the *burn-in*'s 2.5 (main text, Table 1), change differentiation without imposing a direction ($G_{ST}$ 0.19, 0.45, 0.56 and 0.66 at generation 3000, against 0.29).

- **Source–sink test:** 2.1%, 2.8%, 3.4% and 3.5% false positives, against 2.3% at 2.5 migrants.
- **Directional isolation comparison:** 2.6% at 5 migrants, and 6.3% (95% CI 4.5–8.3%), 10.1% (7.7–13.0%) and 16.0% (12.6–19.5%) at 1, 0.5 and 0.25, although median $\Delta R^2$ stayed negative (−0.25, −0.21 and −0.18). Standard IBGD weakens as drift rises (median $R^2_{cGD}$ 0.83 and 0.81 at 5 and 2.5 migrants; 0.75, 0.66 and 0.55 at 1, 0.5 and 0.25), so the directional description wins more often. These false detections concentrate in some lineages (the 10 lineages with the most detections hold 35–52% of them) and point either way (slope ratio above one in 39–44%): drift-generated structure, not a direction.

No set of lineages leaned toward downstream sources: the lineage-mean $r(S,x)$ was positive in 49 of 100 *burn-in* lineages ($p=0.92$) and in 44–52 of 100 at each symmetric rate.

### S7.2 Lineage-clustered intervals

Censuses from one lineage share its history and are not independent replicates. Every rate in the main text and this supplement therefore carries a lineage-clustered 95% interval: the 100 lineages were resampled with replacement 10,000 times and the rate recomputed (percentile interval). The design effect, the ratio of the bootstrap variance to the binomial variance that treats censuses as independent, was 1.2–3.9 for the source–sink test and 3.0–18.4 for the rule $\Delta R^2>0$ under symmetric migration: false detections by the directional comparison concentrate in some lineages (S7.1), while those of the source–sink test are spread more evenly. Rates by half-branch and at the local mean are in Table S3.

### S7.3 Agreement between the two tests

Main-text Table 4 shows how to read the four combinations of outcomes. The two tests flagged partly different censuses (Table S4). On the *plateau*, both flagged 55% (*Redistributed*) and 56% (*Obstructed*) of the censuses that either flagged, against 31% and 28% in *ascent* and 11% and 35% in *decay*; most of the remainder were detected by the directional comparison alone. In *ascent*, on the *plateau* and in *Obstructed* *decay*, every joint detection pointed in the imposed direction (1,622 of 1,622). In *Redistributed* *decay*, after variation had largely been lost, 106 of 137 did, and the two tests disagreed on direction in 29. Under symmetric migration, joint detections were rare: 0.1–1.4% of censuses across the five rates (19 of 8,000 at 2.5 migrants per deme per generation), rising as drift increased.

**Table S4.** Census-level agreement of the two tests (degree-neutral bandwidth; source–sink $p<0.05$, $\Delta R^2>0$) in the phase cores of the asymmetric branches, censuses with both tests defined (192 *Redistributed* *decay* census slots lacked a test). Both / either: fraction of censuses flagged by either test that both flagged. Imposed direction: joint detections with $r(S,x)<0$ and $b_{fwd}/b_{rev}<1$. 100 lineages; censuses every 25 generations.

| Scenario | Phase | Censuses | Both | Source–sink only | $\Delta R^2$ only | Neither | Both / either | Imposed direction |
| :---- | :---- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| *Redistributed* | *ascent* | 1,015 | 119 | 36 | 232 | 628 | 0.31 | 119/119 |
| *Redistributed* | *plateau* | 828 | 415 | 42 | 294 | 77 | 0.55 | 415/415 |
| *Redistributed* | *decay* | 2,031 | 137 | 61 | 1,032 | 801 | 0.11 | 106/137 |
| *Obstructed* | *ascent* | 1,976 | 243 | 111 | 501 | 1,121 | 0.28 | 243/243 |
| *Obstructed* | *plateau* | 1,177 | 594 | 76 | 387 | 120 | 0.56 | 594/594 |
| *Obstructed* | *decay* | 920 | 251 | 57 | 418 | 194 | 0.35 | 251/251 |

## S8. Bandwidth

### S8.1 Bandwidth sensitivity

I recomputed both tests on the same census graphs, with the same null draws, while rescaling the local-mean bandwidth, $b_i(\gamma)=\gamma\,s_i/k_i$, from $\gamma=0.25$ to 2 in steps of $\sqrt{2}$, and at both limits: the nearest-neighbor kernel ($\gamma\rightarrow 0$) and the flat kernel ($\gamma\rightarrow\infty$, $w_{j\mid i}=1/k_i$). The sweep describes the method; it was not used to choose a bandwidth (main text). Censuses were taken every 50 generations on the *burn-in* (1500–2000) and in the phase cores of the asymmetric branches, and every 100 generations on the symmetric branches (100 lineages; Table S5, Figure S3).

The source–sink test stayed calibrated at every setting (0.9–5.1% at $\alpha=0.05$; 0.9–3.5% at $\gamma\le\tfrac{1}{2}$). Its *plateau* power peaked at $\gamma=0.71$ (59% in both scenarios), with 55% and 56% at the degree-neutral bandwidth, 44% at the local mean, 23–29% at $\gamma=\tfrac{1}{4}$ and 9–10% at $\gamma=2$. Both limits failed: 19% at the nearest-neighbor kernel and 6–10% at the flat kernel, where $S$ is degree alone. The degree share explains the decline at larger $\gamma$: degree set 2–5% of the variance in $\Delta_{i\rightarrow j}$ at $\gamma\le\tfrac{1}{2}$, 52–58% at the local mean and 94–96% at $\gamma=2$ under symmetric migration. The directional isolation comparison followed the same curve ($\Delta R^2>0$ in 86% and 82% of *plateau* cores at $\gamma=\tfrac{1}{2}$, 74% and 67% at the local mean). Without calibration it was least reliable under strong drift at the most powerful settings (8.8–15.0% at $\gamma=0.5$–0.71 with $N\times m\le 0.5$), and the nearest-neighbor kernel was unusable for it (14.8–18.2% under every symmetric rate).

Edge-level direction is fragile, but the inference across the graph is not. Between the local mean and the degree-neutral bandwidth, 22–28% of edges changed sign, yet 99–100% of lineages placed the sources upstream on the *plateau* at every $\gamma$ from 0.25 to 1.41. The degree-neutral bandwidth also oriented more of the stepping-stone links correctly (63% and 62%, against 56% and 55% at the local mean). In the *decay* phase, every local kernel lost the ordering under *Redistributed* migration (sources upstream in 24–39% of lineages) and kept it under *Obstructed* migration (81–94%), as in S4.2.

*Why a node-local bandwidth?* The neighborhood weights borrow their form from stochastic neighbor embedding, so a reader may ask why each population receives its own bandwidth rather than one for the whole graph, as in a conventional distance-decay kernel, and why that bandwidth is the mean edge weight rather than SNE's perplexity calibration (Hinton & Roweis, 2003; van der Maaten & Hinton, 2008), which sets each $b_i$ so that every neighborhood has the same effective number of neighbors. I recomputed both tests with one bandwidth for each graph (its mean retained edge weight) and with perplexity calibration (perplexity 4, capped below each population's degree), on the same censuses and null draws (Table S5, last two rows). Both kept the source–sink test calibrated (1.3–2.5% and 2.5–3.6%), and both lost most of its power: on the *plateau* it rejected in 7% and 5% of censuses under one bandwidth and in 22% and 18% under perplexity calibration, against 55% and 56% at the degree-neutral bandwidth. They fail for different reasons. A single bandwidth judges every population's neighbors on one absolute scale. Where a population's edges are short relative to it, the kernel is nearly flat and $w_{j\mid i}$ tends to $1/k_i$, so degree returns (60–71% of the variance in $\Delta_{i\rightarrow j}$ under symmetric migration) and the test behaves much like the flat kernel. Perplexity calibration removes degree as well as the degree-neutral bandwidth does (degree share 0.02), but by fixing the effective number of neighbors it makes every neighborhood equally concentrated, and so discards part of what $\Delta_{i\rightarrow j}$ compares: how unevenly each population divides its weight among its neighbors. Both kernels still placed the sources upstream in most lineages on the *plateau* (71–88% under one bandwidth, 93–96% under perplexity calibration, against 100%) but lost the ordering in the *decay* phase more often than the local kernels (*Obstructed*: 19% and 35% of lineages, against 94%). The perplexity search missed its target at one or more populations in 19 of 995 *plateau* censuses and 680 of 1,478 *decay* censuses; those censuses are included. Scaling each population's own mean edge weight by $\gamma=\tfrac{1}{2}$ is the only one of these choices that both removes degree and keeps each population's contrast among its neighbors.

**Table S5.** Both tests as the bandwidth changes, with $S$, $\Delta_{i\rightarrow j}$ and dcGD recomputed under each kernel, and the null draws unchanged. Source–sink false-positive rate at $\alpha=0.05$: range over the *burn-in* and the three symmetric rates sampled ($N\times m$ = 2.5, 0.5, 0.25). Power: *Redistributed* / *Obstructed* *plateau* cores. Degree share: median $R^2$ of $\Delta_{i\rightarrow j}$ on $\Delta^0_{i\rightarrow j}$ over the same symmetric samples. $\Delta R^2>0$ (uncalibrated): symmetric at $N\times m$ = 2.5 / 0.25, then *plateau* cores. Same sign: median share of edges whose $\Delta_{i\rightarrow j}$ has the sign it has at $\gamma=\tfrac{1}{2}$, *plateau* cores. 100 lineages.

| Kernel | Source–sink FPR | Source–sink power | Degree share | $\Delta R^2>0$, symmetric | $\Delta R^2>0$, *plateau* | Same sign as $\gamma=\tfrac{1}{2}$ |
| :---- | :---: | :---: | :---: | :---: | :---: | :---: |
| Nearest neighbor | 2.7–5.0% | 19% / 19% | 0.02 | 14.8% / 18.2% | 37% / 35% | 10% / 10% |
| $\gamma=0.25$ | 0.9–1.9% | 23% / 29% | 0.04–0.05 | 0.8% / 10.0% | 82% / 75% | 89% / 89% |
| $\gamma=0.35$ | 1.0–1.9% | 37% / 38% | 0.02–0.04 | 1.4% / 12.3% | 84% / 80% | 92% / 93% |
| $\gamma=\tfrac{1}{2}$ (degree-neutral) | 1.9–3.5% | 55% / 56% | 0.02–0.03 | 2.7% / 15.0% | 86% / 82% | — |
| $\gamma=0.71$ | 2.5–5.1% | 59% / 59% | 0.18–0.23 | 2.9% / 15.0% | 85% / 82% | 89% / 89% |
| $\gamma=1$ (local mean) | 3.5–4.9% | 44% / 44% | 0.52–0.58 | 2.5% / 11.3% | 74% / 67% | 78% / 77% |
| $\gamma=1.41$ | 3.7–4.7% | 21% / 18% | 0.80–0.85 | 1.6% / 8.8% | 47% / 46% | 68% / 67% |
| $\gamma=2$ | 3.8–4.3% | 10% / 9% | 0.94–0.96 | 1.1% / 5.1% | 23% / 25% | 62% / 60% |
| Flat ($w_{j\mid i}=1/k_i$) | 3.4–4.1% | 6% / 10% | 1.00 | 0.4% / 3.1% | 5% / 4% | 44% / 42% |
| One bandwidth per graph | 1.3–2.5% | 7% / 5% | 0.60–0.71 | 1.7% / 8.8% | 33% / 35% | 70% / 70% |
| Perplexity 4 | 2.5–3.6% | 22% / 18% | 0.02 | 2.6% / 11.9% | 54% / 53% | 77% / 76% |

![](media/v2/fig-S5.png)

**Figure S3.** The method as the local-mean bandwidth is rescaled, $b_i(\gamma)=\gamma\,s_i/k_i$, with $\gamma$ from 0.25 to 2 in steps of $\sqrt{2}$ (log scale) and the nearest-neighbor (NN) and flat ($S$ = degree alone) limits at the edges; dashed vertical line, $\gamma=\tfrac{1}{2}$; solid, $\gamma=1$. (a) Source–sink false-positive rate ($p<0.05$) on the *burn-in* (generations 1500–2000, every 50) and three symmetric branches (every 100 generations, 2100–4000); dotted line, 5%. (b) Source–sink power in the *plateau* cores of *Redistributed* and *Obstructed* migration (every 50 generations), with 95% lineage-clustered intervals. (c) Median $|\text{cor}(S,k)|$. (d) $\Delta R^2>0$ on the symmetric samples (false positives) and in the *plateau* cores (detection). (e) Lineages whose median $r(S,x)$ is negative (sources upstream) in the *plateau* (solid) and *decay* (dashed) cores. 100 lineages; at each census, every setting uses the same null draws. Colors identify the sample in every panel.

### S8.2 Per-graph bandwidth tuning

The alternative to a fixed multiplier is to choose one for each graph: $\gamma^{*}$, the largest $\gamma$ in $[0.25, 2]$ at which the graph's scores are uncorrelated with the degree-only score, $\text{cor}(S,S^{0})=0$. It uses the graph alone and keeps scale invariance, and it held the source–sink test's false-positive rate (1.5–3.5%). It has two drawbacks. No such $\gamma$ existed in 8–12% of symmetric graphs and in 15% and 18% of *plateau* graphs. And under directional migration, degree becomes part of the directional structure, so $\gamma^{*}$ moves with the signal it is meant to be neutral to: median 0.44–0.49 under symmetric migration but 0.51 (*Redistributed*) and 0.64 (*Obstructed*) on the *plateau*. *Plateau* power at $\gamma^{*}$ (41% and 36%) fell below both the local mean (44% and 44%) and the degree-neutral bandwidth (55% and 56%). Fixing the multiplier from the symmetric null (main text) keeps the signal under test from setting the bandwidth.

## S9. Comparison with `divMigrate`

### S9.1 Procedure

`divMigrate` (Sundqvist et al., 2016) reads relative migration from pairwise differentiation; gravity reads conditional structure. The comparison asks only which better reproduces the simulated migration matrix. Its $Nm$ is the formula of Alcalá et al. (2014), combining harmonic-mean $G_{ST}$ and Jost's $D$ (Jost, 2008), which Sundqvist et al. (2016) recommend, not a classical migration-rate estimator.

The true migration matrix is the one set in the simulations with specified forward and reverse rates (main text, Table 1). Gene flow from $j$ to $i$ raises $j$'s weight in $i$'s neighborhood, so $w_{j\mid i}$ is compared with $m_{j\rightarrow i}$, and `divMigrate`'s entry $[i,j]$ (migration from $i$ to $j$) with $m_{i\rightarrow j}$; positive $\Delta_{i\rightarrow j}$ and positive $Nm[i,j]-Nm[j,i]$ then both mark $i$ as the source. Comparisons run over all ordered pairs (pairs without an edge carry zero weight), with each matrix rescaled by its maximum. Agreement is Spearman's $\rho$ over all pairs, which mostly measures separation of corridors from non-corridors; direction is scored as the fraction of stepping-stone links larger in the imposed direction. Censuses where $Nm$ was undefined, infinite or negative on any pair were dropped from the paired comparison (an infinite entry would set every other pair to zero when the matrix is rescaled), and $w_{j\mid i}$ was also summarized over all censuses. Summaries use phase cores.

### S9.2 Results

$w_{j\mid i}$ agreed more closely with the truth than $Nm$ (main text, Figure 5): median $\rho$ 0.52–0.56 against 0.41–0.46 across the five symmetric rates and, on the *plateau*, 0.54 against 0.42 (*Redistributed*) and 0.54 against 0.41 (*Obstructed*). A likely reason is network conditioning: a pairwise estimator reads gene flow from $A$ to $C$ through $B$ as direct $A$–$C$ exchange, whereas a Population Graph would recover no $A$–$C$ edge. This was not tested.

On direction alone, at the level of an individual edge, $Nm$ did better: on the *plateau* it oriented 69% and 65% of links in the imposed direction, against 63% and 62% for $w_{j\mid i}$ (about 50% for both under symmetric migration). Neither recovered the strength of the bias: $Nm$'s forward-to-reverse ratios were about 1.2 (1.15–1.19) against true ratios of 4:1 and 2.5:1. Gravity's directional signal is read most reliably at the population level (main text) and from the whole graph, not from an individual edge.

$Nm$ failed earlier. It was defined in 99.6% of *ascent*, 82.1% of *plateau* and 2.5% of *decay* phase-core censuses under *Redistributed* migration, and in 97.6%, 70.4% and 15.3% under *Obstructed* migration. Once the *decay* phase began both estimators degraded (median $\rho$ for $w_{j\mid i}$ over all censuses 0.12 *Redistributed* and 0.39 *Obstructed*; $Nm$, where defined, 0.31 and 0.36), and neither should be relied on.

## S10. Sampling intensity

### S10.1 Design

Graphs were re-estimated from subsets of each census's genotypes, not pruned from the full graph. For false positives, I used six censuses per lineage from the symmetric branch at 2.5 migrants per deme per generation and four from the branch at 0.5 (strong drift); for power, up to four *plateau* phase-core censuses per lineage under each asymmetric scenario (600, 400, 296 and 276 censuses over the 100 lineages). Each census was rebuilt at K = 25, 21, 18, 15, 12, 10, 8 or 5 demes (one from each of K blocks, so every draw spans the stepping stone) and n = 100, 50, 30, 20 or 10 individuals per deme, three draws per combination, plus slices with contiguous blocks (K = 15, 10, 8) and with 10 or 8 loci: 234,720 graphs from 1,572 censuses. Both tests ran as in the main text, with lineage-clustered intervals. Each (K, n) combination got a directional cutoff, the 95th percentile of symmetric $\Delta R^2$ at 2.5 migrants floored at zero, set on lineages 1–50 and evaluated on lineages 51–100.

### S10.2 Source–sink gradient test

The number of populations set the power of the source–sink test (Figure S4, Table S6). With 30 individuals per population, *plateau* power fell from 71% (*Redistributed*) at 25 populations to 44% at 18 and 35% at 15, about half its full-graph value, and was at most 5% with 8 or fewer. Once K was fixed, the number of individuals mattered much less: at 25 populations power was 74%, 71% and 68% with 20, 30 and 50 individuals and 57% with 100, where graphs are denser. In a logistic model of rejection on degree share, $\log K$ and $\log n$, the number of populations dominated ($z=97.3$, against $-12.4$ for degree share and $-16.1$ for $\log n$). The test stayed calibrated with 30 or more individuals per population (at most 5.4%) but not with fewer: 6.3–11.2% with 10–20 individuals and 18 or more populations. Under strong drift it rejected in 0.2–10.6% of graphs.

![](media/v2/fig-S6.png)

**Figure S4.** Power and false-positive rates against the number of populations sampled, $K$ (log axis), spread along the stepping stone, with all 20 loci; colors, individuals per population $n$. (A) Source–sink power ($p<0.05$) in the *plateau* cores, *Redistributed* (solid) and *Obstructed* (dashed). (B) Power of the directional isolation comparison at a cutoff calibrated for each ($K$, $n$) on the symmetric censuses ($N\times m$ = 2.5) of lineages 1–50 and applied to lineages 51–100. (C, D) False-positive rates of the source–sink test and of the uncalibrated rule $\Delta R^2>0$ under symmetric migration at $N\times m$ = 2.5 (solid) and 0.5 (dashed); dotted line, 5%; bands, 95% lineage-clustered intervals ($N\times m$ = 2.5 only). Six censuses at 2.5 and four at 0.5 migrants per lineage and up to four *plateau*-core censuses per asymmetric branch; three random draws per combination.

### S10.3 Directional isolation and design-specific cutoffs

The uncalibrated rule $\Delta R^2>0$ became anti-conservative as populations were removed: with 30 individuals it fired in 4.7% of symmetric graphs at 25 populations, 6.8% at 15, 11.1% at 10 and 37.7% at 5 (Table S6). The cutoff that restores 5% rose from zero at 21 or more populations to 0.043 at 10 and 0.258 at 5, and at small K it depended on n as well (0.043–0.067 at 10 populations). On held-out lineages, the design-specific cutoffs held 3.0–8.1% across all (K, n) cells. Across sample sizes, the uncalibrated rule fired in 6–10% of symmetric graphs with 12–15 populations, 11–13% with 10, 17–19% with 8 and 30–38% with 5, and at the calibrated cutoff the directional comparison detected direction in 70–90% of *plateau* graphs with 15 or more populations and at least 20 individuals, 55–67% with 10–12 populations and at least 30, and 19–59% with 8. At its cutoff, the directional comparison kept 68–75% of its full-graph power at 10–12 populations, whereas the source–sink test kept 16–25%. A cutoff set at 2.5 migrants did not protect against strong drift (7.5–16.0% at 0.5 migrants); a cutoff set on the strong-drift branch did (3.0–7.5% with 30 individuals), at the cost of about half the power at 10–12 populations. These cutoffs belong to this simulation alone; Section S10.6 calibrates an empirical design.

**Table S6.** The two tests by number of populations (K), with 30 individuals per population and 20 loci (degree-neutral bandwidth), percent. Source–sink: false-positive rate at $N\times m$ = 2.5 and *plateau* power. Directional isolation: false-positive rate of $\Delta R^2>0$; cutoff set on lineages 1–50 at $N\times m$ = 2.5 and, on lineages 51–100, the false-positive rate at that cutoff ($N\times m$ = 2.5 / 0.5) and *plateau* power; then the same for a cutoff set at $N\times m$ = 0.5. Power is *Redistributed* / *Obstructed*.

| K | Source–sink FPR | Source–sink power | $\Delta R^2>0$ FPR | Cutoff | FPR at cutoff | Power at cutoff | Strong-drift cutoff | FPR at cutoff (0.5) | Power at cutoff |
| :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| 25 | 5.0 | 71 / 65 | 4.7 | 0.000 | 5.2 / 9.0 | 86 / 77 | 0.011 | 7.5 | 81 / 73 |
| 21 | 5.0 | 55 / 55 | 4.2 | 0.000 | 4.9 / 8.7 | 76 / 76 | 0.041 | 4.2 | 57 / 54 |
| 18 | 5.4 | 44 / 44 | 5.7 | 0.002 | 5.9 / 10.0 | 77 / 73 | 0.056 | 3.5 | 47 / 48 |
| 15 | 3.7 | 35 / 34 | 6.8 | 0.015 | 4.3 / 9.8 | 70 / 73 | 0.066 | 4.0 | 44 / 46 |
| 12 | 3.6 | 18 / 20 | 7.7 | 0.023 | 5.4 / 14.3 | 64 / 61 | 0.087 | 6.3 | 34 / 34 |
| 10 | 2.8 | 11 / 13 | 11.1 | 0.043 | 6.9 / 11.7 | 58 / 60 | 0.119 | 4.3 | 27 / 26 |
| 8 | 1.4 | 3 / 5 | 18.8 | 0.116 | 6.3 / 8.8 | 31 / 34 | 0.177 | 4.3 | 14 / 16 |
| 5 | 0.7 | 1 / 2 | 37.7 | 0.258 | 3.7 / 8.5 | 21 / 24 | 0.317 | 3.0 | 7 / 9 |

### S10.4 Individuals, fragmentation and degree share

The number of individuals per population decided whether the graph held together: with 10 individuals per population 8–70% of symmetric graphs were disconnected, more as populations were removed; with 20, up to 22%; with 30, at most 10% (21% for asymmetric graphs with five populations); and with 50 or more, at most 3%. The degree share rose mainly as individuals were removed: its median was 0.04–0.05 with 30 or more individuals at every number of populations, but reached 0.45 with 10 populations and 0.77 with 5 at 10 individuals. By the correlation of $S$ with the degree-only score, however, subsampled graphs kept a degree signature even with 30 or more individuals (median $|\text{cor}(S,S^0)|$ 0.26–0.29, against 0.10 on the full graphs), rising to 0.30 with 20 and 0.43–0.47 with 10; in thinly sampled designs the source–sink scores partly track degree even when the degree share is low. In empirical data, compare the observed degree share with a design-matched null, which separates thin sampling from degree structure that symmetric exchange does not produce (Section S10.8). Where graphs were fragmented, testing within the largest component was more conservative than testing the whole graph (symmetric false positives 1.7% against 4.6%) and slightly more powerful (7.5–7.8% against 5.4–5.6% rejections under asymmetric migration), which supports the within-component analysis of the *Araptus* case study.

### S10.5 Loci, spatial extent and descriptions

With 30 individuals per population, cutting the panel from 20 to 10 and 8 polymorphic loci reduced *Redistributed* source–sink power from 71% to 59% and 53% at 25 populations, and from 44% to 38% and 32% at 18, while changing fragmentation little at 25 populations (0–1%). The directional comparison lost less: from 84% to 74% at 25 populations, and within 5 points at 12–18. With loci, individuals and populations in one model, more loci raised power once K was fixed ($z=13.4$ for $\log L$; 92.3 for $\log K$), while more individuals lowered it slightly ($-7.4$ for $\log n$) as graphs became denser. Individuals contribute to the integrity of the graph; loci contribute to statistical power. Spatial extent mattered as well as number: at 10 populations and 30 individuals, a contiguous block (median span 9 demes) had less power than a spread draw (median span 22; source–sink 5% against 11%), and the uncalibrated directional comparison both detected less (48% against 75%) and fired more often under symmetric migration (17% against 11%). With 15 populations, a contiguous block cut source–sink power to 25%, and across contiguous designs $\Delta R^2>0$ fired in 8–22% of symmetric graphs.  Sampling should span the whole hypothesized axis.

Where neither test could certify direction, the signs still carried information. Under asymmetric migration, $r(S,x)<0$ placed the sources upstream in 90–99% of graphs with 30 or more individuals per population at every K, and the slope ratio was below one in 95–100%; under symmetric migration the same signs occurred in 47–53% and 44–58% of graphs. A sign from one data set is weak evidence (a likelihood ratio of about 1.9), but consistency across lineages, locus subsets, or related systems is strong: every asymmetric lineage's mean $r(S,x)$ was negative at every K, against 45–59% of symmetric lineages. Even with five populations, pooled over sample sizes, the sources were placed upstream in 88–89% of asymmetric *plateau* graphs, against 49% under symmetric migration.

Differentiation in the subsampled censuses was high ($G_{ST}$ 0.29 at 2.5 migrants, 0.30 and 0.38 on the *Redistributed* and *Obstructed* *plateau*, 0.55 at 0.5 migrants) and within-deme heterozygosity low (0.11–0.23), closer to drifted, low-frequency SNP panels than to microsatellites.

### S10.6 Design-specific calibration for *Araptus attenuatus*

The central *Araptus* component (14 sites, 5–10 beetles each, 8 loci with 2–9 alleles, $G_{ST}=0.14$) gave $\Delta R^2=0.196$ ($R^2_{cGD}=0.007$, $R^2_{dcGD}=0.203$). I simulated 999 data sets with identical sites, sample sizes, and loci, starting from the pooled allele frequencies, under Wright–Fisher drift and symmetric migration through a kernel $\exp(-d/s)$ on axis distance ($s$ the largest nearest-neighbor gap), with migration tuned to the observed $G_{ST}$. Five sensitivity runs varied effective size (50–200), duration (200–1,000 generations) and the kernel (two-dimensional great-circle distance); a subsampled stepping stone (3,000 symmetric graphs at 2.5 migrants per deme per generation) served as an illustration (Table S7).

Without calibration, $\Delta R^2>0$ arose in 34% of the null data sets. The observed value exceeded every calibrated cutoff ($p=0.002$–0.007), supporting the southward expansion. The source–sink test was not significant against either the design-matched or the spectral null ($p=0.15$ and 0.44), in line with its expected power here (0.19 on the subsampled stepping stone in both asymmetric scenarios, against 0.42 and 0.37 for the calibrated comparison). The high degree share (0.85) is examined in Section S10.8.

The generator matched the individual-based simulations: run on the *Symmetric* model and subsampled to three designs, including this one, its null distributions of $\Delta R^2$ did not differ (Kolmogorov–Smirnov $p=0.15$–0.57), and for this design its 95th percentile (0.067) fell within the lineage-clustered interval of the individual-based value (0.065–0.078).

**Table S7.** Calibrated cutoffs for the directional isolation comparison in the central *Araptus attenuatus* component (observed $\Delta R^2=0.196$). Cutoff: 95th percentile of $\Delta R^2$ under symmetric migration. Fires: fraction of null data sets with $\Delta R^2>0$. $p$: one-sided.

| Calibration                                                  | Null data sets | Fires | Cutoff             | $p$   |
|--------------------------------------------------------------|:--------------:|:-----:|:------------------:|:-----:|
| Simulated stepping stone, subsampled to the design (illustrative) | ,000           | .19   | .072 (0.065–0.078) | .003  |
| Same, strong drift (.5 migrants)                             | ,000           | .26   |                    | .005  |
| Design-matched null ($N_e=100$, 400 generations)             | 999            | 0.34  | 0.083              | 0.005 |
| $N_e=50$, 200 generations                                    | 999            | 0.33  | 0.086              | 0.006 |
| $N_e=200$, 800 generations                                   | 999            | 0.37  | 0.083              | 0.006 |
| 200 generations                                              | 999            | 0.36  | 0.094              | 0.002 |
| 1,000 generations                                            | 999            | 0.34  | 0.093              | 0.005 |
| Two-dimensional great-circle kernel                          | 999            | 0.45  | 0.100              | 0.002 |

### S10.7 Bandwidth sensitivity for *Araptus attenuatus*

Recomputing both components from $\gamma=0.25$ to $\infty$ (Table S8) changed no conclusion: the central sources lay near the refuge at every multiplier, though the gradient test was never rejected, and the northern component showed no direction at any bandwidth. The central component could not be made degree-neutral (degree share at least 0.70 even at $\gamma=0.25$), and the per-graph rule of Section S8.2 had no solution on either component. A $\Delta R^2$ must be judged against a cutoff calibrated at the same multiplier (Table S9): at the local mean the observed 0.086 barely exceeds the $\gamma=\tfrac{1}{2}$ cutoff of 0.083, but against its own cutoff of 0.0074 it is clearly significant ($p=0.001$ against $0.005$).

**Table S8.** Bandwidth sensitivity of the *Araptus* case study. Degree share, $R^2$ of $\Delta_{i\rightarrow j}$ on $\Delta^0_{i\rightarrow j}$; $S^0=-1/k_i$; $p$ for $r(S,d)$ from the spectral null (999 randomizations); $\Delta R^2$ uncalibrated; forward means away from the refuge.

| Component | $\gamma$ | Degree share | $\text{cor}(S,k)$ | $\text{cor}(S,S^0)$ | $r(S,d)$ | $p$ | $\Delta R^2$ | $b_{fwd}/b_{rev}$ |
| :-- | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| Central (14 sites) | 0.25 | 0.70 | 0.80 | 0.89 | −0.47 | 0.50 | 0.216 | −0.73 |
| | 0.35 | 0.76 | 0.80 | 0.91 | −0.52 | 0.43 | 0.222 | −0.69 |
| | 0.5 | 0.85 | 0.83 | 0.94 | −0.55 | 0.43 | 0.196 | −0.63 |
| | 0.71 | 0.94 | 0.86 | 0.97 | −0.49 | 0.48 | 0.141 | −0.58 |
| | 1 | 0.98 | 0.87 | 0.99 | −0.51 | 0.35 | 0.086 | −0.45 |
| | 1.41 | 0.99 | 0.88 | 1.00 | −0.46 | 0.39 | 0.056 | −0.34 |
| | 2 | 1.00 | 0.88 | 1.00 | −0.46 | 0.33 | 0.042 | −0.26 |
| | $\infty$ | 1.00 | 0.88 | 1.00 | −0.41 | 0.43 | 0.029 | −0.19 |
| Northern (9 sites) | 0.25 | 0.20 | 0.56 | 0.67 | 0.08 | 0.84 | −0.175 | 1.47 |
| | 0.35 | 0.24 | 0.59 | 0.69 | 0.10 | 0.83 | −0.172 | 1.06 |
| | 0.5 | 0.36 | 0.64 | 0.75 | 0.10 | 0.78 | −0.110 | 0.89 |
| | 0.71 | 0.58 | 0.74 | 0.83 | 0.10 | 0.75 | −0.060 | 0.94 |
| | 1 | 0.81 | 0.84 | 0.92 | 0.28 | 0.37 | −0.040 | 0.99 |
| | 1.41 | 0.94 | 0.91 | 0.97 | 0.40 | 0.22 | −0.032 | 1.02 |
| | 2 | 0.98 | 0.94 | 0.99 | 0.40 | 0.21 | −0.028 | 1.03 |
| | $\infty$ | 1.00 | 0.97 | 1.00 | 0.36 | 0.33 | −0.026 | 1.05 |

**Table S9.** Design-matched calibration of the directional isolation comparison in the central component at the degree-neutral bandwidth and the local mean (999 null data sets each, $N_e=100$, 400 generations).

| | $\gamma=\tfrac{1}{2}$ (main text) | $\gamma=1$ |
| :-- | :-: | :-: |
| Observed $\Delta R^2$ | 0.196 | 0.086 |
| Calibrated cutoff (95th percentile) | 0.083 | 0.0074 |
| One-sided $p$ | 0.005 | 0.001 |
| Null data sets with $\Delta R^2>0$ | 34% | 11.7% |
| Fragmented null graphs | 17% | 17% |
| $r(S,d)$, design-matched null $p$ | 0.154 | 0.110 |

### S10.8 Information content, consistency across loci and degree structure for *Araptus attenuatus*

Every site in both components fell below about five expected heterozygotes per locus (mean $nH_S$ 1.3–4.4 central, 1.8–3.3 northern; Table S10).

*Loci.* I rebuilt the whole-clade graph with each locus and each pair omitted, scoring the original components' sites (Tables S11–S12). In the central component, the sources lay near the refuge in all 36 subsets ($r(S,d)$ −0.74 to −0.11), the forward slope was always the lower, and the directional comparison exceeded its recalibrated cutoff in all eight single-locus panels ($p=0.001$–$0.049$; Table S13). No locus carried the result, and omitting one never inflated the asymmetries (mean $|\Delta|$ 0.71–1.03 of its 8-locus value). In the northern component, $\Delta R^2$ was negative in all 36 subsets; one significant positive gradient ($p=0.020$) did not recur among the pairs.

*Northern calibration.* Calibrated to the northern sites' own differentiation ($G_{ST}=0.196$), the northern null gave a cutoff of 0.121; the observed $\Delta R^2$ ($-0.110$) had $p=0.96$, the gradient $p=0.83$, and the degree share (0.36) sat at the 50th percentile. Under the null, $r(S,d)<0$ in 49% and $b_{fwd}/b_{rev}<1$ in 65% of data sets, so signs from nine sites say little.

*Central degree structure.* The central degree share (0.85) and $\text{cor}(S,S^0)$ (0.94; null median 0.48) exceeded 99.4% and 99.6% of the design-matched null, and its variance in degree exceeded all 999 null graphs. The graph is nearly a star centered on the refuge sites (SFr, 161; secondary hubs 93 and the long-linked 164) with the strongest sinks as leaves, the reverse of the simulated pattern, where directional flow left sources sparsely connected (Section S8.2). Nulls with effective size declining from the refuge, or fitted to each site's $H_S$ ($r=0.96$), did not reproduce it (99.7th and 99.9th percentiles), and degree was unrelated to diversity (Spearman $\rho=0.12$). Directional isolation stayed significant under every null (cutoffs 0.083–0.090; $p=0.002$–0.005; Table S14). Here, then, $S$ largely restates which sites are hubs, and the calibrated directional comparison is the informative test. Whether several sites derive directly from refuge stock is not tested. The northern component showed no such excess (47th–50th percentiles).

Cutoffs from 999 data sets carry Monte Carlo error (bootstrap interval 0.068–0.104 for the default central cutoff), which is why regenerated nulls give slightly different cutoffs (0.083–0.090 in Table S14); no conclusion depends on it.

**Table S10.** Information content per site in the two tested *Araptus* components, ordered by distance from the refuge $d$: genotyped beetles $n$, loci polymorphic within the site (of 8), mean alleles per locus, mean unbiased $H_S$, and mean expected heterozygotes per locus $nH_S$.

| Component | Site | Latitude | $d$ (km) | $n$ | Polymorphic loci | Alleles per locus | $H_S$ | $nH_S$ |
| :-- | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| Central | SFr | 27.4 | 7 | 9 | 6 | 2.25 | 0.31 | 2.8 |
|  | 160 | 27.4 | 25 | 10 | 7 | 2.75 | 0.40 | 4.0 |
|  | 161 | 27.0 | 36 | 10 | 5 | 2.38 | 0.32 | 3.2 |
|  | 12 | 27.2 | 39 | 10 | 6 | 2.50 | 0.37 | 3.7 |
|  | 162 | 27.2 | 51 | 10 | 8 | 2.50 | 0.36 | 3.5 |
|  | 93 | 26.9 | 94 | 10 | 6 | 2.25 | 0.37 | 3.6 |
|  | 165 | 26.2 | 140 | 10 | 7 | 2.50 | 0.44 | 4.4 |
|  | 166 | 25.9 | 189 | 8 | 6 | 2.25 | 0.33 | 2.6 |
|  | 169 | 26.2 | 198 | 10 | 6 | 2.25 | 0.40 | 4.0 |
|  | 64 | 25.6 | 257 | 5 | 4 | 1.62 | 0.26 | 1.3 |
|  | 51 | 25.3 | 267 | 7 | 5 | 2.00 | 0.26 | 1.8 |
|  | 168 | 25.6 | 268 | 10 | 6 | 2.12 | 0.35 | 3.5 |
|  | 164 | 24.7 | 327 | 8 | 6 | 1.88 | 0.32 | 2.6 |
|  | 77 | 24.9 | 359 | 9 | 5 | 1.88 | 0.24 | 2.2 |
| Northern | 159 | 27.5 | 27 | 9 | 7 | 2.50 | 0.34 | 3.1 |
|  | 89 | 28.0 | 80 | 10 | 6 | 2.38 | 0.31 | 3.1 |
|  | 171 | 28.2 | 86 | 10 | 7 | 2.25 | 0.32 | 3.2 |
|  | 173 | 28.4 | 87 | 10 | 7 | 2.38 | 0.33 | 3.3 |
|  | 175 | 28.7 | 149 | 7 | 5 | 1.88 | 0.29 | 2.0 |
|  | 177 | 28.7 | 169 | 10 | 5 | 2.12 | 0.31 | 3.1 |
|  | 84 | 29.0 | 181 | 9 | 7 | 2.38 | 0.28 | 2.4 |
|  | 9 | 29.0 | 200 | 9 | 5 | 2.00 | 0.20 | 1.8 |
|  | 88 | 29.3 | 247 | 10 | 6 | 2.12 | 0.28 | 2.6 |

**Table S11.** Leave-one-locus-out rebuilds (degree-neutral bandwidth), computed on the original components' sites. Asterisk: the central component gained sites from a two-site component. Spectral $p$ two-sided (999 randomizations); $\Delta R^2$ uncalibrated (calibrated in Table S13).

| Component | Locus omitted | $\Delta R^2$ | $b_{fwd}/b_{rev}$ | $r(S,d)$ | Spectral $p$ | Degree share | Mean $\lvert\Delta\rvert$ |
| :-- | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| Central | none | 0.196 | −0.63 | −0.55 | 0.44 | 0.85 | 0.369 |
|  | LTRS* | 0.169 | −0.43 | −0.31 | 0.27 | 0.74 | 0.323 |
|  | WNT* | 0.150 | −0.70 | −0.23 | 0.59 | 0.76 | 0.274 |
|  | EN | 0.188 | −0.58 | −0.49 | 0.29 | 0.87 | 0.326 |
|  | EF* | 0.149 | −0.10 | −0.38 | 0.22 | 0.84 | 0.379 |
|  | ZMP* | 0.137 | −1.16 | −0.54 | 0.032 | 0.72 | 0.262 |
|  | AML* | 0.299 | −0.28 | −0.67 | 0.052 | 0.43 | 0.276 |
|  | ATPS* | 0.186 | −0.42 | −0.28 | 0.31 | 0.79 | 0.359 |
|  | MP20* | 0.120 | −0.52 | −0.38 | 0.19 | 0.74 | 0.264 |
| Northern | none | −0.110 | 0.89 | 0.10 | 0.79 | 0.36 | 0.227 |
|  | LTRS | −0.110 | 0.89 | 0.10 | 0.78 | 0.35 | 0.228 |
|  | WNT | −0.177 | 0.74 | 0.08 | 0.80 | 0.00 | 0.218 |
|  | EN | −0.054 | 1.27 | 0.62 | 0.020 | 0.61 | 0.244 |
|  | EF | −0.110 | 0.89 | 0.10 | 0.81 | 0.36 | 0.227 |
|  | ZMP | −0.185 | 1.35 | −0.17 | 0.69 | 0.07 | 0.302 |
|  | AML | −0.109 | 1.06 | 0.42 | 0.43 | 0.36 | 0.228 |
|  | ATPS* | −0.142 | 0.90 | −0.27 | 0.63 | 0.06 | 0.211 |
|  | MP20 | −0.086 | 0.85 | 0.08 | 0.79 | 0.34 | 0.206 |

**Table S12.** Leave-two-loci-out rebuilds (all 28 pairs; descriptive): percentage of subsets with each sign, and ranges.

| Component | Subsets | $r(S,d)<0$ | $b_{fwd}/b_{rev}<1$ | $\Delta R^2>0$ | $\Delta R^2$ range | $r(S,d)$ range |
| :-- | :-: | :-: | :-: | :-: | :-: | :-: |
| Central | 28 | 100% | 100% | 100% | 0.021 to 0.288 | −0.74 to −0.11 |
| Northern | 28 | 32% | 50% | 0% | −0.314 to −0.040 | −0.47 to 0.68 |

**Table S13.** Design-matched calibration of the central component's directional isolation comparison for each leave-one-locus-out panel (999 null data sets each, $N_e=100$, 400 generations). †: null $G_{ST}$ more than 20% off target; cutoff approximate.

| Locus omitted | $\Delta R^2$ | Cutoff (all / connected) | One-sided $p$ | Null $\Delta R^2>0$ | Fragmented null graphs | Target / null $G_{ST}$ | Design-null $p$, $r(S,d)$ |
| :-- | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| none (8 loci) | 0.196 | 0.083 / 0.083 | 0.005 | 34% | 17% | 0.140 / 0.134 | 0.15 |
| LTRS | 0.169 | 0.089 / 0.088 | 0.007 | 36% | 13% | 0.137 / 0.139 | 0.42 |
| WNT | 0.150 | 0.097 / 0.092 | 0.018 | 36% | 16% | 0.144 / 0.160 | 0.59 |
| EN | 0.188 | 0.080 / 0.077 | 0.005 | 35% | 17% | 0.141 / 0.138 | 0.22 |
| EF | 0.149 | 0.088 / 0.090 | 0.012 | 33% | 16% | 0.137 / 0.135 | 0.33 |
| ZMP | 0.137 | 0.099 / 0.100 | 0.025 | 39% | 16% | 0.129 / 0.164 † | 0.17 |
| AML | 0.299 | 0.099 / 0.096 | 0.001 | 36% | 13% | 0.160 / 0.163 | 0.074 |
| ATPS | 0.186 | 0.085 / 0.085 | 0.002 | 34% | 16% | 0.140 / 0.149 | 0.47 |
| MP20 | 0.120 | 0.113 / 0.113 | 0.049 | 41% | 11% | 0.131 / 0.132 | 0.33 |

**Table S14.** Symmetric nulls with and without diversity differences among sites (999 data sets each; migration tuned to the observed $G_{ST}$; mean $N_e=100$): equal $N_e$ (as in Section S10.6, regenerated), $N_e$ declining exponentially with distance from the refuge (tuned to the observed slope of $H_S$ on $d$), and $N_e$ fitted to each site's $H_S$. (A) Central and (B) northern components.

(A)

| Central component (observed) | Equal $N_e$ | $N_e$ declining with distance | $N_e$ fitted per site |
| :-- | :-: | :-: | :-: |
| Fragmented null graphs | 16% | 20% | 20% |
| $\Delta R^2$ cutoff, 95% (all / connected) | 0.090 / 0.091 | 0.083 / 0.084 | 0.083 / 0.078 |
| Observed $\Delta R^2$ 0.196: one-sided $p$ | 0.002 | 0.005 | 0.002 |
| $r(S,d)$ = −0.55: design-null $p$ | 0.15 | 0.16 | 0.14 |
| Null data sets with $r(S,d)$ < 0 | 51% | 56% | 47% |
| Null data sets with $b_{fwd}/b_{rev}$ < 1 | 56% | 59% | 56% |
| Degree share: null median (5–95%) | 0.33 (0.01–0.70) | 0.31 (0.01–0.69) | 0.30 (0.01–0.67) |
| Percentile of the observed degree share (0.85) | 99.5th | 99.7th | 99.9th |
| $\text{cor}(S,S^0)$: null median (5–95%) | 0.48 (−0.15 to 0.84) | 0.46 (−0.21 to 0.82) | 0.43 (−0.24 to 0.81) |
| Percentile of the observed $\text{cor}(S,S^0)$ (0.94) | 99.8th | 100th | 100th |
| Variance of degree: percentile of observed 2.53 | 100th | 100th | 100th |

(B)

| Northern component (observed) | Equal $N_e$ | $N_e$ declining with distance | $N_e$ fitted per site |
| :-- | :-: | :-: | :-: |
| Pearson $r$, observed vs null $H_S$ | −0.33 | 0.73 | 0.995 |
| $m$ | 0.0092 | 0.0121 | 0.0113 |
| Fragmented null graphs | 35% | 35% | 30% |
| $\Delta R^2$ cutoff (all) | 0.126 | 0.147 | 0.135 |
| Observed $\Delta R^2$ −0.110: one-sided $p$ | 0.96 | 0.96 | 0.97 |
| $r(S,d)$ = 0.10: design-null $p$ | 0.83 | 0.86 | 0.83 |
| Percentile of the observed degree share (0.36) | 47th | 48th | 47th |
| Percentile of the observed $\text{cor}(S,S^0)$ (0.75) | 80th | 83rd | 81st |
| Percentile of the observed variance of degree | 27th | 26th | 26th |

### S10.9 Summary of checks on the case study

The *Araptus attenuatus* data are a deliberately demanding test: eight loci, about nine beetles per site, and components of 9 and 14 sites, analyzed against hypotheses set in advance by Garrick et al. (2013). Table S15 lists the concerns such a data set raises, the check made for each, and where it is reported. Every significance statement for the case study rests on nulls simulated with the study's own sites, sample sizes, loci and alleles, so, unlike the simulation results, it does not depend on the stepping-stone geometry or the biallelic loci. Cutoffs from 999 null data sets carry Monte Carlo error (Section S10.8).

**Table S15.** Concerns raised by the case study and how each was addressed.

| Concern                                                      | Check                                                        | Result                                                       | Where                   |
|--------------------------------------------------------------|--------------------------------------------------------------|--------------------------------------------------------------|-------------------------|
| ΔR² > 0 is not calibrated in a 14-site graph                 | Cutoff from 999 design-matched symmetric data sets           | ΔR² = 0.196 against cutoff 0.083, p = 0.005; uncalibrated rule fired in 34% of nulls | S10.6, Table S7         |
| The calibration depends on the null's settings               | Ne 50–200, 200–1,000 generations, two-dimensional great-circle kernel | Cutoffs 0.083–0.100, p = 0.002–0.006                         | S10.6, Table S7         |
| The generator does not reproduce the simulations             | Generator run on the *Symmetric* model and compared with the individual-based simulations | Null distributions of ΔR² did not differ (Kolmogorov–Smirnov p = 0.15–0.57) for three designs, including the *Araptus* design | S10.6                   |
| The result depends on the bandwidth                          | γ from 0.25 to ∞; ΔR² recalibrated at the local mean         | Sources near the refuge at every γ; p = 0.001 at γ = 1 against its own cutoff | S10.7, Tables S8–S9     |
| Eight loci are too few; one locus drives the result          | All 8 single-locus and 28 two-locus omissions; each single-locus panel recalibrated | Central: same direction in all 36 subsets, significant in all 8 recalibrated panels (p = 0.001–0.049) | S10.8, Tables S11–S13   |
| Too few individuals per site                                 | Expected heterozygotes per locus per site                    | All 23 sites below about five on average                     | S10.8, Table S10        |
| A diversity gradient alone, without directional gene flow, produces the result | Symmetric nulls with Ne declining from the refuge, and with Ne fitted to each site's H_S | ΔR² significant under each (p = 0.002–0.005)                 | S10.8, Table S14        |
| The source–sink scores are an artifact of degree             | Degree share and cor(S, S⁰) against design-matched nulls     | Central graph is a star centred on the refuge (degree share above 99% of nulls), so S largely restates hubs; the directional comparison is the informative test | S10.8, Table S14        |
| The degree structure is a thin-sampling artifact             | The same nulls                                               | No: thin sampling produced a median degree share of about 0.3 | S10.8, Table S14        |
| Analysis within components rather than the whole graph       | Simulated fragmented graphs, within the largest component against the whole graph | Within-component testing was more conservative (false positives 0.7% against 4.6%) | S10.4                   |
| The northern absence of direction is evidence of symmetry    | Design-matched northern null; power at nine sites            | ΔR² p = 0.96, gradient p = 0.83; power low at nine sites, so the absence is weak evidence | S10.2, S10.8, Table S14 |
| Signs alone are read as direction                            | Sign frequencies under the design-matched nulls              | r(S,d) < 0 in 47–57% and b_fwd/b_rev < 1 in 55–66% of null data sets | S10.8                   |
| The position of the refugium was assumed                     | Taken from Garrick et al. (2013), who identified it from diverging diversity trends; compared with the graph's own partition | The central and northern components meet at the hypothesized refugium (27.4–27.5°N), an independent indication of its general location; its exact position is not critical to the hypotheses tested | Main text; Figure 6     |

## S11. Recommendations for practice

The simulations show how the method behaves in these scenarios; they do not supply constants to carry into other systems. The following are some general recommendations when looking for asymmetry using genetic gravity.

1. **Choose the bandwidth by the question.** Use $\gamma=\tfrac{1}{2}$ to infer direction (both tests, dcGD and the source–sink surface) and $\gamma=1$ to describe a population's overall weight in the network.
2. **Report how much of the index is degree.** Give the degree share at the chosen bandwidth. A large degree share or a fragmented graph means the scores largely reflect degree. Compare the observed value with a design-matched null, which separates thin sampling (typical of the null) from degree structure that symmetric exchange does not produce (above the null, as in Section S10.8). Test within components, and expect the degree-neutral bandwidth to keep some degree signature (Section S10.4). A sweep over $\gamma$ is a useful sensitivity analysis if $\Delta R^2$ is judged at each multiplier against a cutoff calibrated at that multiplier (Section S10.7).
3. **Check information content before reading direction.** Count the loci polymorphic within populations, and rebuild the graph from subsets of loci to see where $|\Delta_{i\rightarrow j}|$ begins to inflate, rather than importing a threshold such as 4.5 loci. This is rarely a concern for polymorphism-filtered SNP panels.
4. **Choose the test by the covariate, the drift regime, the sampling, and the question.** Use the source–sink test for a population-level covariate and to locate sources; use the directional isolation comparison for a pairwise separation or resistance matrix. With fewer than about 15 populations, rely on the directional isolation comparison judged against a cutoff calibrated for the study's own design (Sections S10.3, S10.6), never on $\Delta R^2>0$ alone, and calibrate with migration tuned to the observed differentiation, because a cutoff set under weaker drift does not hold under stronger drift (Section S10.3). Under strong drift, corroborate a directional isolation result with the source–sink test, and where both reject, check that they agree on direction (main text, Table 4).
5. **Read direction at the population level,** from $S$ and the source–sink surface, and treat individual arrows as leads.
6. **Do not tune the bandwidth on the data being tested.**
7. **Treat a single snapshot as one point in a sequence.** A non-significant result is not evidence of symmetry. With fewer than about 10 populations, neither test can reliably establish direction: report the sign of $r(S,x)$ and the slope ratio as descriptions, beside what symmetric migration gives for the same design, and seek replication (Section S10.5).
8. **Plot it.** Draw the gravity-field plot at the bandwidth used for testing, report the degree share with it, and show how the conclusions change across a sweep of $\gamma$ (Section S10.7).
9. **Sample for the graph, not for $\Phi$.** Allocations that are optimal for estimating differentiation (about $1/\Phi$ individuals per population) may be too thin for a Population Graph, particularly at lower levels of structure. Aim for roughly five or more expected heterozygotes per locus per population (about 30 individuals in the simulations), as many populations as possible spanning the whole hypothesized axis, and as many loci as possible (Section S10). gstudio provides approximations for sampling design.

## S12. Scope and limitations

The main text states its limitations briefly. 

*Geometry and axis.* The simulations use a one-dimensional stepping stone of 25 demes with the axis of flow known in advance. Subsampling demes (Section S10) shows how the tests behave when part of the system goes unsampled, but only for populations missing *along* the axis. Each edge is conditional on all sampled populations, so an unsampled population changes the whole topology; unsampled populations off the axis and fully two-dimensional landscapes remain to be tested. The *Araptus* calibration used a two-dimensional great-circle kernel as one sensitivity run (Section S10.6), a partial check for one data set, not a general result.

*Mutation and* decay. The simulations exclude mutation, so every lineage eventually loses the among-population variance through which migration is observed. *Decay* and the informative horizon are therefore largely properties of a closed system. Panels chosen for polymorphism, as SNP panels routinely are, would rarely use loci of this level of variation; the phase results show where inference from standing variation ends, not an expected state of empirical data.

*Markers.* The simulated loci are biallelic with low within-deme diversity ($H_S$ 0.11–0.23; Section S10.5), closer to drifted SNP panels than to microsatellites. The simulation thresholds (about 30 individuals, five expected heterozygotes per locus per population, 10–15 populations) are guides for that regime, not constants. The case-study inferences do not depend on them, because every *Araptus* significance statement rests on nulls simulated with its own sites, sample sizes, loci and alleles (Sections S10.6–S10.9).

*Strong drift.* At 0.5 or fewer migrants per deme per generation, the uncalibrated directional isolation comparison fired in 10–16% of symmetric censuses (Section S7.1), and a cutoff calibrated at 2.5 migrants still passed 7.5–16.0% (Section S10.3). A cutoff calibrated at 0.5 migrants held 3.0–7.5%: the calibration has to match the drift regime of the data.

*Shared limits of standing variation.* Once among-population variance is exhausted, differentiation reflects $N_em$ rather than the direction of exchange, and neither the presence nor the direction of migration can be recovered. A Population Graph, estimated jointly, reaches this limit later in the simulations than pairwise statistics (Section S9.2), but it still reaches it.

*What the scores are.* Genetic gravity measures the relative influence of populations on standing conditional genetic structure. It *is not* a migration rate, a genetic sink is not a demographic sink, and a low score is not by itself evidence of immigration: an isolated, strongly drifted population can also read as a sink, so $S$ is best read alongside within-population diversity and node degree. Individual edges have no calibrated test at this time (Section S5.3). Where degree structure departs from what symmetric exchange produces, the scores largely restate which sites are hubs (Section S10.8).

*One empirical application.* The case study is a single, demanding data set (Section S10.9). Further applications, particularly to two-dimensional landscapes and to systems without an *a priori* axis, are needed to judge how the framework performs across study systems.

# References

Alcalá, N., Goudet, J., & Vuilleumier, S. (2014). On the transition of genetic differentiation from isolation to panmixia: What we can learn from $G_{ST}$ and $D$. *Theoretical Population Biology*, *93*, 75–84.

Dyer, R. J. (2007). The evolution of genetic topologies. *Theoretical Population Biology*, *71*, 71–79.

Dyer, R. J., & Nason, J. D. (2004). Population graphs: The graph theoretic shape of genetic structure. *Molecular Ecology*, *13*, 1713–1727. [http://www.ncbi.nlm.nih.gov/pubmed/15189198](http://www.ncbi.nlm.nih.gov/pubmed/15189198)

Dyer, R. J., Westfall, R. D., Sork, V. L., & Smouse, P. E. (2004). Two-generation analysis of pollen flow across a landscape V: A stepwise approach for extracting factors contributing to pollen structure. *Heredity*, *92*, 204–211.

Falconer, D. S. (1981). *Introduction to quantitative genetics* (2nd ed.). Longman.

Garrick, R. C., Nason, J. D., Fernández-Manjarrés, J. F., & Dyer, R. J. (2013). Ecological coassociations influence species' responses to past climatic change: An example from a Sonoran Desert bark beetle. *Molecular Ecology*, *22*, 3345–3361.

Gower, J. C. (1966). Some distance properties of latent root and vector methods used in multivariate analysis. *Biometrika*, *53*, 325–338.

Jiang, X., Lim, L.-H., Yao, Y., & Ye, Y. (2011). Statistical ranking and combinatorial Hodge theory. *Mathematical Programming*, *127*(1), 203–244. [https://doi.org/10.1007/s10107-010-0419-x](https://doi.org/10.1007/s10107-010-0419-x)

Jost, L. (2008). $G_{ST}$ and its relatives do not measure differentiation. *Molecular Ecology*, *17*, 4015–4026.

van der Maaten, L., & Hinton, G. (2008). Visualizing data using t-SNE. *Journal of Machine Learning Research*, *9*, 2579–2605.

Sundqvist, L., Keenan, K., Zackrisson, M., Prodöhl, P., & Kleinhans, D. (2016). Directional genetic differentiation and relative migration. *Ecology and Evolution*, *6*(11), 3461–3475.

Wagner, H. H., & Dray, S. (2015). Generating spatially constrained null models for irregularly spaced data using Moran spectral randomization methods. *Methods in Ecology and Evolution*, *6*(10), 1169–1178.

Wood, S. N. (2017). *Generalized additive models: An introduction with R* (2nd ed.). Chapman and Hall/CRC.
